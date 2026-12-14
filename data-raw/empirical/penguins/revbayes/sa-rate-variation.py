#!/usr/bin/env python3
"""Does matched morphological rate variation explain the RevBayes-BEAST2 gap in
the sampled-ancestor (SA) count and s? (issue #109)

    python3 sa-rate-variation.py <revbayes root> <beast2 root> <out.csv> [n blocks per chain]

<revbayes root> holds separate_run*/output/penguins_separate_run*.{log,trees,_rates.trees}
from penguins_r4_separate_chains.tar.xz (truncated at iteration 220 000);
<beast2 root> holds post1, post3, post4, post5, post6/Mkv_morph+dna.{log,trees}
from the BEAST2 archive (post2, the young-crown chain, is not read).
Burn-in as the README: 25 % (RevBayes), 10 % (BEAST2).

Per sample: SA count, s, morphological UCLN log-SD, coefficient of variation of
the morphological branch rates (unweighted SD / mean over all branches, the
zero-length sampled-ancestor branches included; RevBayes from _rates.trees,
as cv_branch_all_morph in derived-quantities.py; BEAST2 as logged by
RateStatistic), and whether Pachydyptes ponderosus and Madrynornis mirandus are
sampled ancestors (zero-length tip branch). Logs and trees are joined on the
iteration / STATE number.

Writes one long CSV:
  chain_mean      per-chain means (check against perchain_round4.csv, beast2/perchain/)
  regression      correlation and OLS slope of y on x, per program pooled and per chain
  bin             common bins of x (quantiles of both programs, weighted equally):
                  n, mean of y and block-jackknife SE, per program
  standardised    RevBayes bin means reweighted to BEAST2's bin occupancy, minus
                  the BEAST2 mean, against the raw gap; jackknife SE
SEs: delete-one-block jackknife over contiguous blocks (default 10 per chain),
so they allow for autocorrelation and for a bin's samples being scattered.
"""
import glob, math, os, re, sys

rb_root, b2_root, out_csv = sys.argv[1], sys.argv[2], sys.argv[3]
nblock = int(sys.argv[4]) if len(sys.argv) > 4 else 10
FOSSILS = ("Pachydyptes_ponderosus", "Madrynornis_mirandus")
YS = ["sa", "s", "psa_Pachydyptes_ponderosus", "psa_Madrynornis_mirandus"]
XS = ["logsd", "cv"]

def cv(v):
    m = sum(v) / len(v)
    return math.sqrt(sum((a - m) ** 2 for a in v) / (len(v) - 1)) / m

def table(path, comment=None):
    rows = [l.rstrip("\n").split("\t") for l in open(path)
            if l.strip() and not (comment and l.startswith(comment))]
    return rows[0], rows[1:]

def load_rb(d):
    name = os.path.basename(d.rstrip("/"))
    stem = os.path.join(d, "output", "penguins_" + name)
    head, rows = table(stem + ".log")
    ix = {h: i for i, h in enumerate(head)}
    rows = rows[int(0.25 * len(rows)):]
    rec = {int(r[0]): dict(sa=float(r[ix["num_samp_anc"]]), s=float(r[ix["sampling_prop"]]),
                           logsd=float(r[ix["ucld_sd_morph"]])) for r in rows}
    rate = re.compile(r":[0-9.eE+-]+\[&dna_branch_rates=[0-9.eE+-]+,morph_branch_rates=([0-9.eE+-]+)\]")
    for l in open(stem + "_rates.trees"):
        f = l.rstrip("\n").split("\t")
        if f[0].isdigit() and int(f[0]) in rec:
            rec[int(f[0])]["cv"] = cv([float(x) for x in rate.findall(f[-1])])
    for l in open(stem + ".trees"):
        f = l.rstrip("\n").split("\t")
        if f[0].isdigit() and int(f[0]) in rec:
            for fo in FOSSILS:
                bl = re.search(re.escape(fo) + r"(?:\[[^\]]*\])?:([0-9.eE+-]+)", f[-1]).group(1)
                rec[int(f[0])]["psa_" + fo] = float(float(bl) == 0.0)
    return name, [rec[k] for k in sorted(rec)]

def load_b2(d):
    name = os.path.basename(d.rstrip("/"))
    head, rows = table(os.path.join(d, "Mkv_morph+dna.log"), "#")
    ix = {h: i for i, h in enumerate(head)}
    rows = rows[int(0.1 * len(rows)):]
    rec = {int(r[0]): dict(sa=float(r[ix["SACount"]]), s=float(r[ix["samplingProportion"]]),
                           logsd=float(r[ix["ucldStdev.morph"]]),
                           cv=float(r[ix["rate.morph.coefficientOfVariation"]])) for r in rows}
    txt = open(os.path.join(d, "Mkv_morph+dna.trees")).read()
    trans = dict((b, a) for a, b in re.findall(r"(\d+)\s+([^,;\s]+)",
                 re.search(r"Translate(.*?);", txt, re.S | re.I).group(1)))
    for st, t in re.findall(r"^tree\s+STATE_(\d+)\s*=\s*(?:\[[^\]]*\]\s*)?(.*);\s*$", txt, re.M):
        if int(st) in rec:
            t = re.sub(r"\[[^\]]*\]", "", t)
            for fo in FOSSILS:
                bl = re.search(r"[(,]" + trans[fo] + r":([0-9.eE+-]+)", t).group(1)
                rec[int(st)]["psa_" + fo] = float(float(bl) == 0.0)
    return name, [rec[k] for k in sorted(rec)]

chains = {"RevBayes": [load_rb(d) for d in sorted(glob.glob(os.path.join(rb_root, "separate_run*")))],
          "BEAST2": [load_b2(os.path.join(b2_root, c)) for c in ("post1", "post3", "post4", "post5", "post6")]}
for p, cs in chains.items():
    for n, r in cs:
        bad = [k for k in XS + YS if any(k not in x for x in r)]
        if bad: sys.exit("%s %s: missing %s" % (p, n, bad))

def blocks(p):  # contiguous blocks (lists of samples), nblock per chain
    out = []
    for _, r in chains[p]:
        L = len(r)
        out += [r[i * L // nblock:(i + 1) * L // nblock] for i in range(nblock)]
    return out
BLK = {p: blocks(p) for p in chains}

def jackse(full_fn, agg):
    """agg: list of per-block aggregate vectors; full_fn(total vector) -> value.
    Delete-one-block jackknife SE."""
    tot = [sum(c) for c in zip(*agg)]; k = len(agg)
    reps = [full_fn([t - a for t, a in zip(tot, b)]) for b in agg]
    m = sum(reps) / k
    return full_fn(tot), math.sqrt((k - 1) / k * sum((v - m) ** 2 for v in reps))

def regagg(B, x, y):
    return [[len(b), sum(a[x] for a in b), sum(a[y] for a in b), sum(a[x] ** 2 for a in b),
             sum(a[y] ** 2 for a in b), sum(a[x] * a[y] for a in b)] for b in B]
def cor(t):
    n, sx, sy, sxx, syy, sxy = t
    return (sxy - sx * sy / n) / math.sqrt((sxx - sx * sx / n) * (syy - sy * sy / n))
def slope(t):
    n, sx, sy, sxx, syy, sxy = t
    return (sxy - sx * sy / n) / (sxx - sx * sx / n)

def wquant(x, probs):  # quantiles with RevBayes and BEAST2 weighted equally
    pts = []
    for p in chains:
        v = [a[x] for b in BLK[p] for a in b]
        pts += [(u, 0.5 / len(v)) for u in v]
    pts.sort(); cum, out, j = 0.0, [], 0
    for u, wt in pts:
        cum += wt
        while j < len(probs) and cum >= probs[j]:
            out.append(u); j += 1
    return out

def binof(v, edges):
    return sum(v > e for e in edges)

lines = ["section,covariate,nbins,bin,x_lo,x_hi,program,chain,quantity,n,value,se"]
def w(*a): lines.append(",".join("" if v is None else (("%.6g" % v) if isinstance(v, float) else str(v)) for v in a))

for p, cs in chains.items():
    for n, r in cs:
        for y in YS + XS:
            w("chain_mean", None, None, None, None, None, p, n, y, len(r), sum(a[y] for a in r) / len(r), None)
for p, cs in chains.items():
    for x in XS:
        for y in YS:
            agg = regagg(BLK[p], x, y); npool = sum(a[0] for a in agg)
            for q, fn in (("cor:", cor), ("slope:", slope)):
                v, se = jackse(fn, agg)
                w("regression", x, None, None, None, None, p, "pooled", q + y, npool, v, se)
            for n, r in cs:
                t = regagg([r], x, y)[0]
                w("regression", x, None, None, None, None, p, n, "cor:" + y, len(r), cor(t), None)
                w("regression", x, None, None, None, None, p, n, "slope:" + y, len(r), slope(t), None)

nan = float("nan")
for x in XS:
    for nb in (5, 10):
        edges = wquant(x, [i / nb for i in range(1, nb)])
        lo = [None] + edges; hi = edges + [None]
        bins = {p: [[binof(a[x], edges) for a in b] for b in BLK[p]] for p in chains}
        for y in YS:
            # per block: [N_0..N_{nb-1}, S_0..S_{nb-1}, n, sum y]
            agg = {}
            for p in chains:
                agg[p] = []
                for b, kb in zip(BLK[p], bins[p]):
                    N = [0] * nb; S = [0.0] * nb
                    for a, k in zip(b, kb):
                        N[k] += 1; S[k] += a[y]
                    agg[p].append(N + S + [len(b), sum(a[y] for a in b)])
            tot = {p: [sum(c) for c in zip(*agg[p])] for p in chains}
            for k in range(nb):
                for p in chains:
                    nk = tot[p][k]
                    if nk:
                        v, se = jackse(lambda t: t[nb + k] / t[k] if t[k] else nan, agg[p])
                    else:
                        v, se = nan, None
                    w("bin", x, nb, k + 1, lo[k], hi[k], p, "pooled", y, nk, v, se)
            # standardised gap: RevBayes bin means weighted by BEAST2 bin occupancy, minus BEAST2 mean
            tb = tot["BEAST2"]; tr = tot["RevBayes"]
            if any(tb[k] > 0 and tr[k] == 0 for k in range(nb)):
                w("standardised", x, nb, None, None, None, "RevBayes-BEAST2", "pooled", y, None, nan, None)
                continue
            def std(trv, tbv):
                return sum(tbv[k] / tbv[2 * nb] * trv[nb + k] / trv[k] for k in range(nb) if tbv[k] > 0) \
                    - tbv[2 * nb + 1] / tbv[2 * nb]
            gap, se_r = jackse(lambda t: std(t, tb), agg["RevBayes"])
            _, se_b = jackse(lambda t: std(tr, t), agg["BEAST2"])
            w("standardised", x, nb, None, None, None, "RevBayes-BEAST2", "pooled", y, None, gap, math.hypot(se_r, se_b))
            mean = lambda t: t[2 * nb + 1] / t[2 * nb]
            raw = mean(tr) - mean(tb)
            se_raw = math.hypot(jackse(mean, agg["RevBayes"])[1], jackse(mean, agg["BEAST2"])[1])
            w("raw_gap", x, nb, None, None, None, "RevBayes-BEAST2", "pooled", y, None, raw, se_raw)

with open(out_csv, "w", newline="\n") as f:
    f.write("\n".join(lines) + "\n")
print("wrote", out_csv, len(lines) - 1, "rows")
