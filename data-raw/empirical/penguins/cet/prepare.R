# Penguin CET pipeline, step 1: data for EvoTempo and for the morphology-only
# RevBayes comparator.
#
#   Rscript data-raw/empirical/penguins/cet/prepare.R [tree.nex] [origin_age] [out.nwk]
#
# Run from the package root.  Writes, under data-raw/empirical/penguins/cet/:
#   data/characters.csv     taxon x character cells: a state (0-based), a set
#                           of states such as "{01}", or empty (unknown)
#   data/partitions.csv     character, original column, number of states K
#   revbayes/data/morph_K.nex, taxa.tsv   the same matrix for RevBayes
#   revbayes/data/start_tree.nwk, start_origin.txt   the same starting tree
#   data/start-tree.nwk     starting tree (with an origin root edge), if an
#                           MCC tree is given; data/start-tree-log.txt lists
#                           every age that had to be changed
#   With [out.nwk] (dispersed per-chain starts, draw-start-trees.R): the
#   starting tree goes to out.nwk and its log to out-log.txt instead, and
#   data/start-tree.nwk and revbayes/data/start_tree.nwk, start_origin.txt
#   (the reference start tree) are left alone.
#
# Recoding (identical for EvoTempo and the RevBayes comparator):
# - '?' and '-' are unknown.
# - Polymorphic / ambiguous cells ({01} 23, {12} 8, {45} 1; 32 cells in 21
#   characters) are kept as sets: MkCharacters() and RevBayes sum over the
#   listed states.  A set of all K states is unknown to both ({01} with K = 2).
# - Characters whose unambiguous cells hold fewer than two states are dropped
#   (Mkv conditions on variable characters): character 81 (K = 2; every scored
#   cell 1, bar two {01}, which are unknown at K = 2).  MkCharacters(coding =
#   "variable") refuses it, and RevBayes's coding = "variable" drops it.
# - Partitions keep the number of states K of penguins_morph.nex (CHARSET
#   statesK, from the outgroup-inclusive matrix).
#
# Starting tree from a RevBayes MCC tree (annotated NEXUS from mccTree()):
# comments are stripped; extant tips are put at age 0; zero-length fossil
# tips are sampled ancestors; fossil ages are clamped into their intervals
# (a sampled ancestor's node age into its interval); parents are made at
# least `eps` older than their children; a sampled ancestor whose node cannot
# lie in its interval becomes a fossil tip; the root edge runs to
# `origin_age` (default: root age + 5 Myr).
# A sampled ancestor at the root is kept (#175): EvoTempo samples it below an
# origin from #170 on.  CET_PREPARE_NO_ROOT_SA=1 turns it into a fossil tip, as
# for builds before #170, which refuse it; the committed start trees
# (data/start-tree.nwk, data/start-trees/) were made that way (README).
args <- commandArgs(trailingOnly = TRUE)
here <- "data-raw/empirical/penguins"
cet <- file.path(here, "cet")
dir.create(file.path(cet, "data"), showWarnings = FALSE)
dir.create(file.path(cet, "revbayes", "data"), showWarnings = FALSE, recursive = TRUE)
# Chains record md5s of these files, so line ends must be "\n" on every
# platform; R's text-mode files have CRLF on Windows, whatever `eol` says (#185)
WriteLf <- function(path, Write) {
  con <- file(path, "wb")
  on.exit(close(con))
  Write(con)
}

# ---- Morphology -------------------------------------------------------------
nex <- readLines(file.path(here, "penguins_morph.nex"), warn = FALSE)
start <- grep("^\\s*MATRIX\\s*$", nex)
end <- start + grep("^\\s*;\\s*$", nex[-seq_len(start)])[1]
rows <- trimws(nex[(start + 1):(end - 1)])
rows <- rows[nzchar(rows)]
taxa <- sub("\\s.*$", "", rows)
cells <- lapply(sub("^\\S+\\s+", "", rows), function(s) {
  regmatches(s, gregexpr("\\{[^}]*\\}|\\([^)]*\\)|[^ ]", s))[[1]]
})
nChar <- unique(lengths(cells))
stopifnot(length(nChar) == 1L, nChar == 202L, length(taxa) == 55L)
raw <- do.call(rbind, cells)
dimnames(raw) <- list(taxa, NULL)
charsets <- regmatches(nex, regexpr("CHARSET states[0-9]+ = [^;]*", nex))
k <- integer(nChar)
for (cs in charsets) {
  K <- as.integer(sub("CHARSET states([0-9]+) .*", "\\1", cs))
  for (r in strsplit(sub(".*= ", "", cs), " ")[[1]]) {
    ends <- as.integer(strsplit(r, "-")[[1]])
    k[seq(ends[1], ends[length(ends)])] <- K
  }
}
stopifnot(all(k >= 2))
ambiguous <- matrix(grepl("^[{(]", raw), nrow(raw))
unknown <- raw == "?" | raw == "-"
states <- raw
states[unknown] <- ""
states[ambiguous] <- paste0("{", gsub("[^0-9]", "", raw[ambiguous]), "}")
maxState <- vapply(strsplit(gsub("[^0-9]", "", states), ""), function(x) max(-1L, as.integer(x)), 0L)
stopifnot(all(maxState < rep(k, each = nrow(states))), all(maxState[!unknown] >= 0L))
nObs <- vapply(seq_len(nChar), function(j) {
  length(unique(states[!ambiguous[, j] & !unknown[, j], j]))
}, 0L)
keep <- which(nObs >= 2)
fullSet <- ambiguous & nchar(gsub("[^0-9]", "", states)) == rep(k, each = nrow(states))
cat("Ambiguous cells kept as sets:", sum(ambiguous), "in", sum(colSums(ambiguous) > 0),
    "characters;", sum(fullSet), "list all K states (unknown);",
    sum(ambiguous[, -keep]), "in dropped characters\n")
cat("Dropped (fewer than two states in unambiguous cells):", setdiff(seq_len(nChar), keep), "\n")
states <- states[, keep]
k <- k[keep]
colnames(states) <- paste0("c", keep)
WriteLf(file.path(cet, "data", "characters.csv"), function(con) {
  write.csv(data.frame(taxon = rownames(states), states, check.names = FALSE), con, row.names = FALSE, quote = 1)
})
WriteLf(file.path(cet, "data", "partitions.csv"), function(con) {
  write.csv(data.frame(character = seq_along(keep), column = keep, nState = k), con, row.names = FALSE)
})
print(table(nState = k))

# RevBayes: one NEXUS per K, as the total-evidence baseline
for (K in sort(unique(k))) {
  cols <- which(k == K)
  m <- states[, cols, drop = FALSE]
  m[m == ""] <- "?"
  out <- c("#NEXUS",
           paste0("[Penguin morphology for the CET comparator, Mkv partition K = ", K,
                  ": columns ", paste(keep[cols], collapse = " "),
                  " of ../../../penguins_morph.nex; ambiguous cells as sets]"),
           "BEGIN DATA;",
           sprintf("  DIMENSIONS NTAX=%d NCHAR=%d;", nrow(m), ncol(m)),
           sprintf("  FORMAT DATATYPE=STANDARD MISSING=? GAP=- SYMBOLS=\"%s\";",
                   paste(seq(0, K - 1), collapse = "")),
           "  MATRIX",
           sprintf("  %-30s%s", rownames(m), apply(m, 1, paste, collapse = "")),
           "  ;", "END;")
  WriteLf(file.path(cet, "revbayes", "data", sprintf("morph_%d.nex", K)), function(con) writeLines(out, con))
}
tips <- read.csv(file.path(here, "penguins_tips.csv"))
stopifnot(setequal(tips$taxon, rownames(states)))
WriteLf(file.path(cet, "revbayes", "data", "taxa.tsv"), function(con) {
  write.table(tips[, c("taxon", "min_age", "max_age")], con, sep = "\t", quote = FALSE, row.names = FALSE)
})
constraints <- read.csv(file.path(here, "penguins_constraints.csv"))
stopifnot(nrow(constraints) == 0L)  # none in the source analysis

# ---- Starting tree ------------------------------------------------------------
if (length(args) >= 1L) {
  suppressMessages(library(ape))
  eps <- 0.01
  txt <- paste(readLines(args[[1]], warn = FALSE), collapse = "")
  nwk <- sub(".*?tree [^=]*=\\s*", "", txt)
  nwk <- gsub("\\[[^]]*\\]", "", nwk)
  nwk <- sub(";.*$", ";", nwk)
  tr <- read.tree(text = nwk)
  nTip <- Ntip(tr)
  nAll <- nTip + tr$Nnode
  parent <- integer(nAll)
  parent[tr$edge[, 2]] <- tr$edge[, 1]
  len <- numeric(nAll)
  len[tr$edge[, 2]] <- tr$edge.length
  depth <- node.depth.edgelength(tr)
  info <- tips[match(tr$tip.label, tips$taxon), ]
  stopifnot(!anyNA(info$taxon))
  extant <- info$status == "extant"
  age <- max(depth[which(extant)]) - depth
  age[which(extant)] <- 0
  sa <- !extant & len[seq_len(nTip)] < 1e-6
  changes <- character(0)
  Note <- function(...) changes <<- c(changes, sprintf(...))
  lo <- info$min_age
  hi <- info$max_age
  Clamp <- function(x, i) min(max(x, lo[i]), hi[i])
  for (i in which(!extant & !sa)) {
    new <- Clamp(age[i], i)
    if (abs(new - age[i]) > 1e-9) Note("fossil %s: %.4f -> %.4f", tr$tip.label[i], age[i], new)
    age[i] <- new
  }
  rootNode <- nTip + 1L
  noRootSA <- nzchar(Sys.getenv("CET_PREPARE_NO_ROOT_SA"))
  # Internal nodes, children before parents (by number of edges from the root)
  gen <- integer(nAll)
  pre <- reorder(tr, "cladewise")$edge
  for (i in seq_len(nrow(pre))) gen[pre[i, 2]] <- gen[pre[i, 1]] + 1L
  post <- (nTip + 1L):nAll
  post <- post[order(-gen[post])]
  for (pass in 1:50) {
    changed <- FALSE
    for (v in post) {
      kids <- tr$edge[tr$edge[, 1] == v, 2]
      saKid <- kids[kids <= nTip][sa[kids[kids <= nTip]]]
      other <- setdiff(kids, saKid)
      need <- max(age[other] + eps)
      target <- max(age[v], need)
      if (length(saKid)) {
        i <- saKid
        if ((noRootSA && v == rootNode) || need > hi[i]) {
          sa[i] <- FALSE
          new <- Clamp(min(target, hi[i]) - eps, i)
          target <- max(target, new + eps)
          Note("sampled ancestor %s -> fossil tip at %.4f (node %d at %.4f)",
               tr$tip.label[i], new, v, target)
          age[i] <- new
        } else {
          target <- Clamp(target, i)
          age[i] <- target
        }
      }
      if (abs(target - age[v]) > 1e-9) {
        Note("node %d: %.4f -> %.4f", v, age[v], target)
        age[v] <- target
        changed <- TRUE
      }
    }
    if (!changed) break
  }
  rootAge <- age[rootNode]
  origin <- if (length(args) >= 2L) as.numeric(args[[2]]) else rootAge + 5
  if (!(origin > rootAge)) {
    Note("origin %.4f not above the root (%.4f): set to root + 1", origin, rootAge)
    origin <- rootAge + 1
  }
  tr$edge.length <- age[tr$edge[, 1]] - age[tr$edge[, 2]]
  tr$edge.length[sa[tr$edge[, 2]] & tr$edge[, 2] <= nTip] <- 0
  tr$root.edge <- origin - rootAge
  stopifnot(all(tr$edge.length >= 0))
  outTree <- if (length(args) >= 3L) args[[3]] else file.path(cet, "data", "start-tree.nwk")
  outLog <- if (length(args) >= 3L) {
    sub("\\.nwk$", "-log.txt", outTree)
  } else file.path(cet, "data", "start-tree-log.txt")
  stopifnot(outLog != outTree)
  dir.create(dirname(outTree), recursive = TRUE, showWarnings = FALSE)
  WriteLf(outTree, function(con) writeLines(write.tree(tr, digits = 10), con))
  if (length(args) < 3L) {
    # RevBayes: no root edge; the origin goes in separately
    rbTree <- tr
    rbTree$root.edge <- NULL
    WriteLf(file.path(cet, "revbayes", "data", "start_tree.nwk"), function(con) {
      writeLines(write.tree(rbTree, digits = 10), con)
    })
    WriteLf(file.path(cet, "revbayes", "data", "start_origin.txt"), function(con) {
      writeLines(format(origin, digits = 10), con)
    })
  }
  WriteLf(outLog, function(con) {
    writeLines(c(sprintf("source: %s", args[[1]]),
                 sprintf("root age %.4f, origin %.4f, sampled ancestors %d", rootAge, origin, sum(sa)),
                 changes), con)
  })
  cat(sprintf("Start tree: root %.3f Ma, origin %.3f Ma, %d sampled ancestors, %d changes\n",
              rootAge, origin, sum(sa), length(changes)))
}
