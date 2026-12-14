#!/usr/bin/env bash
# Render every `profiling` issue across the given repos as one markdown ledger.
#   bash digest.sh StratoBayes/StratoBayes-R-package agent-issues/MkPrime ...
# Verdict comes from issue state alone: open = live, closed completed =
# shipped, closed not_planned = refuted. Nothing here is hand-kept.
set -euo pipefail
echo "| repo | # | kind | area | verdict | lever | reopen if |"
echo "|---|--:|---|---|---|---|---|"
for repo in "$@"; do
  page=1
  while :; do
    json=$(gh api "repos/$repo/issues?labels=profiling&state=all&per_page=100&page=$page")
    [ "$(jq length <<<"$json")" -eq 0 ] && break
    jq -r --arg repo "$repo" '
      def field($h): (.body // "") | capture("### " + $h + "\\s+(?<v>[^\\n]+)").v? // "";
      .[] | select(.pull_request | not) |
      [ $repo, (.number|tostring),
        (if (field("Lever kind") | test("^iter")) then "iterations" else "per-iter" end),
        field("Area"),
        (if .state == "open" then "live"
         elif .state_reason == "not_planned" then "refuted" else "shipped" end),
        .title,
        field("Reopen if") ]
      | "| " + join(" | ") + " |"' <<<"$json"
    page=$((page + 1))
  done
done
