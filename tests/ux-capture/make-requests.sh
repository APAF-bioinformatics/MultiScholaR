#!/bin/bash
# Write one run-tests request per route (journey then control test in that route's job), so the routes run side by side.
# Usage: make-requests.sh <run-tests worktree> <package commit, 40 digits> <name suffix> [route ...]
# The package commit's tree must hold tests/ux-capture/ (see README.md). Commit and push the files it writes.
set -euo pipefail
tree="$1"; commit="$2"; suffix="$3"; shift 3
[[ "$commit" =~ ^[0-9a-f]{40}$ ]] || { echo "package commit must be 40 hex digits" >&2; exit 1; }
routes=("$@")
[ ${#routes[@]} -gt 0 ] || routes=(prot_tmt prot_lfq prot_lfq_fragpipe prot_dia prot_dia_limpa lipid_canonical metab_lc metab_gc
  metab_combined trx_screen integration enrichment enrichment_doubles shell chooser applet ruv_prot ruv_lipid ruv_metab ruv_trx)
for route in "${routes[@]}"; do
  name="ux-capture-${route//_/-}-$suffix"
  (cd "$tree" && .github/run-tests/new-request.sh "$name" > /dev/null)
  extra='["shinytest2","chromote"]'
  [ "$route" != integration ] || extra='["shinytest2","chromote","MOFA2"]'
  controls=1
  [ "$route" != enrichment_doubles ] || controls=0
  jq --arg route "$route" --arg commit "$commit" --argjson extra "$extra" --argjson controls "$controls" '
    def script($mode; $minutes): {path: "tests/ux-capture/run-route.R", args: [$route, $mode],
      env: {MULTISCHOLAR_UX_CAPTURE_DIR: "ux-out"}, out: ("ux-out/" + $route + "/" + $mode), timeout_minutes: $minutes};
    .requested_by = "UX full audit: capture and control test of route \($route)"
    | .label = "ux-capture \($route)"
    | .package_commit = $commit | .base_commit = "none" | .tests = [] | .extra_packages = $extra
    | .scripts = ([script("journey"; 160)] + (if $controls == 1 then [script("controls"; 110)] else [] end))
  ' "$tree/.github/run-tests/requests/$name.json" > "$tree/.github/run-tests/requests/$name.json.tmp"
  mv "$tree/.github/run-tests/requests/$name.json.tmp" "$tree/.github/run-tests/requests/$name.json"
  echo "$name"
done
