#!/usr/bin/env bash
# KIT-347 matrix stage (VAL-870, W11): bash check-frozen.sh <pairs.tsv> <typed sha256> <dir of downloaded summaries, one folder per run id>
# The committed pairs.tsv must have the typed sha256, and the sha256 the NEWEST freeze summary wrote (the highest run id holding a
# pairs.sha256 governs; older freeze summaries in prior_runs, and summaries without a pairs.sha256, are ignored).
f="${1:?pairs.tsv}"; typed="${2:-}"; dir="${3:?summaries dir}"
test -s "$f" || { echo "::error::frozen/pairs.tsv is not committed, run the freeze stage first"; exit 1; }
test -n "$typed" || { echo "::error::pairs_sha256 (printed by the freeze run) is required in the matrix stage"; exit 1; }
got="$(sha256sum "$f" | cut -d' ' -f1)"
test "$got" = "$typed" || { echo "::error::frozen/pairs.tsv has sha256 $got, the freeze run printed $typed"; exit 1; }
gov=""
for id in $(ls "$dir" 2>/dev/null | grep -E '^[0-9]+$' | sort -rn); do
  if [ -s "$dir/$id/pairs.sha256" ]; then gov="$id"; break; fi
done
test -n "$gov" || { echo "::error::no run in prior_runs holds a freeze summary with pairs.sha256"; exit 1; }
test "$(tr -d '[:space:]' < "$dir/$gov/pairs.sha256")" = "$got" || { echo "::error::run $gov (the newest freeze summary) wrote a different pairs.sha256 than the committed file"; exit 1; }
echo "frozen pairs: sha256 $got, governed by freeze run $gov"
