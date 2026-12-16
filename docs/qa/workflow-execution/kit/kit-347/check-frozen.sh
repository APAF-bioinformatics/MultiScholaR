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
# KIT-428 (H10): when the newest freeze summary wrote a calibration.sha256, the committed frozen/calibration.tsv (beside pairs.tsv) must have it
if [ -s "$dir/$gov/calibration.sha256" ]; then
  cal="$(dirname "$f")/calibration.tsv"
  test -s "$cal" || { echo "::error::frozen/calibration.tsv is not committed, the freeze run wrote a calibration.sha256"; exit 1; }
  calgot="$(sha256sum "$cal" | cut -d' ' -f1)"
  test "$(tr -d '[:space:]' < "$dir/$gov/calibration.sha256")" = "$calgot" || { echo "::error::frozen/calibration.tsv has sha256 $calgot, run $gov wrote a different calibration.sha256"; exit 1; }
  echo "frozen calibration: sha256 $calgot"
fi

# VAL-875 (T3): the freeze rule of VAL-867 (3), checked mechanically when a repo root is the 4th argument (the workflow passes .)
# The freeze commit is named in ONE place: the last "[freeze-commit: <40 hex>]" in docs/methods-decision-ledger.md at HEAD (a row added in the
# commit after the freeze, because a commit cannot name itself). Then: it is an ancestor of HEAD; the files that differ between it and HEAD are
# only dispatch.json, frozen/pairs.tsv and the ledger; the ledger diff only ADDS lines; and every file of frozen/freeze-manifest.tsv still has its sha256.
[ -n "${4:-}" ] || exit 0   # without a repo root only the pairs.sha256 part runs (unit tests)
repo="$4"; K=docs/qa/workflow-execution/kit/kit-347; LEDGER=docs/methods-decision-ledger.md
fz="$(grep -o '\[freeze-commit: [0-9a-f]\{40\}\]' "$repo/$LEDGER" | tail -n 1 | grep -o '[0-9a-f]\{40\}')"
test -n "$fz" || { echo "::error::no [freeze-commit: <sha>] in the ledger"; exit 1; }
git -C "$repo" merge-base --is-ancestor "$fz" HEAD 2>/dev/null || { echo "::error::the named freeze commit $fz is not an ancestor of HEAD"; exit 1; }
extra="$(git -C "$repo" diff --name-only "$fz" HEAD | grep -v -x -e ".github/kit347/dispatch.json" -e "$K/frozen/pairs.tsv" -e "$K/frozen/calibration.tsv" -e "$LEDGER")"
test -z "$extra" || { echo "::error::files changed since the freeze commit $fz (only dispatch.json, frozen/pairs.tsv, frozen/calibration.tsv and the ledger may): $(echo $extra)"; exit 1; }
dels="$(git -C "$repo" diff --numstat "$fz" HEAD -- "$LEDGER" | cut -f2)"
test -z "$dels" || test "$dels" = 0 || { echo "::error::the ledger lost or changed $dels line(s) since the freeze commit (it may only gain lines)"; exit 1; }
while IFS=$'\t' read -r file sha; do
  [ "$file" = file ] && continue
  test "$(sha256sum "$repo/$file" 2>/dev/null | cut -d' ' -f1)" = "$sha" || { echo "::error::$file does not have the sha256 of the freeze manifest"; exit 1; }
done < "$repo/$K/frozen/freeze-manifest.tsv"
echo "freeze rule: HEAD differs from freeze commit $fz only in dispatch.json, pairs.tsv and added ledger lines; the manifest holds"
