#!/usr/bin/env bash
# KIT-437 Series C (VAL-47): bash stage-aggregate.sh <result dir> <upload dir>
# A positive copy: the upload holds exactly the listed aggregate files (measurement tables, runner.txt, input sha256 list, step-0 count tables,
# units-status.tsv, the files a VAL-54 re-dispatch needs, the design summary) and nothing else. The copy is then checked: a token-like text,
# an internal engine name or a patient key in any copied file deletes that file and fails the step; a file not on the list fails it.
RES="${1:?result dir}"; UP="${2:?upload dir}"
rm -rf "$UP"; mkdir -p "$UP/step0" "$UP/measurement"
cp_if() { [ -f "$RES/$1" ] && cp "$RES/$1" "$UP/$2"; return 0; }
for f in runner.txt units.tsv units-status.tsv unfinished-units.txt driver-exit.txt input-hashes.tsv; do cp_if "$f" "$f"; done
cp_if unit-design.tsv unit-design.tsv
for f in step0-checks.tsv analysis-set-counts.tsv features-per-view.tsv all-set-counts.tsv all-set-cross.tsv; do cp_if "step0/$f" "step0/$f"; done
for f in measurement-unit.tsv measurement-steps.tsv; do cp_if "measurement/$f" "measurement/$f"; done
bad=0
while IFS= read -r f; do
  [ -n "$f" ] || continue
  rm -f "$f"; echo "withheld (token-like text, an engine name or a patient key): ${f#"$UP"/}"; bad=1
done < <(grep -rlE -i 'ghp_|github_pat_|gho_|Bearer |STRING_API_KEY=|fast_?duckdb|fast_?limpa_?dpc|(^|[^a-z0-9])p[0-9]{3}([^0-9]|$)' "$UP" 2>/dev/null)
while IFS= read -r f; do
  case "${f#"$UP"/}" in
    runner.txt|units.tsv|units-status.tsv|unfinished-units.txt|driver-exit.txt|input-hashes.tsv|unit-design.tsv|step0/step0-checks.tsv|step0/analysis-set-counts.tsv|step0/features-per-view.tsv|step0/all-set-counts.tsv|step0/all-set-cross.tsv|measurement/measurement-unit.tsv|measurement/measurement-steps.tsv) ;;
    *) rm -f "$f"; echo "not on the list: ${f#"$UP"/}"; bad=1 ;;
  esac
done < <(find "$UP" -type f)
find "$UP" -type d -empty -delete 2>/dev/null
find "$UP" -type f | sed "s#^$UP/##" | sort
[ "$bad" = 0 ] || { echo "::error::the staged upload held a file that is not allowed; it was deleted"; exit 1; }
exit 0
