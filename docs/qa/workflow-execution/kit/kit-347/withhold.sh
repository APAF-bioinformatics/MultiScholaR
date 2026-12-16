#!/usr/bin/env bash
# KIT-347 upload filter (VAL-870, D13/W5): bash withhold.sh <result dir>   (STRING_API_KEY, when set, is searched for as a value)
# Every flagged file is dealt with BEFORE the step can fail, so the upload (which runs after a failure) never holds one:
# 1. token-like text or the key's value: the file is deleted and the step will fail;
# 2. files naming the internal packages or holding patient rows are deleted, except the status tables, whose engine names are
#    redacted in place (a deleted status table would drop the units it records).
# Exit 0 = clean, 1 = a secret was found (the files are already deleted).
RES="${1:?result dir}"; MARK="${2:-}"
find "$RES" -name "*.part*" -delete 2>/dev/null   # a write killed half way leaves a .part file (an unfiltered name)
STATUS_TABLES='^(units-status|unit-results|steps|hook-errors|prot-enrichment-status|trx-enrichment-status|design-record|service-versions|service-downloads)\.tsv$'
withheld() { echo "$1" | tee -a "$RES/withheld.txt"; }
bad=0
while IFS= read -r f; do
  [ -n "$f" ] || continue
  rm -f "$f"; withheld "withheld (token-like text): ${f#"$RES"/}"; bad=1
done < <(grep -rlE 'ghp_|github_pat_|gho_|Bearer |STRING_API_KEY=[A-Za-z0-9]' "$RES" --exclude=withheld.txt 2>/dev/null)
if [ -n "${STRING_API_KEY:-}" ]; then
  while IFS= read -r f; do
    [ -n "$f" ] || continue
    rm -f "$f"; withheld "withheld (the STRING key's value): ${f#"$RES"/}"; bad=1
  done < <(grep -rlF -- "$STRING_API_KEY" "$RES" --exclude=withheld.txt 2>/dev/null)
fi
while IFS= read -r f; do
  [ -n "$f" ] || continue
  if [[ "$(basename "$f")" =~ $STATUS_TABLES ]]; then
    sed -i -E 's/fast_?duckdb|fast_?limpa_?dpc/[engine]/gI' "$f"; withheld "redacted (engine names): ${f#"$RES"/}"
  else rm -f "$f"; withheld "withheld: ${f#"$RES"/}"; fi
done < <(grep -rlE -i 'fast_?duckdb|fast_?limpa_?dpc' "$RES" --exclude=withheld.txt 2>/dev/null)
while IFS= read -r f; do
  [ -n "$f" ] || continue
  rm -f "$f"; withheld "withheld (patient rows): ${f#"$RES"/}"
done < <(grep -rliE '^p[0-9]{3}[[:space:]]' "$RES" --include='*.tsv' 2>/dev/null)
[ -z "$MARK" ] || : > "$MARK"   # written last: every filter has run, flagged files are gone (also when a secret was found)
[ "$bad" = 0 ] || { echo "::error::token-like text was in the result; the files are deleted, the step fails"; exit 1; }
exit 0
