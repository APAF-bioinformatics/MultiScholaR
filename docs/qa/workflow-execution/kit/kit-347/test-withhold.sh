#!/usr/bin/env bash
# KIT-347: withhold.sh can fail (run: bash test-withhold.sh). Every case builds a result folder and checks what the upload would hold.
here="$(cd "$(dirname "$0")" && pwd)"; base="${RUNNER_TEMP:-$here}/k347-withhold-test"; fails=0
check() { if [ "$2" = 0 ]; then echo "ok    $1"; else echo "FAIL  $1"; fails=$((fails+1)); fi; }
new() { rm -rf "$base"; mkdir -p "$base/res"; R="$base/res"; }
new; printf 'unit\tstatus\nu1\tcompleted\nu2\tfast_limpa_dpc failed\n' > "$R/units-status.tsv"; printf 'a\nfastduckdb here\n' > "$R/other.log"
bash "$here/withhold.sh" "$R" > /dev/null; rc=$?
check "engine names: a status table is redacted, not deleted (both unit rows kept)" $([ "$rc" = 0 ] && [ "$(wc -l < "$R/units-status.tsv")" = 3 ] && ! grep -qi 'limpa' "$R/units-status.tsv" && echo 0 || echo 1)
check "engine names: another file is withheld" $([ ! -e "$R/other.log" ] && echo 0 || echo 1)
new; printf 'unit\tx\nu1\tGITHUB token ghp_abcdefgh\n' > "$R/tokenfile.tsv"; printf 'ok\n' > "$R/fine.txt"
bash "$here/withhold.sh" "$R" > /dev/null 2>&1; rc=$?
check "a token-like file is deleted AND the step fails" $([ "$rc" = 1 ] && [ ! -e "$R/tokenfile.tsv" ] && [ -e "$R/fine.txt" ] && echo 0 || echo 1)
new; printf 'x\nsecretvalue12345\n' > "$R/leak.txt"
STRING_API_KEY=secretvalue12345 bash "$here/withhold.sh" "$R" > /dev/null 2>&1; rc=$?
check "the STRING key's value is deleted and the step fails" $([ "$rc" = 1 ] && [ ! -e "$R/leak.txt" ] && echo 0 || echo 1)
new; printf 'p101\tx\n' > "$R/patients.tsv"; printf 'a\tb\n1\t2\n' > "$R/clean.tsv"
bash "$here/withhold.sh" "$R" > /dev/null 2>&1; rc=$?
check "patient rows: the file is withheld, a clean table stays, exit 0" $([ "$rc" = 0 ] && [ ! -e "$R/patients.tsv" ] && [ -e "$R/clean.tsv" ] && echo 0 || echo 1)
new; printf 'fastduckdb and ghp_zzzzzzzz\n' > "$R/both.txt"
bash "$here/withhold.sh" "$R" > /dev/null 2>&1; rc=$?
check "a file with both an engine name and a token is gone and the step fails" $([ "$rc" = 1 ] && [ ! -e "$R/both.txt" ] && echo 0 || echo 1)
rm -rf "$base"; [ "$fails" = 0 ] && echo "all ok" || echo "SOME FAILED"; exit $([ "$fails" = 0 ] && echo 0 || echo 1)
