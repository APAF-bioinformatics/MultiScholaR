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
# VAL-875 (V2): .part files are deleted, the marker is written last (also after a secret), the staging uploads the result only with the marker
new; printf 'a\tb\n1\t2\n' > "$R/ok.tsv"; printf 'p101\tx\n' > "$R/units-status.tsv.part"; printf 'p102\tx\n' > "$R/other.tsv.part.1"
bash "$here/withhold.sh" "$R" "$base/done" > /dev/null 2>&1; rc=$?
check "a .part file (a killed write) is deleted, and the marker is written" $([ "$rc" = 0 ] && [ ! -e "$R/units-status.tsv.part" ] && [ ! -e "$R/other.tsv.part.1" ] && [ -f "$base/done" ] && echo 0 || echo 1)
new; printf 'ghp_zzzzzzzz\n' > "$R/leak.txt"
bash "$here/withhold.sh" "$R" "$base/done" > /dev/null 2>&1; rc=$?
check "after a secret: the file is deleted, the step fails, and the marker is still written (the folder is clean)" $([ "$rc" = 1 ] && [ ! -e "$R/leak.txt" ] && [ -f "$base/done" ] && echo 0 || echo 1)
new; printf 'secret\n' > "$R/leak.txt"; printf 'u\t1\n' > "$R/units.tsv"; echo "exit 0" > "$R/driver-exit.txt"
bash "$here/stage-upload.sh" "$R" "$base/done" "$base/up" > /dev/null 2>&1
check "no marker (the filter did not finish): the upload holds only the fixed safe files" $([ ! -e "$base/up/leak.txt" ] && [ -f "$base/up/units.tsv" ] && [ -f "$base/up/driver-exit.txt" ] && [ -f "$base/up/UPLOAD-WITHHELD.txt" ] && echo 0 || echo 1)
new; printf 'a\n' > "$R/fine.txt"; : > "$base/done"
bash "$here/stage-upload.sh" "$R" "$base/done" "$base/up" > /dev/null 2>&1
check "marker present: the whole result folder is staged" $([ -f "$base/up/fine.txt" ] && echo 0 || echo 1)
# workflow level: the console-log loop does not abort a bash -e step on an empty log or a log of patient lines only, and the upload reads the staged folder
wf="$here/../../../../../.github/workflows/kit347-benchmark.yml"
new; snippet="$base/loop.sh"; { echo 'set -e'; awk '/# console logs: lines with a patient key/{f=1;next} f&&/^          for f in/{p=1} p&&/^          done$/{print "done"; exit} p{sub(/^          /,""); print}' "$wf"; echo 'echo survived'; } > "$snippet"
: > "$R/driver-console.log"; mkdir -p "$R/step0"; printf 'design p101 x\n' > "$R/step0/console.log"
out="$(RES="$R" bash "$snippet" 2>&1)"; check "workflow console-log loop: an empty log and an all-patient log do not abort the step (bash -e)" $([ "$out" = survived ] && echo 0 || echo 1)
check "workflow: the upload step reads the staged folder, and the filter step passes the marker" $(grep -q 'path: ${{ runner.temp }}/upload' "$wf" && grep -q 'withhold.sh "$RES" "$RUNNER_TEMP/withhold.done"' "$wf" && grep -q 'stage-upload.sh' "$wf" && echo 0 || echo 1)
[ -n "$KEEP" ] || rm -rf "$base"; [ "$fails" = 0 ] && echo "all ok" || echo "SOME FAILED"; exit $([ "$fails" = 0 ] && echo 0 || echo 1)
