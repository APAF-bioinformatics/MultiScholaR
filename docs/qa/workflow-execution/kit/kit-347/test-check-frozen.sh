#!/usr/bin/env bash
# KIT-347: check-frozen.sh can fail (run: bash test-check-frozen.sh).
here="$(cd "$(dirname "$0")" && pwd)"; base="${RUNNER_TEMP:-$here}/k347-frozen-test"; fails=0
check() { if [ "$2" = 0 ]; then echo "ok    $1"; else echo "FAIL  $1"; fails=$((fails+1)); fi; }
rm -rf "$base"; mkdir -p "$base/s/100" "$base/s/200" "$base/s/300"; printf 'a\tb\n1\t2\n' > "$base/pairs.tsv"; sha="$(sha256sum "$base/pairs.tsv" | cut -d' ' -f1)"
echo "old" > "$base/s/100/pairs.sha256"; echo "$sha" > "$base/s/200/pairs.sha256"
bash "$here/check-frozen.sh" "$base/pairs.tsv" "$sha" "$base/s" > /dev/null 2>&1; check "the newest summary with a pairs.sha256 governs; an older differing one is ignored; a summary without one is skipped" $?
echo "other" > "$base/s/200/pairs.sha256"
bash "$here/check-frozen.sh" "$base/pairs.tsv" "$sha" "$base/s" > /dev/null 2>&1; check "a newest summary with a different sha FAILS" $([ $? = 1 ] && echo 0 || echo 1)
echo "$sha" > "$base/s/200/pairs.sha256"
bash "$here/check-frozen.sh" "$base/pairs.tsv" "deadbeef" "$base/s" > /dev/null 2>&1; check "a typed sha that differs from the file FAILS" $([ $? = 1 ] && echo 0 || echo 1)
rm -rf "$base/s/100" "$base/s/200"
bash "$here/check-frozen.sh" "$base/pairs.tsv" "$sha" "$base/s" > /dev/null 2>&1; check "no summary holding a pairs.sha256 FAILS" $([ $? = 1 ] && echo 0 || echo 1)
rm -rf "$base"; [ "$fails" = 0 ] && echo "all ok" || echo "SOME FAILED"; exit $([ "$fails" = 0 ] && echo 0 || echo 1)
