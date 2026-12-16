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
# KIT-428 (H10): the calibration table beside pairs.tsv must have the calibration.sha256 of the newest freeze summary (when it wrote one)
printf 'v\ts\nrna\ta\n' > "$base/calibration.tsv"; csha="$(sha256sum "$base/calibration.tsv" | cut -d' ' -f1)"
echo "$sha" > "$base/s/300/pairs.sha256"; echo "$csha" > "$base/s/300/calibration.sha256"
bash "$here/check-frozen.sh" "$base/pairs.tsv" "$sha" "$base/s" > /dev/null 2>&1; check "calibration: the matching committed calibration.tsv passes" $?
printf 'v\ts\nrna\tb\n' > "$base/calibration.tsv"
bash "$here/check-frozen.sh" "$base/pairs.tsv" "$sha" "$base/s" > /dev/null 2>&1; check "calibration: a changed calibration.tsv FAILS" $([ $? = 1 ] && echo 0 || echo 1)
rm -f "$base/calibration.tsv"
bash "$here/check-frozen.sh" "$base/pairs.tsv" "$sha" "$base/s" > /dev/null 2>&1; check "calibration: a missing calibration.tsv FAILS when the freeze summary wrote a calibration.sha256" $([ $? = 1 ] && echo 0 || echo 1)
rm -f "$base/s/300/calibration.sha256" "$base/s/300/pairs.sha256"
# VAL-875 (T3): the freeze rule, mechanically (a throw-away git repository with the same relative paths)
KR=docs/qa/workflow-execution/kit/kit-347
G="git -c user.name=t -c user.email=t@t"
mkrepo() {
  rm -rf "$base/repo"; mkdir -p "$base/repo/$KR/frozen" "$base/repo/docs" "$base/repo/.github/kit347"; cd "$base/repo"; git init -q .
  echo "a" > $KR/lib.R; printf 'file\tsha256\n%s\t%s\n' "$KR/lib.R" "$(sha256sum $KR/lib.R | cut -d' ' -f1)" > $KR/frozen/freeze-manifest.tsv
  printf '| VAL-1 | one | d | s |\n' > docs/methods-decision-ledger.md; echo '{}' > .github/kit347/dispatch.json; printf 'a\tb\n' > $KR/frozen/pairs.tsv
  git add -A; $G commit -q -m freeze; FZ=$(git rev-parse HEAD)
  printf '| VAL-2 | freeze [freeze-commit: %s] | d | s |\n' "$FZ" >> docs/methods-decision-ledger.md; git add -A; $G commit -q -m name
}
runrule() { ( cd "$base/repo" && bash "$here/check-frozen.sh" "$KR/frozen/pairs.tsv" "$sha" "$base/s" . > "$base/rule.out" 2>&1 ); }
mkdir -p "$base/s/300"; cp "$base/pairs.tsv" "$base/repo-pairs" 2>/dev/null
mkrepo; sha="$(sha256sum "$base/repo/$KR/frozen/pairs.tsv" | cut -d' ' -f1)"; echo "$sha" > "$base/s/300/pairs.sha256"
runrule; check "freeze rule: HEAD = the named freeze commit plus an added ledger row passes" $?
cd "$base/repo"; echo '{"mode":"counted"}' > .github/kit347/dispatch.json; printf 'a\tb\n1\t2\n' > $KR/frozen/pairs.tsv; git add -A; $G commit -q -m dispatch
sha="$(sha256sum $KR/frozen/pairs.tsv | cut -d' ' -f1)"; echo "$sha" > "$base/s/300/pairs.sha256"
runrule; check "freeze rule: a later change of dispatch.json and pairs.tsv only passes" $?
cd "$base/repo"; echo "b" > $KR/lib.R; git add -A; $G commit -q -m sneaky
runrule; check "freeze rule: a changed harness file FAILS" $([ $? = 1 ] && echo 0 || echo 1)
mkrepo; cd "$base/repo"; sed -i 's/one/one edited/' docs/methods-decision-ledger.md; git add -A; $G commit -q -m edit; sha="$(sha256sum $KR/frozen/pairs.tsv | cut -d' ' -f1)"; echo "$sha" > "$base/s/300/pairs.sha256"
runrule; check "freeze rule: an edited ledger row FAILS (the ledger may only gain lines)" $([ $? = 1 ] && echo 0 || echo 1)
mkrepo; cd "$base/repo"; sed -i 's/freeze \[freeze-commit: .*\]/freeze [freeze-commit: 0000000000000000000000000000000000000000]/' docs/methods-decision-ledger.md; git add -A; $G commit -q -m bad; sha="$(sha256sum $KR/frozen/pairs.tsv | cut -d' ' -f1)"; echo "$sha" > "$base/s/300/pairs.sha256"
runrule; check "freeze rule: a named commit that is not in the history FAILS" $([ $? = 1 ] && echo 0 || echo 1)
mkrepo; cd "$base/repo"; sed -i '/freeze-commit/d' docs/methods-decision-ledger.md; git add -A; $G commit -q -m none; sha="$(sha256sum $KR/frozen/pairs.tsv | cut -d' ' -f1)"; echo "$sha" > "$base/s/300/pairs.sha256"
runrule; check "freeze rule: no freeze commit named in the ledger FAILS" $([ $? = 1 ] && echo 0 || echo 1)
mkrepo; cd "$base/repo"; printf 'v\ts\n' > $KR/frozen/calibration.tsv; echo '{"mode":"counted"}' > .github/kit347/dispatch.json; git add -A; $G commit -q -m cal; sha="$(sha256sum $KR/frozen/pairs.tsv | cut -d' ' -f1)"; echo "$sha" > "$base/s/300/pairs.sha256"
runrule; check "freeze rule: a later frozen/calibration.tsv is an allowed change" $?
cd "$here"
rm -rf "$base"; [ "$fails" = 0 ] && echo "all ok" || echo "SOME FAILED"; exit $([ "$fails" = 0 ] && echo 0 || echo 1)
