#!/bin/bash
# Usage: attempt.sh <n> <route>. driver-rev: line 1 the driver's revision, line 2 the "route:OS" jobs to run again.
n="$1"; route="$2"
here="$GITHUB_WORKSPACE/.github/ux-desktop"
wait_min=45; [ "$n" -gt 1 ] && wait_min=30
end=$(( $(date +%s) + wait_min * 60 ))
while :; do
  git -C "$GITHUB_WORKSPACE" fetch -q origin "$GITHUB_REF_NAME"
  file="$(git -C "$GITHUB_WORKSPACE" show FETCH_HEAD:.github/ux-desktop/driver-rev 2>/dev/null)"
  rev="$(echo "$file" | sed -n 1p)"
  [ "${rev:-0}" -ge "$n" ] && break
  [ "$(date +%s)" -ge "$end" ] && { echo "no driver revision $n within $wait_min min"; echo "again=false" >> "$GITHUB_OUTPUT"; exit 0; }
  sleep 30
done
if [ "$n" -gt 1 ]; then
  case " $(echo "$file" | sed -n 2p) " in *" $route:$RUNNER_OS "*) ;; *) echo "no further attempt asked for"; echo "again=false" >> "$GITHUB_OUTPUT"; exit 0 ;; esac
fi
git -C "$GITHUB_WORKSPACE" checkout -q FETCH_HEAD -- .github/ux-desktop
export UX_OUT="$GITHUB_WORKSPACE/ux-out/a$n"; mkdir -p "$UX_OUT"
[ "$RUNNER_OS" = Windows ] && UX_OUT="$(cygpath -w "$UX_OUT")"
echo "attempt $n of $route, driver revision $rev, commit $(git -C "$GITHUB_WORKSPACE" rev-parse --short FETCH_HEAD)"
if [ "$RUNNER_OS" = Linux ]; then
  source "$here/display.sh" 1920 1080
  SAMPLE_OUT="$UX_OUT/scratch-peaks.txt" python3 -I "$GITHUB_WORKSPACE/.github/audit-spaces/sample.py" &
  sampler=$!
  timeout -k 10 2500 dbus-run-session -- node "$here/routes.js" "$route" || echo "ended with $?"
  sleep 8; kill $sampler; sed 's/^/AUDIT SAMPLE /' "$UX_OUT/scratch-peaks.txt"
  sudo find /var/tmp/multischolar-tmp-* /tmp/Rtmp* -maxdepth 2 -printf 'AUDIT LEFT %M %u %s %p\n' 2>/dev/null | head -40
  (cd "$UX_WORK/projects" && find . -type f -size -200M -print0 | sort -z | xargs -0 sha256sum) > "$UX_OUT/hashes.txt"; sed 's/^/AUDIT HASH /' "$UX_OUT/hashes.txt" | grep -vE '\.(rds|lock)$|/\.workflow-(entities|export)/' | head -900
else
  timeout -k 10 2500 node "$here/routes.js" "$route" || echo "ended with $?"
fi
echo "again=true" >> "$GITHUB_OUTPUT"
exit 0
