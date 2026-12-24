#!/bin/bash
# Usage: attempt.sh <n> <route>. Takes the newest driver from the branch (waiting until its revision is at least n), runs
# the route in the installed application, and asks for another attempt only if the driver itself did not finish.
n="$1"; route="$2"
here="$GITHUB_WORKSPACE/.github/ux-desktop"
wait_min=45; [ "$n" -gt 1 ] && wait_min=30
end=$(( $(date +%s) + wait_min * 60 ))
while :; do
  git -C "$GITHUB_WORKSPACE" fetch -q origin "$GITHUB_REF_NAME" && rev="$(git -C "$GITHUB_WORKSPACE" show "FETCH_HEAD:.github/ux-desktop/driver-rev" 2>/dev/null)"
  [ "${rev:-0}" -ge "$n" ] && break
  [ "$(date +%s)" -ge "$end" ] && { echo "no driver revision $n within $wait_min min"; echo "again=false" >> "$GITHUB_OUTPUT"; exit 0; }
  sleep 30
done
git -C "$GITHUB_WORKSPACE" checkout -q FETCH_HEAD -- .github/ux-desktop
export UX_OUT="$GITHUB_WORKSPACE/ux-out/a$n"; mkdir -p "$UX_OUT"
[ "${RUNNER_OS}" = Windows ] && UX_OUT="$(cygpath -w "$UX_OUT")"
echo "attempt $n of $route, driver revision $rev, commit $(git -C "$GITHUB_WORKSPACE" rev-parse --short FETCH_HEAD)"
if [ "$RUNNER_OS" = Linux ]; then
  source "$here/display.sh" 1920 1080
  timeout -k 10 2500 dbus-run-session -- node "$here/routes.js" "$route" || echo "ended with $?"
else
  timeout -k 10 2500 node "$here/routes.js" "$route" || echo "ended with $?"
fi
if [ -f "$GITHUB_WORKSPACE/ux-out/a$n/DONE" ]; then echo "again=false" >> "$GITHUB_OUTPUT"; else echo "again=true" >> "$GITHUB_OUTPUT"; fi
exit 0
