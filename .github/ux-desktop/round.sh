#!/bin/bash
# Usage: round.sh <n> <job>. Runs round n of this job in queue.json; waits for it when it is not there yet.
n="$1"; job="$2"
here="$GITHUB_WORKSPACE/.github/ux-desktop"
os=linux; [ "$RUNNER_OS" = Windows ] && os=windows
end=$(( $(date +%s) + 3600 ))
while :; do
  git -C "$GITHUB_WORKSPACE" fetch -q origin "$GITHUB_REF_NAME"
  round="$(git -C "$GITHUB_WORKSPACE" show FETCH_HEAD:.github/ux-desktop/queue.json | jq -r ".$os[\"$job\"][$((n - 1))] | if type == \"array\" then join(\" \") else (. // \"\") end" | tr -d '\r')"
  [ -n "$round" ] && break
  [ "$(date +%s)" -ge "$end" ] && round=end && break
  sleep 45
done
if [ "$round" = end ]; then echo "no further round"; echo "again=false" >> "$GITHUB_OUTPUT"; exit 0; fi
git -C "$GITHUB_WORKSPACE" checkout -q FETCH_HEAD -- .github/ux-desktop
echo "round $n of $os $job: $round (driver $(git -C "$GITHUB_WORKSPACE" rev-parse --short FETCH_HEAD))"
for s in $round; do
  export UX_OUT="$GITHUB_WORKSPACE/ux-out/r$n/$s"; mkdir -p "$UX_OUT"
  export UX_WORK="$RUNNER_TEMP/uxwork/r$n-$s"; mkdir -p "$UX_WORK"
  if [ "$os" = windows ]; then
    UX_OUT="$(cygpath -w "$UX_OUT")"; UX_WORK="$(cygpath -w "$UX_WORK")"
    timeout -k 10 5400 node "$here/inst.js" "$s" || echo "$s ended with $?"
  else
    case "$s" in *small) size="1024 768" ;; *) size="1920 1080" ;; esac # -small: the screen of a small laptop
    source "$here/display.sh" $size
    timeout -k 10 5400 dbus-run-session -- node "$here/inst.js" "$s" || echo "$s ended with $?"
  fi
done
echo "again=true" >> "$GITHUB_OUTPUT"
exit 0
