#!/bin/bash
# Usage: run-group.sh <scenario|script:scenario> ... ; keeps only those named in plan.txt's linux line.
set -u
here="$(cd "$(dirname "$0")" && pwd)"
plan="$(sed -n 's/^linux: *//p' "$here/plan.txt")"
for item in "$@"; do
  case " $plan " in *" $item "*) ;; *) echo "not in the plan: $item"; continue ;; esac
  script=scenarios.js; name="$item"; case "$item" in l1*) script=install.js ;; esac
  echo "=============== $item"
  source "$here/display.sh" 1920 1080
  if [ "$item" = offline ]; then
    # its own folder, so that it cannot overwrite the online run's files
    mkdir -p "$UX_OUT/offline"
    sudo -E unshare --net -- bash -c 'ip link set lo up && exec sudo -E -u "$0" env PATH="$1" HOME="$2" UX_OUT="$5" UX_OFFLINE=1 UX_MINUTES=20 timeout -k 10 1300 dbus-run-session -- "$3" "$4/scenarios.js" full' \
      "$(id -un)" "$PATH" "$HOME" "$(command -v node)" "$here" "$UX_OUT/offline" || echo "$item ended with $?"
  else
    timeout -k 10 1500 dbus-run-session -- node "$here/$script" "$name" || echo "$item ended with $?"
  fi
done
