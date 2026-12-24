#!/bin/bash
# The packaged entry on the systemd route, as the desktop shell starts it and as the shell stops it. $1 repository
W=/var/tmp/audit-gui; mkdir -p $W; port=4100
look() { echo "AUDIT GUI $1:"; sudo find /var/tmp -maxdepth 3 \( -path '*/msr-*' -o -name 'multischolar-tmp-*' \) -printf '  %M %u %p\n' 2>/dev/null; echo "  (end)"; }
one() { # label, run folder, how to stop, plant
  local root="$W/$2" log="$W/$1.log"; port=$((port+1)); mkdir -p "$root"
  sudo rm -rf /var/tmp/msr-* /var/tmp/multischolar-tmp-*
  if [ "$4" = plant ]; then sudo -u mallory python3 -I /home/mallory/plant.py > "$W/plant.txt" 2>&1 & fi
  MSR_LAUNCHER_PROBE='{"launcher":"systemd","reason":"audit"}' setsid "$MOVED/bin/Rscript" --vanilla packaging/electron/entry.R $port "$root" $$ > "$log" 2>&1 &
  local rp=$! code=000
  for i in $(seq 240); do code=$(curl -s -o /dev/null -w '%{http_code}' http://127.0.0.1:$port/); [ "$code" = 200 ] && break; sleep 0.5; done
  echo "AUDIT GUI [$1] answered $code; $(grep -h MSR-LAUNCHER "$log" | head -1)"
  local slice=$(grep -oh 'multischolarwfx[a-f0-9]*\.slice' "$log" | head -1) stem; stem="${slice%.slice}"
  look "[$1] running"
  if [ "$4" = plant ]; then sleep 20; cat "$W/plant.txt"; sudo find /var/tmp/msr-* -maxdepth 2 -printf 'AUDIT PLANT   %M %u %p\n'; for d in /var/tmp/multischolar-tmp-*; do echo "AUDIT PLANT other user on $d: $(sudo -u mallory ls "$d" 2>&1 | head -1) / $(sudo -u mallory mkdir "$d/x" 2>&1 | head -1)"; done; 
    p=$(systemctl --user show -p MainPID --value "$stem-controller.service"); echo "AUDIT PLANT the application (pid $p) has TMPDIR $(tr '\0' '\n' < /proc/$p/environ | grep ^TMPDIR)"; fi
  if [ "$3" = slice ]; then systemctl --user stop "$slice"; else systemctl --user kill -s INT "$stem-controller.service"; fi
  sleep 6; kill -TERM -- -$rp 2>/dev/null; sleep 3
  ls "$root"/systemd | grep -c . ; [ -e "$root/systemd/application-monitor-done.rds" ] && echo "AUDIT GUI [$1] the application's own close ran"
  look "[$1] after stop ($3)"
}
one space-slice "run dir" slice
one space-graceful "run dir 2" graceful
one plain-graceful "run-plain" graceful
sudo useradd -m mallory; sudo install -m 0644 ci/.github/audit-spaces/plant.py /home/mallory/plant.py; sudo chmod 755 /home/mallory
one space-planted "run dir 3" slice plant
exit 0
