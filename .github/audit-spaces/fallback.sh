#!/bin/bash
# The systemd route where /var/tmp cannot be used: the folder goes to /tmp under a name others can compute. Another user makes it first.
W=/home/runner/audit-fb; mkdir -p "$W/run dir"; id mallory >/dev/null 2>&1 || sudo useradd -m mallory
for r in application monitor; do n=/tmp/msr-$(printf %s "$W/run dir/systemd/$r" | sha256sum | cut -c1-32); sudo -u mallory mkdir -m 777 $n; echo "AUDIT FB planted $n"; done
sudo chmod 755 /var/tmp
MSR_LAUNCHER_PROBE='{"launcher":"systemd","reason":"audit"}' setsid "$MOVED/bin/Rscript" --vanilla packaging/electron/entry.R 4199 "$W/run dir" $$ > $W/log 2>&1 & rp=$!
for i in $(seq 240); do [ "$(curl -s -o /dev/null -w '%{http_code}' http://127.0.0.1:4199/)" = 200 ] && break; sleep .5; done
echo "AUDIT FB $(curl -s -o /dev/null -w '%{http_code}' http://127.0.0.1:4199/) $(grep -h MSR-LAUNCHER $W/log | head -1)"; sudo find /tmp/msr-* -maxdepth 2 -printf 'AUDIT FB %M %u %p\n'
kill -TERM -- -$rp; sleep 5; sudo chmod 1777 /var/tmp; exit 0
