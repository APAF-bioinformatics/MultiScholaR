#!/bin/bash
# $1 repository; TERM and KILL as the installed application sends them (to R's process group), quit, and session close.
W=/var/tmp/audit-hard; mkdir -p $W
for folder in "plain" "with space"; do for how in close quit TERM KILL; do
  out="$W/$how-${folder// /_}.txt"
  AUDIT_END=$how setsid "$MOVED/bin/Rscript" --vanilla ci/.github/audit-spaces/holder.R "$1" "$W/${folder/plain/plain-$how}/${how}" "$out" > "$W/log" 2>&1 &
  for i in $(seq 300); do [ -s "$out" ] && break; sleep 0.5; done
  mapfile -t v < "$out"; echo "AUDIT HARD [$folder] $how: pid ${v[0]} session ${v[1]} scratch ${v[2]}"
  case $how in TERM|KILL) kill -$how -- -"$(ps -o pgid= -p "${v[0]}" | tr -d ' ')";; esac
  sleep 8; grep AUDIT "$W/log"
  echo "AUDIT HARD [$folder] $how: R alive $(kill -0 "${v[0]}" 2>/dev/null && echo yes || echo no), worker alive $(kill -0 "${v[3]}" 2>/dev/null && echo yes || echo no), session folder left $([ -d "${v[1]}" ] && echo yes || echo no), scratch left $([ -d "${v[2]}" ] && echo yes || echo no)"
  ls -A "${v[2]}" 2>/dev/null | sed "s/^/AUDIT HARD   holds /"; kill -9 "${v[3]}" 2>/dev/null
done; done
echo "AUDIT SWEEP before: $(ls -d /var/tmp/multischolar-tmp-* 2>/dev/null | wc -l) private folders"
sleep 2; "$MOVED/bin/Rscript" --vanilla -e 'r <- MultiScholaR:::sweepWorkflowPrivateScratch(age = 0); cat("AUDIT SWEEP removed", length(r), "\n")'
echo "AUDIT SWEEP after: $(ls -d /var/tmp/multischolar-tmp-* 2>/dev/null | wc -l) private folders"
