#!/bin/bash
# /var/tmp that is noexec, full, without free entries, or not writable: a real step in a spaced project (plain launcher).
O=/home/runner/audit-disk; mkdir -p $O; P=ci/.github/audit-spaces; R() { "$MOVED/bin/Rscript" --vanilla "$@" 2>&1 | grep -E 'AUDIT|rror'; }
sudo mount -t tmpfs -o size=200m,mode=1777,noexec tmpfs /var/tmp; echo "AUDIT DISK noexec:"; R $P/steps.R "$GITHUB_WORKSPACE" $O/noexec space
AUDIT_LABELS='space 1' R $P/mofa.R "$GITHUB_WORKSPACE" $O/noexec-mofa | grep -E 'complete|FAILED|ERROR|scratch'
sudo umount /var/tmp
sudo mount -t tmpfs -o size=1m,mode=1777 tmpfs /var/tmp; head -c 2m /dev/zero > /var/tmp/fill 2>/dev/null; df /var/tmp | sed 's/^/AUDIT DISK full: /'; R $P/steps.R "$GITHUB_WORKSPACE" $O/full space
AUDIT_LABELS='space 1' R $P/mofa.R "$GITHUB_WORKSPACE" $O/full-mofa | grep -E 'complete|FAILED|ERROR|scratch'
sudo umount /var/tmp
sudo mount -t tmpfs -o size=60m,mode=1777 tmpfs /var/tmp; R $P/fill.R "$GITHUB_WORKSPACE" $O/fill; sudo umount /var/tmp
for n in 1 2 3 4; do sudo mount -t tmpfs -o size=1m,nr_inodes=$n,mode=1777 tmpfs /var/tmp; echo "AUDIT DISK $n entries in all:"; R $P/steps.R "$GITHUB_WORKSPACE" $O/in$n space; sudo umount /var/tmp; done
sudo mount -t tmpfs -o size=1m,mode=0755 tmpfs /var/tmp; echo "AUDIT DISK not writable:"; R $P/steps.R "$GITHUB_WORKSPACE" $O/ro space; sudo umount /var/tmp
exit 0
