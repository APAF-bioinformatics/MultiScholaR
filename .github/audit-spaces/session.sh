#!/bin/bash
# Private folders: rights, second user, planted folders and links, two sessions, a suspended session, the cleaner, a network disk.
R="$MOVED/bin/Rscript --vanilla"; R() { "$MOVED/bin/Rscript" --vanilla "$@"; }
P=ci/.github/audit-spaces; W=/var/tmp/audit-s; mkdir -p $W; say() { echo "AUDIT S $*"; }
id mallory >/dev/null 2>&1 || sudo useradd -m mallory
start() { R $P/session.R $W/$1 > $W/$1.log 2>&1 & for i in $(seq 200); do [ -s $W/$1 ] && break; sleep .3; done; mapfile -t v < $W/$1; eval "$1_pid=${v[0]} $1_p='${v[1]}' $1_s='${v[2]}'"; say "session $1: ${v[*]}"; }
start A; start B
sudo stat -c 'AUDIT S rights %A %U %n' "$A_p" "$A_p/.owner.lock" "$A_s" "$A_s/table.tsv"
for c in "ls -la $A_p" "cat $A_s/table.tsv" "cat $A_p/.owner.lock" "mkdir $A_p/x" "mv $A_p /var/tmp/moved" "rmdir $A_p" "ls /proc/$A_pid/cwd"; do say "other user: $c -> $(sudo -u mallory sh -c "$c" 2>&1 | head -2 | tr '\n' ' ')"; done
# bait for the sweep: folders and links under this user's name pattern, made by the other user
mkdir -p $HOME/victim; echo keep > $HOME/victim/keep.txt
U=$(id -u); sudo -u mallory mkdir -m 777 /var/tmp/multischolar-tmp-$U-bait; sudo -u mallory ln -s $HOME/victim /var/tmp/multischolar-tmp-$U-bait/link
sudo -u mallory ln -s $HOME/victim /var/tmp/multischolar-tmp-$U-link; sudo -u mallory touch /var/tmp/multischolar-tmp-$U-file
sudo -u mallory touch -d '2 hours ago' /var/tmp/multischolar-tmp-$U-bait; sudo -u mallory touch -h -d '2 hours ago' /var/tmp/multischolar-tmp-$U-link
# own old folder that holds a link to a folder of mine: only the link may go
mkdir -m 700 /var/tmp/multischolar-tmp-$U-old; ln -s $HOME/victim /var/tmp/multischolar-tmp-$U-old/link
kill -STOP $B_pid; sleep 3
R $P/sweep.R 0; say "A lives $([ -f "$A_s/table.tsv" ] && echo yes || echo NO), suspended B lives $([ -f "$B_s/table.tsv" ] && echo yes || echo NO), victim $(cat $HOME/victim/keep.txt)"
ls -la /var/tmp | grep multischolar-tmp | sed 's/^/AUDIT S   /'
kill -CONT $B_pid; kill -TERM $A_pid; sleep 2
say "after TERM of A: $(sudo ls -lad "$A_p" "$A_s" | tr '\n' ' ') other user: $(sudo -u mallory cat $A_s/table.tsv 2>&1)"
R $P/sweep.R 60; say "A left after a sweep within 60 s: $([ -d "$A_p" ] && echo yes || echo no)"
R $P/sweep.R 0; say "A left after a sweep: $([ -d "$A_p" ] && echo yes || echo no); B lives $([ -f "$B_s/table.tsv" ] && echo yes || echo NO)"
# a session that runs steps while the cleaner deletes what was not touched for 5 s, and other sessions sweep
start C; touch $W/C.step; mkdir -p $W/conf; echo 'e /var/tmp/multischolar-tmp-* 0700 - - 5s' > $W/conf/c.conf
for i in 1 2 3 4; do sleep 4; sudo systemd-tmpfiles --clean $W/conf/c.conf; R $P/sweep.R 0; done; say "C with steps, cleaner and sweeps: folder $([ -d "$C_p" ] && echo lives || echo GONE), lock file $([ -f "$C_p/.owner.lock" ] && echo there || echo missing)"
rm -f "$C_p/.owner.lock"; sleep 2; R $P/sweep.R 0; say "C after its lock file was deleted and a step came: $([ -d "$C_p" ] && echo lives || echo GONE)"; kill $C_pid
# the system's cleaner: everything not touched for 5 s goes; the default is 30 days
sleep 8; mkdir -p $W/conf; echo 'e /var/tmp/multischolar-tmp-* 0700 - - 5s' > $W/conf/a.conf
echo "$(( RANDOM ))" > "$B_s/fresh.tsv"; say "cleaner setting of this system: $(grep -h '/var/tmp' /usr/lib/tmpfiles.d/*.conf | tr '\n' ';')"
sudo systemd-tmpfiles --clean $PWD/$W/conf/a.conf 2>&1 || sudo systemd-tmpfiles --clean $W/conf/a.conf
say "after the cleaner: $(sudo find "$B_p" -printf '%P ' 2>&1)"
echo "$(( RANDOM ))" > "$B_s/fresh2.tsv" 2>/dev/null
R $P/sweep.R 0; say "live B after the cleaner and another session's sweep: $([ -d "$B_s" ] && echo present || echo GONE)"
kill $B_pid
# a network disk as the shared parent
sudo apt-get install -y -qq nfs-kernel-server > /dev/null 2>&1; sudo mkdir -p /srv/n /mnt/n1 /mnt/n2; sudo chmod 1777 /srv/n
echo '/srv/n 127.0.0.1(rw,sync,no_subtree_check,insecure)' | sudo tee /etc/exports > /dev/null; sudo exportfs -ra; sudo systemctl restart nfs-kernel-server
sudo mount -t nfs4 -o nosharecache 127.0.0.1:/srv/n /mnt/n1 && sudo mount -t nfs4 -o nosharecache 127.0.0.1:/srv/n /mnt/n2 && {
  R -e 'f <- MultiScholaR:::workflowNewScratchFolder("/mnt/n1"); writeLines("x", file.path(f, "t")); writeLines(f, "/var/tmp/audit-s/N"); Sys.sleep(60)' > $W/N.log 2>&1 &
  for i in $(seq 100); do [ -s $W/N ] && break; sleep .3; done; sleep 2
  R $P/sweep.R 0 /mnt/n2; say "network disk, held folder: $(ls -A $(cat $W/N) 2>&1 | tr '\n' ' ')"; }
exit 0
