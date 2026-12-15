#!/usr/bin/env python3
"""KIT-347 sidecar: resident memory (RSS) of a process and all its descendants, once a second.

Usage: python3 -I sampler.py <pid file> <label file> <out tsv> [interval seconds]
Waits for the pid file (the driver writes its own pid; 300 s at most, then a `no_pid_file` row and exit 2), then samples until that process is gone. The label file holds
the driver's current step ("<context>|<step>" or "idle"); each row carries it, so the tree peak of a step is the maximum
of its rows. Rows: t_utc, label, tree_rss_mib, n_procs, root_rss_mib. Standard library only.
"""
import os
import sys
import time
from datetime import datetime, timezone


def table():
    """pid -> (ppid, rss kib) for every process."""
    rows = {}
    for name in os.listdir("/proc"):
        if not name.isdigit():
            continue
        try:
            with open(f"/proc/{name}/stat") as f:
                stat = f.read()
            ppid = int(stat[stat.rindex(")") + 2:].split()[1])
            rss = 0
            with open(f"/proc/{name}/status") as f:
                for line in f:
                    if line.startswith("VmRSS:"):
                        rss = int(line.split()[1])
                        break
            rows[int(name)] = (ppid, rss)
        except (OSError, ValueError):
            continue
    return rows


def tree(rows, root):
    kids = {}
    for pid, (ppid, _) in rows.items():
        kids.setdefault(ppid, []).append(pid)
    seen, todo = set(), [root]
    while todo:
        pid = todo.pop()
        if pid in seen or pid not in rows:
            continue
        seen.add(pid)
        todo.extend(kids.get(pid, []))
    return seen


def main():
    pid_file, label_file, out, interval = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]) if len(sys.argv) > 4 else 1.0
    # F07: a driver that dies before it writes its pid (a failed library load) must not hold the job to its limit
    deadline = time.time() + float(os.environ.get("K347_PID_DEADLINE", "300"))
    while not os.path.exists(pid_file):
        if time.time() > deadline:
            with open(out, "w") as o:
                o.write("t_utc\tlabel\ttree_rss_mib\tn_procs\troot_rss_mib\n")
                o.write(f"{datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%S.%f')[:-3]}Z\tno_pid_file\t0\t0\t0\n")
            sys.exit(2)
        time.sleep(0.2)
    time.sleep(0.2)
    with open(pid_file) as f:
        root = int(f.read().strip())
    with open(out, "w", buffering=1) as o:
        o.write("t_utc\tlabel\ttree_rss_mib\tn_procs\troot_rss_mib\n")
        while True:
            rows = table()
            if root not in rows:
                o.write(f"{datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%S.%f')[:-3]}Z\tproc_gone\t0\t0\t0\n")
                break
            members = tree(rows, root)
            try:
                with open(label_file) as f:
                    label = f.read().strip() or "idle"
            except OSError:
                label = "unknown"
            total = sum(rows[p][1] for p in members) / 1024.0
            o.write(f"{datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%S.%f')[:-3]}Z\t{label}\t{total:.1f}\t{len(members)}\t{rows[root][1] / 1024.0:.1f}\n")
            time.sleep(interval)


if __name__ == "__main__":
    main()
