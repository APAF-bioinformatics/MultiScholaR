"""Run from this folder: python3 -I check_and_transcribe.py
Checks each member log against the sha256 the runner printed (the runner hashed CRLF line ends; the files are stored with LF),
then transcribes every step row into steps.tsv. Fails on a sha256 mismatch or on any step row that does not match (0 unmatched rows)."""
import glob, hashlib, os, re, sys
PAT = re.compile(r"^K437W member (\w+) step (\d+) +(\w+) +(\w+) state \w+; peak_wset \(running\) ([\d.]+) MiB; wset at exit ([\d.]+) MiB; peak_commit \(running\) ([\d.]+) MiB; commit at exit ([\d.]+) MiB; heap max used ([\d.]+) MiB; ([\d.]+) s$")
rows, unmatched = [], 0
for f in sorted(glob.glob("member-logs/member-*.log")):
    want = [l.split()[3] for l in open(f[:-4] + ".header.txt") if "log sha256" in l][0]
    lines = open(f, newline="").read().split("\n")
    lines = [l for l in lines if l != ""]
    got = hashlib.sha256("".join(l + "\r\n" for l in lines).encode()).hexdigest()
    if got != want: sys.exit("sha256 mismatch " + f)
    for l in lines:
        if re.match(r"^K437W member \w+ step ", l):
            m = PAT.match(l)
            if m: rows.append((os.path.basename(f),) + m.groups())
            else: unmatched += 1; print("UNMATCHED:", l)
with open("steps.tsv", "w") as o:
    o.write("member_log\tmember\tstep\tname\tstatus\tpeak_wset_mib\twset_exit_mib\tpeak_commit_mib\tcommit_exit_mib\theap_max_mib\tstep_s\n")
    for r in rows: o.write("\t".join(r) + "\n")
print("rows", len(rows), "unmatched rows", unmatched)
sys.exit(1 if unmatched else 0)
