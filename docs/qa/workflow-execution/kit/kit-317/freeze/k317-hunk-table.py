# KIT-317 10.1: the R/ hunk table extended to the release candidate. For each range of the table (the base diff 9df15aeb5..234316c36, the merges and
# the two ranges that landed without a merge commit of their own) it counts, with `git diff -U0 <from> <to> -- R inst [DESCRIPTION NAMESPACE]`, the files,
# hunks, insertions and deletions, and lists the files with their hunk counts. It also writes the R-freeze check of section 2: the diff of R, DESCRIPTION,
# NAMESPACE and inst between the bound commit and a given commit (the freeze commit), and the section 2 exclusion diff. Git reads only; no checkout.
# Usage (package root): python3 -I k317-hunk-table.py [--check REV] [--out hunk-table.tsv]
import argparse, collections, subprocess, sys

BOUND = "694cc9326"
RANGES = [      # mechanism, from, to, paths
    ("base 9df15aeb5..234316c36 (M1 to M5, KIT-312 and KIT-315)", "9df15aeb5", "234316c36", ["R", "inst"]),
    ("M6 KIT-320 (merge 3b431f05f)", "3b431f05f^1", "3b431f05f", ["R", "inst"]),
    ("M7 KIT-318 (merge f615868fe)", "f615868fe^1", "f615868fe", ["R", "inst"]),
    ("M8 KIT-313 head A (merge b51b7ba19)", "b51b7ba19^1", "b51b7ba19", ["R", "inst"]),
    ("M8 KIT-313 head B (merge 60d04a3eb)", "60d04a3eb^1", "60d04a3eb", ["R", "inst"]),
    ("M9 KIT-314 (64993307c..9c44a2811, no merge commit)", "64993307c", "9c44a2811", ["R", "inst"]),
    ("M10 KIT-302 (merge d549238b7)", "d549238b7^1", "d549238b7", ["R", "inst"]),
    ("M11 KIT-319 (a20f9a16a..d77fde682, fast-forward)", "a20f9a16a", "d77fde682", ["R", "inst"]),
    ("M12 ONDISK F-02 (merge 499bdf5a3)", "499bdf5a3^1", "499bdf5a3", ["R", "inst"]),
    ("M13 VAL-643 (3) (merge d085b5dfa)", "d085b5dfa^1", "d085b5dfa", ["R", "inst"]),
    ("M14 KIT-316 (merge d2a34250f)", "d2a34250f^1", "d2a34250f", ["R", "inst"]),
    ("M15 KIT-321 (merge 694cc9326)", "694cc9326^1", "694cc9326", ["R", "inst", "DESCRIPTION", "NAMESPACE"]),
    ("total 9df15aeb5..694cc9326", "9df15aeb5", "694cc9326", ["R", "inst"]),
]

def git(*a):
    return subprocess.run(["git", *a], capture_output=True, text=True, check=True).stdout

def count(frm, to, paths):
    hunks, files = 0, collections.OrderedDict()
    cur = None
    for ln in git("diff", "-U0", frm, to, "--", *paths).splitlines():
        if ln.startswith("diff --git"): cur = ln.split(" b/", 1)[1]; files[cur] = 0
        elif ln.startswith("@@"): hunks += 1; files[cur] += 1
    ns = git("diff", "--numstat", frm, to, "--", *paths).splitlines()
    ins = sum(int(x.split("\t")[0]) for x in ns if x.split("\t")[0].isdigit()); dele = sum(int(x.split("\t")[1]) for x in ns if x.split("\t")[1].isdigit())
    return len(files), hunks, ins, dele, files

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--check", default=""); ap.add_argument("--out", default="hunk-table.tsv"); a = ap.parse_args()
    for m in ("ancestor",): pass
    rows = [("mechanism", "from", "to", "files", "hunks", "insertions", "deletions", "files_with_hunks")]
    for name, frm, to, paths in RANGES:
        nf, nh, i, d, files = count(frm, to, paths)
        rows.append((name, frm, to, nf, nh, i, d, "; ".join(f"{k} ({v})" for k, v in sorted(files.items(), key=lambda kv: (-kv[1], kv[0])))))
    with open(a.out, "w") as fh:
        for r in rows: fh.write("\t".join(map(str, r)) + "\n")
    for r in rows[1:]: print(r[0], "| files", r[3], "| hunks", r[4], "| +", r[5], "-", r[6])
    for c in ("3b431f05f", "d2a34250f", "694cc9326", "f615868fe", "b51b7ba19", "60d04a3eb", "d549238b7", "499bdf5a3", "d085b5dfa", "d77fde682", "9c44a2811"):
        anc = subprocess.run(["git", "merge-base", "--is-ancestor", c, BOUND]).returncode == 0
        print("ancestor of", BOUND, c, anc)
        if not anc: sys.exit(1)
    if a.check:
        r = git("diff", "--name-only", BOUND, a.check, "--", "R", "DESCRIPTION", "NAMESPACE", "inst").strip()
        e = git("diff", "--name-only", BOUND, a.check, "--", ".", ":(exclude)docs/qa/workflow-execution/kit").strip()
        print("R DESCRIPTION NAMESPACE inst diff 694cc9326..%s: %s" % (a.check, "empty" if not r else r))
        print("section 2 exclusion diff 694cc9326..%s: %s" % (a.check, "empty" if not e else e))
        if r or e: sys.exit(1)

if __name__ == "__main__":
    main()
