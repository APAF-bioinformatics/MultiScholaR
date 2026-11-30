# KIT-275: proves the path shortening of rename-paths.py. Standard library and git only: `python3 -I check-paths.py <base commit>` from this folder (base = the commit before the
# renames; it must hold every old path). Checks: (1) every file of the mapping exists at its new path with the SHA-256 recorded in paths-renamed.tsv AND equal to the SHA-256 of the
# blob at <base>:<old path> (content unchanged); (2) no old path is left; (3) every committed path under the folder is at most 100 bytes; (4) every file at <base> is accounted for
# (unchanged path, or in the mapping) and nothing was added or lost; (5) results.md and outcome.md name no old renamed path. Exits 1 on any failure.
import csv, hashlib, os, re, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
P = "docs/qa/workflow-execution/kit/kit-275/"
base = sys.argv[1]
def git(*a): return subprocess.run(["git", *a], capture_output=True, cwd=HERE, check=True).stdout
rows = list(csv.DictReader(open(os.path.join(HERE, "paths-renamed.tsv")), delimiter="\t"))
bad = 0
same = 0
for r in rows:
    new_file = os.path.join(HERE, r["new_path"])
    after = hashlib.sha256(open(new_file, "rb").read()).hexdigest() if os.path.exists(new_file) else None
    before = hashlib.sha256(git("show", "%s:%s%s" % (base, P, r["old_path"]))).hexdigest()
    ok = after == before == r["sha256"] and not os.path.exists(os.path.join(HERE, r["old_path"]))
    same += ok
    if not ok:
        bad += 1
        if bad < 10: print("FAIL", r["old_path"], "->", r["new_path"])
print("(1)+(2) %d renamed files: sha256 before = after = the table's, old path gone: %d ok, %d failed" % (len(rows), same, bad))
now = git("ls-files", ".").decode().split("\n")[:-1]
over = [f for f in now if len(P + f) > 100]
print("(3) committed paths under the folder: %d, over 100 bytes: %d (longest %d)" % (len(now), len(over), max(len(P + f) for f in now)))
bad += len(over)
base_files = [f[len(P):] for f in git("ls-tree", "-r", "--name-only", "--full-name", base, "--", ".").decode().split("\n")[:-1]]
mapped = {r["old_path"]: r["new_path"] for r in rows}
expected = sorted((mapped.get(f, f) for f in base_files if f != "paths-renamed.tsv"))
extra = sorted(set(now) - set(expected))
lost = sorted(set(expected) - set(now))
print("(4) files at the base: %d; now: %d; lost %d; added since the base: %s" % (len(base_files), len(now), len(lost), extra))
bad += len(lost)
oldnames = [r["old_path"] for r in rows]
hits = 0
for doc in ("results.md", "outcome.md"):
    text = open(os.path.join(HERE, doc)).read()
    for o in oldnames:
        if o in text: hits += 1; print("(5) %s names the old path %s" % (doc, o))
print("(5) old renamed paths named in results.md or outcome.md: %d" % hits)
bad += hits
print("check-paths: %s" % ("ALL MET" if not bad else "%d FAILURE(S)" % bad))
sys.exit(1 if bad else 0)
