# KIT-275: the mechanical shortening of every committed path under this folder to at most 100 bytes (the programme's limit; longer paths change R CMD check's output).
# Standard library and git only: `python3 -I rename-paths.py [--apply]` from this folder (without --apply it only prints counts). The rule, applied to every fetched run directory
# ("unit": a directory holding `scripts/<n>/`) that contains at least one path over 100 bytes, to ALL its files so that a unit stays consistent:
#   1. `<unit>/scripts/<n>/out/<rest>`  ->  `<unit'>/s<n>/<rest>`        (`scripts/<n>/` without `out/` -> `s<n>/`);  files directly in the unit stay in it
#   2. the unit's own directory name loses a leading `R3-` and the closing range number: `R3-D-D3-2001-2100` -> `D-D3-2001`, `D-D3-2001-2050` -> `D-D3-2001`, `FS-D3-2051-2100` -> `FS-D3-2051`
#   3. two units are renamed whole: `l1r2/out-selftest` -> `l1r2/ost`, `pilot/out` -> `pilot/o`
# File CONTENTS are not touched. Writes paths-renamed.tsv (old path, new path, sha256, length of the old and the new full path). `check-paths.py` proves the result.
import hashlib, os, re, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
P = "docs/qa/workflow-execution/kit/kit-275/"
files = subprocess.run(["git", "ls-files", "."], capture_output=True, text=True, cwd=HERE, check=True).stdout.split("\n")[:-1]
files = [f for f in files if f not in ("paths-renamed.tsv",)]
over_units = set()
for f in files:
    if len(P + f) > 100:
        m = re.match(r"^(.*?)/scripts/\d+/", f)
        if m: over_units.add(m.group(1))
WHOLE = {"l1r2/out-selftest": "l1r2/ost", "pilot/out": "pilot/o"}
def short_unit(u):
    if u in WHOLE: return WHOLE[u]
    parent, name = u.rsplit("/", 1)
    name = re.sub(r"^R3-", "", name)
    name = re.sub(r"^(.+-\d{4})-\d{4}$", r"\1", name)
    return parent + "/" + name
def new_path(f):
    m = re.match(r"^(.*?)/scripts/(\d+)/(out/)?(.*)$", f)
    if m and m.group(1) in over_units: return short_unit(m.group(1)) + "/s" + m.group(2) + "/" + m.group(4)
    for u in over_units:
        if f.startswith(u + "/") and "/scripts/" not in f[len(u):]: return short_unit(u) + f[len(u):]
    return f
mapping = [(f, new_path(f)) for f in files if new_path(f) != f]
news = [new_path(f) for f in files]
assert len(set(news)) == len(news), "two files would get the same new path"
still = [n for n in news if len(P + n) > 100]
print("files %d; units renamed %d; paths changed %d; over 100 before %d; over 100 after %d" % (len(files), len(over_units), len(mapping), sum(1 for f in files if len(P + f) > 100), len(still)))
if still: sys.exit("paths still over 100: %s" % still[:5])
if "--apply" not in sys.argv: sys.exit(0)
rows = []
for old, new in mapping:
    h = hashlib.sha256(open(os.path.join(HERE, old), "rb").read()).hexdigest()
    rows.append((old, new, h, len(P + old), len(P + new)))
with open(os.path.join(HERE, "paths-renamed.tsv"), "w") as out:
    out.write("old_path\tnew_path\tsha256\told_len\tnew_len\n")
    for r in rows: out.write("%s\t%s\t%s\t%d\t%d\n" % r)
for old, new, _, _, _ in rows:
    os.makedirs(os.path.dirname(os.path.join(HERE, new)), exist_ok=True)
    os.rename(os.path.join(HERE, old), os.path.join(HERE, new))
for root, dirs, fs in os.walk(HERE, topdown=False):   # remove emptied directories
    if root != HERE and not os.listdir(root): os.rmdir(root)
print("renamed %d files; mapping in paths-renamed.tsv" % len(rows))
