# KIT-275 R3: compares what run-regen-selftest.R wrote under <work>/out/<case>/ with the predictions of make-regen-selftest.py. Standard library only:
# `python3 -I check-regen-selftest.py <work dir>`; prints one line per differing prediction and a summary; exits 1 when any differs.
import csv, os, sys
work = sys.argv[1]
def table(path):
    if not os.path.exists(path): return None
    with open(path, newline="") as f: return list(csv.DictReader(f, delimiter="\t"))
def lookup(case, key):
    out = os.path.join(work, "out", case)
    if key == "written": return "YES" if os.path.exists(os.path.join(out, "cells.tsv")) else "NO"
    if key == "gate_passes":
        p = os.path.join(out, "gate_passes.txt"); return open(p).read().strip() if os.path.exists(p) else None
    if key.startswith("gate|"):
        rows = table(os.path.join(out, "gate.tsv"))
        if rows is None: return None
        for r in rows:
            if r["key"] == key[5:]: return r["status"]
        return None
    if key == "dup_count":
        rows = table(os.path.join(out, "dups.tsv")); return None if rows is None else str(len(rows))
    if key.startswith("dup_"):
        rows = table(os.path.join(out, "dups.tsv")); i = int(key[4:]); return None if rows is None or i >= len(rows) else rows[i]["key"]
    if key == "count":
        rows = table(os.path.join(out, "cells.tsv")); return None if rows is None else str(len(rows))
    parts = key.split("|")
    if len(parts) == 1:
        rows = table(os.path.join(out, "pair.tsv")); return None if not rows else rows[0].get(parts[0])
    rows = table(os.path.join(out, "cells.tsv"))
    if rows is None: return None
    ident, tier, design, pair, field = parts
    for r in rows:
        if (r["id"], r["tier"], r["design"], r["pair"]) == (ident, tier, design, pair): return r[field]
    return None
expected = table(os.path.join(work, "expected.tsv"))
bad = 0
for e in expected:
    got = lookup(e["case"], e["key"])
    kind, want, tol = e["kind"], e["expected"], e["tolerance"]
    if kind == "num":
        ok = False
        if got not in (None, "NA", ""):
            try:
                g, w = float(got), float(want); t = float(tol or "1e-9"); ok = abs(g - w) <= t * max(1.0, abs(w))
            except ValueError: ok = False
    else: ok = got == want
    if not ok:
        bad += 1; print("DIFFERS %s %s: got %r, predicted %r" % (e["case"], e["key"], got, want))
print("regen-selftest: %d predictions, %d differ" % (len(expected), bad))
sys.exit(1 if bad else 0)
