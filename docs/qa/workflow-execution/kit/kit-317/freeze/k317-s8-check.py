# KIT-317 slot S8 (section 11), the static half: the cache manifest equals the 0.9.1 input records, and the cache key follows from it.
#   (1) sha256 of input-manifest.tsv, the cache key (k317-inputs-v1- + first 32 hex digits), 46 rows, 44 distinct sha256;
#   (2) every row equals the row of its ticket's inputs.tsv (or members-<role>.tsv for a zip member) on url, sha256 and bytes, by role and file name;
#   (3) every row equals data/benchmark/public/MANIFEST.tsv on sha256 and bytes where that file lists the same file name (a name it does not list is
#       named, never a difference); this check reads names, sizes and hashes only and is skipped when --public-manifest is not given;
#   (4) step-p-pins.tsv: the last pin of every (ticket, file) equals the sha256 of the file in the tree (the preparations of KIT-160 to KIT-168).
# Exit 0 and the line "S8 static check: empty diff" when every compared item is equal. The run-time half (restore_hit=true, blob count and bytes) is
# k317-check-artifacts.R on each counted job's input-cache.txt. Reads files only; runs no R and no network.
# Usage (package root): python3 -I k317-s8-check.py [--public-manifest data/benchmark/public/MANIFEST.tsv] [--rev REV]
import argparse, csv, hashlib, re, subprocess, sys

KIT = "docs/qa/workflow-execution/kit"
EXPECT_KEY = "k317-inputs-v1-2f90d8d25de5eadfc35009b88d1b2f39"
EXPECT_SHA = "2f90d8d25de5eadfc35009b88d1b2f39644a5249b6b70b48ea7c7c4145196aa9"

def read(path, rev):
    if rev:
        return subprocess.run(["git", "show", f"{rev}:{path}"], capture_output=True, check=True).stdout
    return open(path, "rb").read()

def tsv(path, rev):
    return list(csv.DictReader(read(path, rev).decode("utf-8").splitlines(), delimiter="\t"))

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--public-manifest", default=""); ap.add_argument("--rev", default="")
    a = ap.parse_args(); rev = a.rev or None
    diffs, notes = [], []
    mraw = read(f"{KIT}/kit-317/input-manifest.tsv", rev)
    msha = hashlib.sha256(mraw).hexdigest()
    key = "k317-inputs-v1-" + msha[:32]
    print("manifest sha256", msha); print("cache key", key)
    if msha != EXPECT_SHA: diffs.append("manifest sha256 differs from the pinned value")
    if key != EXPECT_KEY: diffs.append("cache key differs from the pinned key")
    rows = tsv(f"{KIT}/kit-317/input-manifest.tsv", rev)
    print("rows", len(rows), "distinct sha256", len({r["sha256"] for r in rows}))
    if len(rows) != 46 or len({r["sha256"] for r in rows}) != 44: diffs.append("row or blob count is not 46 and 44")
    pub = {}
    if a.public_manifest:
        for r in csv.DictReader(open(a.public_manifest, newline=""), delimiter="\t"):
            pub.setdefault(r["file"], []).append(r)
    n_in, n_pub, n_unlisted = 0, 0, 0
    for r in rows:
        t, role, kind, name = r["ticket"], r["role"], r["kind"], r["name"]
        if not re.fullmatch(r"[0-9]+", t):
            notes.append(f"{t}/{role}/{name}: declared extra row (no ticket inputs.tsv)"); continue
        if kind == "zip_member":
            src = [x for x in tsv(f"{KIT}/kit-{t}/members-{role}.tsv", rev) if x["member"] == name]
            ok = len(src) == 1 and src[0]["sha256"] == r["sha256"] and src[0]["bytes"] == r["bytes"]
        else:
            src = [x for x in tsv(f"{KIT}/kit-{t}/inputs.tsv", rev) if x["role"] == role and x["file"] == name]
            ok = len(src) == 1 and src[0]["sha256"] == r["sha256"] and src[0]["bytes"] == r["bytes"] and src[0]["url"] == r["url"]
        n_in += 1
        if not ok: diffs.append(f"{t}/{role}/{name}: differs from kit-{t} inputs")
        if a.public_manifest and kind == "whole":
            hit = pub.get(name, [])
            if not hit: n_unlisted += 1; notes.append(f"{t}/{role}/{name}: not listed in the public MANIFEST.tsv")
            else:
                n_pub += 1
                if not any(h["sha256"] == r["sha256"] and h["bytes"] == r["bytes"] for h in hit): diffs.append(f"{t}/{role}/{name}: differs from the public MANIFEST.tsv")
    print(f"compared with ticket inputs: {n_in}; with the public MANIFEST.tsv: {n_pub}; not listed there: {n_unlisted}")
    last = {}
    for ln in read(f"{KIT}/kit-295/step-p-pins.tsv", rev).decode().splitlines()[1:]:
        c = ln.split("\t")
        if len(c) >= 3 and re.fullmatch(r"KIT-[0-9]+", c[0]) and re.fullmatch(r"[0-9a-f]{64}", c[2]): last[(c[0], c[1])] = c[2]
        elif len(c) >= 3 and re.fullmatch(r"[0-9]{4}-[0-9]{2}-[0-9]{2}", c[0]) and re.fullmatch(r"kit-[0-9]+/.+", c[1]):      # a dated amendment line: "sha256 before X (...), after Y (...)"
            m = re.search(r"after ([0-9a-f]{64})", c[2])
            if m: last[("KIT-" + c[1].split("/")[0][4:], c[1].split("/", 1)[1])] = m.group(1)
    n_pin = 0
    for (tk, f), h in sorted(last.items()):
        got = hashlib.sha256(read(f"{KIT}/kit-{tk[4:]}/{f}", rev)).hexdigest(); n_pin += 1
        if got != h: diffs.append(f"{tk} {f}: file differs from its last pin in step-p-pins.tsv")
    print("step-p pins compared:", n_pin)
    for n in notes: print("note:", n)
    for d in diffs: print("DIFF:", d)
    print("S8 static check:", "empty diff" if not diffs else f"{len(diffs)} difference(s)")
    sys.exit(1 if diffs else 0)

if __name__ == "__main__":
    main()
