# KIT-317 section 2 (F9): the pin table. One sha256 for every file the counted requests source, written by a walk over
#   (1) scripts[].path of the request JSON files (or, without request files, the two scripts the generator allows in counted mode),
#   (2) the source() calls of those scripts, followed recursively (a quoted path, or file.path(<known dir variable>, "a", "b")),
#   (3) the declared reads of section 2 (runner files, scorer, harness, preparations, plan config, message patterns, cache client),
#   (4) the msrval package tree (git tree id plus every file),
#   (5) quoted file names inside the pinned R files that resolve to a file of the kit tree and are not pinned: written to the
#       "unpinned" list, which must be empty or explained (the check that the table is complete, not a sample).
# Reads bytes only (hash, size). Runs no R. Usage (package root):
#   python3 -I k317-pin.py pins   [--rev REV] [--requests DIR] [--out pin-table.tsv] [--unpinned unpinned-refs.txt]
#   python3 -I k317-pin.py verify  --table pin-table.tsv [--rev REV]
#   python3 -I k317-pin.py requests --requests DIR --out requests-sha256.tsv     (the request commit: one sha256 per request file)
#   python3 -I k317-pin.py moved   [--rev REV] [--out moved-pins.tsv]            (S10, L-06: the kit-295 pinned files against the 0.9.1 run commits 9df15aeb5 and 1e223c96b)
# --rev reads every file as `git show REV:path` (the committed bytes); without it the working tree is read.
import argparse, csv, glob, hashlib, json, os, re, subprocess, sys

KIT = "docs/qa/workflow-execution/kit"
K295, K317 = KIT + "/kit-295", KIT + "/kit-317"
DIRVARS = {"K317_DIR": K317, "K295_DIR": K295, "K295_KIT": KIT, "sc_dir": K295 + "/scorer", "sdir": K295 + "/scorer"}
DEFAULT_SCRIPTS = [K295 + "/counted.R", K295 + "/score-job.R"]          # ALLOWED_SCRIPTS of the generator in counted mode (the blind-compare script is L0 only and is a declared read)
RUNNER = ["k295-lib.R", "k295-cell.R", "lifecycle.R", "counted.R", "plan-writer.R", "score-job.R", "plan-config.tsv", "message-patterns.tsv",
          "names-controls.R", "fr.R", "fs-gate.R", "names-check.R", "parse-check.R", "dl-check.R", "fixture-test.R", "step-p-pins.tsv", "tests/test-k295-pure.R",
          "tests/test-k295-readers.R", "declaration.md"]      # the last two are named by fixture-test.R and by msrval declaration.R; pinned so that the unpinned-reference list is empty
HARNESS = ["k317-blind-compare.R", "k317-check-artifacts.R", "k317-harness-lib.R", "k317-make-requests.py", "k317-make-l0-map.py", "k317-plan-check.R",
           "k317-replica-check.R", "k317-report-filter.R", "l0-cells.tsv", "l0-map-a.tsv", "l0-map-b.tsv", "l0-map-c.tsv", "l0-maps.sha256",
           "run-harness-tests.R", "tests/test-k317-harness.R"]
CACHE = ["k317-cache-lib.R", "k317-fill.R", "k317-restore-check.R", "input-manifest.tsv"]
PREP_KITS = ["160", "161", "162", "163", "165", "166", "168"]
MSRVAL = KIT + "/kit-159/harness/msrval"
BASELINE = ["docs/qa/kit-317/baseline-091/manifest.tsv", "docs/qa/kit-317/baseline-091/SHA256SUMS"]
FREEZE = K317 + "/freeze"

def run_git(args):
    return subprocess.run(["git"] + args, capture_output=True, check=True).stdout

def read(path, rev):
    if rev:
        r = subprocess.run(["git", "show", f"{rev}:{path}"], capture_output=True)
        return r.stdout if r.returncode == 0 else None
    return open(path, "rb").read() if os.path.isfile(path) else None

def list_tree(prefix, rev):
    if rev:
        return [p for p in run_git(["ls-tree", "-r", "--name-only", rev, "--", prefix]).decode().splitlines()]
    out = []
    for dp, _, fs in os.walk(prefix):
        out += [os.path.join(dp, f).replace(os.sep, "/") for f in fs]
    return sorted(out)

def blob_id(b):
    return hashlib.sha1(b"blob %d\0" % len(b) + b).hexdigest()

def split_args(s):
    """Top-level comma split of a call's argument text."""
    out, d, cur, q = [], 0, "", None
    for ch in s:
        if q:
            cur += ch
            if ch == q: q = None
            continue
        if ch in "\"'": q = ch; cur += ch; continue
        if ch in "([": d += 1
        elif ch in ")]": d -= 1
        if ch == "," and d == 0: out.append(cur.strip()); cur = ""
        else: cur += ch
    if cur.strip(): out.append(cur.strip())
    return out

def balanced(text, start):
    """Text inside the parentheses opened at text[start] == '('."""
    d, q, i = 0, None, start
    while i < len(text):
        ch = text[i]
        if q:
            if ch == q: q = None
        elif ch in "\"'": q = ch
        elif ch == "(": d += 1
        elif ch == ")":
            d -= 1
            if d == 0: return text[start + 1:i]
        i += 1
    return ""

def resolve(expr):
    """A source() argument: "a/b.R", or file.path(VAR, "x", "y"). None when a part is not a literal or a known variable."""
    expr = expr.strip()
    m = re.fullmatch(r'"([^"]+)"|\'([^\']+)\'', expr)
    if m: return m.group(1) or m.group(2)
    m = re.fullmatch(r"file\.path\((.*)\)", expr, re.S)
    if not m: return None
    parts, out = split_args(m.group(1)), []
    for p in parts:
        q = re.fullmatch(r'"([^"]*)"', p)
        if q: out.append(q.group(1))
        elif p in DIRVARS and not out: out.append(DIRVARS[p])
        else: return None
    return "/".join(out)

def source_calls(text):
    found, unresolved = [], []
    for m in re.finditer(r"(?<![A-Za-z0-9_.])source\(", text):
        inner = balanced(text, m.end() - 1)
        a = split_args(inner)
        if not a: continue
        r = resolve(a[0])
        (found if r else unresolved).append(r or a[0])
    return found, unresolved

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["pins", "verify", "requests", "moved"])
    ap.add_argument("--rev", default=""); ap.add_argument("--requests", default=""); ap.add_argument("--out", default="pin-table.tsv")
    ap.add_argument("--unpinned", default=""); ap.add_argument("--table", default="")
    a = ap.parse_args()
    rev = a.rev or None
    if a.mode == "requests":
        rows = [("file", "sha256")]
        for f in sorted(glob.glob(os.path.join(a.requests, "*.json"))):
            rows.append((os.path.basename(f), hashlib.sha256(open(f, "rb").read()).hexdigest()))
        with open(a.out, "w", newline="") as fh: csv.writer(fh, delimiter="\t", lineterminator="\n").writerows(rows)
        print(f"{len(rows) - 1} request files"); return
    if a.mode == "moved":
        files = [f"{K295}/{f}" for f in RUNNER] + [x for x in list_tree(f"{K295}/scorer", rev) if x.endswith(".R")]
        rows = [("path", "sha256_at_9df15aeb5", "sha256_at_1e223c96b", "sha256_now", "moved_since_1e223c96b", "commits_since_1e223c96b")]
        for f in files:
            h = []
            for r in ("9df15aeb5", "1e223c96b", rev or "WORKTREE"):
                b = read(f, None if r == "WORKTREE" else r)
                h.append(hashlib.sha256(b).hexdigest() if b is not None else "absent")
            log = run_git(["log", "--format=%h", f"1e223c96b..{rev or 'HEAD'}", "--", f]).decode().split()
            rows.append((f, *h, "yes" if h[1] != h[2] else "no", " ".join(log)))
        with open(a.out, "w", newline="") as fh: csv.writer(fh, delimiter="\t", lineterminator="\n").writerows(rows)
        print(sum(1 for r in rows[1:] if r[4] == "yes"), "of", len(rows) - 1, "files moved since 1e223c96b"); return
    if a.mode == "verify":
        bad, n = 0, 0
        for r in csv.DictReader(open(a.table, newline=""), delimiter="\t"):
            if r["path"].startswith("tree:"):
                got = run_git(["rev-parse", f"{rev or 'HEAD'}:{r['path'][5:]}"]).decode().strip(); ok = got == r["git_blob"]
            else:
                b = read(r["path"], rev); ok = b is not None and hashlib.sha256(b).hexdigest() == r["sha256"]
            n += 1
            if not ok: bad += 1; print("MISMATCH", r["path"])
        print(f"{n} rows, {bad} mismatches"); sys.exit(1 if bad else 0)
    pins = {}      # path -> (source, via)
    def add(path, src, via=""):
        if path not in pins: pins[path] = (src, via)
    scripts = []
    if a.requests:
        for f in sorted(glob.glob(os.path.join(a.requests, "*.json"))):
            for s in json.load(open(f)).get("scripts", []):
                if s["path"] not in scripts: scripts.append(s["path"])
    else:
        scripts = list(DEFAULT_SCRIPTS)
    queue, seen, unresolved_all = [], set(), []
    for s in scripts: add(s, "script", "scripts[].path"); queue.append(s)
    while queue:
        p = queue.pop(0)
        if p in seen: continue
        seen.add(p)
        b = read(p, rev)
        if b is None: print("MISSING", p); sys.exit(2)
        calls, unres = source_calls(b.decode("utf-8", "replace"))
        unresolved_all += [(p, u) for u in unres]
        for c in calls:
            add(c, "source", p); queue.append(c)
    for f in RUNNER: add(f"{K295}/{f}", "declared", "section 2 runner")
    for f in [x for x in list_tree(f"{K295}/scorer", rev) if x.endswith(".R")]: add(f, "declared", "section 2 scorer (and its tests)")
    add(f"{K317}/scorer/k317-plan-check.R", "declared", "section 2 scorer plan check")
    for f in HARNESS: add(f"{K317}/harness/{f}", "declared", "section 2 harness")
    add(f"{K317}/harness/k317-counted-generate.R", "declared", "generation wrapper (generation-only)")
    for f in CACHE: add(f"{K317}/{f}", "declared", "section 2 cache client and manifest")
    for f in ("kit-161/members-cox_zip.tsv", "kit-161/members-ionstar_zip.tsv", "kit-317/scorer/run-scorer-tests-317.R", "kit-317/scorer/tests/test-scorer-317.R"): add(f"{KIT}/{f}", "declared", "section 2 members lists and scorer tests")
    for k in PREP_KITS:
        for f in ("prepare.R", "inputs.tsv", "tests/test-prepare.R"): add(f"{KIT}/kit-{k}/{f}", "declared", "section 2 preparation")
    for f in BASELINE: add(f, "declared", "section 9 baseline manifest and folder hashes")
    for f in list_tree(MSRVAL, rev): add(f, "msrval", "package tree")
    for f in sorted(list_tree(FREEZE, rev)):
        if f.endswith("pin-table.tsv") or f.endswith("unpinned-refs.txt"): continue      # the outputs of this script
        add(f, "freeze", "section 10 freeze files")
    rows = [("path", "sha256", "git_blob", "bytes", "source", "via")]
    missing = []
    for p in sorted(pins):
        b = read(p, rev)
        if b is None: missing.append(p); continue
        rows.append((p, hashlib.sha256(b).hexdigest(), blob_id(b), len(b), *pins[p]))
    tree = run_git(["rev-parse", f"{rev or 'HEAD'}:{MSRVAL}"]).decode().strip()
    rows.append((f"tree:{MSRVAL}", "", tree, "", "msrval", "git tree id of the package tree (unchanged since 9df15aeb5 except b622e6a9e)"))
    # (5) the completeness check: quoted file names of the pinned R files that name a file of the kit tree and are not pinned
    pinned_names = set(pins)
    pool = {}
    for d in (K295, K295 + "/scorer", K317, K317 + "/harness", K317 + "/scorer", K295 + "/tests"):
        for f in list_tree(d, rev):
            if "/" not in f[len(d) + 1:]: pool.setdefault(os.path.basename(f), []).append(f)
    unpinned = []
    for p in sorted(pins):
        if not p.endswith(".R"): continue
        b = read(p, rev)
        if b is None: continue
        for tok in sorted(set(re.findall(r'"([A-Za-z0-9_.-]+\.(?:R|tsv|py|txt|md))"', b.decode("utf-8", "replace")))):
            for f in pool.get(tok, []):
                if f not in pinned_names: unpinned.append(f"{p}\t{tok}\t{f}")
    with open(a.out, "w", newline="") as fh: csv.writer(fh, delimiter="\t", lineterminator="\n").writerows(rows)
    text = ["# unresolved source() arguments (not a literal path or file.path of a known directory variable): file, argument"] + [f"{p}\t{u}" for p, u in unresolved_all]
    text += ["# missing files named by the walk"] + missing
    text += ["# quoted names in pinned R files that resolve to an unpinned file of the kit tree: file, token, file"] + sorted(set(unpinned))
    if a.unpinned: open(a.unpinned, "w").write("\n".join(text) + "\n")
    print(f"{len(rows) - 1} pin rows; scripts {len(scripts)}; unresolved {len(unresolved_all)}; missing {len(missing)}; unpinned references {len(set(unpinned))}")

if __name__ == "__main__":
    main()
