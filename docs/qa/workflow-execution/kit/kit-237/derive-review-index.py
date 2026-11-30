#!/usr/bin/env python3
"""KIT-237: derives review-index.tsv offline, mechanically, from a fetched journey run (stdlib only; run as `python3 -I`).

Why: KIT-233's journey.R (76e4b519, k233ReviewIndex, line 544) keeps the `files` entries that END in ".png", but each entry
is "<file> <sha256>", so the index it writes has never held a row. This script does what that function was meant to do and
changes no driver or route code.

Usage: python3 -I derive-review-index.py <steps.tsv> <sessions.tsv> <artifact folder> [<out review-index.tsv>] [--sessions PREFIX]
  --sessions PREFIX  keep only sessions whose name starts with PREFIX (for example WJ-)
Rows: every `files` entry of every step that is "<name>.png <64 hex>"; columns: screenshot, step, name, seconds, label.
The label is "refused offline" on S9 of a user-mode session (the declared offline refusal), else empty. No outcome, message or
other column is written (the review is blind to them, KIT-233 7.3). Stops with exit 1 and a message on the first row it cannot
parse, on a path-like screenshot name (R1), on a `.png` entry in any letter case or an entry with a space that is not
in the strict form (R2), on a step whose session is not in sessions.tsv, on a listed screenshot that is not in the artifact folder or whose
SHA-256 differs from the listed one. Prints the counts.
"""
import csv, hashlib, os, re, sys

ENTRY = re.compile(r"^(\S+\.png) ([0-9a-f]{64})$")
STEPS_COLUMNS = ("session", "step", "name", "outcome", "seconds", "files")


def fail(message):
    sys.stderr.write("derive-review-index: " + message + "\n")
    sys.exit(1)


def read_tsv(path):
    with open(path, newline="", encoding="utf-8") as handle:
        rows = list(csv.reader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))
    if not rows:
        fail(path + " is empty")
    return rows[0], rows[1:]


def sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def main(argv):
    prefix = ""
    if "--sessions" in argv:
        i = argv.index("--sessions")
        prefix = argv[i + 1]
        argv = argv[:i] + argv[i + 2:]
    if len(argv) not in (3, 4):
        fail("usage: derive-review-index.py <steps.tsv> <sessions.tsv> <artifact folder> [<out>] [--sessions PREFIX]")
    steps_path, sessions_path, artifact = argv[0], argv[1], argv[2]
    out_path = argv[3] if len(argv) == 4 else None
    if not os.path.isdir(artifact):
        fail("not a folder: " + artifact)
    s_header, s_rows = read_tsv(sessions_path)
    if "session" not in s_header or "mode" not in s_header:
        fail("sessions.tsv has no session and mode columns")
    mode = {}
    for n, row in enumerate(s_rows, start=2):
        if len(row) != len(s_header):
            fail("sessions.tsv line %d has %d fields, expected %d" % (n, len(row), len(s_header)))
        mode[row[s_header.index("session")]] = row[s_header.index("mode")]
    header, rows = read_tsv(steps_path)
    missing = [c for c in STEPS_COLUMNS if c not in header]
    if missing:
        fail("steps.tsv has no column " + ", ".join(missing))
    col = {c: header.index(c) for c in STEPS_COLUMNS}
    out, steps_seen, per_session = [], 0, {}
    for n, row in enumerate(rows, start=2):
        if len(row) != len(header):
            fail("steps.tsv line %d has %d fields, expected %d" % (n, len(row), len(header)))
        session, step, name, seconds, files = (row[col[c]] for c in ("session", "step", "name", "seconds", "files"))
        if session not in mode:
            fail("steps.tsv line %d: session %r is not in sessions.tsv" % (n, session))
        if not session.startswith(prefix):
            continue
        steps_seen += 1
        try:
            float(seconds)
        except ValueError:
            fail("steps.tsv line %d: seconds %r is not a number" % (n, seconds))
        if not files.strip():
            continue
        for entry in files.split(" | "):
            entry = entry.strip()
            if not entry:
                fail("steps.tsv line %d: an empty files entry" % n)
            match = ENTRY.match(entry)
            if match is None:
                parts = entry.rsplit(" ", 1)
                if len(parts) != 2 or not re.fullmatch(r"[0-9a-f]{64}", parts[1]):
                    fail("steps.tsv line %d: files entry %r is not '<file> <sha256>'" % (n, entry))
                # R2: a screenshot entry that is not in the strict form is never skipped silently
                if parts[0].lower().endswith(".png") or " " in parts[0]:
                    fail("steps.tsv line %d: a screenshot entry not in the strict form (a name ending .png in any letter "
                         "case, or holding a space): %r" % (n, entry))
                continue  # a well-formed entry that is not a screenshot
            shot, listed = match.groups()
            # R1: a screenshot name is a plain file name, never a path
            if os.path.basename(shot) != shot or shot.startswith(".") or "\\" in shot:
                fail("steps.tsv line %d: screenshot name %r is path-like" % (n, shot))
            path = os.path.join(artifact, shot)
            if not os.path.isfile(path):
                fail("steps.tsv line %d: screenshot %s is not in the artifact folder" % (n, shot))
            if sha256(path) != listed:
                fail("steps.tsv line %d: screenshot %s differs from the listed SHA-256" % (n, shot))
            label = "refused offline" if step == "S9" and mode[session] == "user" else ""
            out.append((shot, step, name, seconds, label))
            per_session[session] = per_session.get(session, 0) + 1
    lines = ["screenshot\tstep\tname\tseconds\tlabel"] + ["\t".join(r) for r in out]
    text = "\n".join(lines) + "\n"
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="") as handle:
            handle.write(text)
    else:
        sys.stdout.write(text)
    sys.stderr.write("derive-review-index: %d step rows read, %d screenshots listed, all present with their SHA-256\n"
                     % (steps_seen, len(out)))
    for session in sorted(per_session):
        sys.stderr.write("  %s %d\n" % (session, per_session[session]))


main(sys.argv[1:])
