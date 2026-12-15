"""KIT-430, build time only: leave out of the bundle the files the application never reads at run time.

Usage (with the bundle's own CPython, which neither writes bytecode nor reads a user site):
    python -I -B prune-bundle.py <bundle> <windows|linux> [<log file>]

The rules are in packaging/bundle-exclude.txt (next to the repository's packaging/ folder). Per rule the script prints the
files, folders and MiB it removed. It fails when a rule matches nothing on this platform, unless the rule's exemption list
names the platform (a layout difference), and it refuses to touch anything outside the bundle.

Kept inside an excluded folder (printed): a file whose name matches licen[cs]e|copying|copyright|notice|authors|patents
(case-insensitive); every path named by a "keep" line of the rules file; and the whole doc/ of a package whose top-level
licence file or DESCRIPTION License field mentions "doc/" (Matrix: "Licence files and copyrights are copied under
inst/doc/SuiteSparse").
"""
import glob
import os
import re
import shutil
import sys

KEEP_NAME = re.compile(r"licen[cs]e|copying|copyright|notice|authors|patents", re.IGNORECASE)
LICENCE_FILES = re.compile(r"^(licen[cs]e|copyrights?|copying|notice)(\.[A-Za-z]+)?$", re.IGNORECASE)


def read_rules(path):
    rules = []
    keeps = []
    for line in open(path, encoding="utf-8"):
        line = line.rstrip("\n")
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        fields = line.split()
        if fields[0] == "keep" and len(fields) == 2:
            keeps.append(fields[1])
            continue
        if len(fields) != 3:
            sys.exit("prune-bundle: bad rule line (id exempt-platforms glob, or keep path): %r" % line)
        rules.append((fields[0], set() if fields[1] == "-" else set(fields[1].split(",")), fields[2]))
    return rules, keeps


def licence_mentions_doc(package_dir):
    texts = []
    try:
        names = os.listdir(package_dir)
    except OSError:
        return False
    for name in names:
        full = os.path.join(package_dir, name)
        if os.path.isfile(full) and (LICENCE_FILES.match(name) or name == "DESCRIPTION"):
            try:
                with open(full, encoding="utf-8", errors="replace") as handle:
                    text = handle.read()
            except OSError:
                continue
            if name == "DESCRIPTION":
                match = re.search(r"^License:.*(?:\n[ \t].*)*", text, re.MULTILINE)
                text = match.group(0) if match else ""
            texts.append(text)
    return any("doc/" in text.lower() for text in texts)


def under(path, parent):
    return path == parent or path.startswith(parent + os.sep)


def remove_keeping(path, keep_roots, kept, stats):
    """Delete path and everything under it except kept files, kept subtrees and the folders that hold them.
    Returns True when path itself is gone. Counts what it removes in stats (files, folders, bytes)."""
    if os.path.islink(path) or os.path.isfile(path):
        if KEEP_NAME.search(os.path.basename(path)):
            kept.append(path)
            return False
        stats[0] += 1
        stats[2] += os.lstat(path).st_size
        os.unlink(path)
        return True
    if any(under(path, root) for root in keep_roots):
        kept.append(path + os.sep + "**")
        return False
    emptied = True
    for name in sorted(os.listdir(path)):
        if not remove_keeping(os.path.join(path, name), keep_roots, kept, stats):
            emptied = False
    if emptied:
        os.rmdir(path)
        stats[1] += 1
    return emptied


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    bundle = os.path.realpath(sys.argv[1])
    platform = sys.argv[2]
    log = open(sys.argv[3], "a", encoding="utf-8") if len(sys.argv) > 3 else None
    here = os.path.dirname(os.path.abspath(__file__))
    rules, keeps = read_rules(os.path.join(here, "..", "bundle-exclude.txt"))

    def say(text):
        print(text, flush=True)
        if log:
            log.write(text + "\n")

    keep_roots = [os.path.join(bundle, *p.split("/")) for p in keeps]
    total = [0, 0, 0]
    kept = []
    failures = []
    for rule_id, exempt, pattern in rules:
        hits = sorted(glob.glob(pattern, root_dir=bundle, recursive=True, include_hidden=True))
        paths = []
        for hit in hits:
            full = os.path.abspath(os.path.join(bundle, hit))
            if not under(full, bundle) or full == bundle:
                failures.append("%s: %s is outside the bundle" % (rule_id, hit))
                continue
            if any(under(full, p) for p in paths):
                continue
            paths.append(full)
        if not paths:
            if platform in exempt:
                say("PRUNE %-14s matched nothing (exempt on %s)" % (rule_id, platform))
            else:
                failures.append("%s: %s matched nothing on %s" % (rule_id, pattern, platform))
                say("PRUNE %-14s matched NOTHING" % rule_id)
            continue
        stats = [0, 0, 0]
        for full in paths:
            if rule_id == "R-doc" and licence_mentions_doc(os.path.dirname(full)):
                say("PRUNE %-14s kept whole (the licence text of %s mentions doc/): %s" % (rule_id, os.path.basename(os.path.dirname(full)), os.path.relpath(full, bundle)))
                kept.append(full + os.sep + "**")
                continue
            remove_keeping(full, keep_roots, kept, stats)
        say("PRUNE %-14s %6d files %5d folders %8.1f MiB  (%d matches; %s)" % (rule_id, stats[0], stats[1], stats[2] / 1048576, len(paths), pattern))
        for i in range(3):
            total[i] += stats[i]
    say("PRUNE total          %6d files %5d folders %8.1f MiB" % (total[0], total[1], total[2] / 1048576))
    for item in kept:
        say("PRUNE kept %s" % os.path.relpath(item, bundle))
    for failure in failures:
        say("PRUNE FAILURE %s" % failure)
    if failures:
        sys.exit(1)


if __name__ == "__main__":
    main()
