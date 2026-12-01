#!/usr/bin/env python3
"""KIT-285 (step 6, K285I-03): compare the per-value lines two jobs printed for the same lanes (stdlib only).

Input: two log files (GitHub log lines, with or without the timestamp prefix) holding lines
    FPRINT <lane> LEAF <kind> <path> <payload>
kinds: x exact text, h sha256 and length, d double (%.17g, NA/NaN/Inf spelled), null, empty.
The rule is compare-results.R's, fixed before any run was read: a double agrees when |a - b| <= 1e-6 * max(|a|, |b|) or |a - b| <= 1e-9, and the
positions and kinds of NA, NaN and Inf are identical; everything else (text, integers, logicals, digests and lengths, the existence of a leaf) is exact.
One output line per leaf that is not an exact agreement, and a summary. Usage:
    compare-platforms.py <a.log> <b.log>        compare
    compare-platforms.py --selftest             prove the comparator on planted differences (exit status 1 if any is misreported)
"""
import math
import re
import sys

REL, ABS = 1e-6, 1e-9
LINE = re.compile(r"FPRINT (\S+) LEAF (\S+) (\S*) ?(.*)$")


def parse(text):
    leaves = {}
    for raw in text.splitlines():
        m = LINE.search(raw.rstrip("\r"))
        if m:
            lane, kind, path, payload = m.groups()
            leaves[(lane, path)] = (kind, payload)
    return leaves


def kind_of(payload):
    return payload if payload in ("NA", "NaN", "Inf", "-Inf") else "finite"


def compare_leaf(a, b):
    """Return (verdict, max_rel, max_abs, note): agree, within (double inside the rule, not bit-equal), outside, differ."""
    if a[0] != b[0]:
        return "differ", None, None, "kind %s vs %s" % (a[0], b[0])
    if a[0] != "d":
        return ("agree", None, None, "") if a[1] == b[1] else ("differ", None, None, "%s vs %s" % (a[1][:60], b[1][:60]))
    if a[1] == b[1]:
        return "agree", 0.0, 0.0, ""
    if kind_of(a[1]) != kind_of(b[1]):
        return "differ", None, None, "NA/NaN/Inf kind %s vs %s" % (a[1], b[1])
    if kind_of(a[1]) != "finite":
        return "agree", 0.0, 0.0, ""
    x, y = float(a[1]), float(b[1])
    d, m = abs(x - y), max(abs(x), abs(y))
    rel = d / m if m > 0 else 0.0
    return ("within" if (d <= REL * m or d <= ABS) else "outside"), rel, d, ""


def compare(a, b):
    rows = []
    for key in sorted(set(a) | set(b)):
        if key not in a or key not in b:
            rows.append((key, "differ", None, None, "leaf only in %s" % ("second" if key not in a else "first")))
            continue
        verdict, rel, ab, note = compare_leaf(a[key], b[key])
        if verdict != "agree":
            rows.append((key, verdict, rel, ab, note))
    return rows


def report(a, b, out=print):
    rows = compare(a, b)
    for (lane, path), verdict, rel, ab, note in rows:
        out("%-8s %s %s%s%s" % (verdict, lane, path, "" if rel is None else "  max_rel %.3g max_abs %.3g" % (rel, ab), ("  " + note) if note else ""))
    counts = {v: sum(1 for r in rows if r[1] == v) for v in ("within", "outside", "differ")}
    out("leaves: first %d, second %d, exactly equal %d, double inside the rule %d, double outside %d, differing %d" % (
        len(a), len(b), len(set(a) & set(b)) - sum(1 for r in rows if r[0] in a and r[0] in b), counts["within"], counts["outside"], counts["differ"]))
    return counts


def selftest():
    base = """
2026-11-30T10:00:00.1Z FPRINT lane1 LEAF x $a$count 12
2026-11-30T10:00:00.2Z FPRINT lane1 LEAF d $a$q 0.30000000000000004
2026-11-30T10:00:00.3Z FPRINT lane1 LEAF d $a$na NA
2026-11-30T10:00:00.4Z FPRINT lane1 LEAF d $a$small 1.0000000000000000
2026-11-30T10:00:00.5Z FPRINT lane1 LEAF h $a$rollup sha256:aaaa len:900
2026-11-30T10:00:00.6Z FPRINT lane1 LEAF x $a$status done
"""
    other = """
FPRINT lane1 LEAF x $a$count 13
FPRINT lane1 LEAF d $a$q 0.30000012
FPRINT lane1 LEAF d $a$na 1
FPRINT lane1 LEAF d $a$small 1.0000000000000002
FPRINT lane1 LEAF h $a$rollup sha256:aaab len:900
FPRINT lane1 LEAF x $a$status done
"""
    a, b = parse(base), parse(other)
    got = {key[1]: verdict for key, verdict, *_ in compare(a, b)}
    expected = {"$a$count": "differ",      # one discrete difference
                "$a$q": "outside",         # one double outside 1e-6 (relative 4e-7 is inside: 0.3 vs 0.30000012 is 4e-7, so use a clearer one below)
                "$a$na": "differ",         # one NA-kind difference
                "$a$small": "within",      # one double inside the rule (not bit-equal)
                "$a$rollup": "differ"}     # one exact-leaf (digest) difference
    # 0.30000012 differs from 0.30000000000000004 by 4e-7 relative, inside 1e-6: the planted 'outside' case is built separately.
    b[("lane1", "$a$q")] = ("d", "0.3001")
    got = {key[1]: verdict for key, verdict, *_ in compare(a, b)}
    expected["$a$q"] = "outside"
    ok = got == expected and ("lane1", "$a$status") not in {k for k, *_ in compare(a, b)}
    for path in sorted(expected):
        print("planted %-10s expected %-8s got %-8s %s" % (path, expected[path], got.get(path), "ok" if got.get(path) == expected[path] else "WRONG"))
    print("the equal leaf is not reported: %s" % ("ok" if ("lane1", "$a$status") not in {k for k, *_ in compare(a, b)} else "WRONG"))
    print("selftest: %s" % ("all planted differences reported correctly" if ok else "FAILED"))
    return 0 if ok else 1


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        sys.exit(selftest())
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    first, second = (parse(open(p, encoding="utf-8", errors="replace").read()) for p in sys.argv[1:])
    report(first, second)
