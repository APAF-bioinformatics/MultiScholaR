#!/usr/bin/env python3
"""KIT-285 (diagnostic of run 46563474111's 13 differing digests): compare the DIAG lines two jobs printed for one state (stdlib only).

Input: two log files holding lines `FPRINT <lane> DIAG <step> <kind> <path> <rest>` (kinds num, big, txt, digest; see helper-gui-entry.R).
Per node (lane, step, path) the rule is the contract's: doubles agree when |a - b| <= 1e-6 * max(|a|, |b|) or |a - b| <= 1e-9 with identical NA/NaN/Inf kinds;
text and counts exactly. Outcomes declared before the run (dispatch-d2-predictions.md):
  A  every double within the rule and every other leaf equal (the digests differ only by rounding at 10 digits);
  B  some doubles outside the rule, but after multiplying whole columns of a matrix by -1 every double is within the rule and the rest equal (a sign of a factor);
  C  a text or count leaf differs;
  D  a double outside the rule that no column sign explains.
Prints one line per node that is not exactly equal, then `outcome: A|B|C|D|equal`.  Usage: compare-diag.py <a.log> <b.log> | --selftest
"""
import re
import sys

REL, ABS = 1e-6, 1e-9
LINE = re.compile(r"FPRINT (\S+) DIAG (\S+) (num|big|txt|digest) (\S+) (.*)$")


def parse(text):
    nodes = {}
    for raw in text.splitlines():
        m = LINE.search(raw.rstrip("\r"))
        if not m:
            continue
        lane, step, kind, path, rest = m.groups()
        key = (lane, step, path)
        if kind == "num":
            mm = re.match(r"dim=(\S+) n=(\d+) chunk=(\d+)/(\d+)\s?(.*)$", rest)
            if not mm:
                continue
            node = nodes.setdefault(key + ("num",), {"dim": mm.group(1), "n": int(mm.group(2)), "values": []})
            node["values"].extend(mm.group(5).split())
        else:
            nodes[key + (kind,)] = rest
    return nodes


def finite(v):
    return v not in ("NA", "NaN", "Inf", "-Inf")


def close(a, b):
    if a == b:
        return True
    if not (finite(a) and finite(b)):
        return False
    x, y = float(a), float(b)
    d, m = abs(x - y), max(abs(x), abs(y))
    return d <= REL * m or d <= ABS


def columns(node):
    dims = node["dim"].split("x")
    if len(dims) != 2 or "NA" in dims:
        return None
    rows, cols = int(dims[0]), int(dims[1])
    v = node["values"]
    if rows * cols != len(v):
        return None
    return [v[c * rows:(c + 1) * rows] for c in range(cols)]


def negate(col):
    return [("-" + x if finite(x) and not x.startswith("-") else (x[1:] if finite(x) else x)) for x in col]


def compare(a, b):
    """Return (lines, outcome)."""
    lines, worst = [], "equal"
    rank = {"equal": 0, "A": 1, "B": 2, "C": 3, "D": 4}

    def note(outcome, text):
        nonlocal worst
        lines.append("%s %s" % (outcome, text))
        if rank[outcome] > rank[worst]:
            worst = outcome

    for key in sorted(set(a) | set(b)):
        if key not in a or key not in b:
            note("C", "%s only in %s" % (key, "second" if key not in a else "first"))
            continue
        kind = key[3]
        x, y = a[key], b[key]
        if kind == "num":
            if x["n"] != y["n"] or len(x["values"]) != len(y["values"]) or x["dim"] != y["dim"]:
                note("C", "%s length or shape differs: %s %s vs %s %s" % (key[:3], x["n"], x["dim"], y["n"], y["dim"]))
                continue
            if x["values"] == y["values"]:
                continue
            bad = [i for i, (p, q) in enumerate(zip(x["values"], y["values"])) if not close(p, q)]
            if not bad:
                worst_rel = max((abs(float(p) - float(q)) / max(abs(float(p)), abs(float(q)), 1e-300) for p, q in zip(x["values"], y["values"]) if finite(p) and finite(q) and p != q), default=0.0)
                note("A", "%s within the rule, largest relative difference %.3g (%d of %d values differ in the last digits)" % (key[:3], worst_rel,
                     sum(1 for p, q in zip(x["values"], y["values"]) if p != q), len(x["values"])))
                continue
            cx, cy = columns(x), columns(y)
            if cx and cy:
                flipped, ok = [], True
                for j, (p, q) in enumerate(zip(cx, cy)):
                    if all(close(u, v) for u, v in zip(p, q)):
                        continue
                    if all(close(u, v) for u, v in zip(p, negate(q))):
                        flipped.append(j + 1)
                    else:
                        ok = False
                if ok and flipped:
                    note("B", "%s equal within the rule after the sign of column(s) %s" % (key[:3], flipped))
                    continue
            note("D", "%s %d of %d values outside the rule, first at %d: %s vs %s" % (key[:3], len(bad), len(x["values"]), bad[0], x["values"][bad[0]], y["values"][bad[0]]))
        elif kind == "digest":
            if x != y:
                lines.append("digest-only %s" % (key[:3],))
        else:
            if x != y:
                note("C", "%s %s differs: %s vs %s" % (kind, key[:3], x[:80], y[:80]))
    return lines, worst


def selftest():
    def mk(vals, dim="2x2", txt="k=2"):
        return parse("\n".join(["FPRINT l DIAG s num $m dim=%s n=%d chunk=1/1 %s" % (dim, len(vals), " ".join(vals)), "FPRINT l DIAG s txt $k n=1 %s" % txt]))
    base = mk(["1", "2", "3", "4"])
    cases = [("identical", mk(["1", "2", "3", "4"]), "equal"),
             ("a last-digit difference inside the rule", mk(["1.0000000000000002", "2", "3", "4"]), "A"),
             ("column 2 sign-flipped", mk(["1", "2", "-3", "-4"]), "B"),
             ("a value outside the rule", mk(["1", "2.1", "3", "4"]), "D"),
             ("a text leaf differs", mk(["1", "2", "3", "4"], txt="k=3"), "C")]
    bad = 0
    for label, other, expected in cases:
        _, outcome = compare(base, other)
        print("%-42s expected %-5s got %-5s %s" % (label, expected, outcome, "ok" if outcome == expected else "WRONG"))
        bad += outcome != expected
    print("selftest: %s" % ("every planted case classified correctly" if not bad else "FAILED"))
    return 1 if bad else 0


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        sys.exit(selftest())
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    first, second = (parse(open(p, encoding="utf-8", errors="replace").read()) for p in sys.argv[1:])
    out, outcome = compare(first, second)
    print("\n".join(out))
    print("nodes: first %d, second %d; outcome: %s" % (len(first), len(second), outcome))
