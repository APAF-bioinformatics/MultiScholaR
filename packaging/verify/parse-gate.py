#!/usr/bin/env python3
"""KIT-285: a syntax gate for the R scripts a runner executes, runnable WITHOUT R (stdlib only; run it as `python3 -I packaging/verify/parse-gate.py`).

For every .R file under packaging/verify/ and docs/qa/workflow-execution/kit/kit-285/ it checks that (), [] and {} are balanced and properly nested outside
strings and comments, and that every double-quoted string, single-quoted string, backtick name and raw string (r"(...)") is closed. It does not parse R:
it catches the class of fault that cost run 46395467895 (an `if (...) {` opened twice, one `}` short) and the like. Prints `ok <file>` or
`FAIL <file>:<line>: <what>`; the exit status is 1 when any file fails. `--selftest` proves it on planted faults.
"""
import os
import re
import sys

ROOTS = ["packaging/verify", "docs/qa/workflow-execution/kit/kit-285"]
PAIRS = {")": "(", "]": "[", "}": "{"}


def check(text):
    """Return None when balanced, else (line, message)."""
    stack = []
    i, line, n = 0, 1, len(text)
    while i < n:
        c = text[i]
        if c == "\n":
            line += 1
            i += 1
        elif c == "#":
            while i < n and text[i] != "\n":
                i += 1
        elif c in "rR" and re.match(r"""[rR]["'](-*)[(\[{]""", text[i:i + 12]) and (i == 0 or not (text[i - 1].isalnum() or text[i - 1] in "._")):
            m = re.match(r"""[rR](["'])(-*)([(\[{])""", text[i:i + 12])
            close = {"(": ")", "[": "]", "{": "}"}[m.group(3)] + m.group(2) + m.group(1)
            end = text.find(close, i + m.end())
            if end < 0:
                return line, "unterminated raw string"
            line += text.count("\n", i, end)
            i = end + len(close)
        elif c in "\"'`":
            start_line = line
            i += 1
            while i < n and text[i] != c:
                if text[i] == "\\":
                    i += 1
                if i < n and text[i] == "\n":
                    line += 1
                i += 1
            if i >= n:
                return start_line, "unterminated %s string" % ("backtick" if c == "`" else "quote")
            i += 1
        elif c in "([{":
            stack.append((c, line))
            i += 1
        elif c in ")]}":
            if not stack:
                return line, "unmatched %s" % c
            opener, opened = stack.pop()
            if opener != PAIRS[c]:
                return line, "%s closes %s opened at line %d" % (c, opener, opened)
            i += 1
        else:
            i += 1
    if stack:
        return stack[-1][1], "%s opened here is never closed (%d unclosed)" % (stack[-1][0], len(stack))
    return None


def files():
    for root in ROOTS:
        for folder, _, names in os.walk(root):
            for name in sorted(names):
                if name.endswith(".R"):
                    yield os.path.join(folder, name)


def selftest():
    cases = [("balanced", 'f <- function(x) { if (x) { "a}" } else c(1, 2) } # )\n', True),
             ("a } short (the run 46395467895 fault)", 'if (a) {\n  if (b) {\n    f()\n  }\n', False),
             ("an extra )", "f(1))\n", False),
             ("a mismatched closer", "f(1]\n", False),
             ("an unterminated string", 'x <- "abc\n', False),
             ("an unterminated backtick", "x <- `abc\n", False),
             ("braces inside strings and comments are ignored", "x <- '}'; y <- \"{\" # }}}\n", True),
             ("a raw string", 'x <- r"(}{)"\n', True)]
    bad = 0
    for label, text, expected in cases:
        got = check(text) is None
        print("%-48s expected %-9s got %-9s %s" % (label, "balanced" if expected else "fault", "balanced" if got else "fault", "ok" if got == expected else "WRONG"))
        bad += got != expected
    print("selftest: %s" % ("every planted fault reported correctly" if not bad else "FAILED"))
    return 1 if bad else 0


if __name__ == "__main__":
    if sys.argv[1:] == ["--selftest"]:
        sys.exit(selftest())
    failed = 0
    for path in files():
        result = check(open(path, encoding="utf-8").read())
        if result:
            failed += 1
            print("FAIL %s:%d: %s" % (path, result[0], result[1]))
        else:
            print("ok   %s" % path)
    print("parse gate: %s" % ("every script balanced" if not failed else "%d file(s) FAIL" % failed))
    sys.exit(1 if failed else 0)
