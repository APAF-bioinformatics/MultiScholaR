"""Print-size measurement for the two wireframes. Stdlib only.

Font: Arial (declared for the figures). Advance widths in 1/1000 em, Regular and
Bold, for the 110 characters the figures use. verify_advances.py compares every
entry with the hmtx table of Liberation Sans, which is metric-compatible with
Arial: all 110 agree in both weights. A character missing from a table takes
DEFAULT (wider than any lower-case letter but m), so an unknown glyph can only
make a text measure wider, never narrower.

A text box is: advance width x (ascent + descent). Ascent 0.74 em (the tallest
of capitals 0.716, digits 0.703, brackets and slash 0.737). Descent 0.21 em
when the string has a descending glyph, else 0.02 em.
"""

_REG = {
    " ": 278, "!": 278, '"': 355, "#": 556, "$": 556, "%": 889, "&": 667, "'": 191,
    "(": 333, ")": 333, "*": 389, "+": 584, ",": 278, "-": 333, ".": 278, "/": 278,
    ":": 278, ";": 278, "<": 584, "=": 584, ">": 584, "?": 556, "@": 1015,
    "A": 667, "B": 667, "C": 722, "D": 722, "E": 667, "F": 611, "G": 778, "H": 722,
    "I": 278, "J": 500, "K": 667, "L": 556, "M": 833, "N": 722, "O": 778, "P": 667,
    "Q": 778, "R": 722, "S": 667, "T": 611, "U": 722, "V": 667, "W": 944, "X": 667,
    "Y": 667, "Z": 611, "[": 278, "\\": 278, "]": 278, "^": 469, "_": 556, "`": 333,
    "a": 556, "b": 556, "c": 500, "d": 556, "e": 556, "f": 278, "g": 556, "h": 556,
    "i": 222, "j": 222, "k": 500, "l": 222, "m": 833, "n": 556, "o": 556, "p": 556,
    "q": 556, "r": 333, "s": 500, "t": 278, "u": 556, "v": 500, "w": 722, "x": 500,
    "y": 500, "z": 500, "{": 334, "|": 260, "}": 334, "~": 584,
    "–": 556, "—": 1000, "·": 333, "±": 549, "×": 584, "÷": 549, "−": 584, "²": 333,
    "₂": 388, "‡": 556, "“": 333, "”": 333, "’": 222, "←": 1000, "→": 1000,
}
_BOLD = dict(_REG)
_BOLD.update({
    "&": 722, "₂": 444,
    "!": 333, '"': 474, "'": 238, ":": 333, ";": 333, "?": 611, "@": 975,
    "A": 722, "B": 722, "J": 556, "K": 722, "L": 611, "[": 333, "]": 333, "^": 584,
    "b": 611, "c": 556, "d": 611, "f": 333, "g": 611, "h": 611, "i": 278, "j": 278,
    "k": 556, "l": 278, "m": 889, "n": 611, "o": 611, "p": 611, "q": 611, "r": 389,
    "s": 556, "t": 333, "u": 611, "v": 556, "w": 778, "x": 556, "y": 556,
    "{": 389, "|": 280, "}": 389, "“": 500, "”": 500, "’": 278,
})
for _d in "0123456789":
    _REG[_d] = 556
    _BOLD[_d] = 556
DEFAULT = 722
ASCENT, DESCENT, DESCENT_NONE = 0.74, 0.21, 0.02
_DESCENDERS = set("gjpqy,;()[]{}_|Q‡")
MIN_TEXT_PT, MIN_LINE_PT, MAX_DEPTH_PT, CAPTION_LEADING = 4.5, 0.5, 660, 12
CLEAR = 0.25          # pt two text boxes must stand apart to pass
INSIDE = -0.005       # a text box must lie inside its cell (rounding tolerance only)


def advance(s, size, bold=False):
    table = _BOLD if bold else _REG
    return sum(table.get(ch, DEFAULT) for ch in s) * size / 1000.0


def wrap_lines(s, size, width, bold=False):
    """Greedy word wrap; returns the lines."""
    lines, cur = [], ""
    for word in s.split():
        trial = word if not cur else cur + " " + word
        if advance(trial, size, bold) <= width:
            cur = trial
        else:
            lines.append(cur)
            cur = word
    if cur:
        lines.append(cur)
    return lines


class Registry:
    def __init__(self):
        self.texts, self.strokes = [], []

    def text(self, x, y, s, size, anchor="start", bold=False, rot=None, cell=None,
             slot=None):
        w = advance(s, size, bold)
        asc = ASCENT * size
        desc = (DESCENT if any(c in _DESCENDERS for c in s) else DESCENT_NONE) * size
        if rot == -90:                       # reads bottom to top
            y1 = {"start": y, "middle": y + w / 2, "end": y + w}[anchor]
            box = (x - asc, y1 - w, x + desc, y1)
        else:
            x0 = {"start": x, "middle": x - w / 2, "end": x - w}[anchor]
            box = (x0, y - asc, x0 + w, y + desc)
        self.texts.append(dict(s=s, size=size, box=box, cell=cell, slot=slot, width=w))

    def stroke(self, w):
        self.strokes.append(w)

    def check(self, canvas, artwork_depth, caption_lines):
        fails, margins = [], {}
        W, H = canvas
        for t in self.texts:
            x0, y0, x1, y1 = t["box"]
            if t["size"] < MIN_TEXT_PT:
                fails.append(("lettering", t["s"], f"{t['size']} pt"))
            if x0 < 0 or y0 < 0 or x1 > W or y1 > H:
                fails.append(("off canvas", t["s"], f"box {x0:.1f},{y0:.1f},{x1:.1f},{y1:.1f}"))
            if t["cell"]:
                c = t["cell"]
                m = min(x0 - c[0], c[2] - x1, y0 - c[1], c[3] - y1)
                key = t["slot"] or "cell"
                if key not in margins or m < margins[key][0]:
                    margins[key] = (m, t["s"], t["width"], c[2] - c[0], c[3] - c[1])
                if m < INSIDE:
                    fails.append(("cell", f"{key}: “{t['s']}”",
                                  f"text {t['width']:.1f} pt in a {c[2] - c[0]:.1f} x "
                                  f"{c[3] - c[1]:.1f} pt cell; smallest margin {m:.2f} pt"))
        n = len(self.texts)
        worst_pair = None
        for i in range(n):
            a = self.texts[i]["box"]
            for j in range(i + 1, n):
                b = self.texts[j]["box"]
                gap = max(b[0] - a[2], a[0] - b[2], b[1] - a[3], a[1] - b[3])
                if worst_pair is None or gap < worst_pair[0]:
                    worst_pair = (gap, self.texts[i]["s"], self.texts[j]["s"])
                if gap < CLEAR:
                    fails.append(("overlap", f"“{self.texts[i]['s']}” and “{self.texts[j]['s']}”",
                                  f"gap {gap:.2f} pt"))
        if self.strokes and min(self.strokes) < MIN_LINE_PT:
            fails.append(("line", "thinnest stroke", f"{min(self.strokes)} pt"))
        depth = artwork_depth + caption_lines * CAPTION_LEADING
        if depth > MAX_DEPTH_PT:
            fails.append(("depth", "artwork + caption", f"{depth} pt"))
        return dict(
            fails=fails, margins=margins, worst_pair=worst_pair,
            min_text=min(t["size"] for t in self.texts),
            n_min_text=sum(1 for t in self.texts if t["size"] == MIN_TEXT_PT),
            min_stroke=min(self.strokes), n_texts=n, depth=depth)
