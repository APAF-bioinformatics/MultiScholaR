"""SVG primitives of the KIT-295 figures, ported from the declared wireframes
(tickets/kit/kit-295-figure-design/make_wireframe.py, make_wireframe_truth.py).

0.9.2 aggregates, figure-code proof (VAL-963); not the paper's figure.

Every text carries its cell and slot as data attributes, and the canvas gives
every mark a row id, so that printcheck_svg.py can run the declared print check
on the written SVG alone and the self-test can read each plotted value back.
"""
import os
import sys
from xml.sax.saxutils import escape, quoteattr

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import printcheck as pc  # noqa: E402

INK, SEC, MARK, TICK, GRID, AXIS, TINT = (
    "#1a1a1a", "#666666", "#8c8c8c", "#b8b8b8", "#e7e7e7", "#c2c2c2", "#f3f3f3")
W, H = 504, 660


def tw(s, size, bold=False):
    return pc.advance(s, size, bold)


def fnum(x):
    return f"{x:.2f}"


class Canvas:
    def __init__(self):
        self.out = []
        self.reg = pc.Registry()
        self.rid = None            # the plot-row id the next marks belong to
        self._norow = False

    # ---- attributes -------------------------------------------------------
    def _row(self):
        return f' data-row="{self.rid}"' if (self.rid is not None and not self._norow) else ""

    def text(self, x, y, s, size=5.4, anchor="start", fill=INK, weight="normal", rot=None,
             style="normal", cell=None, slot=None, measure=True):
        if measure:
            self.reg.text(x, y, s, size, anchor, weight == "bold", rot, cell, slot)
        tr = f' transform="rotate({rot} {x:.2f} {y:.2f})"' if rot is not None else ""
        meas = ""
        if measure:
            c = ",".join(fnum(v) for v in cell) if cell else ""
            meas = (f' data-m="1" data-cell="{c}" data-slot={quoteattr(slot or "")}'
                    f' data-rot="{"" if rot is None else rot}"')
        self.out.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" text-anchor="{anchor}" fill="{fill}" '
            f'font-weight="{weight}" font-style="{style}"{tr}{meas}>{escape(s)}</text>')

    def line(self, x1, y1, x2, y2, stroke=AXIS, w=0.5):
        self.reg.stroke(w)
        self.out.append(f'<line x1="{x1:.2f}" y1="{y1:.2f}" x2="{x2:.2f}" y2="{y2:.2f}" '
                        f'stroke="{stroke}" stroke-width="{w}"{self._row()}/>')

    def rect(self, x, y, w, h, fill="none", stroke="none", sw=0.5, extra=""):
        if stroke != "none":
            self.reg.stroke(sw)
        self.out.append(f'<rect x="{x:.2f}" y="{y:.2f}" width="{w:.2f}" height="{h:.2f}" '
                        f'fill="{fill}" stroke="{stroke}" stroke-width="{sw}" {extra}{self._row()}/>')

    def path(self, d, fill="none", stroke="none", sw=0.7):
        if stroke != "none":
            self.reg.stroke(sw)
        self.out.append(f'<path d="{d}" fill="{fill}" stroke="{stroke}" stroke-width="{sw}"{self._row()}/>')

    # ---- marks --------------------------------------------------------------
    @staticmethod
    def _fs(filled, ink):
        return (ink, "none") if filled else ("#ffffff", ink)

    def circle(self, x, y, r=1.6, filled=True, ink=MARK):
        fill, stroke = self._fs(filled, ink)
        if stroke != "none":
            self.reg.stroke(0.7)
        self.out.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{r}" fill="{fill}" stroke="{stroke}" '
                        f'stroke-width="0.7"{self._row()}/>')

    def diamond(self, x, y, r=2.1, filled=True, ink=MARK):
        fill, stroke = self._fs(filled, ink)
        self.path(f"M{x:.2f} {y - r:.2f} L{x + r:.2f} {y:.2f} L{x:.2f} {y + r:.2f} L{x - r:.2f} {y:.2f} Z",
                  fill, stroke)

    def square(self, x, y, s=3.2, filled=True, ink=MARK):
        fill, stroke = self._fs(filled, ink)
        self.rect(x - s / 2, y - s / 2, s, s, fill=fill, stroke=stroke, sw=0.7)

    def tri_down(self, x, y, r=2.3, filled=True, ink=MARK):
        fill, stroke = self._fs(filled, ink)
        self.path(f"M{x - r:.2f} {y - r * 0.8:.2f} L{x + r:.2f} {y - r * 0.8:.2f} L{x:.2f} {y + r:.2f} Z",
                  fill, stroke)

    def tri_up(self, x, y, r=2.1, filled=True, ink=MARK):
        fill, stroke = self._fs(filled, ink)
        self.path(f"M{x:.2f} {y - r:.2f} L{x + r:.2f} {y + r * 0.8:.2f} L{x - r:.2f} {y + r * 0.8:.2f} Z",
                  fill, stroke)

    def shape(self, name, x, y, filled=True):
        {"circle": self.circle, "diamond": self.diamond, "square": self.square,
         "tri_down": self.tri_down, "tri_up": self.tri_up}[name](x, y, filled=filled)

    def whisker(self, x1, x2, y, caps=True):
        """Interval over units; belongs to the mark's row but carries no row id of its own."""
        self._norow = True
        self.line(x1, y, x2, y, MARK, 0.6)
        if caps:
            self.line(x1, y - 1.5, x1, y + 1.5, MARK, 0.6)
            self.line(x2, y - 1.5, x2, y + 1.5, MARK, 0.6)
        self._norow = False

    def off_scale(self, x, y, side=1, shape="circle", filled=True):
        """RC3-05: the mark pinned at the axis limit, a double slash outside it."""
        self.shape(shape, x, y, filled)
        self._norow = True
        for dx in (2.6, 4.2):
            xx = x + side * dx
            self.line(xx - 0.9, y + 2.0, xx + 0.9, y - 2.0, INK, 0.6)
        self._norow = False

    def not_computable(self, x, y):
        """RC3-06: a slashed open circle."""
        self.circle(x, y, 1.8, filled=False, ink=INK)
        self._norow = True
        self.line(x - 1.9, y + 1.9, x + 1.9, y - 1.9, INK, 0.6)
        self._norow = False

    def open_tick(self, x, y, h=2.4):
        self.rect(x - 0.9, y - h, 1.8, 2 * h, fill="#ffffff", stroke=MARK, sw=0.6)

    # ---- document -----------------------------------------------------------
    def header(self, title, artwork, caption_lines, meta):
        return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{W * 2}" height="{H * 2}" '
                f'viewBox="0 0 {W} {H}" font-family="Arial, Helvetica, sans-serif" '
                f'data-artwork="{artwork}" data-caption-lines="{caption_lines}" data-meta={quoteattr(meta)}>\n'
                f'<title>{escape(title)}</title>\n'
                '<defs><pattern id="hatch" width="3" height="3" patternUnits="userSpaceOnUse" '
                'patternTransform="rotate(45)"><line x1="0" y1="0" x2="0" y2="3" stroke="#d2d2d2" '
                'stroke-width="0.6"/></pattern></defs>')
