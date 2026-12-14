"""The figure's own table twin: one row per plotted number (item 23).

0.9.2 aggregates, figure-code proof (VAL-963); not the paper's figure.
"""
import csv

COLUMNS = ["id", "figure", "variant", "panel", "band", "set", "option", "shape", "measure", "value",
           "interval_lo", "interval_hi", "interval_kind", "n_units", "printed_text", "drawn_x",
           "axis_kind", "axis_lo", "axis_hi", "axis_x0", "axis_x1", "drawn", "source_files", "source_rows", "note"]


class PlotLog:
    def __init__(self, figure, variant):
        self.figure, self.variant, self.rows = figure, variant, []

    def add(self, panel, band, set_, option, shape, measure, agg=None, value=None, text="", note="",
            axis=None, drawn="mark"):
        """agg: an Agg (median over units, interval, sources); value: a plain value when no Agg."""
        rid = len(self.rows) + 1
        if agg is not None:
            val, lo, hi = agg.value, agg.lo, agg.hi
            kind = "" if agg.lo is None else ("min-max" if agg.caps else "2.5th-97.5th percentile (type 7)")
            n, srcs = agg.n, agg.srcs
            if agg.n_missing:
                note = (note + "; " if note else "") + f"{agg.n_missing} unit(s) with no value, left out"
        else:
            val, lo, hi, kind, n, srcs = value, None, None, "", 1 if value is not None else 0, []
        ax = (axis or ("", "", "", "", ""))
        ax = tuple(ax) + ("",) * (5 - len(ax))
        self.rows.append(dict(
            id=rid, figure=self.figure, variant=self.variant, panel=panel, band=band, set=set_,
            option=option, shape=shape, measure=measure, value=val, interval_lo=lo, interval_hi=hi,
            interval_kind=kind, n_units=n, printed_text=text, drawn_x=None, axis_kind=ax[0],
            axis_lo=ax[1], axis_hi=ax[2], axis_x0=ax[3], axis_x1=ax[4], drawn=drawn,
            source_files=";".join(sorted({s[0] for s in srcs})),
            source_rows=";".join(f"{s[0]}:{s[1]}" for s in srcs), note=note))
        return rid

    def set_x(self, rid, x):
        self.rows[rid - 1]["drawn_x"] = round(x, 2)

    def write(self, path):
        with open(path, "w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(COLUMNS)
            for r in self.rows:
                w.writerow(["" if r[c] is None else r[c] for c in COLUMNS])
