"""F-K, the truth-accuracy figure of KIT-295 section 9.6, drawn from the 0.9.2 aggregates.

0.9.2 aggregates, figure-code proof (VAL-963); not the paper's figure.
Layout from make_wireframe_truth.py (valves 0 and 1). Variants A (r1.9) and B (restart) as in kit295_fj.
"""
import math

from kit295_canvas import AXIS, GRID, H, INK, MARK, SEC, TICK, TINT, W, Canvas, tw
from kit295_plotlog import PlotLog
from kit295_fj import (SIG, OPT_A, OPT_B, LIMPA_OPTS, PROOF, ds, gfmt, ladder, count_ladder, lab, truth_cells)
from kit295_reader import PRIMARY, TRUTH
import printcheck as pc

CELL = {  # per set: kinds of the three columns
}


def sets(res):
    la = "LCMS_Pos"
    p = PRIMARY
    sl = ds(res, "r5a", "seqc")
    seqc_c = seqc_centred(sl, p["seqc"])
    return [
        dict(omic="PROTEOMICS", name="PXD055981 p15 (DIA)", label="weighed yeast amounts; 16 runs", e_kind="twin_fdp",
             ftitle="FDP = false / calls", tr="hatched", tr_text="not applicable: one unit per group", oracle=True,
             lanes={"circle": ds(res, "r1a", "p15"), "diamond": ds(res, "r1b", "p15")},
             c=p["p15"], t="k160", err="positive"),
        dict(omic="PROTEOMICS", name="Cox (PXD000279)", label="E. coli spike, human null; 6 samples", e_kind="twin_fdp",
             ftitle="FDP = false / calls", tr="hatched", tr_text="not applicable: one unit per group", oracle=True,
             lanes={"circle": ds(res, "r2", "cox")}, c=p["cox"], t="k161", err="positive", r16=True),
        dict(omic="PROTEOMICS", name="IonStar (PXD057758)", label="circle: share truth · triangle: fold truth; 20 runs",
             e_kind="truth_fdp", ftitle="FDP = false / calls", tr="hatched",
             tr_text="not applicable: one unit per group", oracle=True,
             lanes={"circle": ds(res, "r2", "ion1"), "tri_up": ds(res, "r2", "ion1")}, c=p["ion1"],
             t="k161share", t2="k161fold", err="positive"),
        dict(omic="PROTEOMICS", name="TMT (PXD015258)", label="UPS1 spike-in truth; 50 samples", e_kind="twin_fdp",
             ftitle="FDP = false / calls", tr="variant", oracle=True,
             lanes={"circle": ds(res, "r2", "tmt"), "square": ds(res, "r3", "tmt_tech")}, c=p["tmt"], t="k162",
             err="positive"),
        dict(omic="TRANSCRIPTOMICS", name="SEQC (6 sites)", label=("ERCC, A against B; error: qPCR, centred" if seqc_c else
                    "ERCC; uncentred: centred measure not in the 0.9.2 aggregates"),
             centred=seqc_c,
             e_kind="truth_fdp", ftitle="FDP = false / calls", tr="hatched",
             tr_text="not available: technical replicates are summed", units=True,
             lanes={"circle": sl}, c=p["seqc"], t="k163ercc", err="qpcr"),
        dict(omic="TRANSCRIPTOMICS", name="Quartet RNA (quartet_bal)", label="reference built partly from these batches",
             e_kind="outside", ftitle="calls outside ref. DEG set", tr="hatched",
             tr_text="not available: technical replicates are summed",
             lanes={"circle": ds(res, "r4a1", "quartet_bal")}, c=p["quartet_bal"], t="k163", err="positive"),
        dict(omic="TRANSCRIPTOMICS", name="Schurch (schurch_full)",
             label="agreement with edgeR and DESeq2 on the same libraries", e_kind="twin_fdp",
             ftitle="not in reference / calls", tr="hatched", tr_text="not available: technical replicates are summed",
             lanes={"circle": ds(res, "r5b", "schurch_full")}, c=p["schurch_full"], t="k163", err="null"),
        dict(omic="METABOLOMICS", name="Quartet T-L4 (tl4_a15)", label="consensus reference; 11 external controls",
             e_kind="controls", ftitle="false calls among 11", e_max=11, tr="variant",
             lanes={"circle": ds(res, "r6a", "A15"), "square": ds(res, "r6a", "A15", design="B")},
             c=p["A15"], t="k166", err="positive"),
        dict(omic="LIPIDOMICS · NULL SET", name="ST002402 (lipid_full)", label="null set: every call is false; 5 splits",
             e_kind="rate", ftitle="false calls / tested", tr="hatched", tr_text="not applicable: aliquots of one material",
             units=True, null=True, lanes={"circle": ds(res, "r9", "lipid_full", assay=la)}, c=p["lipid_full"],
             t="k165", err="null"),
    ]


def seqc_centred(d, c):
    """True when the counted run has the centred qPCR measures for SEQC (the 0.9.2 aggregates do not)."""
    return any(d.metric_agg(o, m, contrast=c, detail="k163qpcr").ok
               for o in d.options() for m in ("qpcr_bias_centred", "qpcr_rmse_centred"))


def pseudo_band(st, detail=None):
    return dict(e_kind="fdp" if st["e_kind"] == "twin_fdp" else st["e_kind"], contrast=st["c"], truth=detail or st["t"])


def cell_values(st, d, opt, shape):
    """((e Agg, text, measure), (f Agg, text, measure)) for one lane."""
    from kit295_fj import e_value, f_value
    kind = st["e_kind"]
    if kind == "truth_fdp":
        det = st.get("t2") if shape == "tri_up" else st["t"]
        (ea, et), (fa, ft) = truth_cells(d, opt, st["c"], det)
        return (ea, et, "truth_fdp"), (fa, ft, "truth_tpr")
    ea, et = e_value(pseudo_band(st), d, opt)
    fa, ft = f_value(None, d, opt) if not st.get("null") else (d.twin_agg(opt, "tpr"), "")
    mname = {"twin_fdp": "fdp", "outside": "truth_calls_outside_reference", "controls": "truth_n_null_calls",
             "rate": "truth_null_call_rate"}[kind]
    if kind == "twin_fdp":
        mname = "fdp"
    if st.get("r16") and opt == "supplied_controls":
        # EDITS.tsv R-16: the Cox supplied-controls FDP rests on 2 tested nulls and is not a null-class FDP
        ea, et = type(ea)([None], [("", 0)]), ""
    return (ea, et, mname), (fa, ft, "tpr")


def err_values(st, d, opt, shape):
    """(bias Agg, RMSE Agg, measure label) in log2 units; SEQC is centred when the centred measures exist."""
    c = st["c"]
    t = st.get("t2") if shape == "tri_up" else st["t"]
    if st["err"] == "qpcr":
        fr = "centred" if st["centred"] else "uncentred"
        return (d.metric_agg(opt, f"qpcr_bias_{fr}", contrast=c, detail="k163qpcr"),
                d.metric_agg(opt, f"qpcr_rmse_{fr}", contrast=c, detail="k163qpcr"), "qpcr " + fr)
    cls = st["err"]
    return (d.metric_agg(opt, "truth_bias", contrast=c, detail=f"{t} uncentred {cls}"),
            d.metric_agg(opt, "truth_rmse", contrast=c, detail=f"{t} uncentred {cls}"), f"uncentred {cls}")


class FK:
    G_X0, G_W, G_GAP = 76, 139, 4
    LAB_R = 70
    BLOCK_TOP, B_HEAD, B_AXIS, B_GAP = 24, 28, 13, 6

    def __init__(self, res, variant, valve, worst=False):
        self.res, self.variant, self.valve, self.worst = res, variant, valve, worst
        self.OPT = OPT_A if variant == "A" else OPT_B
        self.NB = len(self.OPT)
        self.BAND = 70 / self.NB
        self.cv = Canvas()
        self.log = PlotLog("F-K", variant)
        self.sets = sets(res)
        v = valve
        self.FALSE, self.FALSE_C = (0, 34), (36, 58)
        self.TRUE, self.TRUE_C = (62, 90), (91.5, 102.5)
        self.ERR = (107, 139)
        if v >= 1:
            self.FALSE_C = (35, 62)
            self.TRUE, self.TRUE_C = (63, 90), (91, 103)
        self.STACK = (-1.0, 3.9) if v >= 1 else (-0.7, 4.2)
        self.BH = self.B_HEAD + 70 + self.B_AXIS
        self.LANE = 2.4

    def lanes_of(self, y, two):
        h = self.BAND / 2
        if two:
            return [(y + self.STACK[0], y - h, y + 0.25), (y + self.STACK[1], y + 0.25, y + h)]
        return [(y + 1.6, y - h, y + h)]

    def drawn_lanes(self, st, opt):
        out = []
        for shape, d in st["lanes"].items():
            if opt not in d.options() or (opt == "technical_replicates") != (shape == "square"):
                continue
            if shape == "diamond" and opt not in LIMPA_OPTS:
                continue
            out.append((shape, d))
        return out

    def prepass(self):
        self.emax, self.errmax = {}, {}
        for st in self.sets:
            mx = 0.0
            for opt, _ in self.OPT:
                for shape, d in self.drawn_lanes(st, opt):
                    (ea, _t, _m), _f = cell_values(st, d, opt, shape)
                    for x in (ea.value, ea.lo, ea.hi):
                        if x is not None:
                            mx = max(mx, x)
            if "e_max" in st:
                self.emax[st["name"]] = st["e_max"]
            elif st["e_kind"] in ("twin_fdp", "truth_fdp", "rate"):
                self.emax[st["name"]] = ladder(mx, (0.05, 0.1, 0.25, 0.5, 1))
            else:
                self.emax[st["name"]] = count_ladder(mx)
        for b in range(3):                                   # R5: one symmetric axis per block row
            mx_err = 0.0
            for st in self.sets[b * 3:b * 3 + 3]:
                for opt, _ in self.OPT:
                    for shape, d in self.drawn_lanes(st, opt):
                        bi, rm, _l = err_values(st, d, opt, shape)
                        for x in (bi.value, rm.value):       # marks and ticks only, not whiskers
                            if x is not None:
                                mx_err = max(mx_err, abs(x))
            self.errmax[b] = ladder(mx_err, (0.5, 1, 2, 5))

    def xs(self, gx, strip, v, vmax):
        x0, x1 = gx + strip[0], gx + strip[1]
        t = v / vmax
        return (x1, 1) if t > 1 else (x0 + max(t, 0) * (x1 - x0), 0)

    def xe(self, gx, v, b):
        mid = gx + (self.ERR[0] + self.ERR[1]) / 2
        half = (self.ERR[1] - self.ERR[0]) / 2
        t = v / self.errmax[b]
        if t > 1:
            return mid + half, 1
        if t < -1:
            return mid - half, -1
        return mid + t * half, 0

    def build(self):
        self.prepass()
        cv = self.cv
        cv.reg.stroke(0.6)
        cv.rect(0, 0, W, H, fill="#ffffff")
        cv.rect(1, 1, W - 2, 9.5, fill="#ffffff", stroke=INK, sw=0.6)
        cv.text(252, 8, PROOF + ". Labels are DRAFT. " + SIG + ".", 5.2, "middle", weight="bold", measure=False)
        cv.text(4, 19.5, "Calls and fold changes against each set's truth or reference. Same option rows as the "
                "composite; point values with counts.", 5.4, weight="bold", measure=False)
        for b in range(3):
            self.draw_block(b)
        self.draw_key()
        self.draw_caption()

    def draw_block(self, b):
        cv, log, BAND, NB = self.cv, self.log, self.BAND, self.NB
        T = self.BLOCK_TOP + b * (self.BH + self.B_GAP)
        b0 = T + self.B_HEAD
        by = lambda i: b0 + i * BAND + BAND / 2
        bottom = b0 + NB * BAND
        for i, (opt, label) in enumerate(self.OPT):
            cv.text(self.LAB_R, by(i) + 1.9, label, 5.4, "end", weight="bold" if i == 0 else "normal",
                    cell=(2, by(i) - BAND / 2, self.LAB_R + 1, by(i) + BAND / 2), slot="option label")
        if self.variant == "A":
            for edge in (0, 1, 4, 6, 7):
                cv.line(14, b0 + edge * BAND, W - 1, b0 + edge * BAND, AXIS, 0.5)
        for j in range(3):
            st = self.sets[b * 3 + j]
            self.draw_set(st, T, b0, by, bottom)

    def draw_set(self, st, T, b0, by, bottom):
        cv, log, BAND, NB = self.cv, self.log, self.BAND, self.NB
        j = self.sets.index(st) % 3
        self.b = self.sets.index(st) // 3
        gx = self.G_X0 + j * (self.G_W + self.G_GAP)
        G_W = self.G_W
        null = st.get("null", False)
        gcell = lambda y0, y1: (gx - 1, y0, gx + G_W + 1, y1)
        FALSE, TRUE, TRUE_C, FALSE_C, ERR = self.FALSE, self.TRUE, self.TRUE_C, self.FALSE_C, self.ERR
        if null:
            cv.rect(gx - 2, T, G_W + 3, self.BH - 1, fill=TINT)
            if self.variant == "A":
                for edge in (0, 1, 4, 6, 7):
                    cv.line(gx - 2, b0 + edge * BAND, W - 1, b0 + edge * BAND, AXIS, 0.5)
        cv.line(gx, T + 6.5, gx + G_W, T + 6.5, INK, 0.5)
        cv.text(gx, T + 4.6, st["omic"], 4.6, fill=SEC, cell=gcell(T, T + 6.3), slot="omic spanner")
        cv.text(gx, T + 13, st["name"], 5.4, weight="bold", cell=gcell(T + 6.8, T + 14.5), slot="set name")
        cv.text(gx, T + 19, st["label"], 4.5, fill=SEC, cell=gcell(T + 14.5, T + 20.5), slot="truth or reference label")
        cv.text(gx + FALSE[0], T + 25.6, st["ftitle"], 4.5, cell=(gx - 1, T + 20.5, gx + TRUE[0] - 1, b0),
                slot="false-side title")
        cv.text(gx + TRUE[0], T + 25.6, "true / positives", 4.5,
                cell=(gx + TRUE[0] - 1, T + 20.5, gx + ERR[0] - 1, b0), slot="true-calls title")
        cv.text(gx + ERR[0], T + 25.6, "log2 error", 4.5, cell=(gx + ERR[0] - 1, T + 20.5, gx + G_W + 1, b0),
                slot="error title")
        strips = [FALSE] + ([] if null else [TRUE])
        for (s0, s1) in strips:
            cv.line(gx + s0, b0, gx + s0, bottom, AXIS, 0.5)
            cv.line(gx + s1, b0, gx + s1, bottom, GRID, 0.5)
            cv.line(gx + s0, bottom, gx + s1, bottom, AXIS, 0.5)
        emid = gx + (ERR[0] + ERR[1]) / 2
        cv.line(gx + ERR[0], bottom, gx + ERR[1], bottom, AXIS, 0.5)
        cv.line(emid, b0, emid, bottom, AXIS, 0.5)
        if null:
            hx = gx + TRUE[0]
            cv.rect(hx, b0, 40, NB * BAND, fill="url(#hatch)")
            cv.rect(hx + 1.5, b0 + 23, 37, 24, fill="#ffffff")
            for k, wd in enumerate(("not applicable:", "no positives", "exist")):
                cv.text(hx + 20, b0 + 30 + k * 6.2, wd, 4.5, "middle", SEC,
                        cell=(hx + 1.5, b0 + 23, hx + 38.5, b0 + 47), slot="status words")
        ay = bottom + 6.2
        acell = (gx - 1, bottom + 0.5, gx + G_W + 1, bottom + self.B_AXIS)
        emax = self.emax[st["name"]]
        cv.text(gx + FALSE[0], ay, "0", 4.5, "start", SEC, cell=acell, slot="axis label")
        cv.text(gx + FALSE[1], ay, lab(emax), 4.5, "end", SEC, cell=acell, slot="axis label")
        if not null:
            cv.text(gx + TRUE[0], ay, "0", 4.5, "start", SEC, cell=acell, slot="axis label")
            cv.text(gx + TRUE[1], ay, "1", 4.5, "end", SEC, cell=acell, slot="axis label")
        h = lab(self.errmax[self.b])
        cv.text(gx + ERR[0], ay, "−" + h, 4.5, "start", SEC, cell=acell, slot="axis label")
        cv.text(emid, ay, "0", 4.5, "middle", SEC, cell=acell, slot="axis label")
        cv.text(gx + ERR[1], ay, h, 4.5, "end", SEC, cell=acell, slot="axis label")

        for i, (opt, _l) in enumerate(self.OPT):
            y = by(i)
            if st["tr"] == "hatched" and opt == "technical_replicates":
                cv.rect(gx, y - BAND / 2 + 0.8, G_W, BAND - 1.6, fill="url(#hatch)")
                wbox = tw(st["tr_text"], 4.5) + 4
                cv.rect(gx + G_W / 2 - wbox / 2, y - 3.2, wbox, 6.4, fill="#ffffff")
                cv.text(gx + G_W / 2, y + 1.6, st["tr_text"], 4.5, "middle", SEC,
                        cell=(gx, y - BAND / 2, gx + G_W, y + BAND / 2), slot="status words")
                continue
            self.draw_option(st, gx, opt, y, strips, emid, null)

    def draw_option(self, st, gx, opt, y, strips, emid, null):
        cv, log, LANE = self.cv, self.log, self.LANE
        lanes = self.drawn_lanes(st, opt)
        if not lanes:
            self.draw_refused(st, gx, opt, y)
            return
        multi = len(lanes) > 1
        ys = {}
        for k, (shape, d) in enumerate(lanes):
            ys[shape] = y + (-LANE if k == 0 else LANE) if multi else y
        if len(lanes) == 1 and "circle" in st["lanes"] and "diamond" in st["lanes"]:
            ys["circle"] = y - LANE                     # keep the route lane position, as F-J
        tl = self.lanes_of(y, multi)
        for k, (shape, d) in enumerate(lanes):
            yy = ys[shape]
            (ea, et, em), (fa, ft, fm) = cell_values(st, d, opt, shape)
            for pname, strip, agg, mname in (("e", self.FALSE, ea, em), ("f", self.TRUE, fa, fm)):
                if pname == "f" and null:
                    continue
                vmax = self.emax[st["name"]] if pname == "e" else 1.0
                if opt != "none":
                    (na, _t, _m), (nf, _t2, _m2) = cell_values(st, d, "none", shape)
                    nag = na if pname == "e" else nf
                    if nag.ok:
                        xn, _ = self.xs(gx, strip, nag.value, vmax)
                        cv.rid = log.add(pname, st["name"], d.set, "none", "none tick", mname, agg=nag,
                                         axis=("linear", 0, vmax, gx + strip[0], gx + strip[1]), drawn="tick",
                                         note=f"baseline of the {shape} lane")
                        log.set_x(cv.rid, xn)
                        cv.line(xn, yy - (2.0 if multi else 2.8), xn, yy + (2.0 if multi else 2.8), TICK, 0.9)
                        cv.rid = None
                if not agg.ok:
                    note = "R-16 (EDITS.tsv): computed on 2 tested nulls, not a null-class FDP" \
                        if (st.get("r16") and opt == "supplied_controls" and pname == "e") \
                        else self.reason(st, mname, d, opt)
                    cv.rid = log.add(pname, st["name"], d.set, opt, shape, mname, value=None, note=note,
                                     drawn="not computable glyph")
                    cv.not_computable(gx + strip[0] + 0.4 * (strip[1] - strip[0]), yy)
                    cv.rid = None
                    continue
                x, pin = self.xs(gx, strip, agg.value, vmax)
                cv.rid = log.add(pname, st["name"], d.set, opt, shape, mname, agg=agg, axis=("linear", 0, vmax, gx + strip[0], gx + strip[1]),
                                 text=et if pname == "e" else ft)
                log.set_x(cv.rid, x)
                if agg.lo is not None:
                    xl, _ = self.xs(gx, strip, agg.lo, vmax)
                    xh, _ = self.xs(gx, strip, agg.hi, vmax)
                    cv.whisker(xl, xh, yy, caps=agg.caps)
                if pin:
                    cv.off_scale(x, yy, pin, shape)
                else:
                    cv.shape(shape, x, yy, True)
                cv.rid = None
            # error: RMSE (open tick) first, then the bias mark on top of it (F-04)
            bias, rmse, frame = err_values(st, d, opt, shape)
            ax = ("linear", -self.errmax[self.b], self.errmax[self.b], gx + self.ERR[0], gx + self.ERR[1])
            if rmse.ok:
                xr, pr = self.xe(gx, rmse.value, self.b)
                cv.rid = log.add("error", st["name"], d.set, opt, shape, "truth_rmse " + frame, agg=rmse,
                                 axis=ax, drawn="open tick")
                log.set_x(cv.rid, xr)
                if pr:
                    cv.off_scale(xr, yy, pr, shape)
                else:
                    cv.open_tick(xr, yy, h=1.9 if multi else 2.4)
                cv.rid = None
            if bias.ok:
                xb, pb = self.xe(gx, bias.value, self.b)
                cv.rid = log.add("error", st["name"], d.set, opt, shape, "truth_bias " + frame, agg=bias, axis=ax)
                log.set_x(cv.rid, xb)
                if bias.lo is not None:
                    cv.whisker(self.xe(gx, bias.lo, self.b)[0], self.xe(gx, bias.hi, self.b)[0], yy, caps=bias.caps)
                if pb:
                    cv.off_scale(xb, yy, pb, shape)
                else:
                    cv.shape(shape, xb, yy, True)
                cv.rid = None
            else:
                cv.rid = log.add("error", st["name"], d.set, opt, shape, "truth_bias " + frame, value=None,
                                 note=self.reason(st, "truth_bias", d, opt), drawn="not computable glyph")
                cv.not_computable(emid, yy)
                cv.rid = None
        # counts beside the marks
        FALSE_C, TRUE_C = self.FALSE_C, self.TRUE_C
        for k, (shape, d) in enumerate(lanes):
            yy, c0, c1 = tl[k] if multi else tl[0]
            (ea, et, _m), (fa, ft, _m2) = cell_values(st, d, opt, shape)
            if et:
                cv.text(gx + (FALSE_C[0] + FALSE_C[1]) / 2, yy, self.W(st, "e", et), 4.5, "middle", SEC,
                        cell=(gx + FALSE_C[0], c0, gx + FALSE_C[1], c1),
                        slot=f"false-side count, {st['name'].split(' (')[0]}")
            if ft and not null:
                cv.text(gx + (TRUE_C[0] + TRUE_C[1]) / 2, yy, self.W(st, "f", ft), 4.5, "middle", SEC,
                        cell=(gx + TRUE_C[0], c0, gx + TRUE_C[1], c1), slot="positives tested")
        if st.get("oracle") and opt == "supplied_controls":
            cv.text(gx + self.ERR[0] - 3.6, y + 1.8, "‡", 5.5, "start", INK,
                    cell=(gx + self.ERR[0] - 3.8, y - self.BAND / 2, gx + self.ERR[0] - 0.2, y + self.BAND / 2),
                    slot="near-oracle mark")

    WORST = {"twin_fdp": ("8888.5/8888", "8888"), "truth_fdp": ("8888.5/8888", "8888"),
             "outside": ("88888/88888", "8888"), "controls": ("88; ws 88.5", "8888"), "rate": ("888.5/888", "")}

    def W(self, st, slot, s):
        """The printed string, or the declared worst-case string of the slot in worst-case mode (no new valve)."""
        if not self.worst or not s:
            return s
        return self.WORST[st["e_kind"]][0 if slot == "e" else 1]

    def reason(self, st, mname, d, opt):
        """The metrics status of the measure, verbatim, as the table note (F-17)."""
        meas = {"fdp": "truth_fdp", "tpr": "truth_tpr"}.get(mname, mname)
        c, t = st["c"], st["t"]
        if meas.startswith("truth_bias") or meas.startswith("truth_rmse"):
            return "not computable or not tested: no value in the aggregates"
        res = d.metric_status(opt, meas, contrast=c, detail=t)
        res = sorted(set(x for x in res if x != "computed")) or ["no value in the aggregates"]
        return "not computable or not tested: " + "; ".join(res)

    def draw_refused(self, st, gx, opt, y):
        """R2: a refused or failed cell is hatched across the set's panels, with its class."""
        cv, log = self.cv, self.log
        ref = [(k, d) for k, d in st["lanes"].items() if d.status(opt) in ("refused", "failed")
               and ((opt == "technical_replicates") == (k == "square")) and (k != "diamond" or opt in LIMPA_OPTS)]
        if not ref:
            return
        k, d = ref[0]
        kind, cls = d.status(opt), d.refusal_class(opt)
        txt = f"{kind}: {cls}"
        cv.rect(gx, y - self.BAND / 2 + 0.8, self.G_W, self.BAND - 1.6, fill="url(#hatch)")
        wbox = tw(txt, 4.5) + 4
        cv.rect(gx + self.G_W / 2 - wbox / 2, y - 3.2, wbox, 6.4, fill="#ffffff")
        cv.rid = log.add("e", st["name"], d.set, opt, "status", "outcome", value=kind, text=txt,
                         note="cell record: " + cls, drawn="hatch")
        cv.text(gx + self.G_W / 2, y + 1.6, txt, 4.5, "middle", SEC,
                cell=(gx, y - self.BAND / 2, gx + self.G_W, y + self.BAND / 2), slot="status words")
        cv.rid = None

    def draw_key(self):
        cv = self.cv
        KY = self.BLOCK_TOP + 3 * self.BH + 2 * self.B_GAP + 1
        cv.line(2, KY, W - 1, KY, AXIS, 0.5)
        KS = 4.5

        def k_tick(x, y): cv.line(x + 1, y - 2.8, x + 1, y + 2.8, TICK, 0.9); return 3
        def k_circle(x, y): cv.circle(x + 2, y); return 5
        def k_diamond(x, y): cv.diamond(x + 2.2, y); return 5.5
        def k_triangle(x, y): cv.tri_up(x + 2.2, y); return 5.5
        def k_square(x, y): cv.square(x + 2, y); return 5
        def k_otick(x, y): cv.open_tick(x + 1.5, y); return 4
        def k_caps(x, y): cv.whisker(x, x + 9, y); return 10.5
        def k_plain(x, y): cv.whisker(x, x + 9, y, caps=False); return 10.5
        def k_hatch(x, y): cv.rect(x, y - 2.3, 8, 4.6, fill="url(#hatch)", stroke=AXIS, sw=0.5); return 9.5
        def k_nc(x, y): cv.not_computable(x + 2.2, y); return 5.5

        KEY = [
            [k_tick, "grey tick = none (the baseline, not a target);", k_circle, "mark = option"],
            ["Shape = which run or truth:", k_circle, "the set; IonStar share truth", k_triangle,
             "IonStar fold truth", k_diamond, "DIA with limpa (its two legacy modes: supplement)",
             k_square, "design variant, against its own none"],
            ["log2 error:", k_circle, "mark = bias,", k_otick, "open tick = RMSE"],
            [k_caps, "min–max across units", k_plain, "2.5th–97.5th percentile; no whisker = one run"],
            [k_hatch, "not applicable, not offered, refused or failed (class named)", k_nc, "not computable or not tested"],
            ["‡ near-oracle"],
            ["Counts beside: false / calls (or as titled); positives tested"]]

        def ew(e):
            return sum(tw(p, KS) + 2.5 if isinstance(p, str) else 7 for p in e)

        laid = []
        kx, kline = 4, 0
        for entry in KEY:
            if kx + ew(entry) > W - 2:
                kx, kline = 4, kline + 1
            yy = KY + 6 + kline * 6.6
            for part in entry:
                if isinstance(part, str):
                    laid.append((kx, yy, part))
                    kx += tw(part, KS) + 2.5
                else:
                    kx += part(kx, yy - 1.6) + 1
            kx += 5
        self.ART = int(KY + 6 + kline * 6.6 + 4)
        self.key_lines = kline + 1
        for (x, y, part) in laid:
            cv.text(x, y, part, KS, cell=(2, KY + 0.5, W - 1, self.ART + 0.5), slot="key")

    def tests_sentence(self):
        if self.res.da_checked():
            return "limma-voom for Quartet RNA and Schurch, edgeR QL for SEQC; Wilcoxon cells are a supplement, not drawn"
        return "0.9.2 code: edgeR QL on every transcriptomics set"

    def caption(self):
        opts = ("same option rows as the composite, in the app's order; the default is tagged there" if self.variant == "B"
                else "same option rows and tier order as the composite")
        return (
            "Figure [y]. Truth accuracy of the RUV options, set by set (" + opts + "). For each set: the false side "
            "(false calls over calls; calls outside the reference for Quartet RNA; false calls among the 11 controls "
            "for T-L4; false calls over tested for the lipid null set), true calls over the positives tested by none, "
            "and the log2 fold-change error (mark: bias; open tick: RMSE; positives where they exist, nulls for "
            "Schurch and the lipid set; SEQC: qPCR, " + ("centred" if self.sets[4]["centred"] else "uncentred: centred measure not in the 0.9.2 aggregates") + "). Point values with counts; no feature-resampling "
            "interval. Transcriptomics calls: " + self.tests_sentence() + ". The grey tick is none, the baseline, not a target; the default is no RUV when no control list is held "
            "(with a list the app pre-selects supplied controls). ‡ Near-oracle: the supplied controls are the "
            "truth nulls. Cox, supplied controls: false-side not drawn (computed on 2 tested nulls). Whiskers: across "
            "units only (SEQC sites, lipid splits). Quartet RNA: reference built partly from these batches. Schurch: "
            "agreement with edgeR and DESeq2 on the same libraries, not truth. Diamonds are DIA with limpa; squares "
            "are design variants against their own baseline. Descriptive, not a benchmark verdict: options are not "
            "ranked and sets are not pooled.")

    def draw_caption(self):
        cv = self.cv
        CY = self.ART
        self.CAPTION_LINES = int((H - CY) // 12)
        cv.rect(1, CY, W - 2, H - CY - 1, fill="#ffffff", stroke=AXIS, sw=0.5, extra='stroke-dasharray="2 2"')
        lines = pc.wrap_lines(self.caption(), 8.0, 494)
        self.caption_wrapped = len(lines)
        for k, ln in enumerate(lines):
            cv.out.append(f'<text x="5" y="{CY + 9 + k * 12:.1f}" font-size="8" fill="{INK}" data-caption="1">'
                          f'{ln.replace("&", "&amp;")}</text>')
        cv.text(W - 5, H - 4, f"artwork {CY} pt deep; allowance {H - CY} pt = {self.CAPTION_LINES} caption lines; "
                f"caption wraps to {len(lines)} lines at 8 pt Arial", 4.6, "end", SEC, measure=False)

    def svg(self):
        meta = f"F-K variant {self.variant} valve {self.valve}; {PROOF}"
        head = self.cv.header(f"F-K ({self.variant}): {PROOF}", self.ART, self.CAPTION_LINES, meta)
        return head + "\n" + "\n".join(self.cv.out) + "\n</svg>\n"

    def check(self):
        res = self.cv.reg.check((W, H), self.ART, self.CAPTION_LINES)
        if self.caption_wrapped > self.CAPTION_LINES:
            res["fails"].append(("caption", "caption lines", f"{self.caption_wrapped} lines; {self.CAPTION_LINES} fit"))
        res.update(figure="F-K", variant=self.variant, valve=self.valve, artwork=self.ART,
                   caption_lines=self.CAPTION_LINES, key_lines=self.key_lines, caption_wrapped=self.caption_wrapped)
        return res
