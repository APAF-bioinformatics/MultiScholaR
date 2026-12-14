"""F-J, the composite figure of KIT-295 section 9, drawn from the 0.9.2 aggregates.

0.9.2 aggregates, figure-code proof (VAL-963); not the paper's figure.

Layout constants, valves and key are those of the declared wireframe
(tickets/kit/kit-295-figure-design/make_wireframe.py, print check valves 0 to 2).
Two layouts (KIT-295 restart plan section 6, D2 to D4):
  A "r1.9"    seven option bands as declared in 9.1 item 3.
  B "restart" Legacy Automatic and Legacy Manual are not drawn; rows follow the app's
              option order; no tier hairlines; the default and "Not advised" are tagged.
"""
import math

from kit295_canvas import (AXIS, GRID, H, INK, MARK, SEC, TICK, TINT, W, Canvas, tw)
from kit295_plotlog import PlotLog
from kit295_reader import Dataset, PRIMARY, TRUTH, num
import printcheck as pc

PROOF = "0.9.2 aggregates, figure-code proof (VAL-963); not the paper's figure"
RIGHT = 503
OPT_A = [("groups_all_features", "Groups, all features"), ("technical_replicates", "Technical replicates"),
         ("supplied_controls", "Supplied controls"), ("first_pass_nulls", "First-pass nulls"),
         ("legacy_automatic", "Legacy Automatic"), ("legacy_manual", "Legacy Manual"),
         ("none", "None (baseline)")]
# B: R/utils_omic_gui_config.R on origin/staging-merge-20261214e (KIT-400): the rows of each
# omicGuiRuvTable* list, groups_all_features, technical_replicates, supplied_controls,
# first_pass_nulls, [the two batch rows, not drawn], none, lines 2197-2242 (classic), 2253-2307
# (limpa), 2329-2365 (transcriptomics), 2380-2420 (lipids and metabolites); legacy rows are
# dropped from the screen by omicNormRuvMarkTable(), R/mod_omic_norm_panels.R:928.
OPT_B = [("groups_all_features", "Groups, all features"), ("technical_replicates", "Technical replicates"),
         ("supplied_controls", "Supplied controls"), ("first_pass_nulls", "First-pass nulls"),
         ("none", "No RUV")]
LIMPA_OPTS = {"groups_all_features", "supplied_controls", "first_pass_nulls", "none"}
# DRAFT tags (the owner sets the wording). Default: omicGuiRuvTable(selected = "none") at
# utils_omic_gui_config.R:1630-1631, 1625-1627, and DIA with limpa selected = "groups_all_features"
# at :2310 (VAL-832). "Not advised" is the note of first_pass_nulls: DIA with limpa :2271,
# lipids and metabolites :2403 (KIT-400, D5, M3b); transcriptomics and classic proteomics carry none.
TAGS = {
    ("dia", "groups_all_features"): "default with limpa",
    ("dia", "first_pass_nulls"): "not advised with limpa",
    ("dia", "none"): "default, standard DIA",
    ("tmt", "none"): "default", ("trx", "none"): "default",
    ("met", "none"): "default", ("met", "first_pass_nulls"): "not advised",
    ("lip", "none"): "default", ("lip", "first_pass_nulls"): "not advised",
}


def ds(res, key, set_=None, level=None, design="", assay=None, name=None):
    return Dataset(res, key, res.select(key, set_=set_, level=level, design=design), name or set_ or level, assay)


def bands(res):
    """The five sub-bands: datasets by shape, the panel b columns and the context sets."""
    la = "LCMS_Pos"
    return [
        dict(key="dia", ex="DIA · PXD055981 p15", nuis="run rank", e_kind="fdp",
             e_title="FDP = false calls / calls", f_tag=["weighed yeast amounts"], tr="unavailable",
             tr_text="not applicable: one unit per group", oracle=True, routes=True,
             ex_ds=ds(res, "r1a", "p15"), lanes={"circle": ds(res, "r1a", "p15"), "diamond": ds(res, "r1b", "p15")},
             cols=[("DIA", ds(res, "r1a", "p15")), ("DIA-l", ds(res, "r1b", "p15")),
                   ("Cox", ds(res, "r2", "cox")), ("Ion", ds(res, "r2", "ion1"))],
             ctx=[ds(res, "r2", "cox"), ds(res, "r2", "ion1")], contrast=PRIMARY["p15"], truth=TRUTH["p15"]),
        dict(key="tmt", ex="TMT · PXD015258 tmt", nuis="plex", e_kind="fdp", e_title="FDP = false calls / calls",
             f_tag=["UPS1 spike-in truth"], tr="variant", oracle=True, routes=False,
             ex_ds=ds(res, "r2", "tmt"), lanes={"circle": ds(res, "r2", "tmt"), "square": ds(res, "r3", "tmt_tech")},
             cols=[("TMT", ds(res, "r2", "tmt")), ("TMT-t", ds(res, "r3", "tmt_tech"))], ctx=[],
             contrast=PRIMARY["tmt"], truth=TRUTH["tmt"], sq_contrast=None),
        dict(key="trx", ex="exemplar: by the rule, at declaration", name="TRANSCRIPTOMICS", nuis="batch",
             e_kind="outside", e_title="calls outside reference DEG set",
             f_tag=["reference built partly", "from these batches"], tr="unavailable",
             tr_text="not available: technical replicates are summed first", oracle=False, routes=False,
             ex_ds=ds(res, "r4a1", "quartet_bal"), lanes={"circle": ds(res, "r4a1", "quartet_bal")},
             cols=[("Q-bal", ds(res, "r4a1", "quartet_bal")), ("Q-pr", ds(res, "r4a", "quartet_pairs")),
                   ("SEQC", ds(res, "r5a", "seqc")), ("Sch-f", ds(res, "r5b", "schurch_full")),
                   ("Sch-6", ds(res, "r5b", "schurch_n6")), ("Airw", ds(res, "r5a", "airway"))],
             ctx=[ds(res, "r4a", "quartet_pairs"), ds(res, "r5a", "seqc"), ds(res, "r5b", "schurch_full"),
                  ds(res, "r5b", "schurch_n6"), ds(res, "r5a", "airway")],
             contrast=PRIMARY["quartet_bal"], truth=TRUTH["quartet_bal"]),
        dict(key="met", ex="exemplar: tl4_a15, design A", name="METABOLOMICS", nuis="batch",
             e_kind="controls", e_title="false calls among 11 controls", e_max=11,
             f_tag=["consensus reference"], tr="variant", oracle=False, routes=False,
             ex_ds=ds(res, "r6a", "A15"),
             lanes={"circle": ds(res, "r6a", "A15"), "square": ds(res, "r6a", "A15", design="B")},
             cols=[("a15", ds(res, "r6a", "A15")), ("c0", ds(res, "r6a", level="tl4_c0", name="c0")),
                   ("c2", ds(res, "r6c", level="tl4_c2", name="c2")),
                   ("a15 B", ds(res, "r6a", "A15", design="B")),
                   ("c0 B", ds(res, "r6a", level="tl4_c0", design="B", name="c0")),
                   ("c2 B", ds(res, "r6c", level="tl4_c2", design="B", name="c2"))],
             ctx=[ds(res, "r6a", level="tl4_c0", name="c0"), ds(res, "r6c", level="tl4_c2", name="c2")],
             contrast=PRIMARY["A15"], truth=TRUTH["A15"]),
        dict(key="lip", ex="exemplar: lipid_full, N1", name="LIPIDOMICS", nuis="plate", e_kind="rate",
             e_title="false calls / tested (rate)", f_tag=None, tr="unavailable",
             tr_text="not applicable: aliquots of one material", oracle=False, routes=False, units=True,
             ref=True, ex_ds=ds(res, "r9", "lipid_full", assay=la),
             lanes={"circle": ds(res, "r9", "lipid_full", assay=la), "tri_down": ds(res, "r7a", "lipid_s0", assay=la)},
             cols=[("full", ds(res, "r9", "lipid_full", assay=la)), ("s0", ds(res, "r7a", "lipid_s0", assay=la)),
                   ("s1", ds(res, "r7b", "lipid_s1", assay=la)), ("s2", ds(res, "r8a", "lipid_s2", assay=la)),
                   ("s3", ds(res, "r8b", "lipid_s3", assay=la))],
             ctx=[ds(res, "r7b", "lipid_s1", assay=la), ds(res, "r8a", "lipid_s2", assay=la),
                  ds(res, "r8b", "lipid_s3", assay=la)],
             contrast=PRIMARY["lipid_full"], truth=TRUTH["lipid_full"]),
    ]


# ---- value access ---------------------------------------------------------------
def gfmt(v):
    return "NA" if v is None else f"{v:g}"


def e_value(band, d, opt):
    """(Agg, printed count text) of column e for one dataset and option."""
    kind, c, t = band["e_kind"], band["contrast"], band["truth"]
    if kind == "fdp":
        a = d.twin_agg(opt, "fdp")
        fc, nc = d.twin_agg(opt, "false_calls"), d.twin_agg(opt, "n_calls")
        txt = f"{gfmt(fc.value)}/{gfmt(nc.value)}" if a.ok else ""
        return a, txt
    if kind == "outside":
        a = d.metric_agg(opt, "truth_calls_outside_reference", contrast=c, detail=t)
        calls = d.metric_agg(opt, "calls_calls", contrast=c, detail="")
        return a, (f"{gfmt(a.value)}/{gfmt(calls.value)}" if a.ok else "")
    if kind == "controls":
        a = d.metric_agg(opt, "truth_n_null_calls", contrast=c, detail=t)
        ws = d.metric_agg(opt, "truth_n_wrong_sign_calls", contrast=c, detail=t)
        return a, (f"{gfmt(a.value)}; ws {gfmt(ws.value)}" if a.ok else "")
    a = d.metric_agg(opt, "truth_null_call_rate", contrast=c, detail=t)
    nc = d.metric_agg(opt, "truth_n_null_calls", contrast=c, detail=t)
    nt = d.metric_agg(opt, "truth_n_nulls_tested", contrast=c, detail=t)
    return a, (f"{gfmt(nc.value)}/{gfmt(nt.value)}" if a.ok else "")


def f_value(band, d, opt):
    a = d.twin_agg(opt, "tpr")
    den = d.twin_agg(opt, "tpr_denominator")
    return a, (gfmt(den.value) if a.ok else "")


def ladder(v, steps):
    for s in steps:
        if v <= s + 1e-12:
            return s
    return steps[-1]


def count_ladder(v):
    if v <= 0:
        return 1
    e = 10 ** math.floor(math.log10(v))
    for m in (1, 2, 5, 10):
        if v <= m * e + 1e-12:
            return int(round(m * e)) if m * e >= 1 else m * e
    return 10 * e


def lab(v):
    return f"{v:g}"


class FJ:
    def __init__(self, res, variant, valve, banner=True):
        self.res, self.variant, self.valve = res, variant, valve
        self.OPT = OPT_A if variant == "A" else OPT_B
        self.NB = len(self.OPT)
        self.BAND = 70 / self.NB                         # 7 bands of 10 pt, or 5 of 14 pt: 70 pt either way
        self.cv = Canvas()
        self.log = PlotLog("F-J", variant)
        self.bands = bands(res)
        self.banner = banner
        self.setup_geometry()

    # ---- geometry (make_wireframe.py) ---------------------------------------------
    def setup_geometry(self):
        v = self.valve
        self.PCA1, self.PCA2, self.PCA_S = 16, 70, 50
        self.LAB_L, self.LAB_R = 125, 180
        self.MAT_X, self.MAT_W = 184, 7
        self.K = (227, 238)
        self.C = (243, 311)
        self.D = (316, 366)
        self.E = (371, 421)
        self.E_GUT = (422.5, 445.5)
        self.F = (450, 490)
        self.F_GUT = (490.5, 503.5)
        if v >= 1:
            self.E_GUT = (422, 450)
            self.F = (451.5, 490)
        if v >= 3:
            self.F_GUT = None
            self.F = (451.5, 502)
        self.HEADERS, self.ROW_H, self.HEAD, self.LIPID_GAP, self.FOOT = 36, 84, 14, 4, 43
        self.ROW_TOPS = [self.HEADERS + i * self.ROW_H for i in range(4)] + \
            [self.HEADERS + 4 * self.ROW_H + self.LIPID_GAP]
        self.ART = self.HEADERS + 5 * self.ROW_H + self.LIPID_GAP + self.FOOT
        self.CAPTION_LINES = 13
        self.OPEN_DX, self.LANE = 6, 2.4
        self.STACK = (-1.0, 3.9) if v >= 1 else (-0.7, 4.2)

    def lanes_of(self, y, two):
        h = self.BAND / 2
        if two:
            return [(y + self.STACK[0], y - h, y + 0.25), (y + self.STACK[1], y + 0.25, y + h)]
        return [(y + 1.6, y - h, y + h)]

    # ---- axes from the data (9.4 item 13) -------------------------------------------
    def prepass(self):
        mx_c, mx_d = 0.0, 0.0
        for b in self.bands:
            for opt, _ in self.OPT:
                for d in list(b["lanes"].values()) + list(b["ctx"]):
                    if opt not in d.options():
                        continue
                    for col in ("S_df_ratio", "S_ratio"):
                        a = d.twin_agg(opt, col)
                        for x in [a.value, a.lo, a.hi]:
                            if x and x > 0:
                                mx_c = max(mx_c, abs(math.log2(x)))
                    if d in [b["lanes"].get(k) for k in b["lanes"]]:
                        a = d.twin_agg(opt, "nuisance_r2")
                        for x in [a.value, a.lo, a.hi]:
                            if x is not None:
                                mx_d = max(mx_d, x)
        self.hc = next((s for s in (1, 2, 3) if mx_c <= s + 1e-12), 4)
        self.dmax = ladder(mx_d, (0.1, 0.25, 0.5, 1))
        self.emax = {}
        for b in self.bands:
            if "e_max" in b:
                self.emax[b["key"]] = b["e_max"]
                continue
            mx = 0.0
            for opt, _ in self.OPT:
                for shape, d in b["lanes"].items():
                    if opt not in d.options():
                        continue
                    a, _t = e_value(b, d, opt)
                    for x in [a.value, a.lo, a.hi]:
                        if x is not None:
                            mx = max(mx, x)
            self.emax[b["key"]] = ladder(mx, (0.05, 0.1, 0.25, 0.5, 1)) if b["e_kind"] in ("fdp", "rate") \
                else count_ladder(mx)

    # ---- x positions -------------------------------------------------------------------
    def xc(self, v):
        """(x, pinned side) for a ratio on column c, log2 axis symmetric about 1."""
        c0, c1 = self.C
        mid, half = (c0 + c1) / 2, (c1 - c0) / 2
        t = math.log2(v) / self.hc
        if t > 1:
            return c1, 1
        if t < -1:
            return c0, -1
        return mid + t * half, 0

    def xlin(self, panel, v, vmax):
        x0, x1 = panel
        t = v / vmax
        if t > 1:
            return x1, 1
        return x0 + max(t, 0) * (x1 - x0), 0

    # ---- drawing -------------------------------------------------------------------------
    def build(self):
        self.prepass()
        cv = self.cv
        out = cv.out
        cv.reg.stroke(0.6)
        cv.rect(0, 0, W, H, fill="#ffffff")
        cv.rect(1, self.ROW_TOPS[4] - self.LIPID_GAP, W - 2, self.ROW_H + self.LIPID_GAP + 0.5, fill=TINT)
        if self.banner:
            cv.rect(1, 1, W - 2, 9.5, fill="#ffffff", stroke=INK, sw=0.6)
            cv.text(252, 8, PROOF + ". Labels are DRAFT. Panel a: sample scores are not in the aggregates.",
                    5.2, "middle", weight="bold", measure=False)
        self.draw_headers()
        for r, b in enumerate(self.bands):
            self.draw_band(r, b)
        self.draw_axes_and_key()
        self.draw_caption()

    def draw_headers(self):
        cv = self.cv
        PCA1, PCA2, PCA_S = self.PCA1, self.PCA2, self.PCA_S
        C, D, E, F, K = self.C, self.D, self.E, self.F, self.K
        for (x1, x2, lab_) in ((PCA1, PCA2 + PCA_S, "THE PICTURE"), (self.MAT_X, K[1], "WHAT RAN"),
                               (C[0], D[1], "WHAT THE OPTION DID TO THE DATA"),
                               (E[0], RIGHT, "WHAT IT DID TO THE CALLS")):
            cv.line(x1, 19, x2, 19, INK, 0.5)
            cv.text((x1 + x2) / 2, 16.5, lab_, 5, "middle", SEC)
        f_sub = "share of positives" if self.valve >= 3 else "share; n tested beside"
        pca_sub = ("none | recommended preset; display matrix" if self.variant == "A"
                   else "no RUV | all-features RUV; display matrix")
        for (x, x_end, letter, title, sub) in (
                (PCA1, self.LAB_L, "a", "PCA scores, exemplar set", pca_sub),
                (self.MAT_X, C[0] - 1, "b", "Outcome by set", "and k (exemplar)"),
                (C[0], D[0] - 1, "c", "Group separation", "ratio to none, log₂ axis"),
                (D[0], E[0] - 1, "d", "Batch association", "median partial R²"),
                (E[0], F[0] - 1, "e", "False-side calls", "quantity and axis differ by row"),
                (F[0], W, "f", "True calls", f_sub)):
            cell = (x - 1, 19.5, x_end, 35.5)
            cv.text(x, 26.5, letter, 8, weight="bold", cell=cell, slot="column header")
            cv.text(x + 7, 26.5, title, 5.4, weight="bold", cell=cell, slot="column header")
            cv.text(x + 7, 32.5, sub, 4.6, fill=SEC, cell=cell, slot="column header")
        cv.line(1.6, self.ROW_TOPS[0] + 2, 1.6, self.ROW_TOPS[1] + self.ROW_H - 2, INK, 0.9)
        cv.text(8.2, self.ROW_TOPS[1], "PROTEOMICS", 6.4, "middle", weight="bold", rot=-90)

    def draw_band(self, r, b):
        cv, log = self.cv, self.log
        T = self.ROW_TOPS[r]
        b0 = T + self.HEAD
        BAND, NB = self.BAND, self.NB
        by = lambda i: b0 + i * BAND + BAND / 2
        bottom = b0 + NB * BAND
        C, D, E, F, K = self.C, self.D, self.E, self.F, self.K
        rowcell = (2, T, 15, T + self.ROW_H)
        ex = b["ex_ds"]
        if b.get("name"):
            cv.text(8.2, T + self.ROW_H / 2, b["name"], 6.4, "middle", weight="bold", rot=-90,
                    cell=rowcell, slot="omic label")
        cv.text(13.8, T + self.ROW_H / 2, b["ex"], 4.5, "middle", SEC, rot=-90, cell=rowcell, slot="exemplar label")
        if b.get("ref"):
            cv.text(self.PCA1, T + 2.4, "Null set: no group difference exists", 4.8, weight="bold")
        self.draw_pca_placeholder(b, T, b0)

        # option labels (and tags in B) and tier hairlines (A only)
        for i, (opt, label) in enumerate(self.OPT):
            tag = TAGS.get((b["key"], opt)) if self.variant == "B" else None
            if tag:
                cv.text(self.LAB_R, by(i) - 0.9, label, 5.4, "end", weight="bold" if i == 0 else "normal",
                        cell=(self.LAB_L, by(i) - 7, self.LAB_R + 1, by(i) + 0.5), slot="option label")
                cv.text(self.LAB_R, by(i) + 5.3, tag, 4.5, "end", fill=SEC,
                        cell=(self.LAB_L, by(i) + 0.5, self.LAB_R + 1, by(i) + 7), slot="option tag (DRAFT)")
            else:
                cv.text(self.LAB_R, by(i) + 1.9, label, 5.4, "end", weight="bold" if i == 0 else "normal",
                        cell=(self.LAB_L, by(i) - BAND / 2, self.LAB_R + 1, by(i) + BAND / 2), slot="option label")
        if self.variant == "A":
            for edge in (0, 1, 4, 6, 7):
                cv.line(self.LAB_L + 14, b0 + edge * BAND, RIGHT, b0 + edge * BAND, AXIS, 0.5)

        # b: outcome matrix and k
        cv.rect(self.MAT_X, b0, self.MAT_W, NB * BAND, fill="#e6e6e6")
        for j, (code, d) in enumerate(b["cols"]):
            cx = self.MAT_X + j * self.MAT_W + self.MAT_W / 2
            cv.text(cx + 1.6, b0 - (0.9 if self.valve >= 1 else 1.5), code, 4.5, "start",
                    INK if j == 0 else SEC, weight="bold" if j == 0 else "normal", rot=-90,
                    cell=(cx - 3.5, T, cx + 3.5, b0), slot="set code")
            for i, (opt, _) in enumerate(self.OPT):
                if b["tr"] == "unavailable" and opt == "technical_replicates":
                    continue
                st = d.status(opt)
                if st is None:
                    continue
                cv.rid = log.add("b", b["key"], code, opt, "status", "outcome", value=st,
                                 text=st, note=f"{len(d.by_opt[opt])} of {len(d.units)} unit(s) in the aggregates",
                                 drawn="glyph")
                self.status_glyph(cx, by(i), st)
                cv.rid = None
        kx = (K[0] + K[1]) / 2
        cv.text(kx, b0 - 2, "k", 4.8, "middle", SEC, style="italic")

        # cell headers
        n_agg = ex.metric_agg("none", "samples_retained", assay="")
        G, _names = ex.groups()
        q = ex.metric_agg("none", "partial_r2_q", detail="option")
        ch = ex.twin_agg("none", "chance_none")
        cv.text(C[0], T + 11.6, f"{gfmt(n_agg.value)} samples, {G} groups", 4.5, fill=SEC,
                cell=(C[0] - 1, T + 7, C[1] + 2, b0), slot="c header (n, G)")
        cv.text(D[0], T + 4.8, f"{b['nuis']}, {gfmt(q.value)} df", 4.5, fill=SEC,
                cell=(D[0] - 1, T, E[0] - 1, T + 6.2), slot="d header (nuisance, df)")
        cv.text(D[0], T + 9.9, f"chance {ch.value:.3f}", 4.5, fill=SEC,
                cell=(D[0] - 1, T + 6.2, E[0] - 1, T + 11.2), slot="d header (chance label)")
        xch, _ = self.xlin(D, ch.value, self.dmax)
        cv.rid = log.add("d", b["key"], ex.set, "none", "chance tick", "chance_none", agg=ch,
                         axis=("linear", 0, self.dmax), drawn="tick")
        log.set_x(cv.rid, xch)
        cv.line(xch, b0 - 2.8, xch, b0, INK, 0.8)
        cv.rid = None
        # e axis
        emax = self.emax[b["key"]]
        e_end = F[0] - 1
        cv.text(E[0], T + 4.6, b["e_title"], 4.5, cell=(E[0] - 1, T, e_end, T + 6), slot="e title")
        cv.line(E[0], b0 - 2, E[1], b0 - 2, AXIS, 0.5)
        for fx in (0, 0.5, 1):
            xx = E[0] + fx * (E[1] - E[0])
            cv.line(xx, b0 - 2, xx, b0 - 3.6, AXIS, 0.5)
        cv.text(E[0] + 0.3, b0 - 4.6, "0", 4.5, "start", SEC)
        cv.text(E[1], b0 - 4.6, lab(emax), 4.5, "end", SEC,
                cell=(E[0] + 4, T + 6, E[1] + 0.3, b0 - 2), slot="e axis maximum")
        egm = (self.E_GUT[0] + self.E_GUT[1]) / 2
        cv.text(egm, b0 - 4.6, "count", 4.5, "middle", SEC,
                cell=(self.E_GUT[0], T + 6, self.E_GUT[1], b0 - 2), slot="e count header")
        den = ex.twin_agg("none", "tpr_denominator")
        if b["f_tag"]:
            tags = list(b["f_tag"])
            fcell = (F[0] - 1, T, W, b0)
            if self.valve >= 3:
                dn = "of " + gfmt(den.value)
                tags = ["reference built partly from", "these batches; " + dn] if len(tags) == 2 else [tags[0], dn + " positives"]
            if len(tags) == 2:
                cv.text(F[0], T + 5.6, tags[0], 4.5, fill=SEC, cell=fcell, slot="f header")
                cv.text(F[0], T + 11.6, tags[1], 4.5, fill=SEC, cell=fcell, slot="f header")
            else:
                cv.text(F[0], T + 11.6, tags[0], 4.5, fill=SEC, cell=fcell, slot="f header")

        # grids and baselines
        cmid = (C[0] + C[1]) / 2
        for fx in (0.0, 0.25, 0.75, 1.0):
            xx = C[0] + fx * (C[1] - C[0])
            inner = fx in (0.25, 0.75) and self.valve >= 1
            cv.line(xx, b0, xx, bottom - BAND if inner else bottom, GRID, 0.5)
        cv.line(cmid, b0, cmid, bottom, MARK, 0.7)
        panels = [D, E] + ([F] if b["f_tag"] else [])
        for (x0, x1) in panels:
            for fx in (0.5, 1.0):
                xx = x0 + fx * (x1 - x0)
                cv.line(xx, b0, xx, bottom, GRID, 0.5)
            cv.line(x0, b0, x0, bottom, AXIS, 0.5)
        if not b["f_tag"]:
            cv.rect(F[0], b0, RIGHT - F[0], NB * BAND, fill="url(#hatch)")
            cv.rect(F[0] + 3, b0 + 24, RIGHT - F[0] - 6, 18, fill="#ffffff")
            ncell = (F[0] + 3, b0 + 24, RIGHT - 3, b0 + 42)
            cv.text((F[0] + RIGHT) / 2, b0 + 31.5, "not applicable:", 4.6, "middle", SEC, cell=ncell, slot="status words")
            cv.text((F[0] + RIGHT) / 2, b0 + 38, "no positives exist", 4.6, "middle", SEC, cell=ncell, slot="status words")

        for i, (opt, _l) in enumerate(self.OPT):
            self.draw_option(b, i, opt, by(i), b0, bottom, cmid, egm)

    def status_glyph(self, cx, y, st):
        cv = self.cv
        if st == "completed":
            cv.circle(cx, y, 1.6, ink=INK)
        else:                                            # in some units only: half-filled
            cv.circle(cx, y, 1.6, filled=False, ink=INK)
            cv.path(f"M{cx:.2f} {y - 1.6:.2f} A1.6 1.6 0 0 0 {cx:.2f} {y + 1.6:.2f} Z", fill=INK)

    def draw_pca_placeholder(self, b, T, b0):
        """Panel a: the aggregates hold only pca_status, no sample scores (see README)."""
        cv = self.cv
        titles = ("None", "Groups, all features") if self.variant == "A" else ("No RUV", "Groups, all features")
        for px, title in ((self.PCA1, titles[0]), (self.PCA2, titles[1])):
            cv.text(px + self.PCA_S / 2, T + 11.3, title, 4.8, "middle",
                    cell=(px - 2, T + 6.5, px + self.PCA_S + 2, b0), slot="PCA title")
            cv.rect(px, b0, self.PCA_S, self.PCA_S, stroke=AXIS, sw=0.5)
            for k, wd in enumerate(("sample scores", "not in the 0.9.2", "aggregates")):
                cv.text(px + self.PCA_S / 2, b0 + 19 + k * 6.2, wd, 4.5, "middle", SEC,
                        cell=(px + 1, b0 + 14, px + self.PCA_S - 1, b0 + 38), slot="PCA placeholder")

    # one option band: marks in c to f
    def draw_option(self, b, i, opt, y, b0, bottom, cmid, egm):
        cv, log = self.cv, self.log
        C, D, E, F = self.C, self.D, self.E, self.F
        BAND, LANE = self.BAND, self.LANE
        if b["tr"] == "unavailable" and opt == "technical_replicates":
            cv.rect(self.MAT_X, y - BAND / 2 + 0.8, RIGHT - self.MAT_X, BAND - 1.6, fill="url(#hatch)")
            wbox = tw(b["tr_text"], 4.6) + 8
            xmid = (C[0] + D[1]) / 2 + 10
            cv.rect(xmid - wbox / 2, y - 3.3, wbox, 6.6, fill="#ffffff")
            cv.text(xmid, y + 1.6, b["tr_text"], 4.6, "middle", SEC,
                    cell=(self.MAT_X, y - BAND / 2, RIGHT, y + BAND / 2), slot="status words")
            return
        # lanes: (shape, y, dataset) that have this option in the aggregates
        shp = b["lanes"]
        if opt == "technical_replicates":
            order = [s for s in ("square",) if s in shp]
        else:
            order = [s for s in shp if s != "square"]
        order = [s for s in order if opt in shp[s].options() and (s != "diamond" or opt in LIMPA_OPTS)]
        routes = b.get("routes")
        lanes_c = []
        for s in order:
            if s == "square":
                lanes_c.append((s, y, shp[s]))
            elif s == "diamond":
                lanes_c.append((s, y + LANE, shp[s]))
            elif s == "tri_down":
                lanes_c.append((s, y + LANE, shp[s]))
            else:
                lanes_c.append((s, y - LANE if (routes or b.get("ref")) else y, shp[s]))
        lanes_def = [(s, yy, d) for (s, yy, d) in lanes_c if s != "tri_down"]
        if b.get("ref"):
            lanes_def = [(s, y, d) for (s, yy, d) in lanes_def]
        if routes and "diamond" in order:
            text_lanes = self.lanes_of(y, True)
        else:
            text_lanes = self.lanes_of(y, False)
        # k, and the none values of c: one text per text lane, taken from the lane's dataset
        text_ds = [shp[s] for s in order if s != "tri_down"]
        kx = (self.K[0] + self.K[1]) / 2
        for (yy, c0, c1), d in zip(text_lanes, text_ds):
            ka = d.twin_agg(opt, "k")
            kt = gfmt(ka.value)
            cv.rid = log.add("b", b["key"], d.set, opt, "k", "k", agg=ka, text=kt, drawn="text")
            cv.text(kx, yy, kt, 4.5, "middle", SEC, cell=(self.K[0], c0, self.K[1], c1), slot="k")
            cv.rid = None
        # c
        if opt == "none":
            for (yy, c0, c1), d in zip(text_lanes, text_ds):
                sa = d.metric_agg("none", "S", detail="option")
                sd = d.metric_agg("none", "S_df", detail="option")
                ts, td = f"S {sa.value:.3g}", f"S_df {sd.value:.3g}"
                cv.rid = log.add("c", b["key"], d.set, "none", "none value", "S", agg=sa, text=ts, drawn="text")
                cv.text(cmid - 2, yy, ts, 4.5, "end", SEC, cell=(C[0], c0, cmid - 0.35, c1), slot="c none values")
                cv.rid = log.add("c", b["key"], d.set, "none", "none value", "S_df", agg=sd, text=td, drawn="text")
                cv.text(cmid + 2, yy, td, 4.5, "start", SEC, cell=(cmid + 0.35, c0, C[1], c1), slot="c none values")
                cv.rid = None
        else:
            if opt != "technical_replicates" or b["tr"] != "variant":
                for d in b["ctx"]:
                    if opt not in d.options():
                        continue
                    a = d.twin_agg(opt, "S_df_ratio")
                    if not a.ok:
                        continue
                    x, _p = self.xc(a.value)
                    cv.rid = log.add("c", b["key"], d.set, opt, "context tick", "S_df_ratio", agg=a,
                                     axis=("log2", -self.hc, self.hc), drawn="tick")
                    log.set_x(cv.rid, x)
                    cv.line(x, y - 2.6, x, y + 2.6, TICK, 0.7)
                    cv.rid = None
            for (s, yy, d) in lanes_c:
                self.draw_c_mark(b, opt, s, yy, d)
        # d, e, f
        panels = [("d", D, self.dmax), ("e", E, self.emax[b["key"]])] + ([("f", F, 1.0)] if b["f_tag"] else [])
        for (s, yy, d) in lanes_def:
            nolane = len(lanes_def) > 1 and not b.get("ref")
            none_ds = d
            for (pname, pan, pmax) in panels:
                a, txt = self.panel_value(b, pname, d, opt)
                na, _ = self.panel_value(b, pname, none_ds, "none")
                if opt != "none" and na.ok:
                    xn, _p = self.xlin(pan, na.value, pmax)
                    h = 2.0 if nolane else 2.8
                    cv.rid = log.add(pname, b["key"], d.set, "none", "none tick", self.measure_name(b, pname), agg=na,
                                     axis=("linear", 0, pmax), drawn="tick")
                    log.set_x(cv.rid, xn)
                    cv.line(xn, yy - h, xn, yy + h, TICK, 0.9)
                    cv.rid = None
                if not a.ok:
                    cv.rid = log.add(pname, b["key"], d.set, opt, s, self.measure_name(b, pname), value=None,
                                     note=self.not_computable_reason(b, pname, d, opt), drawn="not computable glyph")
                    cv.not_computable(pan[0] + 0.4 * (pan[1] - pan[0]), yy)
                    cv.rid = None
                    continue
                x, pin = self.xlin(pan, a.value, pmax)
                cv.rid = log.add(pname, b["key"], d.set, opt, s, self.measure_name(b, pname), agg=a,
                                 axis=("linear", 0, pmax), text=txt)
                log.set_x(cv.rid, x)
                if a.lo is not None:
                    xl, _ = self.xlin(pan, a.lo, pmax)
                    xh, _ = self.xlin(pan, a.hi, pmax)
                    cv.whisker(xl, xh, yy, caps=a.caps)
                if pin:
                    cv.off_scale(x, yy, pin, s)
                else:
                    cv.shape(s, x, yy, True)
                cv.rid = None
        # counts beside the marks, per text lane
        for (yy, c0, c1), d in zip(text_lanes, [shp[s] for s in order if s != "tri_down"]):
            ea, etxt = e_value(b, d, opt)
            cv.rid = log.add("e", b["key"], d.set, opt, "count", "printed count", value=None, text=etxt,
                             note="from the same source rows as the mark", drawn="text")
            cv.rid = None
            if etxt:
                cv.text(egm, yy, etxt, 4.5, "middle", SEC, cell=(self.E_GUT[0], c0, self.E_GUT[1], c1),
                        slot=f"e count, {b['key']}")
            if b["f_tag"] and self.F_GUT:
                fa, ftxt = f_value(b, d, opt)
                if ftxt:
                    cv.text((self.F_GUT[0] + self.F_GUT[1]) / 2, yy, ftxt, 4.5, "middle", SEC,
                            cell=(self.F_GUT[0], c0, self.F_GUT[1], c1), slot="f count")
        if b["oracle"] and opt == "supplied_controls":
            cv.text(E[0] + 0.4 * (E[1] - E[0]) + 4.5, y + 1.8, "‡", 5.5, "start", INK)

    @staticmethod
    def measure_name(b, pname):
        return {"d": "nuisance_r2", "e": {"fdp": "fdp", "outside": "truth_calls_outside_reference",
                                         "controls": "truth_n_null_calls", "rate": "truth_null_call_rate"}[b["e_kind"]],
                "f": "tpr"}[pname]

    def panel_value(self, b, pname, d, opt):
        if pname == "d":
            return d.twin_agg(opt, "nuisance_r2"), ""
        if pname == "e":
            return e_value(b, d, opt)
        return f_value(b, d, opt)

    def not_computable_reason(self, b, pname, d, opt):
        if pname == "e" and b["e_kind"] == "fdp":
            st = d.metric_status(opt, "truth_fdp", contrast=b["contrast"], detail=b["truth"])
            return "not computable: " + "; ".join(sorted(set(st)))
        return "no value in the aggregates"

    def draw_c_mark(self, b, opt, s, yy, d):
        cv, log = self.cv, self.log
        C = self.C
        cmid = (C[0] + C[1]) / 2
        if s == "tri_down":                              # lipid_s0: filled, no open mark in c (shown by S_df)
            pass
        a = d.twin_agg(opt, "S_df_ratio")
        sa = d.twin_agg(opt, "S_ratio")
        if not a.ok:
            cv.rid = log.add("c", b["key"], d.set, opt, s, "S_df_ratio", value=None,
                             note="S_df not computable: NA in the table twin", drawn="not computable glyph")
            cv.not_computable(cmid, yy)
            cv.rid = None
            return
        x, pin = self.xc(a.value)
        cv.rid = log.add("c", b["key"], d.set, opt, s, "S_df_ratio", agg=a, axis=("log2", -self.hc, self.hc))
        log.set_x(cv.rid, x)
        if a.lo is not None:
            xl, _ = self.xc(a.lo)
            xh, _ = self.xc(a.hi)
            cv.whisker(xl, xh, yy, caps=a.caps)
        if s != "tri_down" and sa.ok:
            xs, pins = self.xc(sa.value)
            cv.line(min(x, xs), yy, max(x, xs), yy, MARK, 0.5)
        if pin:
            cv.off_scale(x, yy, pin, s)
        else:
            cv.shape(s, x, yy, True)
        cv.rid = None
        if s == "tri_down" or not sa.ok:
            if s != "tri_down":
                cv.rid = log.add("c", b["key"], d.set, opt, s, "S_ratio", value=None,
                                 note="S not computable: NA in the table twin", drawn="not computable glyph")
                cv.not_computable(cmid + self.OPEN_DX, yy)
                cv.rid = None
            return
        cv.rid = log.add("c", b["key"], d.set, opt, s + " (open)", "S_ratio", agg=sa, axis=("log2", -self.hc, self.hc))
        log.set_x(cv.rid, xs)
        if pins:
            cv.off_scale(xs, yy, pins, s, filled=False)
        else:
            cv.shape(s, xs, yy, False)
        cv.rid = None

    # ---- bottom axes, key, caption ---------------------------------------------------------
    def draw_axes_and_key(self):
        cv = self.cv
        C, D, E, F, K = self.C, self.D, self.E, self.F, self.K
        AY = self.ROW_TOPS[4] + self.ROW_H + 0.5
        cmid = (C[0] + C[1]) / 2
        cv.line(C[0], AY, C[1], AY, AXIS, 0.5)
        hh = 2 ** self.hc
        for fx, lab_, anc in ((0, f"÷{hh}", "start"), (0.25, "", ""), (0.5, "1", "middle"), (0.75, "", ""),
                              (1, f"×{hh}", "end")):
            xx = C[0] + fx * (C[1] - C[0])
            cv.line(xx, AY, xx, AY + 2, AXIS, 0.5)
            if lab_:
                cv.text(xx, AY + 6.8, lab_, 4.6, anc, SEC)
        axc = (K[0], AY + 7.5, D[0] - 0.5, AY + 20)
        cv.text(cmid, AY + 12.4, "ratio to none (none = baseline)", 4.6, "middle", cell=axc, slot="axis title")
        cv.text(cmid, AY + 18, "← less separated · more separated →", 4.5, "middle", SEC, cell=axc, slot="axis title")
        cv.line(D[0], AY, D[1], AY, AXIS, 0.5)
        for fx, lab_, anc in ((0, "0", "start"), (0.5, "", ""), (1, lab(self.dmax), "end")):
            xx = D[0] + fx * (D[1] - D[0])
            cv.line(xx, AY, xx, AY + 2, AXIS, 0.5)
            if lab_:
                cv.text(xx, AY + 6.8, lab_, 4.6, anc, SEC)
        axd = (D[0] - 0.5, AY + 7.5, E[0] - 0.5, AY + 20)
        cv.text((D[0] + D[1]) / 2, AY + 12.4, "partial R² of batch", 4.6, "middle", cell=axd, slot="axis title")
        cv.text((D[0] + D[1]) / 2, AY + 18, "given the group", 4.5, "middle", SEC, cell=axd, slot="axis title")
        cv.text((E[0] + E[1]) / 2, AY + 6.8, "axis at the top", 4.5, "middle", SEC)
        cv.text((E[0] + E[1]) / 2, AY + 12.4, "of each cell", 4.5, "middle", SEC)
        cv.line(F[0], AY, F[1], AY, AXIS, 0.5)
        for fx, lab_, anc in ((0, "0", "start"), (0.5, "0.5", "middle"), (1, "1", "end")):
            xx = F[0] + fx * (F[1] - F[0])
            cv.line(xx, AY, xx, AY + 2, AXIS, 0.5)
            cv.text(xx, AY + 6.8, lab_, 4.6, anc, SEC)
        cv.text((F[0] + F[1]) / 2, AY + 12.4, "true calls /", 4.6, "middle")
        cv.text((F[0] + F[1]) / 2, AY + 18, "positives", 4.6, "middle")
        self.draw_key(AY)

    def draw_key(self, AY):
        cv = self.cv
        KY = AY + 20.5
        cv.line(2, KY, RIGHT, KY, AXIS, 0.5)
        KS = 4.5

        def g_circle(x, y): cv.circle(x + 2, y, 1.6); return 5
        def g_open(x, y): cv.circle(x + 2.2, y, 2.0, filled=False); return 5.5
        def g_diamond(x, y): cv.diamond(x + 2.2, y, 2.1); return 5.5
        def g_square(x, y): cv.square(x + 2, y); return 5
        def g_tri(x, y): cv.tri_down(x + 2.4, y - 0.3); return 6
        def g_off(x, y): cv.off_scale(x + 2, y); return 8
        def g_nc(x, y): cv.not_computable(x + 2.2, y); return 5.5
        def g_tick(x, y): cv.line(x + 1, y - 2.6, x + 1, y + 2.6, TICK, 0.9); return 3
        def g_caps(x, y): cv.whisker(x, x + 9, y); return 10.5
        def g_plain(x, y): cv.whisker(x, x + 9, y, caps=False); return 10.5
        def g_chance(x, y): cv.line(x + 1.5, y - 2.4, x + 1.5, y + 1.6, INK, 0.8); return 4
        def g_done(x, y): cv.circle(x + 2, y, 1.6, ink=INK); return 5
        def g_part(x, y): self.status_glyph(x + 2, y, "partial"); return 5

        def g_refused(x, y):
            cv.path(f"M{x + 0.4:.1f} {y - 1.6:.1f} L{x + 3.6:.1f} {y + 1.6:.1f} "
                    f"M{x + 3.6:.1f} {y - 1.6:.1f} L{x + 0.4:.1f} {y + 1.6:.1f}", stroke=INK, sw=0.8)
            return 5

        def g_failed(x, y):
            cv.path(f"M{x + 2:.1f} {y - 2:.1f} L{x + 4:.1f} {y + 1.6:.1f} L{x:.1f} {y + 1.6:.1f} Z",
                    fill="#ffffff", stroke=INK, sw=0.6)
            return 5.5

        def g_na(x, y): cv.line(x + 0.4, y, x + 3.6, y, MARK, 0.7); return 5
        def g_hatch(x, y): cv.rect(x, y - 2.3, 8, 4.6, fill="url(#hatch)", stroke=AXIS, sw=0.5); return 9.5

        if self.variant == "A":
            last = ["Hairlines: tiers (Recommended; Valid with conditions; Legacy; None)"]
        else:
            last = ["Row tags (DRAFT): default; not advised, as the app marks them"]
        if self.valve < 2:
            KEY = [
                ["Shape in c–f = which run:", g_circle, "exemplar set", g_diamond,
                 "DIA with limpa (its own two legacy modes: supplement)", g_square,
                 "design variant, against its own none", g_tri, "lipid_s0, by-construction reference"],
                ["Column c:", g_circle, "filled = S_df, the main mark", g_open, "open = S, unadjusted",
                 g_off, "ratio beyond the axis (value in the table)", g_nc, "S_df not computable"],
                [g_tick, "grey tick: in c, another set of the omic (S_df); in d–f, none (the baseline)"],
                [g_caps, "min–max across units", g_plain, "2.5th–97.5th percentile; no whisker = one run"],
                [g_chance, "chance = median expected with no batch effect"],
                ["Panel b:", g_done, "completed", g_part, "in some units only", g_refused, "refused",
                 g_failed, "failed", g_na, g_hatch, "not applicable or not offered"],
                ["‡ near-oracle"], last]
        else:
            KEY = [
                ["Shape in c–f:", g_circle, "exemplar set", g_diamond,
                 "DIA with limpa (its two legacy modes: supplement)", g_square,
                 "design variant, own none", g_tri, "lipid_s0, by-construction reference"],
                ["Column c:", g_circle, "filled = S_df (main)", g_open, "open = S, unadjusted",
                 g_off, "beyond the axis", g_nc, "S_df not computable"],
                [g_tick, "grey tick: c, another set (S_df); d–f, none (baseline)"],
                [g_caps, "min–max across units", g_plain, "2.5th–97.5th percentile; no whisker = one run"],
                [g_chance, "chance = median expected with no batch effect"],
                ["Panel b:", g_done, "completed", g_part, "in some units", g_refused, "refused",
                 g_failed, "failed", g_na, g_hatch, "not applicable or not offered"],
                ["‡ near-oracle"], last]

        def entry_width(entry):
            return sum(tw(p, KS) + 2.5 if isinstance(p, str) else 7 for p in entry)

        kx, kline = 4, 0
        for entry in KEY:
            if kx + entry_width(entry) > RIGHT:
                kx, kline = 4, kline + 1
            yy = KY + 6 + kline * 6.6
            for part in entry:
                if isinstance(part, str):
                    cv.text(kx, yy, part, KS, cell=(2, KY + 0.5, W - 1, self.ART + 0.5), slot="key")
                    kx += tw(part, KS) + 2.5
                else:
                    kx += part(kx, yy - 1.6) + 1
            kx += 5
        self.key_lines = kline + 1

    def caption(self):
        """The fixed caption sentences of 9.5 item 22; B changes only what VAL-964 to VAL-966 require."""
        ul = ("Whiskers: minimum to maximum of 5 units (lipid_s0: 2.5th to 97.5th percentile of 10); "
              "single runs have no interval.")
        if self.variant == "A":
            opts = "options follow the app's tier order and are not sorted. "
            pa = "(a) PCA scores without RUV and with the recommended preset (display matrix, not the values tested; shared limits). "
        else:
            opts = ("options follow the app's order and are not sorted; the default and \"not advised\" are tagged as the "
                    "app shows them. ")
            pa = "(a) PCA scores with no RUV beside the all-features RUV option (display matrix, not the values tested; shared limits). "
        return (
            "Figure [x]. RUV options on public benchmark data, by omic. Each set was run once to the state "
            "before RUV; from that state every option ran through differential analysis. Rows show each "
            "omic's exemplar set, fixed by rule before any run; " + opts + pa +
            "(b) Outcome per set, and the number of factors k. (c) Group separation as a ratio to none on the same "
            "samples: S_df, adjusted for the k factors removed (filled), and S (open); grey ticks are the omic's other "
            "sets. Removing k factors tightens groups by construction; the lipid row has no group difference and shows "
            "the size of that effect (triangle: lipid_s0). (d) Median partial R² of batch given group; the short tick "
            "is the chance level, the median partial R² expected with no batch effect; compare within a row. In the DIA "
            "band the nuisance is run rank, blocked by mix; in transcriptomics d is a linear approximation of the "
            "test's model. (e, f) Calls against a truth or reference, as point values with counts; the quantity in e "
            "differs by row. In d to f the grey tick is none and the mark is the option; none is the baseline, not a "
            "target. ‡ Near-oracle: the supplied controls are the truth nulls. Diamonds in the DIA band are DIA with "
            "limpa; squares are design variants, each against its own baseline. " + ul + " Hatched: option not offered; "
            "a cross marks a refusal. Descriptive, not a benchmark verdict: options are not ranked and sets are not pooled.")

    def draw_caption(self):
        cv = self.cv
        CY = self.ART
        cv.rect(1, CY, W - 2, H - CY - 1, fill="#ffffff", stroke=AXIS, sw=0.5, extra='stroke-dasharray="2 2"')
        lines = pc.wrap_lines(self.caption(), 8.0, 494)
        self.caption_wrapped = len(lines)
        for k, ln in enumerate(lines):
            cv.out.append(f'<text x="5" y="{CY + 9 + k * 12:.1f}" font-size="8" fill="{INK}" data-caption="1">'
                          f'{ln.replace("&", "&amp;").replace("<", "&lt;")}</text>')
        cv.text(W - 5, H - 4, f"artwork {CY} pt deep; allowance {H - CY} pt = {self.CAPTION_LINES} caption lines; "
                f"caption wraps to {len(lines)} lines at 8 pt Arial; canvas 504 × 660 pt", 4.6, "end", SEC, measure=False)

    def svg(self):
        meta = f"F-J variant {self.variant} valve {self.valve}; {PROOF}"
        head = self.cv.header(f"F-J ({self.variant}): {PROOF}", self.ART, self.CAPTION_LINES, meta)
        return head + "\n" + "\n".join(self.cv.out) + "\n</svg>\n"

    def check(self):
        res = self.cv.reg.check((W, H), self.ART, self.CAPTION_LINES)
        if self.key_lines > 3:
            res["fails"].append(("key", "key lines", f"{self.key_lines} lines; 3 fit the 43 pt foot"))
        if self.caption_wrapped > self.CAPTION_LINES:
            res["fails"].append(("caption", "caption lines", f"{self.caption_wrapped} lines at 8 pt; {self.CAPTION_LINES} fit"))
        res.update(figure="F-J", variant=self.variant, valve=self.valve, artwork=self.ART,
                   caption_lines=self.CAPTION_LINES, key_lines=self.key_lines, caption_wrapped=self.caption_wrapped)
        return res
