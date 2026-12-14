"""Self-test of the KIT-295 figure code (stdlib unittest). No R, no network.

  KIT295_RESULTS=/path/to/docs/qa/kit-317/results-092 python3 -I test_kit295_figures.py -v

The tests re-derive what the figure code claims from the source files and from the declared rules, not from
the figure code's own helpers: set, option, variant, design, assay, contrast and truth tag of every source
row; the intervals; every x position from the value and the axis extents (table and SVG element); the axis
limits from the drawn marks; filled and open marks; the draw order; the exemplar rule; refused cells (from a
synthetic list); panel a (from a synthetic fixture); the worst-case strings; and the declared print check.

0.9.2 aggregates, figure-code proof (VAL-963); not the paper's figure.
"""
import csv
import math
import os
import re
import statistics
import sys
import unittest
import xml.etree.ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from kit295_reader import Dataset, Results, load_refused, num, pick_exemplar  # noqa: E402
from kit295_fj import FJ, ds  # noqa: E402
from kit295_fk import FK  # noqa: E402
import kit295_panel_a as panel_a  # noqa: E402
import printcheck_svg  # noqa: E402

ROOT = os.environ.get("KIT295_RESULTS")
FIX = os.path.join(HERE, "fixtures")

# declared by KIT-295 6.2 and 9.4, written out here and not imported from the figure code
CONTRAST = {"p15": "H1E_E-H1E_C", "cox": "H-L", "ion1": "E-A", "tmt": "L1-L05", "tmt_tech": "L1-L05",
            "seqc": "A-B", "quartet_bal": "D5-D6", "schurch_full": "Snf2-WT", "A15": "D5-D6", "lipid_full": "B-A"}
TAGS = {"p15": {"k160"}, "cox": {"k161"}, "ion1": {"k161share", "k161fold"}, "tmt": {"k162"}, "tmt_tech": {"k162"},
        "seqc": {"k163ercc"}, "quartet_bal": {"k163"}, "schurch_full": {"k163"}, "A15": {"k166"},
        "lipid_full": {"k165"}}
ERR_CLASS = {"p15": "positive", "cox": "positive", "ion1": "positive", "tmt": "positive", "tmt_tech": "positive",
             "quartet_bal": "positive", "A15": "positive", "schurch_full": "null", "lipid_full": "null"}
NUM = r"-?\d+(?:\.\d+)?"


def type7(xs, p):
    xs = sorted(xs)
    h = (len(xs) - 1) * p
    lo = math.floor(h)
    return xs[lo] + (h - lo) * (xs[min(lo + 1, len(xs) - 1)] - xs[lo])


def centre_x(el):
    """x of the centre of a mark element in the SVG."""
    tag = el.tag.split("}")[1]
    if tag == "circle":
        return float(el.get("cx"))
    if tag == "rect":
        return float(el.get("x")) + float(el.get("width")) / 2
    if tag == "line":
        return float(el.get("x1"))
    xs = [float(v) for v in re.findall(NUM, el.get("d"))][0::2]
    return (min(xs) + max(xs)) / 2


class Source:
    """Independent reader of the source files by file and line."""

    def __init__(self):
        self.lines, self.run_set = {}, {}

    def row(self, rel, line):
        if rel not in self.lines:
            with open(os.path.join(ROOT, rel), encoding="utf-8", newline="") as fh:
                self.lines[rel] = [ln.split("\t") for ln in fh.read().split("\n")]
        head = self.lines[rel][0]
        return dict(zip(head, self.lines[rel][line - 1]))

    def ref(self, ref):
        rel, line = ref.rsplit(":", 1)
        return rel, self.row(rel, int(line))

    def runs_to_sets(self):
        if not self.run_set:
            for d in os.listdir(ROOT):
                f = os.path.join(ROOT, d, "table-twin.tsv")
                if os.path.exists(f):
                    with open(f, encoding="utf-8", newline="") as fh:
                        for r in csv.DictReader(fh, delimiter="\t"):
                            self.run_set[r["run"]] = r["set"]
        return self.run_set


@unittest.skipUnless(ROOT and os.path.isdir(ROOT), "set KIT295_RESULTS to the results-092 folder")
class Figures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.res = Results(ROOT)
        cls.src = Source()
        cls.figs = {}
        for name, cls_, valve in (("FJ", FJ, 2), ("FK", FK, 1)):
            for v in ("A", "B"):
                f = cls_(cls.res, v, valve)
                f.build()
                cls.figs[(name, v)] = f
        cls.svg = {k: ET.fromstring(f.svg()) for k, f in cls.figs.items()}

    def rows(self):
        for key, f in self.figs.items():
            for r in f.log.rows:
                yield key, r

    def elements(self, key):
        by, order = {}, {}
        for i, el in enumerate(self.svg[key].iter()):
            rid = el.get("data-row")
            if rid:
                by.setdefault(int(rid), el)
                order.setdefault(int(rid), i)
        return by, order

    # ---- sources: every plotted value is its source row, and the source row is the declared one ------------
    def test_every_plotted_value_equals_its_source_row(self):
        n = 0
        for key, r in self.rows():
            if not r["source_rows"] or r["value"] is None:
                continue
            vals = []
            for ref in r["source_rows"].split(";"):
                rel, row = self.src.ref(ref)
                vals.append(num(row["value" if rel.endswith("metrics.tsv") else r["measure"]]))
            vals = [v for v in vals if v is not None]
            self.assertTrue(vals, (key, r))
            self.assertAlmostEqual(statistics.median(vals), float(r["value"]), places=12, msg=str((key, r)))
            n += 1
        self.assertGreater(n, 1000)

    def test_every_source_row_is_the_declared_set_option_variant_contrast_and_tag(self):
        runs = self.src.runs_to_sets()
        n = 0
        for key, r in self.rows():
            for ref in filter(None, r["source_rows"].split(";")):
                rel, row = self.src.ref(ref)
                run = row["run"]
                self.assertNotIn("_N2", run, (key, r))             # shipped variant only
                self.assertNotIn("_designBD", run, (key, r))        # no batch-design arms
                st = row["set"] if "set" in row else runs[run]
                if r["shape"] != "context tick":                    # context ticks pool a level of the omic
                    self.assertEqual(st, r["set"], (key, r, row))
                self.assertFalse(r["option"].startswith("batch"), r)
                lane = r["shape"] == "square" or "square lane" in r["note"]
                if r["set"] == "A15":                               # design B only for the T-L4 technical squares
                    self.assertEqual("_designB" in run, lane or r["option"] == "technical_replicates", (key, r))
                if rel.endswith("table-twin.tsv"):
                    self.assertEqual(row["option"], r["option"], (key, r))
                    n += 1
                    continue
                m = row["measure"]                                  # the source row's own measure
                if m.startswith(("truth_", "qpcr_", "calls_")):
                    self.assertEqual(row["contrast"], CONTRAST[st], (key, r, row))
                if m in ("truth_bias", "truth_rmse"):
                    tag, frame, cls = row["detail"].split(" ")
                    self.assertIn(tag, TAGS[st], (key, r, row))
                    self.assertEqual((frame, cls), ("uncentred", ERR_CLASS[st]), (key, r, row))
                elif m.startswith("qpcr_"):
                    self.assertEqual(row["detail"], "k163qpcr", (key, r, row))
                    self.assertTrue(m.endswith("uncentred"), (key, r, row))   # no centred in 0.9.2
                elif m.startswith("truth_"):
                    self.assertIn(row["detail"], TAGS[st], (key, r, row))
                if st.startswith("lipid"):
                    self.assertEqual(row["assay"], "LCMS_Pos", (key, r, row))
                n += 1
        self.assertGreater(n, 1500)

    def test_baseline_ticks_come_from_their_own_lane(self):
        """A square lane's none tick is the square's own none row, not the exemplar's (A15 design B)."""
        k = 0
        for key, r in self.rows():
            if r["drawn"] == "tick" and "square lane" in r["note"] and r["set"] == "A15":
                k += 1
                for ref in r["source_rows"].split(";"):
                    self.assertIn("_designB", self.src.ref(ref)[1]["run"], (key, r))
        self.assertGreater(k, 0)

    def test_duplicate_unit_row_is_refused_not_averaged(self):
        rows = [dict(run="r1", set="x", unit="u", option="none", status="completed", assay="", _file="f", _line=2),
                dict(run="r2", set="x", unit="u", option="none", status="completed", assay="", _file="f", _line=3)]
        with self.assertRaises(ValueError):
            Dataset(self.res, "r1a", rows, "x")

    # ---- intervals ---------------------------------------------------------------------------------------
    def test_intervals_are_minmax_below_ten_units_and_type7_2p5_97p5_from_ten(self):
        n = 0
        for key, r in self.rows():
            if r["interval_lo"] is None or not r["source_rows"]:
                continue
            vals = []
            for ref in r["source_rows"].split(";"):
                rel, row = self.src.ref(ref)
                v = num(row["value" if rel.endswith("metrics.tsv") else r["measure"]])
                if v is not None:
                    vals.append(v)
            if len(vals) < 10:
                lo, hi, kind = min(vals), max(vals), "min-max"
            else:
                lo, hi, kind = type7(vals, 0.025), type7(vals, 0.975), "2.5th-97.5th percentile (type 7)"
            self.assertAlmostEqual(lo, float(r["interval_lo"]), places=9, msg=str((key, r)))
            self.assertAlmostEqual(hi, float(r["interval_hi"]), places=9, msg=str((key, r)))
            self.assertEqual(r["interval_kind"], kind, (key, r))
            n += 1
        self.assertGreater(n, 50)

    # ---- positions: value -> x from the axis extents, in the table and in the SVG ---------------------------
    def test_every_x_is_recomputed_from_the_value_and_the_axis_and_is_where_the_svg_draws_it(self):
        n = 0
        for key in self.figs:
            by, _order = self.elements(key)
            for r in self.figs[key].log.rows:
                if r["value"] is None or r["axis_kind"] == "":
                    continue
                v, lo, hi = float(r["value"]), float(r["axis_lo"]), float(r["axis_hi"])
                x0, x1 = float(r["axis_x0"]), float(r["axis_x1"])
                if r["axis_kind"] == "log2":
                    v = math.log2(v)
                else:
                    self.assertEqual(r["axis_kind"], "linear", r)
                x = x0 + min(max((v - lo) / (hi - lo), 0.0), 1.0) * (x1 - x0)
                self.assertAlmostEqual(x, float(r["drawn_x"]), delta=0.006, msg=str((key, r)))
                self.assertAlmostEqual(centre_x(by[r["id"]]), x, delta=0.02, msg=str((key, r)))
                n += 1
        self.assertGreater(n, 1000)

    def test_hand_read_anchor(self):
        """p15, groups_all_features: S_df ratio 1.0962 in the twin, log2 axis of column c in layout B."""
        f = self.figs[("FJ", "B")]
        hit = [r for r in f.log.rows if r["set"] == "p15" and r["option"] == "groups_all_features"
               and r["measure"] == "S_df_ratio" and r["panel"] == "c" and r["shape"] == "circle"]
        self.assertEqual(len(hit), 1)
        self.assertAlmostEqual(float(hit[0]["value"]), 1.0962, places=4)
        self.assertAlmostEqual(float(hit[0]["drawn_x"]), 278.13, delta=0.02)

    # ---- axis limits are those of the drawn marks, not constants ------------------------------------------
    def test_axis_limits_are_the_smallest_ladder_step_holding_every_drawn_mark(self):
        for v in ("A", "B"):
            rows = self.figs[("FJ", v)].log.rows
            d = [r for r in rows if r["panel"] == "d" and r["drawn"] == "mark" and r["value"] is not None]
            need = max(x for r in d for x in (r["value"], r["interval_lo"], r["interval_hi"]) if x is not None)
            want = next(s for s in (0.1, 0.25, 0.5, 1) if need <= s + 1e-12)
            self.assertEqual({r["axis_hi"] for r in d}, {want}, v)
            c = [r for r in rows if r["panel"] == "c" and r["measure"] in ("S_df_ratio", "S_ratio")
                 and r["value"] is not None and r["drawn"] in ("mark", "tick")]
            self.assertEqual({r["axis_kind"] for r in c}, {"log2"})
            self.assertEqual(len({r["axis_hi"] for r in c}), 1)
            hc = c[0]["axis_hi"]
            self.assertEqual({r["axis_lo"] for r in c}, {-hc})
            big = max(abs(math.log2(r["value"])) for r in c if r["value"] > 0)
            self.assertGreaterEqual(hc + 1e-9, min(big, 4))
            self.assertTrue(all(big > s + 1e-12 for s in (1, 2, 3, 4) if s < hc), (v, hc, big))

    def test_fk_error_axis_is_one_symmetric_axis_per_block_row(self):
        for v in ("A", "B"):
            f = self.figs[("FK", v)]
            names = [s["name"] for s in f.sets]
            for b in range(3):
                inb = set(names[b * 3:b * 3 + 3])
                err = [r for r in f.log.rows if r["panel"] == "error" and r["band"] in inb and r["value"] is not None]
                self.assertTrue(err)
                need = max(abs(r["value"]) for r in err)
                want = next((s for s in (0.5, 1, 2, 5) if need <= s + 1e-12), 5)
                self.assertEqual({r["axis_hi"] for r in err}, {want}, (v, b))
                self.assertEqual({r["axis_lo"] for r in err}, {-want}, (v, b))

    # ---- marks: filled S_df on top, open S; bias after RMSE ---------------------------------------------
    def test_filled_is_s_df_open_is_s_and_s_df_is_drawn_last(self):
        for v in ("A", "B"):
            key = ("FJ", v)
            by, order = self.elements(key)
            lanes = {}
            for r in self.figs[key].log.rows:
                if r["panel"] == "c" and r["measure"] in ("S_df_ratio", "S_ratio") and r["id"] in by \
                        and r["drawn"] == "mark" and r["value"] is not None:
                    lanes.setdefault((r["set"], r["option"], r["shape"].split(" ")[0]), {})[r["measure"]] = r["id"]
            self.assertGreater(len(lanes), 20)
            for k, ids in lanes.items():
                if "S_ratio" not in ids:
                    continue
                self.assertNotEqual(by[ids["S_df_ratio"]].get("fill"), "#ffffff", k)
                self.assertEqual(by[ids["S_ratio"]].get("fill"), "#ffffff", k)
                self.assertGreater(order[ids["S_df_ratio"]], order[ids["S_ratio"]], k)

    def test_fk_bias_mark_is_drawn_after_the_rmse_tick(self):
        for v in ("A", "B"):
            key = ("FK", v)
            by, order = self.elements(key)
            pairs = {}
            for r in self.figs[key].log.rows:
                if r["panel"] == "error" and r["id"] in by and r["value"] is not None:
                    kind = "bias" if "bias" in r["measure"] else "rmse"
                    pairs.setdefault((r["set"], r["option"], r["shape"]), {})[kind] = r["id"]
            both = [p for p in pairs.values() if len(p) == 2]
            self.assertGreater(len(both), 20)
            for p in both:
                self.assertGreater(order[p["bias"]], order[p["rmse"]])

    # ---- not computable, refusals ---------------------------------------------------------------------
    def test_every_set_has_a_computed_truth_value_for_none_and_for_most_options(self):
        """A wrong truth tag finds no rows and would leave only not-computable glyphs."""
        for key, f in self.figs.items():
            by_set = {}
            for r in f.log.rows:
                if r["panel"] == "e" and r["shape"] in ("circle", "none tick") and r["option"] != "":
                    by_set.setdefault(r["band"], []).append(r)
            self.assertGreaterEqual(len(by_set), 5, key)
            for band, rows in by_set.items():
                got = [r for r in rows if r["drawn"] == "mark" and isinstance(r["value"], float)]
                none = [r for r in rows if r["option"] == "none" and isinstance(r["value"], float)]
                self.assertTrue(none, (key, band, "no computed none value"))
                self.assertGreaterEqual(len(got), 2, (key, band))

    def test_not_computable_is_never_drawn_as_zero(self):
        n = 0
        for key, r in self.rows():
            if r["drawn"] == "not computable glyph":
                n += 1
                self.assertIsNone(r["value"])
                self.assertIsNone(r["drawn_x"])
                self.assertEqual(r["axis_kind"], "")
                self.assertTrue(r["note"].startswith(("not computable or not tested", "S not computable",
                                                      "S_df not computable", "R-16")), r)
            elif r["drawn"] in ("mark", "tick") and r["source_rows"]:
                self.assertIsNotNone(r["value"], r)
        self.assertGreater(n, 0)
        tw = [r for r in self.res.twin("r2") if r["set"] == "tmt" and r["option"] == "supplied_controls"]
        self.assertTrue(tw and tw[0]["S_df_ratio"] == "NA")
        hits = [r for r in self.figs[("FJ", "B")].log.rows
                if r["band"] == "tmt" and r["option"] == "supplied_controls" and r["measure"] == "S_df_ratio"]
        self.assertTrue(hits and all(r["value"] is None and r["drawn"] == "not computable glyph" for r in hits))
        cox = [r for r in self.figs[("FK", "B")].log.rows
               if r["set"] == "cox" and r["option"] == "supplied_controls" and r["panel"] == "e" and r["shape"] == "circle"]
        self.assertTrue(cox and cox[0]["value"] is None and "R-16" in cox[0]["note"])

    def test_refused_and_failed_cells_are_drawn_as_such_from_a_synthetic_list(self):
        res = Results(ROOT, refused=load_refused(os.path.join(FIX, "SYNTHETIC-refused-cells.tsv")))
        fk = FK(res, "A", 1)
        fk.build()
        fj = FJ(res, "A", 2)
        fj.build()
        hit = {(r["set"], r["option"]): r for r in fk.log.rows if r["drawn"] == "hatch"}
        self.assertEqual(sorted(hit), [("A15", "legacy_manual"), ("cox", "first_pass_nulls")])
        self.assertTrue(hit[("cox", "first_pass_nulls")]["printed_text"].startswith("refused: ruv_factors_follow_groups"))
        self.assertTrue(hit[("A15", "legacy_manual")]["printed_text"].startswith("failed: synthetic_failure"))
        self.assertTrue(all(r["value"] in ("refused", "failed") for r in hit.values()))
        # a refused row for a cell that completed does not hide it; a reset row is not drawn
        self.assertTrue([r for r in fk.log.rows if r["set"] == "p15" and r["option"] == "groups_all_features"
                         and isinstance(r["value"], float)])
        self.assertFalse([r for r in fk.log.rows if r["set"] == "cox" and r["option"] == "legacy_manual"
                          and r["drawn"] == "hatch"])
        txt = [el.text for el in ET.fromstring(fk.svg()).iter() if el.get("data-slot") == "status words"]
        self.assertTrue(any(t.startswith("refused: ruv_factors") for t in txt))
        self.assertTrue(any(t.startswith("failed: synthetic") for t in txt))
        self.assertEqual(fk.check()["fails"], [])
        self.assertEqual(fj.check()["fails"], [])
        self.assertTrue([r for r in fj.log.rows if r["drawn"] == "hatch" and r["set"] == "A15"])

    def test_dataset_status_values(self):
        res = Results(ROOT, refused=load_refused(os.path.join(FIX, "SYNTHETIC-refused-cells.tsv")))
        self.assertEqual(ds(res, "r2", "cox").status("first_pass_nulls"), "refused")
        self.assertEqual(ds(res, "r6a", "A15").status("legacy_manual"), "failed")
        self.assertEqual(ds(res, "r1a", "p15").status("groups_all_features"), "completed")
        self.assertIsNone(ds(res, "r2", "cox").status("no_such_option"))

    # ---- structure -----------------------------------------------------------------------------------------
    def test_every_drawn_row_is_in_the_svg(self):
        for key, f in self.figs.items():
            by, _o = self.elements(key)
            for r in f.log.rows:
                if r["drawn"] in ("mark", "tick", "open tick", "not computable glyph", "glyph", "hatch"):
                    self.assertIn(r["id"], by, (key, r))

    def test_variant_b_has_no_legacy_row(self):
        for name in ("FJ", "FK"):
            f = self.figs[(name, "B")]
            self.assertFalse([r for r in f.log.rows if r["option"].startswith("legacy")])
            for el in self.svg[(name, "B")].iter():
                if el.get("data-slot") in ("option label", "option tag (DRAFT)"):
                    self.assertNotIn("egacy", el.text)
            self.assertEqual([o for o, _ in f.OPT], ["groups_all_features", "technical_replicates",
                                                     "supplied_controls", "first_pass_nulls", "none"])
            self.assertTrue([r for r in self.figs[(name, "A")].log.rows if r["option"].startswith("legacy")]
                            or name == "FK")

    def test_undeclared_batch_options_are_not_drawn(self):
        for f in self.figs.values():
            self.assertFalse([r for r in f.log.rows if "batch" in r["option"]])

    def test_primary_contrast_matches_twin(self):
        for key, s in (("r1a", "p15"), ("r1b", "p15"), ("r2", "cox"), ("r2", "ion1"), ("r2", "tmt"),
                       ("r4a1", "quartet_bal"), ("r5b", "schurch_full"), ("r6a", "A15")):
            idx = self.res.metrics(key)
            for r in self.res.select(key, set_=s):
                if r["n_calls"] == "NA":
                    continue
                hit = [v for (run, m, a, c, d), v in idx.items()
                       if run == r["run"] and m == "truth_n_calls" and c == CONTRAST[s] and d.startswith("k16")]
                self.assertTrue(hit and hit[0][0] == r["n_calls"], (key, s, r["run"]))

    def test_exemplar_columns_are_chosen_by_rule_and_are_the_declared_sets(self):
        f = self.figs[("FJ", "A")]
        self.assertEqual([b["ex_ds"].set for b in f.bands], ["p15", "tmt", "seqc", "A15", "lipid_full"])
        self.assertEqual(self.figs[("FJ", "B")].bands[2]["ex_ds"].set, "seqc")

        declared = {"a", "b", "c"}
        pick = pick_exemplar([("x", declared, 10), ("y", declared, 12), ("z", {"a"}, 99)], declared)
        self.assertEqual(pick[0], "y")                            # most samples among the sets running the full list
        self.assertEqual(pick_exemplar([("b", declared, 12), ("a", declared, 12)], declared)[0], "a")   # tie: first id
        self.assertEqual(pick_exemplar([("p", {"a"}, 5), ("q", {"a", "b"}, 5)], declared)[0], "q")      # fallback

    def test_seqc_error_is_uncentred_and_marked_so_while_centred_measures_are_absent(self):
        fk = self.figs[("FK", "B")]
        seqc = fk.sets[4]
        self.assertFalse(seqc["centred"])
        self.assertIn("uncentred: centred measure not in the 0.9.2 aggregates", seqc["label"])
        self.assertTrue([r for r in fk.log.rows if r["set"] == "seqc" and r["measure"].startswith("truth_bias qpcr uncentred")])

    def test_proof_labels(self):
        for key in self.figs:
            txt = " ".join(el.text or "" for el in self.svg[key].iter() if el.tag.endswith("text"))
            self.assertIn("Storey", txt)
            self.assertIn("BH", txt)
        tmt = [el.text for el in self.svg[("FJ", "B")].iter() if el.tag.endswith("text")]
        self.assertTrue(any(t and "5 groups" in t for t in tmt))

    # ---- print check ----------------------------------------------------------------------------------------
    def test_generator_and_svg_print_checks_pass_for_all_four_figures(self):
        import tempfile
        for key, f in self.figs.items():
            self.assertEqual(f.check()["fails"], [], key)
            self.assertLessEqual(f.check()["key_lines"], 3, key)
            with tempfile.TemporaryDirectory() as d:
                p = os.path.join(d, "f.svg")
                with open(p, "w", encoding="utf-8") as fh:
                    fh.write(f.svg())
                self.assertEqual(printcheck_svg.check_svg(p)["fails"], [], key)

    # declared worst-case strings per slot (print-check.md), written out here and not imported
    WORST_FJ = {"e": ["8888/8888", "88888/88888", "88; ws 888", "888/888"], "f": ["8888", "888"],
                "S": "S <0.01", "S_df": "S_df <0.01", "k": "88"}
    WORST_FK = ["8888.5/8888", "88888/88888", "88; ws 88.5", "888.5/888"]

    def test_worst_case_strings_pass_the_same_check_and_are_the_declared_ones(self):
        for name, cls_, valve in (("FJ", FJ, 2), ("FK", FK, 1)):
            for v in ("A", "B"):
                f = cls_(self.res, v, valve, worst=True, **({"pca": PanelA.by_cls()} if name == "FJ" and v == "B" else {}))
                f.build()
                self.assertEqual(f.check()["fails"], [], (name, v))
                texts = [el.text or "" for el in ET.fromstring(f.svg()).iter() if el.tag.endswith("text")]
                want = (self.WORST_FJ["e"] + self.WORST_FJ["f"] + [self.WORST_FJ["S"], self.WORST_FJ["S_df"], self.WORST_FJ["k"]]
                        if name == "FJ" else self.WORST_FK)
                for w in want:
                    self.assertIn(w, texts, (name, v, w))
                if name == "FJ" and v == "B":
                    self.assertIn("omics_ruv_", texts)            # panel a refused state, longest class, wrapped

    def test_worst_case_string_of_every_count_slot(self):
        """Each count slot holds its own declared worst case (a shortened string in one slot must be caught)."""
        want_fj = {"e count, dia": "8888/8888", "e count, tmt": "8888/8888", "e count, trx": "88888/88888",
                   "e count, met": "88; ws 888", "e count, lip": "888/888"}
        want_fk = {"Cox": "8888.5/8888", "IonStar": "8888.5/8888", "PXD055981 p15": "8888.5/8888", "SEQC": "8888.5/8888",
                   "TMT": "8888.5/8888", "Schurch": "8888.5/8888", "Quartet RNA": "88888/88888",
                   "Quartet T-L4": "88; ws 88.5", "ST002402": "888.5/888"}
        for v in ("A", "B"):
            for cls_, valve, slots in ((FJ, 2, want_fj), (FK, 1, {f"false-side count, {k}": s for k, s in want_fk.items()})):
                f = cls_(self.res, v, valve, worst=True)
                f.build()
                got = {}
                for el in ET.fromstring(f.svg()).iter():
                    if el.get("data-slot") in slots:
                        got.setdefault(el.get("data-slot"), set()).add(el.text)
                self.assertEqual(got, {k: {s} for k, s in slots.items()}, (cls_.__name__, v))
            f = FK(self.res, v, 1, worst=True)
            f.build()
            self.assertEqual({el.text for el in ET.fromstring(f.svg()).iter() if el.get("data-slot") == "positives tested"},
                             {"8888"})

    # ---- F-14: counts are those of the unit nearest the median ----------------------------------------------
    def test_printed_counts_are_those_of_the_unit_nearest_the_median(self):
        mets = {}
        for rel in {r["source_files"] for _k, r in self.rows() if r["source_files"].endswith("metrics.tsv")}:
            with open(os.path.join(ROOT, rel), encoding="utf-8", newline="") as fh:
                for row in csv.DictReader(fh, delimiter="\t"):
                    mets[(rel, row["run"], row["measure"], row["assay"], row["contrast"], row["detail"])] = row["value"]
        pair = {"truth_fdp": ("truth_n_false_calls", "truth_n_calls"),
                "truth_null_call_rate": ("truth_n_null_calls", "truth_n_nulls_tested")}
        n = 0
        for key in (("FK", "A"), ("FK", "B")):
            for r in self.figs[key].log.rows:
                if r["panel"] != "e" or r["n_units"] < 2 or r["measure"] not in pair or r["drawn"] != "mark" or not r["source_rows"]:
                    continue
                best = None
                for ref in r["source_rows"].split(";"):
                    rel, row = self.src.ref(ref)
                    v = float(row["value"])
                    cand = (abs(v - float(r["value"])), row["run"], row)
                    best = cand if best is None or cand[:2] < best[:2] else best
                row = best[2]
                num_m, den_m = pair[r["measure"]]
                get = lambda m: mets[(rel, row["run"], m, row["assay"], row["contrast"], row["detail"])]
                want = f"{float(get(num_m)):g}/{float(get(den_m)):g}"
                self.assertEqual(r["printed_text"], want, (key, r))
                n += 1
        self.assertGreater(n, 5)

    def test_captions_state_the_test_per_set_only_as_recorded(self):
        """0.9.2 has no run-3 check: every transcriptomics set ran edgeR QL. With the check, the per-set sentence appears."""
        for key in (("FJ", "A"), ("FJ", "B"), ("FK", "A"), ("FK", "B")):
            cap = " ".join(el.text or "" for el in self.svg[key].iter() if el.get("data-caption"))
            self.assertIn("0.9.2 code: edgeR QL on every transcriptomics set", cap, key)
            self.assertNotIn("limma-voom", cap, key)
        res = Results(ROOT)
        res.da_checked = lambda: True                                     # the run-3 check is present and TRUE
        for name, cls_, valve in (("FJ", FJ, 2), ("FK", FK, 1)):
            for v in ("A", "B"):
                f = cls_(res, v, valve)
                f.build()
                cap = " ".join(el.text or "" for el in ET.fromstring(f.svg()).iter() if el.get("data-caption"))
                self.assertIn("limma-voom", cap, (name, v))
                self.assertNotIn("edgeR QL on every", cap, (name, v))
                self.assertEqual(f.check()["fails"], [], (name, v))

    def test_dia_option_tags_in_layout_b(self):
        for el_text in ("default with limpa", "not advised with limpa", "default, standard DIA"):
            texts = [el.text for el in self.svg[("FJ", "B")].iter() if el.tag.endswith("text")]
            self.assertIn(el_text, texts)
            self.assertNotIn(el_text, [el.text for el in self.svg[("FJ", "A")].iter() if el.tag.endswith("text")])

    # ---- D5 (VAL-967): supplementary Wilcoxon cells are routed away ---------------------------------------------
    def test_wx_rows_are_kept_out_of_the_main_rows_and_the_duplicate_guard(self):
        import tempfile
        head = "run\tset\tunit\tlevel\toption\tstatus\tassay\n"
        rows = ("qbal_none\tquartet_bal\tqbal\t\tnone\tcompleted\tall\n"
                "qbal_none_WX\tquartet_bal\tqbal\t\tnone\tcompleted\tall\n")
        with tempfile.TemporaryDirectory() as d:
            os.makedirs(os.path.join(d, "k317-r1a-dia"))
            with open(os.path.join(d, "k317-r1a-dia", "table-twin.tsv"), "w", encoding="utf-8") as fh:
                fh.write(head + rows)
            with open(os.path.join(d, "k317-r1a-dia", "checks.tsv"), "w", encoding="utf-8") as fh:
                fh.write("check\tresult\tn_cells_compared\nda_test_applied_equals_requested\tTRUE\t2\n")
            res = Results(d)
            main = res.select("r1a")
            self.assertEqual([r["run"] for r in main], ["qbal_none"])
            self.assertEqual([r["run"] for r in res.supplement("r1a")], ["qbal_none_WX"])
            Dataset(res, "r1a", main, "quartet_bal")                  # no duplicate-unit error
            res2 = Results(d, refused=[dict(run="qbal_none_WX", set="quartet_bal", unit="qbal", option="none",
                                            outcome="refused", condition_class="x", reason_class="x", message_sha256="")])
            self.assertIsNone(Dataset(res2, "r1a", res2.select("r1a"), "quartet_bal").status("zzz"))
            d2 = Dataset(res2, "r1a", res2.select("r1a"), "quartet_bal")
            self.assertEqual(d2.status("none"), "completed")
            self.assertNotIn("none", d2.refused)                      # the WX refusal was not matched to the main row

    def test_a_request_with_wx_rows_needs_the_da_test_check_true(self):
        import tempfile
        head = "run\tset\tunit\tlevel\toption\tstatus\tassay\n"
        rows = "qbal_none\tquartet_bal\tqbal\t\tnone\tcompleted\tall\nqbal_none_WX\tquartet_bal\tqbal\t\tnone\tcompleted\tall\n"
        for check, ok in ((None, False), ("FALSE", False), ("NA", False), ("TRUE", True),
                          ("FALSE,TRUE", False), ("TRUE,FALSE", False), ("TRUE,TRUE", True), ("TRUE,NA", False)):
            with tempfile.TemporaryDirectory() as d:
                os.makedirs(os.path.join(d, "k317-r1a-dia"))
                with open(os.path.join(d, "k317-r1a-dia", "table-twin.tsv"), "w", encoding="utf-8") as fh:
                    fh.write(head + rows)
                if check:
                    with open(os.path.join(d, "k317-r1a-dia", "checks.tsv"), "w", encoding="utf-8") as fh:
                        fh.write("unit\tcheck\tresult\tn_cells_compared\n" + "".join(
                            f"u{i}\tda_test_applied_equals_requested\t{c}\t2\n" for i, c in enumerate(check.split(","))))
                if ok:
                    Results(d).select("r1a")
                else:
                    with self.assertRaises(ValueError):
                        Results(d).select("r1a")
        with tempfile.TemporaryDirectory() as d:                       # a FALSE is refused even with no WX rows
            os.makedirs(os.path.join(d, "k317-r1a-dia"))
            with open(os.path.join(d, "k317-r1a-dia", "table-twin.tsv"), "w", encoding="utf-8") as fh:
                fh.write(head + rows.split("\n")[0] + "\n")
            with open(os.path.join(d, "k317-r1a-dia", "checks.tsv"), "w", encoding="utf-8") as fh:
                fh.write("check\tresult\tn_cells_compared\nda_test_applied_equals_requested\tFALSE\t1\n")
            with self.assertRaises(ValueError):
                Results(d).select("r1a")


class Environment(unittest.TestCase):
    def test_the_results_path_is_set(self):
        """A missing KIT295_RESULTS must fail the suite, not skip 25 tests and report OK."""
        self.assertTrue(ROOT and os.path.isdir(ROOT), "set KIT295_RESULTS to the results-092 folder")


class PanelA(unittest.TestCase):
    """Panel a from the synthetic fixture in the R1 export format; real scores are never committed."""

    @classmethod
    def setUpClass(cls):
        cls.by = panel_a.load_pca(os.path.join(FIX, "SYNTHETIC-pca-scores.tsv"))

    @staticmethod
    def rows(opt, pts, n=16):
        return [dict(set="s", unit="u", option=opt, sample=f"S{i}", group=g, PC1=str(x), PC2=str(y),
                     var_share_PC1="0.3", var_share_PC2="0.2", n_samples_retained=str(n), n_common_features="10")
                for i, (g, x, y) in enumerate(pts)]

    @classmethod
    def by_cls(cls):
        return panel_a.load_pca(os.path.join(FIX, "SYNTHETIC-pca-scores.tsv"))

    @unittest.skipUnless(ROOT and os.path.isdir(ROOT), "set KIT295_RESULTS")
    def test_refused_panels_on_two_exemplars_fit_their_cell(self):
        """The auditor's probe: the all-features option refused on p15 and lipid_full, longest classes."""
        by = {k: [r for r in v if not (k in ("p15", "lipid_full") and r["option"] == "groups_all_features")]
              for k, v in self.by.items()}
        listing = [dict(run="p15-full_groups_all_features", set="p15", unit="p15-full", option="groups_all_features",
                        outcome="refused", condition_class="ruv_factors_follow_groups",
                        reason_class="ruv_factors_follow_groups", message_sha256=""),
                   dict(run="lipid_full-sp1_groups_all_features", set="lipid_full", unit="lipid_full-sp1",
                        option="groups_all_features", outcome="refused",
                        condition_class="omics_ruv_insufficient_controls",
                        reason_class="omics_ruv_insufficient_controls", message_sha256="")]
        f = FJ(Results(ROOT, refused=listing), "B", 2, pca=by)
        f.build()
        self.assertEqual(f.check()["fails"], [])
        texts = [el.text for el in ET.fromstring(f.svg()).iter() if el.get("data-slot") == "PCA refused"]
        self.assertIn("refused:", texts)
        self.assertEqual("".join(x for x in texts if x != "refused:").count("_"), 3 + 3)   # both classes, all words kept
        self.assertTrue(all(len(x) < 24 for x in texts))                                    # wrapped, not one long line

    def test_wrap_class_breaks_only_after_underscores(self):
        for c in ("omics_ruv_insufficient_controls", "ruv_factors_follow_groups", "ruv_k_above_limit"):
            self.assertEqual("".join(panel_a.wrap_class(c, 30)), c)
            self.assertTrue(all(ln.endswith("_") for ln in panel_a.wrap_class(c, 30)[:-1]))

    def test_fixture_is_in_the_r1_format_and_synthetic(self):
        self.assertTrue(set(self.by) >= {"p15", "tmt", "seqc", "A15", "lipid_full"})
        self.assertTrue(all(r["unit"] == "synthetic-u1" for rows in self.by.values() for r in rows))
        with self.assertRaises(ValueError):
            panel_a.load_pca(os.path.join(FIX, "SYNTHETIC-refused-cells.tsv"))

    def test_sign_rule_first_group_of_the_contrast_has_a_non_negative_centroid(self):
        m = panel_a.model(self.rows("none", [("A", -2, -3), ("A", -4, -1), ("B", 1, 2), ("B", 2, 1)]), "A")
        for k in (0, 1):
            self.assertGreaterEqual(m["pair"]["none"]["centroids"]["A"][k], 0)
        self.assertEqual([p["PC1"] for p in m["pair"]["none"]["points"]], [2, 4, -1, -2])
        keep = panel_a.model(self.rows("none", [("A", 2, 3), ("B", -1, -2)]), "A")
        self.assertEqual(keep["pair"]["none"]["points"][0]["PC1"], 2)

    def test_shared_limit_is_1_05_times_the_largest_score_of_either_panel(self):
        rows = self.rows("none", [("A", 1, 2), ("B", -3, 1)]) + self.rows("groups_all_features", [("A", 6, 1), ("B", -1, 0)])
        self.assertAlmostEqual(panel_a.model(rows, "A")["half"], 1.05 * 6)

    def test_marker_radius_and_slots(self):
        small = panel_a.model(self.rows("none", [("A", 1, 1), ("B", 2, 2)], n=60), "A")
        big = panel_a.model(self.rows("none", [("A", 1, 1), ("B", 2, 2)], n=61), "A")
        self.assertEqual((small["radius"], big["radius"]), (1.6, 1.2))
        m = panel_a.model(self.rows("none", [("b2", 1, 1), ("a1", 2, 2), ("c3", 0, 1)]), "a1")
        self.assertEqual(list(m["slots"]), ["a1", "b2", "c3"])
        self.assertEqual((m["slots"]["a1"], m["slots"]["b2"]), (panel_a.SLOTS[0], panel_a.SLOTS[1]))

    def test_a_missing_preset_is_a_refused_state(self):
        m = panel_a.model(self.rows("none", [("A", 1, 1), ("B", 2, 2)]), "A")
        self.assertIsNone(m["pair"]["groups_all_features"])

    @unittest.skipUnless(ROOT and os.path.isdir(ROOT), "set KIT295_RESULTS")
    def test_panel_a_draws_and_passes_the_print_check(self):
        f = FJ(Results(ROOT), "B", 2, pca=self.by)
        f.build()
        self.assertEqual(f.check()["fails"], [])
        svg = f.svg()
        self.assertIn("SYNTHETIC panel a", svg)
        self.assertIn('fill-opacity="0.85"', svg)
        self.assertEqual(len(re.findall(r"PC1 \d+\.\d %, PC2 \d+\.\d %", svg)), 10)    # labels outside the square
        self.assertFalse([el for el in ET.fromstring(svg).iter() if el.get("data-slot") == "PC label"
                          and el.get("data-rot") not in ("", None)])


if __name__ == "__main__":
    unittest.main()
