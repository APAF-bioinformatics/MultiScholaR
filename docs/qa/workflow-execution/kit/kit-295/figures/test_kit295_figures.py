"""Self-test of the KIT-295 figure code (stdlib unittest). No R, no network.

  KIT295_RESULTS=/path/to/docs/qa/kit-317/results-092 python3 -I test_kit295_figures.py -v

0.9.2 aggregates, figure-code proof (VAL-963); not the paper's figure.
"""
import csv
import os
import statistics
import sys
import unittest
import xml.etree.ElementTree as ET

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from kit295_reader import PRIMARY, Results, num  # noqa: E402
from kit295_fj import FJ  # noqa: E402
from kit295_fk import FK  # noqa: E402

ROOT = os.environ.get("KIT295_RESULTS")


@unittest.skipUnless(ROOT and os.path.isdir(ROOT), "set KIT295_RESULTS to the results-092 folder")
class Figures(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.res = Results(ROOT)
        cls.figs = {}
        for name, cls_, valve in (("FJ", FJ, 2), ("FK", FK, 1)):
            for v in ("A", "B"):
                f = cls_(cls.res, v, valve)
                f.build()
                cls.figs[(name, v)] = f
        cls._lines = {}

    def source_value(self, rel, line, measure):
        """Re-read one source row from the file, independently of the reader."""
        if rel not in self._lines:
            with open(os.path.join(ROOT, rel), encoding="utf-8", newline="") as fh:
                self._lines[rel] = fh.read().split("\n")
        raw = self._lines[rel][line - 1].split("\t")
        head = self._lines[rel][0].split("\t")
        col = "value" if rel.endswith("metrics.tsv") else measure
        return num(raw[head.index(col)])

    def test_every_plotted_value_equals_its_source_row(self):
        n = 0
        for key, f in self.figs.items():
            for r in f.log.rows:
                if not r["source_rows"] or r["value"] is None or r["drawn"] in ("glyph",):
                    continue
                vals = []
                for ref in r["source_rows"].split(";"):
                    rel, line = ref.rsplit(":", 1)
                    vals.append(self.source_value(rel, int(line), r["measure"]))
                vals = [v for v in vals if v is not None]
                self.assertTrue(vals, (key, r))
                self.assertAlmostEqual(statistics.median(vals), float(r["value"]), places=12, msg=str((key, r)))
                n += 1
        self.assertGreater(n, 1000)

    def test_every_drawn_row_is_in_the_svg(self):
        for key, f in self.figs.items():
            ids = {el.get("data-row") for el in ET.fromstring(f.svg()).iter() if el.get("data-row")}
            for r in f.log.rows:
                if r["drawn"] in ("mark", "tick", "open tick", "not computable glyph", "glyph"):
                    self.assertIn(str(r["id"]), ids, (key, r))

    def test_not_computable_is_never_drawn_as_zero(self):
        n = 0
        for key, f in self.figs.items():
            for r in f.log.rows:
                if r["drawn"] == "not computable glyph":
                    n += 1
                    self.assertIsNone(r["value"])
                    self.assertIsNone(r["drawn_x"])
                    self.assertEqual(r["axis_kind"], "")
                elif r["drawn"] in ("mark", "tick") and r["source_rows"]:
                    self.assertIsNotNone(r["value"], r)
        self.assertGreater(n, 0)
        # the known cases: TMT supplied S_df is NA in the twin; Cox supplied false side is R-16
        tw = [r for r in self.res.twin("r2") if r["set"] == "tmt" and r["option"] == "supplied_controls"]
        self.assertTrue(tw and tw[0]["S_df_ratio"] == "NA")
        hits = [r for r in self.figs[("FJ", "B")].log.rows
                if r["band"] == "tmt" and r["option"] == "supplied_controls" and r["measure"] == "S_df_ratio"]
        self.assertTrue(hits and all(r["value"] is None and r["drawn"] == "not computable glyph" for r in hits))
        cox = [r for r in self.figs[("FK", "B")].log.rows
               if r["set"] == "cox" and r["option"] == "supplied_controls" and r["panel"] == "e" and r["shape"] == "circle"]
        self.assertTrue(cox and cox[0]["value"] is None and "R-16" in cox[0]["note"])

    def test_variant_b_has_no_legacy_row(self):
        for name in ("FJ", "FK"):
            f = self.figs[(name, "B")]
            self.assertFalse([r for r in f.log.rows if r["option"].startswith("legacy")])
            for el in ET.fromstring(f.svg()).iter():
                if el.get("data-slot") in ("option label", "option tag (DRAFT)"):
                    self.assertNotIn("egacy", el.text)
            self.assertEqual([o for o, _ in f.OPT], ["groups_all_features", "technical_replicates",
                                                     "supplied_controls", "first_pass_nulls", "none"])
            fa = self.figs[(name, "A")]
            self.assertTrue([r for r in fa.log.rows if r["option"].startswith("legacy")] or name == "FK")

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
                       if run == r["run"] and m == "truth_n_calls" and c == PRIMARY[s] and d.startswith("k16")]
                self.assertTrue(hit and hit[0][0] == r["n_calls"], (key, s, r["run"]))

    def test_exemplar_columns_are_the_declared_sets(self):
        f = self.figs[("FJ", "A")]
        self.assertEqual([b["ex_ds"].set for b in f.bands], ["p15", "tmt", "quartet_bal", "A15", "lipid_full"])


if __name__ == "__main__":
    unittest.main()
