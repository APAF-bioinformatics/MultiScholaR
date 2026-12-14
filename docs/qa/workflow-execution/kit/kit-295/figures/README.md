# KIT-295 figure code: F-J and F-K (figure-code proof)

**0.9.2 aggregates, figure-code proof (VAL-963); not the paper's figure.** All wording in the figures is DRAFT.
Stdlib Python only; no R, no runner job. The aggregates are read from a path
(`docs/qa/kit-317/results-092` of `origin/k317-results-092`); they are not copied here.

    python3 -I build_figures.py RESULTS_DIR output [--refused LIST.tsv] [--pca-scores SCORES.tsv] [--worst] [--no-fk]
    for f in F-J-r1.9 F-J-restart F-K-r1.9 F-K-restart; do python3 -I printcheck_svg.py output/$f.svg output/$f.print-check.json; done
    KIT295_RESULTS=RESULTS_DIR python3 -I test_kit295_figures.py
    KIT295_RESULTS=RESULTS_DIR python3 -I run_mutations.py output/mutation-runs.txt

**Significance rule of the proof (VAL-714, audit F-11).** The 0.9.2 run is bound to `694cc9326` (2026-12-06), before KIT-325
(`0cd60cfa6`, 2026-12-08): the proof's proteomics, lipid and metabolomics calls use **Storey's q**; the third run is on **BH**.
The aggregates carry no field naming the significance column, so the code cannot assert BH; the banner of every figure says so.
For the third run the report should record the significance column per request; the code should then assert BH for
proteomics, lipidomics and metabolomics and the declared test per VAL-967 for transcriptomics (not done here).

## Files

| File | What it is |
|---|---|
| `kit295_reader.py` | Reads `table-twin.tsv` and `metrics.tsv`; medians over units and the across-unit interval (9.4 item 18); every value keeps file and line. Reads the refused-cells list of rule R2 (`load_refused`); `pick_exemplar` is the 9.2 item 4 rule. |
| `kit295_canvas.py`, `kit295_fj.py`, `kit295_fk.py` | Drawing code, from the layout constants of the declared wireframes (valves 0 to 2 for F-J, 0 to 1 for F-K). Texts carry their cell as data attributes. |
| `kit295_panel_a.py` | Panel a (9.3 items 8 to 10): sign rule, shared 1.05 x limit, radius, slots, centroid crosses, refused state. Drawn from the R1 export format. |
| `kit295_plotlog.py` | Writes the figure's own table twin (now with the axis pixel extents). |
| `build_figures.py` | Driver. |
| `make_synthetic_pca.py`, `fixtures/SYNTHETIC-pca-scores.tsv` | Seeded synthetic scores in the R1 export format. The only PCA input committed: real per-sample scores are never committed (VAL-47). |
| `fixtures/SYNTHETIC-refused-cells.tsv` | Hand-written refused-cells list in the R2 format for the tests (decoy and reset rows included). Not derived from any run. |
| `printcheck.py` | The declared check, copied unchanged from `tickets/kit/kit-295-figure-design/`. |
| `printcheck_svg.py` | The declared check run on a written SVG alone (regression only; no valve is chosen). |
| `test_kit295_figures.py` | Self-test (39 tests; a missing `KIT295_RESULTS` fails the suite instead of skipping); `run_mutations.py` applies 29 mutations to a temporary copy, plus the no-results-path case, and requires the self-test to fail. |
| `output/F-J-r1.9.svg`, `F-J-restart.svg`, `F-K-r1.9.svg`, `F-K-restart.svg` | The figures. r1.9 = seven bands as declared; restart = D2 to D4 (no Legacy rows, app option order, no hairlines, default and "not advised" tagged). Built with the counted run's refusals (see below). |
| `output/*.plot-table.tsv` | Table twin of each figure: every plotted number with set, option, shape, measure, value, interval, n units, printed count, drawn x, axis, source file and row, note (the not-computable reason from the metrics status). |
| `output/*.print-check.json` | Print check run on the SVG; `*.generator-check.json` the same measured at drawing time. |
| `output/worst-case/` | The same four figures with every result-dependent text slot at its declared worst case (SVG and checks). |
| `output/synthetic-panel-a/F-J-restart.svg` | Layout B with panel a drawn from the synthetic fixture; the banner says "SYNTHETIC panel a". |
| `output/self-test.txt`, `output/mutation-runs.txt`, `output/EDITS-results-092.tsv` | Self-test and mutation results; the aggregates' EDITS.tsv (travels with the twin rows it edits). |

## Restart layout (variant B): source of the option order

`R/utils_omic_gui_config.R` on `origin/staging-merge-20261214e`: rows of each table in order groups_all_features,
technical_replicates, supplied_controls, first_pass_nulls, none: classic proteomics lines 2197-2242, DIA with limpa
2253-2307, transcriptomics 2329-2365 (technical replicates "Not offered": hatched), lipids and metabolites 2380-2420. The two
batch rows are inserted before `legacy` by `omicGuiRuvTable` (lines 1636-1643), shown only with test features and a declared
batch (`mod_omic_norm_panels.R`, KIT-314 block). Legacy rows are filtered from the screen at `mod_omic_norm_panels.R:928`.
Default: `selected = "none"` (`utils_omic_gui_config.R:1630-1631`); DIA with limpa `selected = "groups_all_features"` (:2310, VAL-832).
"Not advised": first_pass_nulls note, DIA with limpa (:2271), lipids and metabolites (:2403). The tags are drawn under the
row label in F-J only; F-K rows are shared by sets of different omics, so F-K B carries no tags (deviation, audit F-13; the F-K caption qualifies the default instead: no RUV when no control list is held, supplied controls pre-selected with a list; wording is the owner's).

## Panel a (PCA pair)

The aggregates hold no sample-level PCA scores (only `pca_status`, `n_common_features`, `D_w`, `D_b`, `S`), so the figures in
`output/` draw the placeholder "sample scores not in the 0.9.2 aggregates". The drawing code for items 8 to 10 is written and
tested against the synthetic fixture in the R1 export format (`set, unit, option, sample, group, PC1, PC2, var_share_PC1,
var_share_PC2, n_samples_retained, n_common_features`): sign rule (the first group of the primary contrast has a non-negative
centroid on each component), one shared limit of 1.05 x the largest absolute score of either panel, radius 1.6 pt for n <= 60
else 1.2 pt, colour and shape slots by alphabetical group id, opacity 0.85, no outline, a cross at each group centroid, a
refused preset printed as "refused: class". `output/synthetic-panel-a/` shows the result and is labelled synthetic.
**Requirement for the third run (unchanged):** export the sample scores of `none` and `groups_all_features` for each exemplar:
p15, tmt, seqc, A15, lipid_full (lowest-seed unit; the SEQC PCA unit rule applies).

## Refused and failed cells (rule R2, audit F-01)

The aggregates hold completed rows only. The counted run's own `cells.tsv` (local copies under `k317-counted-092/`, status and
class columns only) lists the refused cells: `ruv_factors_follow_groups`, `omics_ruv_insufficient_controls` and
`ruv_k_above_limit`. A list in the R2 format (run, set, unit, option, outcome, condition_class, reason_class, message_sha256)
was built from it **locally** (40 rows after dropping the `_N2` and `_designBD` rows; none has outcome failed) and passed with
`--refused`. **The list itself is not committed**; the committed SVGs show only the status and class it gives. Panel b draws a
saltire for a refused cell and an open triangle for a failed one; where no unit completed, the c to f cells are hatched and
carry "refused: class" (F-K: across the set's three panels). A cell that completed in some units only is half-filled. In
the proof this draws refusals for A15 `legacy_manual` (layout A), Cox `first_pass_nulls`, and a half-filled `first_pass_nulls` mark for lipid_full (one split refused). The tests use a synthetic list (`fixtures/SYNTHETIC-refused-cells.tsv`).

## Rulings applied (plan section 8) and decisions taken

1. **Transcriptomics exemplar = `seqc`** by the 9.2 item 4 rule (`pick_exemplar`, run from the declared option list), no longer
   hard-coded. The R-10 edit that moved the band to `quartet_bal` was made after the look and is recorded as such. SEQC's
   truth columns come from the ERCC metrics rows (the twin's truth columns for SEQC are NA); its ‡ sits on `supplied_controls`.
2. **F-K error axis (R5):** one linear symmetric log2 axis per block row; half-range = the smallest of 0.5, 1, 2, 5 containing
   every bias mark and RMSE tick in the row (whiskers excluded); beyond 5 the mark is pinned with `//`. Here rows 1 to 3 give
   2, 2 and 0.5 (see the plot tables). Frame: uncentred; positives where they exist, nulls for Schurch and the lipid set.
3. **SEQC frame:** drawn centred only when `qpcr_bias_centred` and `qpcr_rmse_centred` exist. The 0.9.2 aggregates lack them, so
   SEQC is drawn uncentred and marked "uncentred: centred measure not in the 0.9.2 aggregates"; nothing is derived. (The
   audit, F-08, notes that `qpcr_rmsd_centred` and `qpcr_offset` are present; they are a different measure name and are not used.)
4. **Counts of multi-unit sets (F-14):** the printed counts are those of the unit nearest the median (first unit id on a tie), so
   they reproduce a real unit and no longer read "12.5". Declared formats: none values in column c as 3 significant figures at 1
   or more, 2 decimals below 1, "<0.01" below 0.01 (widest string 5 characters).
5. **Axis limits (F-10)** are computed from the marks that are drawn (context ticks S_df only, no lipid_s0 open S, chance ticks
   in d included).
6. **Draw order (F-04):** column c draws the connector, then the open S, then the filled S_df last; F-K draws the RMSE tick
   first and the bias dot after it.
7. **Layout B labels (F-15):** the DIA nuisance in B is "rank by well position within the mix (acquisition order not recorded)"
   (VAL-536). The TMT header counts 5 groups (F-05).
8. **‡ (F-16)** sits in the gutter between d and e (F-K: between the true-call count and the error panel), clear of the marks.
9. **Not computable (F-17):** key entry "not computable or not tested"; the table-twin note is the metrics status verbatim.
10. **Undeclared options** `batch_in_model` and `groups_all_features_batch` are not drawn (R3: test-setting only).

## Worst-case print check (audit F-03; 9.5 item 21; no new valve)

`--worst` fills every result-dependent slot with its declared worst case and re-runs the declared check on the SVG:
F-J: k "88", `S 88.8`, `S_df 88.8` (3 significant figures), counts per band (`8888/8888`, `8888`; transcriptomics
`88888/88888`; metabolites `88; ws 888`), layout B with its longer DIA label and row tags. F-K (with the grown key, 3 lines):
false-side counts with a half count (`8888.5/8888`, `88888/88888` for Quartet RNA, `88; ws 88.5`, `888.5/888`), positives `8888`;
F-J none values at the widest declared form (`S <0.01`, `S_df <0.01`); panel a's refused state at the longest class
(`omics_ruv_insufficient_controls`, wrapped after underscores over 2 or 3 lines; the first band's second panel in worst mode).
A test pins each count slot to its declared string. **Result: all
four worst-case figures, 0 failures** (lettering 4.5 pt, strokes 0.5 pt, depth 659 pt F-J / 657 pt F-K, key 3 lines, tightest
text pair 0.52 pt F-J and 1.40 pt F-K). Files: `output/worst-case/`. To fit the key in 3 lines the key entries were reordered
and shortened within the valve-2 wording list; no valve was added.

## Self-test and mutation runs (audit F-02)

39 tests, all passing on the 0.9.2 aggregates. They re-read each source row independently and check: set, option, variant (no N2,
no batch-design arms, design B only for T-L4 technical replicates and its baseline), contrast, truth tag, error class and
assay of every source row; every interval; every x from value and axis extents against both the table and the SVG element; the
d, c and F-K error axes from the drawn marks; filled and open marks and draw order; a hand-read anchor (p15 groups_all_features
S_df ratio 1.0962 at x 278.13); exemplars by rule; refusals and failures from a synthetic list; panel a from the synthetic
fixture; the worst-case builds; the declared print check on all four SVGs. `output/mutation-runs.txt` holds the 29 mutation
runs (the 10 of the audit, two draw-order mutations, and 17 on the fold-ins: nearest-unit counts, the DIA tag, shortened worst
strings, the `<0.01` slot, panel a's wrap and worst case, the WX routing and its check) and the case of a missing results path;
**all are killed**, and the unmutated baseline passes. Before the first correction pass 8 of the 10 audit mutations survived;
before pass 2 four of the auditor's own fold-in mutations survived.

## Section 9 revisions implied (listed, section 9 not edited)

- 9.2 item 4: exemplar chosen in code by the rule; the transcriptomics exemplar is `seqc`, R-10 recorded as after the look.
- 9.3 items 8 to 10: the panel a sign rule, limits, radius, slots and refused state as implemented here; the export format is R1.
- 9.4 items 13 and 18: axis limits come from the drawn marks; the F-K error axis (R5); the count rule of F-14 and the formats above.
- 9.4 item 19 and R2: glyphs for refused (saltire) and failed (open triangle); hatching with the class where no unit completed.
- 9.4 item 20: the not-computable key entry "not computable or not tested" and its reasons (table twin).
- 9.5 item 21: worst-case strings now include layout B, the F-K key, half counts and 3-significant-figure values.
- Layout B text: DIA nuisance label (VAL-536), default and "not advised" tags, F-K caption qualification of the default (F-13).
- F-12 (closed in pass 2, D5 / VAL-967; P2-1 in pass 3): runs named `..._WX` (the supplementary Wilcoxon cells of run 3) are kept
  out of the main rows and of the refusal matching, exactly as `_N2` is, and are available as `Results.supplement(key)`. Any
  FALSE row of the check `da_test_applied_equals_requested` is refused for every request; a request that has WX cells needs at
  least one row and every row TRUE. **File the run-3 report step must write:** one `checks.tsv` in each request folder of the
  results twin (next to `table-twin.tsv`), tab separated, columns `unit, check, result, n_cells_compared`, one row per unit and
  check, collated from `scripts/1/out/<unit>/checks.tsv`. Synthetic-twin tests cover FALSE-then-TRUE and TRUE-then-FALSE.
  The captions state the test per set only as recorded (P2-2): without the run-3 check (the 0.9.2 proof) they say "0.9.2 code:
  edgeR QL on every transcriptomics set"; with every check row TRUE they say limma-voom (Quartet RNA, Schurch), edgeR QL (SEQC)
  and that the Wilcoxon cells are a supplement. Column d is described as approximating the test's model (voom review: wording is
  the owner's). Panel a's PC1 and PC2 shares are printed together below the square, outside it (P2-4).
- F-18: no WORDING-093 rows exist for the figure strings; `lipid_full` has `partial_r2_q` = 2, so the header reads "plate, 2 df".

## Open items

1. F-08: SEQC stays uncentred until the third run exports `qpcr_bias_centred` and `qpcr_rmse_centred` (ruling).
2. Pass 2 assumes the run-3 names (`_WX` runs, `checks.tsv` with `da_test_applied_equals_requested`); confirm them when the run-3 results arrive.
3. F-11: BH assertion in code waits for the third run's significance column.
4. F-17: reasons for not-computable cells are in the table twin only; they do not fit in the cells.
5. The refusal list used for the committed SVGs is local only; the third run's report provides the R2 list.
6. Real PCA scores: panel a stays a placeholder in the committed figures until the third run's R1 export; never committed for non-redistributable sets.
7. Question for the coordinator (open since the first pass): `batch_in_model` and `groups_all_features_batch` are not drawn (R3 confirms test-setting only).

## Print check (regression, on the SVG)

All four figures: 0 failures; smallest lettering 4.5 pt; thinnest line 0.5 pt; depth 659 pt (F-J) and 657 pt (F-K) of 660; tightest
text pair 0.52 pt (F-J) and 1.40 pt (F-K), within the declared check's values. No new valve was used (F-J valves 0 to 2, F-K 0 to 1).
The F-J caption wraps to 12 lines (A) and 13 (B) at 8 pt Arial, F-K to 9 and 10.
