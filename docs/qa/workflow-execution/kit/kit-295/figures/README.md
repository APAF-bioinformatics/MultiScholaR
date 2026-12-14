# KIT-295 figure code: F-J and F-K (figure-code proof)

**0.9.2 aggregates, figure-code proof (VAL-963); not the paper's figure.** All wording in the figures is DRAFT.
Stdlib Python only; no R, no runner job. The aggregates are read from a path
(`docs/qa/kit-317/results-092` of `origin/k317-results-092`); they are not copied here.

    python3 -I build_figures.py RESULTS_DIR output
    for f in F-J-r1.9 F-J-restart F-K-r1.9 F-K-restart; do python3 -I printcheck_svg.py output/$f.svg output/$f.print-check.json; done
    KIT295_RESULTS=RESULTS_DIR python3 -I test_kit295_figures.py

## Files

| File | What it is |
|---|---|
| `kit295_reader.py` | Reads `table-twin.tsv` and `metrics.tsv`; medians over units and the across-unit interval (9.4 item 18); every value keeps file and line. |
| `kit295_canvas.py`, `kit295_fj.py`, `kit295_fk.py` | Drawing code, from the layout constants of the declared wireframes (valves 0 to 2 for F-J, 0 to 1 for F-K). Texts carry their cell as data attributes. |
| `kit295_plotlog.py` | Writes the figure's own table twin. |
| `build_figures.py` | Driver. |
| `printcheck.py` | The declared check, copied unchanged from `tickets/kit/kit-295-figure-design/`. |
| `printcheck_svg.py` | The declared check run on a written SVG alone (regression only; no valve is chosen). |
| `test_kit295_figures.py` | Self-test (7 tests). |
| `output/F-J-r1.9.svg`, `F-J-restart.svg`, `F-K-r1.9.svg`, `F-K-restart.svg` | The figures. r1.9 = seven bands as declared; restart = D2 to D4 (no Legacy rows, app option order, no hairlines, default and "not advised" tagged). |
| `output/*.plot-table.tsv` | Table twin of each figure: every plotted number with set, option, shape, measure, value, interval, n units, printed count, drawn x, source file and row, note. |
| `output/*.print-check.json` | Print check run on the SVG; `*.generator-check.json` the same measured at drawing time. |
| `output/self-test.txt`, `output/EDITS-results-092.tsv` | Self-test result; the aggregates' EDITS.tsv (travels with the twin rows it edits). |

## Restart layout (variant B): source of the option order

`R/utils_omic_gui_config.R` on `origin/staging-merge-20261214e`: rows of each table in order groups_all_features,
technical_replicates, supplied_controls, first_pass_nulls, none: classic proteomics lines 2197-2242, DIA with limpa
2253-2307, transcriptomics 2329-2365 (technical replicates "Not offered": hatched), lipids and metabolites 2380-2420. The two
batch rows are inserted before `legacy` by `omicGuiRuvTable` (lines 1636-1643), shown only with test features and a declared
batch (`mod_omic_norm_panels.R`, KIT-314 block). Legacy rows are filtered from the screen at `mod_omic_norm_panels.R:928`.
Default: `selected = "none"` (`utils_omic_gui_config.R:1630-1631`); DIA with limpa `selected = "groups_all_features"` (:2310, VAL-832).
"Not advised": first_pass_nulls note, DIA with limpa (:2271), lipids and metabolites (:2403). The tags are drawn under the
row label in F-J only; F-K rows are shared by sets of different omics, so F-K B carries no tags (deviation, see below).

## Panel a (PCA pair)

Confirmed: the aggregates hold no sample-level PCA scores, only `pca_status`, `n_common_features`, `D_w`, `D_b`, `S`.
Panel a draws the placeholder "sample scores not in the 0.9.2 aggregates". **Requirement for the third run:** export the
PCA sample scores of `none` and `groups_all_features` (sample level, not feature level; sample id, group, PC1, PC2, the variance
shares, and the retained-sample and common-feature sets) for each exemplar: p15, tmt, quartet_bal, A15, lipid_full (lowest-seed unit).

## Open questions and deviations from section 9

1. **Undeclared options** in the 0.9.2 data: `batch_in_model` and `groups_all_features_batch` (KIT-314). Not drawn. Question for the coordinator: are they offered in the shipped app (the code shows them only with test features on and a declared batch)?
2. **Transcriptomics exemplar.** Built as instructed on `quartet_bal`. The unedited `k317-r5a-trx-airway-seqc/exemplar.tsv` names `seqc` (it runs supplied controls through the ERCC rows); only the R-10 edit moved the band to `quartet_bal`. Rule 9.2 item 4 would pick the largest set running the full list.
3. **Refused cells are not in the aggregates** (the twin holds completed rows only; no refusal list in `results-092`). Panel b therefore draws filled (all units in the aggregates) or half-filled (some units) or blank; a refusal (saltire) cannot be drawn, and blank means "absent from the aggregates", which is not proof of "not planned". Needs the refusal list from the report for the real figure.
4. **Not computable cells** drawn with the slashed open circle: TMT supplied controls (S and S_df NA in the twin; FDP NA), IonStar supplied FDP (NA). **Cox supplied controls, false side: not drawn** (EDITS R-16: computed on 2 tested nulls, not a null-class FDP); its true-call share is drawn. The glyph reasons are in the plot tables, not in the figure (they do not fit the cells).
5. **Median over units with half counts**: printed counts for multi-unit sets (lipid_full, SEQC) are the median over units and can read "12.5". 
6. **Axes are data-driven** by the item 13 ladders: column c half-range 4 log2 units (TMT and others pin with `//`), column d to 1 (shared; Quartet none = 0.78), column e per row. F-K error axis (not declared): smallest of 0.5, 1, 2, 5 containing every bias and RMSE (here 2). Frame: uncentred; positives where they exist, nulls for Schurch and the lipid set; SEQC: qPCR uncentred bias and RMSE (the aggregates hold no centred bias; the wireframe said "centred").
7. **Contrast**: the primary contrast of each set is fixed by matching the twin to `metrics.tsv` (p15 H1E_E-H1E_C, ion1 E-A, tmt L1-L05, cox H-L, seqc A-B, quartet_bal D5-D6, schurch Snf2-WT, A15 D5-D6, lipid_full B-A). `G` in the c header is the number of group names in the contrasts of `calls_calls`.
8. **F-K additions**: a "not computable" entry in the key (the glyph occurs); F-K caption sentence on Cox. F-K caption and the F-J caption variant B are draft text only; the F-J caption wraps to 12 lines (A) and 13 (B) at 8 pt Arial, within 13.
9. **Variant B key**: entry 8 (hairlines) replaced by "Row tags (DRAFT): default; not advised, as the app marks them". The `c0 B` and `c2 B` design variants appear in panel b only; one square (the exemplar's design B) is plotted in c to f.
10. A banner line at the top carries the proof label; it is outside the measured artwork.

## Print check (regression, on the SVG)

All four figures: 0 failures; smallest lettering 4.5 pt; thinnest line 0.5 pt; depth 659 pt (F-J) and 657 pt (F-K) of 660; tightest text pair 0.52 pt (F-J) and 1.48 pt (F-K), the same values the declared check recorded. No new valve was used.
