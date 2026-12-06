---
tags: ["ticket", "kit", "validation", "real-data", "manuscript", "supplementary-table", "release-0.9.1"]
id: "KIT-311"
title: "Reproduction context check: each public data set's counted result set beside the figures its source publication reported (descriptive supplementary table, declared before any counted number is seen)"
description: "r1.3 (2026-12-03, VAL-545: like-for-like Cox rows C-COX-02b and C-COX-03b added; r1.2 Re-check 1 repairs RC-01 to RC-09; r1.1 repaired AUDIT-KIT-311-20261203): VAL-544. After KIT-296 to KIT-299 and their audit, each public data set's counted result is shown beside the published figures declared in section 4, as context, with no test, no pass/fail and no effect on any counted result. Every row names the scored measure it reads, or reads 'not in the scored output'; the only measure added for this ticket is `truth_recall_at_precision` (VAL-545). The published figures and the way each is compared are fixed here, before the counted runs are sent. Reads scored outputs only: no new compute. Drafts go to ~/Projects/APAF/Manuscripts, never into the package repository. Not a comparison against other tools."
status: draft
priority: "P2"
dependencies: ["KIT-295", "KIT-296", "KIT-297", "KIT-298", "KIT-299"]
dependency_note: "Declaration (sections 2 to 6, nothing else) is frozen with the KIT-295 freeze through a committed snapshot (section 7), before the counted runs are sent. Execution runs only after the counted results and their audit. Reads the scored outputs of KIT-296 to KIT-299 (metrics.tsv, set-summary.tsv, da-counts.tsv, the tables rows of record.json) and nothing else; adds no run; the one scorer measure `truth_recall_at_precision` is the owner's addition (VAL-545), computed in the counted job."
time_estimate: "execution 4h; no runner core-hours"
date-created: "2026-12-03"
needs_planning: false
ticket_revision: "1.3"
plan: "PLAN-validation-20261123.md"
---

# KIT-311: Reproduction context check against the source publications

## 1. Authority and bounded item

VAL-544 (owner, 2026-12-03: "yes add it, supplementary table in the paper"); VAL-471 (frozen rules, no verdicts); VAL-47 (only the project's own results and published numbers are shown, never feature-level tables from restricted deposits); VAL-54; the AGENTS.md scope rules. Memory rules applied: drafts never on a package branch; no workbook enters the paper; the paper makes no tool comparison.

Bounded outcome: one supplementary table in the JPR manuscript in which every public data set of KIT-296 to KIT-299 has its declared rows (section 4), each row giving the published figure verbatim, our counted figure for the quantity named in the row, and a plain difference. **No test, no tolerance, no pass/fail, no ranking, no effect on any counted result, verdict or claim of KIT-295 to KIT-299.** A difference is reported as a difference. It is not a validation and not a comparison with other software.

Exit: the table exists in the Manuscripts repository with every section 4 row filled, and section 8 holds.

## 2. Why the declaration is written now

The counted numbers are not yet seen. Choosing published figures afterwards would allow picking the flattering ones. This ticket fixes now: the sources, the published figures (row ids C-xx), the scored measure set beside each (or "not in the scored output"), the variant, design, level, site and draw, the options shown, and the arithmetic of the difference. **No row may be added, dropped or re-pointed after the counted runs are sent. There is no amendment block and nothing found later enters the table.** A published figure found later may be recorded in a ledger note only.

## 3. General rules (declared)

1. **Sources.** Only public pages: article text, tables, public supplementary files and public deposit tables. A figure read by eye from a plot is never used ("figure only: not used"). Dashes and fraction glyphs in quotes are transliterated (an en dash written "-", the fractions written "1/2" and "2/3"); other characters are verbatim. The Solivais Supporting Information (Figure S2) was not readable (publisher block) and is never used.
2. **Our side: the scored files only.** A row reads a named measure of the scored output of the counted run: `metrics.tsv` (measure, assay, contrast, detail), `set-summary.tsv`, `da-counts.tsv` and the `tables` rows of `record.json`. The DA tables, matrices and `ruv.tsv` are private to the job and are never read. The only threshold after the run is the cell's own call `called_own`: **Storey q below 0.05 (`qvalue::qvalue`, any per-contrast BH fallback read from `record.json`) with |log2 fold change| at or above the recorded TREAT cut-off on proteomics, lipidomics and metabolomics; Benjamini-Hochberg FDR below 0.05 on transcriptomics** (the recorded q and log fold change cut-off are read from `record.json` at execution). A published threshold of another kind makes the threshold flag "no". **Truth names.** The truth names written in section 4 (`truth`, `share`, `fold`, `qpcr`, `ercc`, "T-ratio") are the scorer's `truth_ids` of `plan-config.tsv` at the freeze, which appear in `metrics.tsv` `detail`: Cox `k161`; IonStar `k161share` and `k161fold`; TMT `k162`; Quartet RNA `k163`; SEQC `k163qpcr` and `k163ercc`; T-L4 `k166` (the ratio reference is the positive class, the spike controls the nulls); ST002402 `k165`. The mapping is unique. A row whose measure the scored output does not hold reads **"not in the scored output"**; nothing is rerun and no substitute is chosen at execution. **One measure was added at the owner's request (VAL-545): `truth_recall_at_precision`** (detail = the precision, 0.98 and 0.95; truth id `k161`), computed in the counted job; it is read only by C-COX-02b and C-COX-03b. The scored output holds no titration order, no CV, no Pearson correlation with qPCR or with a reference, no median fold change, no complete-case count, no per-gene result.
3. **Options shown, every row:** (a) the shipped default of the route at the final head (proteomics and transcriptomics `groups_all_features`; lipidomics and metabolomics `none`, so on those omics columns 8 and 9 are the same run and are shown once, stated); (b) `none`; (c) legacy Automatic where the route offers it (DIA with limpa offers legacy covariates and correction, not Automatic; `p15` has no compared row). A refused or failed cell is shown as "refused at <step>, <class>" (or "failed at ..."), never a zero and with no difference.
4. **Unit.** The variant, design, level, site or draw is fixed per row in section 4. Sets with several units show the median over the units the row names with the count, never the best unit. The contrast is the one the row names, otherwise the primary contrast of the set's ticket.
5. **Difference.** Ours minus published, rounded to the published value's precision; for a count or share also the ratio to it. A range: ours beside both ends, no single difference. A truth row (the published side is the design, not a result): ours minus the truth, labelled "truth, not a published result"; linear folds are converted to log2 and this is stated. A qualitative statement: no difference. **Rows labelled "one operating point" or "a different measure" (C-COX-02, C-COX-03, C-QM-04) show no difference** (the two values are quantities that are not alike). C-SEQ-03 is a truth row: its column 11 is ours minus the truth, which is the bias itself. Arithmetic of ours is marked "our arithmetic".
6. **Flags.** Each row carries three flags in the order subset / contrast / threshold (yes, partly, no or n/a), as declared in section 4, and a one-line statement of the differences. Two or more "no", or a row where section 4 declares it, gives the label "different basis"; the row is still shown.
7. **Never read:** `data/benchmark/` except `data/benchmark/public/` (names, sizes, headers); no quantitative value of ours appears in this ticket.
8. **Not compared:** other tools' results. A published count is used only where it is the data producers' own analysis of the data (rows kept) and never where it ranks or compares tools. Rows C-TMT-02 and C-ION-03 were dropped for that reason (section 9).

## 4. The declared comparison, per data set

Quotes are verbatim from the article full text, checked by the audit (AUDIT-KIT-311-20261203, sections A and B), with the transliteration of rule 3.1; the Shen quotes come from the page text (no full text is available in Europe PMC). "Our arithmetic" marks values we compute.

### 4.1 PXD055981 (`p15`; KIT-160, KIT-296)

Szyrwiel L, Grossmann JL, Sinn LR, Rappsilber J, Demichev V. "Large-scale quantitative benchmark reveals accuracy limits of proteomics". bioRxiv, doi 10.64898/2025.12.03.692002, 2025-12-05; preprint, no published version on 2026-12-03. https://www.biorxiv.org/content/10.64898/2025.12.03.692002v1.full

- **C-P15-01: "no comparable published figure".** The text holds no numeric DE count, protein count or fold-change error at 15 ng (figures only; no supplementary tables, the supplement is Figures S1 to S4). The R2 values ("R^2=0.04, 15ng samples" constant background; "R^2=0.27, 15ng samples" variable background; Results, "Fragment quantities incorporate both random and systematic errors") are correlations of deviations between replicates, not a counted output, and are not set beside anything. Flags n/a. Additional rows from this preprint: never.

### 4.2 Cox 2014 `cox` (PXD000279, MaxQuant; KIT-161, KIT-296)

Cox J, Hein MY, Luber CA, Paron I, Nagaraj N, Mann M. Mol Cell Proteomics 13(9):2513-2526 (2014), doi 10.1074/mcp.M113.031591, https://pmc.ncbi.nlm.nih.gov/articles/PMC4159666/. Design: HeLa with E. coli 1:1 and 3:1, three replicates each. Ours: set `cox`, truth `truth`, contrast H minus L, `none`, shipped default and legacy Automatic; cells that refuse at 6 samples are shown as refused (rule 3.3).

| Row | Published figure (verbatim; Results, "Quantification Results for the Proteome Benchmark Set") | Ours (scored measure) | Flags |
|---|---|---|---|
| C-COX-01 | "protein groups had to be unambiguously assignable to one species; this was the case for 3453 human and 1556 E. coli proteins" (also: non-zero intensity in two of three replicates per condition) | `truth_n_nulls_tested` (human) and `truth_n_positives_tested` (E. coli), with `n_unmapped_keys` beside | partly / n/a / n/a (their filter 2 of 3 non-zero; ours the package filters and KIT-161 5.3.3's exclusions) |
| C-COX-02 | "At a precision of 0.98, 72% of the E. coli proteins were recalled." (Welch modified t test) | one operating point of our own, not the published precision: `truth_tpr` and 1 minus `truth_fdp` at `called_own` | partly / yes / no: different basis. Column 13 names both recall denominators: theirs is the E. coli proteins of their filtered set (1,556), ours the E. coli keys tested by `none` (the `truth_tpr` denominator). No difference is shown. |
| C-COX-03 | "With a precision of 95%, which is often used in similar circumstances, the vast majority (88%) of E. coli proteins were retrieved when we used the Welch modified t test." | the same operating point as C-COX-02 (one pair of values, shown once beside both rows) | partly / yes / no: different basis; denominators and "no difference" as C-COX-02 |
| C-COX-02b | Same quote as C-COX-02: "At a precision of 0.98, 72% of the E. coli proteins were recalled." (Welch modified t test). **Added at the owner's request (VAL-545) after the KIT-311 audit, before any counted result was seen; computed in the counted job.** | `truth_recall_at_precision`, detail 0.98, truth `k161`, contrast H minus L, shipped default, `none` and legacy Automatic; difference = ours minus theirs in percentage points | partly / yes / yes. Column 13: subset partly (their filtered set of 1,556 E. coli proteins against our tested E. coli keys); contrast yes; threshold yes (same precision); ranking: theirs is the Welch t test, ours the app's raw p, so the method is partly the same |
| C-COX-03b | Same quote as C-COX-03: "(88%) of E. coli proteins were retrieved" at "a precision of 95%". **Added at the owner's request (VAL-545) after the KIT-311 audit, before any counted result was seen; computed in the counted job.** | `truth_recall_at_precision`, detail 0.95, truth `k161`, same cells; difference = ours minus theirs in percentage points | as C-COX-02b |
| C-COX-04 | "...the changing (E. coli) population comprised 31% of the proteins measured in total." (Results, same section) | `truth_n_positives_tested` / (`truth_n_positives_tested` + `truth_n_nulls_tested`), our arithmetic | partly / n/a / n/a |

Not used: the numeric E. coli ratio (Fig. 3, figure only).

### 4.3 IonStar `ion1` (PXD057758 deposit of PXD003881's raw files; KIT-161, KIT-296)

Provenance (resolved by the audit): our `IonStar_Results-FragPipe.zip` is FragPipe/IonQuant output of Shen's PXD003881 raw files; the PRIDE record of PXD057758 says the IonStar results "are associated with the following dataset: PXD003881". Source publication of the data: Shen X, et al. "IonStar enables high-precision, low-missing-data proteomics quantification in large biological cohorts". PNAS 115(21):E4767-E4776 (2018), doi 10.1073/pnas.1800541115, https://pmc.ncbi.nlm.nih.gov/articles/PMC6003523/. Solivais AJ, Boekweg H, Smith LM, Noble WS, Shortreed MR, Payne SH, Keich U. "Improved Detection of Differentially Abundant Proteins through FDR-Control of Peptide-Identity-Propagation". J Proteome Res 24(9):4437-4449 (2025), doi 10.1021/acs.jproteome.5c00065, https://pmc.ncbi.nlm.nih.gov/articles/PMC12488043/ (computes on the Shen spike-in; its only row, C-ION-04, is a qualitative statement about the IonQuant quantities we import). Ours: set `ion1` only (Pip1).

| Row | Published figure (verbatim) | Ours (scored measure) | Flags |
|---|---|---|---|
| C-ION-01 | Shen, Results: "the numbers of quantifiable proteins (i.e., proteins without missing data) were 3,834 for IonStar" | **not in the scored output** (no complete-case count); `calls_tested` is not the same quantity and is not substituted | n/a |
| C-ION-02 | Shen, Results, "The lowest levels of false discovery of altered proteins by IonStar": "a cutoff threshold of ≥1.4-fold protein change and <0.05 P value was used to determine significant protein changes"; "resulting in a 0.5-4.5% FADR across the four comparisons" (the four comparisons are not named in the text; **B, C, D and E against A is our inference** from "Group A was used as the control group for intergroup ratio calculation") | for each of B minus A, C minus A, D minus A, E minus A: `truth_n_null_calls` / `truth_n_calls` at `called_own`, our arithmetic; the four values and their minimum to maximum shown beside both ends of the range | partly (IonStar's own quantification against FragPipe/IonQuant on the same raw files) / yes (inferred) / no: different basis |
| C-ION-04 | truth row, quoted as the source states it: "the log2 fold-change is equal to log2(3/1) = 1.36" (the source's arithmetic; log2 3 = 1.585, our arithmetic); "IonQuant demonstrates a systematic shift in the reported fold-change values for E. coli peptides and proteins" (no direction or size is given) | log2(3) plus `truth_bias` (truth `fold`, uncentred, positive, E minus A) = the mean observed E. coli log2 fold change, beside the truth 1.585 (fold) and 1.677 (share); the median is not in the scored output | yes / yes / n/a; truth, not a published result |

Dropped: C-ION-03 (section 9). The Solivais SI Figure S2: never.

### 4.4 MSstatsTMT spike-in `tmt` (PXD015258; KIT-162, KIT-296)

Huang T, Choi M, Tzouros M, Golling S, Pandya NJ, Banfai B, Dunkley T, Vitek O. "MSstatsTMT: statistical detection of differentially abundant proteins in experiments with isobaric labeling and multiple mixtures". Mol Cell Proteomics 19(10):1706-1723 (2020), doi 10.1074/mcp.RA120.002105, https://pmc.ncbi.nlm.nih.gov/articles/PMC8015007/. Ours: set `tmt` (50 samples), `none`, shipped default and legacy Automatic.

| Row | Published figure (verbatim; Huang) | Ours (scored measure) | Flags |
|---|---|---|---|
| C-TMT-01 | Experimental Procedures: "The final data set consisted of 5519 proteins (including 20 UPS proteins) in the MS2 data set, and 4812 proteins (including 21 UPS proteins) in the MS3 data set." Their filter: "all protein groups with multiple proteins were filtered out". | the `tables` row of `matrix_pre_ruv.tsv` in `record.json` (all proteins pre-RUV), and `truth_n_positives_tested` (UPS), contrast `L1 - L05` | partly / n/a / n/a (their processing is Proteome Discoverer to MSstatsTMT; ours is KIT-162's declared roll-up) |
| C-TMT-03 | "Pairwise comparisons": "Therefore, the true fold changes of the UPS1 proteins in these comparisons were 1.33, 1.5, 2, 5.328, 4, and 8." | truth row, per contrast: θ plus `truth_bias` (uncentred, positive) = the mean observed UPS log2 fold change, beside log2 of those linear values (converted, our arithmetic) | yes / yes / n/a; truth, not a published result |

Dropped: C-TMT-02 (section 9). Huang's TP and FP (Fig. 3, figure only): never.

### 4.5 Airway (GSE52778; KIT-168, KIT-297)

Himes BE, et al. "RNA-Seq transcriptome profiling identifies CRISPLD2 as a glucocorticoid responsive gene that modulates cytokine function in airway smooth muscle cells". PLoS One 9(6):e99625 (2014), doi 10.1371/journal.pone.0099625, https://pmc.ncbi.nlm.nih.gov/articles/PMC4057123/. Four donors, 1 uM dexamethasone or vehicle for 18 h; Cuffdiff on TopHat alignments; whether the test was paired by donor is not stated.

| Row | Published figure (verbatim) | Ours (scored measure) | Flags |
|---|---|---|---|
| C-AIR-01 | Abstract: "Based on a Benjamini-Hochberg corrected p-value <0.05, we identified 316 differentially expressed genes" (no fold-change cut-off stated) | `calls_calls` (and `calls_tested`), airway, dexamethasone minus untreated (4 against 4); the named genes (DUSP1, KLF15, PER1, TSC22D3) are **not in the scored output** | yes / yes / yes (BH below 0.05, lfc 0; the recorded cut-offs confirmed from `record.json`); their Cuffdiff against our edgeR route is stated |
| C-AIR-02 | Table 1 lists genes with Q-value below 1E-10; "16 increased and 1 (KCTD12) decreased" is our count from Table 1, not a published sentence | **not in the scored output** | n/a |

### 4.6 Quartet RNA reference materials (OMIX002254; KIT-163, KIT-164, KIT-297)

Yu Y, et al. "Quartet RNA reference materials improve the quality of transcriptomic data through ratio-based profiling". Nat Biotechnol 42(7):1118-1132 (online 2023-09-07), doi 10.1038/s41587-023-01867-9, https://pmc.ncbi.nlm.nih.gov/articles/PMC11251996/.

| Row | Published figure (verbatim) | Ours (scored measure) | Flags |
|---|---|---|---|
| C-QR-01 | "A gene was considered as a reference DEG between two sample groups if it was concordantly discovered as an upregulated or downregulated gene (P < 0.05 and fold change ≥2 or ≤0.5) in more than four of the 13 high-quality batches. The number of reference DEGs was 1,863, 1,418 and 1,755 for the D5/D6, F7/D6 and M8/D6 sample pairs, respectively" | `quartet_bal`, D5 minus D6: `calls_calls`, and `truth_tpr` (reference D5/D6; denominator the reference DEGs tested by `none`) with `truth_n_true_calls`; F7 and M8 are not shown (only the 3-against-3 pairs hold them) | partly (21 batches against 13; ours includes the batches that built the reference) / yes / no: different basis |
| C-QR-02 | "(92%, 91 of 99 DEGs across three sample pairs)" confirmed by RT-qPCR; "(R = 0.85)" | none: "no comparable counted output" | n/a |
| C-QR-03 | "Compared to intra-batch SNR values (median SNR = 20.7)"; "SNR values maintained as high as 12.3-14.8 (median SNR)"; "intra-batch RC (median RC: 0.946)"; "0.933-0.949 (median RC)" | none: SNR and RC are the paper's own metrics, not KIT-295 measures: "no comparable counted output" | n/a |

### 4.7 SEQC (`seqc`, six sites; KIT-163, KIT-297)

SEQC/MAQC-III Consortium, "A comprehensive assessment of RNA-seq accuracy, reproducibility and information content by the Sequencing Quality Control Consortium". Nat Biotechnol 32(9):903-914 (2014), doi 10.1038/nbt.2957, https://pmc.ncbi.nlm.nih.gov/articles/PMC4321899/. Ours: median over the 6 sites with the count n, samples A and B.

| Row | Published figure (verbatim; SEQC) | Ours (scored measure) | Flags |
|---|---|---|---|
| C-SEQ-01 | "The majority of genes (59%) titrated correctly" (Results, "Relative but not absolute expression measures satisfy tests") | **not in the scored output** (no titration order) | n/a |
| C-SEQ-03 | "Across platforms, we observed that with sufficiently high expression levels (log2[conc]>3), the expected ratios of 1/2, 2/3, 1 and 4 were accurately recovered using about 90 million mapped fragments" (ERCC ratios) | truth row: `truth_bias` and `truth_rmse` (truth `ercc`, positive and null, A minus B), median over the 6 sites with n; column 11 is ours minus the truth, that is the bias itself (rule 3.5); labelled a different measure (ours is bias and RMSE of the log fold change, theirs a qualitative recovery statement above a concentration cut-off) | partly / yes / n/a; truth, not a published result |

Dropped: C-SEQ-02 (Rapaport 2013 uses GSE49712, five against five, an average over methods; outside VAL-544's source-publication rule). Not shown.

### 4.8 Schurch yeast (profDGE48; KIT-163, KIT-297)

Schurch NJ, et al. "How many biological replicates are needed in an RNA-seq experiment and which differential expression tool should you use?" RNA 22(6):839-851 (2016), doi 10.1261/rna.053959.115, https://pmc.ncbi.nlm.nih.gov/articles/PMC4878611/.

| Row | Published figure (verbatim) | Ours (scored measure) | Flags |
|---|---|---|---|
| C-SCH-01 | "These gold-standard runs typically result in 60%-75% of the 7126 genes in the Ensembl v68 S. cerevisiae annotation being called as SDE" (42 WT and 44 Δsnf2 clean replicates) | `schurch_full`, Snf2 minus WT: `calls_calls` / 7126 and `calls_call_rate`; ours beside both ends of the range; `calls_tested` beside 7126 | yes / yes / yes (BH at or below 0.05 against below 0.05) |
| C-SCH-02 | Abstract: "at least six biological replicates should be used, rising to at least 12 when it is important to identify SDE genes for all fold changes." No n = 6 number is in the text (Figure 2 only). | `schurch_n6`: `truth_tpr` against the **hold-out** gold standard (`gsHoldout`), median over the 10 draws with n, shown alone | n/a: "no comparable published figure" |

Dropped: C-SCH-03 (n = 3 is not run, no ours-side quantity, the quote names tools). Additional rows from the repository or text: never.

### 4.9 Quartet metabolite reference materials, T-L4 (OMIX002260; KIT-166, KIT-298)

Zhang N, et al. "Quartet metabolite reference materials for inter-laboratory proficiency test and data integration of metabolomics profiling". Genome Biol 25:34 (2024), doi 10.1186/s13059-024-03168-z, https://pmc.ncbi.nlm.nih.gov/articles/PMC10809448/. Ours: set `tl4_a15`, design A, `none` and the shipped default (same run on metabolomics), except C-QM-04 (design B).

| Row | Published figure (verbatim) | Ours (scored measure) | Flags |
|---|---|---|---|
| C-QM-01 | "We found that only 100 out of 148 metabolites (67.6%) were detected in all 15 batches of datasets (Fig. 5a)." | **not in the scored output** (presence per batch of the input) | n/a |
| C-QM-02 | "Each sample pair (D5/D6, F7/D6, and M8/D6) had 47, 44, and 51 high-confidence metabolites in the first release"; "the union of high-confidence reference metabolites (92)". The log2 range "from -4.4 to 5.1" matches neither form of the reference KIT-166 uses and is given in a footnote only, not as a figure. | per contrast D5, F7, M8 minus D6: `truth_n_positives_tested` (matched reference entries), `truth_bias` and `truth_rmse` (truth T-ratio, positive); correlation and median absolute error are **not in the scored output** | yes / yes / n/a |
| C-QM-03 | "the Quartet signal-to-noise ratio was calculated to be 13.3 for the integrated dataset"; "range of 4.6-27.1" (per batch over all seven laboratories, not over T-L4's batches) | none: SNR is the paper's metric: "no comparable counted output" | n/a |
| C-QM-04 | "For example, the PCC of technical replicates of D5 in T-L4 was 0.999, while the PCC between D5 and D6 in the same laboratory was 0.989." | design B, `none`, detail `baseline`: `techrep_median_pearson`, labelled a different measure (our median over replicate groups `<batch>_<material>` across all materials, theirs D5 in one dataset); no difference is shown (rule 3.5); column 10: not run in design B | partly / n/a / n/a |
| C-QM-05 | Additional file 2, sheet "Table S2", row T-L4: Metabolites Coverage 148 | `calls_tested` (D5 minus D6; metabolites after the shipped filters), our arithmetic 148 minus tested = removed by the filters | yes / n/a / n/a |

### 4.10 Lipidomics ST002402 (KIT-165, KIT-299)

Lerner R, Baker D, Schwitter C, Neuhaus S, Hauptmann T, Post JM, Kramer S, Bindila L. "Four-dimensional trapped ion mobility spectrometry lipidomics for high throughput clinical profiling of human blood samples". Nat Commun 14:937 (2023), doi 10.1038/s41467-023-36520-1, https://pmc.ncbi.nlm.nih.gov/articles/PMC9941096/ (Metabolomics Workbench ST002402). Methods: "Additional n = 64 NIST plasma SRM samples, extracted over two plates, were quantified using set 2 standards to asses inter-plate assay reproducibility and compare performance of ISTDs/calibrants." The paper runs no differential test. Ours: `lipid_full`, variant N1, `none` (the shipped default, same run), median over the 5 splits with n.

| Row | Published figure (verbatim) | Ours (scored measure) | Flags |
|---|---|---|---|
| C-LIP-01 | Results (Fig. 5): "In the NIST plasma SRM, 125 species were commonly identified and quantified in both ionisation modes"; "55 lipids were uniquely identified and quantified in negative ion mode, and 191 in positive ion mode". Kept with the "different basis" flag: plasma SRM, not stated to be the 64 two-plate extracts. The 354 (serum) is dropped. | `calls_tested` per assay (`LCMS_Neg`, `LCMS_Pos`), beside 125 + 55 = 180 negative and 125 + 191 = 316 positive (our arithmetic); table rows include unannotated features | partly / n/a / n/a: different basis |
| C-LIP-02 | "Average CV values for TGs shifted from 19% and 27% per 32 extracts to 48.5% for 64 extracts." | **not in the scored output** (no CV) | n/a |
| C-LIP-03 | **No published differential or false-call figure.** "no comparable published figure" | `truth_n_false_calls` and `truth_null_call_rate` (all-null) per assay, shown alone, for `lipid_full` (N1, median over its 5 splits with n) and for each of the levels s0 to s3 (N1, median over the ten units of each level with n), declared now | n/a |

"359 out of 370" is not added (a choice made before the freeze).

## 5. Supplementary table layout (columns)

One row per declared row id, in the order of section 4; rows reading "no comparable published figure", "no comparable counted output" or "not in the scored output" are present (nothing is hidden).

| # | Column | Content |
|---|---|---|
| 1 | Row id | C-xxx-nn |
| 2 | Data set | name, accession, ticket, route |
| 3 | Source publication | short citation, DOI, URL |
| 4 | Published quantity | verbatim quote |
| 5 | Location | section, figure or table |
| 6 | Published pipeline | software, normalisation, threshold, test |
| 7 | Our scored measure | measure name, detail, assay, contrast, unit, level, variant, design |
| 8 | Ours: shipped default | value with count basis, or "refused at ..." |
| 9 | Ours: no RUV | value (same run as column 8 on lipidomics and metabolomics, stated) |
| 10 | Ours: legacy Automatic | value, or "route offers none" |
| 11 | Difference | per rule 3.5 for columns 8 to 10 |
| 12 | Subset / contrast / threshold | three flags |
| 13 | Plain statement of the differences | one sentence |
| 14 | Verification | audit date and result; "figure only: not used" where it applies |
| 15 | Run record | the scored file and hash read |

Caption (fixed): "Context only. Published figures are taken from the publications named in column 3 and are produced by the pipeline named in column 6 (truth rows give the design value). The counted results are those of this study's pipeline. Subsets, thresholds, software and normalisation differ as stated. No test was applied and no result was judged against another."

The main text may cite the table in one sentence and states no agreement or disagreement claim.

## 6. Where the drafts live

`~/Projects/APAF/Manuscripts/MultiScholaR/supplementary/reproduction-context/`, committed there, never pushed, never on a MultiScholaR branch; the user rewrites in their own voice. The package repository holds only this ticket's snapshot (section 7) and, at execution, the read record (scored file names and hashes). The table holds aggregates only (VAL-47).

## 7. Freeze, execution and cost

Freeze: the repaired text is committed as `docs/qa/workflow-execution/kit/kit-311/ticket-snapshot.md` on branch `kit-295`, with its sha256 on a line of `docs/qa/workflow-execution/kit/kit-295/ticket-snapshots.sha256` (as for KIT-160 to KIT-168), before the counted runs are sent. Sections 2 to 6 are the frozen declaration (and nothing else in this ticket); any later edit of them is a new revision recorded in the ledger and changes no row after the counted runs are sent.

Execution (after the counted results and their audit): read the scored files named in rule 3.2, fill columns 7 to 15, draft the table in the Manuscripts repository, then an Opus audit of the filled table against the frozen declaration (every declared row present, none added or re-pointed, arithmetic reproduces). **Cost: reading scored outputs and arithmetic on them. No runner job, no core-hours, no new run, no scorer measure beyond `truth_recall_at_precision` (VAL-545), no change to any counted result.**

## 8. Acceptance criteria

1. The snapshot of this ticket is committed on `kit-295` with its hash in `ticket-snapshots.sha256` before the first counted run is sent, with the audit verdict recorded.
2. Every published figure is a verbatim quote with its location, from a public page; no figure read from an image is used.
3. Every declared row appears in the final table, with a value, "not in the scored output", "no comparable counted output" or "no comparable published figure"; no row is added, removed or re-pointed after the freeze, and the table has no amendment block.
4. Columns 8 to 10 are read from the scored outputs of the counted runs; the arithmetic of column 11 reproduces from them; on lipidomics and metabolomics columns 8 and 9 are stated to be the same run.
5. No test, tolerance, ranking, verdict or tool comparison appears in the table, caption or text; no counted result, verdict or acceptance of KIT-295 to KIT-299 is changed or conditioned by it.
6. No quantitative value of ours is copied into this ticket; nothing under `data/benchmark/` other than `data/benchmark/public/` is opened.
7. The drafts are in `~/Projects/APAF/Manuscripts` and committed there; nothing from them is on a package branch.
8. The ledger gets a row naming the freeze (the methods ledger rule); a figure found later goes to a ledger note only.

## 9. Rows dropped, and why

- **C-TMT-02** (MSstatsTMT 147 TP and 11 FP): a figure from a third-party paper about another tool (msqrob2TMT, Vandenbulcke et al., Mol Cell Proteomics 24(7):101002, 2025, doi 10.1016/j.mcpro.2025.101002) whose sentence also names DEqMS; a tool comparison, excluded by VAL-544 and rule 3.8. The data's own source publication gives TP and FP in a figure only.
- **C-ION-03** (4476 against 411, 3040, 4112): four quantification tools' counts that the paper uses to rank them; they are counts inside a fold-change window with the window set to 5% estimated FDP, not significance calls, and IonQuant's figure was affected by a shift the authors corrected in their Figure S3.
- **C-SEQ-02** (Rapaport): a different data set (GSE49712, five against five), an average over methods, undefined RMSD scale; outside the source-publication rule.
- **C-SCH-03**: no ours-side quantity, n = 3 not run, the quote names tools.
- The 354 serum lipids (Lerner): a different material.
- Never added: further rows from the Szyrwiel preprint, Schurch n = 6 tables, Huang's Figure 3 counts, Solivais SI Figure S2, Lerner's "359 out of 370".

## 10. History

r1.0 (2026-12-03): first draft after VAL-544. r1.1 (2026-12-03): repairs AUDIT-KIT-311-20261203 (R311-01 to R311-17, notes R311-18 to R311-22) under the coordinator's rulings; nothing run; no quantitative value of ours read or copied. r1.3 (2026-12-03): VAL-545, rows C-COX-02b and C-COX-03b added (like-for-like recall at precision, `truth_recall_at_precision`, ours minus theirs in percentage points); C-COX-02 and C-COX-03 stay as the operating-point rows with no difference. r1.2 (2026-12-03): Re-check 1 of r1.1, RC-01 (truth names mapped to the scorer's `truth_ids`, rule 3.2), RC-02 (no difference on operating-point and different-measure rows, C-SEQ-03 is ours minus truth, both recall denominators named), RC-03 (C-ION-02 subset "partly"), RC-04 to RC-09 (different-basis rule, C-QM-04 column 10, transliteration and Shen source, neutral 359/370 wording, one frozen-scope statement, C-LIP-03 reduction).
