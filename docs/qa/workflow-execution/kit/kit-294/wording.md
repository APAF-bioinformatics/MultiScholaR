# KIT-294: the normalisation tab's RUV mode labels for lipidomics and metabolomics, a DRAFT for the owner's wording pass (VAL-41)

Shown in the "RUV Parameter Tuning" radio of the lipidomics and metabolomics normalisation tab. The code holds the labels in the `ruv_iii` panel of
`omicGuiFeatureNorm` (`R/utils_omic_gui_config.R`); the tests `tests/testthat/test-omic-gui-config.R` (the norm configuration pin) pin them. The option values
(`automatic`, `manual`, `skip`) do not change. Proteomics, DIA and transcriptomics keep their labels.

| Id | Cause | Old | New (draft) |
|---|---|---|---|
| WP-KIT294-1 | VAL-458: RUV off is the pre-selected mode; Automatic measured unsafe (KIT-188), so it is no longer labelled recommended (coordinator's ruling Q1) | "Automatic (recommended)" | "Automatic" |
| WP-KIT294-2 | VAL-458: the pre-selected mode | "Skip RUV" | "Skip RUV (default)" |

Open items for the owner: (a) the exact replacement text; (b) whether Skip carries "(default)"; (c) the Skip panel's help text (generic: "Batch correction will not be applied. Consider including batch as a covariate in DE model if batch effects are present.") and VAL-457 (2)'s sentences on the cyclic-loess assumption and internal standards; (d) after a default Skip run the RUV QC tab and the "RUV-Corrected" column stay empty and say nothing about why.
