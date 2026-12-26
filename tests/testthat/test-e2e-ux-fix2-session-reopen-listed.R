library(testthat)

# A session exported with a comparison; another list is saved in the same window, then the window's own export is loaded.
.uxr_case("prot_dia", "KO_vs_WT", "WT_vs_KO", "copied")
.uxr_case("prot_dia", "KO_vs_WT", c("KO_vs_WT", "WT_vs_KO"), "copied")
.uxr_case("prot_dia", "KO_vs_WT", character(0), "copied")
.uxr_case("prot_dia", "KO_vs_WT", "WT_vs_KO", "plain")
.uxr_case("prot_dia", "KO_vs_WT", "WT_vs_KO", "analysed")
.uxr_case("prot_dia", "KO_vs_WT", character(0), "analysed")
# typed on the Design page and not saved: the saved list stays in use
.uxr_case("prot_dia", "KO_vs_WT", "WT_vs_KO", "plain", save = FALSE)
