library(testthat)

# A session exported without comparisons; one is added in the same window, then the window's own export is loaded.
for (lane_id in c("prot_dia", "prot_dia_limpa", "prot_tmt", "prot_lfq")) {
  .uxr_case(lane_id, character(0), "WT_vs_KO", "copied")
  # nothing changed: the results made before the export are shown after the load
  .uxr_case(lane_id, character(0), character(0), "copied")
}
.uxr_case("prot_dia", character(0), "WT_vs_KO", "plain")
.uxr_case("prot_dia", character(0), "WT_vs_KO", "analysed")
