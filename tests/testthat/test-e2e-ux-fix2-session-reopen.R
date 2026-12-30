library(testthat)

# A session exported without comparisons; one is added in the same window, then the window's own export is loaded. No
# analysis can be run before the export: without a comparison the run is refused (owner decision of 29 Dec 2026).
for (lane_id in c("prot_dia", "prot_dia_limpa", "prot_tmt", "prot_lfq")) {
  .uxr_case(lane_id, character(0), if (lane_id %in% c("prot_tmt", "prot_lfq")) "KO_vs_WT" else "WT_vs_KO", "plain")
  # nothing changed: the run after the load is refused
  .uxr_case(lane_id, character(0), character(0), "plain")
}
