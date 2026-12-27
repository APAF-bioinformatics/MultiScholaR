library(testthat); source(testthat::test_path("zzp.R"), local = TRUE); .uxr_journey <- zpNone(); environment(.uxr_case) <- environment()
lanes <- c("prot_dia", "prot_lfq", "prot_tmt", "prot_dia_limpa")
for (lane_id in lanes) .uxr_case(lane_id, character(0), character(0), "copied")
