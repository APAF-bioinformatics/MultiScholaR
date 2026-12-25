test_that("audit one assay with fewer samples", {
  for (lane_id in c("lipid_canonical", "metab_lc")) audLane(lane_id, file.path(tempdir(), paste0("audshort-", lane_id)), "import", function(api, probe) { lane <- probe$lane; audDaDefaults(api, lane); audDesign(api, lane, c("1", "1", "2", "2", "3", "3"), "~ 0 + group + batch"); audSteps(api, probe)
    o <- audObject(probe); lip <- methods::is(o, "LipidomicsAssayData"); slot <- if (lip) "lipid_data" else "metabolite_data"; d <- as.data.frame(o@design_matrix); d <- d[order(match(d$group, c("WT", "KO"))), ]
    d$batch <- c("1", "1", "2", "2", "3", "3"); o@design_matrix <- d; drop <- d[[o@sample_id]][3]; x <- methods::slot(o, slot); full <- x; x[[1]] <- x[[1]][setdiff(names(x[[1]]), drop)]
    fun <- if (lip) runLipidsDA else runMetabolitesDA; tb <- data.frame(contrasts = "groupKO-groupWT", friendly_names = "KO_vs_WT", full_format = "KO_vs_WT=groupKO-groupWT")
    for (k in c("full", "short")) { methods::slot(o, slot) <- if (k == "full") full else x; said <- character()
      r <- withCallingHandlers(audTry(suppressMessages(fun(o, tb, "~ 0 + group + batch"))), warning = function(w) { said <<- c(said, conditionMessage(w)); invokeRestart("muffleWarning") })
      aud(lane_id, "| assay", k, "| warnings:", substr(paste(unique(said), collapse = " || "), 1, 600)); if (is.character(r)) { aud(lane_id, "|", k, r); next }
      aud(lane_id, "|", k, "| names:", paste(names(r), collapse = ",")); long <- r[[grep("long", names(r))[1]]]; aud(lane_id, "|", k, "| rows per assay:", paste(utils::capture.output(print(table(long$assay, is.na(long$raw_pvalue)))), collapse = " / ")); aud(lane_id, "|", k, "| not estimable:", substr(gsub("\\s+", " ", paste(utils::capture.output(utils::str(r[grep("estim|fail|error|qvalue", names(r))])), collapse = " ")), 1, 900)) } })
  testthat::succeed()
})
