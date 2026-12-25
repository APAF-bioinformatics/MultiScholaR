# Audit probe (not for merge).
zz13Other <- function(lane_id) {
  lane <- read_e2e_manifest()[[lane_id]]
  seed <- e2e_lane_seed_path(lane); other <- paste0("zz_other_", lane$seed_file)
  x <- utils::read.delim(seed, check.names = FALSE, quote = "", colClasses = "character")
  columns <- if (identical(lane_id, "prot_dia")) c("Precursor.Quantity", "Precursor.Normalised") else grep("^LFQ.intensity", names(x), value = TRUE)
  protein <- x[[if (identical(lane_id, "prot_dia")) "Protein.Group" else "Protein.IDs"]]; run <- if (identical(lane_id, "prot_dia")) x$Run
  withr::with_seed(11, {
    level <- stats::setNames(exp(stats::rnorm(length(unique(protein)), 0, .8)), unique(protein))
    for (column in columns) {
      factor <- if (is.null(run)) (if (grepl("KO", column)) level[protein] else 1) else ifelse(grepl("KO", run), level[protein], 1)
      value <- suppressWarnings(as.numeric(x[[column]])); x[[column]] <- ifelse(is.na(value), x[[column]], format(round(value * factor * exp(stats::rnorm(length(value), 0, .1)), 1), scientific = FALSE, trim = TRUE))
    }
  })
  file <- file.path(dirname(seed), other); utils::write.table(x, file, sep = "\t", quote = FALSE, row.names = FALSE)
  cat("\n## other data:", other, "bytes", file.size(file), "of", file.size(seed), "\n")
  list(own = lane$seed_file, other = other, file = file)
}
# Other data imported over an analysis in one window: with and without a session loaded before. What the page says, what the
# steps show, and whose results the differential analysis then gives. The probe never repeats the later steps itself.
zz13 <- function(lane_id) { skip_if_no_e2e_browser(); a <- zz6(lane_id); on.exit(a$stop(), add = TRUE); files <- zz13Other(lane_id); on.exit(unlink(files$file), add = TRUE)
  top <- file.path(tempdir(), paste0("ZZ13", lane_id)); r <- file.path(top, paste0("r", 1:3)); for (x in r) dir.create(x, recursive = TRUE); E <- own <- NULL
  import <- function(d, which, tag) { a$lane$seed_file <- files[[which]]; cat("   data imported:", files[[which]], "\n"); e2e_switch_workflow_tab(d, "proteomics", "setup_import"); Sys.sleep(2); zzClear(d); zz8Watch(d); e2e_upload_lane_inputs(d, a$lane); e2e_click_process_import(d, "proteomics"); Sys.sleep(6); zz8Confirm(d, "import"); e2e_wait_for_idle(d, timeout = 240000L); Sys.sleep(5); zz8Steps(d, "proteomics", zz8Tabs)
    e2e_switch_workflow_tab(d, "proteomics", "design_matrix"); Sys.sleep(3); zzClear(d); zz8Watch(d); tryCatch(e2e_complete_prot_design_from_manifest(d, a$lane, timeout = 120000L), error = function(e) cat("   design step stopped:", conditionMessage(e), "\n")); Sys.sleep(12); zz8Confirm(d, paste(tag, "design")); Sys.sleep(5); e2e_wait_for_idle(d, timeout = 240000L); zz8Seen(d, paste(tag, "design saved")); zz8Steps(d, "proteomics", zz8Tabs) }
  da <- function(d, root, label, tag) { ok <- tryCatch({ a$da(d); TRUE }, error = function(e) { cat("   DA stopped:", conditionMessage(e), "\n"); FALSE }); cat("   DA ran,", tag, ":", ok, "\n"); zzTables(a$paths(root, label)$da_output_dir) }
  zz3Part("first", { zzHead(lane_id, " own data: analysed and exported"); a$lane$seed_file <- files$own; d <- a$start(r[1], "ZZP"); a$analyse(d, FALSE); x <- a$archives(r[1], "ZZP"); E <- file.path(top, basename(x[[length(x)]])); file.copy(x[[length(x)]], E, copy.date = TRUE); own <- da(d, r[1], "ZZP", "own data")
    zzHead(lane_id, " control, no load: the other data imported in that window"); import(d, "other", "control") }); a$stop()
  zz3Part("after a load", { zzHead(lane_id, " that archive loaded into an empty project, then the other data imported in the same window"); d <- a$start(r[2], "ZZnew"); zz5Choose(d, "proteomics", E, "typed"); a$press(d, tag = "archive"); import(d, "other", "after the load"); got <- da(d, r[2], "ZZnew", "after the load, other data"); cat("the results are those of the loaded session's data:\n"); zzSameTables(own, got, "own data against the new import after a load") }); a$stop(); expect_true(TRUE) }
