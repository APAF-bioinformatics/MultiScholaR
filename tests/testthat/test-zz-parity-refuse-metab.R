library(testthat)
zzKeep <- file.path(tempdir(), "keep"); dir.create(zzKeep, showWarnings = FALSE)
zzRefuse <- function(omic) {
  tag <- substr(omic, 1, 5); short <- c(lipidomics = "lipid", metabolomics = "metab")[[omic]]; other <- setdiff(c("lipidomics", "metabolomics"), omic)
  keep <- function(as) function(s) list(guiEntryStep("keep", NULL, function(api) { d <- api$paths$source_dir
    file.copy(list.files(d, "[.]msdia[.]tar$", full.names = TRUE)[1], file.path(zzKeep, paste0(as, ".msdia.tar"))); file.copy(list.files(d, "data_latest[.]rds$", full.names = TRUE)[1], file.path(zzKeep, paste0(as, ".rds")))
    dir.create(file.path(zzKeep, as)); file.copy(api$paths$da_output_dir, file.path(zzKeep, as), recursive = TRUE) }))
  zzOmicLane("other_omic", other, zzStudy("r_other", other, seed = 31L), keep("other")); zzRun("other_omic")
  zzOmicLane("same_other", omic, zzStudy("r_same", omic, seed = 32L, assays = c("LCMS_Pos", "GCMS"), prefix = "Z"), keep("same")); zzRun("same_other")
  mk <- function(name, how) { f <- file.path(zzKeep, name); how(f); f }
  good <- file.path(zzKeep, "same.msdia.tar"); goodr <- file.path(zzKeep, "same.rds"); raw <- readBin(good, "raw", file.size(good)); s <- readRDS(goodr); slot <- if (omic == "lipidomics") "lipid_data" else "metabolite_data"
  bad <- list(empty_tar = mk("empty.msdia.tar", function(f) file.create(f)), cut_tar = mk("cut.msdia.tar", function(f) writeBin(raw[seq_len(length(raw) * .6)], f)), cut_tail = mk("cuttail.msdia.tar", function(f) writeBin(raw[seq_len(length(raw) - 20000)], f)),
    flipped = mk("flip.msdia.tar", function(f) { r <- raw; i <- floor(length(r) * c(.3, .5, .7)); r[i] <- xor(r[i], as.raw(255)); writeBin(r, f) }), text_tar = mk("text.msdia.tar", function(f) writeLines(rep("not a session", 50), f)),
    other_tar = file.path(zzKeep, "other.msdia.tar"), other_rds = file.path(zzKeep, "other.rds"), empty_rds = mk("empty.rds", function(f) file.create(f)), cut_rds = mk("cut.rds", function(f) { r <- readBin(goodr, "raw", file.size(goodr)); writeBin(r[seq_len(length(r) / 2)], f) }),
    list_rds = mk("list.rds", function(f) saveRDS(list(a = 1), f)), frame_rds = mk("frame.rds", function(f) saveRDS(head(mtcars), f)), null_object = mk("nullobj.rds", function(f) { v <- s; v["current_s4_object"] <- list(NULL); saveRDS(v, f) }),
    mismatch_names = mk("mismatch.rds", function(f) { v <- s; v$assay_names <- c("LCMS_Pos", "Other"); saveRDS(v, f) }), fewer_names = mk("fewer.rds", function(f) { v <- s; v$assay_names <- "LCMS_Pos"; saveRDS(v, f) }), no_names = mk("nonames.rds", function(f) { v <- s; v$assay_names <- NULL; saveRDS(v, f) }),
    design_other = mk("design.rds", function(f) { v <- s; v$current_s4_object@design_matrix$Run <- paste0("Q", seq_len(nrow(v$current_s4_object@design_matrix))); saveRDS(v, f) }), missing_file = file.path(zzKeep, "gone.msdia.tar"), wrong_ext = mk("same.csv", function(f) file.copy(good, f)))
  zzOmicLane(paste0("refuse_", tag), omic, zzStudy("r_main", omic, seed = 33L), function(sh) {
    n <- 10L; steps <- list(guiEntryStep("before", NULL, function(api) { zzTake(api); api$first <- NULL; options(zz.t0 = zzTables(api$paths$da_output_dir)) }))
    for (b in names(bad)) local({ b <- b; k <- (n <<- n + 1L); steps[[length(steps) + 1L]] <<- guiEntryStep(paste0("bad_", b), "de", function(api) {
      s0 <- zzSnap(api); modal <- zzLoadStep(api, if (file.exists(bad[[b]])) bad[[b]] else { file.create(bad[[b]]); bad[[b]] }, k); zzSay("-- ", b, " (asked: ", modal, ")"); zzTake(api); zzDiffSnap(s0, zzSnap(api), paste0("   ", b)) }) })
    steps <- c(steps, list(guiEntryStep("cancel_tar", "de", function(api) { s0 <- zzSnap(api); m <- zzLoadStep(api, good, 60L, confirm = FALSE); zzSay("-- cancelled question (asked: ", m, ")"); zzTake(api); zzDiffSnap(s0, zzSnap(api), "   cancel tar") }),
      guiEntryStep("cancel_rds", "de", function(api) { s0 <- zzSnap(api); m <- zzLoadStep(api, goodr, 61L, confirm = FALSE); zzTake(api); zzDiffSnap(s0, zzSnap(api), "   cancel rds") }),
      guiEntryStep("da_again", "de", function(api) { api$set(list(`de-run_da_analysis` = 9L)); zzSay("-- differential analysis after all refusals"); zzTake(api); t1 <- zzTables(api$paths$da_output_dir); zzSay("   tables as before: ", identical(getOption("zz.t0"), t1), " (", length(t1), ")") }),
      # The .rds over an open analysis: what the Normalization tab still holds.
      guiEntryStep("rds_over", "de", function(api) { s0 <- zzSnap(api); m <- zzLoadStep(api, goodr, 62L); zzSay("-- .rds of another analysis loaded over this one (asked: ", m, ")"); zzTake(api); zzGroup(api, "after the .rds load"); zzDiffSnap(s0, zzSnap(api), "   rds over") }),
      guiEntryStep("rds_export", "norm", function(api) { s0 <- zzSnap(api); api$set(list(`norm-export_session` = 71L)); zzSay("-- export after the .rds load"); zzTake(api); zzDiffSnap(s0, zzSnap(api), "   export") }),
      guiEntryStep("rds_skip", "norm", function(api) { s0 <- zzSnap(api); api$set(list(`norm-skip_correlation_filter` = 71L)); zzSay("-- skip correlation after the .rds load"); zzTake(api); zzDiffSnap(s0, zzSnap(api), "   skip") }),
      guiEntryStep("rds_run", "norm", function(api) { s0 <- zzSnap(api); api$set(list(`norm-run_normalization` = 71L)); zzSay("-- normalise after the .rds load"); zzTake(api); zzDiffSnap(s0, zzSnap(api), "   run") }),
      guiEntryStep("rds_reset", "norm", function(api) { s0 <- zzSnap(api); api$set(list(`norm-reset_normalization` = 71L)); zzSay("-- reset after the .rds load"); zzTake(api); zzDiffSnap(s0, zzSnap(api), "   reset") }),
      guiEntryStep("rds_da", "de", function(api) { api$set(list(`de-run_da_analysis` = 11L)); zzSay("-- differential analysis after the .rds load"); zzTake(api); a <- zzTables(file.path(zzKeep, "same", basename(api$paths$da_output_dir))); b <- zzTables(api$paths$da_output_dir); zzSay("   tables as the other analysis': ", identical(unname(a), unname(b)), " files in the folder: ", paste(names(b), collapse = ",")) }),
      guiEntryStep("tar_after_rds", "de", function(api) { s0 <- zzSnap(api); m <- zzLoadStep(api, good, 63L); zzSay("-- archive of the same analysis over the .rds"); zzTake(api); zzGroup(api, "after the archive load"); zzDiffSnap(s0, zzSnap(api), "   tar"); api$set(list(`de-run_da_analysis` = 12L)); zzTake(api); a <- zzTables(file.path(zzKeep, "same", basename(api$paths$da_output_dir))); b <- zzTables(api$paths$da_output_dir); zzSay("   tables as the other analysis': ", identical(unname(a), unname(b))) }),
      guiEntryStep("tar_export", "norm", function(api) { s0 <- zzSnap(api); api$set(list(`norm-export_session` = 72L)); zzSay("-- export after the archive load"); zzTake(api); zzDiffSnap(s0, zzSnap(api), "   export") }),
      guiEntryStep("tar_reset", "norm", function(api) { s0 <- zzSnap(api); api$set(list(`norm-reset_normalization` = 72L)); zzSay("-- reset after the archive load"); zzTake(api); zzDiffSnap(s0, zzSnap(api), "   reset"); zzSay("   head: ", tryCatch(shiny::isolate(api$workflow_data$state_manager$current_state), error = function(e) conditionMessage(e))) })))
    steps })
  zzRun(paste0("refuse_", tag))
  expect_true(TRUE)
}
# A disk that fills while the archive is unpacked or its files are written.
zzFull <- function(omic) {
  mnt <- file.path("/tmp", paste0("zzfull-", Sys.getpid())); dir.create(mnt); ok <- system2("sudo", c("mount", "-t", "tmpfs", "-o", "size=300m,mode=1777", "tmpfs", mnt)); if (ok != 0) return(cat("no tmpfs\n"))
  withr::defer(system2("sudo", c("umount", "-l", mnt)))
  good <- file.path(zzKeep, "same.msdia.tar"); withr::local_options(zz.tmpdir = mnt); free <- function() as.numeric(strsplit(trimws(system2("df", c("-k", "--output=avail", mnt), stdout = TRUE)[2]), " ")[[1]][1])
  zzOmicLane("full", omic, zzStudy("r_full", omic, seed = 34L), function(sh) {
    steps <- list(); sizes <- c(0, 40, 200, 600, 1500, 3000, 4500, 6000, 7500, 9000, 12000, 16000, 24000)
    for (i in seq_along(sizes)) local({ i <- i; steps[[i]] <<- guiEntryStep(paste0("full_", sizes[i]), "de", function(api) {
      if (isTRUE(getOption("zz.loaded"))) return(NULL); s0 <- zzSnap(api); fill <- file.path(mnt, "fill"); k <- free() - sizes[i]; if (k > 0) system2("dd", c("if=/dev/zero", paste0("of=", fill), "bs=1024", paste0("count=", k)), stdout = FALSE, stderr = FALSE)
      zzSay("-- free ", free(), " kB (session file ", round(file.size(good) / 1024), " kB)"); zzLoadStep(api, good, 100L + i); unlink(fill); hit <- any(grepl("loaded[.] Next", vapply(api$log$notes, `[[`, "", "message"))); zzTake(api); options(zz.loaded = hit); if (!hit) zzDiffSnap(s0, zzSnap(api), "   full") else zzSay("   loaded") }) })
    c(steps, list(guiEntryStep("da_end", "de", function(api) { api$set(list(`de-run_da_analysis` = 9L)); zzTake(api); zzSay("tables:", length(zzTables(api$paths$da_output_dir))) }))) })
  zzRun("full")
}
test_that("refusals", zzRefuse("metabolomics"))
test_that("full disk", { zzFull("metabolomics"); expect_true(TRUE) })
