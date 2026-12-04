# KIT-312 section 6 probe, lifecycle test (AGENTS.md: the instrument must observe the intended work through
# completion and through failure, not only startup). Synthetic fixture, no network, no data. Run from the package root
# after the package under test is installed.
# Usage: Rscript lifecycle.R <out dir>
source("docs/qa/workflow-execution/kit/kit-312/probe/probe-lib.R")
suppressPackageStartupMessages(library(MultiScholaR))
out <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
work <- file.path(tempdir(), "probe-lifecycle")
dir.create(work, recursive = TRUE, showWarnings = FALSE)

# 23 identifiers: 1-13 present with low non-constant counts (two spelled in lower case in the list), 14-16 present and
# all-zero, 17-18 present and constant (30 in every lane), 19-23 absent from the table.
listed <- sprintf("ERCC-%05d", 1:23)
listed[1:2] <- tolower(listed[1:2])

fixtureSite <- function(site, seed, fractional = FALSE, controls = TRUE) {
    dir <- file.path(work, "fixtures", site)
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    groups <- c("A", "B", "C", "D")
    runs <- do.call(rbind, lapply(groups, function(g) data.frame(
        sample = c(sprintf("%s_1_L1_FC", g), sprintf("%s_1_L2_FC", g), sprintf("%s_2_L1_FC", g), sprintf("%s_2_L2_FC", g)),
        group = g, tech_rep_group = paste(site, g, c(1, 1, 2, 2), sep = "_"), stringsAsFactors = FALSE)))
    set.seed(seed)
    n_bg <- 400L
    bg <- matrix(stats::rpois(n_bg * nrow(runs), 200), n_bg, nrow(runs))
    if (fractional) bg[1L, 1L] <- bg[1L, 1L] + 0.3
    ids <- sprintf("G%04d", seq_len(n_bg))
    if (controls) {
        pattern <- c(0, 1, 0, 2, 1, 0, 3, 1, 0, 2, 1, 0, 1, 2, 0, 1)        # eight pair sums that add to 15, not divisible by 8: never constant
        low <- t(vapply(1:13, function(i) rep_len(c(pattern[-seq_len(i %% 16)], pattern[seq_len(i %% 16)]), 16L), numeric(16L)))
        zero <- matrix(0, 3L, 16L)
        constant <- matrix(30, 2L, 16L)
        bg <- rbind(bg, low, zero, constant)
        ids <- c(ids, sprintf("ERCC-%05d", 1:18))
    }
    colnames(bg) <- runs$sample
    table <- cbind(data.frame(GeneID = ids, GeneName = ids, stringsAsFactors = FALSE), as.data.frame(bg, check.names = FALSE))
    counts_path <- file.path(dir, "counts.tsv")
    design_path <- file.path(dir, "design.tsv")
    utils::write.table(table, counts_path, sep = "\t", quote = FALSE, row.names = FALSE)
    utils::write.table(runs, design_path, sep = "\t", quote = FALSE, row.names = FALSE)
    list(counts = counts_path, design = design_path)
}

checks <- data.frame(check = character(), ok = logical(), detail = character(), stringsAsFactors = FALSE, quote = "")
chk <- function(name, ok, detail = "") {
    ok <- isTRUE(ok)
    checks[nrow(checks) + 1L, ] <<- list(name, ok, as.character(detail))
    cat(if (ok) "ok  " else "FAIL", name, detail, "\n")
}

# ---- run A: completion at two sites -----------------------------------------------------------------------------
sitesA <- list(S1 = fixtureSite("S1", 3121L), S2 = fixtureSite("S2", 3122L))
sumA <- probeRun(sitesA, listed, file.path(out, "completion"), file.path(work, "run-a"))
resA <- utils::read.delim(file.path(out, "completion", "site-results.tsv"), stringsAsFactors = FALSE, quote = "")
progA <- utils::read.delim(file.path(out, "completion", "progress.tsv"), stringsAsFactors = FALSE, quote = "")
chk("A rows written for both sites", identical(resA$site, c("S1", "S2")))
chk("A both completed", all(resA$status == "completed"), paste(resA$status, collapse = ","))
chk("A present 18", all(resA$present == 18L))
chk("A constant 5 and all-zero 3", all(resA$constant == 5L) && all(resA$all_zero == 3L))
chk("A predicted reach 13", all(resA$predicted_reach == 13L))
chk("A unprotected filter keeps none of the listed", all(resA$base_kept == 0L))
chk("A protected filter keeps 13", all(resA$kept_protected == 13L))
chk("A kept by exemption 13", all(resA$kept_by_exemption == 13L))
chk("A observed ruv_control_count 13", all(resA$ruv_control_count == 13L) && all(resA$ruv_grid_count == 13L),
    paste(resA$ruv_control_count, collapse = ","))
chk("A unmatched at RUV 10 (5 absent, 5 removed by the variance rule)", all(resA$unmatched_at_ruv == 10L))
chk("A verdict met", all(resA$verdict == "met"))
stage_order <- c("import_facts", "import", "filter_base", "filter_protected", "ruv", "record")
for (s in c("S1", "S2")) {
    done <- progA$stage[progA$site == s & progA$status == "done"]
    chk(paste("A progress shows every stage done through the record:", s), identical(done, stage_order), paste(done, collapse = ">"))
}
chk("A probe-complete written after both sites", file.exists(file.path(out, "completion", "probe-complete.txt")) &&
    sumA$attempted == 2L && sumA$completed == 2L && sumA$failed == 0L && sumA$met == 2L)
chk("A exit status 0", identical(probeExitStatus(sumA), 0L))

# ---- run B: forced failures ----------------------------------------------------------------------------------------
sitesB <- list(G = fixtureSite("G", 3123L), F1 = fixtureSite("F1", 3124L, fractional = TRUE), F2 = fixtureSite("F2", 3125L, controls = FALSE))
sumB <- probeRun(sitesB, listed, file.path(out, "failure"), file.path(work, "run-b"))
resB <- utils::read.delim(file.path(out, "failure", "site-results.tsv"), stringsAsFactors = FALSE, quote = "")
progB <- utils::read.delim(file.path(out, "failure", "progress.tsv"), stringsAsFactors = FALSE, quote = "")
g <- resB[resB$site == "G", ]; f1 <- resB[resB$site == "F1", ]; f2 <- resB[resB$site == "F2", ]
chk("B a failed site does not stop the others: all three rows written", identical(resB$site, c("G", "F1", "F2")))
chk("B good site completes after no failure before it, and values as in A", g$status == "completed" && g$ruv_control_count == 13L && g$verdict == "met")
chk("B fractional count: failed at the import stage with a class", f1$status == "failed" && f1$failed_stage == "import" && nzchar(f1$error_class),
    paste(f1$failed_stage, f1$error_class))
chk("B fractional count: independent counts kept, nothing observed", f1$present == 18L && f1$predicted_reach == 13L && is.na(f1$ruv_control_count) && f1$verdict == "not_observed")
chk("B no listed feature in the site: failed at the RUV stage", f2$status == "failed" && f2$failed_stage == "ruv" && nzchar(f2$error_class),
    paste(f2$failed_stage, f2$error_class))
chk("B no listed feature: present 0, predicted 0, nothing observed", f2$present == 0L && f2$predicted_reach == 0L && is.na(f2$ruv_control_count) && f2$verdict == "not_observed")
chk("B progress records both failures at their stage", any(progB$site == "F1" & progB$stage == "import" & progB$status == "failed") &&
    any(progB$site == "F2" & progB$stage == "ruv" & progB$status == "failed"))
chk("B probe-complete written with the failure counts", file.exists(file.path(out, "failure", "probe-complete.txt")) &&
    sumB$attempted == 3L && sumB$completed == 1L && sumB$failed == 2L)
chk("B exit status 1", identical(probeExitStatus(sumB), 1L))
chk("B an unattempted site also exits 1", identical(probeExitStatus(list(failed = 0L, attempted = 5L, expected = 6L)), 1L))

# ---- the verdict rule -----------------------------------------------------------------------------------------------
chk("verdict met when equal", identical(probeVerdict("completed", 13L, 13L), "met"))
chk("verdict differs when a valid count differs", identical(probeVerdict("completed", 13L, 12L), "differs"))
chk("verdict not observed on failure", identical(probeVerdict("failed", 13L, NA_integer_), "not_observed"))

# ---- the data path's frozen helpers, without the network ------------------------------------------------------------
FROZEN_COMMIT <- "1e223c96b0a29f632454d5d6ed1febdd68cbc20c"
frozen <- tryCatch(probeReadFrozen(FROZEN_COMMIT, file.path(work, "frozen-k295"), file.path(out, "frozen-files.tsv")), error = function(e) e)
chk("frozen files read from the pinned commit", !inherits(frozen, "error"), if (inherits(frozen, "error")) conditionMessage(frozen) else "")
if (!inherits(frozen, "error")) {
    sourced <- tryCatch({ source(file.path(frozen, "kit-295", "k295-lib.R")); source(file.path(frozen, "kit-295", "plan-writer.R")); TRUE }, error = function(e) conditionMessage(e))
    chk("frozen library and ExFold helper source", isTRUE(sourced), if (isTRUE(sourced)) "" else sourced)
    inputs <- utils::read.delim(file.path(frozen, "kit-163", "inputs.tsv"), colClasses = "character", na.strings = character(), quote = "")
    chk("frozen inputs table names the seqc tarball role", "seqc_tarball" %in% inputs$role)
    if (isTRUE(sourced)) {
        # a four-row table in the ExFold layout: two rows of equal mix concentrations are the ratio-1 subgroup
        exfold <- data.frame(`ERCC ID` = c("ERCC-00002", "ERCC-00003", "ERCC-00004", "ERCC-00009"),
            `concentration in Mix 1 (attomoles/ul)` = c(10, 20, 30, 40), `concentration in Mix 2 (attomoles/ul)` = c(10, 5, 30, 10), check.names = FALSE)
        tr <- k295ErccTruth(exfold, "A-B")[["A-B"]]
        chk("ERCC truth: ratio-1 subgroup read from the table layout", identical(tr$key[tr$class == "null"], c("ERCC-00002", "ERCC-00004")), paste(tr$key[tr$class == "null"], collapse = ","))
    }
}

probeWrite(checks, file.path(out, "lifecycle-checks.tsv"))
writeLines(c(probeNow(), sprintf("checks %d, failed %d", nrow(checks), sum(!checks$ok))), file.path(out, "lifecycle-done.txt"))
if (any(!checks$ok)) quit(status = 1L)
