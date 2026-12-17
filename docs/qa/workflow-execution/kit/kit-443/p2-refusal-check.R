# KIT-443 P2 driver: every new refusal and check is shown to fire on a bad input and to pass on a good one (no package, no data).
# Part 1 calls the helpers of p2-checks.R; part 2 starts the driver itself with bad command lines (it must refuse with exit status 2
# and the word REFUSED, before any download). Exit 0 only if every case behaves as expected. Usage: Rscript p2-refusal-check.R <out_dir>
out_dir <- commandArgs(trailingOnly = TRUE)[[1L]]
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
here <- dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
source(file.path(here, "p2-checks.R"))
rows <- list()
rec <- function(case, ok, detail = "") {
    rows[[length(rows) + 1L]] <<- data.frame(case = case, expected_behaviour_seen = isTRUE(ok), detail = as.character(detail)[[1L]], stringsAsFactors = FALSE)
    cat(if (isTRUE(ok)) "PASS" else "FAIL", case, detail, "\n")
}
refuses <- function(case, expr, pattern) {
    r <- tryCatch({ force(expr); NULL }, error = function(e) e)
    rec(case, !is.null(r) && grepl(pattern, conditionMessage(r)), if (is.null(r)) "no error" else conditionMessage(r))
}
accepts <- function(case, expr) {
    r <- tryCatch({ force(expr); NULL }, error = function(e) e)
    rec(case, is.null(r), if (is.null(r)) "accepted" else conditionMessage(r))
}
fails <- function(case, res) rec(case, !isTRUE(res$ok), res$detail)
passes <- function(case, res) rec(case, isTRUE(res$ok), res$detail)

# --- flags and the real-mode lock ---
refuses("flag_unknown", p2_parse_flags(c("--is-patern", "x")), "unknown flag")
refuses("flag_without_value", p2_parse_flags("--batch"), "no value")
refuses("flag_not_a_flag", p2_parse_flags("fixture"), "unknown flag")
accepts("flags_good", p2_parse_flags(c("--mode", "fixture", "--omics", "rna", "--negative-control")))
real <- function(...) p2_real_lock(p2_parse_flags(c("--mode", "real", ...)))
refuses("real_numeric_batch", real("--batch", "numeric"), "real mode refuses --batch")
refuses("real_negative_control", real("--negative-control"), "real mode refuses --negative-control")
refuses("real_df_not_4", real("--expected-df-rna", "5"), "real mode refuses --expected-df-rna")
refuses("real_other_strain", real("--strain", "BPH2986"), "real mode refuses --strain")
refuses("real_other_type", real("--type-gc", "metabolomics-lcms"), "real mode refuses --type-gc")
accepts("real_frozen_defaults", real())
accepts("fixture_numeric_batch_allowed", p2_real_lock(p2_parse_flags(c("--batch", "numeric"))))

# --- pinned files ---
tmp <- tempfile(); writeLines("a pinned file", tmp); pin <- digest::digest(file = tmp, algo = "sha256")
refuses("pin_file_missing", p2_pinned_file("/nonexistent/file.tsv", pin, "the list"), "is missing")
refuses("pin_file_other_content", p2_pinned_file(file.path(here, "p2-checks.R"), pin, "the list"), "differs from the pin")
accepts("pin_file_matches", p2_pinned_file(tmp, pin, "the list"))

# --- design table rules ---
refuses("medium_unknown_or_mixed", p2_medium_of(c("RPMI", "Pooled sera, RPMI")), "unknown growth_media")
accepts("medium_exact", p2_medium_of(c("RPMI", "Pooled sera")))
refuses("replicate_missing", p2_replicates(c("1", NA, "3")), "missing or out-of-range")
refuses("replicate_zero", p2_replicates(c("0", "1")), "missing or out-of-range")
refuses("replicate_seven", p2_replicates(c("6", "7")), "missing or out-of-range")
refuses("replicate_fraction", p2_replicates(c("1", "2.5")), "missing or out-of-range")
accepts("replicate_good", p2_replicates(as.character(1:6)))

# --- I2: key sets and batch labels ---
fails("keys_rna_sera4_for_sera5", p2_keyset(sub("Sera_5", "Sera_4", P2_KEYS$rna), P2_KEYS$rna))
fails("keys_rna_missing_one", p2_keyset(P2_KEYS$rna[-1L], P2_KEYS$rna))
fails("keys_rna_duplicate", p2_keyset(c(P2_KEYS$rna[-1L], P2_KEYS$rna[[2L]]), P2_KEYS$rna))
fails("keys_metab_rna_set", p2_keyset(P2_KEYS$rna, P2_KEYS$metab))
passes("keys_rna_good", p2_keyset(rev(P2_KEYS$rna), P2_KEYS$rna))
passes("keys_metab_good", p2_keyset(P2_KEYS$metab, P2_KEYS$metab))
fails("batch_numeric_labels", p2_batch_labels(as.character(c(1:6, 1, 2, 3, 5, 6)), 11L))
fails("batch_day7", p2_batch_labels(c(paste0("day", 1:6), paste0("day", c(1, 2, 3, 7, 6))), 11L))
fails("batch_with_missing", p2_batch_labels(c(paste0("day", 1:6), NA, paste0("day", c(2, 3, 5, 6))), 11L))
fails("batch_wrong_count", p2_batch_labels(paste0("day", 1:6), 11L))
passes("batch_day1_day6", p2_batch_labels(paste0("day", c(1:6, 1, 2, 3, 5, 6)), 11L))

# --- I3: the manifest's differential-analysis block ---
good <- list(status = "current", model = list(formula = "~ 0 + group + batch"),
    comparisons = list(list(id = "c1", name = "Sera_vs_RPMI", expression = "groupSera-groupRPMI")))
chg <- function(...) { x <- good; a <- list(...); for (n in names(a)) x[[n]] <- a[[n]]; x }
fails("da_block_absent", p2_da_block(NULL, "~ 0 + group + batch"))
fails("da_block_stale", p2_da_block(chg(status = "stale"), "~ 0 + group + batch"))
fails("da_block_group_only_formula", p2_da_block(chg(model = list(formula = "~ 0 + group")), "~ 0 + group + batch"))
fails("da_block_two_comparisons", p2_da_block(chg(comparisons = list(good$comparisons[[1L]], good$comparisons[[1L]])), "~ 0 + group + batch"))
fails("da_block_reversed_contrast", p2_da_block(chg(comparisons = list(list(id = "c1", name = "x", expression = "groupRPMI-groupSera"))), "~ 0 + group + batch"))
passes("da_block_good", p2_da_block(good, "~ 0 + group + batch"))
passes("da_block_good_spaced_expression", p2_da_block(chg(comparisons = list(list(id = "c1", name = "x", expression = "Sera - RPMI"))), "~0+group+batch"))

# --- K443D-18: the count-table ids must join the GFF gene table ---
fails("gene_join_none", p2_gene_join(rep(NA_character_, 5)))
fails("gene_join_empty", p2_gene_join(character()))
fails("gene_join_below_floor", p2_gene_join(c("one_to_one", NA, NA, NA)))
passes("gene_join_some", p2_gene_join(c("one_to_one", NA, "no_hit")))
passes("gene_join_all", p2_gene_join(rep("one_to_one", 4)))

# --- the driver itself refuses bad command lines before any download ---
driver <- file.path(here, "p2-driver.R")
run_driver <- function(...) {
    out <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"), c(shQuote(driver), shQuote(file.path(tempdir(), "refused")), ...), stdout = TRUE, stderr = TRUE))
    list(status = attr(out, "status") %||% 0L, text = paste(out, collapse = " | "))
}
cases <- list(
    driver_unknown_flag = list(c("--is-patern", "x"), "unknown flag"),
    driver_real_numeric_batch = list(c("--mode", "real", "--batch", "numeric"), "real mode refuses --batch"),
    driver_real_negative_control = list(c("--mode", "real", "--negative-control"), "real mode refuses --negative-control"),
    driver_real_df_5 = list(c("--mode", "real", "--expected-df-rna", "5"), "real mode refuses --expected-df-rna"),
    driver_real_without_the_list = list(c("--mode", "real", "--is-list", "/nonexistent/p2-internal-standards.tsv"), "internal-standard list.*is missing"),
    driver_real_list_of_other_content = list(c("--mode", "real", "--is-list", file.path(here, "p2-checks.R")), "internal-standard list.*differs from the pin"),
    driver_real_design_of_other_content = list(c("--mode", "real", "--design-table", file.path(here, "p2-checks.R")), "design table.*differs from the pin"))
for (case in names(cases)) {
    r <- run_driver(cases[[case]][[1L]])
    rec(case, identical(as.integer(r$status), 2L) && grepl("REFUSED", r$text) && grepl(cases[[case]][[2L]], r$text), sprintf("exit %s; %s", r$status, substr(r$text, 1, 200)))
}
all <- do.call(rbind, rows)
utils::write.table(all, file.path(out_dir, "refusals.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
cat(sprintf("RESULT %s: %d of %d cases behave as expected\n", if (all(all$expected_behaviour_seen)) "PASS" else "FAIL", sum(all$expected_behaviour_seen), nrow(all)))
quit(status = if (all(all$expected_behaviour_seen)) 0L else 1L)
