a <- commandArgs(TRUE)
if (identical(a[1], "parallel")) { # the functions the tests did not notice, three processes at a time
  quit(status = system(paste("printf '%s\\n'", paste(a[-1], collapse = " "), "| xargs -P 3 -I{} Rscript tests/testthat/zz-audit-qcprot-mut.R {}")))
}
suppressMessages(pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE))
ns <- asNamespace("MultiScholaR"); pk <- as.environment("package:MultiScholaR")
put <- function(n, f) for (e in list(ns, pk)) if (exists(n, e, inherits = FALSE)) { if (bindingIsLocked(n, e)) unlockBinding(n, e); assign(n, f, e) }
mutant <- function(file, fn, from, to) {
  text <- paste(readLines(file.path("R", file)), collapse = "\n")
  if (lengths(regmatches(text, gregexpr(from, text, fixed = TRUE))) < 1L) stop("not found: ", from)
  at <- regexpr(paste0("\n", fn, " <- function"), paste0("\n", text), fixed = TRUE)
  head <- substr(text, 1L, at - 1L); tail <- substring(text, at)
  if (!grepl(from, tail, fixed = TRUE)) stop("not found after the function's start: ", from)
  ex <- parse(text = paste0(head, sub(from, to, tail, fixed = TRUE)), keep.source = FALSE)
  hit <- Filter(\(x) is.call(x) && identical(as.character(x[[1]]), "<-") && identical(as.character(x[[2]]), fn), as.list(ex))
  eval(hit[[1]][[3]], ns)
}
P <- "mod_prot_qc.R"; R <- "registerProtQcPage"
muts <- list(
 none = NULL,
 needed_never = list(P, "protQcStepStates", 'ifelse(names(steps) %in% needed, "needed", "not_done")', '"not_done"'),
 skipped_never = list(P, "protQcStepStates", 'state[done & states %in% skipped] <- "skipped"', ''),
 now_first_gap = list(P, "protQcStepStates", 'now <- max(0L, which(done)) + 1L', 'now <- c(which(!done), length(done) + 1L)[[1L]]'),
 needed_list = list(P, "protQcNeededSteps", '"peptide_qc-imputation", ', ''),
 next_running = list(P, "protQcNextFacts", 'if (running) "running" else ', ''),
 counts_removed = list(P, "protQcCounts", 'words(had - kept))', 'words(kept))'),
 counts_before = list(P, "protQcCounts", 'before <- utils::tail(', 'before <- utils::head('),
 left_out_never = list(P, "protQcCounts", 'left_out <- if (length(before) && length(now)) setdiff(runs(before), now) else character()', 'left_out <- character()'),
 count_unit = list(P, "protQcCount", 'peptides = if (at <= length(progress@total_peptides)) progress@total_peptides[[at]]', 'peptides = progress@proteins[[at]]'),
 settings_strict = list(P, "protQcSettingsLine", 'keep <- keep & !(strict & names(step$settings) %in% c("Min Replicates per Group", "Min Groups Required"))', ''),
 protein_rule = list(P, "protQcProteinRuleText", 'n - allowed(n, cutoffs$groupwise_cutoff)', 'n - allowed(n, cutoffs$groupwise_cutoff) + 1L'),
 peptide_rule = list(P, "protQcPeptideRuleText", 'groups, as.integer(min_reps), as.integer(min_groups))', 'groups, as.integer(min_groups), as.integer(min_reps))'),
 peptide_rule_groups = list(P, "protQcPeptideRuleText", 'omicsDesignSampleRoles(design) == "sample"', 'TRUE'),
 small_group = list(P, "protQcSmallGroupText", 'left[left < 2L]', 'left[left < 1L]'),
 sample_marks = list(P, "protQcSampleTable", 'counts$n_peptides < limit', 'counts$n_peptides > limit'),
 say_never = list(P, "protQcSay", 'if (is.function(store)) store(', 'if (FALSE) store('),
 busy_never = list(P, R, 'if (is.null(running) || workflowManagedQuietStale(running$operation %||% "")) return(NULL)', 'return(NULL)'),
 undo_reason = list(P, R, '"Nothing to undo on this tab."', 'NULL'),
 said_stays = list(P, R, '!identical(setdiff(history(), step$state), setdiff(value$history, step$state))', 'FALSE'),
 used_never = list(P, R, 'values[[state]] <- pressed[[state]]', 'NULL'),
 undone_never = list(P, R, 'undone(setdiff(union(undone(), gone), now))', 'NULL'),
 bar_imputation = list(P, R, 'if (step$key == "protein_qc-rollup" && step$key %in% keys &&', 'if (FALSE && step$key %in% keys &&'),
 bar_log2 = list(P, R, 'if (step$key == "protein_qc-dpc_quant" && !all_steps', 'if (FALSE && !all_steps'),
 bar_table = list(P, R, 'if (length(table_step) && step$group == "protein_qc"', 'if (FALSE && step$group == "protein_qc"'),
 card_last = list(P, R, 'last <- identical(step$key, utils::tail(names(on_route), 1L))', 'last <- TRUE'),
 card_before = list(P, R, 'protQcSavedNames(utils::head(now, max(0L, match(step$state, now) - 1L)), all_steps))', 'character())'),
 card_small = list(P, R, 'if (!is.na(at)) protQcSmallGroupText(design(), workflow_data$filtering_progress@proteins_per_run[[at]]$Run)', 'NULL'),
 rule_evidence = list(P, R, '"different peptide sequences and at least %s different peptide forms."), a, b))', '"different peptide sequences and at least %s different peptide forms."), b, a))'),
 preview_never = list(P, R, 'if (!length(at) || at > length(progress@peptides_per_run)) return(NULL)', 'return(NULL)'),
 lists_never = list(P, R, 'if (is.null(table) || is.null(current)) next', 'next'),
 go_never = list(P, R, 'if (!length(step)) return(invisible(NULL))', 'return(invisible(NULL))'),
 next_refused = list(P, R, 'if (length(refused) && is.null(busy()))', 'if (FALSE)'),
 apply_failure = list("utils_workflow_dia_products.R", "showQcApplyFailure", 'showNotificationFn(protQcSay(errorMessage), type', 'showNotificationFn(errorMessage, type'),
 managed_allowed = list("utils_workflow_dia_products.R", "protQcManagedApplyAllowed", 'shiny::showNotification(protQcSay(message), type', 'shiny::showNotification(message, type'),
 managed_failure = list("utils_workflow_execution.R", "installWorkflowManagedStep", 'shiny::showNotification(protQcSay(message, session = session), type', 'shiny::showNotification(message, type'),
 step_status = list("mod_omic_qc.R", "omicQcStepStatus", 'Skipped: ', 'Left: ')
)
which <- if (length(a)) strsplit(a[[1]], ",")[[1]] else names(muts)
files <- if (length(a) > 1L) strsplit(a[[2]], ",")[[1]] else "test-ux-layout-qcprot.R"
cat("MUT start", format(Sys.time()), "\n")
for (m in which) {
  cat("MUT begin", m, format(Sys.time()), "\n")
  old <- NULL; ok <- TRUE
  if (!is.null(muts[[m]])) {
    n <- muts[[m]][[2]]; old <- get(n, ns)
    f <- tryCatch(do.call(mutant, muts[[m]]), error = function(e) { cat("MUT", m, "NOT MADE:", conditionMessage(e), "\n"); NULL })
    if (is.null(f)) next
    put(n, f)
  }
  for (file in files) {
    r <- as.data.frame(testthat::test_file(file.path("tests/testthat", file), reporter = "silent", stop_on_failure = FALSE))
    cat("MUT", m, "|", file, "| failed", sum(r$failed), "errors", sum(r$error), "of", sum(r$nb), "|", paste(substr(r$test[r$failed > 0 | r$error], 1, 60), collapse = " / "), "\n")
  }
  if (!is.null(old)) put(n, old)
}
