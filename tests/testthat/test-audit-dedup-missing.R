library(testthat)
# Audit probe (not for merging): Duplicate Removal keeps missing values. "ADR" lines.
kit <- new.env(parent = asNamespace("MultiScholaR"))
local({
  lines <- readLines(test_path("test-prot-missing-value-counts.R"))
  exprs <- parse(text = lines)
  for (e in exprs) if (is.call(e) && identical(e[[1]], as.name("<-"))) eval(e, kit)
})
say <- function(...) message("ADR ", paste0(...))
marker <- workflowReplayRuleMarkers$duplicate_removal_missing
earlier <- stats::setNames(list(marker$earlier), marker$option)
note <- function(manager) reportDuplicateMissingNote(reportRecordFacts(buildWorkflowAnalysisRecord(manager)))
owner <- function(root) {
  manager <- newDIAStateAdapter(newWorkflowEntityStore(root, basename(root), "LFQ"), WorkflowState$new(audit_enabled = FALSE))
  manager$.context$reference_states <- TRUE
  manager$setWorkflowType("LFQ")
  p <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
  t <- p@protein_quant_table
  runs <- as.character(p@design_matrix$Run)
  key <- p@protein_id_column
  t[[key]][nrow(t) - 0:2] <- t[[key]][1:3]
  t[c(1, nrow(t)), runs[1:2]] <- NA_real_ # a duplicated protein with no value
  t[5, runs[3:4]] <- NA_real_              # a single protein with no value
  p@protein_quant_table <- t
  setDIAStepProvenance(manager, "design_builder", fixed = list(pivot = "protein x run", transform = "log2(x + 1)"))
  manager$saveState("protein_s4_initial", p, list(), "design")
  manager
}
flow <- function(manager) list2env(list(state_manager = manager, qc_params = list(protein_qc = list()), config_list = list()))
apply_step <- function(manager, method) kit$k187Quiet(withDIAStateScope(manager, function() finishDIAReferenceProteinStep(flow(manager),
  computeDIAReferenceProteinDuplicateRemoval(manager, getDIAStateReference(manager), list(aggregation_method = method)), publish = FALSE)))
replicate_step <- function(manager) kit$k187Quiet(withDIAStateScope(manager, function() completeDIAProteinAction(flow(manager),
  computeDIAReferenceProteinReplicateFilter(manager, getDIAStateReference(manager), list(grouping_variable = "group", parallel_cores = 1L),
    variant = "rows"), publish = FALSE)))
quant <- function(manager, state) manager$getState(state)@protein_quant_table
nonmissing <- function(t) sum(!is.na(as.matrix(t[vapply(t, is.numeric, NA)])))

test_that("P1 whole record replay, earlier and current rule", {
  for (method in c("max", "min", "sum", "mean")) for (old in c(TRUE, FALSE)) {
    root <- withr::local_tempdir(); m <- owner(root)
    withr::with_options(if (old) earlier else list(), apply_step(m, method)); replicate_step(m)
    r <- kit$k187Replay(m, root, withr::local_tempdir(), withr::local_tempdir())
    info <- paste(method, if (old) "earlier" else "current")
    kit$k187ExpectReplayIdentical(r)
    a <- kit$k187Marker(r$record, "duplicates_removed"); b <- kit$k187Marker(r$replayed_record, "duplicates_removed")
    mk <- function(rec) { s <- Filter(function(s) s$state == "duplicates_removed", rec$steps)[[1]]; workflowReplayRule(s, "duplicate_removal_missing") }
    say("P1 ", info, " replay states ", paste(r$replay_states, collapse = ","), " identical ", all(vapply(names(r$origin), function(s) identical(r$origin[[s]], r$replayed[[s]]), NA)),
      " rule recorded ", mk(r$record), " rule in replay ", mk(r$replayed_record), " nonfinite ", sum(is.infinite(as.matrix(r$origin$duplicates_removed@protein_quant_table[-1]))),
      " cells with a value ", nonmissing(r$origin$duplicates_removed@protein_quant_table))
    expect_identical(mk(r$record), if (old) marker$earlier else marker$current, info = info)
    expect_identical(mk(r$replayed_record), mk(r$record), info = info)
    expect_null(getOption(marker$option))
    closeDIAStateAdapter(m)
  }
})
test_that("P2 undo and run again corrects; undo only back to the step does not", {
  root <- withr::local_tempdir(); m <- owner(root); withr::defer(closeDIAStateAdapter(m))
  withr::with_options(earlier, apply_step(m, "max")); replicate_step(m)
  expect_false(is.null(note(m)))
  selectDIAStateReference(m, "duplicates_removed")
  say("P2 undone back to duplicates_removed: label '", qcUndoLabel(m), "' infinite ", sum(is.infinite(as.matrix(quant(m, "duplicates_removed")[-1]))), " note ", !is.null(note(m)))
  replicate_step(m); say("P2 replicate filter alone run again: infinite ", sum(is.infinite(as.matrix(quant(m, "protein_replicate_filtered")[-1]))), " note ", !is.null(note(m)))
  selectDIAStateReference(m, "protein_s4_initial"); expect_null(note(m))
  apply_step(m, "max"); replicate_step(m)
  expect_null(note(m)); expect_false(any(is.infinite(as.matrix(quant(m, "protein_replicate_filtered")[-1]))))
  say("P2 redone: note ", !is.null(note(m)), " infinite ", sum(is.infinite(as.matrix(quant(m, "duplicates_removed")[-1]))))
})
test_that("P3 values outside the all-missing cells are those of the old code", {
  old <- function(table, key, fn) table |> dplyr::group_by(!!rlang::sym(key)) |>
    dplyr::summarise(dplyr::across(dplyr::everything(), ~ fn(.x, na.rm = TRUE)), .groups = "drop") |> dplyr::ungroup()
  set.seed(4); n <- 600; t <- data.frame(id = sprintf("P%03d", sample(250, n, TRUE)), replicate(6, { x <- rnorm(n, 20, 3); x[runif(n) < .5] <- NA; x }))
  t$whole <- sample(c(NA, 1:50), n, TRUE); t$nan <- ifelse(runif(n) < .5, NaN, 1.5); t$empty <- NA_real_
  for (method in c("mean", "median", "max", "min", "sum")) {
    new <- resolveProteinDuplicateRows(t, "id", get(method))$table; ref <- suppressWarnings(old(t, "id", get(method)))
    back <- withr::with_options(earlier, resolveProteinDuplicateRows(t, "id", get(method))$table)
    expect_identical(back, ref, info = method)
    if (method %in% c("mean", "median")) expect_identical(new, ref, info = method)
    counts <- as.data.frame(dplyr::summarise(dplyr::group_by(t, id), dplyr::across(dplyr::everything(), ~ any(!is.na(.x)))))
    has <- as.matrix(counts[-1]); a <- as.matrix(as.data.frame(new)[-1]); b <- as.matrix(as.data.frame(ref)[-1])
    expect_identical(a[has], b[has], info = method); expect_true(all(is.na(a[!has])), info = method)
    say("P3 ", method, " cells without a value ", sum(!has), " other cells identical ", identical(a[has], b[has]), " earlier rule identical ", identical(back, ref))
  }
})
test_that("P4 a step without provenance: is the method still in the project?", {
  root <- withr::local_tempdir(); m <- owner(root); withr::defer(closeDIAStateAdapter(m))
  withr::with_options(earlier, apply_step(m, "max"))
  config <- readDIAStateMetadata(m)$config
  s <- m$.context$snapshot; e <- s$step_provenance$duplicates_removed
  s$step_provenance$duplicates_removed <- list(operation = "legacy", variant = NA_character_, parameter_names = character(), adopted = TRUE)
  for (n in grep("line", names(s), value = TRUE)) say("P4 snapshot field ", n)
  s[grep("line", names(s), value = TRUE)] <- NULL; m$.context$snapshot <- s
  step <- Filter(function(x) x$state == "duplicates_removed", buildWorkflowAnalysisRecord(m)$steps)[[1]]
  say("P4 operation ", step$operation, " config method ", config$aggregation_method, " note ", !is.null(note(m)), " infinite in table ", sum(is.infinite(as.matrix(quant(m, "duplicates_removed")[-1]))), " parameters ", paste(vapply(step$parameters, function(p) p$name, ""), collapse = ","))
  expect_identical(step$operation, "legacy")
})
test_that("P5 the card follows undo and a new run, a changed project and a closed store", {
  root <- withr::local_tempdir(); m <- owner(root)
  withr::with_options(earlier, apply_step(m, "max")); replicate_step(m)
  other <- owner(withr::local_tempdir()); apply_step(other, "mean")
  wd <- shiny::reactiveValues(state_manager = m)
  reads <- 0L; original <- buildWorkflowAnalysisRecord
  local_mocked_bindings(buildWorkflowAnalysisRecord = function(...) { reads <<- reads + 1L; original(...) }, .package = "MultiScholaR")
  shiny::testServer(mod_prot_qc_protein_dedup_server, args = list(workflow_data = wd, omic_type = "proteomics", experiment_label = "x"), {
    shown <- function() grepl("until Duplicate Removal itself is undone", paste(tryCatch(output$duplicate_missing_note$html, error = function(e) ""), collapse = ""))
    expect_true(shown()); n0 <- reads
    for (i in 1:20) { session$elapse(1000); shown() }
    say("P5 reads of the record in 20 idle seconds ", reads - n0)
    expect_identical(reads, n0)
    selectDIAStateReference(m, "protein_s4_initial"); session$elapse(1100); expect_false(shown())
    apply_step(m, "max"); session$elapse(1100); expect_false(shown())
    selectDIAStateReference(m, "protein_s4_initial"); withr::with_options(earlier, apply_step(m, "max")); session$elapse(1100)
    say("P5 undone and run again within one poll, now an earlier-rule table: shown ", shown())
    wd$state_manager <- other; session$flushReact(); expect_false(shown())
    wd$state_manager <- m; session$flushReact(); expect_true(shown())
    closeDIAStateAdapter(m); wd$state_manager <- other; session$flushReact(); wd$state_manager <- m; session$flushReact(); session$elapse(2000)
    say("P5 closed store: shown ", shown()); expect_false(shown())
    wd$state_manager <- NULL; session$flushReact(); session$elapse(2000); expect_false(shown())
  })
  closeDIAStateAdapter(other)
})
test_that("P6 a max run with nothing to correct is named too", {
  root <- withr::local_tempdir(); m <- owner(root); withr::defer(closeDIAStateAdapter(m))
  p <- m$getState("protein_s4_initial"); t <- p@protein_quant_table; q <- vapply(t, is.numeric, NA); t[q][is.na(t[q])] <- 20; p@protein_quant_table <- t
  m$saveState("protein_accession_cleaned", p, list(), "full"); withr::with_options(earlier, apply_step(m, "max"))
  say("P6 no missing value anywhere: infinite ", sum(is.infinite(as.matrix(quant(m, "duplicates_removed")[-1]))), " note ", !is.null(note(m))); succeed()
})
local({
  for (e in parse(test_path("test-ux-fix3-dedup-missing.R")))
    if (is.call(e) && (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("local")))) eval(e, globalenv())
})
test_that("P7 the instruction works on an adopted session file, and its record is valid", {
  for (old in c(TRUE, FALSE)) {
    m0 <- dedupOwner("DIA", "max", old); replicate_step(m0)
    m <- dedupAdopted(m0)
    json <- withr::local_tempfile(fileext = ".json"); kit$k187Quiet(writeWorkflowAnalysisRecord(m, json))
    rec <- jsonlite::read_json(json, simplifyVector = FALSE); v <- validateWorkflowAnalysisRecord(rec)
    step <- Filter(function(s) s$state == "duplicates_removed", rec$steps)[[1]]
    say("P7 old ", old, " operation ", step$operation, " record valid ", v$valid, " errors ", paste(v$errors, collapse = ";"), " from file: note ", !is.null(reportDuplicateMissingNote(reportRecordFacts(rec))),
      " parameters ", paste(vapply(step$parameters, function(p) paste0(p$name, "/", p$source), ""), collapse = ","))
    expect_true(v$valid); expect_identical(!is.null(reportDuplicateMissingNote(reportRecordFacts(rec))), old)
    if (!old) { reference <- as.data.frame(quant(m, "protein_replicate_filtered")); expect_equal(as.data.frame(redone), reference); next }
    presses <- 0L
    while ("duplicates_removed" %in% diaStateHistory(m)) { presses <- presses + 1L; kit$k187Quiet(withDIAStateScope(m, function() runProteinDuplicateRemovalRevertStep(flow(m)))) }
    kit$k187Quiet(withDIAStateScope(m, function() runProteinDuplicateRemovalStep(flow(m), "max"))); replicate_step(m)
    redone <- quant(m, "protein_replicate_filtered")
    say("P7 adopted, undone in ", presses, " presses and redone: infinite ", sum(is.infinite(as.matrix(redone[-1]))), " note ", !is.null(note(m)))
    expect_null(note(m)); expect_false(any(is.infinite(as.matrix(redone[-1]))))
  }
})
