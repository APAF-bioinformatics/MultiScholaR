library(testthat)
# Facts are printed as "AUW ..."; made-up data only. The same file runs on the head and on the testers' version.
auwFields <- c("organism_name", "taxon_id", "aa_seq_tbl_final", "uniprot_dat_cln", "column_mapping", "ruv_control_list",
  "da_ui_params", "enrichment_ui_params", "enrichment_organism_filter")
auwShow <- function(x) if (is.null(x)) "NULL" else if (is.data.frame(x)) paste0("table ", nrow(x), " first ", x[[1]][[1]]) else
  paste(unlist(x), collapse = "/")
auwFasta <- data.frame(database_id = paste0("P", 1:6), gene_name = paste0("FASTAGENE", 1:6))
auwNew <- list(organism_name = "Mus musculus", taxon_id = 10090, ruv_control_list = c("P1", "P2"),
  column_mapping = list(protein_col = "Protein.Ids"))

for (window in c("new", "same")) for (recorded in c("old file", "new file")) for (annotation in c(TRUE, FALSE)) local({
  tag <- paste0("AUW1 ", window, " window, ", recorded, ", annotation file ", annotation)
  test_that(tag, {
    module_ci_prot_da_with_globals(code = {
      paths <- module_ci_prot_da_paths()
      payload <- module_ci_prot_da_session_payload()
      if (recorded == "new file") payload <- c(payload, auwNew)
      module_ci_prot_da_write_session(paths$source_dir, payload)
      annotated <- file.path(paths$source_dir, "uniprot_dat_cln.RDS")
      table <- readRDS(annotated); table$gene_names[4:6] <- ""; saveRDS(table, annotated) # UniProt gave no gene for three
      if (!annotation) unlink(annotated)
      saveRDS(auwFasta, file.path(paths$source_dir, "aa_seq_tbl_final.RDS"))
      writeLines(c("P1", "P2"), file.path(paths$source_dir, "ruv_control_list.txt"))
      da_data <- shiny::reactiveValues(current_s4_object = NULL, contrasts_available = NULL, formula_from_s4 = NULL)
      workflow_data <- module_ci_prot_da_workflow(payload$current_s4_object)
      shiny::isolate({
        workflow_data$aa_seq_tbl_final <- auwFasta # as R/mod_proteomics.R reads it when the page starts
        if (window == "same") {
          for (field in names(auwNew)) workflow_data[[field]] <- auwNew[[field]]
          workflow_data$uniprot_dat_cln <- table
        }
      })
      captured <- module_ci_prot_da_shiny_mocks()
      shiny::testServer(module_ci_prot_da_load_module(da_data, workflow_data, paths), {
        session$setInputs(load_filtered_session = 1)
        session$flushReact()
        held <- shiny::isolate(shiny::reactiveValuesToList(workflow_data))
        message(tag, " | loaded: ", !is.null(da_data$current_s4_object), " | ",
          paste(vapply(auwFields, function(field) paste0(field, "=", auwShow(held[[field]])), ""), collapse = "; "))
        shown <- tryCatch(protDaDisplayAnnotations(held$uniprot_dat_cln, held), error = function(e) conditionMessage(e))
        genes <- if (is.data.frame(shown)) shown[[grep("gene", names(shown), ignore.case = TRUE)[1]]] else shown
        message(tag, " | gene names a result table would show: ", paste(genes, collapse = ","))
        message(tag, " | said: ", paste(vapply(captured$notifications, function(n) paste(c(n$message, n$ui), collapse = " "), ""), collapse = " // "))
      })
    })
    succeed()
  })
})

test_that("AUW2 the native .rds route with the fields recorded from now on", {
  for (file in c("test-ux-fix-export.R", "test-workflow-native-session.R")) if (file.exists(testthat::test_path(file)))
    for (e in parse(testthat::test_path(file))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
  withr::local_options(multischolar.dia_native_sessions = TRUE)
  load <- function(extra, label) {
    fixture <- makeDIANativeSessionFixture(withr::local_tempdir(.local_envir = parent.frame()))
    value <- c(fixture$metadata, list(r6_complete_states = fixture$manager$states, r6_state_history = fixture$manager$getHistory(),
      r6_current_state_name = fixture$manager$current_state, current_s4_object = fixture$final, correlation_filtered_s4 = fixture$final))
    value$ruv_mode <- "automatic"; value$export_timestamp <- as.POSIXct(1e9)
    value[names(extra)] <- extra
    root <- withr::local_tempdir(.local_envir = parent.frame())
    paths <- makeDIANativeGuiPaths(root)
    file <- file.path(paths$source_dir, "filtered_session_data_latest.rds")
    saveRDS(value, file)
    workflow <- new.env(parent = emptyenv()); workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    said <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) { said <<- c(said, paste(as.character(ui), collapse = " ")); invisible("n") }, .package = "shiny")
    result <- tryCatch({ utils::capture.output(r <- ingestDIANativeLegacySession(readRDS(file), workflow, makeDIANativeFixtureSession(), paths$source_dir, paths)); "opened" },
      error = function(e) paste("REFUSED", cli::ansi_strip(conditionMessage(e))))
    manager <- workflow$state_manager
    states <- if (inherits(manager, "DIAStateAdapter")) paste(unlist(manager$getHistory()), collapse = ",")
    table <- if (inherits(manager, "DIAStateAdapter")) tryCatch(withDIAStateScope(manager, function()
      digest::digest(as.data.frame(manager$getState(manager$current_state)@protein_quant_table))), error = conditionMessage)
    message("AUW2 ", label, " | ", result, " | states ", states, " | table ", table, " | organism ", auwShow(workflow$organism_name), " taxon ",
      auwShow(workflow$taxon_id), " mapping ", auwShow(workflow$column_mapping), " controls ", auwShow(workflow$ruv_control_list), " | said ", paste(said, collapse = " // "))
    if (inherits(manager, "DIAStateAdapter")) closeDIAStateAdapter(manager)
    closeDIAStateAdapter(fixture$manager)
  }
  load(list(), "old file")
  load(auwNew, "new file")
  succeed()
})

test_that("AUW3 config.ini", {
  disk <- function(size) { d <- tempfile("small-"); dir.create(d)
    if (system2("sudo", c("-n", "mount", "-t", "tmpfs", "-o", paste0("size=", size, ",mode=777"), "tmpfs", d)) != 0L) return(NULL); d }
  old <- "~ 0 + group"; new <- "~ 0 + group + batch"
  body <- function(pad, formula = old, stamp = FALSE) c(if (pad) paste(";", strrep("p", pad)), "[deAnalysisParameters]", paste("formula_string =", formula),
    if (stamp) "; formula saved: 2026-01-01T10:00:00.000+1100", "[other]", "kept = yes", "last = line")
  cases <- c("normal", "full, new formula", "full, same formula, no time recorded, at a block's end", "file read-only", "folder read-only, file writable",
    "left-over cfg.tmp", "left-over cfg.tmp read-only", "cfg.tmp is a folder", "path is a link")
  for (case in cases) {
    full <- startsWith(case, "full")
    dir <- if (full) disk("8k") else { d <- tempfile("ini-"); dir.create(d); d }
    if (is.null(dir)) { message("AUW3 ", case, " | no small disk"); next }
    ini <- file.path(dir, "config.ini")
    pad <- if (full) 4096L - sum(nchar(body(1L)) + 1L) - 5L else 0L
    writeLines(body(pad), ini)
    if (case == "path is a link") { file.rename(ini, file.path(dir, "real.ini")); file.symlink(file.path(dir, "real.ini"), ini) }
    before <- readLines(ini)
    if (full) system2("dd", c("if=/dev/zero", paste0("of=", file.path(dir, "filler")), "bs=1k"), stdout = FALSE, stderr = FALSE)
    if (case == "file read-only") Sys.chmod(ini, "0444")
    if (grepl("left-over", case)) writeLines("LEFT OVER", file.path(dir, "cfg.tmp"))
    if (grepl("cfg.tmp read-only", case)) Sys.chmod(file.path(dir, "cfg.tmp"), "0444")
    if (grepl("is a folder", case)) dir.create(file.path(dir, "cfg.tmp"))
    if (grepl("folder read-only", case)) Sys.chmod(dir, "0555")
    said <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ...) { said <<- c(said, paste(as.character(ui), collapse = " ")); invisible("n") }, .package = "shiny")
    size <- file.size(ini)
    formula <- if (grepl("same formula", case)) old else new
    result <- tryCatch(suppressWarnings(shiny::withReactiveDomain(shiny::MockShinySession$new(),
      writeOmicsDaFormulaIni(dir, list(deAnalysisParameters = list(formula_string = formula))))), error = function(e) paste("THROWN", conditionMessage(e)))
    Sys.chmod(dir, "0777")
    after <- readLines(ini, warn = FALSE)
    short <- function(x) gsub("p{20,}", "PAD", paste(x, collapse = " / "))
    message("AUW3 ", case, " | size before ", size, " after ", file.size(ini), " | returned ", result, " | same as before ", identical(before, after), " | last line kept ",
      identical(utils::tail(after, 1L), "last = line"), " | now: ", short(after), " | files ", paste(list.files(dir), collapse = ","), " | link kept ",
      nzchar(Sys.readlink(ini)), " | said '", paste(said, collapse = " // "), "'")
    if (full) system2("sudo", c("-n", "umount", "-l", dir))
  }
  succeed()
})

test_that("AUW4 what a session archive records of the later steps", {
  skip_if_not(file.exists(testthat::test_path("test-ux-fix2-session-prot.R")))
  for (file in c("test-ux-fix-export.R", "test-ux-fix-export-audit.R", "test-ux-fix2-session-prot.R"))
    for (e in parse(testthat::test_path(file))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
  uxfShiny()
  later <- list(da_ui_params = list(q_value_threshold = 0.0777, log_fold_change_cutoff = 0.888, treat_enabled = TRUE),
    enrichment_ui_params = list(up_log2fc_cutoff = 1.11, down_log2fc_cutoff = -1.11, q_value_cutoff = 0.0333, organism_selected = "10090", database_source = "gprofiler2"),
    enrichment_organism_filter = list(enabled = TRUE, filter_applied = TRUE, target_taxon_id = "10090", proteins_before = 77, proteins_after = 66, proteins_removed = 11))
  fixture <- uxpExported()
  for (name in names(later)) fixture$workflow[[name]] <- later[[name]]
  write <- function(label, bus, manager) {
    utils::capture.output(tryCatch(createWorkflowArgsFromConfig(workflow_name = "B", source_dir_path = fixture$paths$source_dir,
      final_s4_object = getDIAStateReference(manager), workflow_data = bus, omic_type = "proteomics"), error = function(e) message("AUW4 writer: ", conditionMessage(e))))
    lines <- readLines(file.path(fixture$paths$source_dir, "study_parameters.txt"), warn = FALSE)
    message("AUW4 ", label, " | DA settings stated ", any(grepl("0.0777", lines, fixed = TRUE)), " | enrichment settings stated ", any(grepl("0.0333", lines, fixed = TRUE)),
      " | organism filter stated ", any(grepl("Proteins Removed: 11", lines, fixed = TRUE)))
  }
  withDIAStateScope(fixture$manager, function() write("before the load", fixture$workflow, fixture$manager))
  reopen <- function(label) {
    all <- list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    named <- jsonlite::fromJSON(file.path(fixture$paths$source_dir, "filtered_session_latest.json"), simplifyVector = FALSE)
    current <- all[basename(all) %in% basename(unlist(named))]
    if (length(current) != 1L) current <- all[[which.max(file.mtime(all))]]
    message("AUW4 ", label, " | session files ", length(all), ", opened ", match(current, all), ", the first export's: ", identical(basename(current), basename(fixture$archive)))
    archive <- file.path(withr::local_tempdir(), basename(current)); file.copy(current, archive)
    recorded <- protNormCoreQuiet(openDIANativeSession(archive, fixture$paths$source_dir))
    message("AUW4 ", label, " | file records: ", paste(names(later), vapply(names(later), function(n) auwShow(recorded$metadata[[n]]), ""), collapse = " | "))
    closeDIAStateAdapter(recorded$manager)
    opened <- uxpOpenBus(fixture$paths, archive)
    if (!is.null(opened)) { withDIAStateScope(opened$state_manager, function() write(paste(label, "loaded in a new window"), opened, opened$state_manager)); closeDIAStateAdapter(opened$state_manager) }
  }
  uxpOpenBus <- function(paths, archive) {
    session <- new.env(parent = emptyenv()); session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- new.env(parent = emptyenv()); workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    other <- makeOther()
    tryCatch({ imported <- protNormCoreQuiet(openDIANativeSession(archive, other$source_dir))
      protNormCoreQuiet(adoptDIANativeSession(imported, workflow, session, other$source_dir, other, replace = TRUE)); workflow },
      error = function(e) { message("AUW4 load refused: ", cli::ansi_strip(conditionMessage(e))); NULL })
  }
  for (e in parse(testthat::test_path("test-workflow-native-session.R"))) if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
  makeOther <- function() makeDIANativeGuiPaths(tempfile("auw-"))
  # pressed Export again after the later steps
  again <- tryCatch({ uxaExport(fixture, fixture$norm); "exported" }, error = function(e) conditionMessage(e))
  message("AUW4 export pressed after the later steps: ", again)
  reopen("Export pressed after the later steps")
  saved <- tryCatch({ protNormCoreQuiet(withDIAStateScope(fixture$manager, function() refreshDIANativeSummaryArchive(fixture$workflow, fixture$paths$source_dir, force = TRUE))); "refreshed" },
    error = function(e) cli::ansi_strip(conditionMessage(e)))
  message("AUW4 Summary's refresh: ", saved)
  reopen("after the Summary's Save or Copy")
  succeed()
})

test_that("AUW5 limits and the significance method after a load", {
  cases <- list(
    "limits held, no method named, page on Storey from an earlier load" = list(args = list(q_value_threshold = 0.1, log_fold_change_cutoff = 0.2), filled = TRUE),
    "limits held, no method named, page on Storey by hand" = list(args = list(q_value_threshold = 0.1, log_fold_change_cutoff = 0.2), filled = FALSE),
    "limits held, Storey named, page on BH" = list(args = list(q_value_threshold = 0.1, log_fold_change_cutoff = 0.2, significance_method = "storey"), filled = FALSE, page = "bh"),
    "only the FDR threshold held" = list(args = list(q_value_threshold = 0.1), filled = TRUE),
    "nothing held, page filled by an earlier load" = list(args = NULL, filled = TRUE),
    "nothing held, page set by hand" = list(args = NULL, filled = FALSE))
  for (label in names(cases)) {
    case <- cases[[label]]
    module_ci_prot_da_with_globals(code = {
      paths <- module_ci_prot_da_paths()
      payload <- module_ci_prot_da_session_payload()
      if (length(case$args)) payload$current_s4_object@args$daAnalysisUI <- case$args
      module_ci_prot_da_write_session(paths$source_dir, payload)
      da_data <- shiny::reactiveValues(current_s4_object = NULL, contrasts_available = NULL, formula_from_s4 = NULL,
        session_filled = if (case$filled) list(da_q_val_thresh = 0.01, treat_lfc_cutoff = 1, da_significance_method = "storey"))
      workflow_data <- module_ci_prot_da_workflow(payload$current_s4_object)
      captured <- module_ci_prot_da_shiny_mocks()
      set <- list(); reset <- character()
      testthat::local_mocked_bindings(updateNumericInput = function(session, inputId, label = NULL, value = NULL, ...) set[[inputId]] <<- value,
        updateSelectInput = function(session, inputId, label = NULL, choices = NULL, selected = NULL, ...) if (!is.null(selected)) set[[inputId]] <<- selected, .package = "shiny")
      testthat::local_mocked_bindings(reset = function(id, ...) reset <<- c(reset, id), .package = "shinyjs")
      shiny::testServer(module_ci_prot_da_load_module(da_data, workflow_data, paths), {
        session$setInputs(da_q_val_thresh = 0.01, treat_lfc_cutoff = 1, da_significance_method = if (is.null(case$page)) "storey" else case$page)
        session$setInputs(load_filtered_session = 1)
        session$flushReact()
        message("AUW5 ", label, " | set: ", paste(names(set), unlist(set), sep = "=", collapse = ", "), " | put back: ", paste(reset, collapse = ","),
          " | said: ", paste(grep("FDR|method|Storey", vapply(captured$notifications, function(n) paste(c(n$message, n$ui), collapse = " "), ""), value = TRUE), collapse = " // "))
      })
    })
  }
  succeed()
})

test_that("AUW6 an .rds of the project beside a changed design", {
  for (design in c("same design file", "changed design file")) module_ci_prot_da_with_globals(code = {
    paths <- module_ci_prot_da_paths()
    payload <- module_ci_prot_da_session_payload()
    module_ci_prot_da_write_session(paths$source_dir, payload)
    table <- as.data.frame(payload$design_matrix)
    if (design == "changed design file") table$group <- rev(table$group)
    utils::write.table(table, file.path(paths$source_dir, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
    saveRDS(auwFasta, file.path(paths$source_dir, "aa_seq_tbl_final.RDS"))
    da_data <- shiny::reactiveValues(current_s4_object = NULL, contrasts_available = NULL, formula_from_s4 = NULL)
    workflow_data <- module_ci_prot_da_workflow(payload$current_s4_object)
    shiny::isolate(workflow_data$aa_seq_tbl_final <- auwFasta)
    captured <- module_ci_prot_da_shiny_mocks()
    shiny::testServer(module_ci_prot_da_load_module(da_data, workflow_data, paths), {
      session$setInputs(load_filtered_session = 1); session$flushReact()
      message("AUW6 ", design, " | loaded ", !is.null(da_data$current_s4_object), " | FASTA table ", auwShow(workflow_data$aa_seq_tbl_final), " | said: ",
        paste(vapply(captured$notifications, function(n) paste(c(n$message, n$ui), collapse = " "), ""), collapse = " // "))
    })
  })
  succeed()
})
