library(testthat)
# Facts are printed as "AUS ..."; the only expectation is that the case ran.
sums <- function(dir) { f <- list.files(dir, all.files = TRUE, no.. = TRUE); f <- f[!dir.exists(file.path(dir, f))]
  s <- tools::md5sum(file.path(dir, f)); names(s) <- f; s }
start <- function(omic, saved = TRUE) {
  lipid <- identical(omic, "lipidomics")
  payload <- if (lipid) module_ci_lipid_design_payload(layout = "combined") else module_ci_metab_design_payload(layout = "combined")
  w <- if (lipid) module_ci_lipid_design_workflow(payload) else module_ci_metab_design_workflow(payload)
  write <- if (lipid) module_ci_lipid_design_write_import_pack else module_ci_metab_design_write_import_pack
  src <- w$state_manager$.context$experiment_paths$source_dir
  config <- validateOmicGuiConfig(omicGuiConfig(omic))
  a <- write(withr::local_tempdir(.local_envir = parent.frame()), payload)
  other <- payload
  for (n in names(other$data_cln)) for (s in intersect(payload$design_matrix$Run, names(other$data_cln[[n]]))) other$data_cln[[n]][[s]] <- other$data_cln[[n]][[s]] * 7
  names(other$data_cln) <- paste0(names(other$data_cln), "new")
  b <- write(withr::local_tempdir(.local_envir = parent.frame()), other)
  list(w = w, src = src, config = config, a = a, b = b, payload = payload, other = other, session = omicsOwnerSession())
}
inside <- function(x, code) shiny::withReactiveDomain(x$session, code)
imports <- function(x, dir) inside(x, commitOmicsDesignImport(x$w, readOmicsDesignImport(dir, x$config, x$src), x$src, x$config))
head_of <- function(x) { s <- x$w$state_manager$.context$snapshot
  list(current = s$current_state, history = s$state_history, deps = s$file_dependencies, refs = s$gui_references,
    pending = x$w$state_manager$.context$pending_provenance, type = x$w$state_manager$workflow_type) }
bus <- function(x) { n <- setdiff(ls(x$w, all.names = TRUE), "state_manager"); stats::setNames(lapply(n, function(i) x$w[[i]]), n) }
differ <- function(a, b) { n <- union(names(a), names(b)); r <- n[!vapply(n, function(i) identical(a[[i]], b[[i]]), NA)]; if (length(r)) paste(r, collapse = ",") else "none" }
quiet <- function(env = parent.frame()) {
  said <- new.env(); said$x <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) { said$x <- c(said$x, paste(as.character(ui), collapse = " ")); invisible("id") },
    removeNotification = function(...) invisible(NULL), .package = "shiny", .env = env)
  said
}
for (omic in c("lipidomics", "metabolomics")) for (stage in c("bind_tables", "bind_owner", "provenance", "state", "real_store_readonly", "disk_readonly", "qc_baseline")) local({
  omic <- omic; stage <- stage
  test_that(paste("import failing at", stage, omic), {
    x <- start(omic); said <- quiet()
    imports(x, x$a)
    file.copy(list.files(x$a, full.names = TRUE), x$src, overwrite = TRUE)
    # what a loaded session leaves on the bus
    x$w$session_control_list <- c("c1", "c2"); x$w$ruv_control_list <- c("c1", "c2")
    x$w$session_norm_tab <- list(ruv_inputs = list(ruv_mode = "skip")); x$w$session_da_test <- "limma"; x$w$new_data_at <- as.POSIXct(0)
    before <- list(bus = bus(x), head = head_of(x), files = sums(x$src))
    config <- x$config; undo <- NULL
    if (stage == "provenance") config$design$record_provenance <- function(...) stop("stage failed")
    if (stage == "qc_baseline") config$design$design_import$qc_baseline <- function(...) stop("stage failed")
    if (stage == "bind_tables") { n <- 0L; keep <- setWorkflowOmicsBusTables
      testthat::local_mocked_bindings(setWorkflowOmicsBusTables = function(...) { n <<- n + 1L; if (n == 2L) stop("stage failed"); keep(...) }) }
    if (stage == "bind_owner") testthat::local_mocked_bindings(bindWorkflowOwnerTypeAtDesign = function(...) stop("stage failed"))
    if (stage == "state") { m <- x$w$state_manager
      record <- config$design$record_provenance
      config$design$record_provenance <- function(...) { record(...); testthat::local_mocked_bindings(publishDIAStateHead = function(...) stop("stage failed"),
        publishWorkflowStateHead = function(...) stop("stage failed"), .env = parent.frame(3)) } }
    store <- list.dirs(x$w$state_manager$.context$store$root %||% list.files(x$src, "^[.]dia-native-", all.files = TRUE, full.names = TRUE)[[1L]])
    if (stage == "real_store_readonly") { Sys.chmod(store, "0500"); undo <- function() Sys.chmod(store, "0700") }
    if (stage == "disk_readonly") { Sys.chmod(x$src, "0500"); undo <- function() Sys.chmod(x$src, "0700") }
    x2 <- x; x2$config <- config
    result <- tryCatch({ imports(x2, x$b); "NO ERROR" }, error = function(e) conditionMessage(e))
    if (!is.null(undo)) undo()
    after <- list(bus = bus(x), head = head_of(x), files = sums(x$src))
    message("AUS1 ", omic, " ", stage, " | result: ", substr(result, 1, 160), " | bus changed: ", differ(before$bus, after$bus),
      " | head changed: ", differ(before$head, after$head), " | inputs changed: ", differ(before$head$deps, after$head$deps),
      " | files changed: ", differ(as.list(before$files), as.list(after$files)), " | said: ", paste(said$x, collapse = " // "),
      " | leftovers: ", paste(setdiff(list.files(x$src, all.files = TRUE), c(names(before$files), ".", "..")), collapse = ","))
    readable <- tryCatch(identical(as.data.frame(getWorkflowOmicsBusTables(x$w, "data_cln")[[1L]])[[4L]], NULL), error = function(e) paste("ERROR", conditionMessage(e)))
    message("AUS1 ", omic, " ", stage, " | old tables readable: ", readable)
    # the earlier analysis goes on
    again <- tryCatch({ x$w$state_manager$getState(x$config$design$state_name); "state readable" }, error = function(e) conditionMessage(e))
    message("AUS1 ", omic, " ", stage, " | state: ", again)
    succeed()
  })
})
for (omic in c("lipidomics", "metabolomics")) local({
  omic <- omic
  test_that(paste("data import over a saved design", omic), {
    x <- start(omic); said <- quiet()
    # A: import with its source file, design saved
    srcs <- withr::local_tempdir(); f1 <- file.path(srcs, "table.csv"); writeLines("A source", f1)
    mapping <- x$payload$column_mapping
    arts <- writeOmicsImportArtifacts(x$payload$data_cln, mapping, list(source_dir = x$src), list(assay1 = f1), x$config$import$summary_file)
    imports(x, x$a)
    results <- x$payload; results$data_cln <- getWorkflowOmicsBusTables(x$w, "data_cln")
    saved <- tryCatch({ inside(x, commitOmicsDesign(x$w, c(x$payload[c("design_matrix", "contrasts_tbl", "config_list")], list(data_cln = x$payload$data_cln)), x$src, x$config)); "saved" }, error = conditionMessage)
    x$w$processing_log <- list(setup_import = list(artifacts = arts))
    copies <- function(d) { f <- list.files(file.path(d, "import_sources"), full.names = TRUE); paste(basename(f), vapply(f, function(i) readLines(i)[[1]], ""), sep = "=", collapse = ",") }
    a_files <- sums(x$src); a_deps <- x$w$state_manager$.context$snapshot$file_dependencies
    message("AUS2 ", omic, " | save of A: ", saved, " files ", paste(names(a_files), collapse = ","))
    # B: a file of the same name
    writeLines("B source, other", f1)
    b_mapping <- mapping
    arts <- writeOmicsImportArtifacts(x$other$data_cln, b_mapping, list(source_dir = x$src), list(assay1 = f1), x$config$import$summary_file)
    x$w$processing_log <- list(setup_import = list(artifacts = arts))
    message("AUS2 ", omic, " | waiting: ", length(arts$pending), " files ", paste(list.files(arts$pending %||% "none", recursive = TRUE), collapse = ","))
    b_files <- sums(x$src)
    message("AUS2 ", omic, " | after import of B, files changed: ", differ(as.list(a_files), as.list(b_files)), " | source copies: ",
      paste(list.files(file.path(x$src, "import_sources")), collapse = ","), " | content: ", readLines(list.files(file.path(x$src, "import_sources"), full.names = TRUE)[[1]]))
    # reopened in a new window
    y <- start(omic); file.copy(list.files(x$src, full.names = TRUE), y$src, recursive = TRUE)
    y$w$data_tbl <- NULL
    reopened <- tryCatch({ imports(y, y$src); "opened" }, error = conditionMessage)
    held <- tryCatch(as.data.frame(getWorkflowOmicsBusTables(y$w, "data_cln")[[1L]]), error = function(e) NULL)
    message("AUS2 ", omic, " | reopened: ", reopened, " | assays ", paste(names(getWorkflowOmicsBusTables(y$w, "data_cln")), collapse = ","),
      " | values are A's: ", isTRUE(all.equal(held[[x$payload$design_matrix$Run[1]]], as.data.frame(x$payload$data_cln[[1]])[[x$payload$design_matrix$Run[1]]])))
    y_deps <- y$w$state_manager$.context$snapshot$file_dependencies
    for (role in names(y_deps)) message("AUS2 ", omic, " | reopened A records input ", role, " = ", y_deps[[role]]$name, " same as A's own: ",
      identical(y_deps[[role]]$sha256, a_deps[[role]]$sha256))
    # the save after the import fails, then succeeds
    x$w$data_tbl <- x$other$data_cln
    bad <- x$config; bad$design$record_provenance <- function(...) stop("stage failed")
    b_results <- c(x$payload[c("design_matrix", "contrasts_tbl", "config_list")], list(data_cln = x$other$data_cln))
    r <- tryCatch({ inside(x, commitOmicsDesign(x$w, b_results, x$src, bad)); "NO ERROR" }, error = conditionMessage)
    message("AUS2 ", omic, " | failed save: ", r, " | files changed: ", differ(as.list(b_files), as.list(sums(x$src))), " | copies: ", copies(x$src), " | still waiting: ", dir.exists(arts$pending %||% "none"))
    r <- tryCatch({ inside(x, commitOmicsDesign(x$w, b_results, x$src, x$config)); "saved" }, error = conditionMessage)
    d <- x$w$state_manager$.context$snapshot$file_dependencies
    message("AUS2 ", omic, " | after the good save copies: ", copies(x$src), " | still waiting: ", dir.exists(arts$pending %||% "none"),
      " | recorded inputs: ", paste(names(d), vapply(d, function(i) paste(i$name, identical(i$sha256, hashWorkflowFile(f1))), ""), collapse = ","))
    message("AUS2 ", omic, " | good save: ", r, " | files: ", paste(names(sums(x$src)), collapse = ","), " | manifest: ", paste(readLines(file.path(x$src, "assay_manifest.txt")), collapse = ","))
    succeed()
  })
})

test_that("own folder: config.ini or contrasts that cannot be written", {
  disk <- function(size) { d <- tempfile("small-"); dir.create(d)
    if (system2("sudo", c("-n", "mount", "-t", "tmpfs", "-o", paste0("size=", size, ",mode=777"), "tmpfs", d)) != 0L) return(NULL); d }
  design <- data.frame(Run = c("s1", "s2"), group = c("a", "b"), replicates = 1L)
  config <- list(globalParameters = list(x = "1"), deAnalysisParameters = list(formula_string = "~ 0 + group + batch"))
  for (case in c("config_readonly", "folder_readonly_contrasts", "config_missing_folder_readonly", "disk_full")) {
    said <- quiet()
    dir <- if (case == "disk_full") disk("12k") else { d <- tempfile("own-"); dir.create(d); d }
    if (is.null(dir)) next
    utils::write.table(design, file.path(dir, "design_matrix.tab"), sep = "\t", row.names = FALSE, quote = FALSE)
    writeLines("groupa-groupb", file.path(dir, "contrast_strings.tab"))
    old <- c(if (case == "disk_full") paste(";", strrep("p", 4010)), "[globalParameters]", "x = 1", "[deAnalysisParameters]", "formula_string = ~ 0 + group")
    if (case != "config_missing_folder_readonly") writeLines(old, file.path(dir, "config.ini"))
    if (case == "config_readonly") Sys.chmod(file.path(dir, "config.ini"), "0444")
    if (grepl("folder_readonly", case)) Sys.chmod(dir, "0500")
    if (case == "disk_full") { con <- file(file.path(dir, "filler"), "wb"); try(suppressWarnings(for (i in 1:20) writeBin(raw(1024), con)), silent = TRUE); try(close(con), silent = TRUE)
      system2("dd", c("if=/dev/zero", paste0("of=", file.path(dir, "filler2")), "bs=1k"), stdout = FALSE, stderr = FALSE); message("AUS3 free: ", system2("df", c("-k", dir), stdout = TRUE)[[2]]) }
    r <- tryCatch(suppressWarnings(shiny::withReactiveDomain(omicsOwnerSession(), writeOmicsImportedDesignFiles(dir, file.path(dir, "design_matrix.tab"), design,
      if (grepl("contrasts", case)) NULL else data.frame(contrasts = "groupa-groupb"), configList = config))), error = function(e) paste("THROWN", conditionMessage(e)))
    ini <- file.path(dir, "config.ini")
    message("AUS3 ", case, " | returned: ", r, " | said: '", paste(said$x, collapse = " // "), "' | config.ini now: ", if (file.exists(ini)) gsub("p{20,}", "PAD", paste(readLines(ini, warn = FALSE), collapse = " / ")) else "absent",
      " | contrasts file there: ", file.exists(file.path(dir, "contrast_strings.tab")))
    Sys.chmod(dir, "0700")
    if (case == "disk_full") system2("sudo", c("-n", "umount", "-l", dir))
  }
  succeed()
})
