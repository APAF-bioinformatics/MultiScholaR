# Proofs for the stored steps (B2), run on a runner from the package root: `Rscript proof.R <base commit> <tester commit>`
# (a third argument `sessions` runs the session workers only).
# Each worker runs in its own process on one source tree (`load_all`): result hashes and per-press time and head size on
# the base and on this tree; a session of this tree opened, continued and saved by the testers' version, then opened here.
args <- commandArgs(trailingOnly = TRUE)
self <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)))
out <- file.path("docs/qa/workflow-execution/kit/stored-line/out")

if (!identical(args[[1L]], "worker")) {
    base <- args[[1L]]
    tester <- args[[2L]]
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    out <- normalizePath(out)
    extract <- function(commit) {
        directory <- tempfile("tree-")
        dir.create(directory)
        archive <- tempfile(fileext = ".tar")
        stopifnot(system2("git", c("archive", "--output", archive, commit)) == 0L)
        utils::untar(archive, exdir = directory)
        directory
    }
    trees <- list(head = normalizePath("."), base = extract(base), tester = extract(tester))
    worker <- function(mode, tree) {
        status <- system2("Rscript", c("--vanilla", shQuote(self), "worker", mode, shQuote(trees[[tree]]), shQuote(out), tree))
        cat(sprintf("WORKER %s on %s: exit %d\n", mode, tree, status))
        status
    }
    sessions <- c(worker("export", "head"), worker("older", "tester"), worker("reopen", "head"))
    if (identical(args[3L], "sessions")) quit(status = if (all(sessions == 0L)) 0L else 1L)
    status <- c(sessions, worker("hashes", "base"), worker("hashes", "head"), worker("measure", "base"),
        worker("measure", "head"))
    one <- function(tree) utils::read.delim(file.path(out, paste0("hashes-", tree, ".tsv")))
    both <- merge(one("base"), one("head"), by = c("omic", "state", "table"), all = TRUE, suffixes = c("_base", "_head"))
    both$same <- !is.na(both$hash_base) & !is.na(both$hash_head) & both$hash_base == both$hash_head
    utils::write.table(both, file.path(out, "hashes-compare.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    cat(sprintf("TABLES compared: %d, different: %d\n", nrow(both), sum(!both$same)))
    quit(status = if (all(status == 0L) && all(both$same) && nrow(both) > 0L) 0L else 1L)
}

mode <- args[[2L]]
tree <- args[[3L]]
out <- args[[4L]]
name <- args[[5L]]
setwd(tree)
pkgload::load_all(".", export_all = TRUE, helpers = TRUE, quiet = TRUE)
library(testthat)
Sys.setenv(NOT_CRAN = "true")
quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}
borrow <- function(file, env) for (e in parse(file.path("tests/testthat", file))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, env)
}
tsv <- function(rows, file) utils::write.table(do.call(rbind, rows), file.path(out, file), sep = "\t", quote = FALSE,
    row.names = FALSE)
scope <- new.env()

omicOwner <- function(omic, object = NULL) {
    root <- tempfile(paste0("proof-", omic, "-"))
    dir.create(root)
    if (identical(omic, "lipidomics")) {
        if (is.null(object)) lipidDeclarationsOwner(root) else lipidDeclarationsOwner(root, object = object)
    } else if (identical(omic, "metabolomics")) {
        metabDeclarationsOwner(root)
    } else trxDeclarationsOwner(root, module_ci_trx_corpus())
}

if (identical(mode, "hashes")) {
    # Every state's assay tables and design, and the differential result tables, after the whole journey.
    journeys <- list(lipidomics = lipidDeclarationsJourney, metabolomics = metabDeclarationsJourney,
        transcriptomics = trxDeclarationsJourney)
    rows <- list()
    for (omic in names(journeys)) {
        set.seed(1L)
        fixture <- omicOwner(omic)
        result <- quiet(journeys[[omic]](fixture))
        owner <- fixture$owner
        hash <- function(value) digest::digest(value, algo = "sha256")
        add <- function(state, table, value) rows[[length(rows) + 1L]] <<- data.frame(omic = omic, state = state,
            table = table, hash = hash(value))
        for (state in setdiff(as.character(unlist(owner$getHistory())), "initial")) {
            object <- quiet(withWorkflowStateScope(owner, function() owner$getState(state)))
            for (slot in intersect(methods::slotNames(object), c("lipid_data", "metabolite_data", "count_data",
                "design_matrix"))) add(state, slot, methods::slot(object, slot))
        }
        da <- result$da$results
        for (table in names(da)) if (is.data.frame(da[[table]])) add("differential", table, as.data.frame(da[[table]]))
        if (is.null(da) || !any(vapply(da, is.data.frame, logical(1)))) stop("no differential table for ", omic)
    }
    tsv(rows, paste0("hashes-", name, ".tsv"))
}

if (identical(mode, "measure")) {
    # 24 samples, two assays of 1000 lipids: each press timed, the head's size after it.
    design <- lipidDeclarationsDesign()
    object <- lipidDeclarationsObject()
    object@lipid_data <- list(LCMS_Pos = lipidDeclarationsAssay(31L, "pos", design, 1000L),
        LCMS_Neg = lipidDeclarationsAssay(32L, "neg", design, 1000L))
    fixture <- omicOwner("lipidomics", object)
    owner <- fixture$owner
    config <- fixture$workflow$config_list
    rows <- list()
    press <- function(action, expr) {
        seconds <- system.time(quiet(expr))[["elapsed"]]
        head <- owner$.context$head$payload$bytes
        rows[[length(rows) + 1L]] <<- data.frame(press = length(rows) + 1L, action = action, seconds = round(seconds, 3),
            head_bytes = head, steps_held = length(owner$.context$snapshot$line_steps))
    }
    store <- function(operation, state, source = NULL) commitWorkflowOmicsStoreStep(owner, paste0("lipid_", operation),
        paste0("lipid_", state), config, state, source = source)
    press("duplicates", runLipidReferenceDuplicateResolution(owner, config, hydrate = FALSE))
    press("filter", runLipidReferenceIntensityFilter(owner, 1, 0.5, config, hydrate = FALSE))
    press("duplicates", runLipidReferenceDuplicateResolution(owner, config, hydrate = FALSE))
    press("finalise", store("qc_finalize", "qc_complete"))
    start <- getWorkflowStateReference(owner)
    for (run in 1:3) {
        press("standards", runLipidReferenceItsdNormalisation(owner, "median", NULL, config, hydrate = FALSE))
        press("log2", runLipidReferenceLog2(owner, 1, config, hydrate = FALSE))
        press("between", runLipidReferenceBetweenSampleNormalisation(owner, "cyclicloess", config, hydrate = FALSE))
        press("ruv", runLipidReferenceRuv(owner, lipidDeclarationsRuvParameters(), config, hydrate = FALSE))
        press("correlation", runLipidReferenceCorrelation(owner, "group", 0.5, config, hydrate = FALSE))
        if (run < 3L) press("reset", store("reset", "reset", source = start))
    }
    tsv(rows, paste0("measure-", name, ".tsv"))
}

sessionCase <- function() {
    env <- new.env(parent = globalenv())
    borrow("test-workflow-omics-sessions.R", env)
    env
}
presses <- function(record) paste(vapply(record$steps, function(step) step$state, ""), collapse = " ")
note <- function(...) {
    line <- paste0(...)
    cat(line, "\n")
    cat(line, "\n", file = file.path(out, "older.txt"), append = TRUE)
}
archiveOf <- function(directory) {
    files <- list.files(directory, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    stopifnot(length(files) > 0L)
    files[[which.max(file.mtime(files))]]
}

if (identical(mode, "export")) {
    sessions <- sessionCase()
    for (omic in c("lipidomics", "metabolomics")) {
        case <- sessions$omicsSessionCase(omic)
        fixture <- omicOwner(omic)
        # The exported session names the assays of the object it was made from.
        case$object <- fixture$object
        run <- function(what) get(sprintf("run%sReference%s", if (omic == "lipidomics") "Lipid" else "Metab", what))
        config <- fixture$workflow$config_list
        quiet({
            run("DuplicateResolution")(fixture$owner, config, hydrate = FALSE)
            run("IntensityFilter")(fixture$owner, 1, 0.5, config, hydrate = FALSE)
            run("DuplicateResolution")(fixture$owner, config, hydrate = FALSE)
        })
        fixture$workflow$design_matrix <- fixture$object@design_matrix
        fixture$workflow$qc_params <- list(min_pearson_correlation_threshold = 0.5)
        fixture$workflow[[case$counts_field]] <- list(n = 1L)
        quiet(sessions$omicsSessionExport(case, fixture$workflow, fixture$source_dir))
        kept <- file.path(out, "sessions", omic)
        dir.create(kept, recursive = TRUE, showWarnings = FALSE)
        files <- list.files(fixture$source_dir, full.names = TRUE)
        file.copy(files[!dir.exists(files)], kept)
        note("THIS VERSION ", omic, " saved: ", presses(buildWorkflowAnalysisRecord(fixture$owner)))
    }
}

if (identical(mode, "older")) {
    sessions <- sessionCase()
    for (omic in c("lipidomics", "metabolomics")) {
        case <- sessions$omicsSessionCase(omic)
        kept <- file.path(out, "sessions", omic)
        prefix <- if (omic == "lipidomics") "lipid" else "metab"
        # 1. The session file the testers' version offers to load (.rds), by its own loader.
        directory <- tempfile("older-rds-")
        dir.create(directory)
        rds <- file.path(kept, paste0(prefix, "_filtered_session_data_latest.rds"))
        file.copy(rds, directory)
        session <- omicsOwnerSession()
        workflow <- sessions$omicsSessionWorkflow(case, directory, session, commit = FALSE)
        testthat::local_mocked_bindings(showNotification = function(...) NULL, removeNotification = function(...) NULL,
            .package = "shiny")
        opened <- quiet(sessions$omicsSessionOpen(case, workflow, new.env(), file.path(directory, basename(rds)), session))
        note("TESTER ", omic, " .rds load: ", opened$status, " ", opened$message %||% "")
        stopifnot(identical(opened$status, "success"))
        note("TESTER ", omic, " .rds record: ", presses(buildWorkflowAnalysisRecord(workflow$state_manager)))
        # 2. The whole saved owner, with the new fields in its head: opened, a step run, recorded and saved again.
        root <- tempfile("older-archive-")
        dir.create(root)
        imported <- quiet(openDIANativeSession(archiveOf(kept), root))
        owner <- imported$manager
        note("TESTER ", omic, " archive opened: ", presses(buildWorkflowAnalysisRecord(owner)))
        config <- list()
        quiet(commitWorkflowOmicsStoreStep(owner, paste0(prefix, "_qc_finalize"), paste0(prefix, "_qc_complete"), config,
            "QC complete"))
        note("TESTER ", omic, " after Finalize QC: ", presses(buildWorkflowAnalysisRecord(owner)))
        again <- file.path(out, "older-sessions", omic)
        dir.create(again, recursive = TRUE, showWarnings = FALSE)
        folder <- tempfile("older-export-")
        dir.create(folder)
        published <- quiet(runDIANativeSessionExport(owner, imported$metadata, folder))
        file.copy(published$publication$archive_path, again)
    }
}

if (identical(mode, "reopen")) {
    for (omic in c("lipidomics", "metabolomics")) {
        root <- tempfile("reopen-")
        dir.create(root)
        imported <- quiet(openDIANativeSession(archiveOf(file.path(out, "older-sessions", omic)), root))
        owner <- imported$manager
        stored <- workflowStoredLine(owner$.context$snapshot)
        record <- buildWorkflowAnalysisRecord(owner)
        note("THIS VERSION ", omic, " reopened after the testers' version: stored line ", if (is.null(stored)) "not used" else "used",
            "; record: ", presses(record))
        stopifnot(is.null(stored), identical(vapply(record$steps, function(step) step$state, ""),
            as.character(unlist(owner$getHistory()))))
        # The untouched session of this version still opens with its line.
        other <- tempfile("own-")
        dir.create(other)
        own <- quiet(openDIANativeSession(archiveOf(file.path(out, "sessions", omic)), other))
        stopifnot(!is.null(workflowStoredLine(own$manager$.context$snapshot)))
        note("THIS VERSION ", omic, " own session: stored line used: ", presses(buildWorkflowAnalysisRecord(own$manager)))
    }
    unlink(file.path(out, c("sessions", "older-sessions")), recursive = TRUE)
}
