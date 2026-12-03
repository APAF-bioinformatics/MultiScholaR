# KIT-295 FT-10: the scorer wired through the runner's plan builder and k295ScoreJob, on the trx_screen fixture's cells
# (a none cell and a groups_all_features cell run by the harness with the hook). No benchmark data; no lifecycle send.
root <- Sys.getenv("K295_ROOT")
stopifnot(nzchar(root))
source(file.path(root, "docs/qa/workflow-execution/kit/kit-295/k295-cell.R"))
source(file.path(root, "docs/qa/workflow-execution/kit/kit-295/plan-writer.R"))
fixtureCell <- utils::getFromNamespace("valFixtureCell", "msrval")

test_that("FT-10: the scorer runs on the fixture's cells through the plan builder and writes its files", {
    job <- withr::local_tempdir()
    cells_dir <- file.path(job, "cells"); rec_dir <- file.path(job, "records"); out_dir <- file.path(job, "out")
    runs <- c(none = "fx@none", groups_all_features = "fx@groups_all_features")
    for (option in names(runs)) {
        run <- runs[[option]]
        cell <- fixtureCell("trx_screen", root)
        built <- k295Arm(option, "trx_screen")
        cell$script <- k295AdjustScript(cell$script, "trx_screen", option)
        cdir <- file.path(cells_dir, run); dir.create(cdir, recursive = TRUE)
        res <- msrval::valRunWorkflow(cell$script, cell$files, cell$design, arm = built$arm, helpers = msrval::valGuiHelpers(root),
            forced_inputs = cell$forced_inputs, uniprot_cache = cell$uniprot_cache, tables_dir = NULL, work_dir = file.path(job, paste0("w-", option)),
            pkg_root = root, on_complete = function(ctx) k295Hook(ctx, "trx_screen", option, cdir), record_messages = TRUE)
        expect_identical(res$exit, "completed", info = option)
        mh0 <- names(utils::read.delim(file.path(cdir, "matrix.tsv"), nrows = 1L, check.names = FALSE))
        k295Write(k295CollapseDesign(as.data.frame(cell$design), mh0), file.path(cdir, "design.tsv"))
        mh <- names(utils::read.delim(file.path(cdir, "matrix.tsv"), nrows = 1L, check.names = FALSE))
        message("FT-10b ", option, " design samples: ", paste(as.character(cell$design$sample), collapse = ","), " | matrix columns: ", paste(mh, collapse = ","))
        tabs <- list.files(cdir, "[.]tsv$", full.names = TRUE)
        tinfo <- lapply(tabs, function(f) list(table = basename(f), columns = paste(names(utils::read.delim(f, nrows = 1L, check.names = FALSE)), collapse = ","),
                                               rows = length(readLines(f)) - 1L, sha256 = k295Sha256(f)))
        dir.create(file.path(rec_dir, run), recursive = TRUE)
        jsonlite::write_json(list(run = run, set = "fx", unit = "fx", option = option, route = "trx_screen", variant = "N1", design = "A", outcome = "completed",
                                  exit = "completed", steps = list(), ruv_record = k295RecordSanitise(res$value), tables = tinfo, seconds = 1),
                             file.path(rec_dir, run, "record.json"), auto_unbox = TRUE, null = "null", na = "null")
        grp <- unique(as.character(cell$design$group))
        writeLines(paste(grp[1:2], collapse = ","), file.path(cdir, "primary.txt"))
    }
    config <- k295PlanConfig(file.path(root, "docs/qa/workflow-execution/kit/kit-295/plan-config.tsv"))
    config <- rbind(config, transform(config[config$unit_regex == "^airway", ], unit_regex = "^fx$", nuisance_cols = ""))
    cells <- data.frame(run = unname(runs), unit = "fx", option = names(runs), route = "trx_screen", set = "fx", variant = "N1", design = "A",
                        induced = "", stringsAsFactors = FALSE)
    plan <- k295BuildPlan(cells, config, function(run) file.path(cells_dir, run, "design.tsv"),
                          function(run) readLines(file.path(cells_dir, run, "primary.txt"), n = 1L))
    expect_identical(nrow(plan), 2L)
    expect_identical(plan$option_class, c("none", "w_in_model"))
    for (mode in c("score", "schema-check")) {
        r <- tryCatch(k295ScoreJob(plan, rec_dir, cells_dir, file.path(out_dir, mode), mode = mode, root = root), error = function(e) e)
        message("FT-10 ", mode, ": ", if (inherits(r, "error")) paste("ERROR", conditionMessage(r)) else "ok")
        expect_false(inherits(r, "error"), info = if (inherits(r, "error")) conditionMessage(r))
    }
    m <- utils::read.delim(file.path(out_dir, "score", "metrics.tsv"), stringsAsFactors = FALSE)
    message("FT-10 metrics rows ", nrow(m), "; measures ", paste(sort(unique(m$measure)), collapse = ","), "; statuses ", paste(sort(unique(substr(m$status, 1, 40))), collapse = " | "))
    expect_true(nrow(m) > 0L)
    expect_false("scorer_error" %in% m$measure)
    expect_true(all(unname(runs) %in% m$run))
    expect_false(any(grepl("no design row", m$status)), info = "the design matches the matrix after the collapse")
    expect_true(file.exists(file.path(out_dir, "score", "set-summary.tsv")) || file.exists(file.path(out_dir, "score", "set-unpaired.tsv")))
    expect_true(file.exists(file.path(out_dir, "schema-check", "scorer-schema-check.tsv")))
    sc <- utils::read.delim(file.path(out_dir, "schema-check", "scorer-schema-check.tsv"), stringsAsFactors = FALSE)
    message("FT-10b schema-check statuses: ", paste(utils::capture.output(print(table(substr(sc$status, 1, 60)))), collapse = " | "))
    message("FT-10b metrics statuses: ", paste(unique(substr(m$status, 1, 160)), collapse = " | "))
    expect_true(nrow(sc) > 0L)
})
