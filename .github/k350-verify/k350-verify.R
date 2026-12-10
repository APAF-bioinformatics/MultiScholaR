# KIT-350 verification: "Import Existing Design" (a design file alone, applied to the data imported in the session) on
# the testers' gold-standard sets, through the app's own server functions under shiny::testServer.
#
# Runs from the root of a kit-350 checkout over which the KIT-295/KIT-317 harness folders of the KIT-317 freeze are
# copied (the workflow .github/workflows/k350-verify.yml does this). The public inputs come out of the KIT-317 cache
# (sizes and SHA-256 pinned in docs/qa/workflow-execution/kit/kit-317/input-manifest.tsv); the units are made by the
# tickets' own prepare scripts (prepareInputs, workflowCall), unchanged.
#
# Per case (a unit and one of its design files):
#   ref      the testers' design file is rebuilt from the prepared unit as the tester build did, and its SHA-256 and that
#            of contrast_strings.tab are compared with the testers' (cases.tsv pins); the import folder holds these bytes
#   A        data import (the route's own import step: README options, Sanitize Sample Names at its default), then
#            Import Existing Design on a folder holding only design_matrix.tab and contrast_strings.tab
#   B        data import, then the design builder's save (the route's own design step; batch levels typed in the
#            design tab when the design file declares a batch, as KIT-317's design-BD cells did)
#   C        a fresh session: Import Existing Design on the project folder A left (the resume path)
# Checks: A's committed design against the reference (runs, groups, batch, replicates, factor columns, technical-
# replicate grouping, contrasts) and against B (also the formula and the configuration); proteomics workflow_type
# and organism (audit I03/I04); the files B's save writes in the project, present after A; C reopens the design.
#
# Usage:
#   Rscript k350-verify.R job <job> <cases.tsv> <out dir>
#   Rscript k350-verify.R case <case> <cases.tsv> <work dir> <result.rds> <units.rds>   (one child process per case)
# Console: summary lines only; the app's own log goes to RUNNER_TEMP/k350v-private (never uploaded).

K295_LIB <- "docs/qa/workflow-execution/kit/kit-295/k295-lib.R"
`%||%` <- function(a, b) if (is.null(a)) b else a

#' The preparations: ticket, and the call of its prepareInputs (the tester build's arguments)
PREP <- list(
    `160` = list(ticket = 160L, run = function(env, d, w) {
        env$DATASETS$p15$deletion_slots <- integer()
        env$prepareInputs(d, w, datasets = "p15")
    }),
    `161` = list(ticket = 161L, run = function(env, d, w) env$prepareInputs(d, w, datasets = c("cox", "ion1", "ion0"))),
    `162` = list(ticket = 162L, run = function(env, d, w) {
        env$prepareInputs(d, w, datasets = "tmt", variants = "R0", unit_ids = "R0-full")
    }),
    `163s` = list(ticket = 163L, run = function(env, d, w) env$prepareInputs(d, w, datasets = c("seqc", "schurch_full"))),
    `163q` = list(ticket = 163L, run = function(env, d, w) {
        env$prepareInputs(d, w, datasets = c("quartet_batch", "quartet_bal", "quartet_pairs"))
    }),
    `165` = list(ticket = 165L, run = function(env, d, w) {
        env$prepareInputs(d, w, datasets = env$DATASET_IDS, unit_indices = list(lipid_s0 = 1, lipid_s1 = 1,
            lipid_s2 = 1, lipid_s3 = 1, lipid_full = 1))
    }),
    `166` = list(ticket = 166L, run = function(env, d, w) {
        env$prepareInputs(d, w, sets = c("A15", "H", "C"), c_levels = c(0L, 2L), c_n = 1L)
    }),
    `168` = list(ticket = 168L, run = function(env, d, w) env$prepareInputs(d, w))
)

private <- function(...) {
    d <- file.path(Sys.getenv("RUNNER_TEMP", tempdir()), "k350v-private", ...)
    dir.create(dirname(d), recursive = TRUE, showWarnings = FALSE)
    d
}

readCases <- function(path) {
    utils::read.delim(path, colClasses = "character", na.strings = character(), quote = "")
}

prepareFile <- function(ticket) file.path("docs/qa/workflow-execution/kit", sprintf("kit-%s", ticket), "prepare.R")

sha <- function(path) if (file.exists(path)) digest::digest(file = path, algo = "sha256") else NA_character_

# ---------------------------------------------------------------------------------------------------------------------
# The reference: the testers' design files, rebuilt as the tester build wrote them (build-scripts/assemble.R,
# assemble2.R, run-metab.R of 2026-12-10)
# ---------------------------------------------------------------------------------------------------------------------

rd <- function(p) utils::read.delim(p, stringsAsFactors = FALSE, check.names = FALSE, na.strings = character())

dm <- function(run, group, rep, batch = NA, techr = NA) {
    data.frame(Run = run, group = group, factor1 = group, factor2 = "", factor3 = NA, batch = batch,
               replicates = rep, tech_reps = techr, tech_rep_group = paste(group, rep, sep = "_"),
               stringsAsFactors = FALSE)
}

pairsToContrasts <- function(pairs) paste0("group", pairs[, 1], "-group", pairs[, 2])
splitPairs <- function(x) do.call(rbind, strsplit(x, "-", fixed = TRUE))

k350vReference <- function(cs, unit) {
    rule <- cs$rule
    variant <- cs$variant
    des <- if (!is.null(unit$design_path) && file.exists(unit$design_path) && rule != "metab") rd(unit$design_path)
    unit_dir <- if (!is.null(unit$design_path)) dirname(unit$design_path)
    perGroup <- function(g) as.integer(stats::ave(seq_along(g), g, FUN = seq_along))
    out <- switch(rule,
        dia = list(design = dm(des$sample, des$group, des$replicate),
                   contrasts = pairsToContrasts(splitPairs(c("H1E_E-H1E_C", "H1E_C-H1E_B", "H1E_D-H1E_B",
                                                             "H1E_E-H1E_B", "H1E_D-H1E_C", "H1E_E-H1E_D")))),
        cox = {
            sm <- c("H1", "H2", "H3", "L1", "L2", "L3")
            list(design = dm(sm, substr(sm, 1, 1), as.integer(substr(sm, 2, 2))), contrasts = "groupH-groupL")
        },
        ionstar = {
            smp <- paste0(rep(LETTERS[1:5], each = 4), "_", rep(1:4, 5))
            list(design = dm(smp, substr(smp, 1, 1), as.integer(sub(".*_", "", smp))),
                 contrasts = pairsToContrasts(splitPairs(c("E-A", "B-A", "C-A", "D-A", "C-B", "D-B", "E-B", "D-C",
                                                           "E-C", "E-D"))))
        },
        tmt = list(design = dm(des$sample, des$group, des$replicate, batch = paste0("b", des$batch)),
                   contrasts = pairsToContrasts(splitPairs(rd(file.path(unit_dir, "contrasts.tsv"))$contrast))),
        airway = list(design = dm(des$sample, des$group, des$replicate,
                                  batch = if (variant == "cell_batch") des$cell else NA),
                      contrasts = "groupdex-groupuntrt"),
        seqc = {
            key <- paste(des$group, des$library)
            tr <- stats::ave(seq_along(key), key, FUN = seq_along)
            list(design = dm(des$sample, des$group, des$library,
                             batch = if (variant == "library_batch") des$library else NA, techr = tr),
                 contrasts = pairsToContrasts(splitPairs(c("A-B", "A-C", "C-D", "D-B"))))
        },
        schurch = list(design = dm(des$sample, des$group, stats::ave(seq_along(des$group), des$group, FUN = seq_along)),
                       contrasts = "groupSnf2-groupWT"),
        quartet = list(design = dm(des$sample, des$group, perGroup(des$group),
                                   batch = if (variant == "batch") des$batch else NA),
                       contrasts = pairsToContrasts(splitPairs(rd(file.path(unit_dir, "contrasts.tsv"))$contrast))),
        lipid = list(design = dm(des$sample, des$group, perGroup(des$group),
                                 batch = if (variant == "plate_batch") paste0("plate", des$plate) else NA),
                     contrasts = "groupB-groupA"),
        metab = {
            if (cs$design_set == "A") {
                a <- unit$design
                d <- dm(a$sample, a$group, perGroup(a$group), batch = a$batch)
            } else {
                b <- unit$design_b
                techr <- as.integer(stats::ave(seq_len(nrow(b)), b$tech_rep_group, FUN = seq_along))
                d <- dm(b$sample, b$group, b$replicates, batch = b$batch, techr = techr)
            }
            list(design = d, contrasts = paste0("group", c("D5", "F7", "M8"), "-groupD6"))
        },
        stop("k350v_rule_unknown: ", rule, call. = FALSE))
    out
}

writeReference <- function(ref, dir) {
    dir.create(dir, recursive = TRUE, showWarnings = FALSE)
    utils::write.table(ref$design, file.path(dir, "design_matrix.tab"), sep = "\t", quote = FALSE, row.names = FALSE,
                       na = "NA")
    writeLines(ref$contrasts, file.path(dir, "contrast_strings.tab"))
    invisible(dir)
}

# ---------------------------------------------------------------------------------------------------------------------
# Cells
# ---------------------------------------------------------------------------------------------------------------------

designModule <- function(omic) if (identical(omic, "proteomics")) "design_matrix" else "design"

#' The Import Existing Design step: open the modal, type the folder (the test-mode text input), press Import. Every
#' other modal input stays at its rendered value (the proteomics organism fields included, as a user leaves them).
designImportStep <- function(omic, folder, declared, rec) {
    mod <- designModule(omic)
    dir_id <- paste0(mod, if (identical(omic, "proteomics")) "-import_dir_text" else "-import_dir")
    msrval::valStep("design_import", "design", declared, module = mod,
                    structural = paste0("^", mod, "-(import_dir_text|import_dir)$"),
                    press = paste0(mod, c("-show_import_modal", "-confirm_import")),
                    run = function(api) {
                        api$press(paste0(mod, "-show_import_modal"))
                        if (!api$modal_open()) stop("k350v_no_modal: the Import Existing Design dialog did not open",
                                                    call. = FALSE)
                        api$set(stats::setNames(list(folder), dir_id))
                        api$modal_confirm("Import")
                        rec$modal_after <- api$modal_open()
                    })
}

#' The builder's design step, with the design file's batch levels typed in first (KIT-317 S3's design-BD rule)
builderStep <- function(step, ref_design) {
    batch <- as.character(ref_design$batch)
    has_batch <- any(!is.na(batch) & nzchar(batch) & batch != "NA")
    if (!has_batch) return(step)
    pre <- sub("save_results$", "", step$press[[1L]])
    run0 <- step$run
    step$run <- function(api) {
        offered <- api$choices(paste0(pre, "selected_runs"))
        samples <- as.character(ref_design$Run)
        if (length(offered)) samples <- as.character(api$helpers$e2e_match_available_values(samples, offered))
        by_batch <- split(samples, batch)
        for (k in seq_along(by_batch)) {
            api$set(stats::setNames(list(by_batch[[k]], names(by_batch)[[k]]),
                                    paste0(pre, c("selected_runs", "batch_value"))))
            api$press(paste0(pre, "assign_batch"))
        }
        run0(api)
    }
    step
}

snapshotState <- function(wd, m, root) {
    shiny::isolate(list(
        head = tryCatch(m$current_state, error = function(e) NULL),
        design = tryCatch(if (!is.null(wd$design_matrix)) as.data.frame(wd$design_matrix), error = function(e) NULL),
        contrasts = tryCatch(wd$contrasts_tbl, error = function(e) NULL),
        config = tryCatch(wd$config_list, error = function(e) NULL),
        taxon_id = tryCatch(wd$taxon_id, error = function(e) NULL),
        organism_name = tryCatch(wd$organism_name, error = function(e) NULL),
        manager_type = tryCatch(m$workflow_type, error = function(e) NULL),
        files = list.files(root, recursive = TRUE)
    ))
}

#' One cell; returns the harness result, the snapshots taken at each step boundary and the late-modal flag
runCell <- function(script, wc, helpers, work_dir, seed = 20261210L) {
    rec <- new.env(parent = emptyenv())
    rec$snaps <- list()
    rec$modal_after <- NA
    root <- file.path(work_dir, "project")
    observe <- function(env) {
        wd <- env$workflow_data
        m <- shiny::isolate(wd$state_manager)
        head <- tryCatch(shiny::isolate(m$current_state), error = function(e) NULL)
        rec$snaps[[length(rec$snaps) + 1L]] <- tryCatch(snapshotState(wd, m, root),
                                                        error = function(e) list(error = conditionMessage(e)))
        list(head = head %||% "<none>", history = helpers$guiEntryHistory(m),
             tab_status = lapply(shiny::isolate(wd$tab_status), as.character))
    }
    # the design-import step writes its late-modal flag into `rec`
    for (i in seq_along(script$steps)) {
        if (identical(script$steps[[i]]$id, "design_import")) assign("rec", rec, envir = environment(script$steps[[i]]$run))
    }
    res <- tryCatch(
        msrval::valRunWorkflow(script, wc$files, wc$design, helpers = helpers,
                               forced_inputs = wc$forced_inputs %||% list(), seed = seed,
                               annotation = list(expected = "none"), work_dir = work_dir, observe = observe,
                               pkg_root = ".", record_messages = TRUE,
                               technical_replicates = isTRUE(wc$technical_replicates)),
        error = function(e) list(exit = "harness_error", reason = class(e)[[1L]], message = conditionMessage(e)))
    list(res = res, snaps = rec$snaps, modal_after = rec$modal_after)
}

stepRow <- function(cell, id) {
    s <- cell$res$steps
    if (is.null(s) || !id %in% s$step) return(NULL)
    s[s$step == id, , drop = FALSE][1L, ]
}

stepOk <- function(cell, id) {
    r <- stepRow(cell, id)
    !is.null(r) && identical(r$outcome, "ok")
}

stepText <- function(cell, id) {
    if (identical(cell$res$exit, "harness_error")) return(paste("harness error:", cell$res$message))
    r <- stepRow(cell, id)
    if (is.null(r)) return("step not reached")
    msg <- if (!is.na(r$message)) paste0(": ", r$message) else ""
    paste0(r$outcome, if (!is.na(r$reason)) paste0(" (", r$reason, ")") else "", msg)
}

#' The state after step i (snapshots: before 1, after 1, before 2, after 2, ...)
after <- function(cell, i) {
    k <- 2L * i
    if (length(cell$snaps) >= k) cell$snaps[[k]] else NULL
}

# ---------------------------------------------------------------------------------------------------------------------
# Comparisons
# ---------------------------------------------------------------------------------------------------------------------

nrm <- function(x) {
    x <- as.character(x)
    x[is.na(x) | x %in% c("", "NA")] <- NA_character_
    x
}

head5 <- function(x) {
    if (!length(x)) return("none")
    paste0(paste(utils::head(x, 5L), collapse = ", "), if (length(x) > 5L) sprintf(" and %d more", length(x) - 5L) else "")
}

cleanNames <- function(x) vapply(as.character(x), janitor::make_clean_names, character(1), USE.NAMES = FALSE)

techGroups <- function(df) {
    if ("tech_rep_group" %in% names(df)) nrm(df$tech_rep_group) else paste(df$group, df$replicates, sep = "_")
}

partition <- function(runs, groups) {
    p <- lapply(split(runs, groups), sort)
    p <- unname(p)
    p[order(vapply(p, function(v) v[[1L]], character(1)))]
}

compareDesign <- function(got, want, cols, label) {
    if (is.null(got) || !nrow(got)) return(sprintf("%s: no design committed", label))
    if (!"Run" %in% names(got)) return(sprintf("%s: the committed design has no Run column", label))
    wr <- as.character(want$Run)
    gr <- as.character(got$Run)
    key <- if (setequal(wr, gr)) wr else cleanNames(wr)
    r <- character()
    if (anyDuplicated(gr)) r <- c(r, sprintf("%s: %d duplicated runs committed", label, sum(duplicated(gr))))
    miss <- setdiff(key, gr)
    extra <- setdiff(gr, key)
    if (length(miss) || length(extra)) {
        r <- c(r, sprintf("%s: runs differ (%d expected, not committed: %s; %d committed, not expected: %s)", label,
                          length(miss), head5(miss), length(extra), head5(extra)))
    }
    at <- match(key, gr)
    ok <- !is.na(at)
    for (col in cols) {
        if (!col %in% names(want)) next
        w <- nrm(want[[col]])[ok]
        if (!col %in% names(got)) {
            if (any(!is.na(w))) r <- c(r, sprintf("%s: column %s absent", label, col))
            next
        }
        g <- nrm(got[[col]])[at[ok]]
        d <- sum(!mapply(identical, w, g))
        if (d) r <- c(r, sprintf("%s: %s differs on %d of %d runs", label, col, d, sum(ok)))
    }
    if (all(c("group", "replicates") %in% names(got)) || "tech_rep_group" %in% names(got)) {
        if (!identical(partition(key[ok], techGroups(want)[ok]), partition(gr[at[ok]], techGroups(got)[at[ok]]))) {
            r <- c(r, sprintf("%s: technical-replicate grouping differs", label))
        }
    }
    r
}

contrastValues <- function(x) {
    if (is.null(x)) return(character())
    if (is.data.frame(x)) {
        col <- if ("contrasts" %in% names(x)) "contrasts" else names(x)[vapply(x, is.character, logical(1))][1L]
        if (is.na(col)) return(character())
        x <- x[[col]]
    }
    x <- trimws(as.character(x))
    x <- sub("^[^=]*=", "", x[nzchar(x)])
    sort(unique(gsub("(^|-)group", "\\1", x)))
}

compareContrasts <- function(got, want, label) {
    g <- contrastValues(got)
    w <- contrastValues(want)
    if (identical(g, w)) return(character())
    sprintf("%s: contrasts differ (expected %s; committed %s)", label, paste(w, collapse = ", "),
            if (length(g)) paste(g, collapse = ", ") else "none")
}

flat <- function(x) {
    u <- unlist(x)
    if (is.null(u)) return(character())
    stats::setNames(as.character(u), names(u))
}

configDiff <- function(a, b) {
    fa <- flat(a)
    fb <- flat(b)
    keys <- union(names(fa), names(fb))
    keys[!mapply(identical, unname(fa[keys]), unname(fb[keys]))]
}

formulaOf <- function(config) {
    f <- tryCatch(asNamespace("MultiScholaR")$resolveOmicsDesignFormula(config), error = function(e) NA_character_)
    as.character(f %||% NA_character_)
}

# ---------------------------------------------------------------------------------------------------------------------
# One case (child process)
# ---------------------------------------------------------------------------------------------------------------------

runCase <- function(case_id, cases_path, work, result_path, units_rds) {
    t0 <- Sys.time()
    cs <- readCases(cases_path)
    cs <- as.list(cs[cs$case == case_id, , drop = FALSE])
    units <- readRDS(units_rds)
    unit <- units[[cs$unit]]
    out <- list(case = case_id, product = character(), instrument = character(), notes = character(),
                checks = list())
    finish <- function() {
        out$seconds <- round(as.numeric(difftime(Sys.time(), t0, units = "secs")))
        saveRDS(out, result_path)
        invisible(out)
    }
    if (is.null(unit)) {
        out$instrument <- sprintf("unit %s was not prepared", cs$unit)
        return(finish())
    }
    env <- msrval::valTicketEnv(prepareFile(cs$ticket))
    wc <- if (nzchar(cs$design_set)) env$workflowCall(unit, route = cs$route, design = cs$design_set) else
        env$workflowCall(unit, route = cs$route)

    # the reference and the import folder (exactly the testers' bytes when the pins match)
    ref <- k350vReference(cs, unit)
    import_dir <- file.path(work, "design-file")
    writeReference(ref, import_dir)
    pin_design <- identical(sha(file.path(import_dir, "design_matrix.tab")), cs$design_sha256)
    pin_contrasts <- identical(sha(file.path(import_dir, "contrast_strings.tab")), cs$contrasts_sha256)
    out$checks$tester_file <- if (pin_design && pin_contrasts) "same bytes" else "differs"
    if (!pin_design) out$instrument <- c(out$instrument, "the rebuilt design file is not the testers' (SHA-256 differs)")
    if (!pin_contrasts) out$instrument <- c(out$instrument, "the rebuilt contrast file is not the testers' (SHA-256 differs)")
    data_file <- unlist(wc$files)[[1L]]
    out$checks$tester_data <- if (identical(sha(data_file), cs$data_sha256)) "same bytes" else "differs"
    out$mask <- unique(c(as.character(ref$design$Run), as.character(wc$design$sample)))

    ns <- asNamespace("MultiScholaR")
    helpers <- msrval::valGuiHelpers(".")
    full <- do.call(msrval::valActionScript, wc$script_args)
    omic <- full$omic
    has_import <- identical(omic, "proteomics") ||
        !is.null(tryCatch(ns$omicGuiConfig(omic)$design$design_import, error = function(e) NULL))
    if (!has_import) {
        out$product <- sprintf("%s has no Import Existing Design (the design tab configures none)", omic)
        out$checks$design_only <- "absent"
        return(finish())
    }
    step_import <- full$steps[[1L]]
    step_design <- full$steps[[2L]]
    if (!identical(step_import$id, "import") || !identical(step_design$id, "design")) {
        out$instrument <- "the route's script does not start with import and design"
        return(finish())
    }
    declared <- step_design$declared
    scriptOf <- function(steps) list(route = full$route, omic = omic, workflow = full$workflow,
                                     contrasts = full$contrasts, alternative = NULL, steps = steps)

    # A: data import, then the design file alone
    A <- runCell(scriptOf(list(step_import, designImportStep(omic, import_dir, declared, NULL))), wc, helpers,
                 file.path(work, "A"))
    out$checks$A_import <- stepText(A, "import")
    out$checks$A_design_import <- stepText(A, "design_import")
    if (!stepOk(A, "import")) {
        out$instrument <- c(out$instrument, paste("data import did not complete in cell A:", stepText(A, "import")))
        return(finish())
    }
    if (!stepOk(A, "design_import")) {
        out$product <- c(out$product, paste("Import Existing Design did not commit:", stepText(A, "design_import")))
    }
    if (isTRUE(A$modal_after)) out$product <- c(out$product, "a dialog was still open after Import was pressed")
    sa_import <- after(A, 1L)
    sa <- after(A, 2L)
    cols <- c("group", "batch", "replicates", "factor1", "factor2", "factor3", "tech_reps")
    out$product <- c(out$product, compareDesign(sa$design, ref$design, cols, "vs design file"),
                     compareContrasts(sa$contrasts, ref$contrasts, "vs design file"))

    # B: data import, then the builder's save
    B <- runCell(scriptOf(list(step_import, builderStep(step_design, ref$design))), wc, helpers, file.path(work, "B"))
    out$checks$B_builder <- stepText(B, "design")
    sb_import <- after(B, 1L)
    sb <- after(B, 2L)
    builder_ok <- stepOk(B, "design")
    if (!builder_ok) {
        out$instrument <- c(out$instrument, paste("builder save did not complete in cell B:", stepText(B, "design")))
    } else {
        out$product <- c(out$product,
                         compareDesign(sa$design, sb$design, c("group", "batch", "replicates"), "vs builder"),
                         compareContrasts(sa$contrasts, sb$contrasts, "vs builder"))
        fa <- formulaOf(sa$config)
        fb <- formulaOf(sb$config)
        out$checks$formula <- sprintf("%s / builder %s", fa, fb)
        if (!identical(fa, fb)) out$product <- c(out$product, sprintf("formula '%s', builder's '%s'", fa, fb))
        d <- configDiff(sa$config, sb$config)
        out$checks$config_keys_differing <- length(d)
        if (length(d)) {
            out$product <- c(out$product, sprintf("configuration differs from the builder's in %d keys: %s", length(d),
                                                  head5(d)))
        }
    }

    # proteomics: workflow type and organism (audit I03, I04)
    if (identical(omic, "proteomics")) {
        want_type <- full$workflow
        cfg_type <- as.character(sa$config$globalParameters$workflow_type %||% NA_character_)
        mgr_type <- as.character(sa$manager_type %||% NA_character_)
        out$checks$workflow_type <- sprintf("config %s, state manager %s, route %s", cfg_type, mgr_type, want_type)
        if (!identical(cfg_type, want_type)) {
            out$product <- c(out$product, sprintf("workflow_type in the configuration is '%s', the route's is '%s'",
                                                  cfg_type, want_type))
        }
        if (!identical(mgr_type, want_type)) {
            out$product <- c(out$product, sprintf("the state manager's workflow type is '%s', the route's is '%s'",
                                                  mgr_type, want_type))
        }
        org0 <- c(as.character(sa_import$taxon_id %||% NA), as.character(sa_import$organism_name %||% NA))
        org1 <- c(as.character(sa$taxon_id %||% NA), as.character(sa$organism_name %||% NA))
        out$checks$organism <- sprintf("after data import %s / %s; after design import %s / %s", org0[1], org0[2],
                                       org1[1], org1[2])
        if (!identical(org0, org1)) {
            out$product <- c(out$product, sprintf("organism changed by the design import: %s (%s) became %s (%s)",
                                                  org0[2], org0[1], org1[2], org1[1]))
        }
    }

    # the project files the builder's save writes, present after A
    src_rel <- NULL
    if (builder_ok && !is.null(sb_import) && !is.null(sb)) {
        written_b <- setdiff(sb$files, sb_import$files)
        dm_b <- grep("(^|/)design_matrix[.]tab$", written_b, value = TRUE)
        src_rel <- if (length(dm_b)) dirname(dm_b[[1L]]) else NULL
        if (!is.null(src_rel)) written_b <- written_b[startsWith(written_b, paste0(src_rel, "/"))]
        written_a <- if (!is.null(sa) && !is.null(sa_import)) setdiff(sa$files, sa_import$files) else character()
        missing <- setdiff(written_b, written_a)
        out$checks$builder_files <- paste(basename(written_b), collapse = ",")
        if (length(missing)) {
            out$product <- c(out$product, sprintf("files the builder's save writes are absent after the design import: %s",
                                                  paste(basename(missing), collapse = ", ")))
        }
    }

    # C: the resume path on the project A left
    if (is.null(src_rel)) {
        out$checks$resume <- "not judged (no builder source folder)"
        out$instrument <- c(out$instrument, "resume not judged: the builder's source folder is unknown")
    } else {
        src_a <- file.path(work, "A", "project", src_rel)
        if (!file.exists(file.path(src_a, "design_matrix.tab"))) {
            out$checks$resume <- "no saved design"
            out$product <- c(out$product, "resume: the project holds no saved design after the design import")
        } else {
            C <- runCell(scriptOf(list(designImportStep(omic, src_a, declared, NULL))), wc, helpers, file.path(work, "C"))
            out$checks$resume <- stepText(C, "design_import")
            if (!stepOk(C, "design_import")) {
                out$product <- c(out$product, paste("resume: the saved design did not reopen:", stepText(C, "design_import")))
            } else {
                sc <- after(C, 1L)
                out$product <- c(out$product, compareDesign(sc$design, ref$design, c("group", "batch", "replicates"),
                                                            "resume vs design file"),
                                 compareContrasts(sc$contrasts, ref$contrasts, "resume vs design file"))
            }
        }
    }
    finish()
}

# ---------------------------------------------------------------------------------------------------------------------
# One job (parent): fetch from the cache, prepare, one child per case, the job's table
# ---------------------------------------------------------------------------------------------------------------------

maskText <- function(x, names) {
    if (!length(x)) return(x)
    names <- unique(c(names, gsub("[0-9]+(\\.[0-9]+)?", "<n>", gsub("[0-9a-f]{10,}", "<hex>", names))))
    names <- names[nzchar(names) & nchar(names) >= 3L]
    names <- names[order(-nchar(names))]
    for (n in names) x <- gsub(n, "<run>", x, fixed = TRUE)
    x
}

statusOf <- function(r) {
    if (length(r$product)) "FAIL" else if (length(r$instrument)) "INVALID" else "PASS"
}

runJob <- function(job, cases_path, out) {
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    cases <- readCases(cases_path)
    cases <- cases[cases$job == job, , drop = FALSE]
    if (!nrow(cases)) stop("k350v_no_cases: no case belongs to job ", job, call. = FALSE)
    units <- list()
    prep_error <- list()
    for (p in unique(cases$prep)) {
        spec <- PREP[[p]]
        t0 <- Sys.time()
        got <- tryCatch({
            data_dir <- k295FetchTicket(spec$ticket)
            env <- msrval::valTicketEnv(prepareFile(spec$ticket))
            utils::capture.output(prep <- spec$run(env, data_dir, private(paste0("prep-", p))))
            prep$units
        }, error = function(e) e)
        if (inherits(got, "error")) {
            prep_error[[p]] <- paste(class(got)[[1L]], substr(conditionMessage(got), 1L, 200L))
            cat(sprintf("prepare %s: FAILED (%s)\n", p, class(got)[[1L]]), file = stdout())
        } else {
            units <- c(units, got)
            cat(sprintf("prepare %s: %d units, %.0f s\n", p, length(got),
                        as.numeric(difftime(Sys.time(), t0, units = "secs"))), file = stdout())
        }
    }
    units_rds <- private("units.rds")
    saveRDS(units, units_rds)
    minutes <- as.numeric(Sys.getenv("K350V_CASE_MINUTES", "45"))
    script <- normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[[1L]]))
    rows <- list()
    for (i in seq_len(nrow(cases))) {
        cs <- cases[i, ]
        work <- private("cases", cs$case)
        result <- file.path(work, "result.rds")
        r <- NULL
        if (!is.null(prep_error[[cs$prep]])) {
            r <- list(case = cs$case, product = character(),
                      instrument = paste("preparation failed:", prep_error[[cs$prep]]), checks = list(), seconds = 0)
        } else {
            unlink(work, recursive = TRUE)
            dir.create(work, recursive = TRUE, showWarnings = FALSE)
            status <- system2(file.path(R.home("bin"), "Rscript"),
                              c("--vanilla", shQuote(script), "case", shQuote(cs$case), shQuote(normalizePath(cases_path)),
                                shQuote(work), shQuote(result), shQuote(units_rds)),
                              stdout = private("logs", paste0(cs$case, ".out")),
                              stderr = private("logs", paste0(cs$case, ".err")), timeout = minutes * 60)
            r <- if (file.exists(result)) readRDS(result) else {
                list(case = cs$case, product = character(), checks = list(), seconds = NA,
                     instrument = if (identical(as.integer(status), 124L)) sprintf("case process timed out (%g min)", minutes) else
                         sprintf("case process ended without a result (exit status %s)", status))
            }
        }
        mask <- r$mask %||% as.character(units[[cs$unit]]$design$sample %||% character())
        st <- statusOf(r)
        # an instrument problem on an open-licence set (CC0, CC BY, LGPL, GPL: as KIT-295 wrote error lines only for
        # these) also carries the case log's last error-like lines, digits and run names masked
        log_lines <- character()
        console <- file.path(work, "console.log")
        if (length(r$instrument) && cs$rule %in% c("dia", "ionstar", "tmt", "airway", "seqc") && file.exists(console)) {
            ln <- grep("rror|nvalid|not found|unused|subscript|cannot|failed", readLines(console, warn = FALSE),
                       value = TRUE)
            ln <- gsub("[0-9]+(\\.[0-9]+)?", "<n>", substr(utils::tail(ln, 4L), 1L, 200L))
            if (length(ln)) log_lines <- paste("[log]", ln)
        }
        reasons <- maskText(c(r$product, if (length(r$instrument)) paste("[instrument]", r$instrument), log_lines), mask)
        chk <- r$checks
        rows[[i]] <- data.frame(
            case = cs$case, job = job, unit = cs$unit, route = cs$route, variant = cs$variant, status = st,
            tester_design_file = chk$tester_file %||% "", tester_data_file = chk$tester_data %||% "",
            design_import = maskText(chk$A_design_import %||% "", mask), builder = maskText(chk$B_builder %||% "", mask),
            resume = maskText(chk$resume %||% "", mask), workflow_type = chk$workflow_type %||% "",
            organism = chk$organism %||% "", formula = chk$formula %||% "",
            reasons = gsub("[\t\r\n]+", " ", paste(reasons, collapse = " | ")),
            seconds = r$seconds %||% NA, stringsAsFactors = FALSE)
        cat(sprintf("%-34s %-7s %s\n", cs$case, st, substr(rows[[i]]$reasons, 1L, 160L)), file = stdout())
    }
    tab <- do.call(rbind, rows)
    utils::write.table(tab, file.path(out, paste0("k350v-", job, ".tsv")), sep = "\t", quote = FALSE,
                       row.names = FALSE, na = "")
    invisible(tab)
}

# ---------------------------------------------------------------------------------------------------------------------

main <- function() {
    a <- commandArgs(trailingOnly = TRUE)
    source(K295_LIB)
    k295Prelude()
    mode <- a[[1L]]
    if (identical(mode, "job")) {
        log <- file(private(paste0("job-", a[[2L]], ".log")), open = "wt")
        sink(log, type = "message")
        on.exit(sink(type = "message"), add = TRUE)
        tryCatch(runJob(a[[2L]], a[[3L]], a[[4L]]), error = function(e) {
            cat("job failed:", class(e)[[1L]], gsub("[0-9]+", "<n>", substr(conditionMessage(e), 1L, 300L)), "\n",
                file = stdout())
            quit(status = 1L)
        })
    } else if (identical(mode, "case")) {
        log <- file(file.path(a[[4L]], "console.log"), open = "wt")
        sink(log, type = "output")
        sink(log, type = "message")
        tryCatch(runCase(a[[2L]], a[[3L]], a[[4L]], a[[5L]], a[[6L]]), error = function(e) {
            saveRDS(list(case = a[[2L]], product = character(), checks = list(), seconds = NA,
                         instrument = paste("case error:", class(e)[[1L]],
                                            gsub("[0-9]+", "<n>", substr(conditionMessage(e), 1L, 300L)))), a[[5L]])
        })
    } else {
        stop("usage: k350-verify.R job <job> <cases.tsv> <out> | case <case> <cases.tsv> <work> <result> <units>")
    }
}

main()
