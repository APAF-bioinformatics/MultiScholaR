# audit tooling: the kept steps against a list kept by hand, on this tree or on another commit: Rscript stored.R <commit or this> <part>
args <- commandArgs(trailingOnly = TRUE); part <- args[[2L]]
out <- Sys.getenv("MULTISCHOLAR_UX_CAPTURE_DIR", "ux-out"); dir.create(out, recursive = TRUE, showWarnings = FALSE); out <- normalizePath(out); sink(file.path(out, "stored.txt"), split = TRUE)
tests <- normalizePath("tests/testthat"); tree <- normalizePath(".")
if (args[[1L]] != "this") { tree <- file.path(tempdir(), "tree"); if (system2("git", c("cat-file", "-e", args[[1L]])) != 0L) system2("git", c("fetch", "--depth=1", "origin", args[[1L]])); stopifnot(system2("git", c("worktree", "add", "--detach", tree, args[[1L]])) == 0L) }
suppressMessages(pkgload::load_all(tree, helpers = FALSE, quiet = TRUE)); library(testthat); local_edition(3, .env = globalenv())
setwd(tests); Sys.setenv(TESTTHAT = "true", NOT_CRAN = "true"); for (f in list.files(".", "^helper.*[.]R$")) try(sys.source(f, globalenv()))
for (f in c("test-ux-fix2-record-line.R", "test-ux-fix2-record-undo.R")) for (e in parse(f)) if (is.call(e) && identical(e[[1L]], as.name("<-"))) try(eval(e, globalenv()))
say <- function(...) cat(paste(...), "\n"); B <- function(omic) omicsDeclarationBindings()[[omic]]; ent <- function(owner, s = owner$current_state) getWorkflowStateReference(owner, s)$entity_id
short <- function(x) substr(x, 1, 6); has <- function(n) exists(n, asNamespace("MultiScholaR"))
stored <- function(owner) if (has("workflowStoredLine")) workflowStoredLine(owner$.context$snapshot) else NULL
diagnose <- function(p, stage = "after") lineQuiet(tryCatch({ d <- runWorkflowOmicsPublicationInProcess(B(p$omic), p$owner, paste0(p$prefix, "_ruv_diagnostics"), list(stage = stage, part = "cheap", control_ids = NULL, offset = 0), list()); if (!is.null(d$message)) paste("MESSAGE", d$message) else { acceptRuvDiagnosticsProduct(p$owner, d); "made" } }, error = function(e) paste("ERROR", conditionMessage(e))))
truth <- function(p) { r <- buildWorkflowAnalysisRecord(p$owner); list(record = r, values = lineValues(p)) }
same <- function(a, b) { x <- all.equal(a, b, tolerance = 1e-9); if (isTRUE(x)) "SAME" else paste("DIFFERENT:", paste(utils::head(x, 4L), collapse = " // ")) }
guard <- function(label, expr) tryCatch(expr, error = function(e) say(label, "CASE ERROR", class(e)[[1L]], conditionMessage(e)))

if (part == "undo") for (omic in c("lipidomics", "metabolomics")) {
  cases <- list("RUV k1 then k2" = list(lineSettings(declared = TRUE), lineSettings(k = 2L, declared = TRUE, correlation = FALSE)),
    "RUV then none" = list(lineSettings(declared = TRUE), lineSettings(ruv = FALSE, correlation = FALSE)),
    "standards then none, RUV both" = list(lineSettings(declared = TRUE), lineSettings(itsd = FALSE, declared = TRUE, correlation = FALSE)),
    "standards by hand then pattern" = list(lineSettings(itsd = "hand", ruv = FALSE), lineSettings(ruv = FALSE, correlation = FALSE)),
    "none then RUV" = list(lineSettings(ruv = FALSE), lineSettings(declared = TRUE, itsd = FALSE, correlation = FALSE)))
  for (case in names(cases)) for (diag in c(FALSE, TRUE)) guard(paste("UNDO", omic, case), local({
    tag <- paste("UNDO |", omic, "|", case, "| diagnostics", diag, "|"); s <- cases[[case]]
    p <- lineProject(omic); lineRun(p, s[[1L]]); if (diag) say(tag, "diag 1", diagnose(p)); first <- ent(p$owner)
    lineReset(p); lineRun(p, s[[2L]]); if (diag) say(tag, "diag 2", diagnose(p))
    n <- 0L; while (!identical(ent(p$owner), first) && n < 12L && !is.null(lineUndo(p$owner, omic))) n <- n + 1L
    say(tag, "undos", n, "back at the first run's table", identical(ent(p$owner), first), "| history", paste(unlist(p$owner$getHistory()), collapse = " "))
    if (!identical(ent(p$owner), first)) return()
    say(tag, "stored line used", !is.null(stored(p$owner)), "| steps unknown (Save refused)", workflowLineUnknown(p$owner))
    da <- get(sprintf("run%sReferenceDaAnalysis", if (omic == "lipidomics") "Lipid" else "Metab")); lineQuiet(da(p$owner, getWorkflowStateReference(p$owner), list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), p$workflow$contrasts_tbl))
    say(tag, "Save's check", tryCatch({ assertWorkflowSummaryDaCurrent(p$workflow, omic, p$paths); "passes" }, error = function(e) paste("REFUSES", class(e)[[1L]], conditionMessage(e))))
    f <- lineProject(omic); lineRun(f, s[[1L]]); if (diag) diagnose(f)
    a <- lineDescription(p$owner); b <- lineDescription(f$owner); for (x in names(b)) say(tag, "record", x, same(a[[x]], b[[x]]))
    ra <- buildWorkflowAnalysisRecord(p$owner); rb <- buildWorkflowAnalysisRecord(f$owner)
    say(tag, "record diagnostics", same(lineNoHashes(lineStrip(ra$ruv_diagnostics)), lineNoHashes(lineStrip(rb$ruv_diagnostics))), "| listed", paste(names(ra$ruv_diagnostics), collapse = ","), "/", paste(names(rb$ruv_diagnostics), collapse = ","))
    q <- function(p) lineQuiet(tryCatch(withWorkflowStateScope(p$owner, function() omicsIntegrationInputSource(B(omic), p$owner)), error = function(e) list(refused = conditionMessage(e))))
    ia <- q(p); ib <- q(f); if (!is.null(ia$refused)) say(tag, "INTEGRATION refused:", ia$refused)
    for (x in c("samples", "matrices", "features", "corrected")) say(tag, "INTEGRATION", x, same(ia[[x]], ib[[x]]))
    for (x in union(names(ia$manifest), names(ib$manifest))) { d <- same(lineStrip(ia$manifest[[x]]), lineStrip(ib$manifest[[x]])); if (d != "SAME") say(tag, "INTEGRATION manifest", x, d) }
    e <- function(p) lineQuiet(tryCatch(withWorkflowStateScope(p$owner, function() { src <- ruvDiagnosticsRunState(p$owner, p$prefix); if (is.null(src)) "no RUV state" else lapply(omicsRuvDiagnosticsRunInputs(B(omic), p$owner, src)$assays, function(z) z$values) }), error = function(e) paste("refused", conditionMessage(e))))
    say(tag, "DIAGNOSTICS matrix that entered RUV", same(e(p), e(f)))
  }))
}

if (part == "walk") { # the kept steps and the walk over the names give one record where nothing was pressed twice
  compare <- function(tag, owner) { snap <- owner$.context$snapshot; a <- buildWorkflowAnalysisRecord(owner, now = as.POSIXct(0)); say(tag, "stored line used", !is.null(stored(owner)))
    bare <- snap; bare$line_steps <- NULL; bare$step_provenance <- lapply(bare$step_provenance, function(x) { x[c("line", "line_table")] <- NULL; x }); owner$.context$snapshot <- bare; b <- buildWorkflowAnalysisRecord(owner, now = as.POSIXct(0)); owner$.context$snapshot <- snap
    j <- function(x) jsonlite::fromJSON(jsonlite::toJSON(x, auto_unbox = TRUE, null = "null", na = "null", digits = I(17)), simplifyVector = FALSE); a <- j(a); b <- j(b)
    for (x in union(names(a), names(b))) if (!identical(a[[x]], b[[x]])) say(tag, "field", x, same(a[[x]], b[[x]])); for (i in seq_along(b$steps)) for (x in names(b$steps[[i]])) if (!identical(a$steps[[i]][[x]], b$steps[[i]][[x]])) say(tag, "step", b$steps[[i]]$state, x, "kept", substr(jsonlite::toJSON(a$steps[[i]][[x]], auto_unbox = TRUE), 1, 500), "walk", substr(jsonlite::toJSON(b$steps[[i]][[x]], auto_unbox = TRUE), 1, 500))
    say(tag, "steps", length(a$steps), length(b$steps), "whole record identical", identical(a, b)) }
  for (omic in c("lipidomics", "metabolomics")) for (s in list(lineSettings(), lineSettings(declared = TRUE, k = 2L), lineSettings(itsd = "hand", ruv = FALSE, correlation = FALSE))) guard("WALK", { p <- lineProject(omic); lineRun(p, s); compare(paste("WALK |", omic, "|"), p$owner) })
  guard("WALK trx", { root <- tempfile(); dir.create(root); f <- trxDeclarationsOwner(root, module_ci_trx_corpus()); lineQuiet(trxDeclarationsJourney(f)); compare("WALK | transcriptomics |", f$owner) })
}

if (part == "fail") for (omic in c("lipidomics", "metabolomics")) guard("FAIL", local({ # a press that fails, and damaged or missing facts
  lip <- omic == "lipidomics"; hash <- function(p) { o <- withWorkflowStateScope(p$owner, function() p$owner$getState(p$owner$current_state)); digest::digest(list(methods::slot(o, B(omic)$data_slot), o@design_matrix)) }
  run <- function(p, w, ...) lineQuiet(get(sprintf("run%sReference%s", if (lip) "Lipid" else "Metab", w))(p$owner, ...)); cfg <- function(p) p$workflow$config_list
  p <- lineProject(omic); ref <- lineProject(omic); states <- function(p) paste(vapply(buildWorkflowAnalysisRecord(p$owner)$steps, function(s) s$state, ""), collapse = " ")
  before <- states(p); head <- ent(p$owner)
  local({ local_mocked_bindings(publishDIAStateHead = function(...) stop("disk full"), .package = "MultiScholaR"); say("FAIL |", omic, "| head cannot be written:", tryCatch({ run(p, "Log2", 1, cfg(p), hydrate = FALSE); "no error" }, error = conditionMessage)) })
  say("FAIL |", omic, "| table kept", identical(head, ent(p$owner)), "record kept", identical(before, states(p)))
  p$owner$.context$pending_provenance <- NULL; run(p, "Log2", 1, cfg(p), hydrate = FALSE); say("FAIL |", omic, "| pressed again:", states(p), "| line used", !is.null(stored(p$owner)))
  for (what in c("encodeWorkflowRecordValue", "readWorkflowShippedDefaults", "workflowRecordStepOutcomes", "workflowPlainFacts")) { q <- lineProject(omic); run(ref <- lineProject(omic), "Log2", 1, cfg(ref), hydrate = FALSE)
    r <- local({ do.call(local_mocked_bindings, c(stats::setNames(list(function(...) stop("no facts")), what), .package = "MultiScholaR")); tryCatch({ run(q, "Log2", 1, cfg(q), hydrate = FALSE); "pressed" }, error = conditionMessage) })
    say("FAIL |", omic, "|", what, "fails:", r, "| same table as without", identical(hash(q), hash(ref)), "| line used", !is.null(stored(q$owner)), "| record", states(q), "| unknown", workflowLineUnknown(q$owner)) }
  for (bad in list("x", list(), 7)) { q <- lineProject(omic); s <- q$owner$.context$snapshot; id <- names(s$line_steps)[[2L]]; s$line_steps[[id]] <- bad; publishWorkflowStateHead(q$owner$.context, s)
    say("FAIL |", omic, "| damaged step", class(bad), "| next press", tryCatch({ run(q, "Log2", 1, cfg(q), hydrate = FALSE); "kept" }, error = conditionMessage), "| record", tryCatch(states(q), error = function(e) paste("ERROR", conditionMessage(e)))) }
}))

if (part == "random") { # my own list of what made each table, over drawn sequences; and whether other readers name steps that did not make the table
  seeds <- as.integer(strsplit(args[[3L]], ":")[[1L]]); bad <- 0L; n <- 0L; lineage_bad <- list()
  for (seed in seeds[[1L]]:seeds[[2L]]) for (omic in c("lipidomics", "metabolomics")) local({ set.seed(seed + 5000L * (omic == "metabolomics")); draws <- stats::runif(4000); at_draw <- 0L; u <- function() { at_draw <<- at_draw + 1L; draws[[at_draw]] }; pick <- function(x, n = 1) x[[1L + floor(u() * length(x))]]; lip <- omic == "lipidomics"; pre <- if (lip) "lipid" else "metab"
    fx <- (if (lip) lipidDeclarationsOwner else metabDeclarationsOwner)(tempfile2 <- { d <- tempfile("rnd"); dir.create(d); d }); on.exit(try(closeDIAStateAdapter(fx$owner), silent = TRUE)); o <- fx$owner; p <- c(fx, list(omic = omic, prefix = pre)); cfg <- fx$workflow$config_list
    f <- function(w, ...) lineQuiet(get(sprintf("run%sReference%s", if (lip) "Lipid" else "Metab", w))(o, ...)); made <- list(); made[[ent(o)]] <- list(c("raw_data_s4", "")); start <- NULL; done <- character()
    add <- function(name, value, expr) { from <- ent(o); force(expr); made[[ent(o)]] <<- c(made[[from]], list(c(name, as.character(value)))) }
    pct <- if (lip) "lipids_intensity_cutoff_percentile" else "metabolites_intensity_cutoff_percentile"
    look <- function() { n <<- n + 1L; r <- buildWorkflowAnalysisRecord(o); steps <- Filter(function(s) s$state != "initial", r$steps); want <- made[[ent(o)]]
      value <- function(s, k) { h <- Filter(function(x) identical(x$name, k), s$parameters); if (length(h)) as.character(decodeWorkflowRecordValue(h[[1L]]$value)) else "?" }
      got <- lapply(steps, function(s) { st <- sub(paste0("^", pre, "_"), "", s$state); c(st, switch(st, intensity_filtered = value(s, pct), itsd_norm = value(s, "itsd_aggregation"), log2 = value(s, "offset"), normalized = value(s, "normalisation_method"), ruv_corrected = value(s, "ruv_k"), correlation_filtered = workflowReplayCorrelationThreshold(s), "")) })
      a <- vapply(got, paste, "", collapse = ":"); b <- vapply(want, paste, "", collapse = ":"); chk <- if (any(grepl("\\?", a))) identical(sub(":.*", "", a), sub(":.*", "", b)) else identical(a, b)
      if (!chk) { bad <<- bad + 1L; if (bad < 40L) say("RANDOM WRONG", omic, seed, paste(done, collapse = " "), "| record", paste(a, collapse = " "), "| made", paste(b, collapse = " "), "| unknown", workflowLineUnknown(o), "| note", !is.null(r$quality_control_note)) }
      # the integration input's lineage: each state it reads must be a table that led to this one
      if (grepl("_(itsd_norm|log2|normalized|ruv_corrected|correlation_filtered|norm_complete)$", o$current_state) && paste0(pre, "_normalized") %in% names(protIntegrationInputLineage(o, character())) && !workflowLineUnknown(o)) { l <- names(protIntegrationInputLineage(o, paste0(pre, c("_itsd_norm", "_qc_complete")))); l <- l[!grepl("_reset$|initial", l)]
        foreign <- Filter(function(s) !ent(o, s) %in% ids[[ent(o)]], l); if (length(foreign)) lineage_bad[[length(lineage_bad) + 1L]] <<- paste(omic, seed, paste(done, collapse = " "), "| not of this table:", paste(foreign, collapse = " ")) } }
    ids <- list(); ids[[ent(o)]] <- ent(o); add0 <- add; add <- function(name, value, expr) { from <- ent(o); add0(name, value, expr); ids[[ent(o)]] <<- c(ids[[from]], ent(o)) }
    ctl <- list(I = function() { v <- pick(c(1, 5, 9), 1); add("intensity_filtered", v, f("IntensityFilter", v, 0.5, cfg, hydrate = FALSE)) }, D = function() add("duplicates_resolved", "", f("DuplicateResolution", cfg, hydrate = FALSE)), F = function() add("qc_complete", "", lineQuiet(commitWorkflowOmicsStoreStep(o, paste0(pre, "_qc_finalize"), paste0(pre, "_qc_complete"), cfg, "x"))),
      N = function() { start <<- getWorkflowStateReference(o); if (u() < 0.6) { g <- pick(c("median", "sum"), 1); add("itsd_norm", g, f("ItsdNormalisation", g, NULL, cfg, hydrate = FALSE)) }; v <- pick(1:2, 1); add("log2", v, f("Log2", v, cfg, hydrate = FALSE)); m <- pick(c("cyclicloess", "quantile", "none"), 1); add("normalized", m, f("BetweenSampleNormalisation", m, cfg, hydrate = FALSE)); if (u() < 0.5) { k <- pick(1:2, 1); add("ruv_corrected", k, f("Ruv", list(ruv_design = "groups_all_features", ruv_grouping_variable = "group", ruv_k = k, ruv_k_rule = "user", ruv_k_seed = 1L), cfg, hydrate = FALSE)) } },
      C = function() { t <- pick(c(0.1, 0.3, 0.5), 1); add("correlation_filtered", t, f("Correlation", "group", t, cfg, hydrate = FALSE)) }, S = function() add("norm_complete", "", lineQuiet(commitWorkflowOmicsStoreStep(o, paste0(pre, "_norm_complete"), paste0(pre, "_norm_complete"), cfg, "x"))),
      R = function() { p$start <- start; from <- start$entity_id; lineReset(p); made[[ent(o)]] <<- made[[from]]; ids[[ent(o)]] <<- c(ids[[from]], ent(o)) }, U = function() lineUndo(o, omic),
      X = function() { state <- paste0(pre, "_raw_data_s4"); lineQuiet({ recordWorkflowOmicsDesignProvenance(omicGuiConfig(omic)$binding$binding, o, fx$object); o$saveState(state, fx$object, cfg, "Design saved again"); cutOmicsDesignHistory(o, state) }); made[[ent(o)]] <<- list(c("raw_data_s4", "")); ids[[ent(o)]] <<- ent(o); start <<- NULL })
    for (i in 1:16) { at <- sub(paste0("^", pre, "_"), "", o$current_state); can <- if (at %in% c("raw_data_s4", "intensity_filtered", "duplicates_resolved")) c("I", "D", "D", "F", "U") else if (at %in% c("qc_complete", "reset")) c("N", "N", "N", "D", "I", "U") else if (at %in% c("normalized", "ruv_corrected")) c("C", "S", "C", "U", "R") else if (at %in% c("correlation_filtered", "norm_complete")) c("R", "R", "U", "U") else "U"
      if (u() < 0.03) can <- "X"; a <- pick(can, 1); if (a == "R" && (is.null(start) || !omicNormResetStartHeld(o, start))) a <- "U"; if (a == "U" && length(unlist(o$getHistory())) <= 2L) next
      done <- c(done, a); ok <- tryCatch({ ctl[[a]](); TRUE }, error = function(e) { say("RANDOM stop", omic, seed, paste(done, collapse = " "), conditionMessage(e)); FALSE }); if (!ok) break
      tryCatch(look(), error = function(e) say("RANDOM look error", omic, seed, paste(done, collapse = " "), conditionMessage(e))) }
  })
  say("RANDOM looks", n, "wrong records", bad, "lineages naming another run's table without a refusal", length(lineage_bad)); for (l in utils::head(lineage_bad, 25L)) say("LINEAGE", l)
}
say("END", part)
