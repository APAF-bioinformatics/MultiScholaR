# Runs inside the app's own process (test tooling only): remembers the session's state owner as the app's own readers are
# called, and on request (a file) writes what each state of the active history holds: component ids, row counts and a hash
# of the values read back from the store. It reads only.
uxveInstallProbe <- function(dir) {
  held <- new.env()
  held$manager <- NULL
  ns <- asNamespace("MultiScholaR")
  for (name in c("usesDIAReferenceStates", "usesWorkflowReferenceStates", "getWorkflowStateReference", "getDIAStateReference", "diaStateHistory")) local({
    base <- get(name, envir = ns)
    wrapped <- function(manager, ...) {
      if (inherits(manager, "DIAStateAdapter")) held$manager <- manager
      base(manager, ...)
    }
    unlockBinding(name, ns)
    assign(name, wrapped, envir = ns)
  })
  local({
    base <- get("startOmicWorkflow", envir = ns)
    wrapped <- function(input, output, session, config, context) { held$bus <- context$workflow_data; base(input, output, session, config, context) }
    unlockBinding("startOmicWorkflow", ns)
    assign("startOmicWorkflow", wrapped, envir = ns)
  })
  bus <- function() tryCatch(shiny::isolate({
    values <- shiny::reactiveValuesToList(held$bus, all.names = TRUE)
    values <- values[!vapply(values, is.null, NA)]
    values["state_manager"] <- NULL
    progress <- grep("^filtering_progress", names(values), value = TRUE)
    steps <- lapply(values[progress], function(v) tryCatch(paste(unlist(methods::slot(v, "steps")), collapse = " > "), error = function(e) conditionMessage(e)))
    names(steps) <- paste0(progress, "_steps")
    c(steps, lapply(values[order(names(values))], function(v) if (is.function(v) || is.environment(v)) class(v)[[1L]] else
      paste(class(v)[[1L]], paste(dim(v) %||% length(v), collapse = "x"), substr(paste(utils::capture.output(utils::str(v, max.level = 1, give.attr = FALSE, vec.len = 3)), collapse = " "), 1L, 160L))))
  }), error = function(e) conditionMessage(e))
  hash_table <- function(value) {
    value <- as.data.frame(value)
    value <- value[order(names(value))]
    if (nrow(value)) value <- value[do.call(order, c(unname(lapply(value, function(column) as.character(column))), list(method = "radix"))), , drop = FALSE]
    rownames(value) <- NULL
    substr(digest::digest(lapply(value, function(column) if (is.numeric(column)) signif(as.numeric(column), 10) else as.character(column)), algo = "sha256"), 1L, 16L)
  }
  cache <- new.env()
  describe <- function(manager, reference) {
    key <- as.character(reference$entity_id)
    if (is.null(cache[[key]])) cache[[key]] <- describe_new(manager, reference)
    cache[[key]]
  }
  describe_new <- function(manager, reference) tryCatch({
    record <- ns$readWorkflowStateMetadata(manager, reference)
    spec <- record$data
    out <- list(entity = substr(reference$entity_id, 1L, 16L), class = spec$class, rows = spec$dimensions$rows,
      columns = length(spec$dimensions$columns), components = lapply(spec$components, function(component)
        if (is.list(component) && !is.null(component$entity_id)) substr(component$entity_id, 1L, 16L) else NA),
      config = tryCatch(jsonlite::fromJSON(jsonlite::toJSON(record$config, auto_unbox = TRUE, null = "null", force = TRUE)), error = function(e) NULL))
    tables <- list()
    object <- tryCatch(manager$getState(names(which(vapply(manager$.context$snapshot$states, function(state) identical(state$entity_id, reference$entity_id), NA)))[[1L]]),
      error = function(e) conditionMessage(e))
    if (is.character(object)) out$object_error <- object
    if (isS4(object)) for (slot in methods::slotNames(object)) {
      value <- methods::slot(object, slot)
      if (is.data.frame(value) || is.matrix(value)) {
        if (NROW(value) > 0L) tables[[slot]] <- list(rows = NROW(value), columns = NCOL(value), hash = hash_table(value),
          proteins = if (is.data.frame(value) && "Protein.Group" %in% names(value)) length(unique(value$Protein.Group)))
      } else if (is.list(value) && length(value) && all(vapply(value, is.data.frame, NA))) {
        for (item in names(value)) tables[[paste(slot, item, sep = "/")]] <- list(rows = nrow(value[[item]]), columns = ncol(value[[item]]), hash = hash_table(value[[item]]))
      }
    }
    out$tables <- tables
    out
  }, error = function(e) list(error = conditionMessage(e)))
  answer <- function(label) {
    manager <- held$manager
    if (is.null(manager)) return(list(label = label, manager = "none seen", bus = bus()))
    context <- manager$.context
    ns$withWorkflowStateScope(manager, function() {
      snapshot <- context$snapshot
      history <- as.character(unlist(snapshot$state_history))
      states <- names(snapshot$states)
      out <- list(label = label, time = format(Sys.time(), "%H:%M:%S"), workflow_type = manager$workflow_type, current_state = manager$current_state,
        history = as.list(history), stored_states = as.list(states))
      out$states <- stats::setNames(lapply(states, function(state) describe(manager, snapshot$states[[state]])), states)
      if (!is.null(snapshot$da_results)) {
        da <- tryCatch(ns$resolveWorkflowStateValue(context, snapshot$da_results), error = function(e) NULL)
        source <- da$source
        where <- names(Filter(function(state) identical(state$entity_id, source$entity_id), snapshot$states))
        out$da <- list(source_entity = substr(source$entity_id, 1L, 16L), source_state = as.list(where),
          source_components = tryCatch(lapply(ns$readWorkflowStateMetadata(manager, source)$data$components, function(component)
            if (is.list(component) && !is.null(component$entity_id)) substr(component$entity_id, 1L, 16L) else NA), error = function(e) conditionMessage(e)),
          source_rows = tryCatch(ns$readWorkflowStateMetadata(manager, source)$data$dimensions$rows, error = function(e) NA))
      }
      head_object <- tryCatch(manager$getState(), error = function(e) NULL)
      out$pairs <- if (methods::is(head_object, "ProteinQuantitativeData")) tryCatch({
        pairs <- as.data.frame(suppressMessages(ns$pearsonCorForSamplePairs(head_object, tech_rep_remove_regex = NULL, correlation_group = "group")))
        side <- grep("[.][xy]$", names(pairs), value = TRUE)[1:2]; runs <- unique(unlist(pairs[side]))
        as.list(sort(stats::setNames(vapply(runs, function(r) max(pairs$pearson_correlation[pairs[[side[[1L]]]] == r | pairs[[side[[2L]]]] == r]), 0), runs)))
      }, error = function(e) list(error = conditionMessage(e)))
      out$covariates <- tryCatch({ record <- ns$readWorkflowStateMetadata(manager, ns$getWorkflowStateReference(manager)); if (isTRUE(manager$current_state %in% c("ruv_covariates", "ruv_corrected"))) substr(digest::digest(lapply(head_object@args[grep("ruv|weight|cov", names(head_object@args), ignore.case = TRUE)], function(v) if (is.matrix(v)) signif(unname(v), 8) else as.character(utils::object.size(v))), algo = "sha256"), 1L, 16L) }, error = function(e) conditionMessage(e))
      out$bus <- bus()
      out$tab_status <- tryCatch(as.list(unlist(shiny::isolate(held$bus$tab_status))), error = function(e) conditionMessage(e))
      out$da_status <- tryCatch(ns$workflowDaResultStatus(manager), error = function(e) conditionMessage(e))
      out$steps <- tryCatch(lapply(ns$buildWorkflowAnalysisRecord(manager)$steps, function(step)
        list(state = step$state, operation = step$operation %||% NA, parameters = step$parameters, result = substr(step$result_entity_id %||% "", 1L, 16L))),
        error = function(e) conditionMessage(e))
      out$record <- tryCatch(ns$buildWorkflowAnalysisRecord(manager), error = function(e) conditionMessage(e))
      out$diagnostics <- tryCatch(ns$readRuvDiagnosticsOfHead(manager), error = function(e) conditionMessage(e))
      out$line <- tryCatch(as.list(ns$workflowLineHistory(manager)), error = function(e) conditionMessage(e))
      out
    })
  }
  `%||%` <- function(x, y) if (is.null(x)) y else x
  tick <- function() {
    for (request in list.files(dir, pattern = "^request-", full.names = TRUE)) {
      label <- sub("^request-", "", basename(request))
      value <- tryCatch(answer(label), error = function(e) list(label = label, error = conditionMessage(e)))
      text <- tryCatch(jsonlite::toJSON(value, auto_unbox = TRUE, null = "null", force = TRUE, pretty = TRUE), error = function(e) jsonlite::toJSON(list(label = label, error = conditionMessage(e)), auto_unbox = TRUE))
      writeLines(text, file.path(dir, paste0("part-", label)))
      file.rename(file.path(dir, paste0("part-", label)), file.path(dir, paste0("answer-", label, ".json")))
      unlink(request)
    }
    later::later(tick, 0.5)
  }
  later::later(tick, 1)
  invisible(NULL)
}
