# KIT-443 PRE-3 (VAL-1078, route (ii)): Figure 6 panel E from the app's saved integration store, on the laptop.
#
# The script reopens a COPY of the saved store (the original is only read and hashed: its files are byte-identical before and after,
# and the script says so), reads the model the app trained (no second training), and calls the KIT-439 export with the declared
# settings: the "double" preset (177 x 150 mm), gene labels, pdf, the top-50 factor filter on Factor1 (VAL-1074). It writes the
# pdf, the supplement (the named genes of the cells outside the centre; with the filter on only the kept top-50 subset), the three
# tables and the legend text, and a sha256 manifest of the store's files (before and after) and of the outputs.
#
# Run (the installed app's bundled R; the build must hold the KIT-439 export):
#   Rscript pre3-panel-e.R --store <the project's integration folder, the one that holds .workflow-entities> --out <new folder>
# Optional: --source <package source folder> (develops from a checkout with pkgload instead of the installed MultiScholaR),
#   --factor Factor1 --top-n 50 --preset double (only the declared values are accepted; anything else is refused).
#
# Refuses, with a sentence and a non-zero exit, and writes nothing: the store is missing or holds no trained model; the output
# folder is inside the store (or holds it) or is not empty; the factor, the filter size, the preset, the labels or the format
# differ from the declared ones; the filter is not active on the model; the build lacks the export. Exit 0 only when the pdf
# exists at the declared size and the store is unchanged.

KIT443_PRE3 <- list(factor = "Factor1", top_n = 50L, preset = "double", labels = "gene", format = "pdf", width_mm = 177, height_mm = 150,
    tolerance_mm = 0.5)

kit443Pre3Refuse <- function(text) {
    stop(structure(class = c("kit443_pre3_refusal", "error", "condition"), list(message = text, call = NULL)))
}

kit443Pre3Args <- function(args) {
    out <- list()
    i <- 1L
    while (i <= length(args)) {
        key <- args[[i]]
        if (!grepl("^--[a-z-]+(=.*)?$", key)) kit443Pre3Refuse(sprintf("argument '%s' is not understood", key))
        if (grepl("=", key, fixed = TRUE)) {
            out[[sub("^--([a-z-]+)=.*$", "\\1", key)]] <- sub("^--[a-z-]+=", "", key)
            i <- i + 1L
        } else {
            if (i == length(args)) kit443Pre3Refuse(sprintf("argument '%s' has no value", key))
            out[[sub("^--", "", key)]] <- args[[i + 1L]]
            i <- i + 2L
        }
    }
    unknown <- setdiff(names(out), c("store", "out", "source", "factor", "top-n", "preset"))
    if (length(unknown)) kit443Pre3Refuse(sprintf("argument '--%s' is not understood", unknown[[1L]]))
    out
}

# Every file under a folder: relative path, bytes, sha256 (sorted by path).
kit443Pre3Hashes <- function(dir) {
    files <- sort(list.files(dir, recursive = TRUE, all.files = TRUE, full.names = FALSE, no.. = TRUE))
    full <- file.path(dir, files)
    data.frame(path = files, bytes = as.numeric(file.size(full)),
        sha256 = vapply(full, function(f) digest::digest(f, algo = "sha256", file = TRUE), ""), stringsAsFactors = FALSE, row.names = NULL)
}

# TRUE when `inner` is `outer` or lies under it.
kit443Pre3Inside <- function(inner, outer) identical(inner, outer) || startsWith(paste0(inner, "/"), paste0(outer, "/"))

# The page box of a pdf in mm (cairo writes the page dictionary uncompressed), or NULL.
kit443Pre3PageMm <- function(path) {
    hit <- grepRaw("/MediaBox *\\[[^]]*\\]", readBin(path, "raw", file.size(path)), value = TRUE)
    if (!length(hit)) return(NULL)
    numbers <- as.numeric(strsplit(trimws(gsub("[^0-9. ]", " ", rawToChar(hit))), " +")[[1L]])
    numbers <- numbers[!is.na(numbers)]
    if (length(numbers) != 4L) return(NULL)
    c(width = (numbers[[3L]] - numbers[[1L]]) * 25.4 / 72, height = (numbers[[4L]] - numbers[[2L]]) * 25.4 / 72)
}

kit443Pre3Run <- function(args) {
    declared <- KIT443_PRE3
    a <- kit443Pre3Args(args)
    if (is.null(a$store) || is.null(a$out)) kit443Pre3Refuse("both --store and --out are needed")
    # the declared settings: nothing else is accepted
    factor <- a$factor %||% declared$factor
    top_n <- suppressWarnings(as.integer(a[["top-n"]] %||% declared$top_n))
    preset <- a$preset %||% declared$preset
    if (!identical(factor, declared$factor) || !identical(top_n, declared$top_n) || !identical(preset, declared$preset)) {
        kit443Pre3Refuse(sprintf("the factor and filter settings differ from the declared ones (declared: factor %s, top %d, preset %s; given: factor %s, top %s, preset %s)",
            declared$factor, declared$top_n, declared$preset, factor, format(top_n), preset))
    }
    store <- normalizePath(a$store, mustWork = FALSE)
    marker <- file.path(store, ".workflow-entities", "store.json")
    if (!dir.exists(store) || !file.exists(marker)) {
        kit443Pre3Refuse(sprintf("there is no saved integration store at '%s' (no .workflow-entities/store.json); nothing was written", a$store))
    }
    out <- normalizePath(a$out, mustWork = FALSE)
    if (kit443Pre3Inside(out, store) || kit443Pre3Inside(store, out)) {
        kit443Pre3Refuse("the output folder is inside the store, or holds it: the script never writes into the store; nothing was written")
    }
    if (dir.exists(out) && length(list.files(out, all.files = TRUE, no.. = TRUE))) {
        kit443Pre3Refuse(sprintf("the output folder '%s' is not empty; give a new folder", a$out))
    }
    # the package: the installed one, or a checkout with pkgload
    if (!is.null(a$source)) {
        if (!requireNamespace("pkgload", quietly = TRUE)) kit443Pre3Refuse("--source needs the pkgload package")
        pkgload::load_all(a$source, export_all = TRUE, helpers = FALSE, quiet = TRUE)
    } else if (!requireNamespace("MultiScholaR", quietly = TRUE)) {
        kit443Pre3Refuse("MultiScholaR is not installed in this R; run with the app's bundled R or give --source")
    }
    ns <- asNamespace("MultiScholaR")
    need <- c("integrationCoregulationLayers", "integrationCoregulationModel", "integrationCoregulation", "integrationCoregulationSave",
        "readSavedStoreIdentity", "newWorkflowEntityStore", "newWorkflowStateOwner", "closeWorkflowStateOwner", "withWorkflowStateScope",
        "hydrateSavedWorkflowEntity", "integrationModelViewTable")
    absent <- need[!vapply(need, exists, logical(1), envir = ns, inherits = FALSE)]
    if (length(absent)) kit443Pre3Refuse(sprintf("this build lacks the KIT-439 export (missing: %s)", paste(absent, collapse = ", ")))
    fn <- function(name) get(name, envir = ns, inherits = FALSE)

    # the store, read only: hashed here, then a copy is opened
    before <- kit443Pre3Hashes(file.path(store, ".workflow-entities"))
    scratch <- tempfile("kit443-pre3-")
    dir.create(scratch, recursive = TRUE)
    on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
    copy_root <- file.path(scratch, "store")
    dir.create(copy_root)
    if (!all(file.copy(file.path(store, ".workflow-entities"), copy_root, recursive = TRUE))) {
        kit443Pre3Refuse("the store could not be copied for reading")
    }
    identity <- fn("readSavedStoreIdentity")(file.path(copy_root, ".workflow-entities", "store.json"))
    manager <- fn("newWorkflowStateOwner")(fn("newWorkflowEntityStore")(copy_root, identity$project_id, identity$workflow_id), reopen = TRUE)
    opened <- TRUE
    close_manager <- function() if (opened) { fn("closeWorkflowStateOwner")(manager); opened <<- FALSE }
    on.exit(close_manager(), add = TRUE, after = FALSE)
    export <- manager$.context$snapshot$exports[[get("INTEGRATION_MODEL_OPERATION", envir = ns)]]
    if (is.null(export)) {
        kit443Pre3Refuse("the store holds no trained integration model; train it in the app first (this script never trains a second model)")
    }
    product <- fn("withWorkflowStateScope")(manager, function() fn("hydrateSavedWorkflowEntity")(manager$.context$store, export$reference)$value)
    layers <- fn("integrationCoregulationLayers")(manager)
    model <- fn("integrationCoregulationModel")(manager, product, current = TRUE)
    result <- fn("integrationCoregulation")(layers, model = model, factor = declared$factor, top_n = declared$top_n)
    filter <- result$settings$filter
    if (!isTRUE(filter$active) || !identical(filter$factor, declared$factor) || !identical(as.integer(filter$top_n), declared$top_n)) {
        kit443Pre3Refuse(sprintf("the factor filter is not active as declared (Factor1, top 50): %s", filter$reason %||% "no reason recorded"))
    }
    weights_sha256 <- digest::digest(lapply(model$weights, function(w) w[order(w$feature_id), , drop = FALSE]), algo = "sha256")

    results_dir <- file.path(out, "results")
    dir.create(file.path(scratch, "scripts"))
    display <- fn("integrationCoregulationSave")(manager, result, list(results_dir = results_dir, source_dir = file.path(scratch, "scripts")),
        declared$preset, declared$labels, declared$format, model_reference = export$reference, supplement = TRUE)
    close_manager()

    pdf <- file.path(display$plots_dir, display$figure)
    page <- kit443Pre3PageMm(pdf)
    size_ok <- !is.null(page) && abs(page[["width"]] - declared$width_mm) <= declared$tolerance_mm &&
        abs(page[["height"]] - declared$height_mm) <= declared$tolerance_mm
    after <- kit443Pre3Hashes(file.path(store, ".workflow-entities"))
    unchanged <- identical(before, after)

    outputs <- kit443Pre3Hashes(results_dir)
    manifest <- rbind(data.frame(role = "store_before", before), data.frame(role = "store_after", after),
        data.frame(role = "output", path = file.path("results", outputs$path), bytes = outputs$bytes, sha256 = outputs$sha256))
    utils::write.table(manifest, file.path(out, "pre3-manifest.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    record <- c(store = store, factor = declared$factor, top_n = declared$top_n, preset = declared$preset, labels = declared$labels,
        format = declared$format, filter_active = filter$active, model_entity_id = export$reference$entity_id,
        model_file_sha256 = product$model_file$sha256 %||% NA_character_, weights_sha256 = weights_sha256,
        pdf = file.path("results", "coregulation", "plots", display$figure),
        supplement = if (!is.null(display$supplement)) file.path("results", "coregulation", "plots", display$supplement) else NA_character_,
        supplement_note = "with the factor filter on, the supplement holds the kept top-50 subset, not every pair", pdf_width_mm = if (!is.null(page)) round(page[["width"]], 2),
        pdf_height_mm = if (!is.null(page)) round(page[["height"]], 2), size_ok = size_ok, store_unchanged = unchanged,
        package_version = as.character(utils::packageVersion("MultiScholaR")), r_version = R.version.string)
    utils::write.table(data.frame(item = names(record), value = unname(vapply(record, as.character, ""))), file.path(out, "pre3-record.tsv"),
        sep = "\t", quote = FALSE, row.names = FALSE)
    if (!unchanged) kit443Pre3Refuse("the store's files changed while the script ran; the figure is not to be used (see pre3-manifest.tsv)")
    if (!size_ok) kit443Pre3Refuse("the pdf is not 177 x 150 mm; the figure is not to be used (see pre3-record.tsv)")
    cat(sprintf("Panel E written: %s\nPage %.2f x %.2f mm; the store's %d files are byte-identical before and after.\nManifest: %s\n", pdf,
        page[["width"]], page[["height"]], nrow(before), file.path(out, "pre3-manifest.tsv")))
    invisible(list(out = out, pdf = pdf, record = record, before = before, after = after))
}

`%||%` <- function(x, y) if (is.null(x)) y else x

if (sys.nframe() == 0L) {
    status <- tryCatch({ kit443Pre3Run(commandArgs(trailingOnly = TRUE)); 0L }, kit443_pre3_refusal = function(e) {
        message("REFUSED: ", conditionMessage(e))
        2L
    })
    quit(status = status, save = "no")
}
