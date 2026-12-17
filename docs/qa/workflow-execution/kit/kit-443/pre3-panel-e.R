# KIT-443 PRE-3 (VAL-1078, route (ii)): Figure 6 panel E from the app's saved integration store, on the laptop.
#
# The script reopens a COPY of the saved store (the original is only read and hashed: its files are byte-identical before and after,
# and the script says so), reads the model the app trained (no second training), and calls the KIT-439 export with the declared
# settings: the "double" preset (177 x 150 mm), gene labels, pdf, the top-50 factor filter on Factor1 (VAL-1074). It writes the
# pdf, the supplement (the named genes of the cells outside the centre; with the filter on only the kept top-50 subset), the three
# tables and the legend text, and a sha256 manifest of the store's files (before and after) and of the outputs.
#
# Run, with the app closed, using the app's bundled R (not the host Rscript):
#   <app>/resources/runtime/bin/Rscript pre3-panel-e.R \
#     --store "$(ls -td <project>/scripts/integration/.integration-native-*/ | head -1)" --out <new folder next to the project>
# The store to pass is one `.integration-native-*` folder of the project's `scripts/integration` folder (every Import makes a new
# one; the newest holds the model of the last import), not the `integration` folder of the inputs. A folder that holds several
# stores is refused with the list (created time and model id); so is a store with a newer sibling. Nothing is picked silently.
# Optional: --source <package source folder> (develops from a checkout with pkgload instead of the installed MultiScholaR),
#   --factor Factor1 --top-n 50 --preset double (only the declared values are accepted; anything else is refused).
# The comparison is declared too: exactly one comparison matches in both omics, Sera higher than RPMI, formula ~ 0 + group + batch
# (VAL-1074 Q2); anything else is refused.
#
# Refuses, with a sentence and a non-zero exit, and writes nothing: the store is missing or holds no trained model; the output
# folder is inside the store (or holds it) or is not empty; the factor, the filter size, the preset, the labels or the format
# differ from the declared ones; the filter is not active on the model; the build lacks the export. Exit 0 only when the pdf
# exists at the declared size and the store is unchanged.

KIT443_PRE3 <- list(factor = "Factor1", top_n = 50L, preset = "double", labels = "gene", format = "pdf", width_mm = 177, height_mm = 150,
    tolerance_mm = 0.5, higher_in = "Sera", than = "RPMI", formula = "~ 0 + group + batch")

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

# The comparison rules of VAL-1074 Q2. The count is checked before the export, the settings after it.
kit443Pre3CheckCount <- function(n, declared = KIT443_PRE3) {
    if (!identical(as.integer(n), 1L)) {
        kit443Pre3Refuse(sprintf("%d comparisons match in both omics; exactly one is needed (%s higher than %s)", as.integer(n),
            declared$higher_in, declared$than))
    }
}

kit443Pre3CheckSettings <- function(settings, declared = KIT443_PRE3) {
    group <- function(x) sub("^group", "", as.character(x))
    if (!identical(group(settings$comparison$higher_in), declared$higher_in) || !identical(group(settings$comparison$than), declared$than)) {
        kit443Pre3Refuse(sprintf("the comparison is not %s higher than %s (found %s higher than %s)", declared$higher_in, declared$than,
            paste(group(settings$comparison$higher_in), collapse = " and "), paste(group(settings$comparison$than), collapse = " and ")))
    }
    squash <- function(x) gsub("\\s+", "", as.character(x %||% NA_character_))
    for (key in c("rna", "protein")) {
        found <- settings$layers[[key]]$model$formula
        if (!identical(squash(found), squash(declared$formula))) {
            kit443Pre3Refuse(sprintf("the %s model's formula is not %s (found %s)", key, declared$formula, paste(found %||% "none recorded")))
        }
    }
    invisible(TRUE)
}

# The `.integration-native-*` stores beside `store` (and `store` itself when it is one), with the marker's time.
kit443Pre3Stores <- function(parent) {
    dirs <- list.dirs(parent, recursive = FALSE, full.names = TRUE)
    dirs <- dirs[grepl("^[.]integration-native-", basename(dirs)) & file.exists(file.path(dirs, ".workflow-entities", "store.json"))]
    data.frame(path = dirs, created = file.mtime(file.path(dirs, ".workflow-entities", "store.json")), stringsAsFactors = FALSE)
}

kit443Pre3Aedt <- function(time) format(time, "%Y-%m-%d %H:%M:%S %Z", tz = "Australia/Sydney")

# A copy of a store opened for reading; NULL for the manager when it cannot be opened.
kit443Pre3Open <- function(store, scratch, fn) {
    dir.create(scratch, recursive = TRUE)
    if (!all(file.copy(file.path(store, ".workflow-entities"), scratch, recursive = TRUE))) kit443Pre3Refuse("the store could not be copied for reading")
    identity <- fn("readSavedStoreIdentity")(file.path(scratch, ".workflow-entities", "store.json"))
    fn("newWorkflowStateOwner")(fn("newWorkflowEntityStore")(scratch, identity$project_id, identity$workflow_id), reopen = TRUE)
}

# The list of stores for a refusal: path, created time (AEDT) and the model's entity id (NA when it cannot be read).
kit443Pre3Listing <- function(stores, fn) {
    ids <- vapply(stores$path, function(path) tryCatch({
        scratch <- tempfile("kit443-pre3-list-")
        on.exit(unlink(scratch, recursive = TRUE))
        manager <- kit443Pre3Open(path, scratch, fn)
        on.exit(fn("closeWorkflowStateOwner")(manager), add = TRUE, after = FALSE)
        manager$.context$snapshot$exports[[get("INTEGRATION_MODEL_OPERATION", envir = asNamespace("MultiScholaR"))]]$reference$entity_id %||% "no model"
    }, error = function(e) NA_character_), "")
    paste(sprintf("%s (created %s, model %s)", stores$path, kit443Pre3Aedt(stores$created), ids), collapse = "; ")
}

kit443Pre3Run <- function(args, script = NULL) {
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
    held <- if (dir.exists(store) && !file.exists(marker)) kit443Pre3Stores(store) else NULL
    if (!dir.exists(store) || (!file.exists(marker) && !nrow(held))) {
        kit443Pre3Refuse(sprintf("there is no saved integration store at '%s' (no .workflow-entities/store.json); nothing was written", a$store))
    }
    out_parent <- dirname(a$out)
    if (!dir.exists(out_parent)) kit443Pre3Refuse(sprintf("the folder '%s' that should hold the output does not exist", out_parent))
    out <- file.path(normalizePath(out_parent, mustWork = TRUE), basename(a$out))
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

    # a folder that holds stores is never searched silently: the owner passes one (created time and model id are listed)
    if (!is.null(held) && nrow(held)) {
        kit443Pre3Refuse(sprintf("'%s' holds %d integration stores; pass the one to use as --store: %s", a$store, nrow(held),
            kit443Pre3Listing(held[order(held$created, decreasing = TRUE), , drop = FALSE], fn)))
    }
    siblings <- kit443Pre3Stores(dirname(store))
    created <- file.mtime(marker)
    if (grepl("^[.]integration-native-", basename(store)) && any(siblings$created > created)) {
        kit443Pre3Refuse(sprintf("a newer integration store exists beside '%s' (a later import); pass the intended one explicitly. Stores: %s", basename(store),
            kit443Pre3Listing(siblings[order(siblings$created, decreasing = TRUE), , drop = FALSE], fn)))
    }

    # the store, read only: hashed here, then a copy is opened and checked against the hashes
    before <- kit443Pre3Hashes(file.path(store, ".workflow-entities"))
    scratch <- tempfile("kit443-pre3-")
    dir.create(scratch, recursive = TRUE)
    on.exit(unlink(scratch, recursive = TRUE), add = TRUE)
    copy_root <- file.path(scratch, "store")
    manager <- kit443Pre3Open(store, copy_root, fn)
    opened <- TRUE
    close_manager <- function() if (opened) { fn("closeWorkflowStateOwner")(manager); opened <<- FALSE }
    on.exit(close_manager(), add = TRUE, after = FALSE)
    if (!identical(kit443Pre3Hashes(file.path(copy_root, ".workflow-entities"))[c("path", "bytes", "sha256")], before[c("path", "bytes", "sha256")])) {
        kit443Pre3Refuse("the copy of the store differs from the original (before opening); nothing was used")
    }
    export <- manager$.context$snapshot$exports[[get("INTEGRATION_MODEL_OPERATION", envir = ns)]]
    if (is.null(export)) {
        kit443Pre3Refuse("the store holds no trained integration model; train it in the app first (this script never trains a second model)")
    }
    # first lines of the output: the store and its model, to match against the app
    cat(sprintf("Store: %s\nStore created (AEDT): %s\nModel id: %s\n", store, kit443Pre3Aedt(created), export$reference$entity_id))
    product <- fn("withWorkflowStateScope")(manager, function() fn("hydrateSavedWorkflowEntity")(manager$.context$store, export$reference)$value)
    layers <- fn("integrationCoregulationLayers")(manager)
    kit443Pre3CheckCount(nrow(fn("integrationCoregulationComparisons")(layers)), declared)
    model <- fn("integrationCoregulationModel")(manager, product, current = TRUE)
    result <- fn("integrationCoregulation")(layers, model = model, factor = declared$factor, top_n = declared$top_n)
    kit443Pre3CheckSettings(result$settings, declared)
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
    identity <- tryCatch(fn("workflowSoftwareIdentity")(), error = function(e) list())
    script_file <- script %||% sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
    checkout <- if (!is.null(a$source)) tryCatch(trimws(system2("git", c("-C", shQuote(a$source), "rev-parse", "HEAD"), stdout = TRUE, stderr = FALSE)),
        error = function(e) NA_character_, warning = function(e) NA_character_)
    parameters <- tryCatch(paste(names(export$parameters), vapply(export$parameters, function(x) paste(format(x), collapse = ","), ""),
        sep = "=", collapse = "; "), error = function(e) NA_character_)
    record <- c(store = store, store_created_aedt = kit443Pre3Aedt(created), stores_beside = nrow(siblings),
        comparison = sprintf("%s higher than %s; %s", declared$higher_in, declared$than, declared$formula),
        run_time_aedt = kit443Pre3Aedt(Sys.time()), script_sha256 = if (length(script_file) && !is.na(script_file) && file.exists(script_file))
            digest::digest(script_file, algo = "sha256", file = TRUE) else NA_character_,
        source_commit = identity$source_commit %||% NA_character_, build = identity$build %||% NA_character_,
        loaded_from = if (is.null(a$source)) "installed" else normalizePath(a$source), source_checkout_commit = if (length(checkout) == 1L) checkout else NA_character_,
        r_home = R.home(), bundle = Sys.getenv("MSR_BUNDLE", NA_character_), model_parameters = parameters,
        factor = declared$factor, top_n = declared$top_n, preset = declared$preset, labels = declared$labels,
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
