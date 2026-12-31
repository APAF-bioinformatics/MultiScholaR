# Native DIA sessions reuse committed checkpoint files; they never serialize history.

#' KIT-044: the R fallback for the three GNU tar uses of the native session (`--version`, `--create` from
#' `--directory`/`--files-from` pairs into `output_path`, `--extract` into `--directory`). Creation stages the
#' members under one directory (copies) and writes an uncompressed ustar archive with
#' `utils::tar(tar = "internal")` (long names through the GNU extension, files up to 8 GiB); extraction uses
#' `utils::untar(tar = "internal")` into the caller's fresh private directory after `inspectDIANativeArchive` has
#' refused anything but regular files. Listing is `readDIANativeTarEntriesR`.
#' @noRd
runDIANativeTarR <- function(arguments, log_path, output_path = NULL) {
    mode <- arguments[[1L]]
    if (identical(mode, "--version")) return("tar (R internal ustar fallback, KIT-044)")
    if (identical(mode, "--create")) {
        if (is.null(output_path)) cli::cli_abort("native archive creation needs an output path", class = "saved_entity_invalid")
        directories <- arguments[which(arguments == "--directory") + 1L]
        lists <- arguments[which(arguments == "--files-from") + 1L]
        if (!length(directories) || length(directories) != length(lists))
            cli::cli_abort("native archive creation arguments are invalid", class = "saved_entity_invalid")
        read_members <- function(path) {
            raw <- readBin(path, "raw", file.size(path))
            parts <- split(raw, cumsum(raw == as.raw(0)) - (raw == as.raw(0)))
            members <- vapply(parts, function(x) rawToChar(x[x != as.raw(0)]), character(1), USE.NAMES = FALSE)
            members[nzchar(members)]
        }
        # KIT-052 (KIT-134 run 44379470655): the members are staged under tempdir(), not beside the archive in the
        # export's request folder (`<source>/.workflow-export/native-export-<12>/`), where a DA entity's member path was
        # 195 characters after the project root and could not be copied on Windows with long paths disabled.
        # KIT-131: in a worker, not under its request-owned temporary folder (`workflowShortScratchRoot`).
        staging <- tempfile("archive-stage-", tmpdir = workflowShortScratchRoot())
        if (!dir.create(staging, mode = "0700")) cli::cli_abort("cannot stage the native archive", class = "saved_entity_write")
        on.exit(unlink(path.expand(as.character(staging)), recursive = TRUE, expand = FALSE), add = TRUE)
        members <- character()
        for (i in seq_along(directories)) for (member in read_members(lists[[i]])) {
            source <- file.path(directories[[i]], member)
            target <- file.path(staging, member)
            if (!file.exists(source) || isTRUE(file.info(source)$isdir)) cli::cli_abort("native archive member is missing", class = "saved_entity_missing")
            if (!dir.exists(dirname(target)) && !dir.create(dirname(target), recursive = TRUE)) cli::cli_abort("cannot stage the native archive", class = "saved_entity_write")
            # Copies, not hard links: a link changes the source's status time and the packaging identity check
            # (`workflowTableFileIdentity`) would read it as a change.
            # KIT-131: a member not copied is named, with its length (`checkWorkflowFigureFiles`).
            if (!isTRUE(file.copy(source, target, overwrite = FALSE, copy.date = FALSE))) checkWorkflowFigureFiles(target,
                "a file of the session archive could not be copied into its staging folder", class = "saved_entity_write", copied = FALSE)
            members <- c(members, member)
        }
        previous <- setwd(staging)
        # KIT-156 (D-1): restored before the staging folder is removed (`after = FALSE`); Windows cannot remove the
        # current directory and left every staged copy in TMP.
        on.exit(setwd(previous), add = TRUE, after = FALSE)
        status <- utils::tar(output_path, files = members, compression = "none", tar = "internal")
        if (!identical(as.integer(status), 0L) && !is.null(status) && !isTRUE(status == 0)) cli::cli_abort("native archive creation failed", class = "saved_entity_write")
        return(character())
    }
    if (identical(mode, "--extract")) {
        archive <- arguments[which(arguments == "--file") + 1L]
        directory <- arguments[which(arguments == "--directory") + 1L]
        if (length(archive) != 1L || length(directory) != 1L) cli::cli_abort("native archive extraction arguments are invalid", class = "saved_entity_invalid")
        status <- utils::untar(archive, exdir = directory, tar = "internal")
        if (!identical(as.integer(status), 0L)) cli::cli_abort("native archive extraction failed", class = "saved_entity_write")
        return(character())
    }
    cli::cli_abort("unsupported native archive operation without GNU tar", class = "saved_entity_unsupported")
}

#' KIT-044: the archive's entries read from its headers in R (ustar and the GNU long-name and pax extensions): names
#' and sizes of regular files; any other entry type is refused as the GNU listing path refuses it. The other members are
#' skipped with `seek`, so one member is read from a large archive at once.
#' @param member NULL, or the name of the one member to read.
#' @return Named numeric sizes; with `member`, `list(bytes, mtime)` of it, or NULL when the archive does not hold it.
#' @noRd
readDIANativeTarEntriesR <- function(path, member = NULL) {
    con <- file(path, "rb")
    on.exit(close(con), add = TRUE)
    text <- function(bytes) rawToChar(bytes[bytes != as.raw(0)])
    octal <- function(bytes) {
        if (length(bytes) && bytes[[1L]] >= as.raw(0x80)) cli::cli_abort("unsupported native archive size encoding", class = "saved_entity_path")
        # As a double: `strtoi` gives NA from 2 GiB, and a header holds up to 8 GiB.
        digits <- trimws(text(bytes))
        if (!grepl("^[0-7]+$", digits)) cli::cli_abort("unsupported native archive entry size", class = "saved_entity_path")
        value <- utf8ToInt(digits) - utf8ToInt("0")
        sum(value * 8^(rev(seq_along(value)) - 1))
    }
    entries <- list(); long_name <- NULL; pax <- list()
    repeat {
        header <- readBin(con, "raw", 512L)
        if (length(header) < 512L || all(header == as.raw(0))) break
        name <- text(header[1:100]); size <- octal(header[125:136]); type <- if (header[[157L]] == as.raw(0)) "0" else rawToChar(header[157L])
        magic <- text(header[258:263]); prefix <- text(header[346:500])
        if (startsWith(magic, "ustar") && nzchar(prefix)) name <- paste0(prefix, "/", name)
        blocks <- ceiling(size / 512)
        if (type %in% c("L", "x", "g")) {
            data <- readBin(con, "raw", blocks * 512L)
            payload <- data[seq_len(size)]
            if (type == "L") long_name <- text(payload)
            if (type == "x") for (record in strsplit(rawToChar(payload), "\n", fixed = TRUE)[[1L]]) {
                fields <- regmatches(record, regexec("^[0-9]+ ([^=]+)=(.*)$", record))[[1L]]
                if (length(fields) == 3L) pax[[fields[[2L]]]] <- fields[[3L]]
            }
            next
        }
        if (!is.null(long_name)) { name <- long_name; long_name <- NULL }
        if (!is.null(pax$path)) name <- pax$path
        if (!is.null(pax$size)) { size <- as.numeric(pax$size); blocks <- ceiling(size / 512) }
        pax <- list()
        if (!identical(type, "0")) cli::cli_abort("unsupported native archive entry type", class = "saved_entity_path")
        if (identical(name, member)) return(list(bytes = readBin(con, "raw", size),
            mtime = .POSIXct(octal(header[137:148]))))
        entries[[length(entries) + 1L]] <- list(name = name, size = size)
        if (blocks > 0) seek(con, blocks * 512L, origin = "current")
    }
    if (!is.null(member)) return(NULL)
    if (!length(entries)) cli::cli_abort("unsupported native archive entry type", class = "saved_entity_path")
    stats::setNames(vapply(entries, `[[`, numeric(1), "size"), vapply(entries, `[[`, character(1), "name"))
}

#' Run a bounded native-export I/O pipeline, preserving every process failure.
#' @param commands List of argument vectors; paths are quoted, never shell code.
#' @param log_path Request-owned diagnostic file.
#' @return Small command output (a SHA-256 line or no output).
#' @noRd
runDIANativeIO <- function(commands, log_path) {
    # KIT-044: a capability, not a platform test; every caller selects an R fallback when bash or a tool is absent.
    shell <- workflowToolPath("bash")
    if (!nzchar(shell)) {
        cli::cli_abort("native export I/O requires bash", class = "saved_entity_unsupported")
    }
    pipeline <- vapply(commands, \(arguments) {
        command <- if (arguments[[1L]] %in% c("dd", "sha256sum", "sync", "tar", "cp")) workflowToolPath(arguments[[1L]]) else unname(Sys.which(arguments[[1L]]))
        if (!nzchar(command)) {
            cli::cli_abort("native export I/O command is unavailable", class = "saved_entity_unsupported")
        }
        paste(shQuote(c(command, arguments[-1L])), collapse = " ")
    }, character(1))
    # pipefail is essential: a successful hasher/writer cannot hide a failed reader.
    output <- suppressWarnings(system2(shell, c("--noprofile", "--norc", "-o", "pipefail",
        "-c", shQuote(paste(pipeline, collapse = " | "))), stdout = TRUE, stderr = log_path,
        env = c("LC_ALL=C", "TAR_OPTIONS=")))
    if (!file.exists(log_path) || file.size(log_path) > 67108864) {
        cli::cli_abort("native I/O log exceeds metadata limits", class = "saved_entity_limit")
    }
    if (!is.null(attr(output, "status"))) {
        cli::cli_abort(paste("native export I/O failed:",
            paste(utils::head(readLines(log_path, warn = FALSE), 10L), collapse = "\n")),
            class = "saved_entity_write")
    }
    output
}

#' Snapshot an owned file using copy-on-write when the filesystem supports it.
#' @param source Validated regular input file.
#' @param destination Fresh path in the caller's private staging directory.
#' @param log_path Request-owned bounded command log.
#' @return NULL invisibly; callers independently verify content before publication.
#' @noRd
snapshotWorkflowFile <- function(source, destination, log_path) {
    before <- workflowTableFileIdentity(source)
    destination_link <- Sys.readlink(destination)
    if (file.exists(destination) || !is.na(destination_link) && nzchar(destination_link)) {
        cli::cli_abort("snapshot destination exists", class = "saved_entity_conflict")
    }
    # GNU cp falls back to a regular copy; a reflink is independent of subsequent
    # source writes, unlike a hard link. Existing publication hash checks remain.
    # KIT-044: without GNU cp (or bash) R copies the bytes (`file.copy`, never overwriting); the same checks follow.
    if (workflowToolsAvailable(c("bash", "cp"))) {
        runDIANativeIO(list(c("cp", "--reflink=auto", "--no-clobber", "--",
            source, destination)), log_path)
    } else if (!isTRUE(file.copy(source, destination, overwrite = FALSE, copy.date = FALSE))) {
        # KIT-052: named, with the path's length on Windows (a copy into the export's request folder fails there from 260
        # characters with long paths disabled).
        checkWorkflowFigureFiles(destination, "a file of the session archive could not be copied into its staging folder",
            class = "saved_entity_write", copied = FALSE)
    }
    if (!identical(before, workflowTableFileIdentity(source))) {
        cli::cli_abort("snapshot source changed", class = "saved_entity_corrupt")
    }
    syncWorkflowExportPaths(destination, dirname(destination))
    invisible(NULL)
}

#' Release clean cached pages of explicit validated export inputs, not their files.
#' @param paths Regular files already validated by the export owner.
#' @param log_path Request-owned diagnostic file.
#' @return NULL invisibly; no global cache operation or file deletion.
#' @noRd
releaseDIANativeFileCache <- function(paths, log_path) {
    releaseWorkflowFileCache(paths, log_path)
}

#' Release clean pages of explicit owned files across workflow adapters.
#' @param paths Closed regular files; never a global cache target.
#' @param log_path Existing owner-controlled bounded I/O log.
#' @return NULL invisibly.
#' @noRd
releaseWorkflowFileCache <- function(paths, log_path) {
    for (path in unique(paths)) {
        info <- file.info(path)
        if (is.na(info$size) || isTRUE(info$isdir) || nzchar(Sys.readlink(path))) {
            cli::cli_abort("invalid native cache-release file", class = "saved_entity_path")
        }
        if (info$size < 4194304) next
        # KIT-044: cache release is advice; without GNU dd (or bash) nothing is done (contract `cache_release = none`).
        if (!workflowToolsAvailable(c("bash", "dd"))) next
        runDIANativeIO(list(c("dd", paste0("if=", path), "iflag=nocache", "count=0",
            "status=none")), log_path)
    }
    invisible(NULL)
}

#' Run the supported streaming archive tool with bounded diagnostic output.
#' @param arguments Fixed tar arguments, each quoted separately.
#' @param log_path Request-owned command log.
#' @param output_path Optional owned archive written through a bounded cache-dropping stream.
#' @return Command output, bounded by the existing metadata ceiling.
#' @noRd
runDIANativeTar <- function(arguments, log_path, output_path = NULL) {
    # KIT-044: GNU tar (with bash and dd for the streamed write) where present; otherwise R's internal tar under the
    # `ustar_internal` contract (`runDIANativeTarR`): the member hashes in the manifest are the archive's contract, the
    # archive bytes are not reproducible under either writer.
    if (!workflowToolsAvailable(c("bash", "dd", "tar"))) return(runDIANativeTarR(arguments, log_path, output_path))
    command <- workflowToolPath("tar")
    if (!is.null(output_path)) {
        # Synchronous 4 MiB writes make pages clean before dd advises eviction.
        # This is an uncompressed byte stream: the native PAX format is unchanged.
        return(runDIANativeIO(list(c(command, arguments), c("dd", paste0("of=", output_path),
            "bs=4M", "iflag=fullblock", "oflag=dsync,nocache", "status=none")), log_path))
    }
    status <- system2(command, shQuote(arguments), stdout = log_path, stderr = log_path,
        env = c("LC_ALL=C", "TAR_OPTIONS="))
    if (!file.exists(log_path) || file.size(log_path) > 67108864) {
        cli::cli_abort("native archive log exceeds metadata limits", class = "saved_entity_limit")
    }
    output <- readLines(log_path, warn = FALSE)
    if (!identical(status, 0L)) {
        cli::cli_abort(paste("native archive command failed:",
            paste(utils::head(output, 10L), collapse = "\n")), class = "saved_entity_write")
    }
    output
}

#' Accept only the native archive's fixed regular-file layout.
#' @param names Archive-relative member paths, never shell expressions.
#' @return TRUE invisibly; aliases/traversal/duplicates are rejected.
#' @noRd
checkDIANativeMemberNames <- function(names) {
    pattern <- paste0("^(manifest\\.json|session-references\\.rds|",
        "\\.workflow-entities/(store\\.json|dia-state-head\\.rds|",
        "entities/[A-Za-z0-9_-]{1,80}/(commit\\.json|descriptor\\.rds|",
        "payload\\.(rds|qs2|parquet)))|files/[a-f0-9]{64})$")
    if (!is.character(names) || !length(names) || length(names) > 40004L ||
        anyNA(names) || anyDuplicated(names) || any(!grepl(pattern, names))) {
        cli::cli_abort("invalid native archive member paths", class = "saved_entity_path")
    }
    invisible(TRUE)
}

#' Inspect every archive member before extraction into a private directory.
#' @param path Native uncompressed archive.
#' @param directory Existing request-owned inspection directory.
#' @return Member names and declared sizes; no payload is decoded.
#' @noRd
inspectDIANativeArchive <- function(path, directory) {
    info <- file.info(path)
    if (!file.exists(path) || isTRUE(info$isdir) || is.na(info$size) || info$size < 1024) {
        cli::cli_abort("native archive is missing or incomplete", class = "saved_entity_missing")
    }
    if (workflowToolsAvailable(c("bash", "dd", "tar"))) {
        lines <- runDIANativeTar(c("--list", "--verbose", "--full-time", "--numeric-owner",
            "--quoting-style=escape", "--force-local", "--file", path),
            file.path(directory, "archive-list.log"))
        # Only ordinary files are supported: links, devices and directories are not
        # emitted by our writer and cannot be smuggled into a project on import.
        pattern <- paste0("^-[rwxStTs-]{9}[[:space:]]+[0-9]+/[0-9]+[[:space:]]+",
            "([0-9]+)[[:space:]]+[0-9]{4}-[0-9]{2}-[0-9]{2}[[:space:]]+",
            "[0-9:.]+[[:space:]]+(.+)$")
        matches <- regmatches(lines, regexec(pattern, lines))
        if (!length(matches) || any(lengths(matches) != 3L)) {
            cli::cli_abort("unsupported native archive entry type", class = "saved_entity_path")
        }
        names <- vapply(matches, `[[`, character(1), 3L)
        sizes <- as.numeric(vapply(matches, `[[`, character(1), 2L))
    } else {
        # KIT-044: the same contract from the headers read in R (regular files only).
        entries <- readDIANativeTarEntriesR(path)
        names <- names(entries)
        sizes <- unname(entries)
    }
    checkDIANativeMemberNames(names)
    if (any(!is.finite(sizes) | sizes < 0) || sum(sizes) > info$size ||
        !all(c("manifest.json", "session-references.rds", ".workflow-entities/store.json",
            ".workflow-entities/dia-state-head.rds") %in% names) ||
        any(sizes[names %in% c("manifest.json", "session-references.rds")] > 67108864)) {
        cli::cli_abort("native archive sizes or required entries differ", class = "saved_entity_corrupt")
    }
    stats::setNames(sizes, names)
}

#' Collect explicit descriptor roots without visiting any scientific payload.
#' @param value Snapshot/reference metadata only.
#' @param references Existing identity-keyed descriptor list.
#' @return Distinct descriptors, preserving aliases by immutable identity.
#' @noRd
collectWorkflowNativeReferences <- function(value, references = list()) {
    found <- new.env(hash = TRUE, parent = emptyenv())
    count <- 0L
    visit <- function(node, depth = 0L) {
        if (depth > 16L) cli::cli_abort("native reference nesting exceeds limits", class = "saved_entity_limit")
        if (isSavedWorkflowReference(node)) {
            previous <- get0(node$entity_id, found, inherits = FALSE)
            if (!is.null(previous) && !identical(previous, node)) {
                cli::cli_abort("conflicting native session references", class = "saved_entity_conflict")
            }
            if (is.null(previous)) count <<- count + 1L
            if (count > 10000L) cli::cli_abort("native references exceed registry limits", class = "saved_entity_limit")
            assign(node$entity_id, node, found)
        } else if (is.list(node) && !is.object(node)) {
            for (item in node) visit(item, depth + 1L)
        } else if (is.object(node) || !is.atomic(node) && !is.null(node)) {
            cli::cli_abort("native reference roots contain a live payload", class = "saved_entity_invalid")
        }
    }
    visit(references)
    visit(value)
    references <- as.list(found, all.names = TRUE)
    if (as.numeric(object.size(references)) > 67108864) {
        cli::cli_abort("native references exceed registry limits", class = "saved_entity_limit")
    }
    references
}

#' DIA name of `collectWorkflowNativeReferences` (KIT-074): the alias the proteomics modules, the harness and the tests keep.
#' @param ... The arguments of `collectWorkflowNativeReferences`.
#' @return What `collectWorkflowNativeReferences` returns.
#' @noRd
collectDIANativeReferences <- collectWorkflowNativeReferences

#' Bind one regular owned file's bytes and fingerprint to an archive path.
#' @param path Existing file.
#' @param log_path Optional export-owned log; enables drop-behind streaming hashing.
#' @return Bounded inventory entry.
#' @noRd
describeDIANativeFile <- function(path, log_path = NULL) {
    identity <- workflowTableFileIdentity(path)
    link <- Sys.readlink(path)
    if (isTRUE(file.info(path)$isdir) || !is.na(link) && nzchar(link)) {
        cli::cli_abort("native archive sources must be regular owned files", class = "saved_entity_path")
    }
    hash <- hashWorkflowFile(path, log_path)
    if (!identical(identity, workflowTableFileIdentity(path))) {
        cli::cli_abort("native archive source changed during validation", class = "saved_entity_corrupt")
    }
    list(bytes = as.numeric(identity$size), sha256 = hash)
}

#' Build one native archive from a frozen head and committed immutable files.
#' @param manager Current DIA adapter.
#' @param metadata_reference Previously persisted metadata-only session value.
#' @param extra_references Required GUI-owned references outside the history head.
#' @param dependencies Named source/relative-destination file specifications.
#' @param paths Existing export request paths.
#' @param request Fixed request identity, head and timestamp.
#' @return Durable outputs-pending journal; no scientific object is hydrated.
#' @noRd
stageDIANativeSession <- function(manager, metadata_reference, extra_references,
    dependencies, paths, request) {
    context <- manager$.context
    store <- context$store
    checkWorkflowEntityStore(store)
    if (store$open_resources != 0L || !identical(context$head$entity_id, request$generation)) {
        cli::cli_abort("native export head changed or resources remain open", class = "saved_entity_scope")
    }
    references <- expandWorkflowTableReferences(store, collectDIANativeReferences(list(context$snapshot, context$head,
        metadata_reference, extra_references)))
    inventory <- list()
    store_members <- character()
    identities <- list()
    io_log <- file.path(paths$request_dir, "native-io.log")
    for (reference in references) {
        validateSavedWorkflowReference(store, reference)
        releaseDIANativeFileCache(file.path(store$directory, reference$payload$relative_path), io_log)
        relative <- c(file.path(dirname(reference$payload$relative_path), c("descriptor.rds", "commit.json")),
            reference$payload$relative_path)
        for (member in relative) {
            path <- file.path(store$directory, member)
            archive_name <- paste0(".workflow-entities/", member)
            # Payload validation already computed this fingerprint. Descriptor
            # and commit files are small, independent archived files.
            inventory[[archive_name]] <- if (identical(member, reference$payload$relative_path))
                list(bytes = reference$payload$bytes, sha256 = reference$payload$sha256) else
                    describeDIANativeFile(path)
            identities[[path]] <- workflowTableFileIdentity(path)
            store_members <- c(store_members, archive_name)
        }
    }
    staged_store <- file.path(paths$request_dir, ".workflow-entities")
    if (!dir.exists(staged_store) && !dir.create(staged_store)) {
        cli::cli_abort("cannot stage native session metadata", class = "saved_entity_write")
    }
    jsonlite::write_json(store$identity, file.path(staged_store, "store.json"), auto_unbox = TRUE)
    saveRDS(context$head, file.path(staged_store, "dia-state-head.rds"), version = 3)
    roots <- list(metadata = metadata_reference, extra = extra_references)
    saveRDS(roots, file.path(paths$request_dir, "session-references.rds"), version = 3)
    stage_members <- c(".workflow-entities/store.json", ".workflow-entities/dia-state-head.rds",
        "session-references.rds")
    if (!is.list(dependencies) || length(dependencies) > store$max_entries ||
        length(dependencies) && (is.null(names(dependencies)) || anyDuplicated(names(dependencies)))) {
        cli::cli_abort("invalid native dependency map", class = "saved_entity_invalid")
    }
    dependency_map <- list()
    for (name in names(dependencies)) {
        spec <- dependencies[[name]]
        checkSavedEntityString(name, "dependency name")
        checkSavedEntityPath(store, spec$destination)
        description <- describeDIANativeFile(spec$source, io_log)
        if (!is.null(spec$sha256) && (!identical(description$sha256, spec$sha256) ||
            !isTRUE(description$bytes == spec$bytes))) {
            cli::cli_abort("scientific execution dependency changed", class = "saved_entity_corrupt")
        }
        member <- paste0("files/", description$sha256)
        destination <- file.path(paths$request_dir, member)
        if (!dir.exists(dirname(destination))) dir.create(dirname(destination))
        if (!file.exists(destination)) {
            snapshotWorkflowFile(spec$source, destination, io_log)
        }
        if (!identical(describeDIANativeFile(destination, io_log), description)) {
            cli::cli_abort("native dependency copy differs", class = "saved_entity_corrupt")
        }
        inventory[[member]] <- description
        identities[[destination]] <- workflowTableFileIdentity(destination)
        dependency_map[[name]] <- list(member = member, destination = spec$destination,
            source_provenance = spec$source_provenance %||% spec$source)
        stage_members <- union(stage_members, member)
    }
    for (member in setdiff(stage_members, names(inventory))) inventory[[member]] <-
        describeDIANativeFile(file.path(paths$request_dir, member), io_log)
    checkDIANativeMemberNames(c("manifest.json", names(inventory)))
    # KIT-020 audit F-07: the store's workflow identity is the one source of the manifest's type (the manager's
    # own field is the fresh default until an import sets it, and is not consulted).
    manifest <- list(schema = if (usesDIAReferenceStates(manager)) "multischolar.dia_native_session.v3" else
        "multischolar.dia_native_session.v1", request_id = request$request_id,
        generation = request$generation, workflow = store$identity$workflow_id,
        route = workflowRouteForType(store$identity$workflow_id), identity = store$identity,
        software = as.character(utils::packageVersion("MultiScholaR")),
        dependencies = dependency_map, files = inventory,
        # which project wrote the file, so that loading it elsewhere can be asked about first
        origin = list(project = sessionProjectName(paths$root), saved = format(Sys.time(), "%Y-%m-%d %H:%M")))
    jsonlite::write_json(manifest, file.path(paths$request_dir, "manifest.json"),
        auto_unbox = TRUE, pretty = TRUE, null = "null", digits = NA)
    writeBin(store_members, file.path(paths$request_dir, "store-members.nul"))
    writeBin(c("manifest.json", stage_members), file.path(paths$request_dir, "stage-members.nul"))
    archive <- file.path(paths$request_dir, "session.msdia.tar")
    workflowExportBoundary("before_native_archive")
    runDIANativeTar(c("--create", "--format=pax", "--no-recursion", "--hard-dereference",
        "--force-local", "--file", "-", "--null", "--directory", dirname(store$directory),
        "--files-from", file.path(paths$request_dir, "store-members.nul"),
        "--directory", paths$request_dir,
        "--files-from", file.path(paths$request_dir, "stage-members.nul")),
        file.path(paths$request_dir, "archive-create.log"), output_path = archive)
    for (path in names(identities)) if (!identical(identities[[path]], workflowTableFileIdentity(path))) {
        cli::cli_abort("native source changed during packaging", class = "saved_entity_corrupt")
    }
    releaseDIANativeFileCache(names(identities), io_log)
    checkWorkflowEntityStore(store)
    if (!identical(context$head$entity_id, request$generation)) {
        cli::cli_abort("native export generation changed", class = "saved_entity_scope")
    }
    listed <- inspectDIANativeArchive(archive, paths$request_dir)
    if (!setequal(names(listed), c("manifest.json", names(inventory)))) {
        cli::cli_abort("native archive inventory differs", class = "saved_entity_corrupt")
    }
    description <- describeDIANativeFile(archive, io_log)
    journal <- request
    journal$archive_bytes <- description$bytes
    journal$archive_sha256 <- description$sha256
    journal$staged_archive <- archive
    syncWorkflowExportPaths(c(archive, paths$request_dir), paths$root)
    writeWorkflowExportJournal(paths, journal)
    workflowExportBoundary("after_native_archive")
    journal
}

#' Read a bounded journal for native-only publication/recovery.
#' @param paths Request paths produced by workflowExportPaths.
#' @return Validated outputs-pending or complete native journal.
#' @noRd
readDIANativeJournal <- function(paths) {
    path <- file.path(paths$request_dir, "journal.json")
    if (!file.exists(path) || file.size(path) > 67108864) {
        cli::cli_abort("native export journal is missing or oversized", class = "saved_entity_corrupt")
    }
    journal <- jsonlite::read_json(path)
    if (!identical(journal$schema, "multischolar.dia_native_export.v1") ||
        !identical(journal$request_id, basename(paths$request_dir)) ||
        !journal$status %in% c("outputs_pending", "complete") ||
        !is.character(journal$generation) || !grepl("^[a-f0-9]{64}$", journal$generation) ||
        !identical(journal$archive_name, paste0("filtered_session_", journal$timestamp, "_",
            journal$request_id, ".msdia.tar"))) {
        cli::cli_abort("native export journal differs from request", class = "saved_entity_corrupt")
    }
    journal
}

#' Publish one immutable native archive and its small latest pointer last.
#' @param paths Existing request paths.
#' @param owned_staged TRUE only immediately after staging in the same call.
#' @return Completed native publication receipt.
#' @noRd
publishDIANativeSession <- function(paths, owned_staged = FALSE) {
    journal <- readDIANativeJournal(paths)
    staged <- file.path(paths$request_dir, "session.msdia.tar")
    destination <- file.path(paths$root, journal$archive_name)
    io_log <- file.path(paths$request_dir, "native-io.log")
    if (is.null(journal$archive_sha256) || is.null(journal$archive_bytes)) {
        cli::cli_abort("native archive packaging is pending", class = "saved_entity_outputs_pending")
    }
    expected <- list(bytes = as.numeric(journal$archive_bytes), sha256 = journal$archive_sha256)
    if (!file.exists(destination)) {
        if (!file.exists(staged) || !isTRUE(as.numeric(file.size(staged)) == expected$bytes) ||
            !owned_staged && !identical(describeDIANativeFile(staged, io_log), expected)) {
            cli::cli_abort("staged native archive differs", class = "saved_entity_corrupt")
        }
        if (!file.rename(staged, destination)) {
            cli::cli_abort("native archive publication failed", class = "saved_entity_write")
        }
    } else if (!identical(describeDIANativeFile(destination, io_log), expected)) {
        cli::cli_abort("published native archive differs", class = "saved_entity_corrupt")
    }
    syncWorkflowExportPaths(c(destination, paths$root), paths$root)
    workflowExportBoundary("after_native_archive_publication")
    pointer <- list(schema = "multischolar.dia_native_latest.v1", status = "complete",
        request_id = journal$request_id, generation = journal$generation,
        archive = journal$archive_name, bytes = expected$bytes, sha256 = expected$sha256)
    completion <- file.path(paths$root, paste0("native_export_complete_", journal$request_id, ".json"))
    temporary <- file.path(paths$request_dir, "completion.json")
    jsonlite::write_json(pointer, temporary, auto_unbox = TRUE, pretty = TRUE)
    syncWorkflowExportPaths(temporary, paths$root)
    if (!file.rename(temporary, completion)) {
        cli::cli_abort("native completion publication failed", class = "saved_entity_write")
    }
    workflowExportBoundary("before_native_latest_publication")
    latest <- file.path(paths$root, "filtered_session_latest.json")
    temporary <- file.path(paths$request_dir, "latest.json")
    jsonlite::write_json(pointer, temporary, auto_unbox = TRUE, pretty = TRUE)
    syncWorkflowExportPaths(c(temporary, completion, paths$root), paths$root)
    if (!file.rename(temporary, latest)) {
        cli::cli_abort("native latest publication failed", class = "saved_entity_write")
    }
    syncWorkflowExportPaths(c(latest, paths$root), paths$root)
    workflowExportBoundary("before_native_completion_acknowledgement")
    journal$status <- "complete"
    journal$archive_path <- destination
    journal$latest_path <- latest
    journal$completion <- completion
    writeWorkflowExportJournal(paths, journal)
    journal
}

#' Find one interrupted publication for the unchanged live generation.
#' @param manager Current adapter.
#' @param output_dir Existing source/export directory.
#' @return Matching journal, or NULL; ambiguous recovery is refused.
#' @noRd
findDIANativePendingExport <- function(manager, output_dir) {
    root <- file.path(output_dir, ".workflow-export")
    if (!dir.exists(root)) return(NULL)
    entries <- list.dirs(root, recursive = FALSE, full.names = TRUE)
    if (length(entries) > 10000L) cli::cli_abort("export recovery index exceeds limits", class = "saved_entity_limit")
    matches <- list()
    for (directory in entries) {
        path <- file.path(directory, "journal.json")
        if (!file.exists(path)) next
        if (file.size(path) > 67108864) cli::cli_abort("export journal exceeds limits", class = "saved_entity_limit")
        journal <- jsonlite::read_json(path)
        if (identical(journal$schema, "multischolar.dia_native_export.v1") &&
            identical(journal$status, "outputs_pending") &&
            identical(journal$generation, manager$.context$head$entity_id) &&
            identical(journal$store_incarnation, manager$.context$store$identity$incarnation)) {
            matches[[length(matches) + 1L]] <- journal
        }
    }
    if (length(matches) > 1L) cli::cli_abort("ambiguous pending native exports", class = "saved_entity_conflict")
    if (length(matches)) matches[[1L]] else NULL
}

#' Save or resume a native DIA session without assembling its history.
#' @param manager Live DIA adapter.
#' @param metadata Explicit non-history session metadata; NULL on recovery.
#' @param output_dir Existing export destination.
#' @param extra_references Named additional GUI-owned descriptors.
#' @param dependencies Named source/destination file dependencies.
#' @param prepare_outputs Optional existing metadata-output callback.
#' @return Native publication receipt and metadata reference only.
#' @noRd
runDIANativeSessionExport <- function(manager, metadata, output_dir,
    extra_references = list(), dependencies = list(), prepare_outputs = NULL) {
    if (!inherits(manager, "DIAStateAdapter")) {
        cli::cli_abort("native export requires a DIA state owner", class = "saved_entity_scope")
    }
    assertDIAExportReady(manager, allow_action = "session-export")
    clearWorkflowPathFailure()
    context <- manager$.context
    checkWorkflowEntityStore(context$store)
    root <- normalizePath(output_dir, winslash = "/", mustWork = TRUE)
    request <- context$export_pending
    if (is.null(request)) request <- findDIANativePendingExport(manager, root)
    if (!is.null(request) && (!identical(request$schema, "multischolar.dia_native_export.v1") ||
        !identical(request$generation, context$head$entity_id) || !identical(request$root, root))) {
        cli::cli_abort("another export generation is pending", class = "saved_entity_outputs_pending")
    }
    if (is.null(request)) {
        if (!is.list(metadata) || any(c("r6_complete_states", "current_s4_object",
            "correlation_filtered_s4", "state_manager") %in% names(metadata))) {
            cli::cli_abort("native session metadata contains legacy history fields", class = "saved_entity_invalid")
        }
        # KIT-206 (SD-3): a declared file that is absent is refused before the request, its journal or the pending
        # export exist, so a failed export of this kind blocks no dependent action. A resumed request is unchanged.
        assertDIANativeDependenciesPresent(dependencies)
        if (!is.null(metadata$config_list)) metadata$config_list <-
            prepareDIAStateRecord(list(data = NULL, config = metadata$config_list))$config
        reference <- saveDIAStateValue(context, metadata, "native-session-metadata", codec = "rds")
        request <- list(schema = "multischolar.dia_native_export.v1", status = "outputs_pending",
            request_id = basename(tempfile("native-export-")), generation = context$head$entity_id,
            root = root, store_incarnation = context$store$identity$incarnation,
            timestamp = format(Sys.time(), "%Y%m%d_%H%M%S"), scientific_checkpoint_count = 0L)
        request$archive_name <- paste0("filtered_session_", request$timestamp, "_", request$request_id, ".msdia.tar")
        paths <- workflowExportPaths(root, request$request_id)
        # Keep descriptors in RDS so factors/integers retain their exact types;
        # the recovery journal contains only scalar control metadata.
        saveRDS(list(metadata = reference, extra = extra_references, dependencies = dependencies),
            file.path(paths$request_dir, "request-references.rds"), version = 3)
        request$references_sha256 <- digest::digest(file = file.path(paths$request_dir,
            "request-references.rds"), algo = "sha256")
        syncWorkflowExportPaths(file.path(paths$request_dir, "request-references.rds"), root)
        writeWorkflowExportJournal(paths, request)
    } else paths <- workflowExportPaths(root, request$request_id)
    context$export_pending <- request
    request <- readDIANativeJournal(paths)
    reference_path <- file.path(paths$request_dir, "request-references.rds")
    if (!file.exists(reference_path) || file.size(reference_path) > 67108864 ||
        !identical(digest::digest(file = reference_path, algo = "sha256"), request$references_sha256)) {
        cli::cli_abort("native recovery references differ", class = "saved_entity_corrupt")
    }
    roots <- readRDS(reference_path)
    if (is.function(prepare_outputs)) {
        prepare_outputs(resolveDIAStateValue(context, roots$metadata), request)
    }
    freshly_staged <- is.null(request$archive_sha256)
    if (freshly_staged) stageDIANativeSession(manager, roots$metadata, roots$extra,
        roots$dependencies, paths, request)
    publication <- publishDIANativeSession(paths, owned_staged = freshly_staged)
    context$owned_export <- c(publication, list(format = "native_v1", identity = context$store$identity,
        metadata_reference = roots$metadata, extra_references = roots$extra,
        archive_identity = workflowTableFileIdentity(publication$archive_path)))
    context$export_pending <- NULL
    list(publication = publication, metadata_reference = roots$metadata)
}

#' Convert old whole-state records at the explicit session-import boundary.
#' @param manager Imported native owner; the previous live project is still intact.
#' @return TRUE after one-record-at-a-time conversion and atomic head publication.
#' @noRd
convertDIANativeLegacyCheckpoints <- function(manager) {
    if (usesDIAReferenceStates(manager)) return(invisible(TRUE))
    context <- manager$.context
    snapshot <- context$snapshot
    for (name in names(snapshot$states)) {
        record <- materializeDIAStateRecord(context, snapshot$states[[name]])
        if (!is.null(record$data)) {
            if (!isS4(record$data)) cli::cli_abort("legacy checkpoint is not a scientific state",
                class = "saved_entity_corrupt")
            checkpoint <- checkpointDIAExecutionResult(manager, record$data)
            record$data <- checkpoint
            snapshot$states[[name]] <- saveDIAStateValue(context, record, name, codec = "rds")
            snapshot$component_dependencies[[name]] <- collectDIANativeReferences(list(
                checkpoint$components, checkpoint$support, checkpoint$products, checkpoint$dependencies))
            snapshot$sizes[[name]] <- list(rows = checkpoint$dimensions$rows,
                columns = length(checkpoint$dimensions$columns), note = "converted component dimensions")
            if (!is.null(checkpoint$metadata)) snapshot$state_metadata[[name]] <- checkpoint$metadata
        }
        record <- NULL
        context$working <- new.env(parent = emptyenv())
        gc(full = TRUE)
    }
    snapshot$reference_states <- TRUE
    publishDIAStateHead(context, snapshot)
    context$reference_states <- TRUE
    invisible(TRUE)
}

#' KIT-216 (VAL-175, item 6): an archive written before KIT-216 whose current state is a result (the proteomics
#' enrichment, written by the Summary's refresh) is converted in the new owner before its view is built: the head becomes
#' the table the DA manifest names as its source (exact), else KIT-212's table of a result head (`workflowDaTableState`,
#' the last assay-class state of the active history); the history is cut to that table; the enrichment record stays in
#' the states map as the product of that table when the DA's source is that table and it is one of the proteomics DA's
#' four states, else it is not attached. One head publication; the archive file is not modified.
#' @param manager The imported owner (reference states).
#' @return NULL when nothing was converted; otherwise the notice for the user (T1, VAL-41 draft).
#' @noRd
convertDIANativeEnrichmentHead <- function(manager) {
    if (!usesDIAReferenceStates(manager)) return(NULL)
    context <- manager$.context
    snapshot <- context$snapshot
    result_state <- snapshot$current_state
    head <- snapshot$states[[result_state]]
    record <- if (!is.null(head)) tryCatch(readComponentMetadata(manager, head), error = function(e) NULL)
    if (!isTRUE(record$data$class %in% workflowDeclaredClassNames("result"))) return(NULL)
    history <- as.character(unlist(snapshot$state_history))
    da <- if (isSavedWorkflowReference(snapshot$da_results)) resolveDIAStateValue(context, snapshot$da_results)
    table <- NULL
    for (state in history) if (identical(snapshot$states[[state]]$entity_id, da$source$entity_id)) table <- state
    from_da <- !is.null(table)
    if (!from_da) {
        reference <- withWorkflowStateScope(manager, function() workflowDaTableState(manager)$reference)
        for (state in history) if (identical(snapshot$states[[state]]$entity_id, reference$entity_id)) table <- state
    }
    if (is.null(table)) cli::cli_abort("the session file holds no table state", class = "saved_entity_corrupt")
    attached <- from_da && table %in% c("ruv_covariates", "normalized", "ruv_corrected", "correlation_filtered")
    snapshot$state_history <- snapshot$state_history[seq_len(match(table, history))]
    snapshot$current_state <- table
    snapshot$enrichment_results <- if (attached) list(state = result_state, source = snapshot$states[[table]],
        da_results = snapshot$da_results)
    snapshot <- truncateDIAStepProvenance(snapshot)
    publishDIAStateHead(context, snapshot)
    texts <- protSessionAfterEnrichmentTexts()
    if (attached) texts$converted else paste(texts$converted_head, texts$not_attached)
}

#' KIT-216's user texts (VAL-41 drafts; the owner sets the final wording; `docs/qa/workflow-execution/kit/kit-216/
#' wording.md`). Recorded divergence: plain words over conventions/R.md's "state the offending value" (as KIT-206).
#' @noRd
protSessionAfterEnrichmentTexts <- function() list(
    converted = paste("This session file was saved by an earlier version after the enrichment analysis. It opens at the",
        "table the enrichment was run on; the differential analysis and the enrichment results are kept."),
    converted_head = paste("This session file was saved by an earlier version after the enrichment analysis. It opens at",
        "the table the enrichment was run on."),
    not_attached = paste("The enrichment results could not be attached to that table and are not shown; run the",
        "enrichment again if you need them."),
    export_missing = paste("The session file was not updated by this save. The study parameters, the analysis record and",
        "the integration input were saved. 'Copy to Publication Directory' makes the session file, and names it on the",
        "page if it cannot."),
    export_stale = paste("The session file was not updated: the current table is not the one the last session export",
        "saved. The study parameters, the analysis record and the integration input were saved. 'Copy to Publication",
        "Directory' updates the session file, and names it on the page if it cannot."),
    export_design = paste("A session file cannot yet be made for a project started with 'Import Existing Design'. The",
        "study parameters, the analysis record and the integration input were saved."),
    not_a_table = paste("the current step '%s' is not a protein table, so it cannot be saved as a session file. Go back",
        "to the normalisation tab's result (press \"Undo last step\" in the Quality control tab), then export."),
    enrichment_da_stale = paste("The differential analysis these comparisons come from was run on an earlier step of the",
        "table: the table was changed or reverted, or the differential analysis was run again. Run the differential",
        "analysis on the current table, then run the enrichment."))

#' Open a validated native archive in a new private project directory.
#' @param path User-selected native archive; never an owned-generation shortcut.
#' @param project_root Existing destination project directory.
#' @return New manager, metadata and dependency map; previous session is untouched.
#' @noRd
openDIANativeSession <- function(path, project_root) {
    path <- normalizePath(path, winslash = "/", mustWork = TRUE)
    project_root <- normalizePath(project_root, winslash = "/", mustWork = TRUE)
    directory <- tempfile(".dia-native-import-", tmpdir = project_root)
    if (!dir.create(directory, mode = "0700")) {
        cli::cli_abort("cannot stage native import", class = "saved_entity_write")
    }
    listed <- inspectDIANativeArchive(path, directory)
    # Inspection forbids links/traversal before any extraction. Extraction is
    # confined to a newly created private directory, never an existing project.
    runDIANativeTar(c("--extract", "--force-local", "--no-same-owner", "--no-same-permissions",
        "--keep-old-files", "--file", path, "--directory", directory),
        file.path(directory, "archive-extract.log"))
    manifest <- jsonlite::read_json(file.path(directory, "manifest.json"))
    if (!manifest$schema %in% c("multischolar.dia_native_session.v1", "multischolar.dia_native_session.v2", "multischolar.dia_native_session.v3") ||
        !is.character(manifest$workflow) || !manifest$workflow %in% names(workflowRoutesByType()) ||
        !identical(manifest$route, workflowRoutesByType()[[manifest$workflow]]) ||
        !is.list(manifest$files) || !setequal(names(listed), c("manifest.json", names(manifest$files)))) {
        cli::cli_abort("native session manifest is invalid", class = "saved_entity_corrupt")
    }
    for (member in names(manifest$files)) {
        actual <- describeDIANativeFile(file.path(directory, member))
        expected <- manifest$files[[member]]
        if (!identical(actual$sha256, expected$sha256) ||
            !isTRUE(actual$bytes == expected$bytes) || !isTRUE(actual$bytes == listed[[member]])) {
            cli::cli_abort("native session file integrity differs", class = "saved_entity_corrupt")
        }
    }
    identity <- readSavedStoreIdentity(file.path(directory, ".workflow-entities", "store.json"))
    if (!identical(identity, manifest$identity) || !identical(manifest$workflow, identity$workflow_id)) {
        cli::cli_abort("native session store identity differs", class = "saved_entity_scope")
    }
    store <- newWorkflowEntityStore(directory, identity$project_id, identity$workflow_id, max_cache_bytes = 0)
    accepted <- FALSE
    on.exit(if (!accepted) closeWorkflowEntityStore(store), add = TRUE)
    descriptor_paths <- grep("/descriptor[.]rds$", names(manifest$files), value = TRUE)
    for (member in descriptor_paths) {
        descriptor_path <- file.path(directory, member)
        commit_path <- file.path(dirname(descriptor_path), "commit.json")
        if (file.size(descriptor_path) > 65536 || !file.exists(commit_path) || file.size(commit_path) > 8192) {
            cli::cli_abort("native descriptor bounds differ", class = "saved_entity_corrupt")
        }
        descriptor <- readRDS(descriptor_path)
        commit <- jsonlite::read_json(commit_path)
        expected <- newSavedWorkflowDescriptor(store, descriptor$kind, descriptor$identity,
            descriptor$payload, descriptor$metadata, descriptor$parent_id, descriptor$revision)
        payload_member <- paste0(".workflow-entities/", descriptor$payload$relative_path)
        inventory <- manifest$files[[payload_member]]
        if (!identical(descriptor, expected) || !identical(commit$schema, 1L) ||
            !identical(commit$entity_id, descriptor$entity_id) ||
            !identical(commit$descriptor_sha256, manifest$files[[member]]$sha256) ||
            is.null(inventory) || !identical(inventory$sha256, descriptor$payload$sha256) ||
            !isTRUE(inventory$bytes == descriptor$payload$bytes)) {
            cli::cli_abort("native committed descriptor differs", class = "saved_entity_corrupt")
        }
        registerSavedWorkflowMetadata(store, descriptor)
    }
    roots <- readRDS(file.path(directory, "session-references.rds"))
    manager <- newDIAStateAdapter(store, reopen = TRUE)
    if (manifest$schema %in% c("multischolar.dia_native_session.v2", "multischolar.dia_native_session.v3") &&
        !usesDIAReferenceStates(manager)) {
        cli::cli_abort("component archive has no component state head", class = "saved_entity_corrupt")
    }
    if (!identical(manager$.context$head$entity_id, manifest$generation)) {
        cli::cli_abort("native session generation differs", class = "saved_entity_scope")
    }
    references <- expandWorkflowTableReferences(store, collectDIANativeReferences(list(manager$.context$snapshot, manager$.context$head, roots)))
    for (reference in references) if (!identical(reference,
        get0(reference$entity_id, envir = store$records, inherits = FALSE))) {
        cli::cli_abort("native session reference graph is incomplete", class = "saved_entity_corrupt")
    }
    if (manifest$schema %in% c("multischolar.dia_native_session.v2", "multischolar.dia_native_session.v3")) {
        for (state in setdiff(names(manager$.context$snapshot$states), "initial")) {
            # KIT-216 (VAL-175): every declared class, so an enrichment record (a result class) is checked as a state.
            record <- readComponentMetadata(manager, getDIAStateReference(manager, state))
            children <- expandWorkflowTableReferences(store, collectDIANativeReferences(list(record$data$components, record$data$support, record$data$products, record$data$dependencies)))
            for (child in children) if (!identical(child,
                get0(child$entity_id, envir = store$records, inherits = FALSE))) {
                cli::cli_abort("component checkpoint dependency is absent", class = "saved_entity_corrupt")
            }
        }
    }
    metadata <- resolveDIAStateValue(manager$.context, roots$metadata)
    if (!is.list(metadata) || any(c("r6_complete_states", "current_s4_object",
        "correlation_filtered_s4", "state_manager") %in% names(metadata))) {
        cli::cli_abort("native metadata contains legacy history", class = "saved_entity_corrupt")
    }
    dependencies <- lapply(manifest$dependencies, function(dependency) {
        checkDIANativeMemberNames(dependency$member)
        checkSavedEntityPath(store, dependency$destination)
        if (!dependency$member %in% names(manifest$files)) {
            cli::cli_abort("native dependency is absent", class = "saved_entity_corrupt")
        }
        path <- file.path(directory, dependency$member)
        c(dependency, list(path = path, file_identity = workflowTableFileIdentity(path)))
    })
    manager$.context$sql_rollup <- TRUE
    manager$.context$session_format <- "native_v1"
    manager$.context$native_dependencies <- dependencies
    manager$.context$native_metadata_reference <- roots$metadata
    manager$.context$native_extra_references <- roots$extra
    manager$.context$owned_export <- manager$.context$export_pending <- NULL
    # All extracted files and directory entries become durable before a GUI can
    # replace its previous manager with this one.
    durable <- c(file.path(directory, names(manifest$files)), file.path(directory, "manifest.json"),
        list.dirs(directory, recursive = TRUE, full.names = TRUE))
    for (chunk in split(durable, ceiling(seq_along(durable) / 128L))) {
        syncWorkflowExportPaths(chunk, project_root)
    }
    syncWorkflowExportPaths(c(directory, project_root), project_root)
    workflowExportBoundary("before_native_import_adoption")
    # KIT-020 audit F-07: the store's workflow identity is authoritative for the reopened owner's type (the
    # saved field may hold the fresh default of a manager whose import never set it); set after the generation
    # check, which compares the archive's head with the store's.
    if (!identical(manager$workflow_type, identity$workflow_id)) manager$setWorkflowType(identity$workflow_id)
    accepted <- TRUE
    list(manager = manager, metadata = metadata, extra_references = roots$extra,
        dependencies = dependencies, directory = directory, manifest = manifest)
}

#' The on-disk native DIA path is the production default (KIT-011, user decision 2026-10-11): no
#' option gate remains. The platform limits stay in `initializeDIANativeImport` (Linux; the DIA-NN IQ route and
#' the protein-level formats, KIT-020).
#' @return TRUE.
#' @noRd
isDIANativeDefaultEnabled <- function() TRUE

#' The proteomics workflow type an import format produces (KIT-020): DIA-NN precursors are `DIA`, Proteome
#' Discoverer TMT abundances are `TMT`, the other protein-level readers are `LFQ`; an unknown format gives NA
#' and never attaches the on-disk owner. The owner serves peptide-level DIA-NN tables and protein-level tables
#' of the other readers only (audit F-11): a Spectronaut peptide export (`quantity_type = "pep"`) gives NA.
#' @param format Detected import format.
#' @param data_type The reader's `data_type` (`protein` or `peptide`) when known; NULL before the file is read.
#' @return One of `DIA`, `TMT`, `LFQ` or NA.
#' @noRd
workflowTypeForImportFormat <- function(format, data_type = NULL, dia_route = "DIA") {
    if (!is.character(format) || length(format) != 1L) return(NA_character_)
    # KIT-046: a DIA-NN import is one of two workflow types, chosen at the entry point.
    type <- switch(format, diann = if (identical(dia_route, "DIA_LIMPA")) "DIA_LIMPA" else "DIA",
        pd_tmt = "TMT", maxquant = , fragpipe = , spectronaut = "LFQ", NA_character_)
    if (is.na(type) || is.null(data_type)) return(type)
    expected <- if (identical(format, "diann")) "peptide" else "protein"
    if (identical(data_type, expected)) type else NA_character_
}

#' The native session manifest's `route` for each workflow type (KIT-020): the DIA route is `iq`; the
#' protein-level types have no quantification route and are `protein`. KIT-070: the omics routes of the kit; KIT-094:
#' each binding's, its workflow type `toupper(omic_type)` and its route `omic_type`.
#' @return The routes, named by workflow type.
#' @noRd
workflowRoutesByType <- function() {
    omic_types <- omicsWorkflowTypes()
    c(DIA = "iq", DIA_LIMPA = "limpa", LFQ = "protein", TMT = "protein", stats::setNames(omic_types, toupper(omic_types)))
}

#' The manifest route of a workflow type.
#' @param type One of `names(workflowRoutesByType())`.
#' @return The route string; aborts with `saved_entity_scope` for any other type.
#' @noRd
workflowRouteForType <- function(type) {
    routes <- workflowRoutesByType()
    if (!is.character(type) || length(type) != 1L || !type %in% names(routes))
        cli::cli_abort("workflow type {.val {type}} has no native session route", class = "saved_entity_scope")
    routes[[type]]
}

#' The store label of the owner an import format attaches (KIT-020): `DIA-IQ-native` for DIA-NN, otherwise
#' `<FORMAT>-native`.
#' @param format Detected import format.
#' @return The store's project id.
#' @noRd
workflowNativeStoreLabel <- function(format, workflow_type = NULL) {
    # KIT-070: an owner bound without a vendor format (the lipid and metab design step) is labelled by its type.
    if (!is.character(format) || length(format) != 1L || is.na(format) || !nzchar(format)) return(paste0(workflow_type, "-native"))
    if (identical(format, "diann")) (if (identical(workflow_type, "DIA_LIMPA")) "DIA-LIMPA-native" else "DIA-IQ-native") else
        paste0(toupper(format), "-native")
}

#' The DIA-NN route chosen at the entry point, as a workflow type (KIT-046). The import module passes `DIA` or
#' `DIA_LIMPA`; the older `iq`/`limpa` spellings of the retired quantification radio read as the same two.
#' @noRd
workflowDiaRouteType <- function(method) {
    if (!is.character(method) || length(method) != 1L || is.na(method)) return("DIA")
    switch(method, iq = , DIA = "DIA", limpa = , DIA_LIMPA = "DIA_LIMPA",
        cli::cli_abort("unknown DIA-NN route {.val {method}}", class = "saved_entity_scope"))
}

#' Select the on-disk owner before import or configuration creates heavy values.
#' @param workflow_data Existing GUI bus.
#' @param paths Existing experiment paths.
#' @param session Existing Shiny session.
#' @param format Detected import format.
#' @param method Setup IQ/Limpa choice.
#' @param data_type The reader's `data_type` when known before the read (the Spectronaut quantity choice).
#' @return Current or newly attached state manager, invisibly.
#' @noRd
#' KIT-048: the proteomics session's state owner from session start. The store is created under the project's
#' source directory with a pending identity (`PROTEOMICS-pending` / `PENDING`) and the placeholder `initial` state;
#' the import binds the format and the workflow type to it (`bindDIASessionOwnerType`). Every proteomics module then
#' runs on the owner: there is no in-memory path. The in-memory `WorkflowState` lives on inside the adapter only.
#' @param workflow_data,session The module's bus and the Shiny session.
#' @param experiment_paths Project paths with `source_dir`.
#' @param omic_type The module's omic (KIT-070): `proteomics` (the default, the KIT-048 behaviour), `lipidomics` or
#'   `metabolomics`. The pending identity carries it and the session registration is per omic.
#' @return The attached owner (a `DIAStateAdapter`).
#' @noRd
createWorkflowSessionOwner <- function(workflow_data, experiment_paths, session, omic_type = "proteomics") {
    if (!is.list(experiment_paths) || !is.character(experiment_paths$source_dir) || length(experiment_paths$source_dir) != 1L ||
        !dir.exists(experiment_paths$source_dir)) {
        cli::cli_abort("the {omic_type} session needs a project source directory for its state owner", class = "saved_entity_scope")
    }
    if (!workflowOwnerCapable()) {
        cli::cli_abort("{omic_type} needs the qs2, DuckDB and Arrow packages for its state owner", class = "saved_entity_unsupported")
    }
    root <- normalizePath(experiment_paths$source_dir, winslash = "/", mustWork = TRUE)
    state_root <- tempfile(".dia-native-", tmpdir = root)
    if (!dir.create(state_root, mode = "0700")) {
        cli::cli_abort("cannot create native DIA storage", class = "saved_entity_write")
    }
    store <- newWorkflowEntityStore(state_root, paste0(toupper(omic_type), "-pending"), "PENDING", max_cache_bytes = 0)
    manager <- newDIAStateAdapter(store, WorkflowState$new(audit_enabled = FALSE))
    manager$.context$sql_rollup <- TRUE
    manager$.context$session_format <- "native_v1"
    manager$.context$reference_states <- TRUE
    manager$.context$experiment_paths <- experiment_paths
    manager$.context$omic_type <- omic_type
    attachDIAStateSession(manager, session, workflow_data, omic_type = omic_type)
}

#' DIA name of `createWorkflowSessionOwner` (KIT-074): the alias the proteomics modules, the harness and the tests keep.
#' @param ... The arguments of `createWorkflowSessionOwner`.
#' @return What `createWorkflowSessionOwner` returns.
#' @noRd
createDIASessionOwner <- createWorkflowSessionOwner

#' KIT-070: bind the lipidomics or metabolomics session owner to its route at the design step (the import of these
#' omics writes files only; the first state is the design's). A pending owner is bound as `bindDIASessionOwnerType`
#' binds the proteomics owner at import (the session from the reactive domain, the paths from the owner); an owner
#' already bound to the same type passes, so a second design pass saves onto the same store; another type aborts.
#' @param workflow_data The module's bus; `workflow_data$state_manager` is the owner.
#' @param workflow_type `LIPIDOMICS` or `METABOLOMICS`.
#' @param format The vendor format of the import when known (the store label), else `NULL`.
#' @return The bound owner, also on `workflow_data$state_manager`.
#' @noRd
bindWorkflowOwnerTypeAtDesign <- function(workflow_data, workflow_type, format = NULL) {
    manager <- workflow_data$state_manager
    if (is.null(manager)) cli::cli_abort("the session has no state owner", class = "saved_entity_scope")
    # KIT-072: the modules only ever hold an owner; anything else is refused.
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort("the design step needs the session's state owner", class = "saved_entity_scope")
    if (isDIASessionOwnerPending(manager)) {
        return(invisible(bindDIASessionOwnerType(manager, format, workflow_type, workflow_data,
            shiny::getDefaultReactiveDomain(), manager$.context$experiment_paths)))
    }
    if (!identical(manager$.context$store$identity$workflow_id, workflow_type)) {
        cli::cli_abort("reset the project before changing the route of an on-disk session", class = c("workflow_route_fixed", "saved_entity_scope"))
    }
    invisible(manager)
}

#' Whether an owner still carries the pending identity of `createDIASessionOwner` (no import has bound it).
#' @noRd
isDIASessionOwnerPending <- function(manager) {
    inherits(manager, "DIAStateAdapter") && identical(manager$.context$store$identity$workflow_id, "PENDING")
}

#' KIT-048: bind an import's format and workflow type to the session's pending owner. A store's identity is part of
#' every descriptor it issues (the placeholder's `initial` state included), so the identity cannot be rewritten in
#' place: the bound store is created as the import-time creation used to create it (the label from
#' `workflowNativeStoreLabel(format, type)`, the type, a fresh `initial` state), attached to the session in the
#' placeholder's place, and the placeholder's store is closed and removed. The modules only ever see an owner.
#' @return The bound owner (a new `DIAStateAdapter`), also assigned to `workflow_data$state_manager`.
#' @noRd
bindDIASessionOwnerType <- function(manager, format, workflow_type, workflow_data, session, paths) {
    if (!isDIASessionOwnerPending(manager)) cli::cli_abort("the owner is already bound to a route", class = "saved_entity_scope")
    if (!identical(manager$current_state, "initial") || length(manager$getHistory()) != 1L) {
        cli::cli_abort("reset the project before activating an on-disk session", class = c("workflow_route_fixed", "saved_entity_scope"))
    }
    root <- normalizePath(paths$source_dir, winslash = "/", mustWork = TRUE)
    state_root <- tempfile(".dia-native-", tmpdir = root)
    if (!dir.create(state_root, mode = "0700")) {
        cli::cli_abort("cannot create native DIA storage", class = "saved_entity_write")
    }
    store <- newWorkflowEntityStore(state_root, workflowNativeStoreLabel(format, workflow_type), workflow_type, max_cache_bytes = 0)
    bound <- newDIAStateAdapter(store, WorkflowState$new(audit_enabled = FALSE))
    bound$.context$sql_rollup <- TRUE
    bound$.context$session_format <- "native_v1"
    bound$.context$reference_states <- TRUE
    bound$.context$experiment_paths <- paths
    bound$.context$omic_type <- manager$.context$omic_type %||% "proteomics" # KIT-070: the omic travels with the binding
    bound$setWorkflowType(workflow_type)
    placeholder_root <- dirname(manager$.context$store$directory)
    workflow_data$state_manager <- attachDIAStateSession(bound, session, workflow_data, omic_type = bound$.context$omic_type)
    carryReferenceMappingToBoundOwner(manager, workflow_data$state_manager)
    closeDIAStateAdapter(manager)
    unlink(path.expand(placeholder_root), recursive = TRUE, expand = FALSE)
    invisible(workflow_data$state_manager)
}

#' VAL-1184 D2: a reference mapping made on the pending owner (the import screen's "Map to the reference" before the
#' first import) lives in the placeholder's store, which the binding removes; the mapping tables and the mapping's input
#' records are saved again on the bound owner so they reach the integration input.
#' @param pending The pending owner, still open.
#' @param bound The bound owner.
#' @return NULL, invisibly.
#' @noRd
carryReferenceMappingToBoundOwner <- function(pending, bound) {
    snapshot <- pending$.context$snapshot
    labels <- grep("^reference_mapping", names(snapshot$gui_references), value = TRUE)
    if (!length(labels)) return(invisible(NULL))
    withWorkflowStateScope(bound, function() {
        for (label in labels) {
            saveWorkflowOwnedValue(resolveWorkflowOwnedValue(snapshot$gui_references[[label]], pending), label, bound)
        }
    })
    roles <- grep("^reference_mapping", names(snapshot$file_dependencies), value = TRUE)
    if (length(roles)) {
        carried <- bound$.context$snapshot
        carried$file_dependencies[roles] <- snapshot$file_dependencies[roles]
        publishDIAStateHead(bound$.context, carried)
    }
    invisible(NULL)
}

#' Whether an import of `format` as `workflow_type` can go into this session's owner. TRUE without an owner, or while
#' the owner waits for its first import.
#' @noRd
diaImportRouteFits <- function(manager, format, workflow_type) {
    if (!inherits(manager, "DIAStateAdapter") || isDIASessionOwnerPending(manager)) return(TRUE)
    # KIT-020: an owner serves one route, fixed by its store's identity (the manager's own type is the fresh
    # default until the import sets it): the type must match, and an owner the import attached (a `-native`
    # label) accepts only its own format (audit F-09); for DIA-NN only the IQ method.
    identity <- manager$.context$store$identity
    # An owner adopted from a session that recorded no format is labelled by its type (`<TYPE>-native`, KIT-042)
    # and accepts any format of that type (audit F-04).
    typed_label <- identical(identity$project_id, paste0(workflow_type, "-native"))
    !(is.na(workflow_type) || !identical(identity$workflow_id, workflow_type) ||
        (endsWith(identity$project_id, "-native") && !typed_label &&
            !identical(identity$project_id, workflowNativeStoreLabel(format, workflow_type))))
}

initializeDIANativeImport <- function(workflow_data, paths, session, format, method = "iq", data_type = NULL) {
    manager <- workflow_data$state_manager
    route <- workflowDiaRouteType(method)
    workflow_type <- workflowTypeForImportFormat(format, data_type, route)
    # KIT-048: the session's owner exists from session start with a pending identity; the import binds it.
    if (isDIASessionOwnerPending(manager)) {
        if (is.na(workflow_type)) return(invisible(manager))
        if (identical(workflow_type, "DIA_LIMPA") && !requireNamespace("limpa", quietly = TRUE))
            cli::cli_abort("DIA with limpa needs the limpa package; fastlimpadpc is the default engine when installed",
                class = "workflow_engine_unavailable")
        return(invisible(bindDIASessionOwnerType(manager, format, workflow_type, workflow_data, session, paths)))
    }
    # KIT-046: a DIA-NN import's type is the chosen route, set on the manager before the import on every platform
    # (the in-memory manager too), so the import applies the type the user chose.
    if (identical(format, "diann") && !is.na(workflow_type) && !inherits(manager, "DIAStateAdapter"))
        manager$setWorkflowType(workflow_type)
    if (inherits(manager, "DIAStateAdapter")) {
        if (!diaImportRouteFits(manager, format, workflow_type)) {
            cli::cli_abort("reset the project before changing the route of an on-disk session", class = c("workflow_route_fixed", "saved_entity_scope"))
        }
        return(invisible(manager))
    }
    # KIT-044: the owner attaches wherever its packages are present (a capability, not a platform identity).
    if (!isDIANativeDefaultEnabled() || !workflowOwnerCapable() || is.na(workflow_type))
        return(invisible(manager))
    # KIT-046: the limpa route needs the limpa package whichever engine runs (fastlimpadpc imports it and provides no dpcDE).
    if (identical(workflow_type, "DIA_LIMPA") && !requireNamespace("limpa", quietly = TRUE))
        cli::cli_abort("DIA with limpa needs the limpa package; fastlimpadpc is the default engine when installed",
            class = "workflow_engine_unavailable")
    if (!identical(manager$current_state, "initial") || length(manager$getHistory()) != 1L) {
        cli::cli_abort("reset the project before activating an on-disk session", class = c("workflow_route_fixed", "saved_entity_scope"))
    }
    if (!requireNamespace("qs2", quietly = TRUE) || !requireNamespace("duckdb", quietly = TRUE) ||
        !requireNamespace("arrow", quietly = TRUE)) {
        cli::cli_abort("native DIA requires qs2, DuckDB and Arrow before import", class = "saved_entity_unsupported")
    }
    root <- normalizePath(paths$source_dir, winslash = "/", mustWork = TRUE)
    # KIT-044: the GNU preflight runs where the tools are present; otherwise the fallbacks' contracts apply
    # (`workflowCapabilityContracts()`, recorded on the owner's context), and nothing is required of the host.
    if (workflowToolsAvailable(c("bash", "dd", "sha256sum", "tar"))) {
        runDIANativeTar("--version", tempfile("native-preflight-", tmpdir = root))
        for (command in c("dd", "sha256sum")) {
            version <- runDIANativeIO(list(c(command, "--version")),
                tempfile("native-io-preflight-", tmpdir = root))
            if (!length(version) || !grepl(paste0("^", command,
                " \\((GNU )?coreutils\\) "), version[[1L]])) {
                cli::cli_abort("native export requires GNU coreutils", class = "saved_entity_unsupported")
            }
        }
    }
    state_root <- tempfile(".dia-native-", tmpdir = root)
    if (!dir.create(state_root, mode = "0700")) {
        cli::cli_abort("cannot create native DIA storage", class = "saved_entity_write")
    }
    store <- newWorkflowEntityStore(state_root, workflowNativeStoreLabel(format, workflow_type), workflow_type, max_cache_bytes = 0)
    manager <- newDIAStateAdapter(store, manager)
    manager$.context$sql_rollup <- TRUE
    manager$.context$session_format <- "native_v1"
    manager$.context$reference_states <- TRUE
    manager$.context$experiment_paths <- paths
    workflow_data$state_manager <- attachDIAStateSession(manager, session, workflow_data)
    invisible(manager)
}

#' Stage an ordinary DIA history into a durable owner without mutating its source.
#' @param native Existing ordinary WorkflowState.
#' @param experiment_paths Existing project paths containing source_dir.
#' @return Reopened reference-backed owner with the same accepted topology.
#' @noRd
stageDIAGUIReferenceOwner <- function(native, experiment_paths) {
    if (!inherits(native, "WorkflowState") || !is.list(experiment_paths) ||
        !is.character(experiment_paths$source_dir) ||
        length(experiment_paths$source_dir) != 1L ||
        !dir.exists(experiment_paths$source_dir)) {
        cli::cli_abort("ordinary DIA owner cannot be staged", class = "saved_entity_scope")
    }
    before <- list(states = names(native$states), history = native$state_history,
        current = native$current_state, audits = names(native$audit_records))
    shadow <- native$clone(deep = FALSE)
    root <- tempfile(".dia-gui-adoption-", tmpdir = experiment_paths$source_dir)
    if (!dir.create(root, mode = "0700")) {
        cli::cli_abort("cannot create GUI adoption storage", class = "saved_entity_write")
    }
    store <- newWorkflowEntityStore(root, "DIA-GUI-pilot", "DIA", max_cache_bytes = 0)
    manager <- newDIAStateAdapter(store, shadow)
    accepted <- FALSE
    on.exit(if (!accepted) closeDIAStateAdapter(manager), add = TRUE)
    convertDIANativeLegacyCheckpoints(manager)
    manager$.context$session_format <- "native_v1"
    manager$.context$experiment_paths <- experiment_paths
    identity <- store$identity
    closeDIAStateAdapter(manager)
    reopened_store <- newWorkflowEntityStore(root, identity$project_id,
        identity$workflow_id, max_cache_bytes = 0)
    manager <- newDIAStateAdapter(reopened_store, reopen = TRUE)
    manager$.context$reference_states <- TRUE
    manager$.context$session_format <- "native_v1"
    manager$.context$experiment_paths <- experiment_paths
    after <- list(states = names(native$states), history = native$state_history,
        current = native$current_state, audits = names(native$audit_records))
    if (!identical(before, after) ||
        !identical(as.character(unlist(manager$getHistory())),
            as.character(unlist(native$getHistory()))) ||
        !identical(manager$current_state, native$current_state)) {
        closeDIAStateAdapter(manager)
        cli::cli_abort("GUI adoption changed accepted history", class = "saved_entity_corrupt")
    }
    accepted <- TRUE
    manager
}

#' Apply the existing run-name mapping before a durable GUI handoff.
#' @param table Imported table; all non-Run values and attributes are retained.
#' @param run_col Configured run column.
#' @param make_clean_names Existing sanitizer, injectable for parity tests.
#' @return Table and number of unique names; NULL count means no run column.
#' @noRd
sanitizeProtImportTable <- function(table, run_col, make_clean_names = janitor::make_clean_names) {
    if (is.null(run_col) || !run_col %in% names(table)) return(list(data = table, count = NULL))
    original <- unique(as.character(table[[run_col]]))
    mapping <- stats::setNames(make_clean_names(original), original)
    # G3-22: unnamed, or the old names travel on the column and the design page shows them in its selection boxes.
    table[[run_col]] <- unname(mapping[as.character(table[[run_col]])])
    changed <- which(unname(mapping) != original)
    list(data = table, count = length(original),
        example = if (length(changed)) c(original[[changed[[1L]]]], mapping[[changed[[1L]]]]))
}

#' What the import says about sample names it sanitised: one changed name as an example, or nothing when no name
#' changed (DRAFT wording for the owner).
#' @param example `c(imported name, name now)`, or NULL when no name changed.
#' @noRd
protImportSanitizedText <- function(example) {
    if (is.null(example)) return(NULL)
    sprintf("Names were simplified at import, for example %s is now %s.", example[[1L]], example[[2L]])
}

#' Describe import results without retaining the source table in the summary.
#' @param result Existing public import result.
#' @return Small counts used by the existing setup log and completion message.
#' @noRd
describeProtImportData <- function(result) {
    count <- function(column) {
        if (is.null(column) || !column %in% names(result$data)) return(NA)
        length(unique(result$data[[column]]))
    }
    summary <- list(n_rows = nrow(result$data), n_runs = count(result$column_mapping$run_col),
        n_proteins = count(result$column_mapping$protein_col),
        n_peptides = count(result$column_mapping$peptide_col))
    # KIT-302: the options and step counts of a PSM roll-up, only for an import that had one (any other summary is unchanged).
    if (!is.null(result$psm_rollup)) summary$psm_rollup <- result$psm_rollup
    # KIT-409: the import choices a FragPipe or MaxQuant reader actually applied, the same way.
    if (!is.null(result$import_options)) summary$import_options <- result$import_options
    # Which file or F number each TMT batch came from.
    if (!is.null(result$tmt_plexes)) summary$tmt_plexes <- result$tmt_plexes
    if (!is.null(result$tmt_unused_plexes)) summary$tmt_unused_plexes <- result$tmt_unused_plexes
    summary
}

#' Store bounded import/design metadata beside its immutable source reference.
#' @param manager Active DIA manager.
#' @param table Sanitized imported table, already validated for persistence.
#' @param result Original import result; used only to preserve original counts.
#' @param reference Committed imported-table reference.
#' @return Bounded metadata, with no abundance columns or parser pointers.
#' @noRd
recordDIAImportMetadata <- function(manager, table, result, reference) {
    mapping <- result$column_mapping
    columns <- intersect(c(mapping$run_col, "Batch"), names(table))
    samples <- dplyr::distinct(table[, columns, drop = FALSE])
    samples <- structure(lapply(samples, identity), names = names(samples), class = "data.frame",
        row.names = .set_row_names(nrow(samples)))
    quantities <- unique(Filter(Negate(is.null), mapping[c("norm_quantity_col", "raw_quantity_col", "quantity_col")]))
    quantities <- unlist(quantities, use.names = FALSE)
    quantities <- quantities[quantities %in% names(table)]
    metadata <- list(data = NULL, reference_id = reference$entity_id, data_type = result$data_type,
        column_mapping = mapping, import_summary = describeProtImportData(result),
        samples = samples, numeric_columns = quantities,
        needs_numeric = quantities[vapply(table[quantities], function(column)
            !is.double(column) || !is.null(attributes(column)), logical(1))],
        protein_ids = if (!is.null(mapping$protein_col) && mapping$protein_col %in% names(table))
            unique(table[[mapping$protein_col]]) else NULL)
    if (as.numeric(object.size(metadata)) > manager$.context$store$max_metadata_bytes) {
        cli::cli_abort("DIA import metadata exceeds its bounded allowance", class = "saved_entity_limit")
    }
    snapshot <- manager$.context$snapshot
    snapshot$import_metadata <- saveDIAStateValue(manager$.context, metadata,
        "import-metadata", codec = "rds")
    publishDIAStateHead(manager$.context, snapshot)
    manager$.context$import_metadata_cache <- list(reference = snapshot$import_metadata, value = metadata)
    metadata
}

#' Read the bounded import summary without reading its source assay.
#' @param manager Current DIA owner.
#' @return Metadata or NULL; only this immutable bounded record is retained.
#' @noRd
getDIAImportMetadata <- function(manager) {
    context <- manager$.context
    reference <- context$snapshot$import_metadata
    if (is.null(reference)) return(NULL)
    cached <- context$import_metadata_cache
    if (identical(cached$reference, reference)) return(cached$value)
    metadata <- resolveDIAStateValue(context, reference)
    if (as.numeric(object.size(metadata)) > context$store$max_metadata_bytes) {
        cli::cli_abort("DIA import metadata exceeds its bounded allowance", class = "saved_entity_limit")
    }
    context$import_metadata_cache <- list(reference = reference, value = metadata)
    metadata
}

#' Prepare immutable GUI roots before adoption or a resident checkpoint export.
#' @param manager,workflow_data Staged owner and current GUI values.
#' @return Named saved GUI roots.
#' @noRd
prepareDIAGUIReferences <- function(manager, workflow_data) {
    # Stage the known import/design assay holders before changing the live bus.
    # Their existing consumers already resolve saved values through the DIA codec.
    holders <- c("data_tbl", "data_cln", "peptide_data")
    references <- stats::setNames(lapply(holders, function(field) {
        value <- workflow_data[[field]]
        if (is.null(value)) return(NULL)
        if (!is.data.frame(value) && !isS4(value) && !isSavedWorkflowReference(value)) {
            cli::cli_abort("unsupported resident GUI assay holder", class = "saved_entity_unsupported")
        }
        saveDIAOwnedValue(value, field, manager)
    }), holders)
    if (!is.null(references$data_tbl)) {
        mapping <- workflow_data$column_mapping
        if (!is.list(mapping) || is.null(mapping$run_col)) {
            cli::cli_abort("resident import column mapping is required for adoption",
                class = "saved_entity_unsupported")
        }
        recordDIAImportMetadata(manager, workflow_data$data_tbl,
            list(data = workflow_data$data_tbl, data_type = workflow_data$data_type %||% "peptide",
                column_mapping = mapping), references$data_tbl)
        # Settle the Design observer's durable roots before dispatch freezes the
        # head. Its later reactive refresh must not invalidate the running job.
        buildDIAReferenceDesignState(manager, references$data_tbl,
            workflow_data$config_list, mapping)
        saveDIAOwnedValue(references$data_cln, "design-cleaned-data", manager)
        snapshot <- manager$.context$snapshot
        snapshot$design_current <- references$data_cln
        publishDIAStateHead(manager$.context, snapshot)
        # Notify the existing design observer that the source representation
        # changed without changing the user's design or removing any samples.
        manager$.context$design_adoption_pending <- references$data_tbl$entity_id
    }
    references
}

#' Swap a fully reopened pilot owner into one existing Shiny session.
#' @param manager Staged reference-backed owner.
#' @param workflow_data Existing reactive workflow bus.
#' @param session Current Shiny session.
#' @return Attached manager.
#' @noRd
adoptDIAGUIReferenceOwner <- function(manager, workflow_data, session) {
    if (!inherits(manager, "DIAStateAdapter") ||
        !isTRUE(manager$.context$reference_states) ||
        isTRUE(manager$.context$store$closed)) {
        cli::cli_abort("staged GUI owner is unavailable", class = "saved_entity_scope")
    }
    previous <- workflow_data$state_manager
    adopted <- FALSE
    previous_session_owner <- session$userData$dia_capacity_manager
    on.exit(if (!adopted && !identical(previous, manager)) {
        closeDIAStateAdapter(manager)
        session$userData$dia_capacity_manager <- previous_session_owner
    }, add = TRUE)
    if (!identical(as.character(unlist(previous$getHistory())),
        as.character(unlist(manager$getHistory()))) ||
        !identical(previous$current_state, manager$current_state)) {
        cli::cli_abort("staged GUI history was superseded", class = "workflow_execution_stale")
    }
    references <- prepareDIAGUIReferences(manager, workflow_data)
    holders <- names(references)
    workflowExecutionBoundary("before_gui_owner_swap")
    if (!identical(workflow_data$state_manager, previous)) {
        cli::cli_abort("GUI owner was replaced during adoption", class = "workflow_execution_stale")
    }
    manager$.context$gui_pilot_adopted <- TRUE
    workflow_data$state_manager <- attachDIAStateSession(manager, session, workflow_data,
        scope = "perf-107-sample-filter")
    for (field in holders) workflow_data[[field]] <- references[[field]]
    adopted <- TRUE
    if (inherits(previous, "DIAStateAdapter") && !identical(previous, manager)) {
        closeDIAStateAdapter(previous)
    }
    manager
}

#' TRUE when the open window has exported a session into this project.
#' @noRd
isDIAWindowOfProject <- function(manager, sourceDir) {
    latest <- if (isDIANativeSession(manager)) manager$.context$owned_export$latest_path
    !is.null(latest) && identical(normalizePath(dirname(latest), winslash = "/", mustWork = FALSE),
        normalizePath(sourceDir, winslash = "/", mustWork = FALSE))
}

#' Attach an externally validated native session only after its DA view is valid.
#' @param imported Result from openDIANativeSession.
#' @param workflow_data Existing GUI bus, left untouched on validation failure.
#' @param session Existing Shiny session.
#' @param source_dir Existing metadata output directory.
#' @return Validated current-state DA view.
#' @noRd
adoptDIANativeSession <- function(imported, workflow_data, session, source_dir, experiment_paths = NULL, replace = FALSE) {
    manager <- imported$manager
    adopted <- FALSE
    added <- character()
    aside <- NULL
    on.exit(if (!adopted) {
        discardDIANativeGuiFiles(added)
        if (!is.null(aside)) aside$rollback()
        extracted <- dirname(manager$.context$store$directory)
        closeDIAStateAdapter(manager)
        removeDIAReplacedSessionFolder(extracted, NULL, list(source_dir = source_dir))
    }, add = TRUE)
    # VAL-1254: a transcriptomics session is the same kind of archive; this page takes proteomics sessions only.
    if (manager$.context$store$identity$workflow_id %in% toupper(omicsWorkflowTypes())) {
        rlang::abort(paste("this session file was saved from a", tolower(manager$.context$store$identity$workflow_id),
            "analysis, not from proteomics, so it was not loaded. Choose a proteomics session file."),
            class = "workflow_session_unsupported")
    }
    convertDIANativeLegacyCheckpoints(manager)
    conversion <- convertDIANativeEnrichmentHead(manager)
    for (field in names(imported$extra_references)) {
        reference <- imported$extra_references[[field]]
        if (!identical(reference$payload$codec, "qs2")) next
        value <- resolveDIAStateValue(manager$.context, reference)$data
        if (is.data.frame(value) || isS4(value)) {
            imported$extra_references[[field]] <- saveDIAOwnedValue(value, field, manager)
        }
        value <- NULL
        manager$.context$working <- new.env(parent = emptyenv())
        gc(full = TRUE)
    }
    manager$.context$native_extra_references <- imported$extra_references
    view <- resolveDIANativeSessionView(manager, manager$.context$native_metadata_reference,
        imported$extra_references)
    validateProtDaFilteredSession(view, source_dir, manager)
    view$enrichment_conversion <- conversion
    # KIT-222 (owner's OD-3): a design whose sample names hold runs of two marking actions is named on open.
    head <- readWorkflowHeadDesignForKeyCheck(manager)
    if (!is.null(head)) noteOmicsDesignReplicateKeyCollisionOnOpen(head$design, head$group_id, head$technical_replicate_id, head$run)
    if (!is.null(experiment_paths)) {
        assertDIASessionDesignCurrent(view, experiment_paths$source_dir,
            openHere = isDIAWindowOfProject(workflow_data$state_manager, experiment_paths$source_dir))
        manager$.context$session_without_record <- is.null(view$project_inputs)
        stored <- resolveDIAStateValue(manager$.context, manager$.context$native_metadata_reference)
        files <- protRestoreSessionFiles(imported, stored, workflow_data$state_manager, experiment_paths, replace,
            settings = view$config_list, timed = !is.null(view$project_inputs), exported = view$export_timestamp)
        aside <- files$aside
        restored <- files$created
        added <- restored
        view$moved_aside_note <- protSessionAsideText(aside)
        view$kept_files_note <- diaNativeKeptFilesText(attr(restored, "kept"), experiment_paths$source_dir,
            attr(restored, "left_out"), attr(restored, "project_only"))
        # what the project lacks is written, and taken back when the load fails
        added <- c(added, addDIAMissingSessionDesign(view, experiment_paths$source_dir))
        manager$.context$session_notices <- alignDIAEarlierSessionDesign(view, experiment_paths$source_dir)
        # Compared once the session's files are in place: a result the project keeps is the one that differs.
        manager$.context$session_results_differ <- diaNativeResultsDiffer(imported, experiment_paths)
        # Recorded from the design files as they now are, or the same session would be refused the next time.
        recordProtSessionLoaded(experiment_paths$source_dir, stored$project_identity, manager)
    }
    manager$.context$experiment_paths <- experiment_paths
    previous <- workflow_data$state_manager
    replaced_root <- if (inherits(previous, "DIAStateAdapter")) dirname(previous$.context$store$directory) else NULL
    if (inherits(previous, "DIAStateAdapter")) closeDIAStateAdapter(previous)
    previous <- NULL
    workflow_data$state_manager <- attachDIAStateSession(manager, session, workflow_data)
    for (field in c("data_tbl", "data_cln")) workflow_data[[field]] <- imported$extra_references[[field]]
    # KIT-312 (section C): the design tab's supplied RUV control list is saved with the session
    for (field in c("aa_seq_tbl_final", "uniprot_dat_cln", "data_format", "data_type", "column_mapping", "ruv_control_list",
        "design_renames", "da_ui_params", "enrichment_ui_params", "enrichment_organism_filter")) {
        workflow_data[[field]] <- imported$metadata[[field]]
    }
    # A session file saved without the tabs' settings: what its own steps record.
    recorded <- protSessionRecordedStepSettings(manager)
    for (field in names(recorded)) if (is.null(imported$metadata[[field]])) workflow_data[[field]] <- recorded[[field]]
    # The protein counts study_parameters.txt states; a later Save would otherwise leave them out.
    # assigned also when the session file has none, so the previous analysis's counts do not stay
    workflow_data$protein_counts <- imported$metadata$protein_counts
    # nor its step counts, which a session does not save: the next figure would mix the two analyses
    workflow_data$filtering_progress <- NULL
    restoreDIANativeOrganism(workflow_data, manager)
    workflow_data$native_session_restored <- Sys.time()
    manager$.context$trx_saved_generation <- manager$.context$head$entity_id
    adopted <- TRUE
    # The replaced private folder goes once the swap is complete (KIT-013 item 5).
    if (!is.null(replaced_root) && !is.null(experiment_paths)) {
        removeDIAReplacedSessionFolder(replaced_root, dirname(manager$.context$store$directory), experiment_paths)
    }
    view
}

#' VAL-1203 (OS-10): the organism the saved head records goes back to the bus on reopen, so that the design window offers
#' the project's organism and not Homo sapiens. A session that recorded none leaves the bus without one, never with the
#' organism of the analysis that was open before.
#' @param workflow_data Workflow bus.
#' @param manager The adopted owner.
#' @noRd
restoreDIANativeOrganism <- function(workflow_data, manager) {
    organism <- manager$.context$snapshot$organism
    taxon <- suppressWarnings(as.numeric(organism$taxon_id))
    workflow_data$taxon_id <- if (length(taxon) == 1L && is.finite(taxon)) taxon
    workflow_data$organism_name <- if (length(organism$organism_name) == 1L && nzchar(organism$organism_name)) organism$organism_name
    invisible(NULL)
}

#' Ingest a supported old proteomics envelope (`filtered_session_data`) into a fresh native owner after validation.
#' KIT-042: every workflow type the owner serves (`DIA`, `LFQ`, `TMT`) is adopted; a session from the retired
#' in-memory limpa route is refused by name.
#' @param value Decoded legacy session; its one-off full read remains explicit.
#' @param workflow_data,session Existing GUI owners.
#' @param source_dir Existing project storage directory.
#' @param experiment_paths Optional destination paths for current table/metadata files.
#' @return TRUE when adopted, FALSE for an unchanged non-native workflow (another omics type, or not Linux).
#' @noRd
ingestDIANativeLegacySession <- function(value, workflow_data, session, source_dir,
    experiment_paths = NULL, replace = FALSE, own = FALSE) {
    enabled <- isDIANativeDefaultEnabled() || isDIANativeSession(workflow_data$state_manager)
    workflow_type <- value$workflow_type
    if (!enabled || !workflowOwnerCapable() || !is.character(workflow_type) || # KIT-044: a capability gate
        length(workflow_type) != 1L || !workflow_type %in% names(workflowRoutesByType())) return(FALSE)
    if (isTRUE(value$use_limpa) || isTRUE(value$limpa_applied) || !is.null(value$limpa_dpc_quant_results)) {
        cli::cli_abort("sessions from the retired in-memory limpa route cannot be adopted; rerun on the DIA with limpa workflow",
            class = "workflow_session_unsupported")
    }
    records <- value$r6_complete_states
    history <- value$r6_state_history
    current <- value$r6_current_state_name
    if (!is.list(records) || is.null(names(records)) || anyDuplicated(names(records)) ||
        !is.character(current) || length(current) != 1L || !current %in% names(records) ||
        !all(unlist(history) %in% names(records))) {
        cli::cli_abort("legacy DIA session history is incomplete", class = "saved_entity_corrupt")
    }
    for (name in names(records)) {
        record <- records[[name]]
        # KIT-042 audit F-02: a state of another class (the in-memory enrichment step saves `EnrichmentResults`)
        # is refused by name; adoption carries peptide and protein states only.
        if (is.list(record) && isS4(record$data) && !methods::is(record$data, "PeptideQuantitativeData") &&
            !methods::is(record$data, "ProteinQuantitativeData")) {
            cli::cli_abort("state {.val {name}} holds results that are not a peptide or protein table; a session saved after enrichment cannot be adopted (export the session from the Normalisation tab, before enrichment)",
                class = "workflow_session_unsupported")
        }
        if (!is.list(record) || isSavedWorkflowReference(record$data) ||
            !is.null(record$data) && !methods::is(record$data, "PeptideQuantitativeData") &&
                !methods::is(record$data, "ProteinQuantitativeData")) {
            cli::cli_abort("legacy DIA history is not self-contained", class = "saved_entity_corrupt")
        }
        if (isS4(record$data)) methods::validObject(record$data)
    }
    checkSavedWorkflowPayload(value)
    validateProtDaFilteredSession(value, source_dir)
    # KIT-222 (owner's OD-3): a design whose sample names hold runs of two marking actions is named on open.
    if (isS4(value$current_s4_object) && methods::.hasSlot(value$current_s4_object, "design_matrix")) {
        object <- value$current_s4_object
        noteOmicsDesignReplicateKeyCollisionOnOpen(object@design_matrix, object@group_id, object@technical_replicate_id,
            object@sample_id)
        object <- NULL
    }
    root <- tempfile(".dia-native-legacy-", tmpdir = source_dir)
    if (!dir.create(root, mode = "0700")) cli::cli_abort("cannot stage legacy import", class = "saved_entity_write")
    # The store label follows the import's (KIT-020): the DIA-NN IQ owner, or the session's recorded format;
    # a session without a recorded format is labelled by its type.
    label <- if (identical(workflow_type, "DIA")) "DIA-IQ-native" else
        workflowNativeStoreLabel(if (is.character(value$data_format) && length(value$data_format) == 1L &&
            nzchar(value$data_format)) value$data_format else workflow_type)
    store <- newWorkflowEntityStore(root, label, workflow_type, max_cache_bytes = 0)
    manager <- newDIAStateAdapter(store, WorkflowState$new(audit_enabled = FALSE))
    adopted <- FALSE
    on.exit(if (!adopted) closeDIAStateAdapter(manager), add = TRUE)
    manager$.context$sql_rollup <- TRUE
    manager$.context$session_format <- "native_v1"
    manager$.context$experiment_paths <- experiment_paths
    restoreDIAStateSession(manager, records, history, current)
    convertDIANativeLegacyCheckpoints(manager)
    snapshot <- manager$.context$snapshot
    snapshot$workflow_type <- workflow_type
    snapshot$state_metadata[[current]] <- describeDIAProteinState(value$current_s4_object)
    # KIT-042: every adopted state's provenance is `legacy`, written at ingest and marked `adopted` (audit F-01: the
    # record treats it as a backfill, since the adopting build did not run the step); the reopen backfill of KIT-025
    # then finds nothing to add.
    for (name in setdiff(unlist(history), names(snapshot$step_provenance))) {
        legacy <- diaStepProvenanceEntry(snapshot, list(operation = "legacy", variant = NA_character_,
            parameter_names = character(), adopted = TRUE))
        snapshot <- legacy$snapshot
        snapshot$step_provenance[[name]] <- legacy$entry
    }
    publishDIAStateHead(manager$.context, snapshot)
    moved <- NULL
    if (!is.null(experiment_paths)) {
        moved <- restoreDIANativeLegacyArtifacts(value, manager, experiment_paths, root,
            workflow_data$state_manager, replace, own)
    }
    metadata <- value
    metadata[c("r6_complete_states", "current_s4_object", "correlation_filtered_s4", "state_manager")] <- NULL
    # The run's RUV choice goes back on the Normalization tab, so that an export does not record the page's default.
    if (is.null(metadata$ruv_run_inputs) && is.character(value$ruv_mode) && length(value$ruv_mode) == 1L) {
        metadata$ruv_run_inputs <- list(ruv_mode = value$ruv_mode)
    }
    if (!is.null(metadata$ruv_optimization_result$best_cancor_plot) &&
        !inherits(metadata$ruv_optimization_result$best_cancor_plot, "grob")) {
        metadata$ruv_optimization_result$best_cancor_plot <- ggplot2::ggplotGrob(
            stripProtNormQcPlotOwners(metadata$ruv_optimization_result$best_cancor_plot))
    }
    manager$.context$native_metadata_reference <- saveDIAStateValue(manager$.context,
        metadata, "legacy-import-metadata", codec = "rds")
    manager$.context$native_extra_references <- list()
    previous <- workflow_data$state_manager
    # The open owner is closed only once the new one is attached; a failure leaves the bus as it was.
    held <- list()
    on.exit(if (!adopted) for (field in names(held)) workflow_data[[field]] <- held[[field]], add = TRUE, after = FALSE)
    if (inherits(previous, "DIAStateAdapter")) {
        # KIT-042: the bus payloads the replaced owner held (the import's table references) would dangle once
        # that store closes; the legacy envelope carries no import table, so they are released.
        for (field in c("data_tbl", "data_cln", "ruv_normalised_for_da_analysis_obj")) {
            if (isSavedWorkflowReference(workflow_data[[field]])) {
                held[[field]] <- workflow_data[[field]]
                workflow_data[[field]] <- NULL
            }
        }
    }
    workflow_data$state_manager <- attachDIAStateSession(manager, session, workflow_data)
    adopted <- TRUE
    if (inherits(previous, "DIAStateAdapter")) closeDIAStateAdapter(previous)
    previous <- NULL
    workflow_data$filtering_progress <- NULL # the step counts of the analysis before
    workflow_data$rds_session_loaded <- TRUE
    workflow_data$native_session_restored <- Sys.time()
    structure(TRUE, note = moved)
}

#' The declared assay class of each omic whose session the DE tab's Open adopts (KIT-071).
#' @noRd
workflowOmicsSessionClass <- c(lipidomics = "LipidomicsAssayData", metabolomics = "MetaboliteAssayData")

#' KIT-071: adopt a lipidomics or metabolomics filtered-session RDS written by an older build (the in-memory
#' modules' `current_s4_object` under `r6_current_state_name`) into a fresh typed owner: the
#' `ingestDIANativeLegacySession` pattern for a session that carries one state. The object is committed by
#' reference under the session's state name with provenance `legacy` marked `adopted`; the session's other fields
#' are saved on the owner as its metadata; the previous owner is closed and the new one attached on the module's
#' bus (the session from the reactive domain, as the design-step binding). A session of another shape (another
#' omic, a proteomics object, no state name) is refused by name.
#' @param value The decoded session list.
#' @param workflow_data The module's bus; `state_manager` is the owner being replaced.
#' @param source_dir The project source directory the owner lives under.
#' @param omic_type `lipidomics` or `metabolomics`.
#' @param state_name The state the object is committed under (the session's `r6_current_state_name`).
#' @param path The session file, recorded in the state's configuration.
#' @param session The Shiny session the owner attaches to.
#' @return TRUE when adopted; a manager that is not an owner is refused (KIT-072: the modules have one path).
#' @noRd
ingestWorkflowOmicsLegacySession <- function(value, workflow_data, source_dir, omic_type,
    state_name = value$r6_current_state_name, path = NULL, session = shiny::getDefaultReactiveDomain()) {
    previous <- workflow_data$state_manager
    if (!inherits(previous, "DIAStateAdapter")) cli::cli_abort("the session needs the session's state owner", class = "saved_entity_scope")
    if (!omic_type %in% names(workflowOmicsSessionClass)) {
        cli::cli_abort("no session adoption for {.val {omic_type}}", class = "saved_entity_scope")
    }
    class_name <- workflowOmicsSessionClass[[omic_type]]
    if (!is.list(value) || !identical(value$omic_type, omic_type)) {
        cli::cli_abort("the session is not a {omic_type} session (its omic is {.val {value$omic_type}})",
            class = "workflow_session_unsupported")
    }
    object <- value$current_s4_object
    if (isSavedWorkflowReference(object)) {
        cli::cli_abort("the legacy {omic_type} session is not self-contained", class = "saved_entity_corrupt")
    }
    if (!isS4(object) || !methods::is(object, class_name)) {
        cli::cli_abort("the session holds a {.cls {class(object)[1]}} object; a {omic_type} session holds a {.cls {class_name}}",
            class = "workflow_session_unsupported")
    }
    if (!is.character(state_name) || length(state_name) != 1L || is.na(state_name) || !nzchar(state_name)) {
        cli::cli_abort("the {omic_type} session records no state name", class = "workflow_session_unsupported")
    }
    methods::validObject(object)
    checkSavedWorkflowPayload(value)
    if (is.null(session)) {
        cli::cli_abort("the adopted owner needs the module's session to attach to", class = "saved_entity_scope")
    }
    # KIT-222 (owner's OD-3): a design whose sample names hold runs of two marking actions is named on open.
    noteOmicsDesignReplicateKeyCollisionOnOpen(object@design_matrix, object@group_id, object@technical_replicate_id,
        object@sample_id)
    workflow_type <- toupper(omic_type)
    root <- normalizePath(source_dir, winslash = "/", mustWork = TRUE)
    state_root <- tempfile(".dia-native-legacy-", tmpdir = root)
    if (!dir.create(state_root, mode = "0700")) cli::cli_abort("cannot stage legacy import", class = "saved_entity_write")
    store <- newWorkflowEntityStore(state_root, workflowNativeStoreLabel(value$data_format, workflow_type), workflow_type,
        max_cache_bytes = 0)
    manager <- newDIAStateAdapter(store, WorkflowState$new(audit_enabled = FALSE))
    adopted <- FALSE
    on.exit(if (!adopted) {
        closeDIAStateAdapter(manager)
        unlink(path.expand(state_root), recursive = TRUE, expand = FALSE)
    }, add = TRUE)
    manager$.context$sql_rollup <- TRUE
    manager$.context$session_format <- "native_v1"
    manager$.context$reference_states <- TRUE
    manager$.context$experiment_paths <- previous$.context$experiment_paths
    manager$.context$omic_type <- omic_type
    manager$setWorkflowType(workflow_type)
    # The owner's saveState on a declared class is the reference commit (KIT-070).
    manager$saveState(state_name, object, list(loaded_from = path %||% NA_character_, adopted = TRUE),
        "Loaded from filtered session for differential abundance analysis")
    context <- manager$.context
    snapshot <- context$snapshot
    # KIT-042 audit F-01: the adopted state's provenance is `legacy`, marked `adopted` (the adopting build did not run the step).
    legacy <- diaStepProvenanceEntry(snapshot, list(operation = "legacy", variant = NA_character_,
        parameter_names = character(), adopted = TRUE))
    snapshot <- legacy$snapshot
    snapshot$step_provenance[[state_name]] <- legacy$entry
    publishDIAStateHead(context, snapshot)
    metadata <- value
    metadata[c("current_s4_object", "state_manager")] <- NULL
    context$native_metadata_reference <- saveDIAStateValue(context, metadata, "legacy-import-metadata", codec = "rds")
    context$native_extra_references <- list()
    # G2-06: the import tables the replaced owner held would point into a closed store; a later read of one ended the
    # session. They are released with it, as the proteomics adoption does.
    # The open owner is closed only once the new one is attached; a failure leaves the bus as it was.
    held <- list()
    owners <- session$userData$workflow_omics_owners
    on.exit(if (!adopted) {
        for (field in names(held)) workflow_data[[field]] <- held[[field]]
        session$userData$workflow_omics_owners <- owners
    }, add = TRUE, after = FALSE)
    for (field in c("data_tbl", "data_cln", "ruv_normalised_for_da_analysis_obj")) {
        if (isSavedWorkflowReference(workflow_data[[field]])) {
            held[[field]] <- workflow_data[[field]]
            workflow_data[[field]] <- NULL
        }
    }
    workflow_data$state_manager <- attachDIAStateSession(manager, session, workflow_data, omic_type = omic_type)
    adopted <- TRUE
    closeDIAStateAdapter(previous)
    previous <- NULL
    workflow_data$da_analysis_results_list <- NULL
    workflow_data$native_session_restored <- Sys.time()
    TRUE
}

#' KIT-071: the DE tab's Open on an owner: the session the owner itself published (its metadata, and the head's
#' state as its reference and slots, KIT-075) when `path` is that export, verified by `resolveDIAOwnedExport`
#' (the completion record, the file's hash, the head unchanged since); NULL for a legacy RDS, when the caller reads
#' the file. A manager that is not an owner is refused (KIT-072).
#' @param manager The module's state manager.
#' @param path The session file the tab resolved.
#' @return The session list with `owned_generation = TRUE`, or NULL.
#' @noRd
resolveWorkflowOmicsOwnedSession <- function(manager, path) {
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort("the session needs the session's state owner", class = "saved_entity_scope")
    session <- withDIAStateScope(manager, function() resolveDIAOwnedExport(manager, path))
    if (is.null(session)) return(NULL)
    state_name <- session$r6_current_state_name
    if (!identical(state_name, manager$current_state)) {
        cli::cli_abort("the owner's export names state {.val {state_name}} but the head is {.val {manager$current_state}}",
            class = "saved_entity_corrupt")
    }
    # KIT-075: the head's reference and its slots (the proteomics `state_metadata`), never the object.
    session$current_s4_object <- getWorkflowStateReference(manager, state_name)
    session$state_metadata <- withWorkflowStateScope(manager, function() readWorkflowStateMetadata(manager, session$current_s4_object)$data$slots)
    session$owned_generation <- TRUE
    session
}

#' G2-06: whether `path` is the file the owner itself exported and the tables it holds are still the open ones (the
#' analysis since then added results, not tables). Loading it would replace the analysis with itself.
#' @noRd
workflowSessionExportIsOpen <- function(manager, path) {
    if (!inherits(manager, "DIAStateAdapter")) return(FALSE)
    request <- manager$.context$owned_export
    if (is.null(request$state_reference) || !file.exists(path) ||
        !identical(request$identity, manager$.context$store$identity) ||
        !identical(normalizePath(path, winslash = "/"), normalizePath(request$path, winslash = "/", mustWork = FALSE))) {
        return(FALSE)
    }
    identical(getWorkflowStateReference(manager)$entity_id, request$state_reference$entity_id) &&
        identical(digest::digest(file = path, algo = "sha256"), request$sha256)
}

#' KIT-071: the state a summary tab reports and exports as the workflow's final state. On an owner it is the head's
#' current state when that is one of the tab's data states, else the first data state present in the head's
#' history, through `detectFn` where the site injects one. A manager that is not an owner is refused (KIT-072).
#' @param manager The module's state manager.
#' @param data_states The tab's data states in order of preference.
#' @param detectFn The site's scan (`purrr::detect` by default).
#' @return A state name or NULL.
#' @noRd
workflowSummaryFinalStateName <- function(manager, data_states, detectFn = NULL) {
    if (is.null(manager)) return(NULL)
    if (!inherits(manager, "DIAStateAdapter")) cli::cli_abort("the summary needs the session's state owner", class = "saved_entity_scope")
    current <- manager$.context$snapshot$current_state
    if (is.character(current) && length(current) == 1L && current %in% data_states) return(current)
    history <- unlist(manager$.context$snapshot$state_history)
    if (!is.null(detectFn)) return(detectFn(data_states, ~ .x %in% history))
    matching <- data_states[data_states %in% history]
    if (length(matching) > 0L) matching[[1L]] else NULL
}

#' Recreate current legacy table/metadata artifacts without rerunning science.
#' @param value Validated old envelope.
#' @param manager Fresh native destination owner.
#' @param paths Existing destination experiment paths.
#' @param root Owned import staging directory.
#' @return The note on the files set aside, or NULL, invisibly.
#' @noRd
restoreDIANativeLegacyArtifacts <- function(value, manager, paths, root, previous = NULL, replace = FALSE, own = FALSE) {
    source <- file.path(root, "legacy-source")
    protein <- file.path(root, "legacy-protein-qc")
    dir.create(source)
    dir.create(protein)
    ruv <- value$ruv_optimization_result %||% list(ruv_skipped = !isTRUE(value$ruv_applied))
    saveProtNormCorrelationResults(finalS4ForDe = value$current_s4_object,
        experimentPaths = list(protein_qc_dir = protein), normRuvOptimizationResult = ruv,
        compatibilityExport = FALSE)
    saveProtNormExportMetadataFiles(value, source, strict = TRUE)
    # The report reads the design and the comparisons from the source folder, and an `.rds` holds no files.
    contrasts <- value$contrasts_tbl
    if (is.data.frame(contrasts) && nrow(contrasts) && !"contrasts" %in% names(contrasts)) {
        contrasts$contrasts <- as.character(contrasts[[1L]])
    }
    staged <- stageOmicsRdsDesignFiles(list(design = value$design_matrix, contrasts = if (NROW(contrasts)) contrasts))
    file.copy(staged, file.path(source, names(staged)))
    # A project's file that says the same, however it was written, is kept as it is and asks nothing.
    for (name in names(staged)) {
        target <- if (!is.null(paths$source_dir)) file.path(paths$source_dir, name)
        if (!is.null(target) && file.exists(target) && !dir.exists(target) && omicsSameDesignFile(target, staged[[name]])) {
            file.copy(target, file.path(source, name), overwrite = TRUE)
        }
    }
    dependencies <- list()
    for (area in c("source", "protein_qc")) {
        directory <- if (area == "source") source else protein
        for (file in list.files(directory, full.names = TRUE)) {
            dependencies[[length(dependencies) + 1L]] <- list(path = file,
                destination = paste(area, basename(file), sep = "/"))
        }
    }
    # Checked before any file is set aside.
    if (!is.null(paths$source_dir)) assertDIASessionDesignCurrent(list(design_matrix = value$design_matrix,
        project_inputs = value$project_inputs), paths$source_dir)
    files <- protRestoreSessionFiles(list(manager = manager, dependencies = dependencies), value, previous, paths,
        replace, own, rds = TRUE, timed = !is.null(value$project_inputs))
    # An earlier version's file without comparisons: the project's list is set aside, as for its session archives.
    notices <- if (!NROW(contrasts) && !is.null(paths$source_dir) && diaProjectHoldsComparisons(paths$source_dir))
        alignDIAEarlierSessionDesign(list(project_inputs = value$project_inputs), paths$source_dir)
    if (!is.null(paths$source_dir)) recordProtSessionLoaded(paths$source_dir, value$project_identity, manager)
    said <- c(protSessionAsideText(files$aside), notices)
    invisible(if (length(said)) paste(said, collapse = "\n\n"))
}

#' Identify the explicitly selected native-session route without hydrating state.
#' @param manager Existing state owner.
#' @return TRUE only for the native DIA route.
#' @noRd
isDIANativeSession <- function(manager) {
    inherits(manager, "DIAStateAdapter") && identical(manager$.context$session_format, "native_v1")
}

#' Resolve declared dependency copies after a project has moved.
#' @param manager Live native manager.
#' @return Export specifications preserving original source provenance.
#' @noRd
resolveDIANativeDependencies <- function(manager) {
    dependencies <- manager$.context$snapshot$file_dependencies %||% list()
    # KIT-026: recorded inputs (the report, the FASTA, the design) carry no source; they are not archive members.
    dependencies <- Filter(function(dependency) !is.null(dependency$source), dependencies)
    for (name in names(dependencies)) {
        restored <- manager$.context$native_dependencies[[name]]
        if (!is.null(restored) && identical(dependencies[[name]]$source, restored$source_provenance)) {
            if (!identical(workflowTableFileIdentity(restored$path), restored$file_identity)) {
                cli::cli_abort("restored dependency changed", class = "saved_entity_corrupt")
            }
            dependencies[[name]]$source_provenance <- dependencies[[name]]$source
            dependencies[[name]]$source <- restored$path
        }
    }
    dependencies
}

#' Map only existing project output areas used by the DIA GUI consumers.
#' @param paths Existing experiment path list.
#' @return Named native destination roots; no directory is created.
#' @noRd
diaNativeGuiRoots <- function(paths) {
    roots <- list(source = paths$source_dir, protein_qc = paths$protein_qc_dir,
        peptide_qc = paths$peptide_qc_dir, da = paths$da_output_dir)
    if (!is.null(paths$protein_qc_dir)) roots$publication_graphs <- paths$publication_graphs_dir %||%
        file.path(dirname(paths$protein_qc_dir), "publication_graphs")
    roots[!vapply(roots, is.null, logical(1))]
}

#' The archive destinations the export writes itself after its request exists (KIT-206): the export's
#' `prepare_outputs` (`runProtNormExportSessionWorkflow`) and the Summary's refresh (`refreshDIANativeSummaryArchive`)
#' write them, so `assertDIANativeDependenciesPresent` does not require them beforehand.
#' @noRd
DIA_NATIVE_EXPORT_WRITTEN_FILES <- paste0("source/", c("filtered_session_summary.txt", "accession_cleanup_results.RDS",
    "qc_params.RDS", "fasta_metadata.RDS", "ruv_optimization_results.RDS", "mixed_species_analysis.RDS",
    "aa_seq_tbl_final.RDS", "uniprot_dat_cln.RDS"))

#' Refuse a native export whose declared file is absent before its request exists (KIT-206, SD-3): the source of every
#' dependency, other than the files the export writes itself (`DIA_NATIVE_EXPORT_WRITTEN_FILES`), must be present, not
#' a link and not a directory (what staging's `workflowTableFileIdentity` accepts).
#' @param dependencies Named source/destination file dependencies.
#' @return TRUE invisibly, or an error of class `workflow_export_dependency_missing`.
#' @noRd
assertDIANativeDependenciesPresent <- function(dependencies) {
    for (spec in dependencies) {
        if (!is.list(spec) || isTRUE(spec$destination %in% DIA_NATIVE_EXPORT_WRITTEN_FILES)) next
        source <- spec$source
        if (!is.character(source) || length(source) != 1L || is.na(source)) next
        link <- Sys.readlink(source)
        if (!file.exists(source) || !is.na(link) && nzchar(link) || isTRUE(file.info(source)$isdir)) {
            # the table the correlation filter writes: the step is named, not the file
            rlang::abort(if (grepl("^(ruv_)?normalised_results_cln_with_replicates[.]tsv$", basename(source)))
                protNormCorrelationStepText() else sprintf(paste("the file %s that this export needs is missing from %s;",
                "run the step that writes it, then export again."), basename(source), dirname(source)),
                class = "workflow_export_dependency_missing")
        }
    }
    invisible(TRUE)
}

# DIA with limpa: what the RUV covariates step writes into the protein QC folder; a session holds those that exist.
DIA_RUV_COVARIATES_FILES <- c("ruv_covariates_design.tsv", "ruv_adjusted_protein_matrix.tsv",
    "ruv_covariates_optimization.tsv", "ruv_covariates_cancor.png")

#' Whether the session's analysis computed RUV covariates on DIA with limpa (covariates or correction mode).
#' @noRd
protSessionRuvCovariatesComputed <- function(manager) {
    tryCatch(withWorkflowStateScope(manager, function() {
        any(vapply(intersect(c("ruv_covariates", "ruv_corrected"), diaStateHistory(manager)), function(state) {
            record <- readComponentMetadata(manager, getDIAStateReference(manager, state))
            !is.null(record$data$products$ruv_covariates_science) && !identical(record$config$ruv_applied, FALSE)
        }, logical(1)))
    }), error = function(error) {
        logger::log_warn(logger::skip_formatter(paste("The session's RUV record could not be read:",
            conditionMessage(error))))
        FALSE
    })
}

#' Sessions saved before they listed the RUV covariates step's files: those files are the session's own only where it
#' lists none of them, records that the step ran, and the file is not newer than its save.
#' @param files The project's files, `<area>/<relative path>`, named by the full path.
#' @param listed The session's files, `<area>/<relative path>`.
#' @param saved The session's save time, or NULL where it records none.
#' @return A logical per file.
#' @noRd
protSessionOwnCovariatesFiles <- function(files, listed, manager, saved) {
    names <- paste0("protein_qc/", DIA_RUV_COVARIATES_FILES)
    own <- files %in% names & file.mtime(as.character(names(files))) <= (saved %||% -Inf)
    own[is.na(own)] <- FALSE
    if (!any(own) || any(names %in% listed) || !protSessionRuvCovariatesComputed(manager)) return(logical(length(files)))
    own
}

#' Whether the steps of the table in use include the RUV covariates step: its files then belong to that table. A table
#' taken back to before the step ("Skip RUV", or the correlation filter applied again) has not.
#' @noRd
protSessionRuvStepInTable <- function(manager) {
    tryCatch(withWorkflowStateScope(manager, function() {
        any(c("ruv_covariates", "ruv_corrected") %in% diaStateHistory(manager))
    }), error = function(error) {
        logger::log_warn(logger::skip_formatter(paste("The session's RUV step could not be read:",
            conditionMessage(error))))
        FALSE
    })
}

#' The RUV covariates step's files that a session holds: those of the table in use, and the search table only where that
#' run made one (a file of an earlier run that could not be removed is not this run's).
#' @param metadata The session's metadata.
#' @return File names in the protein QC folder.
#' @noRd
protSessionRuvFilesHeld <- function(manager, metadata) {
    if (!protSessionRuvStepInTable(manager)) return(character())
    if (is.data.frame(metadata$ruv_optimization_result$optimization_results)) return(DIA_RUV_COVARIATES_FILES)
    setdiff(DIA_RUV_COVARIATES_FILES, "ruv_covariates_optimization.tsv")
}

#' The step's files that are in the project and that the session does not hold. The session records their content, so that
#' loading it in the same project leaves them where they are and asks nothing about them.
#' @return MD5 sums named `protein_qc/<file>`, or NULL.
#' @noRd
protSessionRuvFilesLeft <- function(manager, metadata) {
    folder <- manager$.context$experiment_paths$protein_qc_dir
    if (is.null(folder)) return(NULL)
    names <- setdiff(DIA_RUV_COVARIATES_FILES, protSessionRuvFilesHeld(manager, metadata))
    names <- names[file.exists(file.path(folder, names))]
    if (!length(names)) return(NULL)
    stats::setNames(as.list(unname(tools::md5sum(file.path(folder, names)))), paste0("protein_qc/", names))
}

#' A logical per project file: one the session recorded as left in the project, unchanged since.
#' @param files The project's files, `<area>/<relative path>`, named by the full path.
#' @param left `protSessionRuvFilesLeft` as the session holds it.
#' @noRd
protSessionLeftUnchanged <- function(files, left) {
    out <- files %in% names(left)
    out[out] <- unname(tools::md5sum(as.character(names(files)[out]))) == unlist(left[files[out]], use.names = FALSE)
    out[is.na(out)] <- FALSE
    out
}

# The note that ties the correlation filter's figure to its table (`noteProtCorrelationFigure`). A session holds it beside
# the figure; the Copy takes the figure only where the note matches the table in use.
DIA_CORRELATION_FIGURE_NOTE <- "protein_qc/.correlation_figure.json"

#' Include declared scientific/report artifacts, not a blanket project backup.
#' @param manager Native owner with experiment paths.
#' @param metadata Frozen metadata for the export.
#' @return File specifications including execution dependencies and existing QC assets.
#' @noRd
collectDIANativeGuiFiles <- function(manager, metadata) {
    paths <- manager$.context$experiment_paths
    if (is.null(paths$source_dir) || is.null(paths$protein_qc_dir)) {
        cli::cli_abort("native export lacks its project output paths", class = "saved_entity_scope")
    }
    roots <- diaNativeGuiRoots(paths)
    specs <- resolveDIANativeDependencies(manager)
    add <- function(area, relative) {
        if (isSessionCodeFile(relative)) return(invisible(NULL))
        source <- file.path(roots[[area]], relative)
        destination <- paste(area, relative, sep = "/")
        key <- paste0("gui_", sprintf("%05d", length(specs) + 1L))
        specs[[key]] <<- list(source = source, destination = destination)
    }
    # KIT-206 (SD-3): the results file the run wrote (`results_file`); metadata saved before it (a later Summary
    # refresh of an earlier export) names the file by its RUV setting, as before.
    results_file <- if (is.character(metadata$results_file) && length(metadata$results_file) == 1L) {
        metadata$results_file
    } else {
        final_stub <- paste0(if (!identical(metadata$ruv_mode, "skip")) "ruv_" else "",
            "normalised_results_cln_with_replicates")
        paste0(final_stub, ".tsv")
    }
    # KIT-271 (VAL-317): on DIA with limpa the table is `normalised_` (before any RUV step); a project written by an
    # earlier build holds the `ruv_` file only, which is then the file the export lists (the new name first).
    if (identical(manager$workflow_type, "DIA_LIMPA")) {
        held <- paste0(c("", "ruv_"), "normalised_results_cln_with_replicates.tsv")
        held <- held[file.exists(file.path(roots$protein_qc, held))]
        if (length(held)) results_file <- held[[1L]]
    }
    add("protein_qc", results_file)
    protein_names <- c("normalized_protein_matrix_pre_ruv.tsv", "remove_proteins_with_only_one_rep.tsv",
        paste0("proteomics_composite_QC_figure.", c("png", "pdf", "rds", "placeholders")),
        paste0(rep(c("pre_norm", "post_norm", "ruv_corrected"), each = 4L), "_",
            rep(c("pca", "density", "rle", "correlation"), 3L), ".png"), "ruv_corrected_cancor.png",
        # KIT-327: the figure of the RUV factors against the design, when the run wrote one
        ruvFactorsDesignFileName(), protSessionRuvFilesHeld(manager, metadata), basename(DIA_CORRELATION_FIGURE_NOTE))
    for (name in protein_names[file.exists(file.path(roots$protein_qc, protein_names))]) add("protein_qc", name)
    source_files <- c(accession_cleanup_results = "accession_cleanup_results.RDS",
        qc_params = "qc_params.RDS", fasta_metadata = "fasta_metadata.RDS",
        ruv_optimization_result = "ruv_optimization_results.RDS",
        mixed_species_analysis = "mixed_species_analysis.RDS",
        aa_seq_tbl_final = "aa_seq_tbl_final.RDS", uniprot_dat_cln = "uniprot_dat_cln.RDS")
    for (field in names(source_files)) {
        value <- metadata[[field]]
        if (!is.null(value) && (!is.data.frame(value) || nrow(value) > 0L)) add("source", source_files[[field]])
    }
    add("source", "filtered_session_summary.txt")
    if (file.exists(file.path(roots$source, "config.ini"))) add("source", "config.ini")
    if (file.exists(file.path(roots$source, "study_parameters.txt"))) add("source", "study_parameters.txt")
    if (file.exists(file.path(roots$source, "analysis_record.json"))) add("source", "analysis_record.json")
    if (!is.null(roots$peptide_qc) && file.exists(file.path(roots$peptide_qc, "peptide_values_imputed.tsv"))) {
        add("peptide_qc", "peptide_values_imputed.tsv")
    }
    graph_root <- file.path(roots$publication_graphs, "filtering_qc")
    if (dir.exists(graph_root)) {
        files <- list.files(graph_root, pattern = "[.](png|pdf|rds)$", recursive = TRUE, full.names = FALSE)
        for (name in files) add("publication_graphs", paste0("filtering_qc/", name))
    }
    if (!is.null(manager$.context$snapshot$da_results)) {
        if (!is.null(roots$da) && dir.exists(roots$da)) {
            files <- list.files(roots$da, recursive = TRUE, full.names = FALSE)
            if (length(files) > 10000L) cli::cli_abort("DA output inventory exceeds limits")
            for (name in files) add("da", name)
        }
        for (area in c("Volcano_Plots", "NumSigDaMolecules", "Heatmap")) {
            directory <- file.path(roots$publication_graphs, area)
            if (dir.exists(directory)) for (name in list.files(directory, recursive = TRUE))
                add("publication_graphs", paste(area, name, sep = "/"))
        }
    }
    specs
}

#' Whether the comparisons saved in the window are not those of its session file: they make the file out of date
#' without a new analysis. FALSE, with a warning in the log, where the file's cannot be read.
#' @noRd
diaSessionComparisonsMoved <- function(workflowData) {
    tryCatch({
        context <- workflowData$state_manager$.context
        # after a load, with no export of this window yet, the loaded file's
        held <- context$owned_export$metadata_reference %||% context$native_metadata_reference
        !is.null(held) && !identical(diaNativeComparisons(shiny::isolate(workflowData$contrasts_tbl)$contrasts),
            diaNativeComparisons(resolveDIAStateValue(context, held)$contrasts_tbl$contrasts))
    }, error = function(e) {
        logger::log_warn(logger::skip_formatter(paste("The session file's comparisons could not be read:",
            cli::ansi_strip(conditionMessage(e)))))
        FALSE
    })
}

#' Refresh the automatic native archive for the completed Summary generation.
#' @param workflow Current workflow with accepted state and result references.
#' @param source_dir Existing native publication directory.
#' @param force TRUE writes the file again also where the table and the comparisons are those it holds: its files are
#'   collected anew from the project.
#' @return Completed native publication; no assay or S4 is reconstructed.
#' @noRd
refreshDIANativeSummaryArchive <- function(workflow, source_dir, force = FALSE) {
    manager <- workflow$state_manager
    context <- manager$.context
    assertDIAExportReady(manager)
    owned <- context$owned_export
    if (is.null(owned$metadata_reference)) {
        # KIT-216 (SD-2, VAL-179): a class, so the Summary's Save can write the rest and say so (T2).
        cli::cli_abort(protSessionAfterEnrichmentTexts()$export_missing, class = "workflow_export_missing")
    }
    # The file also follows the comparisons saved in the window: it may be older than them without a new analysis.
    saved <- shiny::isolate(workflow$contrasts_tbl)
    metadata <- resolveDIAStateValue(context, owned$metadata_reference)
    if (!force && identical(owned$generation, context$head$entity_id) && identical(diaNativeComparisons(saved$contrasts),
            diaNativeComparisons(metadata$contrasts_tbl$contrasts))) return(invisible(owned))
    # KIT-206 (SD-1): the archive is not re-written from a head that is not the normalisation tab's last result.
    assertProtNormExportHeadCurrent(manager, owned$extra_references$correlation_filtered)
    # The comparisons last saved, and the record of them that a later load compares the project's file with.
    metadata["contrasts_tbl"] <- list(saved)
    if (!is.null(metadata$project_inputs)) {
        metadata$project_inputs["contrasts"] <- list(diaRecordedComparisons(context, saved$contrasts, source_dir))
    }
    metadata$design_files_behind <- if (isTRUE(context$design_files_behind)) TRUE
    # KIT-216 (I05, I04): the RUV statement and the normalisation method of the run, as the export states them.
    run <- resolveDIARuvRunDescription(manager)
    if (!is.null(run$ruv_mode)) {
        metadata$ruv_mode <- run$ruv_mode
        metadata$ruv_applied <- !run$ruv_mode %in% c("skip", "none")
    } else if (!is.null(diaLimpaNoRuvMode(manager))) {
        # KIT-276: the head carries no RUV result (a correlation re-applied after RUV, or a Skip).
        metadata$ruv_mode <- "none"
        metadata$ruv_applied <- FALSE
        metadata["ruv_k"] <- list(NULL)
        # KIT-276 (VAL-389): the exported sweep goes with it, so that its project file is not written back.
        metadata["ruv_optimization_result"] <- list(NULL)
    }
    metadata$normalization_method <- resolveDIANormalisationMethod(manager, run, metadata$normalization_method)
    metadata$r6_current_state_name <- manager$current_state
    metadata$r6_state_history <- manager$state_history
    metadata$correlation_skipped <- if (workflowCorrelationWasSkipped(manager, "correlation_filtered")) TRUE
    for (field in c("da_ui_params", "enrichment_ui_params", "enrichment_organism_filter")) {
        metadata[field] <- list(workflow[[field]])
    }
    # The first export's configuration is re-used: the formula is the one analysed or saved last, as the bus holds it.
    metadata$config_list <- setOmicsDesignFormula(metadata$config_list,
        shiny::isolate(workflow$config_list)$deAnalysisParameters$formula_string)
    metadata$export_timestamp <- Sys.time()
    metadata$project_identity <- ensureTrxSessionProject(source_dir)
    # KIT-108 F104-01 (D5): a store exported before KIT-108 holds no template; it is filled as the report step resolves
    # it. A stored value is kept.
    metadata$report_template <- metadata$report_template %||%
        resolveProtSummaryReportTemplate(workflow, catFn = function(...) invisible(NULL))$templateFilename
    # KIT-277: the FASTA table and the annotation are those of the bus NOW, as an export made at this moment states them (an
    # organism Save removes the annotation; the earlier export's stored copy would declare a file that is gone).
    for (field in c("aa_seq_tbl_final", "uniprot_dat_cln")) metadata[field] <- list(workflow[[field]])
    metadata["ruv_files_left"] <- list(protSessionRuvFilesLeft(manager, metadata))
    runDIANativeSessionExport(manager, metadata, source_dir,
        extra_references = owned$extra_references,
        dependencies = collectDIANativeGuiFiles(manager, metadata),
        prepare_outputs = function(metadata, request) {
            saveProtNormExportMetadataFiles(metadata, source_dir, strict = TRUE)
            # As the user's export writes them (R/mod_prot_norm_session_helpers.R): the files the archive declares.
            for (field in c("aa_seq_tbl_final", "uniprot_dat_cln")) {
                value <- metadata[[field]]
                if (is.data.frame(value) && nrow(value) > 0L) saveRDS(value, file.path(source_dir, paste0(field, ".RDS")))
            }
            summary <- buildProtNormExportSummaryContent(metadata, request$archive_name,
                timeFn = function() metadata$export_timestamp)
            writeLines(summary, file.path(source_dir, "filtered_session_summary.txt"))
        })
}

#' Export a real S4 RDS only in response to an explicit compatibility request.
#' @param manager Current owner; completed native outputs are never modified here.
#' @param path Requested RDS destination.
#' @param state_name Optional selected state.
#' @return Destination path after atomic publication; failures leave the native session valid.
#' @noRd
exportDIAS4Compatibility <- function(manager, path, state_name = NULL) {
    temporary <- tempfile(".s4-compatibility-", tmpdir = dirname(path))
    on.exit(unlink(path.expand(temporary), expand = FALSE), add = TRUE)
    withDIAStateScope(manager, function() {
        object <- manager$getState(state_name)
        if (!isS4(object)) cli::cli_abort("there is no protein table to export yet")
        saveRDS(object, temporary, version = 3)
        invisible(NULL)
    })
    syncWorkflowExportPaths(temporary, dirname(path))
    if (!file.rename(temporary, path)) cli::cli_abort("the RDS file could not be written to the project folder")
    syncWorkflowExportPaths(c(path, dirname(path)), dirname(path))
    invisible(path)
}

#' VAL-1254: proteomics' form of `trxSessionLoadRule`, for every route that writes a session's files into a project.
#' A session is loaded into an empty project or into its own analysis, which the project's identity file or a
#' byte-identical result table shows (session files of v0.9.0 to v0.9.2 carry no identity). Files of that analysis which
#' differ from the session, or were written after it, are set aside, never deleted, after the caller has asked. Another
#' analysis is refused with nothing changed, and the project's identity file is never replaced by another project's.
#' @param imported `list(manager, dependencies)`.
#' @param metadata The session's metadata (`project_identity`, `export_timestamp`).
#' @param previous The owner that holds the open project's analysis.
#' @param paths The experiment paths.
#' @param replace The user has answered that the differing files may be set aside.
#' @param own The caller knows the session is this project's (an `.rds` in the project's own session folder).
#' @param settings,timed,exported Passed to `restoreDIANativeGuiFiles()`; `settings` and `timed` also say which
#'   differences are tolerated.
#' @return `list(created, aside)`: `restoreDIANativeGuiFiles`' value and `setAsideOmicsSessionFiles`' value or NULL. A
#'   condition of class `prot_session_confirm` asks the question; `trx_session_refused` refuses.
#' @noRd
protRestoreSessionFiles <- function(imported, metadata, previous, paths, replace = FALSE, own = FALSE, rds = FALSE,
    settings = NULL, timed = TRUE, exported = NULL) {
    restore <- function() restoreDIANativeGuiFiles(imported, paths, settings, timed = timed, exported = exported)
    if (is.null(paths$source_dir)) return(list(created = restore(), aside = NULL))
    roots <- diaNativeGuiRoots(paths)
    targets <- trxSessionTargets(imported, roots)
    checkTrxSessionLinks(roots, targets)
    files <- trxSessionFolderFiles(roots)
    history <- if (inherits(previous, "DIAStateAdapter")) setdiff(unlist(previous$getHistory()), "initial")
    held <- vapply(targets, function(entry) file.exists(entry$target), logical(1))
    differs <- held
    differs[held] <- vapply(targets[held], function(entry) {
        !identical(describeDIANativeFile(entry$target), describeDIANativeFile(entry$source))
    }, logical(1))
    # What opening tolerates (a formula saved later, an annotation looked up again) is the project's newer file: it
    # stays, and is never moved aside for the session's older one.
    differs[differs] <- vapply(targets[differs], function(entry) {
        !omicsSessionToleratedChange(entry$source, entry$target, settings, timed)
    }, logical(1))
    relative <- vapply(targets, function(entry) {
        paste(entry$area, substring(entry$target, nchar(entry$root) + 2L), sep = "/")
    }, "")
    conflicting <- stats::setNames(relative[differs], names(targets)[differs])
    # Text files the application writes again after a session file was made (a Save, a later export).
    derived <- conflicting %in% paste0("source/", c("study_parameters.txt", "analysis_record.json",
        "filtered_session_summary.txt")) | conflicting == DIA_CORRELATION_FIGURE_NOTE
    empty <- !length(history) && !any(files != "source/config.ini")
    identity <- metadata$project_identity
    evidence <- vapply(targets, function(entry) {
        entry$area %in% c("protein_qc", "peptide_qc", "da") && grepl("[.]tsv$", entry$target) &&
            isTRUE(file.size(entry$target) > 0)
    }, logical(1)) & !differs
    # The project's own identity, the project this analysis was taken from (the second line), or the same result tables.
    # A session without a record opens with its own design (the design check has refused one none of whose samples is
    # in this project).
    own <- own || !timed || !is.null(identity) && identical(readTrxSessionProject(paths$source_dir), identity) ||
        omicsSessionLoadedFrom(paths$source_dir, identity, targets, protSessionDesignRecord(imported$manager)) ||
        any(evidence)
    if (!empty && !own) {
        # An `.rds` records no project identity, so only that much can be said of it.
        if (rds && is.null(identity)) {
            rlang::abort(sprintf(trxSessionRefusalTexts("proteomics")$unknown, "no project name"), class = "trx_session_refused")
        }
        named <- c(conflicting[!derived & conflicting != "source/config.ini"], files)[[1L]]
        rlang::abort(sprintf(paste("This project holds a different analysis (its file %s does not belong to the one in the",
            "session), so the session was not loaded and nothing was changed. Start another project and load the session",
            "there."), named), class = "trx_session_refused")
    }
    aside <- conflicting
    if (!empty) {
        saved <- metadata$export_timestamp %||% Sys.time()
        area <- sub("/.*", "", files)
        same <- names(files) %in% names(targets)[held & !differs] |
            protSessionLeftUnchanged(files, metadata$ruv_files_left) |
            protSessionOwnCovariatesFiles(files, relative, imported$manager, metadata$export_timestamp)
        results <- area == "da" | grepl("^publication_graphs/(Volcano_Plots|NumSigDaMolecules|Heatmap)/", files)
        newer <- area %in% c("protein_qc", "peptide_qc", "publication_graphs") &
            file.mtime(as.character(names(files))) > saved + 60
        # An `.rds` holds no import tables: those written after it was saved are of a later import.
        imported_later <- rds & area == "source" & basename(as.character(names(files))) != "config.ini" &
            file.mtime(as.character(names(files))) > saved + 60
        later <- c(files[!same & (results | newer | imported_later)], omicsSessionOutsideFiles(paths, "proteomics", saved + 60))
        unsaved <- length(history) > 0L &&
            !identical(previous$.context$owned_export$generation, previous$.context$head$entity_id) &&
            !identical(previous$.context$trx_saved_generation, previous$.context$head$entity_id)
        # A Summary save, a report, a copy or a figure only adds to an analysis: where the session holds every result and
        # normalised table of the folders byte for byte, nothing is asked or moved. An `.rds` holds no tables.
        tables <- area %in% c("da", "protein_qc", "peptide_qc") & grepl("[.](tsv|tab|csv|xlsx|parquet)$", files)
        only_adds <- !rds && !unsaved && any(tables) && all(same[tables]) && !any(!derived)
        if (!only_adds && (unsaved || length(later) || any(!derived))) {
            if (!replace) {
                logger::log_info(logger::skip_formatter(paste("The session load asks first. Files of the project the session",
                    "does not hold as they are:", paste(unique(c(conflicting, later)), collapse = ", "))))
                newer_tables <- any(tables & !same & file.mtime(as.character(names(files))) > saved)
                rlang::abort(paste(c(if (newer_tables)
                    "The results or normalised data in this project's folder come from a later analysis.",
                    sprintf(paste("This project holds results, figures or work that are not part of the data saved %s.",
                        "Loading it moves those files into a folder named replaced_by_session_load in %s, where they are",
                        "kept. Work that was not exported is lost. Load it?"), format(saved, "%Y-%m-%d %H:%M"),
                        paths$source_dir)), collapse = " "), class = "prot_session_confirm")
            }
            aside <- c(conflicting, later[!names(later) %in% names(conflicting)])
        } else {
            aside <- conflicting[0L] # nothing differs but settings texts and added files: the project's own are kept
        }
    }
    aside <- if (length(aside)) setAsideOmicsSessionFiles(aside, paths$source_dir)
    completed <- FALSE
    on.exit(if (!completed && !is.null(aside)) aside$rollback())
    created <- restore()
    completed <- TRUE
    list(created = created, aside = aside)
}

#' The project's identity after a load: a session that carries one records it as `recordOmicsSessionLoaded` does.
#' @noRd
recordProtSessionLoaded <- function(source_dir, identity, manager = NULL) {
    if (is.null(identity)) return(invisible(ensureTrxSessionProject(source_dir)))
    invisible(recordOmicsSessionLoaded(source_dir, identity, protSessionDesignRecord(manager)))
}

#' The id of the design table the analysis holds: a design save replaces it, normalisation and differential analysis do
#' not. A proteomics session archive carries no design file, so this is what tells its analysis from another one of the
#' same project.
#' @noRd
protSessionDesignRecord <- function(manager) {
    snapshot <- manager$.context$snapshot
    (snapshot$design_current %||% snapshot$gui_references$data_cln)$entity_id
}

#' What a load says about the files it set aside, or NULL.
#' @noRd
protSessionAsideText <- function(aside) {
    if (is.null(aside)) return(NULL)
    sprintf("Files that are not part of this data were moved aside into %s.", aside$folder)
}

#' TRUE when a project's file differs from a session's only in a way every omic's load tolerates: a formula saved
#' later in `config.ini` (`diaNativeFormulaOnlyChange`), or an annotation looked up again. The project's file stays.
#' @noRd
omicsSessionToleratedChange <- function(archived, target, settings = NULL, timed = TRUE) {
    diaNativeFormulaOnlyChange(archived, target, settings, timed) || diaNativeSameAnnotation(archived, target)
}

#' TRUE when a project's `config.ini` differs from its archived copy only in what the app writes when a formula or the
#' design is saved or run: the formula line, the time recorded under it, settings brought up to the values the session
#' itself holds (a design save writes the applied quality control settings over the earlier ones), and the
#' `[ruvParameters]` section a design save adds to a file that had none. A setting removed, a value the session does not
#' hold and a changed comment still count as a change. A file without the app's time was not written by the app,
#' except beside a session without a record (`timed = FALSE`): earlier versions wrote no time.
#' @param settings The session's configuration (`config_list`), or NULL: then no setting may differ.
#' @noRd
diaNativeFormulaOnlyChange <- function(archived, target, settings = NULL, timed = TRUE) {
    if (basename(target) != "config.ini" || timed && is.null(readOmicsDaFormulaTime(dirname(target)))) return(FALSE)
    # every line but blanks, headings, the formula and its time, named by its section and key
    entries <- function(file) {
        lines <- trimws(readLines(file, warn = FALSE))
        heading <- grepl("^\\[", lines)
        section <- c("", lines[heading])[cumsum(heading) + 1L]
        keep <- nzchar(lines) & !heading & !grepl("^formula_string\\s*=|^; formula saved:", lines)
        key <- ifelse(grepl("^;", lines), lines, trimws(sub("=.*$", "", lines)))
        stats::setNames(sub("\\s*=\\s*", "=", lines[keep]), paste(section, key)[keep])
    }
    before <- entries(archived)
    after <- entries(target)
    held <- character()
    if (length(settings)) {
        written <- tempfile(fileext = ".ini")
        on.exit(unlink(path.expand(as.character(written)), expand = FALSE), add = TRUE)
        ini::write.ini(settings, written)
        held <- entries(written)
    }
    if (!all(names(before) %in% names(after))) return(FALSE)
    changed <- is.na(before[names(after)]) | unname(before[names(after)]) != unname(after)
    asHeld <- !is.na(held[names(after)]) & unname(held[names(after)]) == unname(after)
    all(!changed | (asHeld %in% TRUE))
}

#' Restore archived GUI files only into vacant or byte-identical destinations, and beside a `config.ini` whose formula
#' alone has changed since (the project's file is kept).
#' @param imported Fully validated native session.
#' @param paths Existing destination experiment paths.
#' @param settings The session's configuration, against which a rewritten `config.ini` is judged.
#' @return The files this call created (character, possibly empty), invisibly, so a failed or
#'   stale Open can remove them again (KIT-013); conflicting projects are not overwritten. Its
#'   attribute `kept`, set only when there are any, names the project's own files that were kept.
#' @noRd
restoreDIANativeGuiFiles <- function(imported, paths, settings = NULL, timed = TRUE, exported = NULL) {
    roots <- diaNativeGuiRoots(paths)
    copies <- list()
    kept <- character()
    # The settings file and the analysis record describe one analysis: where the project holds either of them in another
    # version than the session file, neither of the session file's is restored beside it.
    pair <- paste0("source/", c("study_parameters.txt", "analysis_record.json"))
    ownPair <- any(vapply(pair, function(destination) {
        target <- file.path(roots[["source"]], basename(destination))
        if (!file.exists(target)) return(FALSE)
        held <- Filter(function(dependency) identical(dependency$destination, destination), imported$dependencies)
        !length(held) || !identical(describeDIANativeFile(target), describeDIANativeFile(held[[1L]]$path))
    }, logical(1)))
    conflicts <- character()
    for (dependency in imported$dependencies) {
        parts <- strsplit(dependency$destination, "/", fixed = TRUE)[[1L]]
        if (!parts[[1L]] %in% names(roots)) next
        root <- normalizePath(roots[[parts[[1L]]]], winslash = "/", mustWork = TRUE)
        relative <- paste(parts[-1L], collapse = "/")
        checkSavedEntityPath(imported$manager$.context$store, relative)
        # A file that could run as code (the report template is one) is never written from a session file, whatever
        # wrote it.
        if (isSessionCodeFile(relative)) {
            logger::log_warn(logger::skip_formatter(paste("Not written from the session file:", dependency$destination)))
            next
        }
        target <- file.path(root, relative)
        parent <- dirname(target)
        while (!dir.exists(parent)) parent <- dirname(parent)
        canonical <- normalizePath(parent, winslash = "/", mustWork = TRUE)
        if (!identical(canonical, root) && !startsWith(canonical, paste0(root, "/"))) {
            cli::cli_abort("native artifact destination escapes project", class = "saved_entity_path")
        }
        source <- describeDIANativeFile(dependency$path)
        if (file.exists(target)) {
            if (!identical(describeDIANativeFile(target), source) && !diaNativeFormulaOnlyChange(dependency$path, target, settings, timed) &&
                    !diaNativeSameAnnotation(dependency$path, target)) {
                # The project's own note of its figure stays: the Copy checks it against the table in use.
                if (identical(dependency$destination, DIA_CORRELATION_FIGURE_NOTE)) next
                # Text files the application writes again after a session file was made (a Save, a later export): the
                # project's own file is kept.
                if (dependency$destination %in% c(pair, "source/filtered_session_summary.txt")) {
                    kept <- c(kept, basename(target))
                    next
                }
                if (!diaNativeAnalysisOutput(dependency$destination)) conflicts <- c(conflicts, dependency$destination)
            }
        } else if (!(ownPair && dependency$destination %in% pair)) {
            copies[[target]] <- list(source = dependency$path, description = source, root = root)
        }
    }
    if (length(conflicts)) {
        steps <- paste(diaNativeConflictStep(conflicts), collapse = " and the ")
        cli::cli_abort(paste("The {steps} of this project changed after the session was saved, so the session was not",
            "opened.", diaNativeLaterSessionText(paths$source_dir, exported), diaNativeRefusalAdvice()),
            class = "saved_entity_conflict")
    }
    created <- character()
    completed <- FALSE
    on.exit(if (!completed) discardDIANativeGuiFiles(created), add = TRUE)
    for (target in names(copies)) {
        spec <- copies[[target]]
        if (!dir.exists(dirname(target))) dir.create(dirname(target), recursive = TRUE)
        created <- c(created, target)
        if (!file.copy(spec$source, target, overwrite = FALSE) ||
            !identical(describeDIANativeFile(target), spec$description)) {
            cli::cli_abort("native artifact restore failed", class = "saved_entity_write")
        }
        syncWorkflowExportPaths(c(target, dirname(target), spec$root), spec$root)
    }
    completed <- TRUE
    if (length(kept)) attr(created, "kept") <- kept
    # the session file's settings file and record that were left out, and the project's own of the pair it does not hold
    held <- basename(pair)[pair %in% vapply(imported$dependencies, function(dependency) dependency$destination, "")]
    left <- held[held %in% kept | !file.exists(file.path(roots[["source"]], held))]
    if (length(left)) {
        attr(created, "left_out") <- left
        only <- setdiff(basename(pair), held)
        attr(created, "project_only") <- only[file.exists(file.path(roots[["source"]], only))]
    }
    invisible(created)
}

#' The note on the project's own files that an Open kept, and on the session file's settings file and analysis record
#' that were not restored. A file is named only when the session file holds another version of it.
#' @return A string, or NULL when there is nothing to say.
#' @noRd
diaNativeKeptFilesText <- function(kept, source_dir, left_out = NULL, project_only = NULL) {
    words <- c(study_parameters.txt = "settings file", analysis_record.json = "analysis record")
    listed <- function(names) paste(words[names], collapse = " and ")
    not_restored <- if (length(left_out)) paste0("The session file's ", listed(left_out),
        if (length(left_out) == 1L) " was not restored" else " were not restored")
    if (length(kept)) return(paste0("This project already holds its own ", paste(kept, collapse = " and "), " in ",
        source_dir, ", which ", if (length(kept) == 1L) "differs" else "differ", " from the session file's. ",
        if (length(kept) == 1L) "It was kept." else "They were kept.",
        if (!is.null(not_restored)) paste0(" ", not_restored, ".")))
    if (is.null(not_restored)) return(NULL)
    paste0(not_restored, ": this project already holds its own ", listed(project_only), " in ", source_dir, ".")
}

#' Remove the GUI files a restore created, after the Open that restored them failed.
#' @param created Paths returned by `restoreDIANativeGuiFiles`.
#' @return NULL invisibly.
#' @noRd
discardDIANativeGuiFiles <- function(created) {
    for (target in created) if (file.exists(target)) unlink(path.expand(target), expand = FALSE)
    invisible(NULL)
}

#' Remove the private session folder an Open just replaced (hand-off item 5, CORE-014).
#' @param root The replaced manager's project root (its store directory's parent).
#' @param keep The adopted manager's project root; never removed.
#' @param paths Experiment paths whose `source_dir` must contain the folder.
#' @return TRUE when the folder was removed, FALSE when the rule did not apply, invisibly. Only the
#'   application's own dot-prefixed folders directly under the project's source directory qualify
#'   (`.dia-native-*`, `.dia-native-import-*`, `.dia-gui-adoption-*`); a user's folder is never
#'   touched.
#' @noRd
removeDIAReplacedSessionFolder <- function(root, keep, paths) {
    if (!is.character(root) || length(root) != 1L || is.na(root) || !dir.exists(root) ||
        !is.list(paths) || !is.character(paths$source_dir) || !dir.exists(paths$source_dir)) {
        return(invisible(FALSE))
    }
    root <- normalizePath(root, winslash = "/", mustWork = TRUE)
    source <- normalizePath(paths$source_dir, winslash = "/", mustWork = TRUE)
    kept <- if (is.character(keep) && length(keep) == 1L && dir.exists(keep)) normalizePath(keep, winslash = "/") else ""
    if (identical(root, kept) || !identical(dirname(root), source) ||
        !grepl("^[.]dia-(native|native-import|gui-adoption)-", basename(root))) {
        return(invisible(FALSE))
    }
    unlink(path.expand(root), recursive = TRUE, expand = FALSE)
    invisible(!dir.exists(root))
}

#' KIT-276: "none" on DIA with limpa when the head's history holds a normalisation-tab state but no RUV state (the RUV
#' description is then NULL: a correlation applied again after a RUV step, or a Skip); NULL otherwise, so that the tab's
#' own setting still speaks before any normalisation.
#' @param manager The session's owner.
#' @return `"none"` or NULL.
#' @noRd
diaLimpaNoRuvMode <- function(manager) {
    if (!identical(tryCatch(manager$workflow_type, error = function(e) NULL), "DIA_LIMPA")) return(NULL)
    if (any(c("correlation_filtered", "ruv_covariates", "ruv_corrected") %in% diaStateHistory(manager))) "none"
}

#' Gather the existing export metadata without materializing historical states.
#' @param workflow_data,norm_data,input Existing GUI data owners and settings.
#' @return Metadata value and explicitly named extra descriptor roots.
#' @noRd
collectDIANativeSessionMetadata <- function(workflow_data, norm_data, input) {
    manager <- workflow_data$state_manager
    if (!isDIANativeSession(manager)) cli::cli_abort("native DIA session is not active", class = "saved_entity_scope")
    context <- manager$.context
    state <- context$snapshot$current_state
    summary <- context$snapshot$state_metadata[[state]]
    if (is.null(summary)) {
        # KIT-216 (VAL-175, T4): the head is not a protein table (a peptide or result state); the text says so truly.
        cli::cli_abort(sprintf(protSessionAfterEnrichmentTexts()$not_a_table, state), class = "saved_entity_unsupported")
    }
    config <- workflow_data$config_list
    global <- config$globalParameters
    # KIT-042: no refusal by `use_limpa` here; the limpa route is a workflow type of its own (KIT-046), and the
    # in-memory limpa route never attaches an owner.
    extra <- list()
    for (field in c("data_tbl", "data_cln")) {
        value <- workflow_data[[field]]
        if (!is.null(value)) extra[[field]] <- saveDIAOwnedValue(value, field, manager)
    }
    correlation <- norm_data$correlation_filtered_obj
    if (!is.null(correlation)) extra$correlation_filtered <-
        saveDIAOwnedValue(correlation, "correlation_filtered_obj", manager)
    for (field in c("normalization_input_reference", "normalized_protein_obj", "ruv_normalized_obj")) {
        if (isSavedWorkflowReference(norm_data[[field]])) extra[[field]] <- norm_data[[field]]
    }
    # KIT-206 (SD-3): the results file and the RUV statement follow the run, not the tab's RUV setting: the file the
    # correlation's writer names (`publishDIAReferenceCorrelation`), the mode the tab's RUV summary reads.
    results_file <- resolveProtNormCorrelationTableNames(manager, norm_data$ruv_optimization_result,
        workflow_data$ruv_optimization_result, messageFn = function(...) invisible(NULL))$tsvFilename
    run <- resolveDIARuvRunDescription(manager)
    ruv_mode <- run$ruv_mode %||% diaLimpaNoRuvMode(manager) %||% input$ruv_mode
    metadata <- list(r6_current_state_name = state, r6_state_history = context$snapshot$state_history,
        contrasts_tbl = workflow_data$contrasts_tbl, design_matrix = workflow_data$design_matrix,
        config_list = config, export_timestamp = Sys.time(),
        # KIT-216 (I04, E-5): the method that was run, not the tab's selector (`resolveDIANormalisationMethod`).
        normalization_method = resolveDIANormalisationMethod(manager, run, input$norm_method),
        ruv_mode = ruv_mode, ruv_applied = !ruv_mode %in% c("skip", "none"), results_file = results_file,
        ruv_k = norm_data$best_k,
        correlation_threshold = norm_data$correlation_threshold,
        output_policy = "native_first_v1",
        # KIT-042: the owner's type (the store identity, KIT-020) is authoritative; the config and the state's
        # own record are fallbacks for stores written before the type was set at import.
        workflow_type = context$store$identity$workflow_id %||% global$workflow_type %||% summary$workflow_type %||% "DIA",
        # KIT-108 F104-01 (D5): the route's template as the report step resolves it (the route by type, a compatible
        # requested template honoured, a stale one ignored), not the config's or the state's own value (NULL since KIT-046).
        report_template = resolveProtSummaryReportTemplate(workflow_data, catFn = function(...) invisible(NULL))$templateFilename,
        # KIT-046 (KIT-042 audit F-08): the export's limpa flag follows the owner's type, nothing else.
        use_limpa = identical(context$store$identity$workflow_id %||% global$workflow_type %||% summary$workflow_type %||% "DIA", "DIA_LIMPA"),
        limpa_applied = identical(context$store$identity$workflow_id %||% global$workflow_type %||% summary$workflow_type %||% "DIA", "DIA_LIMPA"),
        limpa_parameters = NULL, limpa_dpc_quant_results = NULL,
        final_protein_count = summary$proteins, final_sample_count = summary$samples)
    for (field in c("fasta_metadata", "accession_cleanup_results", "ruv_optimization_result",
        "qc_params", "protein_counts", "mixed_species_analysis", "aa_seq_tbl_final", "uniprot_dat_cln",
        "data_format", "data_type", "column_mapping", "ruv_control_list",
        "design_renames", "da_ui_params", "enrichment_ui_params", "enrichment_organism_filter"))
        metadata[field] <- list(workflow_data[[field]])
    # `da_ui_params` also marks a file as written after its run (`reopenedProtDaFormula`): not recorded where the run's
    # formula is no longer the one in the configuration. A load then takes the settings from the archive's own results.
    squeeze <- function(x) gsub("\\s", "", x)
    ran <- metadata$da_ui_params$formula_string
    held <- config$deAnalysisParameters$formula_string
    if (length(ran) && length(held) && !identical(squeeze(ran), squeeze(held))) metadata["da_ui_params"] <- list(NULL)
    if (workflowCorrelationWasSkipped(manager, "correlation_filtered")) metadata$correlation_skipped <- TRUE
    # VAL-1254: the RUV options of the last run, put back on the tab by a load.
    metadata$ruv_run_inputs <- norm_data$ruv_run_inputs
    metadata["ruv_files_left"] <- list(protSessionRuvFilesLeft(manager, metadata))
    list(metadata = metadata, references = extra)
}

#' Build the existing DA view from one native head, never its full history.
#' @param manager Live native adapter.
#' @param metadata_reference Saved session metadata.
#' @param extra_references Named GUI-owned references.
#' @return Legacy-shaped current-state view for the existing DA validator.
#' @noRd
resolveDIANativeSessionView <- function(manager, metadata_reference, extra_references) {
    context <- manager$.context
    metadata <- resolveDIAStateValue(context, metadata_reference)
    state <- context$snapshot$current_state
    if (usesDIAReferenceStates(manager)) {
        metadata$current_s4_object <- getDIAStateReference(manager, state)
        metadata$correlation_filtered_s4 <- if (hasDIAState(manager, "correlation_filtered"))
            getDIAStateReference(manager, "correlation_filtered") else metadata$current_s4_object
        metadata$state_metadata <- readDIAStateMetadata(manager, metadata$current_s4_object)$data$slots
    } else {
        metadata$current_s4_object <- materializeDIAStateRecord(context, context$snapshot$states[[state]])$data
        metadata$correlation_filtered_s4 <- if (is.null(extra_references$correlation_filtered))
            metadata$current_s4_object else resolveDIAOwnedValue(extra_references$correlation_filtered, manager)
    }
    metadata$r6_current_state_name <- state
    metadata$r6_state_history <- context$snapshot$state_history
    metadata
}

#' Resolve only an unchanged completed native publication owned by this session.
#' @param manager Current native adapter.
#' @param pointer_path Expected latest pointer in the active project.
#' @return Minimal DA view, or NULL for a genuine external restore.
#' @noRd
resolveDIANativeOwnedExport <- function(manager, pointer_path) {
    if (!isDIANativeSession(manager)) return(NULL)
    context <- manager$.context
    checkWorkflowEntityStore(context$store)
    assertDIAExportReady(manager)
    request <- context$owned_export
    if (!identical(request$format, "native_v1") ||
        !identical(request$identity, context$store$identity) ||
        !identical(request$generation, context$head$entity_id) ||
        !file.exists(pointer_path) || file.size(pointer_path) > 8192 ||
        !identical(normalizePath(pointer_path, winslash = "/"), request$latest_path)) return(NULL)
    pointer <- jsonlite::read_json(pointer_path)
    if (!identical(pointer$status, "complete") || !identical(pointer$request_id, request$request_id) ||
        !identical(pointer$generation, request$generation) ||
        !identical(pointer$archive, basename(request$archive_path)) ||
        !identical(pointer$sha256, request$archive_sha256) || !file.exists(request$completion) ||
        !identical(workflowTableFileIdentity(request$archive_path), request$archive_identity)) {
        cli::cli_abort("owned native publication changed", class = "saved_entity_corrupt")
    }
    resolveDIANativeSessionView(manager, request$metadata_reference, request$extra_references)
}

#' Resolve the single archive named by a bounded project latest pointer.
#' @param pointer_path Native latest pointer.
#' @return Verified archive path; external loading still validates its contents.
#' @noRd
readDIANativeLatestPath <- function(pointer_path) {
    readDIANativeLatestArtifact(pointer_path)$path
}

#' Resolve a native publication and retain its validated digest for this copy operation.
#' @param pointer_path Existing bounded latest pointer.
#' @return Path and already-verified byte description.
#' @noRd
readDIANativeLatestArtifact <- function(pointer_path) {
    if (!file.exists(pointer_path) || file.size(pointer_path) > 8192) {
        cli::cli_abort("native latest pointer is missing or oversized", class = "saved_entity_corrupt")
    }
    pointer <- jsonlite::read_json(pointer_path)
    if (!identical(pointer$schema, "multischolar.dia_native_latest.v1") ||
        !identical(pointer$status, "complete") || !is.character(pointer$archive) ||
        length(pointer$archive) != 1L ||
        !grepl("^filtered_session_[0-9]{8}_[0-9]{6}_native-export-[A-Za-z0-9_-]+[.]msdia[.]tar$", pointer$archive)) {
        cli::cli_abort("native latest pointer is invalid", class = "saved_entity_corrupt")
    }
    path <- file.path(dirname(pointer_path), pointer$archive)
    actual <- describeDIANativeFile(path)
    if (!isTRUE(actual$bytes == pointer$bytes) || !identical(actual$sha256, pointer$sha256)) {
        cli::cli_abort("latest native archive differs", class = "saved_entity_corrupt")
    }
    list(path = path, description = actual)
}

#' Whether the project's last exported session file describes the current table.
#' @param manager The session's owner; NULL (nothing to compare with) is taken as current.
#' @param source_dir Directory holding the native latest pointer.
#' @return "current"; "older" (made before the table last changed); "missing" (none was made); "damaged" (its record
#'   or the file it names cannot be read).
#' @noRd
diaNativeSessionFileState <- function(manager, source_dir) {
    if (is.null(manager)) return("current")
    pointer <- file.path(source_dir, "filtered_session_latest.json")
    if (!file.exists(pointer)) return("missing")
    generation <- tryCatch({
        readDIANativeLatestArtifact(pointer)
        jsonlite::read_json(pointer)$generation
    }, error = function(e) {
        logger::log_error(logger::skip_formatter(paste("Exported session record:", conditionMessage(e))))
        e
    })
    if (inherits(generation, "error")) return("damaged")
    if (identical(generation, manager$.context$head$entity_id)) "current" else "older"
}

#' Copy a completed portable native session for an included file consumer.
#' @param source_dir Directory containing the completed native latest pointer.
#' @param destination Explicit archive filename, never an S4 RDS filename.
#' @return Published archive path after independent byte verification.
#' @noRd
copyDIANativeSessionArtifact <- function(source_dir, destination) {
    if (!endsWith(destination, ".msdia.tar")) {
        cli::cli_abort("native artifact requires an archive filename", class = "saved_entity_path")
    }
    pointer <- file.path(source_dir, "filtered_session_latest.json")
    artifact <- readDIANativeLatestArtifact(pointer)
    source <- artifact$path
    root <- normalizePath(dirname(destination), winslash = "/", mustWork = TRUE)
    temporary <- tempfile(".native-copy-", tmpdir = root)
    log_path <- tempfile(".native-copy-log-", tmpdir = root)
    on.exit(unlink(path.expand(c(temporary, log_path)), expand = FALSE), add = TRUE)
    expected <- artifact$description
    if (file.exists(destination) && identical(describeDIANativeFile(destination, log_path), expected)) {
        return(destination)
    }
    snapshotWorkflowFile(source, temporary, log_path)
    if (!identical(describeDIANativeFile(temporary, log_path), expected)) {
        cli::cli_abort("native artifact copy differs", class = "saved_entity_corrupt")
    }
    syncWorkflowExportPaths(temporary, root)
    if (!file.rename(temporary, destination)) {
        cli::cli_abort("native artifact publication failed", class = "saved_entity_write")
    }
    syncWorkflowExportPaths(c(destination, root), root)
    destination
}

#' Recognize the supported pre-protein DIA checkpoint boundary.
#' @param manager Existing workflow owner.
#' @return Whether its selected state is a supported peptide checkpoint.
#' @noRd
isDIAPeptideCheckpoint <- function(manager) {
    !is.null(manager) && identical(manager$workflow_type, "DIA") &&
        manager$current_state %in% c("raw_data_s4", "qvalue_filtered",
            "protein_peptide_filtered", "precursor_rollup", "intensity_filtered",
            "sample_filtered", "replicate_filtered", "imputed")
}

#' Validate the supported peptide checkpoint route before staging or replacement.
#' @param metadata Workflow/checkpoint metadata; no assay hydration.
#' @return NULL invisibly.
#' @noRd
validateDIAPeptideCheckpointRoute <- function(metadata) {
    # KIT-046: the archive's workflow type names its route; the retired quantification field is not read.
    global <- metadata$config_list$globalParameters
    if (!identical(metadata$workflow_type %||% "DIA", "DIA") || isTRUE(global$use_limpa) ||
        isTRUE(metadata$use_limpa) || isTRUE(metadata$limpa_applied) ||
        !is.null(metadata$limpa_parameters) || !is.null(metadata$limpa_dpc_quant_results)) {
        cli::cli_abort("peptide checkpoint archives support the DIA IQ route only",
            class = "saved_entity_unsupported")
    }
    invisible(NULL)
}

#' Validate every metadata field consumed during peptide checkpoint restoration.
#' @param metadata Native archive metadata.
#' @return NULL invisibly; invalid metadata cannot replace a live owner.
#' @noRd
validateDIAPeptideCheckpointMetadata <- function(metadata) {
    checkSavedWorkflowPayload(metadata)
    validateDIAPeptideCheckpointRoute(metadata)
    design <- metadata$peptide_design
    valid_design <- function(value) is.data.frame(value) && nrow(value) > 0L &&
        all(c("Run", "group") %in% names(value)) && !anyNA(value$Run) &&
        !anyDuplicated(value$Run) && all(nzchar(as.character(value$Run)))
    if (!identical(metadata$checkpoint_kind, "peptide-qc") ||
        !identical(metadata$workflow_type, "DIA") || !is.list(metadata$config_list) ||
        !valid_design(metadata$design_matrix) || !is.list(design) ||
        !valid_design(design$design_matrix) ||
        !(is.character(design$groups) || is.factor(design$groups)) ||
        !(is.character(design$factors) || is.factor(design$factors)) ||
        !is.character(design$removed_samples) || !is.data.frame(design$contrasts) ||
        !is.character(design$formula) || length(design$formula) != 1L ||
        is.na(design$formula) || !nzchar(design$formula) ||
        !is.list(metadata$column_mapping) ||
        !is.character(metadata$column_mapping$run_col) ||
        length(metadata$column_mapping$run_col) != 1L ||
        is.na(metadata$column_mapping$run_col) || !nzchar(metadata$column_mapping$run_col)) {
        cli::cli_abort("peptide checkpoint restore metadata is incomplete or invalid",
            class = "saved_entity_invalid")
    }
    invisible(NULL)
}

#' Require a quiescent workflow before checkpoint save or replacement.
#' @param workflow_data,session Existing GUI owners.
#' @return NULL invisibly.
#' @noRd
checkDIAPeptideCheckpointIdle <- function(workflow_data, session, saving = FALSE) {
    app <- session$userData$workflow_execution
    if (inherits(app, "WorkflowExecutionApplication") && !is.null(app$active)) {
        cli::cli_abort("wait for the running action before saving or opening a checkpoint",
            class = "workflow_execution_busy")
    }
    manager <- workflow_data$state_manager
    if (inherits(manager, "DIAStateAdapter")) assertDIAExportReady(manager,
        allow_action = if (saving) "session-export" else NULL)
    invisible(NULL)
}

#' Save peptide history with the existing portable native archive and publisher.
#' @param workflow_data,session,paths Existing GUI state, session and project paths.
#' @return Existing publication receipt. No assay is returned.
#' @noRd
saveDIAPeptideCheckpoint <- function(workflow_data, session, paths) {
    validateDIAPeptideCheckpointRoute(workflow_data)
    checkDIAPeptideCheckpointIdle(workflow_data, session, saving = TRUE)
    manager <- workflow_data$state_manager
    if (!isDIAPeptideCheckpoint(manager)) {
        cli::cli_abort(paste("No checkpoint was saved, because the data are no longer peptides: they have been rolled up to",
            "proteins. To keep your work, press 'Export Filtered Data Session' on the Normalisation step once it is done."),
            class = "saved_entity_unsupported")
    }
    design_reader <- session$userData$peptide_checkpoint_design
    if (!is.function(design_reader)) cli::cli_abort("Design checkpoint metadata is unavailable")
    if (!isDIANativeSession(manager)) {
        # Saving a resident workflow exports a staged shadow. It never replaces
        # the live owner, including when export fails.
        manager <- stageDIAGUIReferenceOwner(manager, paths)
        on.exit(closeDIAStateAdapter(manager), add = TRUE)
        prepared <- prepareDIAGUIReferences(manager, workflow_data)
        snapshot <- new.env(parent = emptyenv())
        for (field in c("config_list", "contrasts_tbl", "design_matrix", "fasta_metadata",
            "accession_cleanup_results", "ruv_optimization_result", "qc_params", "protein_counts",
            "mixed_species_analysis", "aa_seq_tbl_final", "uniprot_dat_cln", "data_format",
            "data_type", "column_mapping", "design_renames")) snapshot[[field]] <- workflow_data[[field]]
        snapshot$state_manager <- manager
        snapshot$data_tbl <- prepared$data_tbl
        snapshot$data_cln <- prepared$data_cln
        workflow_data <- snapshot
    }
    # Early checkpoints have no normalized-protein summary. The existing archive
    # permits metadata records; keep the later-stage collector/DA contract intact.
    metadata <- list(workflow_type = "DIA", checkpoint_kind = "peptide-qc",
        r6_current_state_name = manager$current_state, r6_state_history = manager$getHistory(),
        export_timestamp = Sys.time(), peptide_design = design_reader(), ruv_mode = "skip")
    for (field in c("config_list", "design_matrix", "contrasts_tbl", "qc_params",
        "aa_seq_tbl_final", "uniprot_dat_cln", "data_format", "data_type", "column_mapping",
        "fasta_metadata", "accession_cleanup_results")) metadata[field] <- list(workflow_data[[field]])
    references <- lapply(c("data_tbl", "data_cln"), function(field) {
        saveDIAOwnedValue(workflow_data[[field]], field, manager)
    })
    names(references) <- c("data_tbl", "data_cln")
    collected <- list(metadata = metadata, references = references)
    collected$metadata$config_list <- prepareDIAStateRecord(
        list(data = NULL, config = collected$metadata$config_list))$config
    collected$metadata$project_identity <- ensureTrxSessionProject(paths$source_dir)
    validateDIAPeptideCheckpointMetadata(collected$metadata)
    output <- file.path(paths$source_dir, "peptide-checkpoints")
    if (!dir.exists(output) && !dir.create(output)) cli::cli_abort("cannot create checkpoint directory")
    dependencies <- resolveDIANativeDependencies(manager)
    roots <- diaNativeGuiRoots(paths)
    # Only existing peptide outputs belong to an early checkpoint. The later
    # normalization exporter still requires its own protein outputs.
    for (area in intersect(c("peptide_qc", "publication_graphs"), names(roots))) {
        source <- if (area == "publication_graphs") file.path(roots[[area]], "filtering_qc") else roots[[area]]
        if (!dir.exists(source)) next
        files <- list.files(source, "[.](tsv|csv|png|pdf|rds)$", recursive = TRUE, full.names = TRUE)
        if (length(files) > 10000L) cli::cli_abort("checkpoint output inventory exceeds limits")
        for (file in files) {
            relative <- substring(file, nchar(roots[[area]]) + 2L)
            dependencies[[paste0("peptide_gui_", length(dependencies) + 1L)]] <-
                list(source = file, destination = paste(area, relative, sep = "/"))
        }
    }
    runDIANativeSessionExport(manager, collected$metadata, output,
        extra_references = collected$references, dependencies = dependencies)$publication
}

#' The sentences a refused peptide checkpoint is answered with (DRAFT wording for the owner).
#' @noRd
diaPeptideCheckpointRefusalTexts <- function() {
    list(
        damaged = paste("The file could not be read as a complete peptide checkpoint, so it was not opened. The open project is",
            "unchanged. Choose another checkpoint file ending .msdia.tar, or save the checkpoint again."),
        newer = paste("This checkpoint was saved by a newer version of MultiScholaR, so it was not opened. The open project is",
            "unchanged. Update MultiScholaR, then open the file again."),
        write = paste("The checkpoint was not opened because a file could not be written. The open project is unchanged.",
            "Check the free disk space and the permissions of the project folder, then press 'Open peptide checkpoint' again."),
        other = paste("This file is not a peptide checkpoint of a DIA project, so it was not opened. The open project is",
            "unchanged. Choose a file saved with 'Save peptide checkpoint'."))
}

#' Open a validated peptide archive without going through the protein DA loader.
#' @param path Explicit local native archive.
#' @param workflow_data,session,paths Current GUI ownership and project paths.
#' @return Restored state name after a successful owner replacement.
#' @noRd
openDIAPeptideCheckpoint <- function(path, workflow_data, session, paths, replace = FALSE) {
    checkDIAPeptideCheckpointIdle(workflow_data, session)
    previous <- workflow_data$state_manager
    texts <- diaPeptideCheckpointRefusalTexts()
    imported <- openRefusableSessionArchive(path, paths$source_dir, texts)
    manager <- imported$manager
    adopted <- FALSE
    # A failed Open closes the staged owner and removes the private folder it extracted into.
    on.exit(if (!adopted) {
        extracted <- dirname(manager$.context$store$directory)
        closeDIAStateAdapter(manager)
        removeDIAReplacedSessionFolder(extracted, NULL, paths)
    }, add = TRUE)
    metadata <- imported$metadata
    usable <- tryCatch({
        validateDIAPeptideCheckpointMetadata(metadata)
        TRUE
    }, error = function(error) {
        logger::log_error(logger::skip_formatter(paste("The checkpoint was refused:", conditionMessage(error))))
        FALSE
    })
    if (!usable || !identical(metadata$checkpoint_kind, "peptide-qc") || !isDIAPeptideCheckpoint(manager) ||
        !is.data.frame(metadata$peptide_design$design_matrix) ||
        !is.list(metadata$column_mapping) || is.null(metadata$column_mapping$run_col) ||
        !isSavedWorkflowReference(imported$extra_references$data_tbl) ||
        !isSavedWorkflowReference(imported$extra_references$data_cln)) {
        rlang::abort(texts$other, class = "trx_session_refused")
    }
    convertDIANativeLegacyCheckpoints(manager)
    # KIT-222 (owner's OD-3): a design whose sample names hold runs of two marking actions is named on open.
    checkpoint_design <- as.data.frame(metadata$peptide_design$design_matrix)
    if (!"tech_rep_group" %in% names(checkpoint_design) && all(c("group", "replicates") %in% names(checkpoint_design))) {
        checkpoint_design$tech_rep_group <- paste(checkpoint_design$group, checkpoint_design$replicates, sep = "_")
    }
    noteOmicsDesignReplicateKeyCollisionOnOpen(checkpoint_design)
    for (reference in imported$extra_references) validateSavedWorkflowReference(manager$.context$store, reference)
    if (!identical(workflow_data$state_manager, previous)) {
        cli::cli_abort("project changed during checkpoint open", class = "workflow_execution_stale")
    }
    manager$.context$experiment_paths <- paths
    manager$.context$gui_pilot_adopted <- inherits(previous, "DIAStateAdapter") &&
        isTRUE(previous$.context$gui_pilot_adopted)
    manager$.context$native_extra_references <- imported$extra_references
    manager$.context$peptide_design_restore <- c(metadata$peptide_design,
        list(source_reference = imported$extra_references$data_tbl$entity_id))
    fields <- c("state_manager", "data_tbl", "data_cln", "config_list", "design_matrix",
        "contrasts_tbl", "qc_params", "aa_seq_tbl_final", "uniprot_dat_cln", "data_format",
        "data_type", "column_mapping", "fasta_metadata", "accession_cleanup_results",
        "native_session_restored", "state_update_trigger",
        "design_renames", "da_ui_params", "enrichment_ui_params", "enrichment_organism_filter")
    previous_values <- stats::setNames(lapply(fields, function(field) workflow_data[[field]]), fields)
    previous_session_owner <- session$userData$dia_capacity_manager
    restored_files <- character()
    aside <- NULL
    # Register rollback before the first live assignment and before any project file is
    # restored (KIT-013 item 2): a stale or failed Open puts the bus back and removes the
    # files this Open created. Assays remain shared; no deep clone is introduced here.
    on.exit(if (!adopted) {
        for (field in fields) workflow_data[[field]] <- previous_values[[field]]
        session$userData$dia_capacity_manager <- previous_session_owner
        discardDIANativeGuiFiles(restored_files)
        if (!is.null(aside)) aside$rollback()
    }, add = TRUE, after = FALSE)
    files <- protRestoreSessionFiles(imported, metadata, previous, paths, replace)
    restored_files <- files$created
    aside <- files$aside
    if (!identical(workflow_data$state_manager, previous)) {
        cli::cli_abort("project changed during checkpoint open", class = "workflow_execution_stale")
    }
    workflow_data$state_manager <- attachDIAStateSession(manager, session, workflow_data)
    workflowExecutionBoundary("peptide_checkpoint_after_owner_swap")
    for (field in c("data_tbl", "data_cln")) workflow_data[[field]] <- imported$extra_references[[field]]
    # The design and annotation payloads are owned by the bus only (KIT-013 item 1).
    for (field in c("config_list", "design_matrix", "contrasts_tbl", "qc_params",
        "aa_seq_tbl_final", "uniprot_dat_cln", "data_format", "data_type", "column_mapping",
        "fasta_metadata", "accession_cleanup_results", "design_renames", "da_ui_params", "enrichment_ui_params",
        "enrichment_organism_filter")) workflow_data[[field]] <- metadata[[field]]
    workflowExecutionBoundary("peptide_checkpoint_after_metadata")
    restoreDIANativeOrganism(workflow_data, manager)
    recordProtSessionLoaded(paths$source_dir, metadata$project_identity, imported$manager)
    # The pages are told only once nothing can fail any more: they empty what they show of the analysis before.
    workflow_data$filtering_progress <- NULL
    workflow_data$native_session_restored <- Sys.time()
    workflow_data$state_update_trigger <- Sys.time()
    manager$.context$trx_saved_generation <- manager$.context$head$entity_id
    adopted <- TRUE
    dropOmicsOtherFolderNotice()
    if (!is.null(aside)) shiny::showNotification(protSessionAsideText(aside), type = "message", duration = NULL)
    replaced_root <- if (inherits(previous, "DIAStateAdapter")) dirname(previous$.context$store$directory) else NULL
    if (inherits(previous, "DIAStateAdapter")) closeDIAStateAdapter(previous)
    # The replaced private folder is removed only after the previous owner is released and the
    # rollback handler above has exited (KIT-013 item 5); it runs after that handler.
    if (!is.null(replaced_root)) on.exit(if (adopted) removeDIAReplacedSessionFolder(replaced_root,
        dirname(manager$.context$store$directory), paths), add = TRUE, after = TRUE)
    manager$current_state
}
