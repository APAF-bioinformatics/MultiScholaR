# KIT-433 (Route B): the integration STRING enrichment with the reference organism mapping (KIT-167) as the identifier
# source. Declared before the code (ticket KIT-433, section R3.10); each test fails on the base, where the route is absent:
#   R1  the reference organism of a data set's mapping: one UPID, shipped, with a STRING organism, the species asked for;
#       each refusal in its own sentence; no network;
#   R2  the mapper: mapped, unmapped, ambiguous (status and several STRING ids), duplicated by the highest mean (the
#       largest absolute correlation would keep another), the tie rule, a missing mean last, counts adding to the features;
#   R3  the highest-mean function, independent of the page size, equal to an independent computation;
#   R4  the run on the tier-1 corpus (STRING double, no network): the STRING identifiers and species sent, the counts, the
#       floor warning once, `too_few_mapped` unchanged, the identity apart from a plain STRING run, offline replay with a
#       network that fails if called, a mismatched answer refused;
#   R5  the gate: with the option off the tab has no reference control and no request carries the route.

K433_KEY <- "kit433-sentinel-not-a-real-key-Xv4n"
K433_HOST <- "https://version-12-5.string-db.org"

# --- Fixtures ---

k433Features <- function(n = 4L, upid = "UP000008816", accession = NULL, status = NULL) {
    data.frame(feature_id = sprintf("F%02d", seq_len(n)),
        reference_accession_used = if (is.null(accession)) rep("O05154", n) else accession,
        map_status = if (is.null(status)) rep("mapped", n) else status, reference_upid = upid, stringsAsFactors = FALSE)
}

# A reference with a small cross-reference table of our own: A01..A12 one STRING id each, A_TWO two, A_NONE none.
k433Reference <- function(env = parent.frame()) {
    path <- file.path(withr::local_tempdir(.local_envir = env), "reference_xref.tsv")
    table <- data.frame(Entry = c(sprintf("A%02d", 1:12), "A_TWO", "A_NONE"), `Gene Names (primary)` = "",
        `Gene Names (ordered locus)` = "", STRING = c(sprintf("93061.X_%02d;", 1:12), "93061.X_a;93061.X_b;", ""),
        KEGG = "", check.names = FALSE, stringsAsFactors = FALSE)
    utils::write.table(table, path, sep = "\t", quote = FALSE, row.names = FALSE)
    list(upid = "UP000008816", name = "Staphylococcus aureus NCTC 8325", release = "2026_04", string_species = "93061",
        xref = path, xref_sha256 = "not-used")
}

# Twenty ranked features (see the expected classes in the test).
k433MapperInput <- function() {
    ids <- sprintf("F%02d", 1:20)
    accession <- c(sprintf("A%02d", 1:12), "A_TWO", NA, NA, "A_NONE", "A01", "A02", NA, "A03")
    status <- c(rep("mapped", 13L), "unmapped", "ambiguous_group", "mapped", "mapped", "mapped", "ambiguous_gene", "mapped")
    features <- data.frame(feature_id = ids, reference_accession_used = accession, map_status = status,
        reference_upid = "UP000008816", stringsAsFactors = FALSE)
    # F01 has the largest absolute correlation of its pair (F01, F17), F17 the higher mean; F02 and F18 have equal means.
    value <- c(5, 3, 2.9, 2.8, 2.7, 2.6, 2.5, 2.4, 2.3, 2.2, 2.1, 2, 1.9, 1.8, 1.7, 1.6, 1, 0.9, 0.8, NA)
    means <- stats::setNames(10 + seq_along(ids), ids)
    means[c("F01", "F17", "F02", "F18")] <- c(1, 9, 3, 3)
    list(ranked = data.frame(feature_id = ids, value = value, stringsAsFactors = FALSE), features = features, means = means)
}

# --- R1 ---

test_that("KIT-433 R1: the reference organism is read from the single UPID of the features and checked before anything runs", {
    ok <- integrationEnrichmentReferenceOrganism(k433Features(), 93061L)
    expect_identical(ok$upid, "UP000008816")
    expect_identical(ok$string_species, "93061")
    expect_identical(ok$xref_sha256, digest::digest(file = referenceOrganismFiles("UP000008816")$xref, algo = "sha256"))
    expect_identical(integrationEnrichmentReferenceOrganism(k433Features())$string_species, "93061")
    expect_identical(integrationEnrichmentReferenceOrganism(k433Features(), "93061")$name, ok$name)

    refused <- function(features, species = NULL, pattern) {
        condition <- expect_error(integrationEnrichmentReferenceOrganism(features, species),
            class = "integration_enrichment_reference_route")
        expect_s3_class(condition, "integration_enrichment_refused")
        expect_match(conditionMessage(condition), pattern, fixed = TRUE)
    }
    # No mapping columns, no UPID at all, or two references.
    refused(k433Features()[c("feature_id", "reference_accession_used", "map_status")], pattern = "Run the reference mapping step first")
    refused(k433Features(upid = NA_character_), pattern = "Run the reference mapping step first")
    two <- k433Features()
    two$reference_upid[[1L]] <- "UP000000625"
    refused(two, pattern = "Run the reference mapping step first")
    # A reference that is not a shipped one (a user's own).
    refused(k433Features(upid = "supplied"), pattern = "use one of the shipped references")
    # STRING's genome is another strain (SF370): no STRING organism for the reference.
    refused(k433Features(upid = "UP000000750"), pattern = "STRING has no organism for the reference")
    # The species of the request must be the reference's.
    refused(k433Features(), 9606L, pattern = "STRING species 93061")
})

# --- R2 ---

test_that("KIT-433 R2: the mapper classes each feature once; the highest mean keeps one feature of several on one identifier", {
    input <- k433MapperInput()
    mapped <- integrationEnrichmentMapReference(input$ranked, input$features, k433Reference(), input$means)
    status <- stats::setNames(mapped$mapping$status, mapped$mapping$feature_id)
    expect_identical(status[["F17"]], "mapped")
    expect_identical(status[["F01"]], "duplicated")
    expect_identical(status[["F02"]], "mapped")
    expect_identical(status[["F18"]], "duplicated")
    expect_identical(unname(status[c("F13", "F15", "F19")]), rep("ambiguous", 3L))
    expect_identical(unname(status[c("F14", "F16")]), rep("unmapped", 2L))
    expect_identical(status[["F20"]], "missing_value")
    expect_identical(unname(status[sprintf("F%02d", 3:12)]), rep("mapped", 10L))
    expect_identical(mapped$counts, list(features = 20L, mapped = 12L, unmapped = 2L, duplicated = 2L, missing_value = 1L,
        ambiguous = 3L))
    expect_identical(sum(unlist(mapped$counts[-1L])), mapped$counts$features)
    # VAL-1206 APP-11 (IR-07): the two causes of "unmapped" (F14 has no reference accession; F16's accession has no STRING
    # identifier), counted apart, and they add up to the unmapped count.
    expect_identical(mapped$reference$no_partner, 1L)
    expect_identical(mapped$reference$no_string_id, 1L)
    expect_identical(mapped$reference$no_partner + mapped$reference$no_string_id, mapped$counts$unmapped)
    # The list: the kept features in input order, with their STRING identifiers.
    expect_identical(mapped$table$feature_id, c("F02", sprintf("F%02d", 3:12), "F17"))
    expect_identical(mapped$table$identifier, c("93061.X_02", sprintf("93061.X_%02d", 3:12), "93061.X_01"))
    expect_identical(mapped$mapping$mean_value, as.numeric(input$means[mapped$mapping$feature_id]))
    expect_identical(mapped$mapping$reference_accession[mapped$mapping$feature_id == "F13"], "A_TWO")
    expect_identical(mapped$rule$id_type, "reference")
    expect_identical(mapped$rule$floor, 0.5)
    # F01 has the larger absolute correlation: the tab's other rule would keep it; this route keeps the higher mean.
    expect_gt(abs(input$ranked$value[[1L]]), abs(input$ranked$value[[17L]]))
    # A missing mean is last: with F17's mean missing, F01 is kept.
    no_mean <- input$means
    no_mean[["F17"]] <- NA_real_
    again <- integrationEnrichmentMapReference(input$ranked, input$features, k433Reference(), no_mean)
    expect_identical(again$mapping$status[again$mapping$feature_id %in% c("F01", "F17")], c("mapped", "duplicated"))
    # The checksum of the mapping columns read does not depend on the order of the features and changes with a status.
    reversed <- integrationEnrichmentMapReference(input$ranked[20:1, ], input$features, k433Reference(), input$means)
    expect_identical(reversed$reference$mapping_columns_sha256, mapped$reference$mapping_columns_sha256)
    changed <- input$features
    changed$map_status[[14L]] <- "mapped"
    expect_false(identical(integrationEnrichmentMapReference(input$ranked, changed, k433Reference(), input$means)$reference$mapping_columns_sha256,
        mapped$reference$mapping_columns_sha256))
    # Fewer than 10 mapped is refused with the counts, as for every route.
    few <- input$features
    few$reference_accession_used[3:12] <- NA_character_
    condition <- expect_error(integrationEnrichmentMapReference(input$ranked, few, k433Reference(), input$means),
        class = "integration_enrichment_too_few_mapped")
    expect_identical(condition$counts$mapped, 2L)
})

test_that("KIT-433 R2: the mapper counts every STRING identifier of an accession of the shipped reference", {
    xref <- readReferenceCrossReferenceTable(referenceOrganismFiles("UP000008816")$xref)
    entries <- referenceXrefEntries(xref$STRING, "93061.")
    expect_true(all(lengths(entries) <= 1L))
    first <- vapply(entries, function(e) if (length(e) == 1L) e[[1L]] else NA_character_, character(1))
    usable <- which(!is.na(first) & !(first %in% first[duplicated(first)]))[1:12]
    one <- xref$Entry[usable]
    none <- xref$Entry[lengths(entries) == 0L][[1L]]
    features <- k433Features(14L, accession = c(one, none, NA), status = c(rep("mapped", 13L), "unmapped"))
    ranked <- data.frame(feature_id = features$feature_id, value = seq(3, -3, length.out = 14L), stringsAsFactors = FALSE)
    organism <- integrationEnrichmentReferenceOrganism(features, 93061L)
    mapped <- integrationEnrichmentMapReference(ranked, features, organism, stats::setNames(seq_len(14L), features$feature_id))
    expect_identical(mapped$counts$mapped, 12L)
    expect_identical(mapped$counts$unmapped, 2L)
    expect_identical(mapped$table$identifier, unname(first[usable]))
})

# --- The tier-1 corpus with a reference mapping in its proteomics features ---

k433Data <- function() normalizePath(testthat::test_path("..", "testdata", "integration"), mustWork = FALSE)
k433Stored <- function(name) utils::read.delim(file.path(k433Data(), "mofa_reference", paste0(name, ".tsv")),
    check.names = FALSE, stringsAsFactors = FALSE)

k433Trainer <- function() {
    function(views, options) {
        factors <- k433Stored("factors")
        f <- as.matrix(factors[-1L])
        rownames(f) <- factors$biological_sample
        f <- f[colnames(views[[1L]]), , drop = FALSE]
        w <- k433Stored("weights")
        weights <- lapply(stats::setNames(names(views), names(views)), function(view) {
            rows <- w[w$view == view, , drop = FALSE]
            m <- as.matrix(rows[-(1:2)])
            rownames(m) <- paste(view, rows$feature_id, sep = ":")
            m[rownames(views[[view]]), , drop = FALSE]
        })
        v <- k433Stored("variance_explained")
        r2 <- matrix(v$r2_percent, nrow = length(unique(v$factor)), dimnames = list(unique(v$factor), unique(v$view)))
        r2 <- r2[, names(views), drop = FALSE]
        list(factors = f, weights = weights, r2_per_factor = r2, r2_total = colSums(r2), elbo = c(-2, -1), iterations = 186L,
            options = options, versions = list(MOFA2 = "stored reference"), messages = character(),
            model_file = list(bytes = as.raw(1:3), sha256 = strrep("d", 64L), size = 3))
    }
}

# The proteomics features of the corpus gain the mapping columns: feature i takes accession i (mod 300) of the shipped
# reference that has one STRING identifier (so features 301 to 400 share an identifier with features 1 to 100), and the
# last `n_unmapped` features have none. The manifest's checksum of the file is kept true.
k433Tamper <- function(paths, n_unmapped = 20L, settings = TRUE) {
    dir <- file.path(paths$integration_dir, "proteomics")
    path <- file.path(dir, "features_proteomics.parquet")
    features <- as.data.frame(arrow::read_parquet(path), stringsAsFactors = FALSE)
    xref <- readReferenceCrossReferenceTable(referenceOrganismFiles("UP000008816")$xref)
    one <- xref$Entry[lengths(referenceXrefEntries(xref$STRING, "93061.")) == 1L]
    n <- nrow(features)
    features$reference_accession_used <- one[((seq_len(n) - 1L) %% 300L) + 1L]
    features$map_status <- "mapped"
    unmapped <- seq.int(n - n_unmapped + 1L, n)
    features$reference_accession_used[unmapped] <- NA_character_
    features$map_status[unmapped] <- "unmapped"
    features$reference_upid <- "UP000008816"
    # I433-03: the mapping's own identity checksum and settings, as the writers carry them (a table written before they
    # were carried has none).
    if (settings) {
        features <- referenceMappingSettingColumns(features, c(identity_sha256 = strrep("a", 64L), coverage = "80",
            evalue = "1e-05", min_identity = "none"))
    }
    writeIntegrationInputParquet(features, path)
    manifest_path <- file.path(dir, INTEGRATION_INPUT_MANIFEST)
    manifest <- jsonlite::read_json(manifest_path, simplifyVector = FALSE)
    manifest$files[["features_proteomics.parquet"]] <- digest::digest(file = path, algo = "sha256")
    jsonlite::write_json(manifest, manifest_path, auto_unbox = TRUE, pretty = TRUE, digits = NA, null = "null", na = "null")
    invisible(n)
}

k433Project <- function(n_unmapped = 20L, tamper = TRUE, settings = TRUE, .local_envir = parent.frame()) {
    testthat::skip_if_not(dir.exists(file.path(k433Data(), "corpus")), "the tier-1 corpus is not present")
    testthat::skip_if_not(workflowOwnerCapable(), "the integration store needs qs2, DuckDB and Arrow")
    testthat::skip_if_not_installed("httr2")
    root <- withr::local_tempdir(.local_envir = .local_envir)
    results_dir <- file.path(root, "results", "integration")
    paths <- list(base_dir = root, integration_dir = file.path(root, "integration"),
        source_dir = file.path(root, "scripts", "integration"), results_dir = results_dir,
        mofa_tables_dir = file.path(results_dir, "mofa", "tables"), mofa_plots_dir = file.path(results_dir, "mofa", "plots"))
    dir.create(paths$source_dir, recursive = TRUE)
    for (omic in c("lipidomics", "metabolomics", "proteomics", "transcriptomics")) {
        dir <- file.path(paths$integration_dir, omic)
        dir.create(dir, recursive = TRUE)
        stopifnot(all(file.copy(list.files(file.path(k433Data(), "corpus", omic), full.names = TRUE), dir)))
    }
    if (tamper) k433Tamper(paths, n_unmapped, settings)
    manager <- newIntegrationStateOwner(file.path(paths$source_dir, paste0("store-", basename(tempfile()))))
    withr::defer(closeWorkflowStateOwner(manager), envir = .local_envir)
    scan <- integrationScanProject(paths$integration_dir)
    integrationCommitImport(manager, integrationImportRequest(scan, scan$views$view))
    list(manager = manager, run = runIntegrationModel(manager, trainer = k433Trainer()))
}

# A STRING double: every endpoint answered, nothing can reach the network.
k433Mock <- function() {
    json <- function(x) httr2::response(status_code = 200L, headers = list(`Content-Type` = "application/json"),
        body = charToRaw(as.character(jsonlite::toJSON(x, auto_unbox = TRUE))))
    handler <- function(req) {
        endpoint <- sub("[?].*$", "", sub("^.*/", "", httr2::req_get_url(req)))
        switch(endpoint,
            version = json(list(list(string_version = "12.5", string_stable_address = K433_HOST))),
            get_string_ids = {
                fields <- lapply(httr2::req_get_body(req), \(value) utils::URLdecode(as.character(value)))
                ids <- strsplit(fields$identifiers, "\r", fixed = TRUE)[[1L]]
                json(lapply(ids, \(id) list(queryItem = id, queryIndex = match(id, ids) - 1L, stringId = id)))
            },
            valuesranks_enrichment_submit = json(list(list(job_id = "job42", status = "submitted"))),
            valuesranks_enrichment_status = json(list(list(job_id = "job42", status = "success",
                download_url = paste0(K433_HOST, "/api/tsv/download?networkId=abc")))),
            download = httr2::response(status_code = 200L, headers = list(`Content-Type` = "text/tab-separated-values"),
                body = charToRaw(intStringAnswer("KEGG", "sao00010", "Glycolysis", 1.5, 0.001))),
            stop("unexpected endpoint ", endpoint))
    }
    list(handler = handler)
}

k433Network <- function(env = parent.frame()) {
    withr::local_envvar(c(https_proxy = "http://127.0.0.1:9", HTTPS_PROXY = "http://127.0.0.1:9", no_proxy = "",
        NO_PROXY = ""), .local_envir = env)
    httr2::local_mocked_responses(k433Mock()$handler, env = env)
}

# A query that records what the run sent, then asks the double.
k433Query <- function(seen) {
    function(ranked, api_key, species, options) {
        seen$ranked <- ranked
        seen$species <- species
        options$poll_interval_seconds <- 0
        integrationStringRankedEnrichment(ranked, api_key, species, options)
    }
}

k433Request <- function(...) {
    request <- list(factor = "Factor1", view = "proteomics", database = "string",
        id_column = INTEGRATION_ENRICHMENT_REFERENCE_COLUMN, string_species = 93061L)
    changes <- list(...)
    request[names(changes)] <- changes
    request
}

# The mean of each feature of a view, computed independently on the whole matrix: runs averaged per biological sample,
# the mean over the model's samples that have a value.
k433IndependentMeans <- function(manager, value, view) {
    object <- integrationImportedObject(manager)
    table <- object@views[[view]]
    m <- as.matrix(table[-1L])
    design <- object@design_matrix
    design <- design[design$omic == integrationViewOmics(object)[[view]], , drop = FALSE]
    key <- design$biological_sample[match(colnames(m), design$run)]
    x <- vapply(as.character(value$factors$biological_sample), function(s) {
        cols <- which(key == s)
        if (!length(cols)) return(rep(NA_real_, nrow(m)))
        out <- rowMeans(m[, cols, drop = FALSE], na.rm = TRUE)
        out[is.nan(out)] <- NA_real_
        out
    }, numeric(nrow(m)))
    out <- rowMeans(x, na.rm = TRUE)
    out[is.nan(out)] <- NA_real_
    stats::setNames(out, as.character(table$feature_id))
}

# --- R3, R4 ---

test_that("KIT-433 R3 and R4: the run sends the reference's STRING identifiers and species; the highest mean is kept", {
    fixture <- k433Project()
    manager <- fixture$manager
    k433Network()
    seen <- new.env()
    out <- runIntegrationEnrichment(manager, k433Request(), api_key = K433_KEY, query = k433Query(seen))
    value <- out$run$value
    mapping <- value$mapping
    expect_identical(seen$species, 93061L)
    expect_true(all(startsWith(seen$ranked$identifier, "93061.SAOUHSC_")))
    expect_false(anyDuplicated(seen$ranked$identifier) > 0L)
    expect_identical(value$settings$id_type, "reference")
    expect_identical(value$settings$id_column, INTEGRATION_ENRICHMENT_REFERENCE_COLUMN)
    # The classes add up to the ranked features, and the list holds the mapped ones.
    ranked <- sum(out$ranking$value$ranking$status == "ranked")
    counts <- value$mapping_counts
    expect_identical(counts$features, ranked)
    expect_identical(sum(unlist(counts[c("mapped", "unmapped", "duplicated", "missing_value", "ambiguous")])), ranked)
    expect_identical(nrow(seen$ranked), counts$mapped)
    expect_identical(as.integer(value$service$identifiers), counts$mapped)
    expect_identical(counts$ambiguous, 0L)
    expect_gt(counts$duplicated, 0L)
    route <- value$reference_route
    expect_identical(route$resolved, counts$mapped + counts$duplicated)
    expect_identical(route$upid, "UP000008816")
    expect_identical(route$string_species, "93061")
    expect_false(route$below_floor)
    expect_match(route$mapping_columns_sha256, "^[0-9a-f]{64}$")
    expect_identical(route$xref_sha256, digest::digest(file = referenceOrganismFiles("UP000008816")$xref, algo = "sha256"))
    # The last 20 features have no accession: those that were ranked are unmapped.
    features <- integrationImportedObject(manager, fields = c("features", "inputs"))@features$proteomics
    last <- as.character(features$feature_id)[381:400]
    expect_true(all(mapping$status[mapping$feature_id %in% last] == "unmapped"))
    # VAL-1010: the mean is the independent one, and of the features on one identifier the highest mean is the one kept.
    means <- k433IndependentMeans(manager, fixture$run$value, "proteomics")
    expect_equal(mapping$mean_value, as.numeric(means[mapping$feature_id]), tolerance = 1e-12)
    shared <- mapping[mapping$status %in% c("mapped", "duplicated"), , drop = FALSE]
    for (identifier in unique(shared$identifier[duplicated(shared$identifier)])) {
        group <- shared[shared$identifier == identifier, , drop = FALSE]
        expect_identical(sum(group$status == "mapped"), 1L)
        expect_identical(group$mean_value[group$status == "mapped"], max(group$mean_value, na.rm = TRUE))
    }
    # The means in pages of 37 rows are the same (the owner's pages, cut into smaller ones).
    object <- integrationImportedObject(manager, fields = c("features", "design_matrix", "inputs"))
    export <- manager$.context$snapshot$exports$integration_mofa_model
    owner_pages <- integrationStateViewPages(manager, export$source)
    pages <- function(view, columns, kernel) {
        owner_pages(view, columns, function(page, offset) {
            for (start in seq.int(1L, max(1L, nrow(page)), by = 37L)) {
                kernel(page[start:min(nrow(page), start + 36L), , drop = FALSE], offset + start - 1L)
            }
        })
    }
    paged <- integrationEnrichmentFeatureMeans(object, manager, export$source, fixture$run$value, export$parameters,
        "proteomics", mapping$feature_id, pages = pages)
    expect_equal(as.numeric(paged), as.numeric(means[mapping$feature_id]), tolerance = 1e-12)
    # I433-09: a feature with no value in any run has no mean (NA, not NaN); the others are unchanged.
    target <- mapping$feature_id[[1L]]
    blank <- function(view, columns, kernel) {
        owner_pages(view, columns, function(page, offset) {
            page[as.character(page[[1L]]) == target, -1L] <- NA
            kernel(page, offset)
        })
    }
    blanked <- integrationEnrichmentFeatureMeans(object, manager, export$source, fixture$run$value, export$parameters,
        "proteomics", mapping$feature_id, pages = blank)
    expect_true(is.na(blanked[[target]]) && !is.nan(blanked[[target]]))
    expect_equal(as.numeric(blanked[-1L]), as.numeric(paged[-1L]), tolerance = 1e-12)
    # The entry keeps the route in its settings; the result sentences state the counts once, and no warning above the floor.
    entry <- manager$.context$snapshot$exports$integration_mofa_model$enrichment[["Factor1|proteomics|string"]]
    expect_identical(entry$settings$id_column, INTEGRATION_ENRICHMENT_REFERENCE_COLUMN)
    sentences <- integrationEnrichmentSummary(value, entry = out$entry)
    expect_identical(sum(grepl("could be matched to a STRING identifier of", sentences, fixed = TRUE)), 1L)
    expect_false(any(grepl("Interpret it with care", sentences, fixed = TRUE)))
    expect_false(any(grepl("Identifiers in the right form for the database", sentences, fixed = TRUE)))
})

test_that("KIT-433 R4: the route's identity is its own, a plain STRING run keeps its shape, and replay is offline", {
    fixture <- k433Project()
    manager <- fixture$manager
    k433Network()
    plain <- runIntegrationEnrichment(manager, list(factor = "Factor1", view = "proteomics", database = "string"),
        api_key = K433_KEY, query = k433Query(new.env()))
    expect_identical(names(plain$run$value$mapping_counts), c("features", "mapped", "unmapped", "duplicated", "missing_value"))
    expect_null(plain$run$value$reference_route)
    # I433-09: any other identifier column on a STRING request is ignored: the plain route, no reference route.
    other <- runIntegrationEnrichment(manager, list(factor = "Factor1", view = "proteomics", database = "string",
        id_column = "gene_names"), api_key = K433_KEY, query = k433Query(new.env()))
    expect_null(other$run$value$reference_route)
    expect_false(identical(other$run$value$settings$id_type, "reference"))
    # The plain declaration equals the base's: KIT-183 T8 (a) (test-integration-enrichment-tests.R) compares it with a
    # literal; here only that the route's names are additions to it and its fields gain the design matrix.
    expect_identical(integrationEnrichmentOperation(reference = FALSE)$fields, c("features", "inputs"))
    expect_identical(setdiff(integrationEnrichmentOperation(reference = TRUE)$parameters,
        integrationEnrichmentOperation()$parameters), c("id_source", "reference_xref_sha256", "duplicates_rule"))

    seen <- new.env()
    route <- runIntegrationEnrichment(manager, k433Request(), api_key = K433_KEY, query = k433Query(seen))
    expect_false(identical(route$run$reference$entity_id, plain$run$reference$entity_id))

    # Replay from the recorded answer: no network (a query that fails if it is called), the same terms, no note.
    recorded <- integrationRecordedEnrichment(manager)
    comparison <- suppressMessages(integrationReplayEnrichment(manager, recorded,
        query = function(...) stop("kit433: the network was called")))
    expect_identical(comparison$enrichment, "Factor1|proteomics|string")
    expect_true(all(comparison$terms_identical))
    expect_identical(comparison$note, "")
    # I433-09: a replay that asks STRING again takes the same route (the double answers; the terms are equal).
    again <- suppressMessages(integrationReplayEnrichment(manager, recorded, mode = "query_again", api_key = K433_KEY,
        query = k433Query(new.env())))
    expect_identical(again$note, "")
    expect_true(all(again$terms_equal))
    # An answer for another list of identifiers is refused, not used.
    response <- integrationServiceResponseFromTable(recorded[[1L]]$stored)
    response$request$identifiers_sha256 <- strrep("0", 64L)
    expect_error(runIntegrationEnrichment(manager, k433Request(), response = response), class = "integration_enrichment_response_mismatch")
    # A request with another species than the reference's is refused before anything is sent.
    expect_error(runIntegrationEnrichment(manager, k433Request(string_species = 9606L), api_key = K433_KEY,
        query = function(...) stop("kit433: the network was called")), class = "integration_enrichment_reference_route")
})

test_that("KIT-433 R4: below the floor the warning appears once; too few mapped is refused as before; no mapping is refused", {
    low <- k433Project(n_unmapped = 300L)
    k433Network()
    out <- runIntegrationEnrichment(low$manager, k433Request(), api_key = K433_KEY, query = k433Query(new.env()))
    route <- out$run$value$reference_route
    expect_true(route$below_floor)
    expect_lt(route$share, 0.5)
    sentences <- integrationEnrichmentSummary(out$run$value, entry = out$entry)
    expect_identical(sum(grepl("Interpret it with care", sentences, fixed = TRUE)), 1L)
    expect_identical(sum(grepl("could be matched to a STRING identifier of", sentences, fixed = TRUE)), 1L)

    few <- k433Project(n_unmapped = 395L)
    condition <- expect_error(runIntegrationEnrichment(few$manager, k433Request(), api_key = K433_KEY,
        query = function(...) stop("kit433: the network was called")), class = "integration_enrichment_too_few_mapped")
    expect_lt(condition$counts$mapped, 10L)

    none <- k433Project(tamper = FALSE)
    expect_error(runIntegrationEnrichment(none$manager, k433Request(), api_key = K433_KEY,
        query = function(...) stop("kit433: the network was called")), class = "integration_enrichment_reference_route")
})

# --- R4b: the record, its JSON and the Methods text ---

# The record's enrichment block of the owner, as built and as read back from JSON.
k433RecordBlocks <- function(manager) {
    export <- manager$.context$snapshot$exports$integration_mofa_model
    built <- list(enrichment = integrationRecordEnrichmentBlock(manager$.context, export))
    json <- jsonlite::toJSON(built, auto_unbox = TRUE, null = "null", na = "null", digits = NA)
    list(built = built, read = jsonlite::fromJSON(json, simplifyVector = FALSE))
}

test_that("KIT-433 I433-01: with the route off the Methods sentence of a STRING entry is the base's text exactly", {
    fixture <- k433Project()
    k433Network()
    runIntegrationEnrichment(fixture$manager, list(factor = "Factor1", view = "proteomics", database = "string"),
        api_key = K433_KEY, query = k433Query(new.env()))
    s <- integrationRecordScalar
    t <- integrationRecordTexts()
    for (block in k433RecordBlocks(fixture$manager)) {
        entry <- block$enrichment[[1L]]
        service <- entry$service
        sentences <- integrationMethodsEnrichment(block)
        # The base's text: the sentence, one space, the look-up sentence; nothing after it.
        expected <- paste(sprintf(t[["methods_enrich_string"]], s(entry$factor), s(entry$view),
            as.integer(s(entry$mapping_counts$mapped)), as.character(s(service$version$string_version)),
            as.character(s(service$species)), as.character(s(service$queried_at))), integrationRecordLookupSentence(service, t))
        expect_true(expected %in% sentences)
        expect_false(any(grepl(" $", sentences)))
        expect_null(entry$reference_route)
        expect_false(grepl("reference", integrationRecordCountsText(entry), fixed = TRUE))
    }
})

test_that("KIT-433 I433-02 and I433-03: the route's record, counts cell and Methods sentence, built and read from JSON", {
    fixture <- k433Project()
    k433Network()
    out <- runIntegrationEnrichment(fixture$manager, k433Request(), api_key = K433_KEY, query = k433Query(new.env()))
    blocks <- k433RecordBlocks(fixture$manager)
    expect_identical(integrationMethodsEnrichment(blocks$read), integrationMethodsEnrichment(blocks$built))
    route <- out$run$value$reference_route
    for (block in blocks) {
        entry <- block$enrichment[[1L]]
        expect_identical(as.character(entry$reference_route$upid), "UP000008816")
        expect_identical(as.character(entry$reference_route$release), route$release)
        expect_identical(as.character(entry$reference_route$mapping_columns_sha256), route$mapping_columns_sha256)
        expect_identical(as.character(entry$reference_route$xref_sha256), route$xref_sha256)
        expect_identical(as.character(entry$reference_route$identity_sha256), strrep("a", 64L))
        sentences <- integrationMethodsEnrichment(block)
        hit <- sentences[grepl("those of the reference organism mapping", sentences, fixed = TRUE)]
        expect_length(hit, 1L)
        # The settings are the mapping's own, not fixed text; the checksums are named for what they are.
        expect_match(hit, "at least 80 % of both sequences covered, e-value at most 1e-05, no minimum identity", fixed = TRUE)
        expect_match(hit, paste0("the reference mapping's settings ", strrep("a", 64L)), fixed = TRUE)
        expect_match(hit, paste0("the identifier columns read ", route$mapping_columns_sha256), fixed = TRUE)
        expect_match(hit, "UP000008816", fixed = TRUE)
        expect_false(grepl("Fewer than", hit, fixed = TRUE))
        expect_false(grepl(" $", hit))
        cell <- integrationRecordCountsText(entry)
        expect_identical(sum(grepl("reference organism mapping to Staphylococcus aureus NCTC 8325", cell, fixed = TRUE)), 1L)
        expect_false(grepl("fewer than", cell, fixed = TRUE))
    }
})

test_that("KIT-433 I433-02 and I433-03: below the floor each text says so once; a table without the settings says not recorded", {
    low <- k433Project(n_unmapped = 300L, settings = FALSE)
    k433Network()
    runIntegrationEnrichment(low$manager, k433Request(), api_key = K433_KEY, query = k433Query(new.env()))
    for (block in k433RecordBlocks(low$manager)) {
        entry <- block$enrichment[[1L]]
        expect_true(isTRUE(entry$reference_route$below_floor))
        sentences <- integrationMethodsEnrichment(block)
        hit <- sentences[grepl("those of the reference organism mapping", sentences, fixed = TRUE)]
        expect_length(hit, 1L)
        expect_identical(lengths(regmatches(hit, gregexpr("Fewer than 50 % of the features could be matched", hit, fixed = TRUE))), 1L)
        expect_match(hit, "not recorded", fixed = TRUE)
        expect_false(grepl(strrep("a", 64L), hit, fixed = TRUE))
        cell <- integrationRecordCountsText(entry)
        expect_identical(lengths(regmatches(cell, gregexpr("fewer than 50% of the features could be matched", cell, fixed = TRUE))), 1L)
    }
})

# --- R5: the gate ---

test_that("KIT-433 R5: with the reference mapping tool off the tab has no reference control and no request carries the route", {
    withr::local_options(MultiScholaR.reference_mapping = NULL)
    off <- as.character(mod_integration_enrichment_ui("enrich"))
    expect_false(grepl("reference_ui", off, fixed = TRUE))
    expect_false(grepl("reference_route", off, fixed = TRUE))
    input <- list(factor = "Factor1", view = "proteomics", database = "string", reference_route = TRUE)
    expect_null(integrationEnrichmentRequest(input)$id_column)
    withr::local_options(MultiScholaR.reference_mapping = TRUE)
    on <- as.character(mod_integration_enrichment_ui("enrich"))
    expect_true(grepl("enrich-reference_ui", on, fixed = TRUE))
    expect_identical(integrationEnrichmentRequest(input)$id_column, INTEGRATION_ENRICHMENT_REFERENCE_COLUMN)
    # Only for STRING, and only when the control is ticked.
    expect_null(integrationEnrichmentRequest(list(factor = "Factor1", view = "proteomics", database = "string"))$id_column)
    expect_null(integrationEnrichmentRequest(list(factor = "Factor1", view = "proteomics", database = "kegg",
        reference_route = TRUE))$id_column)
    # I433-07: a box ticked for another data set is not the choice for this one, which has no usable reference.
    expect_null(integrationEnrichmentRequest(input, has_reference = FALSE)$id_column)
})
