# KIT-316 (VAL-559 item 3, VAL-562): the product of a diagnostics request, what the record keeps of it, the sentences,
# the plots and the section (R/func_ruv_diagnostics.R, R/mod_omic_norm_ruv_diagnostics.R). T9 (texts), T11 (record
# section), T14 (templates, alternative text, static ids), T15 (technical replicates) and T16 (size, timeout), each as
# far as it can be held on a product. Predictions: docs/qa/workflow-execution/kit/kit-316/predictions.md.
# Every function called here is new, so on base (base + this file) each test fails because the function is absent.

# One assay of 300 features on the S8 layout (4 + 2 against 2 + 4): a batch effect of size `strength` in every feature,
# 60 controls of which the first 20 carry a group shift, a few missing values.
kit316PanelInputs <- function(seed = 31631, strength = 1, technical = FALSE) {
    set.seed(seed)
    group <- rep(c("A", "B"), each = 6L)
    batch <- c(rep("b1", 4L), rep("b2", 2L), rep("b1", 2L), rep("b2", 4L))
    values <- matrix(stats::rnorm(300 * 12, sd = 0.4), 300, 12) + outer(stats::rnorm(300, sd = strength), (batch == "b2") * 1)
    values[1:20, 7:12] <- values[1:20, 7:12] + 0.9 * strength
    values[cbind(201:240, rep(c(1L, 5L, 8L, 12L), 10L))] <- NA_real_
    dimnames(values) <- list(sprintf("F%04d", 1:300), sprintf("s%02d", 1:12))
    design <- data.frame(Run = colnames(values), group = group, batch = batch, stringsAsFactors = FALSE)
    # Technical replicates: three biological samples per group, two injections each, some in both batches.
    units <- if (technical) c("A1", "A2", "A3", "A3", "A1", "A2", "B1", "B2", "B1", "B2", "B3", "B3")
    list(scale = "log2_median", group_column = "group",
        assays = list(proteins = list(values = values, design = design, units = units)))
}

kit316PanelControls <- function() sprintf("F%04d", 1:60)

kit316PanelTexts <- function() omicGuiRuvTexts("proteins")

# Numbers masked: what is left of a sentence is its template with the names.
kit316Masked <- function(sentences) gsub("[0-9][0-9,.]*", "#", sentences)

kit316NumericLeaves <- function(x) {
    leaves <- rapply(x, function(value) as.numeric(value), classes = c("numeric", "integer"), how = "unlist")
    sort(unname(leaves[is.finite(leaves)]))
}

kit316AfterInputs <- function(seed = 31631, strength = 1, legacy = FALSE, technical = FALSE) {
    inputs <- kit316PanelInputs(seed, strength, technical)
    values <- inputs$assays$proteins$values
    set.seed(seed + 1L)
    factors <- matrix(stats::rnorm(12) + (inputs$assays$proteins$design$batch == "b2"), ncol = 1L,
        dimnames = list(colnames(values), "W1"))
    replicate_matrix <- outer(inputs$assays$proteins$design$group, c("A", "B"), "==") * 1
    dimnames(replicate_matrix) <- list(colnames(values), c("A", "B"))
    complete <- values[rowSums(is.na(values)) == 0L, , drop = FALSE]
    inputs$assays$proteins$run <- list(legacy = legacy, terms = factors, test_values = values[61:300, ], all_features = FALSE,
        supplied = TRUE, k = 1L, ruv_values = values, kernel = ruvDiagD8Kernel(complete, replicate_matrix, 1L))
    inputs
}

test_that("the product of the cheap request holds D1, D2 and D5 with what they were computed from, and no feature id", {
    inputs <- kit316PanelInputs()
    product <- buildRuvDiagnosticsProduct("before", "cheap", inputs, control_ids = kit316PanelControls(), state = "state-1")
    expect_identical(product[c("schema", "stage", "part", "requested", "state", "group_column", "batch_column",
        "technical_replicates")], list(schema = "ruv_diagnostics/1", stage = "before", part = "cheap", requested = FALSE,
        state = "state-1", group_column = "group", batch_column = "batch", technical_replicates = FALSE))
    expect_identical(product$scale, list(name = "log2_median", version = "1", offset = NA_real_))
    expect_identical(product$control_list, list(listed = 60L, sha256 = trxControlListSha256(kit316PanelControls())))
    expect_identical(product$seeds, list(row_shuffles = 20261118L, random_factor_sets = 20261204L, label_arrangements = 20261205L))
    expect_identical(product$package_version, as.character(utils::packageVersion("MultiScholaR")))
    expect_identical(names(product$assays), "proteins")
    assay <- product$assays$proteins
    expect_identical(names(assay), c("d1", "d2", "d5"))
    expect_identical(c(assay$d1$status, assay$d2$status, assay$d5$status), c("ok", "ok", "ok"))
    # The values are those of the statistics on the diagnostic scale.
    scaled <- ruvDiagnosticScale(inputs$assays$proteins$values, "log2_median")$values
    expect_identical(assay, computeRuvDiagnostics(scaled, inputs$assays$proteins$design, "group", "cheap",
        control_ids = kit316PanelControls()))
    expect_identical(c(assay$d5$listed, assay$d5$usable), c(60L, 60L))
    # Numbers only: no feature identifier anywhere in the product.
    text <- rapply(product, function(value) value, classes = "character", how = "unlist")
    expect_false(any(grepl("^F[0-9]{4}$", c(text, names(text)))))
    without_list <- buildRuvDiagnosticsProduct("before", "cheap", inputs)
    expect_null(without_list$control_list)
    expect_identical(without_list$assays$proteins$d5, list(status = "no_list"))
})

test_that("the product after a run holds D2, D5 and D7 on the matrix as it is, then D3, D4 and D8; a legacy option is a status", {
    skip_if_not_installed("sva")
    skip_if_not_installed("ruv")
    inputs <- kit316AfterInputs()
    cheap <- buildRuvDiagnosticsProduct("after", "cheap", inputs, control_ids = kit316PanelControls())
    expect_identical(names(cheap$assays$proteins), c("d2", "d5", "d7"))
    expect_identical(cheap$scale, list(name = "as_normalised", version = "1", offset = NA_real_))
    run <- inputs$assays$proteins$run
    expect_identical(cheap$assays$proteins$d7, ruvDiagD7(run$test_values, inputs$assays$proteins$design$group, run$terms))
    expect_identical(cheap$assays$proteins$d2, ruvDiagD2(inputs$assays$proteins$values, inputs$assays$proteins$design$group,
        inputs$assays$proteins$design$batch, omicBatchDeclaration(inputs$assays$proteins$design, "group")))
    shuffle <- buildRuvDiagnosticsProduct("after", "shuffle", inputs, control_ids = kit316PanelControls())
    expect_identical(names(shuffle$assays$proteins), c("d3", "d3_batch", "d4", "d8"))
    expect_identical(shuffle$assays$proteins$d8$status, "ok")
    expect_identical(shuffle$assays$proteins$d8, ruvDiagD8(run$ruv_values, inputs$assays$proteins$design$group,
        kit316PanelControls(), 1L, run$kernel))
    not_supplied <- inputs
    not_supplied$assays$proteins$run$supplied <- FALSE
    expect_identical(buildRuvDiagnosticsProduct("after", "shuffle", not_supplied)$assays$proteins$d8,
        list(status = "not_supplied_controls"))
    legacy <- kit316AfterInputs(legacy = TRUE)
    expect_identical(buildRuvDiagnosticsProduct("after", "cheap", legacy)$assays$proteins$d7, list(status = "legacy_option"))
    expect_identical(buildRuvDiagnosticsProduct("after", "shuffle", legacy)$assays$proteins$d8, list(status = "legacy_option"))
})

test_that("T11 the record section keeps every value at full precision through JSON, as plain lists, without plot values", {
    skip_if_not_installed("sva")
    skip_if_not_installed("ruv")
    inputs <- kit316AfterInputs()
    products <- list(buildRuvDiagnosticsProduct("before", "cheap", inputs, control_ids = kit316PanelControls()),
        buildRuvDiagnosticsProduct("before", "shuffle", inputs, control_ids = kit316PanelControls()),
        buildRuvDiagnosticsProduct("after", "cheap", inputs, control_ids = kit316PanelControls()),
        buildRuvDiagnosticsProduct("after", "shuffle", inputs, control_ids = kit316PanelControls()))
    for (product in products) {
        section <- ruvDiagnosticsRecordSection(product)
        plain <- rapply(section, function(value) is.null(value) || (is.atomic(value) && is.null(dim(value)) && is.null(names(value))),
            how = "unlist")
        expect_true(all(plain))
        expect_identical(section[c("schema", "stage", "part", "seeds", "rng_kind", "package_version")],
            product[c("schema", "stage", "part", "seeds", "rng_kind", "package_version")])
        expect_identical(section$scale$version, "1")
        json <- jsonlite::toJSON(section, auto_unbox = TRUE, digits = I(17), null = "null", na = "null")
        expect_identical(kit316NumericLeaves(jsonlite::fromJSON(json, simplifyVector = FALSE)), kit316NumericLeaves(section))
    }
    shuffle <- ruvDiagnosticsRecordSection(products[[2L]])$assays$proteins
    # The sample-level plot values and the shuffle-by-pattern matrix stay in the product.
    expect_true(is.matrix(products[[2L]]$assays$proteins$d4$scores))
    expect_true(is.matrix(products[[2L]]$assays$proteins$d3$estimate$null_shares))
    expect_identical(intersect(names(shuffle$d4), c("samples", "scores", "group", "labels")), character(0))
    expect_null(shuffle$d3$estimate)
    expect_null(shuffle$d3_batch$estimate)
    expect_identical(shuffle$d3$patterns$share, products[[2L]]$assays$proteins$d3$patterns$share)
    expect_identical(shuffle$d3[c("seed", "permutations", "rng_kind")], products[[2L]]$assays$proteins$d3[c("seed", "permutations", "rng_kind")])
    expect_identical(shuffle$d4$columns$batch$level$case, "enumerated")
    cheap <- ruvDiagnosticsRecordSection(products[[1L]])$assays$proteins
    expect_identical(cheap$d2$level$level, list(median = products[[1L]]$assays$proteins$d2$level$level[["median"]],
        share_above = products[[1L]]$assays$proteins$d2$level$level[["share_above"]]))
    expect_identical(cheap$d1$counts, list(rows = c("A", "B"), columns = c("b1", "b2"), values = list(c(4L, 2L), c(2L, 4L))))
})

test_that("T9 no diagnostics text gives a verdict, and a sentence changes only in its numbers between two data sets", {
    skip_if_not_installed("sva")
    skip_if_not_installed("ruv")
    texts <- kit316PanelTexts()
    diagnostics <- texts[grepl("^diag_", names(texts)) & names(texts) != "diag_head"]
    expect_gt(length(diagnostics), 60L)
    verdicts <- c("recommend", "should", "must", "best", "choose", "better", "worse", "smaller", "larger", "follows", "with care")
    for (word in verdicts) expect_false(any(grepl(word, diagnostics, ignore.case = TRUE)), info = word)
    rendered <- function(seed, strength) {
        inputs <- kit316AfterInputs(seed, strength)
        products <- list(before = list(cheap = buildRuvDiagnosticsProduct("before", "cheap", inputs, control_ids = kit316PanelControls()),
            shuffle = buildRuvDiagnosticsProduct("before", "shuffle", inputs, control_ids = kit316PanelControls())),
            after = list(cheap = buildRuvDiagnosticsProduct("after", "cheap", inputs, control_ids = kit316PanelControls()),
                shuffle = buildRuvDiagnosticsProduct("after", "shuffle", inputs, control_ids = kit316PanelControls())))
        # The count of patterns is set by hand, so that both data sets show the same number of pattern sentences.
        for (stage in c("before", "after")) for (id in c("d3", "d3_batch")) {
            products[[stage]]$shuffle$assays$proteins[[id]]$k <- 2L
            products[[stage]]$shuffle$assays$proteins[[id]]$patterns <- data.frame(pattern = 1:2, share = c(0.31, 0.12) * strength / 2,
                shuffled_mean = c(0.09, 0.08), reached = c(0L, 3L), counted = c(TRUE, TRUE))
            products[[stage]]$shuffle$assays$proteins[[id]]$noise <- 0.69 * strength
            products[[stage]]$shuffle$assays$proteins[[id]]$noise_shuffled <- 0.93
            products[[stage]]$shuffle$assays$proteins[[id]]$pairs <- if (identical(id, "d3")) {
                data.frame(group_a = "A", group_b = "B", label = "B - A", overlap = 1 + 0.04 * strength)
            }
        }
        view <- ruvDiagnosticsView(products, 1L)
        list(view = view, sentences = lapply(stats::setNames(nm = names(view)), function(id) {
            ruvDiagnosticSentences(id, view[[id]]$value, texts, list(stage = view[[id]]$stage, scale = view[[id]]$scale))
        }))
    }
    one <- rendered(31631, 1)
    two <- rendered(31699, 2)
    expect_identical(names(one$sentences), c("d1", "d2", "d3", "d3_batch", "d4", "d5", "d7", "d8"))
    expect_true(all(lengths(one$sentences) > 0L))
    # After a run, the values of the run's stage are shown; D1 is the design's and stays.
    expect_identical(vapply(one$view, function(entry) entry$stage, character(1)),
        c(d1 = "before", d2 = "after", d3 = "after", d3_batch = "after", d4 = "after", d5 = "after", d7 = "after", d8 = "after"))
    for (id in names(one$sentences)) {
        # D1 is the layout's alone (the same in both; two layouts are compared below); the values of every other differ.
        if (!identical(id, "d1")) expect_false(identical(one$view[[id]]$value, two$view[[id]]$value), info = id)
        if (!id %in% c("d1", "d8")) expect_false(identical(one$sentences[[id]], two$sentences[[id]]), info = id)
        expect_identical(kit316Masked(one$sentences[[id]]), kit316Masked(two$sentences[[id]]), info = id)
        for (word in verdicts) expect_false(any(grepl(word, one$sentences[[id]], ignore.case = TRUE)), info = paste(id, word))
    }
    layout <- function(group, batch) {
        design <- data.frame(Run = paste0("s", seq_along(group)), group = group, batch = batch, stringsAsFactors = FALSE)
        ruvDiagnosticSentences("d1", ruvDiagD1(group, batch, omicBatchDeclaration(design, "group")), texts)
    }
    two_batches <- layout(rep(c("A", "B"), each = 6L), rep(c("b1", "b2"), 6L))
    three_batches <- layout(rep(c("A", "B"), each = 6L), rep(c("b1", "b2", "b3"), 4L))
    expect_false(identical(two_batches, three_batches))
    expect_identical(kit316Masked(two_batches), kit316Masked(three_batches))
})

test_that("T14 every sentence is a template of the texts table filled by the formatting helper", {
    texts <- kit316PanelTexts()
    product <- buildRuvDiagnosticsProduct("before", "cheap", kit316PanelInputs(), control_ids = kit316PanelControls())
    d2 <- product$assays$proteins$d2
    d5 <- product$assays$proteins$d5
    level <- function(labels, where, value, distinct) sprintf(texts[["diag_level"]], labels, texts[[where]],
        paste(formatRuvDiagnosticNumber(value, "percent"), "%"), sprintf(texts[["diag_level_enumerated"]],
            formatRuvDiagnosticNumber(distinct, "count")))
    expect_identical(ruvDiagnosticSentences("d2", d2, texts), c(
        sprintf(texts[["diag_d2"]], formatRuvDiagnosticNumber(d2$median, "percent"), formatRuvDiagnosticNumber(d2$features_complete, "count")),
        level("batch", "diag_level_within", d2$level$level[["median"]], 225),
        sprintf(texts[["diag_d2_share"]], formatRuvDiagnosticNumber(d2$share_above_complete, "percent")),
        level("batch", "diag_level_within", d2$level$level[["share_above"]], 225),
        sprintf(texts[["diag_d2_share_all"]], formatRuvDiagnosticNumber(d2$features, "count"), formatRuvDiagnosticNumber(d2$share_above, "percent"))))
    expect_identical(d2$level[c("status", "case", "distinct")], list(status = "ok", case = "enumerated", distinct = 225))
    d5_sentences <- ruvDiagnosticSentences("d5", d5, texts)
    expect_identical(d5_sentences[[1L]], sprintf(texts[["diag_d5"]], formatRuvDiagnosticNumber(d5$below, "count"), "60",
        formatRuvDiagnosticNumber(d5$share, "percent")))
    expect_identical(d5_sentences[[2L]], level("group", "diag_level_among", d5$level$level[["share"]], 462))
    expect_match(d5_sentences[[3L]], "between B and A: the controls are [0-9.]+ log2 lower in A \\(median\\)")
    expect_identical(d5_sentences[4:6], unname(texts[c("diag_d5_either", "diag_d5_normalisation", "diag_d5_unreached")]))
    d1 <- ruvDiagnosticSentences("d1", product$assays$proteins$d1, texts)
    expect_identical(d1, c(sprintf(texts[["diag_d1"]], "2", "2"), sprintf(texts[["diag_d1_separable"]], "B - A")))
    # Statuses are sentences without a number of the diagnostic; a diagnostic that is not shown has none.
    expect_identical(ruvDiagnosticSentences("d2", list(status = "not_computable", reason_code = "same_as_groups"), texts),
        texts[["diag_d2_same_as_groups"]])
    expect_identical(ruvDiagnosticSentences("d2", list(status = "not_declared"), texts), character(0))
    expect_identical(ruvDiagnosticSentences("d5", list(status = "no_list"), texts), character(0))
    expect_identical(ruvDiagnosticSentences("d5", list(status = "no_control_in_data", listed = 12L, found = 0L), texts),
        sprintf(texts[["diag_d5_none_in_data"]], "12"))
    expect_identical(ruvDiagnosticSentences("d7", list(status = "legacy_option"), texts), texts[["diag_legacy"]])
    expect_identical(ruvDiagnosticSentences("d8", list(status = "legacy_option"), texts), texts[["diag_legacy"]])
    expect_identical(ruvDiagnosticSentences("d8", list(status = "outside_validated_size", usable = 49L, k = 1L,
        reason_code = "too_few_controls"), texts), sprintf(texts[["diag_d8_size"]], "50", "5", "49", "1"))
    expect_identical(ruvDiagnosticSentences("d3", list(status = "timed_out", seconds = 300), texts), sprintf(texts[["diag_timed_out"]], "300"))
    expect_identical(ruvDiagnosticSentences("d3", list(status = "not_computed_size", features_complete = 25000L, samples = 120L), texts),
        sprintf(texts[["diag_not_computed_size"]], "25,000", "120"))
    expect_identical(ruvDiagnosticSentences("d3_batch", list(status = "not_computable",
        reason_code = "ruv_factor_count_term_adds_nothing", reason = "x"), texts), texts[["diag_d3_batch_nothing"]])
})

test_that("T14 the section is a labelled region with one static output per assay row, and each plot's alternative text is its sentences", {
    skip_if_not_installed("sva")
    texts <- kit316PanelTexts()
    design <- list(enabled = TRUE, tables = list(first = list(texts = texts)))
    html <- as.character(omicNormRuvDiagnosticsSection(shiny::NS("norm"), design, 2L))
    expect_match(html, "<section class=\"ruv-diagnostics\" aria-label=\"What your data show\">", fixed = TRUE)
    expect_match(html, "<details open>", fixed = TRUE)
    expect_match(html, texts[["diag_head"]], fixed = TRUE)
    expect_identical(regmatches(html, gregexpr("norm-ruv_diag_assay[0-9]+", html))[[1L]], c("norm-ruv_diag_assay1", "norm-ruv_diag_assay2"))
    inputs <- kit316PanelInputs()
    state <- list(before = list(cheap = buildRuvDiagnosticsProduct("before", "cheap", inputs, control_ids = kit316PanelControls()),
        shuffle = buildRuvDiagnosticsProduct("before", "shuffle", inputs, control_ids = kit316PanelControls())))
    view <- ruvDiagnosticsView(state, 1L)
    expect_identical(names(view), c("d1", "d2", "d3", "d3_batch", "d4", "d5"))
    expect_length(ruvDiagnosticsView(state, 2L), 0L)
    tags <- as.character(ruvDiagnosticsAssayTags(view, shiny::NS("norm"), 1L, texts))
    ids <- regmatches(tags, gregexpr("norm-ruv_diag_[a-z0-9_]+", tags))[[1L]]
    expect_true(all(c("norm-ruv_diag_d2_assay1", "norm-ruv_diag_d3_assay1", "norm-ruv_diag_d4_assay1", "norm-ruv_diag_d5_assay1") %in% ids))
    expect_match(tags, texts[["diag_caption_before"]], fixed = TRUE)
    for (id in names(view)) for (sentence in ruvDiagnosticSentences(id, view[[id]]$value, texts, list(stage = "before", scale = "log2_median"))) {
        expect_match(tags, htmltools::htmlEscape(sentence), fixed = TRUE)
    }
    # Each plot is drawn from the saved values alone.
    for (id in c("d2", "d3", "d3_batch", "d4", "d5")) {
        expect_true(ruvDiagnosticHasPlot(id, view[[id]]$value), info = id)
        expect_no_error(ggplot2::ggplot_build(plotRuvDiagnostic(id, view[[id]], texts)))
    }
    expect_identical(ruvDiagD4DefaultColour(view$d4$value), "batch")
    server <- function(input, output, session) {
        normData <- shiny::reactiveValues(ruv_diagnostics = state)
        registerOmicNormRuvDiagnosticsOutputs(input, output, session, normData, design, 1L)
    }
    shiny::testServer(server, {
        expect_match(as.character(output$ruv_diag_assay1$html), "ruv_diag_d2_assay1", fixed = TRUE)
        expect_identical(output$ruv_diag_d2_assay1$alt, paste(ruvDiagnosticSentences("d2", view$d2$value, texts,
            list(stage = "before", scale = "log2_median", technical_replicates = FALSE)), collapse = " "))
        expect_match(output$ruv_diag_d5_assay1$alt, sprintf(texts[["diag_d5"]], formatRuvDiagnosticNumber(view$d5$value$below, "count"),
            "60", formatRuvDiagnosticNumber(view$d5$value$share, "percent")), fixed = TRUE)
    })
})

test_that("T15 with declared technical replicates the values are shown without a level, a curve or the flat line", {
    skip_if_not_installed("sva")
    texts <- kit316PanelTexts()
    inputs <- kit316AfterInputs(technical = TRUE)
    cheap <- buildRuvDiagnosticsProduct("after", "cheap", inputs, control_ids = kit316PanelControls())
    expect_true(cheap$technical_replicates)
    assay <- cheap$assays$proteins
    expect_identical(c(assay$d2$level$status, assay$d5$level$status, assay$d7$status), rep("technical_replicates", 3L))
    expect_false(is.na(assay$d2$median))
    expect_true(texts[["diag_level_technical"]] %in% ruvDiagnosticSentences("d2", assay$d2, texts))
    expect_true(texts[["diag_level_technical"]] %in% ruvDiagnosticSentences("d5", assay$d5, texts))
    expect_identical(ruvDiagnosticSentences("d7", assay$d7, texts), texts[["diag_d7_technical"]])
    expect_length(plotRuvDiagD2(assay$d2, texts, technical_replicates = TRUE)$layers, 1L)
    expect_length(plotRuvDiagD2(assay$d2, texts)$layers, 2L)
    expect_length(plotRuvDiagD5(assay$d5, texts, technical_replicates = TRUE)$layers, 1L)
    shuffle <- buildRuvDiagnosticsProduct("before", "shuffle", inputs, control_ids = kit316PanelControls())
    expect_identical(shuffle$assays$proteins$d3$status, "ok")
    expect_identical(shuffle$assays$proteins$d3$removed, "biological units")
    expect_identical(shuffle$assays$proteins$d4$columns$batch$level$status, "technical_replicates")
    expect_match(ruvDiagnosticSentences("d3", shuffle$assays$proteins$d3, texts, list(technical_replicates = TRUE))[[1L]],
        "^After your biological samples are removed")
})

test_that("T16 above the size constant the product holds the status and the Compute control; a timeout is a completed product", {
    skip_if_not_installed("sva")
    texts <- kit316PanelTexts()
    inputs <- kit316PanelInputs()
    timed_out <- buildRuvDiagnosticsProduct("before", "shuffle", inputs, deadline = 0.001)
    expect_identical(timed_out$assays$proteins$d3, list(status = "timed_out", seconds = 0.001))
    expect_identical(timed_out[c("schema", "stage", "part")], list(schema = "ruv_diagnostics/1", stage = "before", part = "shuffle"))
    expect_identical(ruvDiagnosticsRecordSection(timed_out)$assays$proteins$d3, list(status = "timed_out", seconds = 0.001))
    testthat::local_mocked_bindings(RUV_DIAGNOSTICS_AUTO_SIZE = 1, .package = "MultiScholaR")
    automatic <- buildRuvDiagnosticsProduct("before", "shuffle", inputs)
    expect_identical(automatic$assays$proteins$d3, list(status = "not_computed_size", features_complete = 260L, samples = 12L))
    tags <- as.character(ruvDiagnosticsAssayTags(ruvDiagnosticsView(list(before = list(shuffle = automatic)), 1L), shiny::NS("norm"), 1L, texts))
    expect_identical(lengths(regmatches(tags, gregexpr("id=\"norm-ruv_diag_compute\"", tags, fixed = TRUE))), 1L)
    expect_match(tags, sprintf(texts[["diag_not_computed_size"]], "260", "12"), fixed = TRUE)
    requested <- buildRuvDiagnosticsProduct("before", "shuffle", inputs, requested = TRUE)
    expect_true(requested$requested)
    expect_identical(requested$assays$proteins$d3$status, "ok")
})
