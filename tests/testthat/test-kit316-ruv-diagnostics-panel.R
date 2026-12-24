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

# KIT-327: D6's elements as KIT-316 defined them (the product's D6 also holds `design`, `design_values` and `limit`).
kit316D6 <- function(d6) d6[setdiff(names(d6), c("design", "design_values", "limit"))]

kit316AfterInputs <- function(seed = 31631, strength = 1, legacy = FALSE, technical = FALSE) {
    inputs <- kit316PanelInputs(seed, strength, technical)
    values <- inputs$assays$proteins$values
    set.seed(seed + 1L)
    factors <- matrix(stats::rnorm(12) + (inputs$assays$proteins$design$batch == "b2"), ncol = 1L,
        dimnames = list(colnames(values), "W1"))
    replicate_matrix <- outer(inputs$assays$proteins$design$group, c("A", "B"), "==") * 1
    dimnames(replicate_matrix) <- list(colnames(values), c("A", "B"))
    complete <- values[rowSums(is.na(values)) == 0L, , drop = FALSE]
    # KIT-327: a legacy option that keeps no factors carries none (one that keeps them has D6: test-kit327-ruv-factors-design.R)
    inputs$assays$proteins$run <- list(legacy = legacy, terms = if (!legacy) factors, test_values = values[61:300, ], all_features = FALSE,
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

test_that("the product after a run holds D2, D5, D6 and D7 on the matrix as it is, then D3, D4 and D8; a legacy option is a status", {
    skip_if_not_installed("sva")
    skip_if_not_installed("ruv")
    inputs <- kit316AfterInputs()
    cheap <- buildRuvDiagnosticsProduct("after", "cheap", inputs, control_ids = kit316PanelControls())
    expect_identical(names(cheap$assays$proteins), c("d2", "d5", "d6", "d7"))
    expect_identical(cheap$scale, list(name = "as_normalised", version = "1", offset = NA_real_))
    run <- inputs$assays$proteins$run
    expect_identical(cheap$assays$proteins$d7, ruvDiagD7(run$test_values, inputs$assays$proteins$design$group, run$terms))
    expect_identical(kit316D6(cheap$assays$proteins$d6), kit316D6(ruvDiagD6(run$terms, inputs$assays$proteins$design$group,
        inputs$assays$proteins$design$batch, omicBatchDeclaration(inputs$assays$proteins$design, "group"))))
    expect_identical(cheap$assays$proteins$d6$status, "ok")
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
    expect_identical(buildRuvDiagnosticsProduct("after", "cheap", legacy)$assays$proteins[c("d6", "d7")],
        list(d6 = list(status = "legacy_option"), d7 = list(status = "legacy_option")))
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
    # D6: the factors' sample values stay in the product; every number of its sentences is in the record
    d6 <- products[[3L]]$assays$proteins$d6
    recorded <- ruvDiagnosticsRecordSection(products[[3L]])$assays$proteins$d6
    expect_true(is.matrix(d6$scores))
    expect_identical(intersect(names(recorded), c("samples", "scores", "group", "labels")), character(0))
    expect_identical(recorded[c("status", "k", "joint", "joint_reference", "first_pass_check", "association_source")],
        d6[c("status", "k", "joint", "joint_reference", "first_pass_check", "association_source")])
    expect_identical(recorded$factors, as.list(d6$factors))
    expect_identical(recorded$reference, list(seed = 20261204L, draws = 2000L, level = 0.95))
    cheap <- ruvDiagnosticsRecordSection(products[[1L]])$assays$proteins
    expect_identical(cheap$d2$level$level, list(median = products[[1L]]$assays$proteins$d2$level$level[["median"]],
        share_above = products[[1L]]$assays$proteins$d2$level$level[["share_above"]]))
    expect_identical(cheap$d1$counts, list(rows = c("A", "B"), columns = c("b1", "b2"), values = list(c(4L, 2L), c(2L, 4L))))
})

test_that("T9 no diagnostics text gives a verdict, and a sentence changes only in its numbers between two data sets", {
    skip_if_not_installed("sva")
    skip_if_not_installed("ruv")
    texts <- kit316PanelTexts()
    diagnostics <- texts[grepl("^diag_", names(texts)) & !names(texts) %in% c("diag_head", "diag_heading")]
    expect_gt(length(diagnostics), 60L)
    verdicts <- c("recommend", "should", "must", "best", "choose", "better", "worse", "smaller", "larger", "follows", "with care")
    for (word in verdicts) expect_false(any(grepl(word, diagnostics, ignore.case = TRUE)), info = word)
    # every omic's own table carries the same templates with its feature's word
    for (table in list(omicNormRuvRunTable("proteomics"), omicNormRuvRunTable("proteomics", "DIA_LIMPA"),
        omicNormRuvRunTable("transcriptomics"), omicNormRuvRunTable("lipidomics"), omicNormRuvRunTable("metabolomics"))) {
        expect_true(all(names(diagnostics) %in% names(table$texts)))
        own <- table$texts[names(diagnostics)]
        for (word in verdicts) expect_false(any(grepl(word, own, ignore.case = TRUE)), info = word)
    }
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
    expect_identical(names(one$sentences), c("d1", "d2", "d3", "d3_batch", "d4", "d5", "d6", "d7", "d8"))
    expect_true(all(lengths(one$sentences) > 0L))
    # After a run, the values of the run's stage are shown; D1 is the design's and stays.
    expect_identical(vapply(one$view, function(entry) entry$stage, character(1)),
        c(d1 = "before", d2 = "after", d3 = "after", d3_batch = "after", d4 = "after", d5 = "after", d6 = "after", d7 = "after",
            d8 = "after"))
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
    # A legacy option: one sentence in place of D6, D7 and D8, under D7's heading.
    expect_identical(ruvDiagnosticSentences("d7", list(status = "legacy_option"), texts), texts[["diag_legacy"]])
    expect_identical(ruvDiagnosticSentences("d6", list(status = "legacy_option"), texts), character(0))
    expect_identical(ruvDiagnosticSentences("d8", list(status = "legacy_option"), texts), character(0))
    expect_identical(ruvDiagnosticSentences("d6", list(status = "no_terms"), texts), character(0))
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
    expect_match(html, "<section class=\"ruv-diagnostics\" aria-label=\"What your data show (open to see plots of your own data that help you choose)\">", fixed = TRUE)
    # KIT-400 (D2): closed until opened.
    expect_match(html, "<details>\\s*<summary>")
    expect_false(grepl("<details open", html, fixed = TRUE))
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

test_that("T14 D6: one sentence per factor, the batch when declared, the joint value for several factors unless KIT-313's text reads it", {
    skip_if_not_installed("limma")
    texts <- kit316PanelTexts()
    number <- function(x) vapply(x, formatRuvDiagnosticNumber, character(1), type = "correlation", USE.NAMES = FALSE)
    set.seed(31641)
    group <- rep(c("A", "B", "C"), each = 4L)
    batch <- rep(c("b1", "b2"), 6L)
    W <- matrix(stats::rnorm(24), 12L, 2L, dimnames = list(sprintf("s%02d", 1:12), c("W1", "W2")))
    design <- data.frame(Run = rownames(W), group = group, batch = batch, stringsAsFactors = FALSE)
    d6 <- ruvDiagD6(W, group, batch, omicBatchDeclaration(design, "group"))
    per_factor <- sprintf(texts[["diag_d6"]], c("1", "2"), number(d6$factors$group), number(d6$factors$group_reference))
    per_batch <- sprintf(texts[["diag_d6_batch"]], c("1", "2"), number(d6$factors$batch), number(d6$factors$batch_reference))
    joint <- sprintf(texts[["diag_d6_joint"]], "2", number(d6$joint), number(d6$joint_reference))
    expect_identical(ruvDiagnosticSentences("d6", d6, texts), c(per_factor, per_batch, joint))
    expect_match(per_factor[[1L]], "^Factor 1 against your groups: [01][.][0-9]{3} \\(a factor unrelated to your groups: at most [01][.][0-9]{3} in 95 of 100\\)[.]$")
    expect_match(joint, "^All 2 factors together: [01][.][0-9]{3} \\(unrelated factors: at most [01][.][0-9]{3}\\)[.]$")
    # without a declared batch no batch sentence; under KIT-313's check its own text reads the joint value, so D6 adds
    # no second reading of it; with one factor the joint value is the factor's own
    expect_identical(ruvDiagnosticSentences("d6", ruvDiagD6(W, group), texts), c(per_factor, joint))
    first_pass <- ruvDiagD6(W, group, first_pass_check = TRUE)
    expect_identical(first_pass$joint, d6$joint)
    expect_identical(ruvDiagnosticSentences("d6", first_pass, texts), per_factor)
    expect_identical(ruvDiagnosticSentences("d6", ruvDiagD6(W[, 1L, drop = FALSE], group), texts), per_factor[[1L]])
    expect_identical(ruvDiagnosticSentences("d6", list(status = "not_computable", reason_code = "one_group"), texts), character(0))
    # the plot: every sample of every factor, one panel per factor, coloured by the batch only when one is declared
    expect_true(ruvDiagnosticHasPlot("d6", d6))
    expect_false(ruvDiagnosticHasPlot("d6", list(status = "no_terms")))
    # KIT-327: the diagnostic's plot is the figure of the factors against the design, whose first panel is this drawing
    expect_s3_class(plotRuvDiagnostic("d6", list(value = d6), texts), "patchwork")
    built <- ggplot2::ggplot_build(plotRuvDiagD6(d6, texts))
    expect_identical(nrow(built$data[[1L]]), 24L)
    expect_identical(length(unique(built$data[[1L]]$PANEL)), 2L)
    expect_identical(length(unique(built$data[[1L]]$colour)), 2L)
    plain <- ggplot2::ggplot_build(plotRuvDiagD6(ruvDiagD6(W, group), texts))
    expect_identical(length(unique(plain$data[[1L]]$colour)), 1L)
    # the section shows D6 after a run between D5 and D7, with its plot's slot and its sentences as alternative text
    inputs <- kit316AfterInputs()
    state <- list(after = list(cheap = buildRuvDiagnosticsProduct("after", "cheap", inputs, control_ids = kit316PanelControls())))
    view <- ruvDiagnosticsView(state, 1L)
    expect_identical(names(view), c("d2", "d5", "d6", "d7"))
    tags <- as.character(ruvDiagnosticsAssayTags(view, shiny::NS("norm"), 1L, texts))
    expect_match(tags, "norm-ruv_diag_d6_assay1", fixed = TRUE)
    expect_match(tags, texts[["diag_d6_heading"]], fixed = TRUE)
    shown <- ruvDiagnosticSentences("d6", view$d6$value, texts)
    expect_length(shown, 2L)
    for (sentence in shown) expect_match(tags, htmltools::htmlEscape(sentence), fixed = TRUE)
    design_tables <- list(enabled = TRUE, tables = list(first = list(texts = texts)))
    server <- function(input, output, session) {
        normData <- shiny::reactiveValues(ruv_diagnostics = state)
        registerOmicNormRuvDiagnosticsOutputs(input, output, session, normData, design_tables, 1L)
    }
    shiny::testServer(server, {
        expect_identical(output$ruv_diag_d6_assay1$alt, paste(shown, collapse = " "))
    })
    # a legacy option: one sentence for D6, D7 and D8 together (the shuffle part's product stands in with its D8 status)
    legacy <- kit316AfterInputs(legacy = TRUE)
    legacy_view <- ruvDiagnosticsView(list(after = list(cheap = buildRuvDiagnosticsProduct("after", "cheap", legacy),
        shuffle = list(assays = list(proteins = list(d8 = list(status = "legacy_option"))), scale = list(name = "as_normalised")))), 1L)
    expect_identical(names(legacy_view), c("d2", "d5", "d6", "d7", "d8"))
    legacy_tags <- as.character(ruvDiagnosticsAssayTags(legacy_view, shiny::NS("norm"), 1L, texts))
    expect_identical(lengths(regmatches(legacy_tags, gregexpr(texts[["diag_legacy"]], legacy_tags, fixed = TRUE))), 1L)
    expect_false(grepl(texts[["diag_d6_heading"]], legacy_tags, fixed = TRUE))
})

test_that("T14 the batch options' sentences: D1's cost of the batch in the model only while they are offered; D7 names the batch, or the factors and the batch", {
    skip_if_not_installed("limma")
    texts <- kit316PanelTexts()
    ratio <- function(x) formatRuvDiagnosticNumber(x, "ratio")
    count <- function(x) formatRuvDiagnosticNumber(x, "count")
    d1 <- buildRuvDiagnosticsProduct("before", "cheap", kit316PanelInputs())$assays$proteins$d1
    plain <- c(sprintf(texts[["diag_d1"]], "2", "2"), sprintf(texts[["diag_d1_separable"]], "B - A"))
    expect_identical(ruvDiagnosticSentences("d1", d1, texts), plain)
    expect_identical(ruvDiagnosticSentences("d1", d1, texts, list(batch_options = FALSE)), plain)
    # the layout 4 + 2 against 2 + 4: 1.06 on the standard errors, 1 degree of freedom (10 to 9)
    cost <- sprintf(texts[["diag_d1_cost"]], "B - A", "1.06", "1", "10", "9")
    expect_identical(ruvDiagnosticSentences("d1", d1, texts, list(batch_options = TRUE)), c(plain[[1L]], cost, plain[[2L]]))
    # under limpa the cost is labelled as D7 is: the route's test uses precision weights (VAL-633 (2), audit I-11)
    expect_identical(ruvDiagnosticSentences("d1", d1, texts, list(batch_options = TRUE, route = "unweighted")),
        c(plain[[1L]], cost, texts[["diag_d7_unweighted"]], plain[[2L]]))
    expect_identical(ruvDiagnosticSentences("d1", d1, texts, list(batch_options = FALSE, route = "unweighted")), plain)
    expect_match(cost, "^With the batch in the statistical model, the comparison B - A has standard errors 1[.]06 times as large")
    # a comparison that cannot be separated from the batch has no cost: its own sentence stays, offered or not
    group <- rep(c("A", "B"), each = 6L)
    aliased <- ruvDiagD1(group, group, omicBatchDeclaration(data.frame(Run = paste0("s", 1:12), group = group, batch = group,
        stringsAsFactors = FALSE), "group"))
    expect_identical(ruvDiagnosticSentences("d1", aliased, texts, list(batch_options = TRUE)), ruvDiagnosticSentences("d1", aliased, texts))
    expect_false(any(grepl("standard errors", ruvDiagnosticSentences("d1", aliased, texts, list(batch_options = TRUE)), fixed = TRUE)))
    # the section tells the cost whenever the batch options are offered (KIT-441: option unset or TRUE), and not with the legacy setting (T12)
    before <- ruvDiagnosticsView(list(before = list(cheap = buildRuvDiagnosticsProduct("before", "cheap", kit316PanelInputs()))), 1L)
    withr::local_options(MultiScholaR.ruv_design_panel = FALSE)
    expect_false(grepl(cost, as.character(ruvDiagnosticsAssayTags(before, shiny::NS("norm"), 1L, texts)), fixed = TRUE))
    for (setting in list(NULL, TRUE)) {
        withr::local_options(MultiScholaR.ruv_design_panel = setting)
        expect_match(as.character(ruvDiagnosticsAssayTags(before, shiny::NS("norm"), 1L, texts)), cost, fixed = TRUE)
    }
    # D7 after a run of a batch design: the factors with the batch, then the batch alone
    after <- function(terms, batch_in_model) {
        inputs <- kit316AfterInputs()
        inputs$assays$proteins$run$terms <- terms
        inputs$assays$proteins$run$batch_in_model <- batch_in_model
        list(after = list(cheap = buildRuvDiagnosticsProduct("after", "cheap", inputs, control_ids = kit316PanelControls())))
    }
    factors <- kit316AfterInputs()$assays$proteins$run$terms
    expected <- function(d7, lead, noise) {
        pair <- d7$pairs
        c(sprintf(texts[[lead]], "B - A", ratio(pair$product), ratio(d7$noise), ratio(pair$overlap), count(pair$features)),
            sprintf(texts[["diag_d7_layout"]], "1.06"),
            sprintf(texts[["diag_d7_counts"]], count(pair$above_2), count(pair$above_5), count(pair$above_10), count(pair$lost)),
            sprintf(texts[["diag_d7_moved"]], count(pair$moved), ratio(d7$amount)), texts[[noise]], texts[["diag_d7_limit"]])
    }
    both <- ruvDiagnosticsView(after(factors, TRUE), 1L)
    expect_identical(both$d7$value[c("status", "q", "batch_in_model", "k")], list(status = "ok", q = 2L, batch_in_model = TRUE, k = 1L))
    expect_identical(ruvDiagnosticSentences("d7", both$d7$value, texts), expected(both$d7$value, "diag_d7_factors_batch", "diag_d7_noise_factors_batch"))
    alone <- ruvDiagnosticsView(after(NULL, TRUE), 1L)
    expect_identical(alone$d7$value[c("status", "q", "batch_in_model", "k")], list(status = "ok", q = 1L, batch_in_model = TRUE, k = 0L))
    expect_identical(ruvDiagnosticSentences("d7", alone$d7$value, texts), expected(alone$d7$value, "diag_d7_batch", "diag_d7_noise_batch"))
    # the batch alone in the model estimated no factor: D6 has nothing to say
    expect_identical(alone$d6$value, list(status = "no_terms"))
    expect_identical(ruvDiagnosticSentences("d6", alone$d6$value, texts), character(0))
    # the same factor without the batch in the model keeps the sentences it had
    plain_d7 <- ruvDiagnosticsView(after(factors, FALSE), 1L)$d7$value
    plain_sentences <- ruvDiagnosticSentences("d7", plain_d7, texts)
    expect_match(plain_sentences[[1L]], "with the factors in the statistical model", fixed = TRUE)
    expect_identical(plain_sentences[[2L]], sprintf(texts[["diag_d7_reference"]], ratio(plain_d7$pairs$reference)))
    expect_true(texts[["diag_d7_noise"]] %in% plain_sentences)
    expect_false(any(grepl("layout", plain_sentences, fixed = TRUE)))
    # the caption of every diagnostic after a run of a batch design says which values are read
    batch_tags <- as.character(ruvDiagnosticsAssayTags(alone, shiny::NS("norm"), 1L, texts))
    expect_match(batch_tags, texts[["diag_caption_after_batch"]], fixed = TRUE)
    expect_false(grepl(texts[["diag_caption_after"]], batch_tags, fixed = TRUE))
    plain_tags <- as.character(ruvDiagnosticsAssayTags(ruvDiagnosticsView(after(factors, FALSE), 1L), shiny::NS("norm"), 1L, texts))
    expect_match(plain_tags, texts[["diag_caption_after"]], fixed = TRUE)
    expect_false(grepl(texts[["diag_caption_after_batch"]], plain_tags, fixed = TRUE))
    # the plot is drawn from the saved values as for any run
    expect_no_error(ggplot2::ggplot_build(plotRuvDiagnostic("d7", alone$d7, texts)))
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
    # D6 is shown as without technical replicates (ticket 3.5)
    expect_identical(assay$d6, buildRuvDiagnosticsProduct("after", "cheap", kit316AfterInputs())$assays$proteins$d6)
    expect_length(ruvDiagnosticSentences("d6", assay$d6, texts), 2L)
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

# ---- The lipidomics route in process: action, head, record, replay, and the guards of the run ----------------------

# Two assays of 120 features, two groups of six, one sample-wise factor; features 11 to 80 of each assay are measured in
# every sample and are the control list (70 usable controls per assay); other values under a detection limit are missing.
kit316RouteObject <- function(seed = 316L, p = 120L, complete = FALSE) {
    set.seed(seed)
    design <- data.frame(Sample_ID = sprintf("S%02d", 1:12), group = rep(c("A", "B"), each = 6L), stringsAsFactors = FALSE)
    f <- stats::residuals(stats::lm(stats::rnorm(12L) ~ factor(design$group)))
    f <- f / sqrt(mean(f^2))
    tables <- lapply(c(pos = "pos", neg = "neg"), function(assay) {
        effect <- c(rep(1, 5L), rep(-1, 5L), rep(0, p - 10L))
        y <- stats::rnorm(p, 20, 2) + outer(effect, as.numeric(design$group == "B")) + outer(stats::rnorm(p, sd = 0.6), f) +
            matrix(stats::rnorm(p * 12L, sd = 0.5), p)
        seen <- y >= stats::quantile(y, 0.08)
        kept <- rowSums(seen[, design$group == "A"]) >= 2L & rowSums(seen[, design$group == "B"]) >= 2L
        seen[!kept, ] <- TRUE
        seen[11:80, ] <- TRUE
        if (!complete) y[!seen] <- NA_real_
        dimnames(y) <- list(sprintf("%s_f%03d", assay, seq_len(p)), design$Sample_ID)
        table <- tibble::as_tibble(as.data.frame(y, check.names = FALSE))
        table <- tibble::add_column(table, database_identifier = rownames(y), .before = 1L)
        tibble::add_column(table, name = rownames(y), .after = 1L)
    })
    methods::new("LipidomicsAssayData", lipid_data = tables, lipid_id_column = "database_identifier",
        annotation_id_column = "name", design_matrix = design, sample_id = "Sample_ID", group_id = "group", args = list())
}

kit316RouteListed <- function() c(sprintf("pos_f%03d", 11:80), sprintf("neg_f%03d", 11:80))

test_that("T12 shipped gates: every omic shows the section, lipidomics and metabolomics one row per assay under the pre-selected groups_all_features (VAL-643 (3); the Skip entry until then), and (KIT-441) the batch options are offered once a batch is declared", {
    skip_if_not_installed("sva")
    withr::local_options(list(MultiScholaR.ruv_design_panel = NULL))
    expect_true(omicGuiRuvBatchOptionsEnabled())
    for (omic in c("proteomics", "transcriptomics", "lipidomics", "metabolomics")) {
        norm <- omicGuiConfig(omic)$norm
        expect_true(isTRUE(norm$ruv_design$enabled), info = omic)
        html <- as.character(htmltools::renderTags(mod_omic_norm_ui("norm", norm))$html)
        expect_match(html, "<section class=\"ruv-diagnostics\"", fixed = TRUE, info = omic)
        rows <- unique(regmatches(html, gregexpr("norm-ruv_diag_assay[0-9]+", html))[[1L]])
        expect_identical(rows, sprintf("norm-ruv_diag_assay%d", seq_len(norm$assay_slots %||% 1L)), info = omic)
        if (omic %in% c("lipidomics", "metabolomics")) expect_gt(length(rows), 1L)
    }
    # KIT-441: the batch options are offered with a declared, estimable batch
    declared <- omicBatchDeclaration(kit316PanelInputs()$assays$proteins$design, "group")
    expect_identical(declared[c("declared", "class")], list(declared = TRUE, class = "estimable"))
    tables <- list(classic = omicNormRuvRunTable("proteomics"), limpa = omicNormRuvRunTable("proteomics", "DIA_LIMPA"),
        transcriptomics = omicNormRuvRunTable("transcriptomics"), lipidomics = omicNormRuvRunTable("lipidomics"),
        metabolomics = omicNormRuvRunTable("metabolomics"))
    for (name in names(tables)) {
        offered <- vapply(omicNormRuvMarkTable(tables[[name]], technical = FALSE, batch = declared)$options, `[[`, character(1), "id")
        expect_true(all(RUV_BATCH_DESIGNS %in% offered), info = name)
    }
    for (omic in c("lipidomics", "metabolomics")) {
        expect_identical(omicNormRuvMarkTable(tables[[omic]], technical = FALSE, batch = declared)$selected, "none", info = omic)
    }
    # lipidomics before any run, a batch declared: each assay row holds D1 to D5, and D1 carries no clause on the batch in the
    # model while the batch options are off (the legacy setting)
    withr::local_options(MultiScholaR.ruv_design_panel = FALSE)
    texts <- omicNormRuvRunTable("lipidomics")$texts
    object <- kit316RouteObject()
    object@design_matrix$batch <- c(rep("b1", 4L), rep("b2", 2L), rep("b1", 2L), rep("b2", 4L))
    inputs <- ruvDiagnosticsObjectInputs(object)
    state <- list(before = list(cheap = buildRuvDiagnosticsProduct("before", "cheap", inputs, control_ids = kit316RouteListed()),
        shuffle = buildRuvDiagnosticsProduct("before", "shuffle", inputs, control_ids = kit316RouteListed())))
    expect_identical(names(state$before$cheap$assays), c("pos", "neg"))
    for (slot in 1:2) {
        view <- ruvDiagnosticsView(state, slot)
        expect_true(all(c("d1", "d2", "d3", "d4", "d5") %in% names(view)), info = slot)
        expect_false(any(c("d6", "d7", "d8") %in% names(view)), info = slot)
        tags <- as.character(ruvDiagnosticsAssayTags(view, shiny::NS("norm"), slot, texts, titled = TRUE))
        expect_match(tags, texts[["diag_d1_heading"]], fixed = TRUE, info = slot)
        expect_match(tags, sprintf(texts[["diag_d1_separable"]], "B - A"), fixed = TRUE, info = slot)
        expect_false(grepl("statistical model, the comparison", tags, fixed = TRUE), info = slot)
    }
})

kit316RouteOwner <- function(env = parent.frame()) {
    object <- kit316RouteObject()
    object@args[[QC_PROTECTED_ARGS_KEY]] <- kit316RouteListed()
    fixture <- lipidDeclarationsOwner(withr::local_tempdir(.local_envir = env), object = object)
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    fixture$object <- object
    fixture
}

kit316Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# One request in process, accepted on the head as the tab's delivery accepts it.
kit316RouteRequest <- function(owner, stage, part, ...) {
    display <- kit316Quiet(runWorkflowOmicsPublicationInProcess(omicsDeclarationBindings()$lipidomics, owner, "lipid_ruv_diagnostics",
        list(stage = stage, part = part, control_ids = kit316RouteListed(), offset = 0, ...), list()))
    if (!is.null(display$message)) stop(display$message)
    acceptRuvDiagnosticsProduct(owner, display)
}

kit316RouteRuv <- function(fixture) {
    parameters <- list(ruv_design = "supplied_controls", ruv_grouping_variable = "group", ruv_k = 1L, ruv_k_rule = "user",
        ruv_k_seed = NULL, ruv_control_ids = kit316RouteListed())
    kit316Quiet(runWorkflowOmicsReferenceRuv(omicsDeclarationBindings()$lipidomics, fixture$owner, parameters, fixture$workflow$config_list))
}

test_that("T13 the registered action gives the numbers of the statistics called directly, before and after a run of supplied controls", {
    skip_if_not_installed("sva")
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    fixture <- kit316RouteOwner()
    owner <- fixture$owner
    listed <- kit316RouteListed()
    expect_identical(workflowOperationEntry("lipid_ruv_diagnostics")$handler, "computeWorkflowOmicsRuvDiagnosticsAction")
    expect_identical(workflowOperationEntry("metab_ruv_diagnostics")$handler, "computeWorkflowOmicsRuvDiagnosticsAction")
    expect_identical(workflowOperationEntry("trx_ruv_diagnostics")$handler, "computeWorkflowOmicsRuvDiagnosticsAction")
    start <- getWorkflowStateReference(owner)
    history <- unlist(owner$.context$snapshot$state_history)
    before <- kit316RouteRequest(owner, "before", "cheap")
    direct <- buildRuvDiagnosticsProduct("before", "cheap", ruvDiagnosticsObjectInputs(fixture$object), control_ids = listed,
        state = start$entity_id)
    expect_identical(before$assays, direct$assays)
    expect_identical(before[c("stage", "part", "state", "scale", "control_list")], direct[c("stage", "part", "state", "scale", "control_list")])
    expect_identical(before$scale$name, "raw_log2_median")
    expect_identical(before$assays$pos$d5$usable, 70L)
    shuffled <- kit316RouteRequest(owner, "before", "shuffle")
    expect_identical(shuffled$assays$pos$d3$status, "ok")
    # the actions commit no state: the history and the head state are as they were
    expect_identical(unlist(owner$.context$snapshot$state_history), history)
    expect_identical(getWorkflowStateReference(owner)$entity_id, start$entity_id)
    kit316RouteRuv(fixture)
    corrected <- getWorkflowStateReference(owner)
    expect_false(identical(corrected$entity_id, start$entity_id))
    after <- kit316RouteRequest(owner, "after", "cheap")
    expect_identical(after$stage, "after")
    expect_identical(after$state, corrected$entity_id)
    expect_identical(after$scale$name, "as_normalised")
    expect_null(after$assays$pos$d1)
    expect_identical(after$assays$pos$d7$status, "ok")
    expect_identical(after$assays$pos$d7$q, 1L)
    # the values of the after stage are the matrix that entered the RUV step, controls included: D5 reads the same controls
    expect_identical(after$assays$pos$d5$usable, 70L)
    # D7 is the two fits on the values the test uses (the controls removed) with the run's factor
    state <- readWorkflowOmicsState(omicsDeclarationBindings()$lipidomics, owner, corrected)
    tested <- omicsRuvAssayValues(state@args$ruv_uncorrected_assays$pos, "database_identifier", fixture$object@design_matrix$Sample_ID, "pos")
    by_hand <- ruvDiagD7(tested, fixture$object@design_matrix$group, state@args$ruv_factors$pos$W[colnames(tested), , drop = FALSE])
    expect_equal(after$assays$pos$d7$pairs, by_hand$pairs, tolerance = 1e-12)
    # D6: per factor the value the step recorded for UVR-070, not computed again; the joint value is KIT-313's function
    # on the run's factors; this design ran no KIT-313 check
    d6 <- after$assays$pos$d6
    expect_identical(d6[c("status", "k", "association_source", "first_pass_check")],
        list(status = "ok", k = 1L, association_source = "recorded", first_pass_check = FALSE))
    expect_identical(d6$factors$group, state@args$ruv_factors$pos$ruv_group_association$ruv_group_association_factors)
    expect_equal(d6$joint, ruvFactorDesignCorrelation(state@args$ruv_factors$pos$W[fixture$object@design_matrix$Sample_ID, , drop = FALSE],
        fixture$object@design_matrix$group), tolerance = 1e-12)
    expect_false(any(listed %in% rownames(tested)))
    # T16: the run saved its estimate, so the after stage repeats no shuffle (a stand-in for the estimate is never called)
    testthat::local_mocked_bindings(estimateRuvFactorCount = function(...) stop("the estimate was computed again"))
    after_shuffle <- kit316RouteRequest(owner, "after", "shuffle")
    expect_identical(after_shuffle$assays$pos$d3$status, "ok")
    expect_identical(after_shuffle$assays$pos$d8$status, "ok")
    expect_identical(after_shuffle$assays$pos$d8$usable, 70L)
    expect_identical(after_shuffle$assays$pos$d8$k, 1L)
    # the head keeps one entry per stage and part, each naming the state its values belong to
    held <- owner$.context$snapshot$ruv_diagnostics
    expect_identical(names(held), c("before", "after"))
    expect_identical(held$before$cheap$source$entity_id, start$entity_id)
    expect_identical(held$after$shuffle$source$entity_id, corrected$entity_id)
    expect_identical(names(readRuvDiagnosticsOfHead(owner)$after), c("cheap", "shuffle"))
})

test_that("T13 after a first-pass run D6 and D7 read the run's own factors, and D6 leaves the joint value to KIT-313's text", {
    skip_if_not_installed("limma")
    skip_if_not_installed("sva")
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    object <- kit316RouteObject(complete = TRUE)
    fixture <- lipidDeclarationsOwner(withr::local_tempdir(), object = object)
    owner <- fixture$owner
    withr::defer(closeDIAStateAdapter(owner))
    binding <- omicsDeclarationBindings()$lipidomics
    parameters <- list(ruv_design = "first_pass_nulls", ruv_grouping_variable = "group", ruv_k = 2L, ruv_k_rule = "user", ruv_k_seed = NULL)
    kit316Quiet(runWorkflowOmicsReferenceRuv(binding, owner, parameters, fixture$workflow$config_list))
    corrected <- getWorkflowStateReference(owner)
    after <- kit316RouteRequest(owner, "after", "cheap")
    expect_identical(after$state, corrected$entity_id)
    state <- readWorkflowOmicsState(binding, owner, corrected)
    samples <- object@design_matrix$Sample_ID
    group <- object@design_matrix$group
    texts <- kit316PanelTexts()
    for (assay in c("pos", "neg")) {
        record <- state@args$ruv_factors[[assay]]
        W <- record$W[samples, , drop = FALSE]
        expect_identical(ncol(W), 2L)
        # the step ran KIT-313's joint check and kept it
        expect_false(is.na(record$ruv_first_pass$ruv_design_correlation))
        d6 <- after$assays[[assay]]$d6
        expect_identical(d6[c("status", "k", "association_source", "first_pass_check")],
            list(status = "ok", k = 2L, association_source = "recorded", first_pass_check = TRUE))
        expect_identical(d6$factors$group, record$ruv_group_association$ruv_group_association_factors)
        # the same statistic as the step's own check, as a number of D6's product; its sentence leaves it to KIT-313's text
        expect_equal(d6$joint, record$ruv_first_pass$ruv_design_correlation, tolerance = 1e-12)
        expect_identical(d6$joint_reference, ruvDesignCorrelationReference(group, 2L))
        expect_length(ruvDiagnosticSentences("d6", d6, texts), 2L)
        expect_length(ruvDiagnosticSentences("d6", utils::modifyList(d6, list(first_pass_check = FALSE)), texts), 3L)
        # D7 with the run's own factors, read against random factor sets; no shuffled-data value (not all features)
        tested <- omicsRuvAssayValues(state@args$ruv_uncorrected_assays[[assay]], "database_identifier", samples, assay)
        d7 <- after$assays[[assay]]$d7
        by_hand <- ruvDiagD7(tested, group, W[colnames(tested), , drop = FALSE])
        expect_identical(d7$status, "ok")
        expect_identical(d7$q, 2L)
        expect_equal(d7$pairs, by_hand$pairs, tolerance = 1e-12)
        expect_false(is.na(d7$pairs$reference))
        expect_identical(d7$noise_shuffled, NA_real_)
    }
    # no control list was used: no D8
    expect_identical(kit316RouteRequest(owner, "after", "shuffle")$assays$pos$d8$status, "not_supplied_controls")
})

# The lipidomics object with a declared batch (4 + 2 against 2 + 4) and no control list held.
kit316BatchOwner <- function(env = parent.frame()) {
    object <- kit316RouteObject()
    object@design_matrix$batch <- c(rep("b1", 4L), rep("b2", 2L), rep("b1", 2L), rep("b2", 4L))
    fixture <- lipidDeclarationsOwner(withr::local_tempdir(.local_envir = env), object = object)
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    fixture$object <- object
    fixture
}

test_that("T13 after a run of a batch design the lipidomics action's D7 describes the batch in the model, with the factors where the design estimated them", {
    skip_if_not_installed("sva")
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    binding <- omicsDeclarationBindings()$lipidomics
    designs <- list(batch_in_model = list(ruv_design = "batch_in_model", ruv_grouping_variable = "group", ruv_batch_column = "batch"),
        groups_all_features_batch = list(ruv_design = "groups_all_features_batch", ruv_grouping_variable = "group", ruv_k = 1L,
            ruv_k_rule = "user", ruv_k_seed = NULL, ruv_batch_column = "batch"))
    for (name in names(designs)) {
        fixture <- kit316BatchOwner()
        owner <- fixture$owner
        kit316Quiet(runWorkflowOmicsReferenceRuv(binding, owner, designs[[name]], fixture$workflow$config_list))
        corrected <- getWorkflowStateReference(owner)
        display <- kit316Quiet(runWorkflowOmicsPublicationInProcess(binding, owner, "lipid_ruv_diagnostics",
            list(stage = "after", part = "cheap", offset = 0), list()))
        if (!is.null(display$message)) stop(display$message)
        after <- acceptRuvDiagnosticsProduct(owner, display)
        expect_identical(after$state, corrected$entity_id, info = name)
        state <- readWorkflowOmicsState(binding, owner, corrected)
        expect_identical(state@args$ruvFactorsDeclaration$ruv_batch_column, "batch", info = name)
        design <- fixture$object@design_matrix
        tested <- omicsRuvAssayValues(state@args$ruv_uncorrected_assays$pos, "database_identifier", design$Sample_ID, "pos")
        k <- if (identical(name, "batch_in_model")) 0L else 1L
        d7 <- after$assays$pos$d7
        expect_identical(d7[c("status", "q", "batch_in_model", "k")], list(status = "ok", q = k + 1L, batch_in_model = TRUE, k = k), info = name)
        # D7 by hand: the two fits on the values the test uses, the terms the run's factor (where there is one) and the batch
        terms <- cbind(if (k > 0L) state@args$ruv_factors$pos$W[colnames(tested), , drop = FALSE], ruvDiagIndicators(design$batch))
        by_hand <- ruvDiagD7(tested, design$group, terms, random_reference = FALSE)
        expect_equal(d7$pairs[names(by_hand$pairs)], by_hand$pairs, tolerance = 1e-12, info = name)
        expect_equal(d7$pairs$layout, sqrt(9 / 8), tolerance = 1e-12, info = name)
        expect_true(all(is.na(d7$pairs$reference)), info = name)
        # D6 reads the estimated factors alone: none under the batch alone in the model
        d6 <- after$assays$pos$d6
        expect_identical(d6$status, if (k > 0L) "ok" else "no_terms", info = name)
        if (k > 0L) expect_identical(d6[c("k", "batch_declared")], list(k = 1L, batch_declared = TRUE), info = name)
    }
})

test_that("T8 T10 guard: the RUV step and the DA are the same with both stages of the diagnostics run as without them", {
    skip_if_not_installed("sva")
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    binding <- omicsDeclarationBindings()$lipidomics
    contrasts <- data.frame(contrasts = "groupB-groupA", friendly_names = "B vs A", full_format = "B_vs_A=groupB-groupA",
        stringsAsFactors = FALSE)
    journey <- function(diagnostics) {
        fixture <- kit316RouteOwner(env = parent.frame())
        if (diagnostics) for (part in c("cheap", "shuffle")) kit316RouteRequest(fixture$owner, "before", part)
        ruv <- kit316RouteRuv(fixture)
        corrected <- getWorkflowStateReference(fixture$owner)
        if (diagnostics) for (part in c("cheap", "shuffle")) kit316RouteRequest(fixture$owner, "after", part)
        da <- kit316Quiet(runWorkflowOmicsReferenceDaAnalysis(binding, fixture$owner, corrected,
            list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), contrasts))
        record <- buildWorkflowAnalysisRecord(fixture$owner)
        state <- readWorkflowOmicsState(binding, fixture$owner, corrected)
        step <- Filter(function(step) identical(step$operation, "lipid_ruv"), record$steps)[[1L]]
        list(record = record, step = step[c("state", "operation", "variant", "parameters", "outcomes")], data = state@lipid_data,
            args = state@args[c("ruv_factors", "ruvFactorsDeclaration", "ruv_uncorrected_assays")],
            tables = readWorkflowOmicsDaResults(binding, fixture$owner, da$manifest),
            da_record = record$analyses$differential_abundance[c("operation", "parameters", "contrasts", "model")])
    }
    without <- journey(FALSE)
    with <- journey(TRUE)
    expect_identical(with$step, without$step)
    expect_identical(with$data, without$data)
    expect_identical(with$args, without$args)
    expect_identical(with$da_record, without$da_record)
    expect_identical(with$tables, without$tables)
    expect_identical(vapply(with$record$steps, function(step) step$operation, ""), vapply(without$record$steps, function(step) step$operation, ""))
    # the section is additive: the record without the diagnostics has none, the other gains exactly one element
    expect_false("ruv_diagnostics" %in% names(without$record))
    expect_identical(setdiff(names(with$record), names(without$record)), "ruv_diagnostics")
    expect_null(workflowAnalysisRecordTables(without$record)$ruv_diagnostics)
    expect_s3_class(workflowAnalysisRecordTables(with$record)$ruv_diagnostics, "data.frame")
})

test_that("T11 the record lists both stages for states of the history, and computing them again from the record gives the same section", {
    skip_if_not_installed("sva")
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    fixture <- kit316RouteOwner()
    owner <- fixture$owner
    kit316RouteRequest(owner, "before", "cheap")
    # the automatic shuffle request of the before stage runs into a forced deadline: a status, in a completed product
    withr::with_options(list(MultiScholaR.ruv_diagnostics_deadline = 1e-4), kit316RouteRequest(owner, "before", "shuffle"))
    kit316RouteRuv(fixture)
    for (part in c("cheap", "shuffle")) kit316RouteRequest(owner, "after", part)
    json <- file.path(withr::local_tempdir(), "analysis_record.json")
    writeWorkflowAnalysisRecord(owner, json)
    record <- jsonlite::read_json(json, simplifyVector = FALSE)
    section <- record$ruv_diagnostics
    expect_identical(names(section), c("before", "after"))
    expect_identical(names(section$after), c("cheap", "shuffle"))
    expect_identical(section$before$shuffle$assays$pos$d3$status, "timed_out")
    expect_identical(section$before$cheap$state_name, "lipid_raw_data_s4")
    expect_identical(section$after$cheap$state_name, unlist(owner$.context$snapshot$state_history)[[length(unlist(owner$.context$snapshot$state_history))]])
    built <- buildWorkflowAnalysisRecord(owner)$ruv_diagnostics
    # JSON keeps the doubles
    expect_identical(section$after$cheap$assays$pos$d7$noise, built$after$cheap$assays$pos$d7$noise)
    expect_identical(section$before$cheap$control_list$sha256, trxControlListSha256(kit316RouteListed()))
    expect_false(any(grepl("pos_f|neg_f", unlist(section))))
    # the list of the replay is the one a step of the record holds under the section's hash
    listed <- workflowReplayRuvControlList(record)
    expect_setequal(listed, kit316RouteListed())
    # computed again from the record, with the automatic deadline forced: the values are computed without it, the
    # recorded timeout stays a status and is not computed
    snapshot <- owner$.context$snapshot
    snapshot$ruv_diagnostics <- NULL
    withWorkflowStateScope(owner, function() publishWorkflowStateHead(owner$.context, snapshot))
    expect_false("ruv_diagnostics" %in% names(buildWorkflowAnalysisRecord(owner)))
    withr::with_options(list(MultiScholaR.ruv_diagnostics_deadline = 1e-4), kit316Quiet(replayWorkflowRuvDiagnostics(owner, record, listed)))
    again <- buildWorkflowAnalysisRecord(owner)$ruv_diagnostics
    expect_identical(again, built)
    expect_identical(again$after$shuffle$assays$pos$d3$status, "ok")
    expect_identical(again$before$shuffle$assays$pos$d3$status, "timed_out")
    # an entry whose state has left the history is not listed
    stale <- owner$.context$snapshot
    stale$ruv_diagnostics$after$cheap$source$entity_id <- "not-a-state-of-the-history"
    expect_false("cheap" %in% names(workflowRecordRuvDiagnostics(owner, stale)$after))
})

test_that("T13 a managed session queues the same requests per stage as the in-process route computes: the cheap part first, and in process the shuffle part is the analyst's", {
    queued <- list()
    runner <- list(run = function(actions, done = NULL, failed = NULL, dropped = NULL) queued[[length(queued) + 1L]] <<- actions)
    in_process <- list()
    manager <- structure(new.env(), class = "DIAStateAdapter")
    workflow <- list(state_manager = manager, ruv_control_list = c("b", "a"))
    route <- function(runner) list(operation = "lipid_ruv_diagnostics", runner = function() runner, offset = 0.5,
        in_process = function(parameters) {
            in_process[[length(in_process) + 1L]] <<- parameters
            list(message = "stand-in")
        })
    log <- character()
    normData <- shiny::reactiveValues()
    expect_true(requestOmicNormRuvDiagnostics("before", route(runner), workflow, list(), function(text) log <<- c(log, text)))
    expect_true(requestOmicNormRuvDiagnostics("before", route(NULL), workflow, normData, function(text) log <<- c(log, text)))
    expect_length(queued, 1L)
    expect_identical(vapply(queued[[1L]], function(action) action$operation, ""), rep("lipid_ruv_diagnostics", 2L))
    expect_identical(vapply(queued[[1L]], function(action) action$parameters$part, ""), c("cheap", "shuffle"))
    # in process the automatic request is the cheap part alone (the same parameters as the worker's cheap action); the
    # shuffle part waits for the analyst's Compute
    expect_length(in_process, 1L)
    expect_identical(queued[[1L]][[1L]]$parameters, in_process[[1L]])
    expect_identical(in_process[[1L]][c("stage", "part", "requested", "control_ids", "offset")],
        list(stage = "before", part = "cheap", requested = FALSE, control_ids = c("b", "a"), offset = 0.5))
    expect_identical(shiny::isolate(normData$ruv_diagnostics_pending), "before")
    # a failure is the log's, and stops nothing
    expect_identical(log, "RUV diagnostics not computed: stand-in")
    # the analyst's request is the shuffle part alone, the same on both routes
    requestOmicNormRuvDiagnostics("after", route(runner), workflow, list(), function(text) NULL, parts = "shuffle", requested = TRUE)
    requestOmicNormRuvDiagnostics("after", route(NULL), workflow, normData, function(text) NULL, parts = "shuffle", requested = TRUE)
    expect_length(queued, 2L)
    expect_identical(in_process[[2L]][c("stage", "part", "requested")], list(stage = "after", part = "shuffle", requested = TRUE))
    expect_identical(queued[[2L]][[1L]]$parameters, in_process[[2L]])
    # a failed Compute leaves the stage pending
    expect_identical(shiny::isolate(normData$ruv_diagnostics_pending), "before")
})

# ---- The proteomics route (DIA, label-free, TMT): the action before and after a run with the factors in the model --

# `technical = FALSE`: every run its own biological unit, so that no technical replicates are declared (D7 is computed).
# `proteins`: the recipe "small" with that many proteins (D8 needs 50 controls measured in every sample); `protected`: the
# control list the quality filters were run with (KIT-312: a supplied-controls run takes that list).
kit316ProtStore <- function(env = parent.frame(), technical = TRUE, proteins = NULL, protected = NULL) {
    manager <- newDIAStateAdapter(newWorkflowEntityStore(withr::local_tempdir(.local_envir = env), "kit-316-route", "DIA"),
        WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    manager$.context$reference_states <- TRUE
    setDIAStepProvenance(manager, "design_builder")
    object <- makeWorkflowCheckpointProtein(kit316Recipe(proteins))
    if (!technical) object@design_matrix$tech_rep_group <- as.character(object@design_matrix$Run)
    if (!is.null(protected)) object@args[[QC_PROTECTED_ARGS_KEY]] <- protected
    manager$saveState("protein_replicate_filtered", object, list(), "source")
    manager
}

kit316Recipe <- function(proteins = NULL) {
    recipe <- readWorkflowCheckpointRecipe("small")
    if (!is.null(proteins)) recipe$n_proteins <- as.integer(proteins)
    recipe
}

# The number of calls of the count estimate from here on, each of which stops (T16: after a run no shuffle is repeated).
# D3 with the declared batch also removed is an estimate of its own, which no run saves: it is computed and not counted.
kit316NoEstimate <- function(env = parent.frame()) {
    counter <- new.env(parent = emptyenv())
    counter$calls <- 0L
    estimate <- estimateRuvFactorCount
    testthat::local_mocked_bindings(estimateRuvFactorCount = function(..., additional_term = NULL) {
        if (!is.null(additional_term)) return(estimate(..., additional_term = additional_term))
        counter$calls <- counter$calls + 1L
        stop("the estimate was computed again")
    }, .package = "MultiScholaR", .env = env)
    counter
}

test_that("T13 the proteomics action reads the head before a run and, after it, the run's factors, tested matrix and saved estimate", {
    skip_if_not_installed("sva")
    manager <- kit316ProtStore()
    expect_identical(workflowOperationEntry("normalization-ruv-diagnostics")$handler, "computeWorkflowDiaRuvDiagnosticsAction")
    request <- function(stage, part) {
        display <- kit316Quiet(withWorkflowStateScope(manager, function() computeWorkflowDiaRuvDiagnosticsAction(manager,
            list(operation = "normalization-ruv-diagnostics", parameters = list(stage = stage, part = part),
                input_references = list(state = getWorkflowStateReference(manager))), NULL)$display))
        if (!is.null(display$message)) stop(display$message)
        acceptRuvDiagnosticsProduct(manager, display)
    }
    start <- getWorkflowStateReference(manager)
    before <- request("before", "cheap")
    expect_identical(before$state, start$entity_id)
    expect_identical(before$scale$name, "log2_median")
    expect_identical(names(before$assays), "proteins")
    expect_identical(before$assays$proteins$d5$status, "no_list")
    # a run with the factors in the model, as the tab runs and commits it
    parameters <- list(norm_method = "quantile", ruv_mode = "manual", auto_percentage_min = NULL, auto_percentage_max = NULL,
        separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL, ruv_percentage = 50, ruv_k = 1, grouping = "group",
        ruv_design = "groups_all_features", ruv_k_rule = "user", ruv_k_seed = NULL)
    kit316Quiet(withDIAStateScope(manager, function() {
        run <- computeDIAReferenceNormalization(manager, start, parameters)
        commit <- diaNormalizationCommit(manager, parameters, run)
        commitWorkflowReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
    }))
    corrected <- getWorkflowStateReference(manager)
    expect_false(identical(corrected$entity_id, start$entity_id))
    after <- request("after", "cheap")
    expect_identical(after$stage, "after")
    expect_identical(after$state, corrected$entity_id)
    expect_null(after$assays$proteins$d1)
    object <- withDIAStateScope(manager, function() readWorkflowExecutionComponents(manager, corrected))
    design <- as.data.frame(object@design_matrix)
    tested <- object@args$ruv_uncorrected_quant
    runs <- as.character(design[[object@sample_id]])
    runs <- runs[runs %in% colnames(tested)]
    rows <- match(runs, as.character(design[[object@sample_id]]))
    d7 <- after$assays$proteins$d7
    by_hand <- ruvDiagD7(tested[, runs, drop = FALSE], as.character(design[[object@group_id]])[rows],
        matrix(design$W1[rows], ncol = 1L, dimnames = list(runs, "W1")), technical_replicates = isTRUE(after$technical_replicates),
        noise_shuffled = d7$noise_shuffled %||% NA_real_)
    expect_identical(d7$status, by_hand$status)
    expect_equal(d7$pairs, by_hand$pairs, tolerance = 1e-12)
    # D6: the per-factor value the step saved for UVR-070
    d6 <- after$assays$proteins$d6
    expect_identical(d6[c("status", "k", "association_source", "first_pass_check")],
        list(status = "ok", k = 1L, association_source = "recorded", first_pass_check = FALSE))
    expect_equal(d6$factors$group, ruvFactorGroupAssociations(matrix(design$W1[rows], ncol = 1L), as.character(design[[object@group_id]])[rows]),
        tolerance = 1e-12)
    shuffled <- request("after", "shuffle")
    expect_identical(shuffled$assays$proteins$d3$status, "ok")
    expect_identical(shuffled$assays$proteins$d8$status, "not_supplied_controls")
    expect_identical(names(buildWorkflowAnalysisRecord(manager)$ruv_diagnostics), c("before", "after"))
})

test_that("T13 the proteomics action after a design without factors: `none` gives the values and no D6 or D7; the batch alone in the model gives D7 the batch", {
    skip_if_not_installed("limma")
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    skipped <- list(norm_method = "quantile", ruv_mode = "skip", auto_percentage_min = NULL, auto_percentage_max = NULL,
        separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL, ruv_percentage = 50, ruv_k = 1, grouping = "group")
    designs <- list(none = c(skipped, list(ruv_design = "none", ruv_k_rule = NULL, ruv_k_seed = NULL)),
        batch_in_model = c(skipped, list(ruv_design = "batch_in_model", ruv_k_rule = NULL, ruv_k_seed = NULL, ruv_batch_column = "batch")))
    for (name in names(designs)) {
        manager <- kit316ProtStore(technical = FALSE)
        start <- getWorkflowStateReference(manager)
        kit316Quiet(withDIAStateScope(manager, function() {
            run <- computeDIAReferenceNormalization(manager, start, designs[[name]])
            commit <- diaNormalizationCommit(manager, designs[[name]], run)
            commitWorkflowReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
        }))
        declared <- getWorkflowStateReference(manager)
        expect_false(identical(declared$entity_id, start$entity_id), info = name)
        display <- kit316Quiet(withWorkflowStateScope(manager, function() computeWorkflowDiaRuvDiagnosticsAction(manager,
            list(operation = "normalization-ruv-diagnostics", parameters = list(stage = "after", part = "cheap"),
                input_references = list(state = getWorkflowStateReference(manager))), NULL)$display))
        # the action's own failure, if any, is the test's
        if (!is.null(display$message)) stop(paste(name, display$message))
        after <- acceptRuvDiagnosticsProduct(manager, display)
        expect_identical(after[c("stage", "state")], list(stage = "after", state = declared$entity_id), info = name)
        expect_false(isTRUE(after$technical_replicates), info = name)
        expect_true(is.character(after$assays$proteins$d2$status), info = name)
        expect_identical(after$assays$proteins$d6, list(status = "no_terms"), info = name)
        d7 <- after$assays$proteins$d7
        if (identical(name, "none")) {
            expect_identical(d7, list(status = "no_terms"))
            next
        }
        # the batch alone in the model: the test reads the state's own (normalised) table with the batch as a term
        object <- withDIAStateScope(manager, function() readWorkflowExecutionComponents(manager, declared))
        expect_identical(object@args$ruvCovariates[c("ruv_design", "ruv_batch_column")], list(ruv_design = "batch_in_model", ruv_batch_column = "batch"))
        expect_null(object@args$ruv_uncorrected_quant)
        design <- as.data.frame(object@design_matrix)
        table <- as.data.frame(object@protein_quant_table)
        runs <- as.character(design[[object@sample_id]])
        runs <- runs[runs %in% names(table)]
        rows <- match(runs, as.character(design[[object@sample_id]]))
        tested <- as.matrix(table[, runs, drop = FALSE])
        storage.mode(tested) <- "double"
        rownames(tested) <- as.character(table[[object@protein_id_column]])
        by_hand <- ruvDiagD7(tested, as.character(design[[object@group_id]])[rows], ruvDiagIndicators(as.character(design$batch)[rows]),
            random_reference = FALSE)
        expect_identical(d7[c("status", "q", "batch_in_model", "k")], list(status = "ok", q = 1L, batch_in_model = TRUE, k = 0L))
        expect_equal(d7$pairs[names(by_hand$pairs)], by_hand$pairs, tolerance = 1e-12)
        expect_equal(d7$pairs$layout, 1, tolerance = 1e-12)
    }
})

# ---- On-disk audit F-01: on a managed proteomics session the diagnostics are the worker's alone ------------------------

# ---- Implementation audit I-01, I-02: D8 through each route's own kernel after a supplied-controls run -------------------

test_that("I-02 the proteomics action after a supplied-controls run computes D8 through the run's own kernel and repeats no count estimate", {
    skip_if_not_installed("sva")
    ids <- sprintf("PG_%06d", 1:120)
    listed <- ids[seq(1L, 120L, by = 2L)]
    manager <- kit316ProtStore(proteins = 120L, protected = listed)
    start <- getWorkflowStateReference(manager)
    parameters <- list(norm_method = "quantile", ruv_mode = "manual", auto_percentage_min = NULL, auto_percentage_max = NULL,
        separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL, ruv_percentage = 50, ruv_k = 1, grouping = "group",
        ruv_design = "supplied_controls", ruv_k_rule = "user", ruv_k_seed = NULL, ruv_control_ids = listed)
    kit316Quiet(withDIAStateScope(manager, function() {
        run <- computeDIAReferenceNormalization(manager, start, parameters)
        commit <- diaNormalizationCommit(manager, parameters, run)
        commitWorkflowReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
    }))
    corrected <- getWorkflowStateReference(manager)
    expect_false(identical(corrected$entity_id, start$entity_id))
    estimate <- kit316NoEstimate()
    display <- kit316Quiet(withWorkflowStateScope(manager, function() computeWorkflowDiaRuvDiagnosticsAction(manager,
        list(operation = "normalization-ruv-diagnostics", parameters = list(stage = "after", part = "shuffle", control_ids = listed),
            input_references = list(state = getWorkflowStateReference(manager))), NULL)$display))
    expect_null(display$message)
    shuffled <- acceptRuvDiagnosticsProduct(manager, display)
    expect_identical(shuffled$state, corrected$entity_id)
    d8 <- shuffled$assays$proteins$d8
    expect_identical(d8$status, "ok", info = paste(d8$reason_code, d8$reason))
    expect_identical(d8[c("usable", "k", "halves")], list(usable = 60L, k = 1L, halves = c(30L, 30L)))
    expect_identical(d8$after$expected_share, 0.05)
    # the run saved its estimate beside the user's k, so D3 reads it; D8 is two factor estimates and no count estimate
    expect_identical(shuffled$assays$proteins$d3$status, "ok")
    expect_identical(estimate$calls, 0L)
})

test_that("I-01 DIA with limpa after a supplied-list run: D8 is computed through the run's own factor estimate, on a table whose rows were subset, without a count estimate", {
    skip_if_not_installed("sva")
    skip_if_not_installed("limpa")
    rolled <- rollUpPrecursorToPeptide(makeWorkflowCheckpointPeptide(kit316Recipe(120L)), core_utilisation = NA)
    quantified <- kit316Quiet(proteinMissingValueImputationLimpa(log2TransformPeptideMatrix(calcPeptideMatrix(rolled)),
        dpc_slope = 0.8, verbose = FALSE, chunk = 1000, engine = "limpa"))
    ids <- as.character(quantified@protein_quant_table[[quantified@protein_id_column]])
    listed <- sort(ids)[seq(1L, length(ids), by = 2L)]
    expect_gte(length(listed), 50L)
    half <- length(listed) %/% 2L
    # the cause (audit I-01), on the factor estimate itself: a base data frame keeps its row names through a row
    # subset, and `computeRuvCovariates` moves the id column to the row names of a table that has none
    subset <- quantified
    subset@protein_quant_table <- as.data.frame(quantified@protein_quant_table)[ids != listed[[1L]], , drop = FALSE]
    expect_error(computeRuvCovariates(subset, 1L, ids[ids != listed[[1L]]] %in% listed, "group"), "row names")
    manager <- newDIAStateAdapter(newWorkflowEntityStore(withr::local_tempdir(), "kit-316-limpa", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager))
    manager$.context$reference_states <- TRUE
    manager$saveState("correlation_filtered", quantified, list(), "fixture")
    manager$setWorkflowType("DIA_LIMPA")
    start <- getWorkflowStateReference(manager)
    parameters <- resolveDIARuvCovariatesParameters(list(), "group", ruv_control_rule = "supplied_list", ruv_control_ids = listed,
        ruv_k_rule = "user", ruv_k = 1)
    run <- kit316Quiet(withDIAStateScope(manager, function() {
        run <- computeDIAReferenceRuvCovariates(manager, start, parameters)
        commit <- diaRuvCovariatesCommit(manager, parameters, run)
        commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
        run
    }))
    corrected <- getWorkflowStateReference(manager)
    expect_identical(manager$current_state, "ruv_covariates")
    expect_identical(diaRuvDiagnosticsRunState(manager)$entity_id, corrected$entity_id)
    # the kernel is the run's own factor estimate: with the whole list and nothing held out it gives the run's factors
    inputs <- kit316Quiet(withDIAStateScope(manager, function() diaRuvDiagnosticsRunInputs(manager, corrected)))
    whole <- kit316Quiet(inputs$assays$proteins$run$kernel(listed, character()))
    expect_identical(whole$status, "ok", info = whole$reason)
    if (is.matrix(whole$W)) expect_equal(unname(whole$W[rownames(run$value$W), , drop = FALSE]), unname(run$value$W), tolerance = 1e-12)
    estimate <- kit316NoEstimate()
    display <- kit316Quiet(withWorkflowStateScope(manager, function() computeWorkflowDiaRuvDiagnosticsAction(manager,
        list(operation = "normalization-ruv-diagnostics", parameters = list(stage = "after", part = "shuffle", control_ids = listed),
            input_references = list(state = getWorkflowStateReference(manager))), NULL)$display))
    expect_null(display$message)
    shuffled <- acceptRuvDiagnosticsProduct(manager, display)
    expect_identical(shuffled$state, corrected$entity_id)
    d8 <- shuffled$assays$proteins$d8
    expect_identical(d8$status, "ok", info = paste(d8$reason_code, d8$reason))
    expect_identical(d8[c("usable", "k", "halves")], list(usable = length(listed), k = 1L, halves = c(half, length(listed) - half)))
    # the run saved its estimate beside the user's k, so D3 reads it; D8 is two factor estimates and no count estimate
    expect_identical(shuffled$assays$proteins$d3$status, "ok")
    expect_identical(estimate$calls, 0L)
})

test_that("F-01 while another module's action holds a managed proteomics session nothing is computed or read here, and the requests are queued once it is free", {
    manager <- kit316ProtStore()
    queued <- list()
    drops <- list()
    runner <- list(run = function(actions, done = NULL, failed = NULL, dropped = NULL) {
        queued[[length(queued) + 1L]] <<- actions
        drops[[length(drops) + 1L]] <<- dropped
    }, step = list(active = function() NULL))
    application <- new.env()
    application$active <- "another-module-action"
    # the KIT-082 probe: what the controller would call to compute the diagnostics or to read a state or a table
    reads <- character()
    action <- computeWorkflowDiaRuvDiagnosticsAction
    components <- readWorkflowExecutionComponents
    table <- materializeWorkflowTable
    local_mocked_bindings(workflowOmicsManagedActions = function(omic_type) runner,
        workflowSessionApplication = function(session) application,
        computeWorkflowDiaRuvDiagnosticsAction = function(...) {
            reads <<- c(reads, "computeWorkflowDiaRuvDiagnosticsAction")
            action(...)
        },
        readWorkflowExecutionComponents = function(...) {
            reads <<- c(reads, "readWorkflowExecutionComponents")
            components(...)
        },
        materializeWorkflowTable = function(...) {
            reads <<- c(reads, "materializeWorkflowTable")
            table(...)
        }, .package = "MultiScholaR")
    log <- character()
    normData <- NULL
    server <- function(input, output, session) {
        workflowData <- shiny::reactiveValues(state_manager = manager, state_update_trigger = 0L, ruv_control_list = NULL)
        normData <<- shiny::reactiveValues()
        registerProtNormRuvDiagnosticsRequests(input, function() "normalization", workflowData, normData, function(text) log <<- c(log, text))
    }
    shiny::testServer(server, {
        session$flushReact()
        # held: no request, nothing computed, no state or table read, and the head is still to be requested
        expect_length(queued, 0L)
        expect_identical(reads, character())
        expect_null(shiny::isolate(normData$ruv_diagnostics_head))
        # the analyst's "Compute" waits as well
        session$setInputs(ruv_diag_compute = 1L)
        session$elapse(600)
        expect_length(queued, 0L)
        expect_identical(reads, character())
        # free: the stage's two requests and the analyst's go to the worker; this process still computes and reads nothing
        application$active <- NULL
        session$elapse(600)
        expect_length(queued, 2L)
        operations <- unlist(lapply(queued, function(actions) vapply(actions, function(action) action$operation, "")))
        expect_identical(operations, rep("normalization-ruv-diagnostics", 3L))
        asked <- vapply(queued, function(actions) isTRUE(actions[[1L]]$parameters$requested), logical(1L))
        parts <- lapply(queued, function(actions) vapply(actions, function(action) action$parameters$part, ""))
        expect_identical(parts[!asked], list(c("cheap", "shuffle")))
        expect_identical(parts[asked], list("shuffle"))
        expect_identical(unique(unlist(lapply(queued, function(actions) vapply(actions, function(action) action$parameters$stage, "")))), "before")
        expect_identical(shiny::isolate(normData$ruv_diagnostics_head), paste("before", getWorkflowStateReference(manager)$entity_id))
        expect_identical(reads, character())
        expect_identical(log, character())
        # once requested, nothing is asked again
        session$elapse(600)
        expect_length(queued, 2L)
        # a request the runner drops because another action failed leaves the head unmarked (implementation audit I-08),
        # so the next reading of the head asks again; nothing is computed or read here for it
        expect_length(drops, 2L)
        drops[[1L]]()
        expect_null(shiny::isolate(normData$ruv_diagnostics_head))
        expect_identical(reads, character())
        expect_identical(log, character())
    })
})

# ---- KIT-321 (VAL-672, VAL-674, VAL-675): without the managed worker only the shuffle part waits for "Compute" --------

kit321Count <- function(html) lengths(regmatches(html, gregexpr("id=\"norm-ruv_diag_compute\"", html, fixed = TRUE)))

# A frame binding and config that need no store: the requests are the stand-ins'.
kit321Frame <- function() list(binding = list(binding = list(omic_type = "lipidomics", prefix = "lipid", class = "C"),
    read_metadata = function(manager) list(class = "C")), norm = list(panels = list(log2 = list(offset = 0))))

test_that("KIT-321 A1 without a runner an automatic request computes the cheap part and leaves the shuffle part pending", {
    calls <- list()
    route <- list(operation = "lipid_ruv_diagnostics", runner = function() NULL, offset = 0, busy_text = "busy",
        in_process = function(parameters) {
            calls[[length(calls) + 1L]] <<- parameters
            list(message = "stand-in")
        })
    workflow <- list(state_manager = structure(new.env(), class = "DIAStateAdapter"), ruv_control_list = NULL)
    normData <- shiny::reactiveValues()
    expect_true(requestOmicNormRuvDiagnostics("before", route, workflow, normData, function(text) NULL))
    expect_identical(vapply(calls, function(parameters) parameters$part, ""), "cheap")
    expect_identical(shiny::isolate(normData$ruv_diagnostics_pending), "before")
    expect_null(shiny::isolate(normData$ruv_diagnostics))
})

test_that("KIT-321 A2 proteomics without a runner: entry computes the cheap part, Compute the shuffle part after a notice, and a queued second press nothing", {
    skip_if_not_installed("sva")
    skip_if_not_installed("ruv")
    manager <- kit316ProtStore()
    calls <- list()
    rec <- new.env()
    rec$events <- character()
    action <- computeWorkflowDiaRuvDiagnosticsAction
    deadline <- ruvDiagWithDeadline
    limits <- list()
    local_mocked_bindings(workflowOmicsManagedActions = function(omic_type) NULL,
        workflowSessionApplication = function(session) NULL,
        computeWorkflowDiaRuvDiagnosticsAction = function(owner, request, ...) {
            calls[[length(calls) + 1L]] <<- request$parameters
            rec$events <- c(rec$events, "compute")
            kit316Quiet(action(owner, request, ...))
        },
        # the wrapper clears any time limit the caller set (KIT-317 F-2): an automatic request must never reach it
        ruvDiagWithDeadline = function(compute, seconds = NULL) {
            limits[length(limits) + 1L] <<- list(seconds)
            deadline(compute, seconds)
        },
        ruvDiagnosticsNotice = function(text) {
            rec$events <- c(rec$events, "notice")
            function() rec$events <- c(rec$events, "removed")
        }, .package = "MultiScholaR")
    normData <- NULL
    server <- function(input, output, session) {
        workflowData <- shiny::reactiveValues(state_manager = manager, state_update_trigger = 0L, ruv_control_list = NULL)
        normData <<- shiny::reactiveValues()
        registerProtNormRuvDiagnosticsRequests(input, function() "normalization", workflowData, normData, function(text) NULL)
    }
    shiny::testServer(server, {
        session$flushReact()
        expect_identical(vapply(calls, function(parameters) parameters$part, ""), "cheap")
        expect_identical(shiny::isolate(normData$ruv_diagnostics_pending), "before")
        expect_false(is.null(shiny::isolate(normData$ruv_diagnostics)$before$cheap))
        expect_null(shiny::isolate(normData$ruv_diagnostics)$before$shuffle)
        expect_length(limits, 0L)
        rec$events <- character()
        session$setInputs(ruv_diag_compute = 1L)
        session$elapse(600)
        session$flushReact()
        expect_length(calls, 2L)
        expect_identical(calls[[2L]][c("stage", "part", "requested")], list(stage = "before", part = "shuffle", requested = TRUE))
        expect_identical(rec$events, c("notice", "compute", "removed"))
        expect_null(shiny::isolate(normData$ruv_diagnostics_pending))
        expect_false(is.null(shiny::isolate(normData$ruv_diagnostics)$before$shuffle))
        expect_identical(limits, list(NULL))
        # a press that was queued while R was computing finds the stage computed
        session$setInputs(ruv_diag_compute = 2L)
        session$elapse(600)
        session$flushReact()
        expect_length(calls, 2L)
    })
})

test_that("KIT-321 A3 after a run without a runner the after stage waits for Compute, and a failed Compute leaves it pending to be asked again", {
    calls <- list()
    events <- character()
    local_mocked_bindings(workflowOmicsManagedActions = function(omic_type) NULL,
        runWorkflowOmicsPublicationInProcess = function(binding, manager, operation, parameters, paths) {
            calls[[length(calls) + 1L]] <<- parameters
            list(message = "stand-in")
        },
        ruvDiagnosticsNotice = function(text) {
            events <<- c(events, "notice")
            function() events <<- c(events, "removed")
        }, .package = "MultiScholaR")
    manager <- structure(new.env(), class = "DIAStateAdapter")
    normData <- NULL
    server <- function(input, output, session) {
        workflowData <- shiny::reactiveValues(state_manager = manager, ruv_control_list = NULL)
        normData <<- shiny::reactiveValues(ruv_run_finished = 0L)
        registerOmicNormRuvDiagnosticsRequests(input, NULL, workflowData, list(), normData, function(text) NULL, kit321Frame())
    }
    shiny::testServer(server, {
        session$flushReact()
        normData$ruv_run_finished <- 1L
        session$flushReact()
        expect_identical(vapply(calls, function(parameters) parameters$part, ""), "cheap")
        expect_identical(calls[[1L]]$stage, "after")
        expect_identical(shiny::isolate(normData$ruv_diagnostics_pending), "after")
        session$setInputs(ruv_diag_compute = 1L)
        session$flushReact()
        expect_length(calls, 2L)
        expect_identical(calls[[2L]][c("stage", "part", "requested")], list(stage = "after", part = "shuffle", requested = TRUE))
        expect_identical(shiny::isolate(normData$ruv_diagnostics_pending), "after")
        session$setInputs(ruv_diag_compute = 2L)
        session$flushReact()
        expect_length(calls, 3L)
        expect_identical(events, rep(c("notice", "removed"), 2L))
    })
})

test_that("KIT-321 A4 the Compute control is offered after a time-out, with the time-out's sentence", {
    skip_if_not_installed("sva")
    texts <- kit316PanelTexts()
    timed_out <- buildRuvDiagnosticsProduct("before", "shuffle", kit316PanelInputs(), deadline = 0.001)
    tags <- as.character(ruvDiagnosticsAssayTags(ruvDiagnosticsView(list(before = list(shuffle = timed_out)), 1L), shiny::NS("norm"), 1L, texts))
    expect_identical(kit321Count(tags), 1L)
    expect_match(tags, sprintf(texts[["diag_timed_out"]], formatRuvDiagnosticNumber(0.001, "seed")), fixed = TRUE)
})

test_that("KIT-321 A5 a pending stage shows its sentence and the one control, with or without a view; no pending gives today's output", {
    skip_if_not_installed("sva")
    texts <- kit316PanelTexts()
    ns <- shiny::NS("norm")
    empty <- as.character(ruvDiagnosticsAssayTags(list(), ns, 1L, texts, pending = "before"))
    expect_match(empty, texts[["diag_compute_pending"]], fixed = TRUE)
    expect_identical(kit321Count(empty), 1L)
    expect_null(ruvDiagnosticsAssayTags(list(), ns, 1L, texts, pending = NULL))
    timed_out <- buildRuvDiagnosticsProduct("before", "shuffle", kit316PanelInputs(), deadline = 0.001)
    view <- ruvDiagnosticsView(list(before = list(shuffle = timed_out)), 1L)
    pending <- as.character(ruvDiagnosticsAssayTags(view, ns, 1L, texts, pending = "before"))
    expect_match(pending, texts[["diag_compute_pending"]], fixed = TRUE)
    expect_identical(kit321Count(pending), 1L)
    expect_identical(ruvDiagnosticsAssayTags(view, ns, 1L, texts, pending = NULL), ruvDiagnosticsAssayTags(view, ns, 1L, texts))
    # a later row draws neither the sentence nor a control of its own while a stage is pending (one id for the section)
    later <- as.character(ruvDiagnosticsAssayTags(view, ns, 2L, texts, pending = "before"))
    expect_identical(kit321Count(later), 0L)
    expect_false(grepl(texts[["diag_compute_pending"]], later, fixed = TRUE))
})

test_that("KIT-321 A6 a managed Compute after a time-out queues the shuffle part with no limit and sets nothing pending", {
    queued <- list()
    runner <- list(run = function(actions, done = NULL, failed = NULL, dropped = NULL) queued[[length(queued) + 1L]] <<- actions)
    route <- list(operation = "lipid_ruv_diagnostics", runner = function() runner, offset = 0, busy_text = "busy",
        in_process = function(parameters) stop("not in process"))
    workflow <- list(state_manager = structure(new.env(), class = "DIAStateAdapter"), ruv_control_list = NULL)
    normData <- shiny::reactiveValues()
    expect_true(requestOmicNormRuvDiagnostics("before", route, workflow, normData, function(text) NULL, parts = "shuffle", requested = TRUE))
    expect_identical(queued[[1L]][[1L]]$parameters[c("stage", "part", "requested")], list(stage = "before", part = "shuffle", requested = TRUE))
    expect_null(shiny::isolate(normData$ruv_diagnostics_pending))
})

test_that("KIT-321 A8 the notice is handed to the browser before R computes, and is removed when the compute ends or fails", {
    events <- character()
    shown <- character()
    local_mocked_bindings(ruvDiagnosticsNotice = function(text) {
        events <<- c(events, "notice")
        shown <<- c(shown, text)
        function() events <<- c(events, "removed")
    }, .package = "MultiScholaR")
    fail <- FALSE
    route <- list(operation = "lipid_ruv_diagnostics", runner = function() NULL, offset = 0,
        busy_text = kit316PanelTexts()[["diag_computing"]],
        in_process = function(parameters) {
            events <<- c(events, "compute")
            if (fail) stop("boom")
            list(message = "stand-in")
        })
    workflow <- list(state_manager = structure(new.env(), class = "DIAStateAdapter"), ruv_control_list = NULL)
    log <- character()
    normData <- shiny::reactiveValues()
    server <- function(input, output, session) NULL
    shiny::testServer(server, {
        ask <- function() requestOmicNormRuvDiagnostics("before", route, workflow, normData,
            function(text) log <<- c(log, text), requested = TRUE)
        # inside the session the compute waits for the flush that follows the notice
        ask()
        expect_identical(events, "notice")
        expect_identical(shown, route$busy_text)
        session$flushReact()
        expect_identical(events, c("notice", "compute", "compute", "removed"))
        events <<- character()
        fail <<- TRUE
        log <<- character()
        ask()
        expect_identical(events, "notice")
        session$flushReact()
        expect_identical(events, c("notice", "compute", "compute", "removed"))
        expect_identical(log, rep("RUV diagnostics not computed: boom", 2L))
    })
})

# The frame's requests with the head, its products and the history's rule stood in for.
kit321FrameServer <- function(state, env = parent.frame()) {
    state$calls <- list()
    local_mocked_bindings(workflowOmicsManagedActions = function(omic_type) NULL,
        runWorkflowOmicsPublicationInProcess = function(binding, manager, operation, parameters, paths) {
            state$calls <- c(state$calls, list(parameters))
            list(message = "stand-in")
        },
        getWorkflowStateReference = function(manager) list(entity_id = state$head),
        readRuvDiagnosticsOfHead = function(manager) state$held,
        ruvDiagnosticsBeforeApplies = function(manager, prefix) state$applies,
        .package = "MultiScholaR", .env = env)
}

test_that("KIT-321 A9 a new head's pending stage is the one its products leave without a shuffle part", {
    state <- new.env()
    state$head <- "h1"
    state$held <- list()
    state$applies <- TRUE
    kit321FrameServer(state)
    manager <- structure(new.env(), class = "DIAStateAdapter")
    normData <- NULL
    tab <- shiny::reactiveVal("other")
    server <- function(input, output, session) {
        workflowData <- shiny::reactiveValues(state_manager = manager, ruv_control_list = NULL)
        normData <<- shiny::reactiveValues()
        registerOmicNormRuvDiagnosticsRequests(input, tab, workflowData, list(), normData, function(text) NULL, kit321Frame())
    }
    shiny::testServer(server, {
        tab("norm")
        session$flushReact()
        expect_length(state$calls, 1L)
        expect_identical(shiny::isolate(normData$ruv_diagnostics_pending), "before")
        tab("other")
        session$flushReact()
        # a head that holds its cheap part and no shuffle part: nothing is requested, and Compute is still offered
        state$head <- "h2"
        state$held <- list(before = list(cheap = list(state = "h2")))
        tab("norm")
        session$flushReact()
        expect_length(state$calls, 1L)
        expect_identical(shiny::isolate(normData$ruv_diagnostics_pending), "before")
        # a head that holds both parts: nothing is pending
        tab("other")
        session$flushReact()
        state$head <- "h3"
        state$held <- list(before = list(cheap = list(state = "h3"), shuffle = list(state = "h3")))
        tab("norm")
        session$flushReact()
        expect_null(shiny::isolate(normData$ruv_diagnostics_pending))
    })
})

test_that("KIT-321 I-02 returning to the tab after a run keeps the after stage pending, and a restored head offers Compute", {
    state <- new.env()
    state$head <- "h1"
    state$held <- list()
    state$applies <- TRUE
    kit321FrameServer(state)
    manager <- structure(new.env(), class = "DIAStateAdapter")
    normData <- NULL
    tab <- shiny::reactiveVal("other")
    server <- function(input, output, session) {
        workflowData <- shiny::reactiveValues(state_manager = manager, ruv_control_list = NULL)
        normData <<- shiny::reactiveValues(ruv_run_finished = 0L)
        registerOmicNormRuvDiagnosticsRequests(input, tab, workflowData, list(), normData, function(text) NULL, kit321Frame())
    }
    shiny::testServer(server, {
        session$flushReact()
        tab("norm")
        session$flushReact()
        normData$ruv_run_finished <- 1L
        session$flushReact()
        expect_length(state$calls, 2L)
        expect_identical(shiny::isolate(normData$ruv_diagnostics_pending), "after")
        tab("other")
        session$flushReact()
        state$head <- "h2"
        state$applies <- FALSE
        state$held <- list(before = list(cheap = list(state = "h1")), after = list(cheap = list(state = "h2")))
        tab("norm")
        session$flushReact()
        expect_length(state$calls, 2L)
        expect_identical(shiny::isolate(normData$ruv_diagnostics_pending), "after")
        # a restored project: the head holds the before cheap part of its own state, so nothing is requested
        tab("other")
        session$flushReact()
        state$head <- "h9"
        state$applies <- TRUE
        state$held <- list(before = list(cheap = list(state = "h9")))
        tab("norm")
        session$flushReact()
        expect_length(state$calls, 2L)
        expect_identical(shiny::isolate(normData$ruv_diagnostics_pending), "before")
    })
})

test_that("KIT-321 N-01 a head after a run never offers the before stage: returning with the after stage complete, and a restored project with it complete", {
    state <- new.env()
    state$head <- "h1"
    state$held <- list()
    state$applies <- TRUE
    kit321FrameServer(state)
    manager <- structure(new.env(), class = "DIAStateAdapter")
    normData <- NULL
    tab <- shiny::reactiveVal("other")
    server <- function(input, output, session) {
        workflowData <- shiny::reactiveValues(state_manager = manager, ruv_control_list = NULL)
        normData <<- shiny::reactiveValues(ruv_run_finished = 0L)
        registerOmicNormRuvDiagnosticsRequests(input, tab, workflowData, list(), normData, function(text) NULL, kit321Frame())
    }
    shiny::testServer(server, {
        session$flushReact()
        tab("norm")
        session$flushReact()
        normData$ruv_run_finished <- 1L
        session$flushReact()
        expect_identical(shiny::isolate(normData$ruv_diagnostics_pending), "after")
        # the analyst computed the after stage; returning to the tab: the before cheap part has no shuffle part, and is not offered
        tab("other")
        session$flushReact()
        state$head <- "h2"
        state$applies <- FALSE
        state$held <- list(before = list(cheap = list(state = "h1")),
            after = list(cheap = list(state = "h2"), shuffle = list(state = "h2")))
        tab("norm")
        session$flushReact()
        expect_null(shiny::isolate(normData$ruv_diagnostics_pending))
        expect_length(state$calls, 2L)
        # a restored project whose head is after a run with the after stage complete
        tab("other")
        session$flushReact()
        state$head <- "h7"
        state$held <- list(before = list(cheap = list(state = "h1")),
            after = list(cheap = list(state = "h7"), shuffle = list(state = "h7")))
        tab("norm")
        session$flushReact()
        expect_null(shiny::isolate(normData$ruv_diagnostics_pending))
        expect_length(state$calls, 2L)
    })
    held <- list(before = list(cheap = list(state = "h1")), after = list(cheap = list(state = "h2"), shuffle = list(state = "h2")))
    expect_null(ruvDiagnosticsPendingStage(held, NULL, "after"))
    expect_identical(ruvDiagnosticsPendingStage(held, NULL, "before"), "before")
    expect_null(ruvDiagnosticsPendingStage(held, list(), "before"))
})

test_that("KIT-321 I-01 the deferred Compute runs outside any reactive context: a failure is logged with the tab's log and stops nothing", {
    # a session proxy that records the flushed callback: the mock session itself hosts `isolate()`, as a real one does
    stored <- NULL
    recording <- function() shiny:::createSessionProxy(shiny::MockShinySession$new(), onFlushed = function(callback, once = TRUE) {
        stored <<- callback
        function() invisible(NULL)
    })
    removed <- 0L
    local_mocked_bindings(ruvDiagnosticsNotice = function(text) function() removed <<- removed + 1L, .package = "MultiScholaR")
    fail <- FALSE
    route <- list(operation = "lipid_ruv_diagnostics", runner = function() NULL, offset = 0, busy_text = "busy",
        in_process = function(parameters) if (fail) stop("boom") else list(message = "stand-in"))
    workflow <- list(state_manager = structure(new.env(), class = "DIAStateAdapter"), ruv_control_list = NULL)
    for (fail in c(FALSE, TRUE)) {
        stored <- NULL
        domain <- recording()
        normData <- omicNormReactiveState()
        normData$ruv_diagnostics_pending <- "before"
        shiny::withReactiveDomain(domain, requestOmicNormRuvDiagnostics("before", route, workflow, normData,
            omicNormAddLog(normData), requested = TRUE))
        expect_false(is.null(stored))
        expect_no_error(stored())
        log <- shiny::isolate(normData$normalization_log)
        expect_match(log, if (fail) "RUV diagnostics not computed: boom" else "RUV diagnostics not computed: stand-in", all = FALSE)
        expect_identical(shiny::isolate(normData$ruv_diagnostics_pending), "before")
    }
    expect_identical(removed, 2L)
})

test_that("KIT-321 A10 the first row's output shows the pending sentence and one control", {
    texts <- kit316PanelTexts()
    design <- list(enabled = TRUE, tables = list(first = list(texts = texts)))
    server <- function(input, output, session) {
        normData <- shiny::reactiveValues(ruv_diagnostics = list(), ruv_diagnostics_pending = "before")
        registerOmicNormRuvDiagnosticsOutputs(input, output, session, normData, design, 1L)
    }
    shiny::testServer(server, {
        html <- as.character(output$ruv_diag_assay1$html)
        expect_match(html, texts[["diag_compute_pending"]], fixed = TRUE)
        expect_identical(lengths(regmatches(html, gregexpr("ruv_diag_compute\"", html, fixed = TRUE))), 1L)
    })
})

test_that("KIT-321 A11 the two texts are in every omic's table, and their numbers come through the formatter", {
    for (features in c("proteins", "genes", "lipids", "metabolites")) {
        texts <- omicGuiRuvTexts(features)
        expect_true(all(c("diag_compute_pending", "diag_computing") %in% names(texts)))
    }
    texts <- omicGuiRuvTexts("genes")
    expect_match(texts[["diag_computing"]], sprintf("%s to %s samples", formatRuvDiagnosticNumber(12, "count"),
        formatRuvDiagnosticNumber(24, "count")), fixed = TRUE)
    expect_match(texts[["diag_computing"]], sprintf("about %s seconds per gene measured in every sample",
        formatRuvDiagnosticNumber(0.01, "ratio")), fixed = TRUE)
})

# ---- The transcriptomics route in process: the before stage on the TMM log-CPM, the after stage on what the run saved

# The KIT-040 corpus generator's small corpus (three biological samples per group, two runs each), filtered and with QC
# finalised, as the transcriptomics design tests build it; the stored KIT-040 products are not read.
# `batch = TRUE`: the design carries the corpus's batch of each run (its `design.tsv`; three batches, each with both groups).
kit316TrxOwner <- function(env = parent.frame(), batch = FALSE, protected = NULL) {
    skipWithoutTrxDeclReference()
    corpus <- new.env(parent = globalenv())
    sys.source(file.path(trxDeclRoot(), "tools/profiling/kit_omics_corpus.R"), corpus)
    dir <- withr::local_tempdir(.local_envir = env)
    corpus$writeKitTrxCorpus(dir, corpus$kitOmicsRecipe("trx_screen", 3L))
    design <- if (batch) {
        declared <- utils::read.delim(file.path(dir, "design.tsv"), stringsAsFactors = FALSE)
        data.frame(Run = declared$sample, group = declared$group, replicates = declared$replicates, batch = declared$batch,
            stringsAsFactors = FALSE)
    }
    fixture <- trxDeclarationsOwner(withr::local_tempdir(.local_envir = env), dir, design = design)
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    kit316Quiet(runTrxReferenceExpressionFilter(fixture$owner, list(), protected_features = protected))
    commitWorkflowOmicsStoreStep(fixture$owner, "trx_qc_finalize", "trx_qc_complete", list(), "QC processing complete - ready for normalization")
    fixture
}

# ONDISK F-02 (the supplied-list transport of R/utils_workflow_execution.R; test-ondisk-f02-request-path.R P1 is the model):
# the diagnostics request carries the design's control list as `control_ids`. Before `control_ids` joined
# `WORKFLOW_SUPPLIED_LIST_PARAMETERS` this test fails at submission: 2,000 identifiers are over the 64 KiB parameter bound.
test_that("F-02 a managed diagnostics request with 2,000 control ids: the worker's request file holds the saved list and no id, and the product is the in-process one", {
    skip_if_not(workflowOwnerCapable())
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    testthat::local_mocked_bindings(workflowExecutionBuildIdentity = function() strrep("f", 64),
        finishWorkflowExecutionJob = function(owner, status) { owner$job <- NULL; list(status = status) },
        .package = "MultiScholaR")
    twin <- kit316RouteOwner()
    fixture <- kit316RouteOwner()
    # the design's controls, one identifier with a non-ASCII letter, and identifiers the data do not hold, 2,000 in all
    listed <- c(kit316RouteListed(), "n\u00e9on_L02")
    listed <- c(listed, sprintf("pad_%05d", seq_len(2000L - length(listed))))
    operation <- "lipid_ruv_diagnostics"
    parameters <- list(stage = "before", part = "cheap", requested = FALSE, control_ids = listed, offset = 0)

    application <- WorkflowExecutionApplication$new()
    directory <- tempfile("application-", tmpdir = withr::local_tempdir())
    dir.create(directory)
    application$config <- workflowProcessApplicationConfig(directory, diagnostic = TRUE, port = 0L)
    application$pid <- Sys.getpid()
    expect_true(checkWorkflowApplication(application))
    owner <- newWorkflowExecutionController(fixture$owner, application)
    withr::defer(closeWorkflowExecutionController(owner))
    reservation <- beginWorkflowGUIAction(application, fixture$owner, operation, list(experiment_label = "test",
        experiment_paths = fixture$paths, omic_type = "lipidomics"))
    launched <- NULL
    testthat::local_mocked_bindings(workflowLaunchService = function(config, unit, role, request_path, ...) {
        if (identical(role, "worker")) launched <<- list(path = request_path, request = readRDS(request_path))
        invisible(NULL)
    }, .package = "MultiScholaR")
    id <- runWorkflowAction(operation, list(state = getWorkflowStateReference(fixture$owner)), parameters, owner,
        reservation = reservation, completion_context = NULL)
    expect_identical(pollWorkflowAction(owner)$status, "running")

    # the file the worker is launched with: the saved list, its hash and count, and no identifier
    held <- launched$request$parameters$control_ids
    expect_identical(names(held), c("supplied_list", "sha256", "count"))
    expect_identical(held$count, 2000L)
    expect_true(isWorkflowTableReference(held$supplied_list))
    expect_false(any(unlist(launched$request$parameters, use.names = FALSE) %in% listed))
    # the controller keeps the identifiers
    expect_identical(owner$job$request$parameters$control_ids, listed)

    # the worker reads that file, as the service runs it
    withr::with_envvar(c(MULTISCHOLAR_WORKFLOW_WORKER = "1"), kit316Quiet(try(
        workflowWorkerMain(c(launched$path, digest::digest(file = launched$path, algo = "sha256"))), silent = TRUE)))
    message <- readRDS(file.path(launched$request$directory, "worker-result.rds"))
    expect_identical(message$status, "complete", info = message$error)
    acceptWorkflowActionResult(owner, message[c("schema", "status", "token", "result")])
    accepted <- resumeWorkflowAction(owner, id)
    managed <- readManagedOmicsResult(fixture$owner, accepted, NULL)$display
    expect_null(managed$message)
    product <- function(manager, display) withWorkflowStateScope(manager, function() resolveWorkflowStateValue(manager$.context, display$product))
    managed <- product(fixture$owner, managed)

    in_process <- kit316Quiet(runWorkflowOmicsPublicationInProcess(omicsDeclarationBindings()$lipidomics, twin$owner, operation, parameters, list()))
    expect_null(in_process$message)
    in_process <- product(twin$owner, in_process)
    expect_identical(managed$assays, in_process$assays)
    expect_identical(managed[c("stage", "part", "scale", "control_list")], in_process[c("stage", "part", "scale", "control_list")])
    # the list was read: D5 finds the design's controls among the 2,000
    expect_identical(managed$assays$pos$d5$usable, 70L)
})

test_that("T13 the transcriptomics action reads the TMM log-CPM before a run and, after it, the run's log-CPM, its factors by sample name and its saved estimate", {
    fixture <- kit316TrxOwner()
    owner <- fixture$owner
    request <- function(stage, part) {
        display <- kit316Quiet(runWorkflowOmicsPublicationInProcess(omicsDeclarationBindings()$transcriptomics, owner,
            "trx_ruv_diagnostics", list(stage = stage, part = part, offset = 0), list()))
        if (!is.null(display$message)) stop(display$message)
        acceptRuvDiagnosticsProduct(owner, display)
    }
    read <- function() withWorkflowStateScope(owner, function() readTrxWorkflowState(owner, "trx_qc_complete"))
    start <- getWorkflowStateReference(owner)
    before <- request("before", "cheap")
    direct <- buildRuvDiagnosticsProduct("before", "cheap", ruvDiagnosticsObjectInputs(read()), state = start$entity_id)
    expect_identical(before$assays, direct$assays)
    expect_identical(before$scale$name, "tmm_log_cpm")
    expect_identical(before$state, start$entity_id)
    filtered <- trxAssayInputs(read())
    run <- kit316Quiet(runTrxReferenceRuvs(owner, NULL, list(), design_parameters = trxRuvDesignParameters("groups_all_features", 2L, "user")))
    corrected <- getWorkflowStateReference(owner)
    expect_false(identical(corrected$entity_id, start$entity_id))
    after <- request("after", "cheap")
    expect_identical(after[c("stage", "state")], list(stage = "after", state = corrected$entity_id))
    # after a run the product names the scale as on every route: the matrix that entered the RUV step, as it is
    expect_identical(after$scale$name, "as_normalised")
    expect_null(after$assays$genes$d1)
    # D7 by hand: the saved TMM log-CPM of the genes the state keeps, and the factors by direct calls of RUVSeq on the
    # upper-quartile counts (its rows are the counts' samples in order), matched to the log-CPM's samples by name
    log_cpm <- withWorkflowStateScope(owner, function() trxSavedMatrix(owner, run$logcpm$value$log_cpm))
    arm <- RUVSeq::RUVs(EDASeq::betweenLaneNormalization(filtered$counts, which = "upper", round = TRUE), rownames(filtered$counts), 2L,
        RUVSeq::makeGroups(filtered$design$group))
    W <- unname(arm$W)
    dimnames(W) <- list(colnames(filtered$counts), c("W_1", "W_2"))
    groups <- as.character(filtered$design$group)[match(colnames(log_cpm), as.character(filtered$design$Run))]
    d7 <- after$assays$genes$d7
    by_hand <- ruvDiagD7(log_cpm[rownames(log_cpm) %in% rownames(filtered$counts), , drop = FALSE], groups,
        W[colnames(log_cpm), , drop = FALSE], noise_shuffled = d7$noise_shuffled %||% NA_real_)
    expect_identical(d7$status, "ok")
    expect_identical(d7$q, 2L)
    expect_equal(d7$pairs, by_hand$pairs, tolerance = 1e-12)
    # D6: this step's outcomes keep the largest per-factor value of UVR-070 only, so D6 calls UVR-070's own function on
    # the run's factors; its largest value is the recorded one
    d6 <- after$assays$genes$d6
    expect_identical(d6[c("status", "k", "association_source", "first_pass_check")],
        list(status = "ok", k = 2L, association_source = "computed", first_pass_check = FALSE))
    expect_equal(d6$factors$group, ruvFactorGroupAssociations(W[colnames(log_cpm), , drop = FALSE], groups), tolerance = 1e-12)
    expect_equal(max(d6$factors$group), withWorkflowStateScope(owner, function() trxStateRuvs(owner, corrected))$outcomes[["ruv_group_association"]],
        tolerance = 1e-12)
    # the run saved the estimate beside the user's k, so the after stage repeats no shuffle; no list, so no D8
    testthat::local_mocked_bindings(estimateRuvFactorCount = function(...) stop("the estimate was computed again"))
    shuffled <- request("after", "shuffle")
    expect_identical(shuffled$assays$genes$d3$status, "ok")
    expect_identical(shuffled$assays$genes$d8$status, "not_supplied_controls")
    expect_identical(names(readRuvDiagnosticsOfHead(owner)$after), c("cheap", "shuffle"))
})

test_that("I-02 the transcriptomics action after a supplied-controls run computes D8 through the run's own kernel and repeats no count estimate", {
    skip_if_not_installed("sva")
    probe <- kit316TrxOwner()
    filtered <- rownames(trxAssayInputs(withWorkflowStateScope(probe$owner, function() readTrxWorkflowState(probe$owner, "trx_qc_complete")))$counts)
    listed <- filtered[unique(round(seq(1, length(filtered), length.out = 60L)))]
    expect_length(listed, 60L)
    fixture <- kit316TrxOwner(protected = listed)
    owner <- fixture$owner
    start <- getWorkflowStateReference(owner)
    kit316Quiet(runTrxReferenceRuvs(owner, NULL, list(), design_parameters = trxRuvDesignParameters("supplied_controls", 1L, "user",
        ruv_control_ids = listed)))
    corrected <- getWorkflowStateReference(owner)
    expect_false(identical(corrected$entity_id, start$entity_id))
    estimate <- kit316NoEstimate()
    display <- kit316Quiet(runWorkflowOmicsPublicationInProcess(omicsDeclarationBindings()$transcriptomics, owner, "trx_ruv_diagnostics",
        list(stage = "after", part = "shuffle", control_ids = listed, offset = 0), list()))
    expect_null(display$message)
    shuffled <- acceptRuvDiagnosticsProduct(owner, display)
    expect_identical(shuffled$state, corrected$entity_id)
    d8 <- shuffled$assays$genes$d8
    expect_identical(d8$status, "ok", info = paste(d8$reason_code, d8$reason))
    expect_identical(d8[c("usable", "k", "halves")], list(usable = 60L, k = 1L, halves = c(30L, 30L)))
    expect_identical(shuffled$assays$genes$d3$status, "ok")
    expect_identical(estimate$calls, 0L)
})

test_that("T13 after a run of a batch design the transcriptomics action's D7 describes the batch in the model, with the run's factors where it estimated them", {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    binding <- omicsDeclarationBindings()$transcriptomics
    designs <- list(batch_in_model = c(trxRuvDesignParameters("batch_in_model"), list(ruv_batch_column = "batch")),
        groups_all_features_batch = c(trxRuvDesignParameters("groups_all_features_batch", 1L, "user"), list(ruv_batch_column = "batch")))
    for (name in names(designs)) {
        fixture <- kit316TrxOwner(batch = TRUE)
        owner <- fixture$owner
        entered <- withWorkflowStateScope(owner, function() readTrxWorkflowState(owner, "trx_qc_complete"))
        filtered <- trxAssayInputs(entered)
        run <- kit316Quiet(runTrxReferenceRuvs(owner, NULL, list(), design_parameters = designs[[name]]))
        corrected <- getWorkflowStateReference(owner)
        display <- kit316Quiet(runWorkflowOmicsPublicationInProcess(binding, owner, "trx_ruv_diagnostics",
            list(stage = "after", part = "cheap", offset = 0), list()))
        if (!is.null(display$message)) stop(paste(name, display$message))
        after <- acceptRuvDiagnosticsProduct(owner, display)
        expect_identical(after[c("stage", "state")], list(stage = "after", state = corrected$entity_id), info = name)
        k <- if (identical(name, "batch_in_model")) 0L else 1L
        d7 <- after$assays$genes$d7
        # three batches: two columns of the batch beside the groups
        expect_identical(d7[c("status", "q", "batch_in_model", "k")], list(status = "ok", q = k + 2L, batch_in_model = TRUE, k = k), info = name)
        log_cpm <- withWorkflowStateScope(owner, function() trxSavedMatrix(owner, run$logcpm$value$log_cpm))
        design <- as.data.frame(entered@design_matrix)
        rows <- match(colnames(log_cpm), as.character(design[[entered@sample_id]]))
        W <- as.matrix(withWorkflowStateScope(owner, function() trxStateRuvs(owner, corrected))$W)
        terms <- cbind(if (k > 0L) W[colnames(log_cpm), , drop = FALSE], ruvDiagIndicators(as.character(design$batch)[rows]))
        by_hand <- ruvDiagD7(log_cpm[rownames(log_cpm) %in% rownames(filtered$counts), , drop = FALSE],
            as.character(design[[entered@group_id]])[rows], terms, random_reference = FALSE)
        expect_equal(d7$pairs[names(by_hand$pairs)], by_hand$pairs, tolerance = 1e-12, info = name)
        expect_true(all(is.na(d7$pairs$reference)), info = name)
        expect_false(anyNA(d7$pairs$layout), info = name)
        expect_identical(after$assays$genes$d6$status, if (k > 0L) "ok" else "no_terms", info = name)
    }
})

# ---- T9 guard: no decision reads the diagnostics --------------------------------------------------------------------

test_that("T9 guard: the option table, the chosen design and the run's settings are the same with the diagnostics absent, present and extreme", {
    # the shipped gate: every omic shows the panel (KIT-315), lipidomics and metabolomics with their Skip entry offered
    # and `groups_all_features` pre-selected (VAL-643 (3))
    withr::local_options(list(MultiScholaR.ruv_design_panel = NULL))
    planted <- lapply(c(present = 1, extreme = 50), function(strength) list(before = list(cheap =
        buildRuvDiagnosticsProduct("before", "cheap", kit316PanelInputs(strength = strength), control_ids = kit316PanelControls()))))
    typed <- list(ruv_k_rule = "user", ruv_k_user = 1, ruv_k_seed = RUV_FACTOR_COUNT_SEED, ruv_control_list = "",
        ruv_mode = "automatic", ruv_grouping_variable = "group")
    # The entries of the lipidomics and metabolomics panel, each with the mode its run records: the Skip entry, a declared
    # design (the one the tab opens on since VAL-643 (3)), the legacy radio, and the supplied controls a held control list pre-selects (KIT-312).
    entries <- list(skip = list(ruv_design = "none"), declared = list(ruv_design = "groups_all_features"),
        legacy = list(ruv_design = "legacy"), held = list(ruv_design = "supplied_controls"))
    modes <- c(skip = "skip", declared = "groups_all_features", legacy = "automatic", held = "supplied_controls")
    listed <- c("pos_f011", "pos_f012", "neg_f011")
    bindings <- list(lipidomics = lipidomicsDeclarationBinding, metabolomics = metabolomicsDeclarationBinding)
    for (omic in names(bindings)) {
        table <- omicNormRuvRunTable(omic)
        for (entry in names(entries)) {
            info <- paste(omic, entry)
            # the run's own reading of its inputs: the design tab's list comes from the bus (`omicNormRuvInput`)
            input <- omicNormRuvInput(utils::modifyList(typed, entries[[entry]]),
                list(ruv_control_list = if (identical(entry, "held")) listed))
            settings <- function(norm_data) omicNormRunSettings(input, list(color_var = "group", shape_var = "group"), norm_data, list(),
                bindings[[omic]], ruvDesign = omicNormRuvDesignChoice(input, table, omic))
            absent <- settings(list(assay_names = NULL))
            expect_identical(absent$ruv_mode, modes[[entry]], info = info)
            if (identical(entry, "held")) expect_identical(absent$ruv_parameters$ruv_control_ids, listed, info = info)
            for (values in planted) {
                expect_identical(settings(list(assay_names = NULL, ruv_diagnostics = values)), absent, info = info)
            }
        }
        # the pre-selection is the table's and the two flags' alone: `groups_all_features` (VAL-643 (3)), the technical
        # replicates' estimate where the design declares them, and supplied controls while a list is held
        for (technical in c(FALSE, TRUE)) {
            expect_identical(omicNormRuvMarkTable(table, technical = technical)$selected,
                "none", info = paste(omic, technical))
            held <- omicNormRuvMarkTable(table, technical = technical, controls = TRUE)
            expect_identical(held$selected, "supplied_controls", info = paste(omic, technical))
            expect_identical(omicNormRuvAvailabilityKey("features", held)$selected, "supplied_controls", info = paste(omic, technical))
        }
    }
    # the option table's marks, its availability key, the chosen design and the transcriptomics request take no argument
    # that could carry the tab's state, so nothing the diagnostics hold can reach them
    for (decides in list(omicNormRuvMarkTable, omicNormRuvAvailabilityKey, omicNormRuvDesignChoice, trxNormRuvRequest)) {
        expect_false(any(c("normData", "norm_data", "diagnostics") %in% names(formals(decides))))
    }
})

# ---- VAL-666 and VAL-668 (owner, 2026-12-06): D8's last sentence, and D3's caution for transcriptomics and DIA with limpa ----

test_that("VAL-668 D3's count carries the caution for transcriptomics and DIA with limpa only; VAL-666 D8 ends with the observed sentence", {
    expect_identical(RUV_DIAGNOSTICS_D3_NULL_RATE, c(counts_model = 41, unweighted = 12))
    d3 <- list(status = "ok", k = 2L, patterns = data.frame(pattern = 1:2, share = c(0.3, 0.1), shuffled_mean = c(0.09, 0.08),
        reached = c(0L, 3L)), permutations = 200L, rule_threshold = 10L, noise = NA_real_, pairs = NULL, features_used = 500L,
        seed = 20261118L)
    manager <- function(workflow_type, omic) {
        value <- new.env()
        value$workflow_type <- workflow_type
        value$.context <- list(omic_type = omic)
        value
    }
    routes <- list(
        transcriptomics = list(table = omicNormRuvRunTable("transcriptomics"), manager = manager(NULL, "transcriptomics"), rate = "41"),
        limpa = list(table = omicNormRuvRunTable("proteomics", "DIA_LIMPA"), manager = manager("DIA_LIMPA", "proteomics"), rate = "12"),
        classic = list(table = omicNormRuvRunTable("proteomics"), manager = manager("DIA", "proteomics"), rate = NULL),
        lipidomics = list(table = omicNormRuvRunTable("lipidomics"), manager = manager(NULL, "lipidomics"), rate = NULL),
        metabolomics = list(table = omicNormRuvRunTable("metabolomics"), manager = manager(NULL, "metabolomics"), rate = NULL))
    for (name in names(routes)) {
        route <- routes[[name]]
        texts <- route$table$texts
        label <- ruvDiagnosticsRouteLabel(route$manager)
        plain <- ruvDiagnosticSentences("d3", d3, texts, list(stage = "after"))
        shown <- ruvDiagnosticSentences("d3", d3, texts, list(stage = "after", route = label))
        expect_false(any(grepl("upper bound", plain, fixed = TRUE)), info = name)
        if (is.null(route$rate)) {
            expect_null(label, info = name)
            expect_identical(shown, plain, info = name)
        } else {
            # KIT-400 (item 14): the string has no slot and shows no simulated rate; the route still decides whether the
            # caution is shown.
            caution <- texts[["diag_d3_count_caution"]]
            expect_identical(caution, paste("In simulated data with no hidden pattern, this count found a pattern more often than",
                "expected by chance, so read it as an upper bound."), info = name)
            expect_false(grepl(route$rate, caution, fixed = TRUE), info = name)
            # directly after the count sentence, and nothing else changes
            expect_identical(shown, append(plain, caution, after = 1L), info = name)
        }
        # the batch variant of D3 carries no caution on any route
        expect_false(any(grepl("upper bound", ruvDiagnosticSentences("d3_batch", d3, texts, list(stage = "after", route = label)),
            fixed = TRUE)), info = name)
        # D8: the sentence shown last is the observed one (VAL-666)
        d8 <- list(status = "ok", usable = 60L, k = 1L, before = list(below = 12L, share = 0.2, level = list(status = "none")),
            after = list(below = 18L, share = 0.3))
        last <- utils::tail(ruvDiagnosticSentences("d8", d8, texts, list(route = label)), 1L)
        expect_identical(last, texts[["diag_d8_removal"]], info = name)
        expect_match(last, "^If some of these [a-z ]+ change with your groups, the share after the removal can be higher than before\\.$",
            info = name)
        expect_false(any(grepl("take that difference out", unlist(texts), fixed = TRUE)), info = name)
    }
})
