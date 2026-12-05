# KIT-303 K303I-07 (VAL-508): the exported script entry points take the factors RUV-III-C removed from the test's degrees of freedom,
# as the app's legacy route does: `daAnalysisWrapperFunction` (proteomics) and the lipidomics and metabolomics S4
# `differentialAbundanceAnalysisHelper` methods. They read the fixed key `args$ruv_correction_applied`; without it nothing changes.

kit303eMessages <- function(expr) {
    messages <- character()
    value <- NULL
    withCallingHandlers(utils::capture.output(value <- suppressWarnings(expr)), message = function(m) {
        messages <<- c(messages, conditionMessage(m))
        invokeRestart("muffleMessage")
    })
    list(value = value, messages = messages)
}

kit303eMatrix <- function(rows = 80L, seed = 303201L) {
    set.seed(seed)
    group <- rep(c("A", "B"), each = 6L)
    y <- matrix(stats::rnorm(rows * 12L, 20, 2), rows, dimnames = list(sprintf("m%03d", seq_len(rows)), sprintf("S%02d", 1:12)))
    y[1:10, 7:12] <- y[1:10, 7:12] + 1.5
    list(y = y, design = data.frame(Sample_ID = colnames(y), group = group, stringsAsFactors = FALSE))
}

kit303eOmicObject <- function(class, record) {
    fixture <- kit303eMatrix()
    table <- tibble::as_tibble(data.frame(Name = rownames(fixture$y), fixture$y, check.names = FALSE, stringsAsFactors = FALSE))
    args <- if (is.null(record)) list() else list(ruv_correction_applied = record)
    if (identical(class, "LipidomicsAssayData")) {
        methods::new(class, lipid_data = list(a = table), lipid_id_column = "Name", annotation_id_column = "Name",
            design_matrix = fixture$design, sample_id = "Sample_ID", group_id = "group", args = args)
    } else {
        methods::new(class, metabolite_data = list(a = table), metabolite_id_column = "Name", annotation_id_column = "Name",
            design_matrix = fixture$design, sample_id = "Sample_ID", group_id = "group", args = args)
    }
}

kit303eHelper <- function(object) {
    differentialAbundanceAnalysisHelper(object, contrasts_tbl = data.frame(contrasts = "groupB-groupA", stringsAsFactors = FALSE),
        formula_string = "~ 0 + group", group_id = "group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = FALSE,
        eBayes_robust = FALSE, args_group_pattern = "(\\d+)")
}

kit303aFixtureForEntry <- function() {
    set.seed(303202L)
    proteins <- 120L
    groups <- rep(c("control", "treated"), each = 6L)
    x <- matrix(stats::rnorm(proteins * 12L, 22, 1.5), proteins, dimnames = list(sprintf("PG_%05d", seq_len(proteins)), sprintf("run_%03d", 1:12)))
    x[1:20, 7:12] <- x[1:20, 7:12] + 1
    list(x = x, design = data.frame(Run = colnames(x), group = groups, replicates = 1:12, tech_rep_group = paste0("u", 1:12), stringsAsFactors = FALSE))
}

kit303eProtObject <- function(fixture, record) {
    x <- fixture$x
    quant <- as.data.frame(c(list(Protein.Group = rownames(x)), as.data.frame(x)), check.names = FALSE, stringsAsFactors = FALSE)
    args <- c(list(globalParameters = list(workflow_type = "LFQ")), if (!is.null(record)) list(ruv_correction_applied = record))
    methods::new("ProteinQuantitativeData", protein_quant_table = quant, protein_id_column = "Protein.Group",
        protein_id_table = data.frame(Protein.Group = rownames(x), stringsAsFactors = FALSE), design_matrix = fixture$design,
        sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group", args = args)
}

for (class in c("LipidomicsAssayData", "MetaboliteAssayData")) {
    local({
        class <- class
        test_that(sprintf("KIT-303 K303I-07: the %s S4 entry point adjusts by the recorded k, and not without a record", class), {
            record <- list(k = list(a = 2L), grouping = "group", replicate_structure = NA_character_)
            adjusted <- kit303eMessages(kit303eHelper(kit303eOmicObject(class, record)))
            expect_true(any(grepl("allows for the 2 unwanted factors removed from each feature", adjusted$messages)))
            plain <- kit303eMessages(kit303eHelper(kit303eOmicObject(class, NULL)))
            expect_false(any(grepl("allows for the", plain$messages)))
            fixture <- kit303eMatrix()
            dm <- fixture$design
            rownames(dm) <- dm$Sample_ID
            direct <- function(k) {
                v <- kit303eMessages(runTestsContrasts(fixture$y, contrast_strings = "groupB-groupA", design_matrix = dm,
                    formula_string = "~ 0 + group", treat_lfc_cutoff = 0, eBayes_trend = FALSE, eBayes_robust = FALSE, ruv_removed_k = k))$value
                stats::setNames(v$results[[1L]]$raw_pvalue, rownames(v$results[[1L]]))
            }
            tbl <- adjusted$value@contrasts_results_table[[1L]]
            p_app <- tbl$raw_pvalue[match(rownames(fixture$y), tbl[[1L]])]
            expect_equal(p_app, unname(direct(2L)[rownames(fixture$y)]), tolerance = 1e-10)
            expect_false(isTRUE(all.equal(p_app, unname(direct(0L)[rownames(fixture$y)]), tolerance = 1e-6)))
            # a formula term outside the replicate sets is refused through the entry point as well
            expect_error(kit303eMessages(differentialAbundanceAnalysisHelper(kit303eOmicObject(class, record),
                contrasts_tbl = data.frame(contrasts = "groupB-groupA", stringsAsFactors = FALSE), formula_string = "~ 0 + group + Sample_ID",
                group_id = "group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = FALSE, eBayes_robust = FALSE,
                args_group_pattern = "(\\d+)")), class = "ruv_legacy_formula_outside_replicate_sets")
        })
    })
}

test_that("KIT-303 K303I-07: daAnalysisWrapperFunction adjusts by the recorded k, and not without a record", {
    fixture <- kit303aFixtureForEntry()
    corrected <- kit303eProtObject(fixture, list(k = 2L, grouping = "group", replicate_structure = "group"))
    call <- function(object) kit303eMessages(daAnalysisWrapperFunction(object,
        contrasts_tbl = data.frame(contrasts = "treated_vs_control=grouptreated-groupcontrol", stringsAsFactors = FALSE),
        formula_string = "~ 0 + group", group_id = "group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE,
        eBayes_robust = TRUE, args_group_pattern = "(\\d+)", args_row_id = "Protein.Group", qvalue_column = "fdr_qvalue",
        raw_pvalue_column = "raw_pvalue"))
    expect_true(any(grepl("allows for the 2 unwanted factors removed from each feature", call(corrected)$messages)))
    expect_false(any(grepl("allows for the", call(kit303eProtObject(fixture, NULL))$messages)))
})
