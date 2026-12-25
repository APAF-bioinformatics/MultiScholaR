# G1-16 and G3-29, owner decision S-5: internal standards are searched in the annotation column, or in the identifier
# column when there is none, the same in the run, the ITSD selection table and the Internal Standards tab; the page, the
# record and the saved parameters say how many were found per assay; with method None and none found the app asks.
# Fixture F172 (helper-kit172.R): 5 standards IS_1..IS_5 by identifier; annotation "ISTD"/"PC".

library(testthat)

guxClasses <- c("lipid", "metab")
guxObject <- function(class, annotation = TRUE, pattern = "^IS_") {
    object <- kit172Object(kit172Values(172001L)$values, class)
    if (!annotation) object@annotation_id_column <- NA_character_
    object@internal_standard_regex <- pattern
    object
}
guxItsd <- function(object) {
    suppressMessages(suppressWarnings(normaliseUntransformedData(theObject = object, method = "ITSD",
        itsd_aggregation = "median")))
}
guxAssay <- function(object, class) methods::slot(object, if (class == "lipid") "lipid_data" else "metabolite_data")[[1L]]
guxHash <- function(table) digest::digest(as.data.frame(table), algo = "sha256")

for (class in guxClasses) {
    test_that(paste("S-5 numbers:", class, "annotation column present is unchanged; without one the standards are used"), {
        for (case in list(list(name = "annotation_matches", object = guxObject(class, pattern = "^ISTD$")),
            list(name = "annotation_no_match", object = guxObject(class)),
            list(name = "no_annotation_column", object = guxObject(class, annotation = FALSE)))) {
            out <- guxAssay(guxItsd(case$object), class)
            cat(sprintf("S5HASH %s %s rows=%d F001_A_1=%.6f hash=%s\n", class, case$name, nrow(out), out$A_1[[1L]], guxHash(out)))
        }
        expect_identical(nrow(guxAssay(guxItsd(guxObject(class, annotation = FALSE)), class)), 515L)
    })

    test_that(paste("S-5:", class, "the run, the selection table and the tab take the same features"), {
        for (annotation in c(TRUE, FALSE)) {
            pattern <- if (annotation) "^ISTD$" else "^IS_"
            object <- guxObject(class, annotation = annotation, pattern = pattern)
            fx <- kit172Quiet(kit172Owner(file.path(withr::local_tempdir(), "project"), object, class))
            withr::defer(try(closeDIAStateAdapter(fx$owner), silent = TRUE))
            binding <- kit172Binding(class)
            config <- omicGuiConfig(if (class == "lipid") "lipidomics" else "metabolomics")
            used <- guxItsd(object)@args$ITSDNormalization$itsd_features_per_assay[[1L]]
            expect_identical(sort(used), sprintf("IS_%d", 1:5), info = paste("run", annotation))
            nd <- omicNormReactiveState()
            shiny::isolate(nd$assay_names <- "LCMS_Pos")
            shiny::testServer(function(input, output, session) {
                shiny::observe(omicNormItsdTables(output, fx$workflow, nd, config))
            }, {
                session$flushReact()
                expect_identical(sort(nd$itsd_candidate_ids$LCMS_Pos[nd$itsd_candidate_ids$LCMS_Pos %in% used]), sort(used))
                expect_false(is.null(output$itsd_table_lcms_pos))
            })
            found <- kit172Quiet(analyzeWorkflowOmicsItsd(binding, fx$owner, NULL, config$qc$itsd))
            # The tab gives one CV per standard, also when the standards share an annotation.
            id <- methods::slot(object, if (class == "lipid") "lipid_id_column" else "metabolite_id_column")
            names_shown <- if (annotation) sprintf("ISTD (%s IS_%d)", id, 1:5) else sprintf("IS_%d", 1:5)
            expect_identical(sort(found$metrics$is_id), names_shown, info = paste("tab", annotation))
            expect_match(found$result_text, "Total IS detected: 5", fixed = TRUE, info = paste("tab", annotation))
            expect_identical(unname(omicsItsdCountBeforeRun(binding, fx$owner, NULL, NULL)), 5L)
        }
    })

    test_that(paste("G3-29:", class, "none found is said in words, names the column, and is a condition of its own"), {
        fx <- kit172Quiet(kit172Owner(file.path(withr::local_tempdir(), "project"), guxObject(class), class))
        withr::defer(try(closeDIAStateAdapter(fx$owner), silent = TRUE))
        config <- omicGuiConfig(if (class == "lipid") "lipidomics" else "metabolomics")
        column <- if (class == "lipid") "LipidClass" else "Ontology"
        expect_error(kit172Quiet(analyzeWorkflowOmicsItsd(kit172Binding(class), fx$owner, NULL, config$qc$itsd)),
            regexp = paste0("No internal standards were found in LCMS_Pos. Searched the column ", column, " for \\^IS_"),
            class = "omics_itsd_none_found")
        expect_identical(unname(omicsItsdCountBeforeRun(kit172Binding(class), fx$owner, NULL, NULL)), 0L)
        nd <- omicNormReactiveState()
        ask <- function(method) shiny::isolate(omicNormItsdQuestion(list(apply_itsd = TRUE, norm_method = method),
            fx$workflow, nd, config))
        expect_match(ask("none"), "LCMS_Pos has no internal standard, so with None its samples are not made comparable.",
            fixed = TRUE)
        expect_null(ask("cyclicloess"))
    })

    test_that(paste("G1-16:", class, "the page, the record and the saved parameters say how many were found"), {
        text <- function(applied) omicsItsdUsedPerAssayText(list(LCMS_Pos = applied), list(LCMS_Pos = if (applied) 3L else 0L))
        expect_identical(text(FALSE), "LCMS_Pos 0 (internal-standard normalisation was not applied)")
        expect_identical(text(TRUE), "LCMS_Pos 3")
        journey <- kit172Journey(file.path(withr::local_tempdir(), "project"), guxObject(class), class, filter = FALSE, da = FALSE)
        withr::defer(try(closeDIAStateAdapter(journey$owner), silent = TRUE))
        expect_identical(omicsItsdPageLines(journey$itsd$value$itsd, "none")[[1L]],
            "LCMS_Pos: 0 internal standards used. Internal-standard normalisation was not applied to this assay.")
        record <- buildWorkflowAnalysisRecord(journey$owner)
        step <- Filter(function(s) grepl("_itsd_normalisation$", s$operation), record$steps)[[1L]]
        expect_identical(step$outcomes$itsd_counts_per_assay$LCMS_Pos, 0L)
        expect_false(step$outcomes$itsd_applied)
        object <- journey$owner$getState(journey$owner$current_state)
        params <- if (class == "lipid") extractLipidS4Params(object) else extractMetabS4Params(object)
        expect_identical(params$itsd_normalization$used_per_assay, "LCMS_Pos 0 (internal-standard normalisation was not applied)")
    })
}

test_that("the page names the standards of the last run per assay, and says when there was only one", {
    rows <- function(ids) list(annotation = rep("ISTD", length(ids)), identifier = ids)
    itsd <- list(applied_per_assay = list(A = TRUE, B = TRUE), counts_per_assay = list(A = 2L, B = 1L),
        rows_used = list(A = rows(c("IS_1", "IS_2")), B = rows("IS_3")), id_column = "ID")
    lines <- omicsItsdPageLines(itsd, "none")
    words <- omicsItsdRowWords(itsd$rows_used$A, "ID")
    expect_identical(lines[[1L]], paste0("A: 2 internal standards used, then removed from the data: ",
        paste(words, collapse = "; "), "."))
    expect_identical(lines[[2L]], paste0("B: every sample was scaled to a single internal standard, ",
        omicsItsdRowWords(itsd$rows_used$B, "ID"), ", which was then removed from the data."))
})
