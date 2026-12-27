# VAL-1252: one rule for finding internal standards, in the integration input too. The pattern is searched in the
# annotation column, or in the ID column when there is no annotation column; standards ticked by hand stay marked.

g116bMarks <- function(object, binding, manager = NULL, lineage = list()) {
    standards <- omicsIntegrationInputStandards(binding, manager, lineage, object)
    tables <- methods::slot(object, binding$data_slot)
    id <- methods::slot(object, binding$id_slot)
    list(rule = standards$rule, ids = lapply(stats::setNames(names(tables), names(tables)), function(assay) {
        table <- as.data.frame(tables[[assay]], check.names = FALSE)
        ids <- as.character(table[[id]])
        ids[standards$mark(assay, table, ids)]
    }))
}

for (omic in c("lipidomics", "metabolomics")) local({
    omic <- omic
    lipid <- identical(omic, "lipidomics")
    prefix <- if (lipid) "lipid" else "metab"
    annotation <- if (lipid) "LipidClass" else "Ontology"
    id <- if (lipid) "LipidName" else "Metabolite"
    object <- function() if (lipid) lipidDeclarationsObject() else metabDeclarationsObject()

    test_that(sprintf("VAL-1252: %s, an ID match whose annotation does not match is not a standard (fails before)", omic), {
        binding <- omicsDeclarationBindings()[[omic]]
        # The fixture: four IDs begin with IS_ in each assay; their annotation says ISTD.
        seen <- g116bMarks(object(), binding)
        counts <- lengths(seen$ids)
        cat(sprintf("VAL-1252 %s marked per assay, before 4 4, now %s\n", omic, paste(counts, collapse = " ")))
        expect_identical(unname(counts), c(0L, 0L))
        expect_identical(as.character(seen$rule$columns), annotation)
    })

    test_that(sprintf("VAL-1252: %s, standards that the annotation names, or without an annotation column, do not change", omic), {
        binding <- omicsDeclarationBindings()[[omic]]
        named <- object()
        tables <- methods::slot(named, binding$data_slot)
        for (assay in names(tables)) {
            standard <- startsWith(tables[[assay]][[id]], "IS_")
            tables[[assay]][[annotation]][standard] <- "IS_class"
        }
        methods::slot(named, binding$data_slot) <- tables
        expect_identical(unname(lengths(g116bMarks(named, binding)$ids)), c(4L, 4L))

        unnamed <- object()
        unnamed@annotation_id_column <- NA_character_
        seen <- g116bMarks(unnamed, binding)
        expect_identical(unname(lengths(seen$ids)), c(4L, 4L))
        expect_identical(as.character(seen$rule$columns), id)
    })

    test_that(sprintf("VAL-1252: %s, standards ticked by hand stay marked", omic), {
        binding <- omicsDeclarationBindings()[[omic]]
        chosen <- methods::slot(object(), binding$data_slot)[[1L]][[id]][[2L]]
        assay <- names(methods::slot(object(), binding$data_slot))[[1L]]
        step <- paste0(prefix, "_itsd_norm")
        manager <- list(.context = list(snapshot = list(step_provenance = stats::setNames(list(list(values = list(
            itsd_feature_ids = stats::setNames(list(chosen), assay)))), step))))
        seen <- g116bMarks(object(), binding, manager, stats::setNames(list(list()), step))
        expect_identical(seen$ids[[assay]], chosen)
        expect_true(seen$rule$selected_by_hand)
    })

    test_that(sprintf("VAL-1252: %s, one row ticked where the pattern matches every row: only the ticked row (fails before)", omic), {
        binding <- omicsDeclarationBindings()[[omic]]
        matching <- object()
        tables <- methods::slot(matching, binding$data_slot)
        for (assay in names(tables)) tables[[assay]][[annotation]] <- "IS_class"
        methods::slot(matching, binding$data_slot) <- tables
        assay <- names(tables)[[1L]]
        chosen <- tables[[assay]][[id]][[2L]]
        step <- paste0(prefix, "_itsd_norm")
        given <- function(value) list(.context = list(snapshot = list(step_provenance = stats::setNames(
            list(list(values = list(itsd_feature_ids = value))), step))))
        seen <- g116bMarks(matching, binding, given(stats::setNames(list(chosen), assay)), stats::setNames(list(list()), step))
        # As the run: with a hand selection no assay falls back to the pattern.
        expect_identical(unname(lengths(seen$ids)), c(1L, rep(0L, length(tables) - 1L)))
        # A selection too large for the record: the run removed it, and no other row is marked.
        seen <- g116bMarks(matching, binding, given(list(omitted = "character", bytes = 1e6)), stats::setNames(list(list()), step))
        expect_identical(sum(lengths(seen$ids)), 0L)
        expect_true(seen$rule$selected_by_hand)
        # Its size is unknown, not zero.
        expect_identical(seen$rule$selected_count, NA_integer_)
        # Without a selection the pattern decides.
        expect_identical(sum(lengths(g116bMarks(matching, binding)$ids)), sum(vapply(tables, nrow, integer(1))))
    })
})
