# S-5, one rule everywhere: the internal-standard split of duplicate resolution searches the annotation column, or the
# identifier column when the table has no annotation column.

s5bResolve <- function(omic, annotation_column, table) {
    fields <- list(design_matrix = data.frame(Run = c("S1", "S2")), sample_id = "Run",
        annotation_id_column = annotation_column, internal_standard_regex = "^ISTD")
    object <- if (omic == "lipid") {
        do.call(methods::new, c(list("LipidomicsAssayData", lipid_data = list(A = table), lipid_id_column = "id"), fields))
    } else {
        do.call(methods::new, c(list("MetaboliteAssayData", metabolite_data = list(A = table),
            metabolite_id_column = "id"), fields))
    }
    resolved <- suppressWarnings(suppressMessages(resolveDuplicateFeatures(object)))
    result <- methods::slot(resolved, paste0(if (omic == "lipid") "lipid" else "metabolite", "_data"))$A
    result[order(result$id), c("id", "S1", "S2")]
}

s5bTable <- function(omic) {
    table <- tibble::tibble(id = c("ISTD_1", "ISTD_1", "X", "X"), name = c("Mix", "Mix", "a", "b"),
        S1 = c(10, 30, 5, 50), S2 = c(20, 40, 15, 60))
    names(table)[2] <- if (omic == "lipid") "lipid" else "metabolite"
    table
}

test_that("without an annotation column the split finds the standards by their identifier", {
    for (omic in c("lipid", "metab")) {
        for (none in list(NA_character_, "")) {
            resolved <- s5bResolve(omic, none, s5bTable(omic))
            expect_identical(resolved$id, c("ISTD_1_1", "ISTD_1_2", "X"), info = omic)
            expect_identical(resolved$S1, c(30, 10, 50), info = omic)
        }
    }
})

test_that("with an annotation column only that column is searched", {
    for (omic in c("lipid", "metab")) {
        table <- s5bTable(omic)
        table$annotation <- c("a1", "a2", "a3", "a4")
        expect_identical(s5bResolve(omic, "annotation", table)$id, c("ISTD_1", "X"), info = omic)
    }
})

test_that("where the identifier is searched, a standard keeps it and the pattern still finds it (fails before)", {
    for (omic in c("lipid", "metab")) {
        table <- s5bTable(omic)
        table$id <- c("ISTD_1", "ISTD_2", "X", "X")
        resolved <- s5bResolve(omic, NA_character_, table)
        expect_identical(resolved$id, c("ISTD_1", "ISTD_2", "X"), info = omic)
        expect_identical(sum(grepl("^ISTD", resolved$id)), 2L, info = omic)
    }
})

test_that("numbering skips an ID in use (fails before)", {
    for (omic in c("lipid", "metab")) {
        table <- s5bTable(omic)[c(1, 2, 3), ]
        table$id <- c("ISTD_1", "ISTD_1", "ISTD_1_1")
        ids <- s5bResolve(omic, NA_character_, table)$id
        expect_identical(sort(ids), c("ISTD_1_1", "ISTD_1_2", "ISTD_1_3"), info = omic)
        # An ordinary feature holds the number.
        table <- s5bTable(omic)[c(1, 2, 3), ]
        table$id <- c("x", "y", "Mix_1")
        table$annotation <- c("ISTD", "ISTD", "other")
        ids <- s5bResolve(omic, "annotation", table)$id
        expect_identical(sort(ids), c("Mix_1", "Mix_2", "Mix_3"), info = omic)
    }
})

test_that("a numbered ID the pattern no longer matches is named in a warning (fails before)", {
    for (omic in c("lipid", "metab")) {
        table <- s5bTable(omic)
        table$id <- c("X_d3", "X_d3", "Y", "Y")
        fields <- list(design_matrix = data.frame(Run = c("S1", "S2")), sample_id = "Run",
            annotation_id_column = NA_character_, internal_standard_regex = "_d[0-9]+$")
        object <- if (omic == "lipid") {
            do.call(methods::new, c(list("LipidomicsAssayData", lipid_data = list(A = table), lipid_id_column = "id"), fields))
        } else {
            do.call(methods::new, c(list("MetaboliteAssayData", metabolite_data = list(A = table),
                metabolite_id_column = "id"), fields))
        }
        seen <- testthat::capture_warnings(suppressMessages(resolveDuplicateFeatures(object)))
        expect_true(any(grepl("no longer match.*X_d3_1, X_d3_2", seen)), info = paste(omic, paste(seen, collapse = " | ")))
    }
})
