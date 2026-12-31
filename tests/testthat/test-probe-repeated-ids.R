# Probe, never merged: what a repeated protein ID does at import and design save. LOOK lines carry the answers.
library(testthat)

say <- function(label, expr) {
    out <- tryCatch(force(expr), error = function(e) paste0("ERROR [", class(e)[[1L]], "] ", conditionMessage(e)))
    message("LOOK ", label, " | ", paste(out, collapse = " "))
}

# The design-save step on a reader's result: the pivot and log2 it does before anything is stored.
saveStep <- function(read, type) {
    runs <- unique(read$data$Run)
    bus <- new.env()
    bus$design_matrix <- data.frame(Run = runs, group = rep(c("A", "B"), each = length(runs) / 2),
        replicates = rep(seq_len(length(runs) / 2), 2))
    bus$data_cln <- as.data.frame(read$data)
    bus$column_mapping <- read$column_mapping
    bus$config_list <- list()
    keys <- paste(bus$data_cln[[read$column_mapping$protein_col]], bus$data_cln$Run)
    message("LOOK   rows ", nrow(bus$data_cln), ", repeated (ID, run) rows ", sum(duplicated(keys)))
    buildProtDesignStateCheckpoint(bus, type, "Save Design")
    "saved"
}

write_tsv <- function(x) {
    path <- tempfile(fileext = ".txt")
    utils::write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "")
    path
}

variants <- function(table, id, values) {
    again <- table[2L, , drop = FALSE]
    other <- again
    other[values] <- other[values] * 1.3
    blank <- table
    blank[[id]][2:3] <- ""
    list(none = table, identical_row_twice = rbind(table, again), same_id_other_values = rbind(table, other),
        two_blank_ids = blank)
}

test_that("label-free and TMT readers, then design save", {
    n <- 6L
    set.seed(1L)
    make <- function(columns) as.data.frame(matrix(round(stats::runif(n * length(columns), 1e4, 1e6)), n,
        dimnames = list(NULL, columns)), check.names = FALSE)

    mq <- paste("LFQ intensity", c("s1", "s2", "s3", "s4"))
    table <- cbind(data.frame("Majority protein IDs" = sprintf("P%05d", 1:n), check.names = FALSE), make(mq))
    for (v in names(forms <- variants(table, "Majority protein IDs", mq))) {
        say(paste("maxquant", v), saveStep(importMaxQuantData(write_tsv(forms[[v]])), "LFQ"))
    }

    fp <- paste(c("s1", "s2", "s3", "s4"), "Intensity")
    table <- cbind(data.frame(Protein = sprintf("sp|P%05d|X", 1:n), "Protein ID" = sprintf("P%05d", 1:n),
        check.names = FALSE), make(fp))
    for (v in names(forms <- variants(table, "Protein ID", fp))) {
        say(paste("fragpipe", v), saveStep(importFragPipeData(write_tsv(forms[[v]])), "LFQ"))
    }

    long <- expand.grid(PG.ProteinGroups = sprintf("P%05d", 1:n), R.FileName = c("s1", "s2", "s3", "s4"),
        stringsAsFactors = FALSE)
    long$PG.Quantity <- round(stats::runif(nrow(long), 1e4, 1e6))
    long$PG.Qvalue <- 0.001
    again <- long[2L, ]
    say("spectronaut identical_row_twice", saveStep(importSpectronautData(write_tsv(rbind(long, again))), "LFQ"))
    again$PG.Quantity <- again$PG.Quantity + 1
    say("spectronaut same_id_other_values", saveStep(importSpectronautData(write_tsv(rbind(long, again))), "LFQ"))

    pd <- paste0("Abundance: F1: ", c("126", "127N", "127C", "128N"), ", Sample")
    table <- cbind(data.frame(Accession = sprintf("P%05d", 1:n)), make(pd))
    for (v in names(forms <- variants(table, "Accession", pd))) {
        say(paste("pd_tmt", v), saveStep(importProteomeDiscovererTMTData(write_tsv(forms[[v]])), "TMT"))
    }
})

test_that("lipid, metabolite and RNA design payloads with a repeated feature ID", {
    runs <- c("s1", "s2", "s3", "s4")
    assay <- data.frame(id = c("f1", "f2", "f2", "f3"), s1 = 1:4, s2 = 2:5, s3 = 3:6, s4 = 4:7)
    design <- data.frame(Run = runs, group = c("A", "A", "B", "B"), replicates = c(1, 2, 1, 2))
    say("wide omics design payload", {
        payload <- buildOmicsDesignSavePayload(design, character(0), list(assay = assay), list(id = "id"), NULL, list(),
            "~ 0 + group", "id")
        paste("rows kept", nrow(payload$data_cln$assay), "of", nrow(assay))
    })
})
