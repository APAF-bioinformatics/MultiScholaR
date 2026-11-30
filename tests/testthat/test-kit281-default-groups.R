# KIT-281 Part C (VAL-378 Calibrated; VAL-354 (2), VAL-365 Q5, Q7): the proteomics Protein Intensity Filter tab starts
# 'Min Groups Required' at 1 (it was 2), with its help. The exported updateMissingValueParameters() keeps 2 and the shipped
# configuration read by a script (cutoffs 60 / 60) is unchanged. The help text is a draft for the owner's wording pass
# (VAL-41); the test asserts it as a draft. Synthetic, no data.

k281Html <- function() as.character(mod_prot_qc_protein_intensity_ui("k281"))

k281PoolSentence <- paste("A group named like \"pool\" (pooled quality control) counts as a group here, so a protein",
    "measured only in pooled samples is kept but never tested in a biological comparison; lipidomics and metabolomics do",
    "not count pool groups.")

test_that("K281-1: the tab's 'Min Groups Required' starts at 1 and 'Min Replicates per Group' stays 2", {
    html <- k281Html()
    expect_true(grepl("id=\"k281-min_groups\"[^>]*value=\"1\"", html))
    expect_true(grepl("id=\"k281-min_reps_per_group\"[^>]*value=\"2\"", html))
})

test_that("K281-2: the tab's help states the default 1, the kept-and-not-tested case and the pool-group rule", {
    html <- k281Html()
    expect_true(grepl("Minimum groups that must meet the replicate threshold (default: 1).", html, fixed = TRUE))
    expect_true(grepl("a protein measured in one group and missing from most or all samples of another is kept",
        html, fixed = TRUE))
    expect_true(grepl("otherwise listed as not tested", html, fixed = TRUE))
    expect_true(grepl(k281PoolSentence, gsub("&quot;", "\"", html, fixed = TRUE), fixed = TRUE))
})

test_that("K281-3: the exported default stays 2 and the shipped configuration keeps its cutoffs 60 / 60 (guards)", {
    expect_identical(formals(updateMissingValueParameters)$min_groups, 2)
    lines <- readLines(system.file("config", "config.ini", package = "MultiScholaR"), warn = FALSE)
    start <- which(lines == "[removeRowsWithMissingValuesPercent]")
    expect_length(start, 1L)
    section <- lines[(start + 1L):length(lines)]
    section <- section[seq_len(min(which(grepl("^\\[", section)), length(section) + 1L) - 1L)]
    expect_true("groupwise_percentage_cutoff=60" %in% section)
    expect_true("max_groups_percentage_cutoff=60" %in% section)
})
