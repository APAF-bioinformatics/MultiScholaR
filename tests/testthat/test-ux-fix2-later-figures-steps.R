# UX audit G4-17: the proteomics progress figures name the steps as the pages do. Only the drawn labels change; the
# stored step names and the plotted data keep them.

test_that("the proteomics progress figures name each step as its tab does and keep the stored names", {
    peptides <- function(n) {
        data.frame(Protein.Ids = rep(paste0("P", seq_len(n)), each = 4L), Run = rep(paste0("S", 1:4), n),
            Stripped.Sequence = rep(paste0("PEP", seq_len(n)), each = 4L), Precursor.Id = rep(paste0("PR", seq_len(n)), each = 4L))
    }
    owner <- new.env()
    # The stored names a project saved by an earlier build holds, and one the labels do not know.
    steps <- c("2_qval_filtered", "5_intensity_filtered", "10_protein_accession_cleaned", "my_own_step")
    for (i in seq_along(steps)) {
        invisible(utils::capture.output(suppressMessages(
            plots <- updateProteinFiltering(peptides(30L - i), steps[[i]], progress_owner = owner))))
    }
    named <- c("Q-Value Filter", "Intensity Filter", "Accession Cleanup", "my_own_step")
    expect_identical(owner$filtering_progress@steps, steps)
    for (name in c("proteins_total", "peptides_total", "peptides_per_protein")) {
        built <- ggplot2::ggplot_build(plots[[name]])
        axis <- built$layout$panel_params[[1L]]$x
        expect_identical(unname(axis$get_labels()), named, info = name)
        expect_identical(as.vector(axis$get_breaks()), steps, info = name)
    }
    for (name in c("proteins_per_run", "peptides_per_run")) {
        legend <- ggplot2::ggplot_build(plots[[name]])$plot$scales$get_scales("colour")
        expect_identical(unname(legend$get_labels()), named, info = name)
        expect_identical(as.vector(legend$get_breaks()), steps, info = name)
    }
})
