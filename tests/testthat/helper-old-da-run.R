# A proteomics run as made before 29 Dec 2026 from a design without saved comparisons: the offered pairs are tested and,
# when they are every pair, the results are marked `comparisons_generated`. New runs refuse; records of these remain.
localOldNoComparisonRun <- function(offered, generated = TRUE, env = parent.frame()) {
    testthat::local_mocked_bindings(protDaRunComparisons = function(contrasts) {
        if (NROW(contrasts)) return(list(contrasts = contrasts, generated = FALSE))
        list(contrasts = data.frame(contrasts = offered), generated = generated)
    }, .package = "MultiScholaR", .env = env)
}
