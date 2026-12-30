# The counts figure of the proteomics Quality control page (ux-layout-qc-counts-fit-1231): numbers, titles and legend
# fit with the long DIA history, and the plotted values are the ones counted.

countsFitFigure <- function(steps, peptide_steps = steps) {
  labels <- c("2_qval_filtered", "4_precursor_rollup", "5_intensity_filtered", "3_protein_peptide_filtered",
    "6_sample_filtered", "7_replicate_filtered", "8_imputed", "9_protein_s4_created", "10_protein_accession_cleaned",
    "11_protein_intensity_filtered", "12_duplicates_removed", "13_protein_replicate_filtered")[seq_len(steps)]
  runs <- paste0("run_", 1:4)
  proteins <- paste0("P", seq_len(12345))
  data <- structure(list(is_protein_quant = FALSE, proteins = 12345L, total_peptides = 123456L,
    proteins_per_run = data.frame(Run = runs, n_proteins = c(12001, 12100, 12200, 12345)),
    peptides_per_protein = data.frame(Protein.Ids = proteins, n_peptides = rep_len(1:5, length(proteins))),
    peptides_per_run = data.frame(Run = runs, n_peptides = c(120001, 121000, 122000, 123456))),
    class = "DIAFilteringSummary")
  owner <- new.env()
  grid <- NULL
  for (label in labels) {
    data$is_protein_quant <- match(label, labels) > peptide_steps
    invisible(utils::capture.output(grid <- suppressMessages(updateProteinFiltering(data, label,
      return_grid = TRUE, progress_owner = owner))))
  }
  list(grid = grid, progress = owner$filtering_progress)
}

# The text of every grob whose name matches, and whether each text fits the width of its own chart.
countsFitTexts <- function(grid, name) {
  found <- list()
  walk <- function(grob) {
    if (inherits(grob, "gtable")) {
      for (i in seq_along(grob$grobs)) {
        cell <- grob$grobs[[i]]
        if (grob$layout$name[[i]] == name && inherits(cell, "titleGrob")) found[[length(found) + 1L]] <<- cell
        walk(cell)
      }
    }
  }
  walk(grid)
  found
}

test_that("a short history keeps the three bar charts side by side", {
  withr::local_pdf(NULL)
  figure <- countsFitFigure(3)
  expect_false(attr(figure$grid, "tall"))
  expect_equal(dim(figure$grid), c(3L, 1L))
  expect_length(figure$grid$grobs[[1]]$grobs, 3L)
})

test_that("a long history is stacked, with every title inside a 420 pixel figure", {
  withr::local_pdf(NULL)
  figure <- countsFitFigure(11)
  expect_true(attr(figure$grid, "tall"))
  expect_equal(dim(figure$grid), c(5L, 1L))
  titles <- countsFitTexts(figure$grid, "title")
  expect_gte(length(titles), 5L)  # the five charts (and the two legends)
  for (title in titles) {
    width <- grid::convertWidth(grid::grobWidth(title), "in", valueOnly = TRUE) * 72
    expect_lte(width, 420)
  }
  expect_equal(figure$progress@proteins, rep(12345, 11))
  expect_equal(figure$progress@total_peptides, rep(123456, 11))
})

test_that("a number wider than its bar is turned upright, a short one stays level; the plotted values are unchanged", {
  plot <- function(value, steps) {
    rows <- data.frame(step = factor(seq_len(steps)), n = value)
    ggplot2::ggplot(rows, ggplot2::aes(step, n)) + ggplot2::geom_col() +
      protCountsNumbers(ggplot2::aes(label = n), rows$n, steps, 3L)
  }
  expect_identical(plot(389, 11)$layers[[2]]$aes_params$angle, NULL)
  expect_identical(plot(123456, 11)$layers[[2]]$aes_params$angle, 90)
  expect_identical(plot(389, 3)$layers[[2]]$aes_params$angle, NULL)
  expect_equal(ggplot2::layer_data(plot(123456, 11), 2)$label, rep(123456, 11))
})

test_that("many steps give neighbouring steps different point shapes; few steps do not", {
  lines <- function(steps) {
    rows <- expand.grid(Run = c("a", "b"), step = steps, stringsAsFactors = FALSE)
    rows$n <- seq_len(nrow(rows))
    plot <- ggplot2::ggplot(rows, ggplot2::aes(Run, n, group = step, color = factor(step, levels = steps))) +
      ggplot2::geom_point()
    unique(ggplot2::layer_data(protCountsStepLegend(plot, steps))$shape)
  }
  expect_length(lines(c("a", "b", "c")), 1L)
  shapes <- lines(letters[1:11])
  expect_true(all(utils::head(shapes, -1L) != utils::tail(shapes, -1L)))
})

test_that("the page asks for the tall figure for the steps of a long history only", {
  history <- c("raw_data_s4", names(PROT_QC_STEP_COUNT_LABELS)[1:9])
  expect_false(protQcCountsFigureTall(history, history[[3]]))
  expect_true(protQcCountsFigureTall(history, history[[10]]))
  expect_false(protQcCountsFigureTall(history, "not_done"))
})

test_that("a short history's side-by-side titles fit a third of a 420 pixel figure, also the longer protein-step ones", {
  withr::local_pdf(NULL)
  bars <- countsFitFigure(4, peptide_steps = 3)$grid$grobs[[1]]
  titles <- countsFitTexts(bars, "title")
  expect_length(titles, 3L)
  for (title in titles) expect_lte(grid::convertWidth(grid::grobWidth(title), "in", valueOnly = TRUE) * 72, 140)
})
