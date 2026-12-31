# The counts figure of the proteomics Quality control page (ux-layout-qc-counts-fit-1231): numbers, titles and legend
# fit with the long DIA history, and the plotted values are the ones counted.

countsFitFigure <- function(steps, peptide_steps = steps, proteins_counted = 12345L,
    peptides_counted = 123456L) {
  labels <- c("2_qval_filtered", "4_precursor_rollup", "5_intensity_filtered", "3_protein_peptide_filtered",
    "6_sample_filtered", "7_replicate_filtered", "8_imputed", "9_protein_s4_created", "10_protein_accession_cleaned",
    "11_protein_intensity_filtered", "12_duplicates_removed", "13_protein_replicate_filtered", "12_correlation_filtered")[seq_len(steps)]
  runs <- paste0("run_", 1:4)
  proteins <- paste0("P", seq_len(200))
  data <- structure(list(is_protein_quant = FALSE, proteins = proteins_counted, total_peptides = peptides_counted,
    proteins_per_run = data.frame(Run = runs, n_proteins = c(12001, 12100, 12200, 12345)),
    peptides_per_protein = data.frame(Protein.Ids = proteins, n_peptides = rep_len(1:5, length(proteins))),
    peptides_per_run = data.frame(Run = runs, n_peptides = c(120001, 121000, 122000, 123456))),
    class = "DIAFilteringSummary")
  owner <- new.env()
  count <- function(label, protein_only) {
    data$is_protein_quant <- protein_only
    invisible(utils::capture.output(grid <- suppressMessages(updateProteinFiltering(data, label, return_grid = TRUE,
      overwrite = TRUE, progress_owner = owner))))
    grid
  }
  # the history before the last step is the first step's counts repeated: drawing every step is slow
  count(labels[[1L]], peptide_steps < 1L)
  if (steps > 1L) {
    progress <- owner$filtering_progress
    for (name in methods::slotNames(progress)) {
      value <- methods::slot(progress, name)
      if (length(value) == 1L && name != "steps") methods::slot(progress, name) <- rep(value, steps - 1L)
    }
    progress@steps <- labels[-steps]
    owner$filtering_progress <- progress
  }
  grid <- count(labels[[steps]], peptide_steps < steps)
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

test_that("the page asks for the tall figure by the number of steps the step's own figure holds", {
  progress <- countsFitFigure(6)$progress
  expect_false(protQcCountsFigureTall(progress, progress@steps[[4]]))
  expect_true(protQcCountsFigureTall(progress, progress@steps[[5]]))
  expect_false(protQcCountsFigureTall(progress, "13_protein_replicate_filtered"))
  expect_false(protQcCountsFigureTall(NULL, progress@steps[[5]]))
})

test_that("a short history's side-by-side titles fit a third of a 420 pixel figure, also the longer protein-step ones", {
  withr::local_pdf(NULL)
  bars <- countsFitFigure(4, peptide_steps = 3)$grid$grobs[[1]]
  titles <- countsFitTexts(bars, "title")
  expect_length(titles, 3L)
  for (title in titles) expect_lte(grid::convertWidth(grid::grobWidth(title), "in", valueOnly = TRUE) * 72, 140)
})

# The numbers above the bars where the figure is drawn smallest and widest, measured in the drawn chart: no two touch
# and none is cut off at the top of its panel. 72 dots an inch, so a point is a pixel, as Shiny draws it.
countsFitBarTexts <- function(grid, width, height) {
  grDevices::pdf(NULL, width = width / 72, height = height / 72)
  on.exit(grDevices::dev.off())
  charts <- list()
  walk <- function(table, width, height) {
    rows <- length(table$heights)
    cols <- length(table$widths)
    for (i in seq_along(table$grobs)) {
      cell <- table$grobs[[i]]
      if (!inherits(cell, "gtable")) next
      at <- table$layout[i, ]
      w <- width * (at$r - at$l + 1) / cols
      h <- height * (at$b - at$t + 1) / rows
      if ("panel" %in% substr(cell$layout$name, 1L, 5L)) charts[[length(charts) + 1L]] <<- list(cell, w, h) else
        walk(cell, w, h)
    }
  }
  walk(grid, width, height)
  texts <- function(grob) if (inherits(grob, "text")) list(grob) else
    unlist(lapply(c(grob$children, grob$grobs), texts), recursive = FALSE)
  unlist(lapply(charts, function(chart) {
    cell <- chart[[1L]]
    fixed <- function(units, convert) sum(convert(units[grid::unitType(units) != "null"], "in", valueOnly = TRUE)) * 72
    panel <- cell$layout$name == "panel"
    panel_width <- chart[[2L]] - fixed(cell$widths, grid::convertWidth)
    panel_height <- chart[[3L]] - fixed(cell$heights, grid::convertHeight)
    lapply(texts(cell$grobs[[which(panel)]]), function(text) {
      size <- text$gp$fontsize[[1L]]
      wide <- max(nchar(text$label)) * 0.556 * size
      turned <- any(text$rot == 90)
      x <- as.numeric(text$x) * panel_width
      top <- as.numeric(text$y) * panel_height + if (turned) 1.15 * wide else 1.5 * 0.72 * size
      list(gap = min(diff(sort(x))) - if (turned) 0.72 * size else wide, spare = panel_height - max(top))
    })
  }), recursive = FALSE)
}

test_that("bar numbers neither touch nor are cut, on the Quality control card and under the correlation filter", {
  counted <- function(steps, peptide_steps, proteins, peptides) list(steps = steps, peptide_steps = peptide_steps,
    proteins_counted = proteins, peptides_counted = peptides)
  cases <- list(tmt_5 = counted(5, 0, 400L, 400L), dia_11 = counted(11, 7, 389L, 976L), dia_13 = counted(13, 7, 389L, 976L),
    four_digits_11 = counted(11, 7, 1234L, 9876L), large_13 = counted(13, 7, 12345L, 123456L))
  withr::local_pdf(NULL)
  for (case in names(cases)) {
    grid <- do.call(countsFitFigure, cases[[case]])$grid
    final <- if (exists("protCountsFinalHeight")) protCountsFinalHeight(grid) else
      if (isTRUE(attr(grid, "tall"))) 2000 else 500
    share <- if (isTRUE(attr(grid, "tall"))) 0.75 else 0.6
    places <- list(card_1024 = c(420, if (isTRUE(attr(grid, "tall"))) 1500 else 800),
      final_1024 = c(330, final * share), final_1366 = c(500, final * share))
    for (place in names(places)) {
      bars <- countsFitBarTexts(grid, places[[place]][[1L]], places[[place]][[2L]])
      expect_gte(length(bars), 1L)
      for (bar in bars) {
        expect_gte(bar$gap, 4, label = paste(case, place, "room between two numbers"))
        expect_gte(bar$spare, 0, label = paste(case, place, "room above the highest number"))
      }
    }
  }
})

test_that("a line chart's title stops short of the legend beside it, under the correlation filter", {
  withr::local_pdf(NULL)
  grid <- countsFitFigure(13, peptide_steps = 7)$grid
  grDevices::pdf(NULL, width = 330 / 72, height = 1500 / 72)
  on.exit(grDevices::dev.off())
  inches <- function(units, convert) sum(convert(units[grid::unitType(units) != "null"], "in", valueOnly = TRUE))
  for (chart in grid$grobs[4:5]) {
    panel <- 330 - 72 * inches(chart$widths, grid::convertWidth)
    title <- chart$grobs[[which(chart$layout$name == "title")]]
    expect_lte(72 * grid::convertWidth(grid::grobWidth(title), "in", valueOnly = TRUE), panel + 8)
  }
})

test_that("proteomics' correlation filtering stands in one column below 1200 px; the other omics stay side by side", {
    columns <- function(slot) {
        html <- as.character(omicNormCorrelationFilterTab(shiny::NS("norm"), slot))
        unlist(regmatches(html, gregexpr("col-(xs|sm|lg)-[0-9]+( col-lg-[0-9]+)?", html)))
    }
    expect_identical(columns("ruv_covariates_panel"), c("col-xs-12 col-lg-4", "col-xs-12 col-lg-8"))
    expect_identical(columns(NULL), c("col-sm-4", "col-sm-8"))
})
