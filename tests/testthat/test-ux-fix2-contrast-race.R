library(testthat)

# The builder's dropdown refreshes. A choice the user has just made can still be on its way to the server, so a refresh
# carries the choices and no value (the browser keeps its own selection); only an import empties the boxes from there.
# What an Assign empties: test-e2e-ux-fix2-assign-clear.R.
# The browser half is driven by test-e2e-ux-fix2-contrast-race.R.

uxRaceRefreshes <- function(env = parent.frame()) {
  sent <- new.env()
  sent$all <- list()
  record <- function(session, inputId, label = NULL, choices = NULL, selected = NULL, ...) {
    sent$all <- c(sent$all, list(list(id = inputId, choices = choices, selected = selected)))
  }
  testthat::local_mocked_bindings(updateSelectInput = record, updateSelectizeInput = record, .package = "shiny",
    .env = env)
  sent
}

uxRaceState <- function() {
  list(design_matrix = shiny::reactiveVal(data.frame(Run = c("a", "b", "c"), group = c("KO", "WT", NA))),
    removed_samples = shiny::reactiveVal(character(0)), factors = shiny::reactiveVal(c("KO", "WT")),
    groups = shiny::reactiveVal(c("KO", "WT")), selections_reset = shiny::reactiveVal(FALSE))
}

test_that("a refresh sends changed choices without a value, and nothing when the choices are the same", {
  sent <- uxRaceRefreshes()
  state <- uxRaceState()
  shiny::testServer(function(input, output, session) registerOmicsDesignSelectionInputs(input, session, state), {
    # the server still holds the empty value it had before the user's pick arrived
    session$setInputs(contrast_group1 = "", contrast_group2 = "", selected_runs = "a")
    session$flushReact()
    sent$all <- list()
    state$design_matrix(data.frame(Run = c("a", "b", "c"), group = c("KO", "WT", "XX")))
    state$groups(c("KO", "WT", "XX"))
    session$flushReact()
    expect_identical(vapply(sent$all, `[[`, "", "id"), c("contrast_group1", "contrast_group2"))
    expect_true(all(vapply(sent$all, function(update) is.null(update$selected), NA)))
    expect_identical(sent$all[[1L]]$choices, c("", "KO", "WT", "XX"))
  })
})

test_that("an import still empties the sample boxes, also when the choices are the same", {
  sent <- uxRaceRefreshes()
  state <- uxRaceState()
  shiny::testServer(function(input, output, session) registerOmicsDesignSelectionInputs(input, session, state), {
    session$flushReact()
    sent$all <- list()
    state$selections_reset(TRUE)
    state$design_matrix(data.frame(Run = c("a", "b", "c"), group = c("KO", "WT", "KO")))
    session$flushReact()
    expect_length(sent$all, 5L)
    expect_false(any(vapply(sent$all, function(update) is.null(update$selected), NA)))
  })
})

test_that("Add Contrast says why it adds nothing", {
  none <- data.frame(contrast_name = character(0))
  expect_match(omicsDesignContrastRefusal(none, "", ""), "choose a group in both", fixed = TRUE)
  expect_match(omicsDesignContrastRefusal(none, NULL, "WT"), "choose a group in both", fixed = TRUE)
  expect_match(omicsDesignContrastRefusal(none, "KO", "KO"), "are the same group", fixed = TRUE)
  expect_match(omicsDesignContrastRefusal(data.frame(contrast_name = "KO.vs.WT"), "KO", "WT"),
    "already in the list", fixed = TRUE)
  expect_null(omicsDesignContrastRefusal(none, "KO", "WT"))
})

test_that("both builder pages carry the browser half", {
  for (ui in list(mod_prot_design_builder_ui("p"), mod_omic_design_builder_ui("l", omicGuiConfig("lipidomics")))) {
    html <- as.character(ui)
    expect_match(html, "msr-keep-choices", fixed = TRUE)
    expect_match(html, "window.msrKeepChoices", fixed = TRUE)
  }
})
