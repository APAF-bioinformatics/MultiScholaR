# "Set sample type": the page's refresh of the Samples box carries no value (the browser keeps the pick), and the page
# says how many samples were set and which.

test_that("the refresh of the Samples box carries no value, and Set sample type names what it set", {
  design <- data.frame(Run = c("s1", "s2", "s3"), group = c("A", "A", "B"))
  state <- list(design_matrix = shiny::reactiveVal(design), removed_samples = shiny::reactiveVal(character(0)),
    contrasts = shiny::reactiveVal(NULL), kept_ordinary = new.env(), omic_type = "lipidomics")
  sent <- list()
  notes <- character()
  testthat::local_mocked_bindings(showNotification = function(ui, ...) notes <<- c(notes, as.character(ui)),
    updateSelectizeInput = function(session, inputId, ...) sent[[length(sent) + 1L]] <<- list(...), .package = "shiny")
  shiny::testServer(function(input, output, session) registerOmicsSampleRoleObservers(input, output, session, state), {
    session$flushReact()
    session$setInputs(sample_role_runs = c("s1", "s3"), sample_role_type = "pooled")
    changed <- design
    changed$group <- c("A", "B", "B")
    state$design_matrix(changed)
    session$flushReact()
    refreshes <- Filter(function(update) "choices" %in% names(update), sent)
    expect_length(refreshes, 2L)
    for (update in refreshes) expect_false("selected" %in% names(update))
    session$setInputs(set_sample_role = 1L)
    expect_identical(shiny::isolate(state$design_matrix())$sample_role, c("pooled", NA, "pooled"))
    expect_identical(notes, "Sample type \"Pooled\" set for 2 samples: s1, s3.")
  })
})

test_that("the panel stands inside the part of the page that keeps the choices", {
  html <- as.character(omicsSampleRolePanel(shiny::NS("x")))
  expect_match(html, "msr-keep-choices", fixed = TRUE)
  expect_identical(omicsSampleRoleSetText("s1", "qc"), "Sample type \"QC\" set for 1 sample: s1.")
})
