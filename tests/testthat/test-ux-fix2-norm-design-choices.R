library(testthat)

# A design change kept none of the Normalization tab's choices: the RUV grouping (and colour and shape) went back to
# "group" without a word.

ndcRun <- function(code, env = parent.frame()) {
    sent <- new.env()
    said <- new.env()
    said$text <- character()
    testthat::local_mocked_bindings(
        updateSelectInput = function(session, inputId, label = NULL, choices = NULL, selected = NULL) {
            assign(inputId, selected, envir = sent)
        },
        showNotification = function(ui, ..., type = "default") said$text <- c(said$text, as.character(ui)),
        .package = "shiny", .env = env)
    bus <- shiny::reactiveValues(design_matrix = NULL, new_data_at = NULL, native_session_restored = NULL)
    shiny::testServer(function(input, output, session) {
        shiny::observe(omicNormDesignChoices(session, bus))
    }, code(session, bus, sent, said))
}

ndcDesign <- function(...) data.frame(Run = c("a", "b"), group = c("x", "y"), ...)

ndcPick <- function(session, bus, design, value) {
    bus$design_matrix <- design
    session$flushReact()
    session$setInputs(color_variable = value, shape_variable = value, ruv_grouping_variable = value)
}

ndcIds <- c("color_variable", "shape_variable", "ruv_grouping_variable")

test_that("a design change keeps the grouping, colour and shape while the column is there", {
    ndcRun(function(session, bus, sent, said) {
        ndcPick(session, bus, ndcDesign(batch = c(1, 2)), "batch")
        bus$design_matrix <- ndcDesign(batch = c(2, 1))
        session$flushReact()
        for (id in ndcIds) expect_identical(sent[[id]], "batch", info = id)
        expect_identical(said$text, character())
    })
})

test_that("a column that leaves the design gives 'group', and it is said", {
    ndcRun(function(session, bus, sent, said) {
        ndcPick(session, bus, ndcDesign(batch = c(1, 2)), "batch")
        bus$design_matrix <- ndcDesign()
        session$flushReact()
        for (id in ndcIds) expect_identical(sent[[id]], "group", info = id)
        expect_true("RUV Grouping Variable: the column 'batch' is no longer in the design, so 'group' is now selected." %in%
            said$text)
        expect_length(said$text, 3L)
    })
})

test_that("new data and a loaded session start from the default, without a notice", {
    for (signal in c("new_data_at", "native_session_restored")) {
        ndcRun(function(session, bus, sent, said) {
            ndcPick(session, bus, ndcDesign(batch = c(1, 2)), "batch")
            bus[[signal]] <- Sys.time()
            session$flushReact()
            for (id in ndcIds) expect_identical(sent[[id]], "group", info = paste(signal, id))
            expect_identical(said$text, character(), info = signal)
        })
    }
})

# The real order of an import: the design is emptied and the arrival told in one step; the new design comes later.
test_that("the design saved after a new import starts from the default", {
    for (imports in 1:2) {
        ndcRun(function(session, bus, sent, said) {
            ndcPick(session, bus, ndcDesign(batch = c(1, 2)), "batch")
            for (i in seq_len(imports)) {
                bus$design_matrix <- NULL
                bus$new_data_at <- Sys.time() + i
                session$flushReact()
            }
            bus$design_matrix <- ndcDesign(batch = c(1, 2))
            session$flushReact()
            for (id in ndcIds) expect_identical(sent[[id]], "group", info = paste(imports, id))
            expect_identical(said$text, character())
        })
    }
})

test_that("the design saved after a new import that has no such column says nothing about the earlier choice", {
    ndcRun(function(session, bus, sent, said) {
        ndcPick(session, bus, ndcDesign(batch = c(1, 2)), "batch")
        bus$design_matrix <- NULL
        bus$new_data_at <- Sys.time()
        session$flushReact()
        bus$design_matrix <- ndcDesign()
        session$flushReact()
        for (id in ndcIds) expect_identical(sent[[id]], "group", info = id)
        expect_identical(said$text, character())
    })
})

test_that("an import that was refused or failed leaves the choice", {
    ndcRun(function(session, bus, sent, said) {
        ndcPick(session, bus, ndcDesign(batch = c(1, 2)), "batch")
        # nothing is told: a later save of the design is an ordinary change
        bus$design_matrix <- ndcDesign(batch = c(2, 1))
        session$flushReact()
        for (id in ndcIds) expect_identical(sent[[id]], "batch", info = id)
    })
})
