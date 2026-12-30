say <- function(...) cat("AUE ", sprintf(...), "\n", sep = "", file = stderr())
test_that("aud dedup card on real owners", {
    object <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    owner <- function(type, config = NULL, env = parent.frame(), reference = TRUE) {
        m <- newDIAStateAdapter(newWorkflowEntityStore(withr::local_tempdir(.local_envir = env), paste0("p", type), type), WorkflowState$new(audit_enabled = FALSE))
        m$.context$reference_states <- reference
        m$setWorkflowType(type)
        for (s in c("protein_accession_cleaned", "protein_intensity_filtered")) m$saveState(s, object, list(), "x")
        if (!is.null(config)) m$saveState("duplicates_removed", object, config, "x")
        m
    }
    for (type in c("DIA", "LFQ", "TMT")) {
        m <- owner(type)
        data <- shiny::reactiveValues(state_manager = m, state_update_trigger = 0, tab_status = list(design_matrix = "complete", quality_control = "pending"), filtering_progress = NULL)
        shiny::testServer(registerProtQcPage, args = list(workflow_data = data, toggle = function(...) NULL), {
            session$flushReact()
            step <- function(label, now, code) {
                force(code)
                b <- diaStateOwnership(now); data$state_manager <- now; data$state_update_trigger <- stats::runif(1); session$flushReact()
                head <- gsub("\\s+", " ", gsub("<[^>]+>", " ", paste(as.character(output[["protein_qc-duplicate_removal-card_head"]]$html), collapse = " ")))
                z <- diaStateOwnership(now)
                say("%s %-28s full %d s4 %d hydrates %d | %s", type, label, z$full_reads - b$full_reads, z$full_s4_reads - b$full_s4_reads, z$hydrates - b$hydrates, head)
            }
            step("applied, mean", m, m$saveState("duplicates_removed", object, list(aggregation_method = "mean"), "x"))
            step("undone", m, m$revertToState("protein_intensity_filtered"))
            step("applied again, max", m, m$saveState("duplicates_removed", object, list(aggregation_method = "max"), "x"))
            other <- owner(type, list(aggregation_method = "median"))
            step("session loaded, median", other, NULL)
            none <- owner(type, list(num_duplicates = 1L))
            step("session loaded, no method", none, NULL)
            old <- owner(type, list(aggregation_method = "mean"), reference = FALSE)
            step("old form, not converted", old, NULL)
        })
    }
    expect_true(TRUE)
})
