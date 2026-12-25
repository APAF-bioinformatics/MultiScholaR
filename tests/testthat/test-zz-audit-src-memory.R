# Probe of the independent audit (not for merging): which "ordinary" answers the design page remembers.
library(testthat)
say <- function(...) cat("AUDIT ", ..., "\n", sep = "", file = stderr())
scenario <- function(label, steps) { runs <- c("S1", "S2", "S3", "S4"); mapping <- list(lipid_id_col = "GeneID", annotation_col = "GeneName", sample_columns = runs)
    data <- shiny::reactiveVal(1L); assays <- function(i) list(counts = cbind(data.frame(GeneID = c("G1", "G2"), GeneName = c("N1", "N2")), as.data.frame(matrix(1:8 * i, nrow = 2L, dimnames = list(NULL, runs)))))
    imported <- shiny::reactiveVal(NULL)
    tryCatch(suppressMessages(shiny::testServer(mod_omic_design_builder_server, args = list(data_tbl = function() assays(data()), config_list = shiny::reactive(list(deAnalysisParameters = list(formula_string = "~ 0 + group"))), column_mapping = shiny::reactive(mapping), config = omicGuiConfig("transcriptomics"), design_imported = imported), {
        n <- 0L; group <- function(runs, f) { n <<- n + 1L; session$setInputs(new_factor = f); session$setInputs(add_factor = n); session$setInputs(selected_runs = runs, factor1_select = f, factor2_select = "", factor3_select = "", replicate_start = 1L, assign_metadata = n); session$flushReact() }
        role <- function(runs, type) { n <<- n + 1L; session$setInputs(sample_role_runs = runs, sample_role_type = type); session$setInputs(set_sample_role = n); session$flushReact() }
        rename <- function(from, to) { n <<- n + 1L; session$setInputs(sample_to_rename = from, new_sample_name = to); session$setInputs(rename_sample = n); session$flushReact() }
        show <- function(when) { d <- design_matrix(); say("MEM ", label, " | ", when, ": ", paste(d$Run, d$group, if (is.null(d$sample_role)) "-" else d$sample_role, sep = "/", collapse = " "), " | asked at Save: ", paste(names(omicsSuggestedSampleRoles(d)), collapse = ",")) }
        session$flushReact(); steps(environment()) })), error = function(e) say("MEM ", label, " ERROR ", conditionMessage(e))) }
test_that("memory", {
    scenario("answer kept for its own sample", function(e) with(e, { group(c("S1", "S2"), "A"); group(c("S3", "S4"), "B"); role("S1", "sample"); role("S4", "pooled"); group(c("S1", "S2"), "Pool"); show("S1 answered, S1 and S2 moved to Pool") }))
    scenario("new data, same names", function(e) with(e, { group(c("S1", "S2"), "A"); group(c("S3", "S4"), "B"); role("S1", "sample"); data(2L); session$flushReact(); show("second data set loaded"); group(c("S1", "S2"), "A"); group(c("S3", "S4"), "B"); role("S4", "pooled"); role("S3", "sample"); d <- design_matrix(); d$sample_role[1:2] <- "sample"; design_matrix(d); session$flushReact(); group(c("S1", "S2"), "Pool"); show("as after a Save, S1 and S2 moved to Pool") }))
    scenario("rename", function(e) with(e, { group(c("S1", "S2"), "A"); group(c("S3", "S4"), "B"); role(c("S1"), "sample"); role("S4", "pooled"); d <- design_matrix(); d$sample_role[1:3] <- "sample"; design_matrix(d); session$flushReact(); rename("S1", "X"); rename("S2", "S1"); group(c("X", "S1"), "Pool"); show("S1 (answered) renamed X, S2 (never answered) renamed S1, both moved to Pool") }))
    scenario("imported file stamped by Save", function(e) with(e, { d <- data.frame(Run = c("S1", "S2", "S3", "S4"), group = c("A", "A", "B", "Mix"), replicates = c(1, 2, 1, 1), factor1 = c("A", "A", "B", "Mix"), sample_role = c("sample", "sample", "sample", "pooled")); imported(list(design_matrix = d, contrasts_tbl = NULL, group_order = c("A", "B", "Mix"))); session$flushReact(); show("imported"); group("S2", "Pool"); show("S2 moved to a new group Pool") }))
    expect_true(TRUE)
})
