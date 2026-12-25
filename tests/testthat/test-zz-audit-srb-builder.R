# Probe of the independent audit (not for merging): the question at Save.
library(testthat)
say <- function(...) cat("AUDIT ", ..., "\n", sep = "", file = stderr())
runs <- c("A1", "A2", "B1", "B2", "Pool_1", "Pool_2", "Blank_1")
drive <- function(omic, steps) {
    assays <- list(counts = cbind(data.frame(GeneID = c("G1", "G2"), GeneName = c("N1", "N2")), as.data.frame(matrix(1:14, nrow = 2L, dimnames = list(NULL, runs)))))
    map <- switch(omic, lipidomics = list(lipid_id_col = "GeneID"), metabolomics = list(metabolite_id_col = "GeneID"), list(gene_id_col = "GeneID", lipid_id_col = "GeneID"))
    asked <- 0L; notes <- character()
    local_mocked_bindings(omicsSampleRoleQuestion = local({ real <- omicsSampleRoleQuestion; function(ns, design, suggested, ...) { asked <<- asked + 1L; say("   asked about ", paste(names(suggested), suggested, collapse = ", ")); q <- real(ns, design, suggested, ...)
        say("   text: ", gsub("\\s+", " ", gsub("<[^>]+>", " ", as.character(q$children)))[1L]); q } }), .package = "MultiScholaR")
    local_mocked_bindings(showNotification = function(ui, ...) { notes <<- c(notes, gsub("<[^>]+>", " ", paste(as.character(ui), collapse = " "))); "n" }, .package = "shiny")
    tryCatch(suppressMessages(shiny::testServer(mod_omic_design_builder_server, args = list(data_tbl = function() assays, config_list = shiny::reactive(list(deAnalysisParameters = list(formula_string = "~ 0 + group"))),
        column_mapping = shiny::reactive(c(map, list(annotation_col = "GeneName", sample_columns = runs))), config = omicGuiConfig(omic)), {
        session$flushReact(); n <- 0L; click <- function(id, ...) { n <<- n + 1L; do.call(session$setInputs, c(list(...), stats::setNames(list(n), id))) }
        for (g in c("Ctrl", "Trt", "Mix")) click("add_factor", new_factor = g)
        assign <- function(r, g) click("assign_metadata", selected_runs = r, factor1_select = g, factor2_select = "", factor3_select = "", replicate_start = 1L)
        assign(runs[1:2], "Ctrl"); assign(runs[3:4], "Trt"); assign(runs[5:6], "Mix"); assign(runs[7], "Trt"); session$setInputs(formula_string = "~ 0 + group")
        show <- function(label) { r <- result_rv(); say(omic, " ", label, ": asked ", asked, "; saved ", if (is.null(r)) "nothing" else paste(r$design_matrix$Run, r$design_matrix$sample_role, sep = "/", collapse = " "), if (!is.null(r$contrasts_tbl)) paste("; contrasts", paste(r$contrasts_tbl$contrasts, collapse = ",")), if (length(notes)) paste("; notes", paste(utils::tail(notes, 2), collapse = " | "))); notes <<- character() }
        eval(steps)
    })), error = function(e) say(omic, " ERROR ", conditionMessage(e)))
}
for (omic in c("transcriptomics", "lipidomics", "metabolomics")) test_that(paste("dialog", omic), {
    say("== ", omic, " cancel, then use, then save again, then a change")
    drive(omic, quote({ click("add_contrast", contrast_group1 = "Trt", contrast_group2 = "Ctrl"); click("add_contrast", contrast_group1 = "Mix", contrast_group2 = "Ctrl")
        click("save_results"); show("after Save, dialog closed with Cancel"); click("save_results"); show("Save again"); click("sample_roles_use"); show("Use these types")
        click("save_results"); show("Save again after the answer"); click("set_sample_role", sample_role_runs = "Pool_1", sample_role_type = "sample"); click("save_results"); show("Pool_1 set to ordinary by hand")
        click("rename_sample", sample_to_rename = "A2", new_sample_name = "QC_9"); click("save_results"); show("A2 renamed QC_9 after the answer") }))
    say("== ", omic, " keep all, then the group is reassigned")
    drive(omic, quote({ click("save_results"); click("sample_roles_keep"); show("Keep all"); click("save_results"); show("Save again") }))
    say("== ", omic, " use, but the save is then refused (a sample without a group)")
    drive(omic, quote({ assign("Pool_2", ""); click("save_results"); click("sample_roles_use"); show("Use, one sample not assigned") }))
    say("== ", omic, " mixed technical replicates")
    drive(omic, quote({ click("save_results"); click("sample_roles_keep"); click("set_sample_role", sample_role_runs = "A1", sample_role_type = "pooled"); click("save_results"); show("A1 pooled in an ordinary group") }))
    expect_true(TRUE)
})
