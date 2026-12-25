# Probe of the independent audit (not for merging): the remembered "ordinary" answers in the builder of every omic.
library(testthat)
say <- function(...) cat("AUDIT ", ..., "\n", sep = "", file = stderr())
for (e in parse(testthat::test_path("test-kit368-builder-adopts-import.R"))) if (!(is.call(e) && identical(e[[1L]], quote(test_that)))) eval(e, globalenv())
runs <- c("S1", "S2", "S3", "S4", "S5", "S6")
scenario <- function(omic, label, steps) tryCatch({
    kit368Events(environment()); kept <- NULL; register <- registerOmicsDesignBuilderObservers
    testthat::local_mocked_bindings(registerOmicsDesignBuilderObservers = function(...) { kept <<- list(...)[[8L]]$kept_ordinary; register(...) }, .package = "MultiScholaR")
    existing <- shiny::reactiveVal(NULL); signal <- shiny::reactiveVal(NULL)
    if (omic == "proteomics") { o1 <- kit368ProtOwner("aud1", runs); o2 <- kit368ProtOwner("aud2", runs); reference <- shiny::reactiveVal(o1$reference); provider <- function() resolveDIAOwnedValue(reference()); attr(provider, "dia_reference") <- reference
        args <- list(data_tbl = provider, config_list = shiny::reactiveVal(o1$settings), column_mapping = shiny::reactiveVal(o1$mapping), config = omicGuiConfig(omic), design_imported = signal); fresh <- function(session) { session$userData$dia_capacity_manager <- o2$manager; reference(o2$reference) }
    } else { id <- switch(omic, lipidomics = "lipid_id_col", metabolomics = "metabolite_id_col", "lipid_id_col"); data <- shiny::reactiveVal(1L); tab <- function(i) list(counts = cbind(data.frame(GeneID = c("G1", "G2"), GeneName = c("N1", "N2")), as.data.frame(matrix(1:12 * i, nrow = 2L, dimnames = list(NULL, runs)))))
        mapping <- stats::setNames(list("GeneID", "GeneName", runs), c(id, "annotation_col", "sample_columns")); args <- list(data_tbl = function() tab(data()), config_list = shiny::reactive(list(deAnalysisParameters = list(formula_string = "~ 0 + group"))), column_mapping = shiny::reactive(mapping), existing_design_matrix = existing, config = omicGuiConfig(omic), design_imported = signal); fresh <- function(session) data(2L) }
    suppressMessages(shiny::testServer(mod_omic_design_builder_server, args = args, { if (omic == "proteomics") session$userData$dia_capacity_manager <- o1$manager
        n <- 0L; group <- function(r, f) { n <<- n + 1L; session$setInputs(new_factor = f); session$setInputs(add_factor = n); session$setInputs(selected_runs = r, factor1_select = f, factor2_select = "", factor3_select = "", replicate_start = 1L); session$setInputs(assign_metadata = n); session$flushReact() }
        role <- function(r, type) { n <<- n + 1L; session$setInputs(sample_role_runs = r, sample_role_type = type); session$setInputs(set_sample_role = n); session$flushReact() }
        rename <- function(from, to) { n <<- n + 1L; session$setInputs(sample_to_rename = from, new_sample_name = to); session$setInputs(rename_sample = n); session$flushReact() }
        save <- function(answer = NULL) { n <<- n + 1L; session$setInputs(formula_string = "~ 0 + group"); session$setInputs(save_results = n); if (!is.null(answer)) do.call(session$setInputs, stats::setNames(list(n), answer)); session$flushReact(); r <- session$returned(); r <- shiny::isolate(tryCatch(r, error = function(e) NULL)); if (is.list(r)) { existing(r$design_matrix); session$flushReact() } }
        reset <- function(scope) { n <<- n + 1L; session$setInputs(reset_scope = scope, reset_changes = n); session$setInputs(confirm_reset = n); session$flushReact() }
        restore <- function(d) { o2$manager$.context$peptide_design_restore <- list(design_matrix = d, groups = unique(d$group), factors = unique(d$factor1), contrasts = data.frame(contrast_name = 'A.vs.Pool', numerator = 'A', denominator = 'Pool'), removed_samples = character(), formula = '~ 0 + group', source_reference = o2$reference$entity_id); fresh(session); session$flushReact(); say('B contrasts kept after restore: ', paste(shiny::isolate(contrasts())$contrast_name, collapse = ',')) }; renew <- function() { fresh(session); session$flushReact() }; import <- function(d) { kit368Import(signal, d, NULL); session$flushReact() }
        show <- function(when) { d <- shiny::isolate(design_matrix()); say("B ", omic, " | ", label, " | ", when, ": remembered {", paste(kept$runs, collapse = ","), "} ", paste(d$Run, d$group, if (is.null(d$sample_role)) "-" else d$sample_role, sep = "/", collapse = " "), " | asked at Save: ", paste(names(omicsSuggestedSampleRoles(d)), collapse = ",")) }
        session$flushReact(); steps(environment()) }))
}, error = function(e) say("B ", omic, " | ", label, " ERROR ", substr(conditionMessage(e), 1, 300)))
base <- quote({ group(c("S1", "S2", "S3"), "A"); group(c("S4", "S5", "S6"), "B") })
test_that("builder", {
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        scenario(omic, "new data", function(e) { eval(base, e); with(e, { role("S1", "sample"); show("S1 answered"); renew(); show("new data") }); eval(base, e); with(e, { role("S6", "pooled"); save(); show("new design saved"); group(c("S1", "S2"), "Pool"); show("S1, S2 moved to Pool (expect both asked)") }) })
        scenario(omic, "rename", function(e) { eval(base, e); with(e, { role("S1", "sample"); role("S6", "pooled"); save(); rename("S1", "X"); rename("S2", "S1"); group(c("X", "S1"), "Pool"); show("S1 to X, S2 to S1, both to Pool (expect S1 asked, X not)") }) })
        scenario(omic, "import", function(e) with(e, { d <- kit368Design(runs, rep(c("A", "B"), each = 3L)); d$sample_role <- c(rep("sample", 5L), "pooled"); import(d); show("stamped file imported"); group("S2", "Pool"); show("S2 to Pool (expect asked)") }))
        scenario(omic, "keep all at Save, then move", function(e) with(e, { group(c("S1", "S2", "S3"), "A"); group(c("S4", "S5", "S6"), "Pool"); save("sample_roles_keep"); show("saved, all kept ordinary"); group("S4", "QC"); show("S4 to QC (expect not asked again)") }))
        scenario(omic, "reset", function(e) { eval(base, e); with(e, { role("S1", "sample"); reset("all"); show("after Reset all") }) })
    }
    d <- kit368Design(runs, rep(c("A", "Pool"), each = 3L)); d$sample_role <- "sample"
    scenario("proteomics", "restore a saved design over a session with other groups", function(e) { eval(base, e); assign("d", d, e); with(e, { role("S4", "sample"); restore(d); show("restored: Pool was saved as ordinary") }) })
    scenario("proteomics", "restore a saved design, same groups known", function(e) { assign("d", d, e); with(e, { group(c("S1", "S2", "S3"), "A"); group(c("S4", "S5", "S6"), "Pool"); save("sample_roles_keep"); restore(d); show("restored after the same answers in this session") }) })
    expect_true(TRUE)
})
