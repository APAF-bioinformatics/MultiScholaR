# MultiScholaR: Interactive Multi-Omics Analysis
# Copyright (C) 2024-2026 Ignatius Pang, William Klare, and APAF-bioinformatics
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

# KIT-107 W3 (D2, D3, D7, D11): the shared enrichment tab (kit-101 design 4.9), from proteomics' enrichment module at
# 6129b546 (mod_prot_enrich.R's markup and the server's setup, registration, observer and state layers, deleted by W3).
# `mod_omic_enrich_ui(id, config)` renders an omic's `enrichment` group: the cutoffs', correction's and taxon's values,
# the organism-filter section only when the group has `organism_filter`, and the result tabs `services` names (the
# markup is today's, byte-identical: W1 (a)). `mod_omic_enrich_server(...)` holds the tab's reactive values (today's 13
# fields and initial values), the method reactive, the taxon prefill and the mixed-species observer, the tab-selected and
# DA-arrival observers (the DA result manifest only: the legacy non-manifest branch is retired, D7), the
# selected-contrast observer with the restore, the outputs `services` names, the Run and the download, registered in
# today's order. The Run calls the core (`runWorkflowEnrichment`, utils_workflow_enrichment.R) with the manifest the tab
# holds; the tab keeps that manifest across runs (F107-01) and writes its values from the core's returned list. A DA
# table missing at the Run is refused before anything is written (F107-03, the lead's decision). Functions a test mocks
# are called by name, or read from the configuration built when the server starts. The module frame keeps no locals
# (the testServer masking rule; test-omic-design-module.R). Recorded divergences from conventions/R-shiny.md, kept under
# conventions/R.md's existing-code scope rule: the run is not an ExtendedTask (KIT-113 moves it); the wellPanel/fluidRow
# markup is kept byte-identical; the moved functions keep their `@` slot reads. Recorded: a blank taxon stops the Run
# silently at its `req()` before any notice (the lead's W3 instruction); the console traces of the retired legacy
# branch are not written.

#' The enrichment tab's UI: the layout of an omic's `enrichment` group.
#' @param id The module id.
#' @param config The omic's `enrichment` group (`omicGuiConfig(<omic>)$enrichment`).
#' @return A tag list.
#' @noRd
mod_omic_enrich_ui <- function(id, config) {
  ns <- shiny::NS(id)
  bar <- omicActionBarUi(ns,
    main = shiny::actionButton(ns("run_enrichment_analysis"), omicEnrichRunLabel(), class = "btn-primary",
      icon = shiny::icon("play")),
    others = list(shiny::downloadButton(ns("download_enrichment_results"), omicEnrichDownloadLabel(),
      class = "btn-success", `aria-describedby` = ns("download_enrichment_results_why")),
      shiny::downloadButton(ns("download_all_comparisons"), omicEnrichDownloadAllLabel(),
        `aria-describedby` = ns("download_all_comparisons_why"))))

  shiny::tagList(
    omicEnrichCss(), omicEnrichOptionalLine(), bar,
    shiny::fluidRow(
      omicEnrichSettingsColumn(ns, config),
      shiny::column(8, omicEnrichCardColumn(ns, config))
    )
  )
}

#' The words of the two buttons of the action bar.
#' @noRd
omicEnrichRunLabel <- function() "Run Enrichment Analysis"
#' @noRd
omicEnrichDownloadLabel <- function() "Download results for this comparison (.zip)"
#' @noRd
omicEnrichDownloadAllLabel <- function() "Download all comparisons (.zip)"

#' The line that says the step may be left out, with the way on to the report: the link opens the shell's tab of the
#' Summary step. DRAFT WORDING FOR THE OWNER.
#' @noRd
omicEnrichOptionalLine <- function() {
  summary <- Filter(function(tab) identical(tab$status_key, "session_summary"), omicPageTabs("proteomics"))[[1L]]
  shiny::tags$p(class = "omic-optional",
    "This step is optional: the report can be made without it. ",
    shiny::tags$a(href = "#", class = "omic-to-summary", `data-testid` = "omic-enrich-to-summary",
      onclick = sprintf(paste0("var t = this.closest('.tabbable'); var a = t && t.querySelector(",
        "':scope > ul.nav a[data-value=\"%s\"]'); if (a) { a.click(); window.scrollTo(0, 0); } return false;"),
        summary$value),
      "Go to Summary and report"))
}

#' The settings in three numbered parts: the organism with the tool it leads to and what is sent, the cutoffs of the
#' lists, and the method; the optional parts are closed.
#' @noRd
omicEnrichSettingsColumn <- function(ns, config) {
  cutoffs <- config$cutoffs
  shiny::column(4,
    shiny::wellPanel(
      shiny::h4("Enrichment Analysis Settings"),

      shiny::h5("1 Organism"),
      shiny::textInput(
        ns("organism_taxid"),
        "Organism Taxon ID:",
        value = config$taxon$default,  # Default to human, will be updated by server
        placeholder = "e.g., 9606 for human"
      ),
      shiny::helpText("NCBI taxonomy number: 9606 human, 10090 mouse, 10116 rat, 4932 yeast, 3702 Arabidopsis."),
      shiny::uiOutput(ns("organism_note")),
      # Analysis method display
      shiny::tags$strong("Analysis Method"),
      shiny::textOutput(ns("analysis_method_display"), container = shiny::div),
      shiny::helpText("Automatically determined based on organism support"),
      shiny::uiOutput(ns("data_sent")),

      shiny::hr(),

      # Only the parameters that ACTUALLY EXIST in processEnrichments
      shiny::h5("2 Which proteins are listed"),
      shiny::numericInput(
        ns("up_cutoff"),
        "Up list: log2 fold change above",
        value = cutoffs$up$value,
        min = cutoffs$up$min,
        max = cutoffs$up$max,
        step = cutoffs$up$step
      ),
      shiny::helpText("0 or a positive number. 1 means more than two-fold up."), # DRAFT WORDING FOR THE OWNER
      omicEnrichNegativeCutoffNote(ns, "up"),

      shiny::numericInput(
        ns("down_cutoff"),
        "Down list: log2 fold change below minus",
        value = cutoffs$down$value,
        min = cutoffs$down$min,
        max = cutoffs$down$max,
        step = cutoffs$down$step
      ),
      shiny::helpText("0 or a positive number, without a minus sign. 1 means more than two-fold down."),
      omicEnrichNegativeCutoffNote(ns, "down"),

      shiny::numericInput(
        ns("q_cutoff"),
        "Significance cutoff:",
        value = cutoffs$q$value,
        min = cutoffs$q$min,
        max = cutoffs$q$max,
        step = cutoffs$q$step
      ),
      # KIT-325 (VAL-714): the lists follow the column that decided significance. DRAFT WORDING FOR THE OWNER.
      shiny::helpText(paste("Proteins with a differential-abundance value below this value (on the column that decided significance)",
        "form the up and down lists; a term is called significant when its adjusted value (below) is below it.")),
      shiny::uiOutput(ns("da_threshold_note")),

      shiny::hr(),
      shiny::h5("3 Method"),
      # The one correction or rule that applies to the tool of the organism above is shown (the page script's job).
      shiny::div(id = ns("correction_box"),
        shiny::selectInput(
          ns("correction_method"),
          "Correction Method:",
          choices = as.list(config$correction$choices),
          selected = config$correction$selected
        ),
        shiny::helpText("g:SCS: More conservative, reduces false positives but may miss terms."),
        shiny::helpText("FDR: Detects more terms but higher false positive risk.")
      ),
      # KIT-203: the clusterProfiler route's significance rule, outside every results tab's condition
      if ("clusterprofiler" %in% config$services) shiny::div(id = ns("rule_box"), omicEnrichSignificanceRuleInput(ns)),

      # KIT-432 B3: the annotation source, only when the group offers the choice. DRAFT WORDING FOR THE OWNER: the
      # two choices, the file label, both column labels and the help text.
      if (isTRUE(config$annotation_table$supported)) shiny::tags$details(
        shiny::tags$summary("Optional: use my own annotation file"),
        shiny::uiOutput(ns("annotation_note")),
        shiny::helpText(paste("One row per protein: a column with the protein accession and a column with its GO terms,",
          "for example P04637 and GO:0006915; GO:0007049.")),
        shiny::radioButtons(ns("annotation_source"), "Gene Ontology annotation:",
          choices = c(`UniProt (default)` = "uniprot", `My own file` = "file"),
          selected = config$annotation_table$default),
        shiny::conditionalPanel(sprintf("input['%s'] == 'file'", ns("annotation_source")),
          shiny::fileInput(ns("annotation_file"), "Annotation file (csv, tsv or txt):",
            accept = c(".csv", ".tsv", ".txt")),
          shiny::selectInput(ns("annotation_id_column"), "Column with the protein identifiers:", choices = character()),
          shiny::selectInput(ns("annotation_go_column"), "Column with the GO terms:", choices = character()),
          shiny::helpText("Only the terms in your file are tested; UniProt is not read and nothing is added to it.")
        )
      ),

      # KIT-167 (8.3 item 3): the identifier choice, only when the group offers the reference column (gate on).
      if (!is.null(config$id_column$mapped)) shiny::tagList(
        shiny::hr(),
        shiny::radioButtons(ns("id_source"), "Identifiers for enrichment:",
          choices = c(`Protein accessions as imported` = "imported", `Orthologues in the mapped reference` = "reference"),
          selected = "imported"),
        shiny::helpText(referenceMappingTexts$applicability),
        shiny::conditionalPanel(sprintf("input['%s'] == 'reference'", ns("id_source")),
          shiny::helpText(referenceMappingTexts$organism_filter_not_needed),
          shiny::h5("Mapped and unmapped features (after the last run)"),
          shiny::tableOutput(ns("reference_mapping_counts")),
          shiny::downloadButton(ns("download_unmapped_changed"), "Download unmapped changed features"))
      ),

      # Mixed species filtering checkbox, when the omic filters by organism
      if (!is.null(config$organism_filter)) shiny::tags$details(
        shiny::tags$summary("Optional: data with several species"),
        shiny::h5("Multi-Species Filtering"),
        shiny::checkboxInput(
          ns("enable_organism_filter"),
          "Filter to target organism only",
          value = FALSE
        ),
        shiny::helpText("Enable if using mixed-species FASTA (e.g., with contaminants). Filters differential abundance results to target organism before enrichment analysis.")
      )
    )
  )
}

#' The result card: what was done or why nothing was, then the comparison to show and the results; the status text
#' under "Details".
#' @noRd
omicEnrichCardColumn <- function(ns, config) {
  shiny::div(class = "omic-enrich-results",
    shiny::uiOutput(ns("enrich_card")),
    # Shown once a run has results (the card says before that what will appear).
    shiny::div(id = ns("results_box"),
      # Contrast selector
      shiny::selectInput(
        ns("selected_contrast"),
        "Comparison to display:",
        choices = NULL,
        width = "100%"
      ),
      shiny::helpText("Every comparison is analysed when you press Run. This choice only sets which one is shown."),
      do.call(shiny::tabsetPanel, c(list(id = ns("enrichment_method_tabs")),
        lapply(config$services, omicEnrichServiceTab, ns = ns)))
    ),
    shiny::tags$details(
      shiny::tags$summary("Details"),
      # Status display
      shiny::h5("Analysis Status"),
      shiny::verbatimTextOutput(ns("enrichment_status"))
    )
  )
}

#' The note under a cutoff box while it holds a negative number (G1-18; a client-side condition, no server output).
#' @noRd
omicEnrichNegativeCutoffNote <- function(ns, direction) {
  shiny::conditionalPanel(
    condition = sprintf("input['%s'] < 0", ns(paste0(direction, "_cutoff"))),
    shiny::div(class = "text-danger", role = "alert", enrichmentNegativeCutoffTexts()[[direction]])
  )
}

#' The clusterProfiler route's significance rule (KIT-203): the selector, its help, and each rule's note shown while
#' that rule is selected (client-side conditions; no server output is added).
#' @noRd
omicEnrichSignificanceRuleInput <- function(ns) {
  rules <- ENRICHMENT_SIGNIFICANCE_RULES
  shiny::tagList(
    shiny::selectInput(
      ns("significance_rule"),
      "Significance rule (clusterProfiler route):",
      choices = stats::setNames(as.list(rules$rule), rules$label),
      selected = enrichmentSignificanceShipped
    ),
    shiny::helpText(paste("Used for organisms outside g:Profiler's 13 (the clusterProfiler route); g:Profiler applies",
      "its own correction.")),
    shiny::tags$details(
      shiny::tags$summary("How was this rule checked? (simulation results)"),
      lapply(seq_len(nrow(rules)), function(i) shiny::conditionalPanel(
        condition = sprintf("input['%s'] == '%s'", ns("significance_rule"), rules$rule[[i]]),
        shiny::helpText(rules$note[[i]])
      ))
    )
  )
}

#' One result tab: g:Profiler, clusterProfiler or the STRING-DB placeholder (the markup at 6129b546, unchanged).
#' @noRd
omicEnrichServiceTab <- function(service, ns) {
  switch(service,
    gprofiler2 =
        shiny::tabPanel(
          "g:Profiler Analysis",
          value = "gprofiler2",
          icon = shiny::icon("globe"),
          shiny::br(),
          
          shiny::div(
            style = "background-color: #e8f4fd; padding: 10px; border-radius: 5px; margin-bottom: 15px;",
            shiny::h5("g:Profiler Enrichment", style = "color: #2c5282 !important; margin-top: 0;"),
            shiny::p("Comprehensive functional enrichment using g:Profiler for well-supported model organisms. 
                     Includes GO terms, KEGG pathways, Reactome pathways, and more.", 
                     style = "margin-bottom: 0; color: #2c5282 !important;")
          ),
          
          # gprofiler2 results display
          shiny::conditionalPanel(
            condition = sprintf("input['%s'] == 'gprofiler2'", ns("enrichment_method_tabs")),
            
            # Direction filter for viewing results
            shiny::fluidRow(
              shiny::column(6,
                shiny::selectInput(
                  ns("gprofiler_direction_filter"),
                  "Direction:",
                  choices = list(
                    "All" = "all",
                    "Up-regulated only" = "up",
                    "Down-regulated only" = "down"
                  ),
                  selected = "all"
                )
              ),
              shiny::column(6,
                shiny::div(
                  style = "padding: 20px 0; text-align: center; color: #666;",
                  shiny::strong("Select direction to filter results")
                )
              )
            ),
            
            shiny::hr(),
            
            # [OK] NEW: Add plot display for gprofiler2
            shiny::fluidRow(
              shiny::column(12,
                shiny::h5("Enrichment Plot"),
                shiny::div(role = "group", `aria-label` = "Figure: enriched terms found by g:Profiler. The values are in the table below the figure.",
                  `aria-describedby` = ns("gprofiler_plot_about"),
                  shiny::span(class = "sr-only", shiny::textOutput(ns("gprofiler_plot_about"), inline = TRUE)),
                  shinyjqui::jqui_resizable(
                    plotly::plotlyOutput(ns("gprofiler_plot"), height = "500px", width = "100%")
                  )
                ),
                shiny::helpText(paste("Each dot is a term; larger dots are larger terms. BP: biological process, MF: molecular",
                  "function, CC: cellular component, REAC: Reactome. Terms above the dashed line pass your cutoff. Hover over",
                  "a dot for its name.")),
                shiny::br()
              )
            ),
            
            # gprofiler2 results table
            DT::DTOutput(ns("gprofiler_results_table")),
            shiny::helpText("g:Profiler gives adjusted p-values only."), # DRAFT WORDING FOR THE OWNER (G3-38)
            shiny::helpText(omicEnrichWholeTableText()),
            
            shiny::br(),
            
            # gprofiler2 summary stats
            shiny::wellPanel(
              shiny::h5("g:Profiler Enrichment Summary"),
              shiny::verbatimTextOutput(ns("gprofiler_summary_stats"))
            )
          )
        ),
    clusterprofiler =
        shiny::tabPanel(
          "clusterProfiler Analysis",
          value = "clusterprofiler",
          icon = shiny::icon("project-diagram"),
          shiny::br(),
          
          shiny::div(
            style = "background-color: #f0fff4; padding: 10px; border-radius: 5px; margin-bottom: 15px;",
            shiny::h5("clusterProfiler Enrichment", style = "color: #22543d !important; margin-top: 0;"),
            shiny::p("Custom enrichment analysis using UniProt GO annotations via clusterProfiler. 
                     Ideal for organisms not supported by g:Profiler.", 
                     style = "margin-bottom: 0; color: #22543d !important;")
          ),
          
          # clusterProfileR results display
          shiny::conditionalPanel(
            condition = sprintf("input['%s'] == 'clusterprofiler'", ns("enrichment_method_tabs")),
            
            # Direction filter for viewing results
            shiny::fluidRow(
              shiny::column(6,
                shiny::selectInput(
                  ns("clusterprofiler_direction_filter"),
                  "Direction:",
                  choices = list(
                    "All" = "all",
                    "Up-regulated only" = "up",
                    "Down-regulated only" = "down"
                  ),
                  selected = "all"
                )
              ),
              shiny::column(6,
                shiny::div(
                  style = "padding: 20px 0; text-align: center; color: #666;",
                  shiny::strong("Select direction to filter results")
                )
              )
            ),
            
            shiny::hr(),
            
            # [OK] NEW: Add plot display for clusterProfileR
            shiny::fluidRow(
              shiny::column(12,
                shiny::h5("Enrichment Plot"),
                shiny::div(role = "group", `aria-label` = "Figure: enriched terms found by clusterProfiler. The values are in the table below the figure.",
                  `aria-describedby` = ns("clusterprofiler_plot_about"),
                  shiny::span(class = "sr-only", shiny::textOutput(ns("clusterprofiler_plot_about"), inline = TRUE)),
                  shinyjqui::jqui_resizable(
                    plotly::plotlyOutput(ns("clusterprofiler_plot"), height = "500px", width = "100%")
                  )
                ),
                shiny::helpText(paste("Each dot is a Gene Ontology term; larger dots hold more of your listed proteins; the colour",
                  "shows the same value as the height. Terms above the dashed line pass your cutoff. Hover over a dot for its",
                  "name.")),
                shiny::br()
              )
            ),
            
            # clusterProfileR results table
            DT::DTOutput(ns("clusterprofiler_results_table")),
            shiny::helpText(omicEnrichWholeTableText()),
            # KIT-203: what the adjusted columns are (OD1: the kept-terms column named with its family)
            shiny::helpText(paste("p.adjust: Benjamini-Hochberg over the terms with at least one listed protein.",
              "p_adjust_family: Benjamini-Hochberg over every term of 10 to 500 tested proteins. qvalue: Storey's",
              "q-value over the terms with at least one listed protein. In the saved table, neg_log10_q is from the",
              "q-value whatever the rule.")),
            
            shiny::br(),
            
            # clusterProfileR summary stats
            shiny::wellPanel(
              shiny::h5("clusterProfiler Enrichment Summary"),
              shiny::verbatimTextOutput(ns("clusterprofiler_summary_stats"))
            )
          )
        ),
    stringdb =
        shiny::tabPanel(
          "STRING-DB Networks",
          value = "stringdb",
          icon = shiny::icon("network-wired"),
          shiny::br(),
          
          shiny::div(
            style = "background-color: #fef5e7; padding: 10px; border-radius: 5px; margin-bottom: 15px;",
            shiny::h5("STRING enrichment", style = "color: #744210 !important; margin-top: 0;"),
            # DRAFT WORDING FOR THE OWNER (A31): this tab runs nothing; STRING with a key is in the Integration module.
            shiny::p("STRING enrichment is not run on this tab. The Integration module has its own Enrichment tab; it tests a",
                     "list of features you take from a factor there, not the differential analysis results.",
                     style = "margin-bottom: 0; color: #744210 !important;")
          )
        ))
}

#' The enrichment tab's server.
#' @param id,workflow_data,experiment_paths,omic_type,experiment_label,selected_tab The tab's arguments, as
#'   `mod_prot_enrich_server`'s.
#' @param config The omic's `enrichment` group (`omicGuiConfig(<omic>)$enrichment`).
#' @return The tab's reactive values.
#' @noRd
mod_omic_enrich_server <- function(id, workflow_data, experiment_paths, omic_type, experiment_label, config,
                                   selected_tab = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    runOmicEnrichServer(input, output, session, id, workflow_data, experiment_paths, config, selected_tab, omic_type)
  })
}

#' KIT-449 (KIT-277 I09b). The notice of results that are no longer current (the owner sets the final wording).
#' @noRd
omicEnrichResultsNotCurrentNotice <- function() {
  paste("These enrichment results are out of date: the organism, the model formula, the table or the",
    "differential analysis changed after they were made, so they cannot be downloaded. Press Run Enrichment",
    "Analysis again. If it refuses, run the differential analysis again first.")
}

#' The message when an enrichment run finishes: the run covers every comparison; the selection only sets which is shown (A30).
#' @param selected The comparison on screen. @param results The run's results, one entry per comparison.
#' @noRd
omicEnrichCompletedText <- function(selected, results) {
  n <- length(results)
  paste0(if (n) sprintf("Enrichment finished for all %d comparison%s.", n, if (n == 1L) "" else "s") else "Enrichment finished.",
    " Showing: ", selected, ".")
}

#' KIT-449 (KIT-277 I09b). Whether the results the tab shows are no longer current: KIT-216's currency rule, as the Open's
#' restore applies it (`restoreWorkflowEnrichment`): analysis complete, the owner uses reference states, the head is not
#' the enrichment state itself and the store holds no current enrichment product. Another owner is never stale.
#' @noRd
omicEnrichResultsStale <- function(tab, workflowData, config) {
  if (!isTRUE(shiny::isolate(tab$analysis_complete))) return(FALSE)
  manager <- shiny::isolate(workflowData$state_manager)
  if (!usesDIAReferenceStates(manager) || identical(manager$current_state, config$state_name)) return(FALSE)
  is.null(withDIAStateScope(manager, function() diaEnrichmentProduct(manager)))
}

#' The tab's reactive values: today's 13 fields and initial values (mod_prot_enrich_observer_helpers.R:190-206 at
#' 6129b546). The run adds the display tables, the service, the product and the full results.
#' @noRd
omicEnrichTabState <- function() {
  shiny::reactiveValues(
    enrichment_results = NULL,
    contrasts_available = NULL,
    analysis_complete = FALSE,
    current_s4_object = NULL,
    da_results_data = NULL,
    gprofiler_results = NULL,
    clusterprofiler_results = NULL,
    stringdb_results = NULL,
    analysis_method = NULL,
    organism_supported = NULL,
    all_enrichment_results = list(),
    current_contrast_results = list(),
    enrichment_plots = list()
  )
}

#' The enrichment tab back to its start (`omicEnrichTabState()`'s values).
#' @noRd
restartOmicEnrichState <- function(tab, ran) {
  for (field in c("enrichment_results", "contrasts_available", "current_s4_object", "da_results_data", "gprofiler_results",
      "clusterprofiler_results", "stringdb_results", "analysis_method", "organism_supported")) tab[[field]] <- NULL
  tab$analysis_complete <- FALSE
  tab$all_enrichment_results <- tab$current_contrast_results <- tab$enrichment_plots <- list()
  ran(NULL)
  invisible(tab)
}

#' After a session load the tab lets go of what it held and takes what the session brought: its differential results,
#' and its enrichment results where it has them. The step is marked done only in that case.
#' @noRd
showOmicEnrichLoadedSession <- function(session, tab, workflowData, config, ran) {
  restartOmicEnrichState(tab, ran)
  held <- holdOmicEnrichManifest(session, tab, shiny::isolate(workflowData$da_analysis_results_list))
  manager <- shiny::isolate(workflowData$state_manager)
  brought <- held && inherits(manager, "DIAStateAdapter") && !is.null(manager$.context$snapshot$enrichment_results)
  if (brought) restoreOmicEnrichRun(tab, workflowData, config, ran)
  if (!brought) return(invisible(markOmicStepNotDone(workflowData, "enrichment_analysis")))
  # the results are shown from the session; without their files in the project Copy and the report cannot hold them
  if (length(workflowEnrichmentMissingFiles(shiny::isolate(list(state_manager = workflowData$state_manager)), "proteomics",
      manager$.context$experiment_paths$pathway_dir))) {
    shiny::showNotification(paste("The enrichment results shown come from the loaded session, but their files are not in",
      "this project's folder. Run the enrichment analysis again to include them in the copy and the report."),
      type = "warning", duration = NULL)
    return(invisible(markOmicStepNotDone(workflowData, "enrichment_analysis")))
  }
  status <- shiny::isolate(workflowData$tab_status)
  status$enrichment_analysis <- "complete"
  workflowData$tab_status <- status
  invisible(workflowData)
}

#' The restored state's enrichment results, with the cutoffs of their run.
#' @noRd
restoreOmicEnrichRun <- function(tab, workflowData, config, ran) {
  if (!restoreProtEnrichResultsFromState(tab, workflowData, config)) return(invisible(FALSE))
  # KIT-115 (A107-09): the restored run's cutoffs, when its step provenance holds them (KIT-107 D4).
  recorded <- shiny::isolate(workflowData$state_manager)$.context$snapshot$step_provenance[[config$state_name]]$values
  # KIT-203: and its significance rule; a run recorded without one used the q-value. G1-19: and its organism.
  ran(omicEnrichRestoredParameters(recorded))
  omicResultsChanged(workflowData)
  invisible(TRUE)
}

#' The parameters of a restored run, from its step provenance. A step without a species number was run under the number
#' entered, so it is described that way (`strain_rule`, S-13).
#' @noRd
omicEnrichRestoredParameters <- function(recorded) {
  c(recorded[intersect(c("up_cutoff", "down_cutoff", "q_cutoff", "correction_method"), names(recorded))],
    list(significance_rule = recorded$significance_rule %||% "qvalue"),
    if (length(recorded$taxon_id)) list(organism_taxid = format(recorded$taxon_id, scientific = FALSE, trim = TRUE),
      strain_rule = !is.null(recorded$species_taxon_id)))
}

#' The server's body: the reactive values, the method reactive, the observers and the outputs in today's order
#' (mod_prot_enrich_server.R and its setup layer at 6129b546).
#' @noRd
runOmicEnrichServer <- function(input, output, session, id, workflowData, experimentPaths, config, selectedTab,
                                omicType = "proteomics") {
  cat("=== ENRICHMENT ANALYSIS MODULE SERVER STARTED ===\n")
  cat(sprintf("Module ID: %s\n", id))

  tab <- omicEnrichTabState()
  # KIT-115 (A107-09): the cutoffs of the run whose results the tab shows (this session's Run, or the restored state's
  # provenance); NULL before either. The status text and the download describe that run, not the current inputs.
  ran <- shiny::reactiveVal(NULL)
  # G1-07, G3-01: nothing of an earlier analysis is held.
  onOmicAnalysisRestart(workflowData, function() {
    forget_run(results = TRUE)
    restartOmicEnrichState(tab, ran)
  }, "enrichment_analysis")
  shiny::observeEvent(list(workflowData$native_session_restored, workflowData$session_reloaded), {
    forget_run(results = TRUE)
    showOmicEnrichLoadedSession(session, tab, workflowData, config, ran)
  }, ignoreInit = TRUE)
  # another differential analysis: what was said of the last run is not of this one (its results become out of date)
  # results_made: the same settings again give the same list, which does not say that the analysis was repeated
  shiny::observeEvent(list(workflowData$da_analysis_results_list, workflowData$results_made), forget_run(),
    ignoreInit = TRUE, ignoreNULL = FALSE)
  supported <- shiny::reactive(config[["organism"]]$supported())
  method <- createProtEnrichCurrentAnalysisMethodReactive(input = input, enrichmentData = tab,
    supportedOrganismsFn = supported, resolveAnalysisMethodFn = config[["organism"]]$method)

  # KIT-345 (P07): the STRING-DB tab is a placeholder; it is hidden until it works.
  if (is.function(session$onFlushed)) session$onFlushed(function() tryCatch(shiny::hideTab("enrichment_method_tabs", "stringdb", session = session),
    error = function(e) NULL), once = TRUE)

  registerOmicEnrichBusObservers(session, workflowData, config)
  registerOmicEnrichSelectedContrastObserver(input, tab, workflowData, config, ran)
  if (!is.null(selectedTab)) {
    shiny::observeEvent(selectedTab(), selectOmicEnrichTab(session, selectedTab(), tab, workflowData, config),
      ignoreInit = TRUE)
  }
  shiny::observeEvent(workflowData$da_analysis_results_list, {
    cat("*** ENRICHMENT: DE results detected - updating contrasts ***\n")
    holdOmicEnrichManifest(session, tab, workflowData$da_analysis_results_list)
  }, ignoreInit = TRUE, ignoreNULL = TRUE)

  # KIT-449, and the pages' one rule for "Out of date" (`omicOutdated()`).
  stale <- shiny::reactive({
    isTRUE(tab$analysis_complete) && "enrichment" %in% omicOutdated(workflowData)
  })
  # G1-19: the organism and method of the shown results are those of their run, never of the box as it now reads.
  run_method <- function(used) omicEnrichRunMethod(used, config, supported())
  # G3-41: what the status says of a run that did not finish, until the next Run.
  unfinished <- shiny::reactiveVal(NULL)
  # The words of a run that failed or was cancelled, and with `results` the time of the results, which are gone too.
  forget_run <- function(results = FALSE) {
    unfinished(NULL)
    if (results) session$userData$omicEnrichDoneAt <- NULL
    if (isTRUE(background$cancelled)) {
      background$cancelled <- FALSE
      omicEnrichBackgroundChanged(background)
    }
  }
  held_way <- function() {
    # read as dependencies, so the sentence follows the Normalization tab
    workflowData$state_update_trigger
    workflowData$tab_status
    workflowData$ruv_correction_selected
    workflowData$ruv_run_failed
    omicEnrichHeldWay(workflowData)
  }
  registerOmicEnrichStatusOutputs(output, input, tab, method, ran, stale, run_method, unfinished,
    function() omicEnrichRecordedFastaGeneNames(workflowData, config),
    comparisonsNote = function() omicEnrichLeftOutText(workflowData$contrasts_tbl, tab$da_results_data, omicType),
    function() omicEnrichEarlierRunNote(tab, experimentPaths$pathway_dir, experimentPaths$source_dir, held_way()),
    function() omicEnrichNoDaText(experimentPaths$source_dir, held_way()))
  if (isTRUE(config$annotation_table$supported)) registerOmicEnrichAnnotationColumns(input, session)
  # KIT-418: the Run goes to a background task with a Cancel button when the application is running.
  background <- omicEnrichBackgroundState(session)
  shiny::observeEvent(input$enrichment_cancel, cancelOmicEnrich(background), ignoreInit = TRUE)
  registerOmicEnrichPage(session, output, input, tab, workflowData, config, method, ran, stale, run_method,
    unfinished, background, selectedTab,
    function() omicEnrichEarlierRunNote(tab, experimentPaths$pathway_dir, experimentPaths$source_dir, held_way()),
    function() omicEnrichNoDaText(experimentPaths$source_dir, held_way()),
    fastaGeneNames = function() omicEnrichRecordedFastaGeneNames(workflowData, config),
    folder = experimentPaths$pathway_dir)
  shiny::observeEvent(input$run_enrichment_analysis,
    runOmicEnrichAnalysis(input, tab, workflowData, experimentPaths, config, ran, session = session,
      background = background, unfinished = unfinished))
  unused <- function(service) {
    if (!isTRUE(tab$analysis_complete)) return(NULL)
    omicEnrichUnusedTabMessage(run_method(ran())$method, service)
  }
  registerOmicEnrichResultOutputs(output, input, tab, workflowData, config, unused)
  # KIT-167: the 2 x 2 counts, the unmapped download and the taxon pre-fill, only when the group offers the choice.
  if (!is.null(config$id_column$mapped)) registerReferenceMappingEnrichOutputs(input, output, session, workflowData)
  # Both downloads refuse results that are not current or not saved.
  refuse_download <- function() {
    # KIT-449 (K449P-04): checked at the click, shown, then refused.
    if (omicEnrichResultsStale(tab, workflowData, config)) {
      omicEnrichRememberNotice(session,
        shiny::showNotification(omicEnrichResultsNotCurrentNotice(), type = "warning", duration = NULL))
      stop(omicEnrichResultsNotCurrentNotice())
    }
    # A run that was not saved leaves its results on the tab; they are never paired with another run's settings.
    if (!isTRUE(tab$analysis_complete) && (!is.null(tab$gprofiler_results) || !is.null(tab$clusterprofiler_results))) {
      shiny::showNotification(omicEnrichUnsavedRunText(), type = "warning", duration = 10)
      stop(omicEnrichUnsavedRunText())
    }
  }
  # One comparison's archive: `results` is `list(gprofiler, clusterprofiler, stringdb)`.
  write_archive <- function(file, contrast, results, ...) {
    used <- ran()
    writeProtEnrichResultsDownloadArchive(file = file, selectedContrast = contrast,
      significanceRule = used$significance_rule %||% "qvalue",
      # Without a run an empty organism box leaves the method unnamed; the download is still written.
      methodInfo = run_method(used) %||% tryCatch(method(), shiny.silent.error = function(e) list()), organismTaxid = used$organism_taxid %||% input$organism_taxid,
      upCutoff = used$up_cutoff %||% input$up_cutoff, downCutoff = used$down_cutoff %||% input$down_cutoff,
      qCutoff = used$q_cutoff %||% input$q_cutoff, gprofilerResults = results$gprofiler,
      clusterprofilerResults = results$clusterprofiler, stringdbResults = results$stringdb,
      notTested = tab$enrichment_not_tested, noList = tab$enrichment_no_list, # KIT-215
      coverageShare = omicEnrichRecordedCoverageShare(workflowData, config), # KIT-432 plan 2c
      fastaGeneNames = omicEnrichRecordedFastaGeneNames(workflowData, config), # VAL-1204
      correctionMethod = used$correction_method %||% input$correction_method, # G3-37
      notRunNote = if (!isTRUE(tab$analysis_complete)) {
        omicEnrichNotRunNote(tab, experimentPaths$pathway_dir, experimentPaths$source_dir,
          omicEnrichHeldWay(workflowData))
      }, ...)
  }
  output$download_enrichment_results <- shiny::downloadHandler(
    filename = function() buildProtEnrichResultsDownloadFilename(input$selected_contrast),
    content = function(file) {
      refuse_download()
      write_archive(file, input$selected_contrast, list(gprofiler = tab$gprofiler_results,
        clusterprofiler = tab$clusterprofiler_results, stringdb = tab$stringdb_results))
    })

  output$download_all_comparisons <- shiny::downloadHandler(
    filename = function() buildProtEnrichResultsDownloadFilename("all_comparisons"),
    content = function(file) {
      refuse_download()
      made_with <- omicEnrichRunContrasts(tab, workflowData)
      comparisons <- as.character(made_with$friendly_names)
      # Without a differential analysis there is no comparison: the zip holds the summary that says so.
      if (!length(comparisons)) return(write_archive(file, "none", list()))
      writeOmicEnrichAllComparisons(file, comparisons, tab$all_enrichment_results, made_with, write_archive)
    })

  tab
}

#' One zip with a folder per comparison, each holding what the download of that comparison holds.
#' @param file The zip to write.
#' @param comparisons The comparisons' names as the selector shows them.
#' @param all_results The run's results by comparison (`tab$all_enrichment_results`).
#' @param contrasts_tbl The contrasts table (`resolveProtEnrichContrastsTable`).
#' @param write_archive `function(file, contrast, results, zipFn, tempDir)` writing one comparison's files.
#' @noRd
writeOmicEnrichAllComparisons <- function(file, comparisons, all_results, contrasts_tbl, write_archive) {
  root <- tempfile("enrichment_all_")
  dir.create(root)
  on.exit(unlink(path.expand(root), recursive = TRUE, expand = FALSE), add = TRUE)
  folders <- make.unique(gsub("[^A-Za-z0-9_.-]", "_", comparisons), sep = "_")
  for (i in seq_along(comparisons)) {
    folder <- file.path(root, folders[[i]])
    scratch <- tempfile("enrichment_one_")
    dir.create(folder)
    dir.create(scratch)
    shown <- resolveProtEnrichSelectedContrastResults(comparisons[[i]], all_results, contrasts_tbl)
    results <- if (shown$found) list(gprofiler = shown$gprofilerResults, clusterprofiler = shown$clusterprofilerResults,
      stringdb = shown$stringdbResults) else list()
    # The files are copied into the comparison's folder instead of being zipped on their own.
    write_archive(folder, comparisons[[i]], results, tempDir = scratch,
      zipFn = function(zipfile, files, flags) file.copy(files, zipfile))
    unlink(path.expand(scratch), recursive = TRUE, expand = FALSE)
  }
  zip::zipr(zipfile = file, files = file.path(root, folders))
}

#' KIT-432 (plan 2c): the annotated share of each comparison as the run's step recorded it (`enrichment_coverage_share`
#' outcome), for the download summary; NULL when the state, the record or the outcome is absent (a run before the rule,
#' a g:Profiler run).
#' @noRd
omicEnrichRecordedCoverageShare <- function(workflowData, config) {
  tryCatch({
    manager <- workflowData$state_manager
    reference <- getWorkflowStateReference(manager, config$state_name)
    if (is.null(reference)) return(NULL)
    readComponentMetadata(manager, reference)$config$outcomes$enrichment_coverage_share
  }, error = function(e) {
    logger::log_warn(logger::skip_formatter(paste("The enrichment's annotated share could not be read:",
      conditionMessage(e))))
    NULL
  })
}

#' VAL-1204: the gene names taken from the FASTA as the run's step recorded them (`enrichment_fasta_gene_names` outcome),
#' for the download summary; NULL when the state, the record or the outcome is absent.
#' @noRd
omicEnrichRecordedFastaGeneNames <- function(workflowData, config) {
  tryCatch({
    manager <- workflowData$state_manager
    reference <- getWorkflowStateReference(manager, config$state_name)
    if (is.null(reference)) return(NULL)
    readComponentMetadata(manager, reference)$config$outcomes$enrichment_fasta_gene_names
  }, error = function(e) {
    logger::log_warn(logger::skip_formatter(paste("The enrichment's FASTA gene-name count could not be read:",
      conditionMessage(e))))
    NULL
  })
}

# ------------------------------------------------------------------------------------------------
# The observers.
# ------------------------------------------------------------------------------------------------

#' The taxon prefill from the bus and, when the omic filters by organism, the mixed-species observer that switches the
#' filter on (mod_prot_enrich_registration_helpers.R:81-153 at 6129b546).
#' @noRd
registerOmicEnrichBusObservers <- function(session, workflowData, config) {
  # VAL-1263: the number as typed, for a Save that needs one after an import without it (`protDesignLookupTaxon`).
  shiny::observeEvent(session$input$organism_taxid, workflowData$taxon_id_entered <- session$input$organism_taxid,
    ignoreInit = FALSE)
  # VAL-1263: a box with no start value of its own follows the project also when the project holds no number.
  blank <- !nzchar(config$taxon$default %||% "")
  filled <- new.env(parent = emptyenv()) # the number the page last put in the box: any other was typed by hand
  filled$value <- ""
  number <- function(x) if (protOrganismTaxonUnset(x)) "" else format(as.numeric(x), scientific = FALSE, trim = TRUE)
  prefill <- function(only_if_different = FALSE) {
    taxon <- shiny::isolate(workflowData[[config$taxon$prefill_from]])
    value <- if (protOrganismTaxonUnset(taxon)) "" else taxon
    held <- trimws(as.character(shiny::isolate(session$input$organism_taxid) %||% ""))
    filled$value <- as.character(value)
    if (only_if_different && identical(held, as.character(value))) return(invisible(NULL))
    shiny::updateTextInput(session, "organism_taxid", value = value)
  }
  shiny::observeEvent(workflowData[[config$taxon$prefill_from]], {
    none <- is.null(workflowData[[config$taxon$prefill_from]])
    if (!none || blank) prefill(only_if_different = none)
  }, ignoreInit = TRUE, ignoreNULL = FALSE)
  if (blank) {
    # a number typed for one import or project is not the next one's, though both hold none
    # first of the observers of a load: the box and `filled` still hold what was there before it
    shiny::observeEvent(list(workflowData$native_session_restored, workflowData$session_reloaded), {
      typed <- trimws(as.character(session$input$organism_taxid %||% ""))
      new <- number(workflowData[[config$taxon$prefill_from]])
      if (nzchar(typed) && !identical(typed, filled$value) && !identical(typed, new)) {
        addToOmicSessionLoadedNotice(session, sprintf("The organism number you had typed on the Enrichment page (%s) %s",
          typed, if (nzchar(new)) sprintf("was replaced by the loaded session's: the box now shows %s.", new) else
            "was not kept: the loaded session holds none, so the box is empty.")) # DRAFT
      }
      prefill(only_if_different = TRUE)
    }, ignoreInit = TRUE, priority = 10)
    seen <- new.env(parent = emptyenv())
    shiny::observeEvent(workflowData$processing_log$setup_import$timestamp, {
      stamp <- workflowData$processing_log$setup_import$timestamp
      if (identical(stamp, seen$stamp)) return(invisible(NULL))
      seen$stamp <- stamp
      prefill(only_if_different = TRUE)
    })
  }
  if (is.null(config$organism_filter)) return(invisible(NULL))
  shiny::observeEvent(workflowData[[config$organism_filter$mixed_species_from]], {
    mixed <- workflowData[[config$organism_filter$mixed_species_from]]
    if (!is.null(mixed) && isTRUE(mixed$enabled)) {
      shiny::updateCheckboxInput(session, "enable_organism_filter", value = TRUE)
      cat("*** ENRICHMENT: Auto-enabled organism filter (mixed species FASTA detected at import) ***\n")
      shiny::showNotification(sprintf("Multi-species FASTA detected. Filtering to %s enabled.", mixed$selected_organism),
        type = "message", duration = 5)
    }
  }, ignoreInit = TRUE, ignoreNULL = TRUE)
}

#' The selected contrast: after an Open the results are restored from the completed state on first use (KIT-024,
#' F107-02); then the contrast's results are shown (mod_prot_enrich_registration_helpers.R:580-671 at 6129b546).
#' @noRd
registerOmicEnrichSelectedContrastObserver <- function(input, tab, workflowData, config, ran = function(...) NULL) {
  shiny::observe({
    shiny::req(input$selected_contrast)
    restoreOmicEnrichRun(tab, workflowData, config, ran)
    shiny::req(tab$analysis_complete)
    shiny::req(tab$all_enrichment_results)
    cat(sprintf("*** CONTRAST CHANGED: User selected '%s' ***\n", input$selected_contrast))
    shown <- resolveProtEnrichSelectedContrastResults(input$selected_contrast, tab$all_enrichment_results,
      omicEnrichRunContrasts(tab, workflowData))
    showOmicEnrichContrast(tab, shown)
  })
}

#' Show one contrast's results (`resolveProtEnrichSelectedContrastResults`), or clear them when it has none.
#' @noRd
showOmicEnrichContrast <- function(tab, shown) {
  tab$gprofiler_results <- if (shown$found) shown$gprofilerResults
  tab$clusterprofiler_results <- if (shown$found) shown$clusterprofilerResults
  tab$stringdb_results <- if (shown$found) shown$stringdbResults
  tab$gprofiler_results_table <- if (shown$found) shown$gprofilerResultsTable
  tab$clusterprofiler_results_table <- if (shown$found) shown$clusterprofilerResultsTable
  invisible(shown)
}

#' The DA result manifest as the tab holds it (its source reference, the manifest, the contrasts), and the contrast
#' selector's choices. Anything else is not a DA result the tab can use (D7): nothing is held.
#' @return TRUE when a manifest was held.
#' @noRd
holdOmicEnrichManifest <- function(session, tab, references) {
  if (!isDIAResultManifest(references)) return(FALSE)
  tab$current_s4_object <- references$source
  tab$da_results_data <- references
  tab$contrasts_available <- references$contrasts$friendly_names
  shiny::updateSelectInput(session, "selected_contrast", choices = omicEnrichManifestChoices(references))
  TRUE
}

#' The contrast selector's choices for a DA result manifest: its contrasts' friendly names.
#' @noRd
omicEnrichManifestChoices <- function(manifest) {
  stats::setNames(manifest$contrasts$friendly_names, omicEnrichShownName(manifest$contrasts$friendly_names))
}

#' The shell selected a tab (mod_prot_enrich_registration_helpers.R:308-488 at 6129b546, the manifest branch): the
#' enrichment tab holds the DA manifest, or warns when the owner has no DA results yet. The legacy non-manifest
#' initialisation and its "invalid state" warning are retired (D7).
#' @noRd
selectOmicEnrichTab <- function(session, selected, tab, workflowData, config) {
  if (is.null(selected) || selected != config$tab_value) {
  } else if (holdOmicEnrichManifest(session, tab, workflowData$da_analysis_results_list)) {
    return(invisible(TRUE))
  } else if (is.null(workflowData$state_manager)) {
    cat("*** workflow_data$state_manager is NULL - cannot check state ***\n")
  } else if (is.null(workflowData$da_analysis_results_list)) {
    cat("*** No DE analysis results found. User needs to complete differential expression analysis first. ***\n")
    shiny::showNotification("Please complete the differential abundance analysis before accessing enrichment analysis.",
      type = "warning", duration = 5)
  }
  invisible(FALSE)
}

#' KIT-216 item 13: whether the DA manifest the tab holds is still the bus's and, on a reference-state owner, the head
#' table's current DA (its source is the head state's reference and it is the head's DA manifest), the currency rule of
#' `diaEnrichmentProduct`. A read error refuses.
#' @noRd
omicEnrichManifestCurrent <- function(workflowData, held) {
  bus <- workflowData$da_analysis_results_list
  if (!isDIAResultManifest(bus) || !isDIAResultManifest(held) || !identical(bus$source, held$source)) return(FALSE)
  manager <- workflowData$state_manager
  if (!usesDIAReferenceStates(manager)) return(TRUE)
  tryCatch(withWorkflowStateScope(manager, function() {
    snapshot <- manager$.context$snapshot
    head <- getDIACurrentReference(manager)
    !is.null(head) && identical(held$source$entity_id, head$entity_id) && isSavedWorkflowReference(snapshot$da_results) &&
      identical(resolveDIAStateValue(manager$.context, snapshot$da_results)$source, held$source)
  }), error = function(e) {
    logger::log_warn(logger::skip_formatter(paste("The enrichment's DA could not be read:", conditionMessage(e))))
    FALSE
  })
}

#' Show a notice of a run and remember it, so that the next run can take it away (G3-36). A success notice leaves by
#' itself; a warning or an error stays until the next run when its caller gives no duration.
#' @param session The tab's session, or NULL (the notice is then not remembered). @param ... `shiny::showNotification`'s.
#' @noRd
omicEnrichRememberNotice <- function(session, id) {
  force(id) # the notice is shown also when there is no session to remember it in
  if (is.null(session) || !is.character(id)) return(invisible(NULL))
  session$userData$omicEnrichNotices <- c(session$userData$omicEnrichNotices, id)
  invisible(NULL)
}

#' How long a notice stays: as asked; a success notice with no duration leaves after 10 seconds.
#' @noRd
omicEnrichNoticeDuration <- function(type, duration) if (identical(type, "message")) duration %||% 10 else duration

#' Take away the notices of the run before (G3-36).
#' @noRd
omicEnrichClearNotices <- function(session) {
  if (is.null(session)) return(invisible(NULL))
  for (id in unique(session$userData$omicEnrichNotices)) shiny::removeNotification(id)
  session$userData$omicEnrichNotices <- NULL
  invisible(NULL)
}

#' The Run (mod_prot_enrich_observer_helpers.R:1-162 at 6129b546, the manifest path): the working notice, the core's run
#' on the manifest the tab holds, inside the progress, then the tab's values from the core's returned list and the
#' completion notice; on failure the error notice. The tab keeps its manifest (F107-01); the source reference is held
#' after the run, as today's `on.exit` held it. A DA table missing at the Run is refused (F107-03).
#' GUI audit R3, A107-08: the completion notice is shown only when the run's state was committed; when the commit
#' failed the core has shown its warning, the tab holds the results and is not marked complete.
#' @noRd
runOmicEnrichAnalysis <- function(input, tab, workflowData, experimentPaths, config, ran = function(...) NULL,
                                  session = NULL, background = NULL, unfinished = function(...) NULL) {
  # KIT-418: a run in progress is not started twice (the Run button is disabled; this is the guard behind it).
  if (!is.null(background) && isTRUE(background$active)) return(invisible(FALSE))
  if (workflowPressRefused()) return(invisible(FALSE))
  cat("=== STARTING ENRICHMENT ANALYSIS ===\n")
  if (is.null(tab$da_results_data)) { # never a silent Run
    omicEnrichRememberNotice(session, shiny::showNotification(
      omicEnrichNoDaText(experimentPaths$source_dir, omicEnrichHeldWay(workflowData)),
      type = "warning", duration = 10))
    return(invisible(FALSE))
  }
  shiny::req(input$selected_contrast)
  omicEnrichClearNotices(session) # G3-36: the notices of the run before are no longer about anything
  unfinished(NULL)
  if (!nzchar(trimws(input$organism_taxid %||% ""))) {
    # KIT-116 (AX-11): the Run stops before anything is written, as since KIT-107, and now says why.
    shiny::showNotification("Enter the organism's taxonomy ID before running the enrichment analysis.",
      type = "warning", duration = 8)
    return(invisible(FALSE))
  }
  # KIT-432 fold-in 1 (M1): "My own file" without a chosen file is refused, never run silently on UniProt.
  if (isTRUE(config$annotation_table$supported) && identical(input$annotation_source, "file") &&
      (is.null(input$annotation_file) || !nrow(input$annotation_file))) {
    shiny::showNotification("Choose your annotation file, or select UniProt (default).", type = "warning") # DRAFT
    return(invisible(FALSE))
  }
  # G1-18: a negative cutoff is refused before the run, in its own words; the box is left as typed.
  refused <- tryCatch({
    checkEnrichmentCutoffs(input$up_cutoff, input$down_cutoff)
    NULL
  }, workflow_enrichment_input = conditionMessage)
  if (!is.null(refused)) {
    shiny::showNotification(refused, type = "warning", duration = 10)
    return(invisible(FALSE))
  }
  # KIT-216 item 13 (KIT-212 F3): the tab keeps its DA manifest after the DA tab clears it; the Run is refused when that
  # manifest is no longer the current DA of the head's table.
  if (!omicEnrichManifestCurrent(workflowData, tab$da_results_data)) {
    omicEnrichRememberNotice(session,
      shiny::showNotification(protSessionAfterEnrichmentTexts()$enrichment_da_stale, type = "warning", duration = NULL))
    return(invisible(FALSE))
  }
  parameters <- c(list(selected_contrast = input$selected_contrast, organism_taxid = input$organism_taxid,
    up_cutoff = input$up_cutoff, down_cutoff = input$down_cutoff, q_cutoff = input$q_cutoff,
    correction_method = input$correction_method, enable_organism_filter = input$enable_organism_filter,
    significance_rule = input$significance_rule %||% enrichmentSignificanceShipped), # KIT-203
    if (!is.null(config$id_column$mapped)) list(id_source = input$id_source),
    omicEnrichAnnotationTableParameter(input, config)) # KIT-432 B3
  if (!is.null(background) && !is.null(session) && omicEnrichBackgroundRoute()) {
    return(invisible(startOmicEnrichBackground(session, background, tab, workflowData, experimentPaths, config,
      parameters, ran, unfinished)))
  }
  shiny::showNotification("Running enrichment analysis...", id = "enrichment_working", duration = NULL)
  completed <- tryCatch({
    run <- shiny::withProgress(message = "Running enrichment analysis...", value = 0,
      holdOmicEnrichRun(tab, runWorkflowEnrichment(workflowData, config, tab$da_results_data,
        parameters = parameters,
        paths = experimentPaths,
        notify = function(message, type, duration) omicEnrichRememberNotice(session,
          shiny::showNotification(message, type = type, duration = omicEnrichNoticeDuration(type, duration))),
        progress = function(value, detail) shiny::incProgress(value, detail = detail),
        refuse_missing_da = TRUE)))
    isTRUE(run$saved$saved)
  }, error = function(e) {
    message(sprintf("*** ERROR in enrichment analysis: %s", e$message))
    cat(sprintf("*** ERROR in enrichment analysis: %s ***\n", e$message))
    omicEnrichRememberNotice(session,
      shiny::showNotification(omicEnrichErrorNotice(e$message), type = "error", duration = NULL))
    unfinished(omicEnrichUnfinishedText(e)) # G3-41
    FALSE
  })
  # The tab holds the source reference after the run, success or failure (the start commit's `on.exit`).
  tab$current_s4_object <- tab$da_results_data$source
  if (completed) {
    omicEnrichNoteTime(session, "omicEnrichDoneAt")
    ran(parameters) # KIT-115 (A107-09)
    omicResultsChanged(workflowData)
    shiny::showNotification(omicEnrichCompletedText(input$selected_contrast, tab$all_enrichment_results),
      type = "message", duration = 5)
    cat("=== ENRICHMENT ANALYSIS COMPLETED ===\n")
  }
  shiny::removeNotification("enrichment_working")
  invisible(completed)
}

#' The tab's values from the core's returned list (`runWorkflowEnrichment`), as the start commit's run wrote them.
#' @noRd
holdOmicEnrichRun <- function(tab, run) {
  if (!is.null(run$annotation_match)) tab$annotation_match_results <- run$annotation_match
  tab$enrichment_service <- run$service
  tab$enrichment_product <- run$reference
  tab$all_enrichment_results <- run$contrasts
  if (run$selected$found) showOmicEnrichContrast(tab, run$selected)
  tab$enrichment_results_full <- run$results
  tab$analysis_complete <- isTRUE(run$saved$saved) # A107-08: complete means committed
  tab$analysis_method <- run$method$method
  tab$organism_supported <- run$method$supported
  holdOmicEnrichOptionalFields(tab, run) # KIT-215
  invisible(run)
}

#' The lists not tested and the directions with no list (KIT-215, VAL-170), held beside `enrichment_results_full`:
#' each field is assigned when the run, or the restored record, has it, and set to NULL only when the tab already holds
#' the field, so a session that never had such a list keeps the tab's other fields only.
#' @param tab The tab's reactive values.
#' @param source The run (`runWorkflowEnrichment`) or the restored record (`restoreWorkflowEnrichment`).
#' @noRd
holdOmicEnrichOptionalFields <- function(tab, source) {
  held <- shiny::isolate(names(tab))
  fields <- c(not_tested = "enrichment_not_tested", no_list = "enrichment_no_list",
    small_list = "enrichment_small_list") # KIT-429
  for (name in names(fields)) {
    value <- source[[name]]
    if (!is.null(value) || fields[[name]] %in% held) tab[[fields[[name]]]] <- value
  }
  invisible(tab)
}

# ------------------------------------------------------------------------------------------------
# The outputs.
# ------------------------------------------------------------------------------------------------

#' DRAFT wording (the owner sets it): the status after a run that g:Profiler did not answer (G3-41).
#' @noRd
omicEnrichUnreachableText <- function() {
  paste("Not finished: g:Profiler did not answer or could not be reached, so nothing was saved. Check the connection or",
    "try again later. Your settings are kept.")
}

#' The status line on the gene names taken from the FASTA file (G3-36; DRAFT), for the shown comparison; NULL when the
#' run recorded no count or none came from the file.
#' @param recorded The step's `enrichment_fasta_gene_names` outcome. @param selectedContrast The shown comparison.
#' @noRd
omicEnrichFastaStatusLine <- function(recorded, selectedContrast) {
  if (!is.character(recorded) || length(recorded) != 1L || is.na(recorded)) return(NULL)
  entries <- strsplit(recorded, "; ", fixed = TRUE)[[1L]]
  entry <- entries[startsWith(entries, paste0(selectedContrast, ": "))]
  if (!length(entry)) return(NULL)
  found <- regmatches(entry[[1L]], regexec("background ([0-9]+) of ([0-9]+)$", entry[[1L]]))[[1L]]
  if (length(found) != 3L || as.integer(found[[2L]]) == 0L) return(NULL)
  sprintf("Gene names tested in this comparison: %s. Of these, %s came from the FASTA file.", found[[3L]], found[[2L]])
}

#' The method information of the run whose results the tab shows (G1-19), from that run's taxonomy ID; NULL before a run.
#' @param used The run's parameters (`ran()`). @param config The omic's `enrichment` group. @param supported g:Profiler's
#'   organisms.
#' @noRd
omicEnrichRunMethod <- function(used, config, supported) {
  if (is.null(used$organism_taxid)) return(NULL)
  if (isFALSE(used$strain_rule)) withr::local_options(MultiScholaR.enrichment_strain_species = "strain")
  config[["organism"]]$method(organismTaxid = used$organism_taxid, supportedOrganisms = supported)$methodInfo
}

#' DRAFT wording (the owner sets it): the line shown while the organism box no longer holds the run's taxonomy ID.
#' @noRd
omicEnrichOrganismChangedNotice <- function() {
  "You changed the organism after this run. Press 'Run Enrichment Analysis' to use it."
}

#' DRAFT wording: the line shown while the cutoff boxes no longer hold the run's cutoffs. True also after a session
#' load, where nobody changed them.
#' @noRd
omicEnrichCutoffsChangedNotice <- function() {
  "The cutoffs on the page are not those of this run. Press 'Run Enrichment Analysis' to use them."
}

#' The method, contrasts and status texts (mod_prot_enrich_registration_helpers.R at 6129b546).
#' @noRd
registerOmicEnrichStatusOutputs <- function(output, input, tab, method, ran = function(...) NULL,
                                            stale = function() FALSE, runMethod = function(used) NULL,
                                            unfinished = function() NULL, fastaGeneNames = function() NULL,
                                            earlierRun = function() NULL, noDa = function() NULL,
                                            comparisonsNote = function() NULL) {
  # a number that cannot be read is said in a sentence, not as R's error
  output$analysis_method_display <- shiny::renderText({
    chosen <- tryCatch(method(), shiny.silent.error = function(e) stop(e), error = function(e) conditionMessage(e))
    if (is.character(chosen)) return("No tool is chosen: the organism must be a positive whole NCBI taxonomy number.")
    omicEnrichPlainWords(formatProtEnrichAnalysisMethodText(chosen))
  })
  output$contrasts_display <- shiny::renderText(formatProtEnrichContrastsText(tab$contrasts_available))
  output$enrichment_status <- shiny::renderText({
    used <- ran() # KIT-115 (A107-09)
    text <- formatProtEnrichStatusText(analysisComplete = tab$analysis_complete,
      methodInfo = if (tab$analysis_complete) runMethod(used) %||% method(), selectedContrast = input$selected_contrast,
      upCutoff = used$up_cutoff %||% input$up_cutoff, downCutoff = used$down_cutoff %||% input$down_cutoff,
      qCutoff = used$q_cutoff %||% input$q_cutoff,
      gprofilerResults = tab$gprofiler_results, clusterprofilerResults = tab$clusterprofiler_results,
      stringdbResults = tab$stringdb_results,
      significanceRule = used$significance_rule %||% "qvalue",
      notTested = tab$enrichment_not_tested, noList = tab$enrichment_no_list, # KIT-203: the run's rule, never the selector's
      correctionMethod = used$correction_method %||% input$correction_method)
    if (isTRUE(tab$analysis_complete)) { # G3-36: a line in the status box, not a notice
      text <- paste(c(text, omicEnrichFastaStatusLine(fastaGeneNames(), input$selected_contrast)), collapse = "\n\n")
    }
    if (!is.null(unfinished())) { # G3-41
      text <- if (isTRUE(tab$analysis_complete)) {
        paste(unfinished(), "The result below is from the earlier run.", text, sep = "\n\n")
      } else unfinished()
    } else if (!is.null(note <- earlierRun())) {
      # Without a differential analysis the note says what to do; the steps of a ready page would not apply.
      text <- if (is.null(tab$da_results_data)) note else paste(note, text, sep = "\n\n")
    } else if (is.null(tab$da_results_data) && !isTRUE(tab$analysis_complete)) {
      text <- noDa() %||% text
    }
    if (isTRUE(tab$analysis_complete) && !is.null(used$organism_taxid) &&
        !identical(trimws(input$organism_taxid %||% ""), trimws(used$organism_taxid))) {
      text <- paste(omicEnrichOrganismChangedNotice(), text, sep = "\n\n")
    }
    text <- paste(c(comparisonsNote(), text), collapse = "\n\n")
    # KIT-449 (KIT-277 I09b): results that are no longer current are not presented as current.
    omicEnrichPlainWords(if (isTRUE(stale())) paste(omicEnrichResultsNotCurrentNotice(), text, sep = "\n\n") else text)
  })
  invisible(output)
}

#' DRAFT wording: the comparisons saved on Design that enrichment leaves out, and why: the model could not test them, or
#' they were saved after the differential analysis. Enrichment runs on the comparisons that analysis tested.
#' @param saved The contrasts table saved on Design, or NULL. @param manifest The differential analysis' manifest.
#' @param omic The omic type: its own Run button and page name are written.
#' @return One line for each comparison left out, or NULL.
#' @noRd
omicEnrichLeftOutText <- function(saved, manifest, omic = "proteomics") {
  tested <- manifest$contrasts
  if (!is.data.frame(tested) || !is.data.frame(saved) || !nrow(saved)) return(NULL)
  saved <- normaliseProtDaContrastsTable(saved)
  left <- saved[!saved$contrasts %in% tested$contrasts, , drop = FALSE]
  if (!nrow(left)) return(NULL)
  # in the model's record of an accepted manifest, at the top of one not yet accepted
  refused <- c(manifest$not_estimable, manifest$model$not_estimable)
  reasons <- stats::setNames(vapply(refused, function(item) as.character(item$reason), ""),
    vapply(refused, function(item) as.character(item$comparison), ""))
  lines <- vapply(as.character(left$friendly_names), function(name) {
    if (name %in% names(reasons)) {
      sprintf("Not included: %s. The model cannot test it: %s.", name, reasons[[name]])
    } else {
      sprintf("Not included: %s. It has not been analysed yet: press '%s' on the %s tab to include it.", name,
        omicDaRunLabel(omicGuiConfig(omic)$da), omicPageNames(omic)[["differential"]])
    }
  }, "")
  paste(lines, collapse = "\n")
}

#' DRAFT wording: a download asked for while the results on the tab are of a run that was not saved.
#' @noRd
omicEnrichUnsavedRunText <- function() {
  "The last run was not saved, so its results cannot be downloaded. Press 'Run Enrichment Analysis' again."
}

#' DRAFT wording (G1-27): the table's buttons save one page; where the whole table is.
#' @noRd
omicEnrichWholeTableText <- function() {
  paste("The Copy, CSV and Excel buttons save the page on screen. 'Download results for this comparison (.zip)' has every",
    "row, in both directions.")
}

#' DRAFT wording: what is missing when the tab holds no differential analysis, and the shortest way to one. A project
#' that saved its normalised data needs no earlier step again: 'Load Filtered Session' brings that data back. A session
#' that holds the normalised table needs no load (`held_way`, from `omicEnrichHeldWay()`).
#' @noRd
omicEnrichNoDaText <- function(source_dir = NULL, held_way = NULL) {
  saved <- length(source_dir) && any(file.exists(file.path(source_dir,
    c("filtered_session_latest.json", "filtered_session_data_latest.rds"))))
  way <- if (!is.null(held_way)) {
    held_way
  } else if (saved) {
    paste("On the Differential abundance tab, press 'Load Filtered Session', and if no results appear there,",
      "'Run differential abundance'. Loading brings the data back as saved at the last export from the Normalisation tab,",
      "without changes made since. If loading stops with an error, run the analysis again from the import.")
  } else "Run the analysis up to the differential analysis (Differential abundance tab)."
  paste("There is no differential analysis to test yet, so 'Run Enrichment Analysis' is off.", way,
    "Then come back to this tab and press 'Run Enrichment Analysis'.")
}

#' DRAFT wording: the way to a differential analysis in a session that holds the normalised table. What the
#' differential analysis tab would refuse to run on is named first, by the conditions of its own Run button
#' (`omicDaPluginRunBlocker()`; a step that is running is left out, as it ends by itself): no sample left, the
#' correlation filter neither applied nor skipped, the RUV-III covariates of DIA with limpa failed or not computed.
#' @return The text, or NULL when the session holds no normalised table.
#' @noRd
omicEnrichHeldWay <- function(workflowData) {
  manager <- tryCatch(shiny::isolate(workflowData$state_manager), error = function(e) NULL)
  if (!isTRUE(tryCatch(manager$current_state %in% c("ruv_covariates", "normalized", "ruv_corrected",
    "correlation_filtered"), error = function(e) FALSE))) return(NULL)
  run <- "press 'Run differential abundance' on the Differential abundance tab."
  empty <- protDaNoSamplesText(manager)
  if (!is.null(empty)) return(paste(empty, "After that,", run))
  correlation <- protDaCorrelationPending(manager)
  failed <- protNormRuvFailed(workflowData)
  ruv <- failed || protNormRuvPendingForDa(workflowData)
  if (!correlation && !ruv) return("On the Differential abundance tab, press 'Run differential abundance'.")
  steps <- c(
    if (correlation) "press 'Apply Correlation Filter' or 'Skip the correlation filter (keep all samples)'",
    if (failed) {
      paste0("press 'Compute RUV-III Covariates' again (with other settings if needed), or choose ",
        protNormNoRuvPhrase(), " and press 'Compute RUV-III Covariates' to confirm that you go on without the correction")
    } else if (ruv) paste0("press 'Compute RUV-III Covariates', or choose ", protNormNoRuvPhrase()))
  paste0(if (failed) "The RUV-III step did not run. ", "First, on the Normalisation tab, ",
    paste(steps, collapse = "; then "), ". After that, ", run)
}

#' DRAFT wording: what a download made before any finished run says, with the next step when there is no differential
#' analysis, whether or not the project folder holds tables of an earlier run.
#' @noRd
omicEnrichNotRunNote <- function(tab, pathway_dir, source_dir = NULL, held_way = NULL) {
  earlier <- omicEnrichEarlierRunNote(tab, pathway_dir, source_dir, held_way)
  paste(c("No enrichment analysis has finished on this page, so there are no results to download.",
    earlier %||% if (is.null(tab$da_results_data)) omicEnrichNoDaText(source_dir, held_way)), collapse = "\n")
}

#' What the page says when it shows no results and the project folder holds result tables of an earlier run (a project
#' opened again): where they are, and how to see results here. NULL otherwise. DRAFT wording.
#' @noRd
omicEnrichEarlierRunNote <- function(tab, pathway_dir, source_dir = NULL, held_way = NULL) {
  shown <- isTRUE(tab$analysis_complete) || !is.null(tab$gprofiler_results) || !is.null(tab$clusterprofiler_results)
  if (shown || !length(pathway_dir) ||
      !length(list.files(pathway_dir, pattern = "_enrichment_results[.]tsv$"))) return(NULL)
  # A project opened again holds no differential analysis yet, and the Run needs one.
  again <- if (is.null(tab$da_results_data)) {
    omicEnrichNoDaText(source_dir, held_way)
  } else "Press 'Run Enrichment Analysis' to run again and see results here."
  paste0("The result tables of an earlier enrichment run are in the project folder: ", pathway_dir,
    "\nThey are not shown on this page. ", again)
}

#' Each configured service's table and summary, then its plot (the STRING-DB placeholder's plot last), in today's order.
#' The reactive reads are passed as accessors and read inside the render expressions (KIT-064, roar BUG-08).
#' @noRd
registerOmicEnrichResultOutputs <- function(output, input, tab, workflowData, config, unused = function(service) NULL) {
  services <- config$services
  if ("gprofiler2" %in% services) {
    output$gprofiler_results_table <- renderProtEnrichGprofilerResultsTable(
      gprofilerResults = function() tab$gprofiler_results,
      directionFilter = function() input$gprofiler_direction_filter,
      gprofilerResultsTable = function() tab$gprofiler_results_table,
      emptyMessage = function() omicEnrichEmptyTabMessage(tab, "gprofiler2"),
      unusedMessage = function() unused("gprofiler2"))
    output$gprofiler_summary_stats <- shiny::renderText(formatProtEnrichGprofilerSummaryText(
      gprofilerResults = tab$gprofiler_results, directionFilter = input$gprofiler_direction_filter,
      notTested = tab$enrichment_not_tested, noList = tab$enrichment_no_list,
      selectedContrast = input$selected_contrast, smallList = tab$enrichment_small_list)) # KIT-215, KIT-429
  }
  if ("clusterprofiler" %in% services) {
    output$clusterprofiler_results_table <- renderProtEnrichClusterProfilerResultsTable(
      clusterprofilerResults = function() tab$clusterprofiler_results,
      directionFilter = function() input$clusterprofiler_direction_filter,
      clusterprofilerResultsTable = function() tab$clusterprofiler_results_table,
      emptyMessage = function() omicEnrichEmptyTabMessage(tab, "clusterprofiler"),
      unusedMessage = function() unused("clusterprofiler"))
    output$clusterprofiler_summary_stats <- shiny::renderText(formatProtEnrichClusterProfilerSummaryText(
      clusterprofilerResults = tab$clusterprofiler_results, directionFilter = input$clusterprofiler_direction_filter,
      notTested = tab$enrichment_not_tested, noList = tab$enrichment_no_list,
      selectedContrast = input$selected_contrast, smallList = tab$enrichment_small_list)) # KIT-215, KIT-429
  }
  raw_contrast <- createProtEnrichRawContrastNameReactive(input = input, workflowData = workflowData)
  if ("gprofiler2" %in% services) {
    output$gprofiler_plot <- renderProtEnrichGprofilerPlot(
      analysisComplete = function() tab$analysis_complete,
      enrichmentResultsFull = function() tab$enrichment_results_full,
      rawContrast = raw_contrast,
      directionFilter = function() input$gprofiler_direction_filter,
      notTested = function() tab$enrichment_not_tested, # KIT-215
      unusedMessage = function() unused("gprofiler2"))
  }
  if ("clusterprofiler" %in% services) {
    output$clusterprofiler_plot <- renderProtEnrichClusterProfilerPlot(
      analysisComplete = function() tab$analysis_complete,
      enrichmentResultsFull = function() tab$enrichment_results_full,
      rawContrast = raw_contrast,
      directionFilter = function() input$clusterprofiler_direction_filter,
      notTested = function() tab$enrichment_not_tested, # KIT-215
      unusedMessage = function() unused("clusterprofiler"))
  }
  invisible(output)
}

#' The user's annotation file as a run parameter: only when the group offers the choice and "My own file" is selected
#' with a file chosen (KIT-432 B3); the file's own name is kept for the record (B4), the path is the upload's.
#' @noRd
omicEnrichAnnotationTableParameter <- function(input, config) {
  if (!isTRUE(config$annotation_table$supported) || !identical(input$annotation_source, "file")) return(NULL)
  file <- input$annotation_file
  if (is.null(file) || !nrow(file)) return(NULL)
  list(annotation_table = list(path = file$datapath[[1L]], name = file$name[[1L]],
    id_column = input$annotation_id_column, go_column = input$annotation_go_column))
}

#' The two column pickers follow the chosen file: its header names, the identifier column and the first GO-like column
#' preselected; an unreadable file leaves them empty and the Run refuses it with its reason.
#' @noRd
registerOmicEnrichAnnotationColumns <- function(input, session) {
  shiny::observeEvent(input$annotation_file, {
    file <- input$annotation_file
    # KIT-432 fold-in 5 (L7): the unreadable file is logged; the Run refuses it with its reason.
    logged <- function(e) {
      logger::log_warn(logger::skip_formatter(paste("The annotation file's columns could not be read:",
        conditionMessage(e))))
      NULL
    }
    table <- tryCatch(enrichmentUserAnnotationTable(file$datapath[[1L]]), error = logged)
    if (is.null(table)) return(invisible(NULL))
    columns <- tryCatch(enrichmentUserAnnotationColumns(table), error = logged)
    shiny::updateSelectInput(session, "annotation_id_column", choices = names(table), selected = columns[["id"]])
    shiny::updateSelectInput(session, "annotation_go_column", choices = names(table), selected = columns[["go"]])
  }, ignoreNULL = TRUE)
}
