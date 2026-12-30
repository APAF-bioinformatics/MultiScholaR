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

#' KIT-351. The text of the box shown when the page loses its connection to the analysis engine (DRAFT; the owner sets
#' the final wording).
#' @noRd
disconnectNoticeText <- function() {
  paste("The connection to the analysis engine was lost. Result files already written are in your project folder,",
    "but the open analysis cannot be continued. Close MultiScholaR and start it again. If you exported a session on the",
    "Normalisation tab, you can load it on the differential analysis tab.")
}

#' Plain JavaScript: while a file chosen in an import form is still uploading, or after one failed to arrive, that
#' form's import button is off with the reason under it, and a press is stopped. A failed file is cleared from the
#' browser and the server, so that it can be chosen again; it stops counting once another file arrives, the box is
#' emptied, or the file window is opened and closed without a choice. The `disabled` attribute is left alone.
#' @noRd
uploadGateScript <- function() {
  paste(
    "(function() {",
    "  if (window.msrUploadGate) return;",
    "  window.msrUploadGate = true;",
    "  var gated = 'button[id$=\\'process_data\\'], button[id$=\\'process_import\\'], button[id$=\\'psm_confirm\\']';",
    "  var prefixOf = function(button) { return button.id.replace(/(process_data|process_import|psm_confirm)$/, ''); };",
    "  var inputOf = function(bar) { return document.getElementById(bar.id.replace(/_progress$/, '')); };",
    "  var nameBox = function(input) {",
    "    var group = input && input.closest('.input-group');",
    "    return group && group.querySelector('input[type=text]');",
    "  };",
    "  var failed = function(bar) {",
    "    var box = nameBox(inputOf(bar));",
    "    return !!bar.querySelector('.progress-bar-danger') && !!box && box.value !== '';",
    "  };",
    "  var reason = function(button) {",
    "    var prefix = prefixOf(button);",
    "    var bars = Array.prototype.filter.call(document.querySelectorAll('.shiny-file-input-progress'), function(bar) {",
    "      return bar.style.visibility === 'visible' && bar.id.indexOf(prefix) === 0;",
    "    });",
    "    if (bars.some(function(bar) { return bar.classList.contains('active'); })) {",
    "      return 'The file is still loading. This button comes on when it has arrived.';",
    "    }",
    "    return bars.some(failed) ? 'The file did not arrive. Choose it again.' : '';",
    "  };",
    "  var show = function(button) {",
    "    var text = reason(button);",
    "    var on = text !== '';",
    "    var note = document.getElementById(button.id + '-loading');",
    "    if (on === button.classList.contains('msr-loading') && (note ? note.textContent : '') === text) return;",
    "    button.classList.toggle('msr-loading', on);",
    "    if (!on) {",
    "      button.removeAttribute('aria-disabled');",
    "      if (note) note.remove();",
    "      return;",
    "    }",
    "    button.setAttribute('aria-disabled', 'true');",
    "    if (!note) {",
    "      note = document.createElement('div');",
    "      note.id = button.id + '-loading';",
    "      note.className = 'help-block';",
    "      note.setAttribute('role', 'status');",
    "      button.insertAdjacentElement('afterend', note);",
    "    }",
    "    note.textContent = text;",
    "  };",
    "  var update = function() { document.querySelectorAll(gated).forEach(show); };",
    "  var clearFailed = function(bar) {",
    "    var broken = !!bar.querySelector('.progress-bar-danger');",
    "    if (broken === (bar.getAttribute('data-msr-failed') === '1')) return;",
    "    if (!broken) return bar.removeAttribute('data-msr-failed');",
    "    var input = inputOf(bar);",
    "    var served = Array.prototype.some.call(document.querySelectorAll(gated), function(button) {",
    "      return bar.id.indexOf(prefixOf(button)) === 0;",
    "    });",
    "    if (!input || !served) return;",
    "    bar.setAttribute('data-msr-failed', '1');",
    "    input.value = '';",
    "    if (window.Shiny && window.Shiny.setInputValue) window.Shiny.setInputValue(input.id, null, { priority: 'event' });",
    "  };",
    "  document.addEventListener('cancel', function(event) {",
    "    var input = event.target;",
    "    var bar = input && input.id && document.getElementById(input.id + '_progress');",
    "    if (!bar || bar.getAttribute('data-msr-failed') !== '1') return;",
    "    var box = nameBox(input);",
    "    if (box) box.value = '';",
    "    bar.style.visibility = 'hidden';",
    "    update();",
    "  }, true);",
    "  new MutationObserver(function(changes) {",
    "    var relevant = false;",
    "    changes.forEach(function(c) {",
    "      if (c.type === 'childList') { relevant = true; return; }",
    "      var bar = c.target.closest && c.target.closest('.shiny-file-input-progress');",
    "      if (bar) { relevant = true; clearFailed(bar); }",
    "    });",
    "    if (relevant) update();",
    "  }).observe(document.documentElement, { subtree: true, childList: true, attributes: true,",
    "    attributeFilter: ['class', 'style'] });",
    "  document.addEventListener('click', function(event) {",
    "    var button = event.target && event.target.closest && event.target.closest(gated);",
    "    if (!button || !reason(button)) return;",
    "    event.preventDefault();",
    "    event.stopImmediatePropagation();",
    "    show(button);",
    "  }, true);",
    "})();",
    sep = "\n"
  )
}

#' Plain JavaScript (no dependency). A button that changes a table, saves a state or writes results is held from its click:
#' further clicks do not reach the server until the application has been idle again. After a press made while it was idle,
#' the server's next idle ends the hold, but not before 500 ms after the click (the second click of a double click) and
#' only if no step is running then, so
#' that a step started right afterwards does not keep this button held. A step that runs on a worker leaves the server
#' idle between its polls: the server says when such a step starts and ends (`msr-step`), and a button stays held while
#' a step that started after its click is running, however long it runs; only a lost or regained connection lets it go
#' before the step is reported ended (finished, failed, stopped or its worker gone). Steps that run in the application's own
#' process answer the second click only after the first has finished, so the server cannot refuse it there. The button's own
#' `disabled` state, which the server sets, is not touched; the hold also ends on a lost or regained connection.
#' @noRd
pressGuardScript <- function() {
  paste(
    "(function() {",
    "  if (window.msrPressGuard) return;",
    "  var step = /(^|-)((apply|revert)(_[a-z0-9_]+)?|resolve_duplicates|remove_samples|finalize_qc|run_normalization|reset_normalization|skip_correlation_filter|export_session(_state)?|export_filtered_session|save_results|confirm_design_resave|confirm_design_file|confirm_import|confirm_load_session|confirm_reset|confirm_organism|psm_confirm|process_import|process_data|import_again|finalize_without_filter|run_without_standards|(rollup|protein_peptide|sample|replicate|imputation|intensity|iq_rollup|log2|accession)_without_qvalue|sample_roles_(use|keep)|tmt_(keep|drop)_channels|tmt_repeats_(different|same)|run_da_analysis|run_enrichment_analysis|run_ruviii_export|save_heatmap|save_workflow_args|copy_to_publication|generate_report|push_to_github|refmap_run|save_peptide_checkpoint|open_peptide_checkpoint|load_filtered_session|[a-z0-9_]+_confirm)$/;",
    "  var held = [];",
    "  var release = function(entry) {",
    "    clearInterval(entry.timer);",
    "    entry.button.classList.remove('msr-pressed');",
    "    if (entry.said) entry.said.remove();",
    "    held.splice(held.indexOf(entry), 1);",
    "  };",
    "  var releaseAll = function() { held.slice().forEach(release); };",
    "  var steps = function() { var d = window.msrDesktop; return d && d.running ? Object.keys(d.running) : []; };",
    "  var working = function(e) { return steps().some(function(id) { return e.before.indexOf(id) < 0; }); };",
    "  var busy = function() { return document.documentElement.classList.contains('shiny-busy'); };",
    # The word "Running" the page shows meanwhile is drawn by the style sheet, which a screen reader is not told of.
    "  var say = function(button) {",
    "    if (!/(^|-)run_da_analysis$/.test(button.id)) return null;",
    "    var pane = button.closest('.tab-pane'), region = pane && pane.querySelector('[role=status]');",
    "    if (!region) return null;",
    "    var said = document.createElement('span');",
    "    said.className = 'sr-only msr-said';",
    "    said.textContent = 'Running. Other buttons are paused until it has finished.';",
    "    return region.appendChild(said);",
    "  };",
    "  var watch = function(entry) {",
    "    var quiet = 0;",
    "    entry.timer = setInterval(function() {",
    "      if (busy()) { entry.worked = true; quiet = 0; return; }",
    "      quiet += 100;",
    "      if (working(entry)) return;",
    "      if ((entry.worked && quiet >= 400) || quiet >= 1500) release(entry);",
    "    }, 100);",
    "  };",
    "  window.msrPressGuard = { releaseAll: releaseAll };",
    "  document.addEventListener('click', function(event) {",
    "    var button = event.target && event.target.closest && event.target.closest('.action-button');",
    "    if (!button) return;",
    "    var test = button.getAttribute('data-testid') || '';",
    "    if (!step.test(button.id) && test.indexOf('integration-') !== 0) return;",
    "    if (button.classList.contains('msr-pressed')) {",
    "      event.preventDefault();",
    "      event.stopImmediatePropagation();",
    "      return;",
    "    }",
    "    button.classList.add('msr-pressed');",
    "    var idle = !busy() && held.every(function(e) { return e.done; });",
    "    var entry = { button: button, fromIdle: idle, at: Date.now(), before: steps() };",
    "    watch(entry);",
    "    held.push(entry);",
    "    entry.said = say(button);",
    "  }, true);",
    "  var connection = function() {",
    "    if (!window.jQuery) return;",
    "    window.jQuery(document).on('shiny:disconnected shiny:connected', releaseAll);",
    "    window.jQuery(document).on('shiny:busy', function() { held.forEach(function(e) { e.worked = true; }); });",
    "    window.jQuery(document).on('shiny:idle', function() {",
    "      held.forEach(function(e) {",
    "        if (!e.fromIdle || !e.worked || e.done || working(e)) return;",
    "        e.done = true;",
    "        clearInterval(e.timer);",
    "        e.timer = setTimeout(function() {",
    "          // that idle may have been another output's: a step that has started since keeps the button",
    "          if (busy() || working(e)) { e.done = false; watch(e); } else release(e);",
    "        }, Math.max(0, e.at + 500 - Date.now()));",
    "      });",
    "    });",
    "  };",
    "  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', connection); else connection();",
    "})();",
    sep = "\n"
  )
}

#' KIT-351. Plain JavaScript (no dependency): on `shiny:disconnected` a visible box is added above Shiny's grey overlay.
#' @noRd
disconnectNoticeScript <- function() {
  paste0(
    "(function() {\n",
    "  function arm() {\n",
    "    window.Shiny.addCustomMessageHandler('msr-fresh-start', function(message) { window.msrFreshStart = true; });\n",
    "    window.jQuery(document).on('shiny:disconnected', function() {\n",
    "      if (window.msrFreshStart || document.getElementById('msr-disconnect-box')) return;\n",
    "      var box = document.createElement('div');\n",
    "      box.id = 'msr-disconnect-box';\n",
    "      box.setAttribute('role', 'alert');\n",
    "      box.style.cssText = 'position:fixed;top:20%;left:50%;transform:translateX(-50%);z-index:2147483647;",
    "max-width:560px;padding:20px 24px;background:#fff;color:#222;border:3px solid #c0392b;border-radius:6px;",
    "font-size:16px;line-height:1.4;box-shadow:0 4px 20px rgba(0,0,0,0.5);';\n",
    "      box.textContent = ", jsonlite::toJSON(disconnectNoticeText(), auto_unbox = TRUE), ";\n",
    "      document.body.appendChild(box);\n",
    "    });\n",
    "  }\n",
    "  if (window.jQuery && window.Shiny) { arm(); } else { document.addEventListener('DOMContentLoaded', arm); }\n",
    "})();\n"
  )
}

#' D5. Light or dark before the page is first drawn: the user's choice (the switch's cookie, else the browser's store),
#' else the computer's setting. Nothing is stored here, so that the computer's setting is followed until the switch is
#' used. It runs from the head, so it waits for the body to appear.
#' @noRd
themeStartScript <- function() {
  paste(
    "(function() {",
    "  var cookie = document.cookie.match(/(?:^|; )msrDarkMode=(true|false)/);",
    "  var chosen = cookie ? cookie[1] : localStorage.getItem('darkMode');",
    "  var dark = chosen === null ? window.matchMedia('(prefers-color-scheme: dark)').matches : chosen === 'true';",
    "  if (!dark) return;",
    "  var set = function() { if (document.body) document.body.classList.add('dark-mode'); return !!document.body; };",
    "  if (set()) return;",
    "  new MutationObserver(function(changes, observer) { if (set()) observer.disconnect(); })",
    "    .observe(document.documentElement, { childList: true });",
    "})();",
    sep = "\n"
  )
}

#' The application User-Interface
#'
#' @param request Internal parameter for `{shiny}`.
#'     DO NOT REMOVE.
#' @rawNamespace import(shiny, except = c(dataTableOutput, renderDataTable))
#' @import shinydashboard
#' @rawNamespace import(shinyjs, except = runExample)
#' @noRd
app_ui <- function(request) {
  page <- dashboardPage(
    dashboardHeader(
      title = "MultiScholaR",
      desktopResultsFolderHeaderItem(),
      # Dark mode toggle in header
      tags$li(
        class = "dropdown",
        tags$a(
          id = "dark_mode_toggle",
          href = "#",
          onclick = "toggleDarkMode(); return false;",
          style = "padding: 10px 15px;",
          icon("moon"),
          title = "Toggle Dark Mode"
        )
      )
    ),
    dashboardSidebar(
      shiny::div(
        style = "text-align: center; padding: 10px;",
        shiny::tags$img(src = "www/MultiScholaR_v2.png", alt = "MultiScholaR", style = "width: 80%; height: auto;")
      ),
      testid(
        sidebarMenu(
          id = "main_menu",
          menuItem("Home", tabName = "home", icon = shiny::icon("home")),

          # Dynamic menu items will be added based on omics selection
          uiOutput("dynamic_menu")
        ),
        "sidebar-menu"
      )
    ),
    dashboardBody(
      useShinyjs(),
      # KIT-373: a spinner while the server is busy (setup after "Continue" runs in the one R process, so the
      # screen otherwise shows nothing). It also marks every recalculating output across the app.
      shiny::useBusyIndicators(),
      # KIT-373 (DRAFT wording, WORDING-093 row 385): shown by app_server while the project is set up.
      setupInProgressNoticeUi(),

      shiny::tags$head(
        shiny::tags$script(shiny::HTML(themeStartScript())), # D5
        shiny::tags$script(shiny::HTML(workflowPeptideSampleAckScript())),
        # KIT-351: a visible notice above Shiny's grey overlay when the connection is lost.
        shiny::tags$script(shiny::HTML(disconnectNoticeScript())),
        # G1-36: what the desktop window asks about before it closes.
        shiny::tags$script(shiny::HTML(desktopShellScript())),
        shiny::tags$script(shiny::HTML(omicSliderNumberScript())), # G5-14
        # KIT-382: Browse opens the system's own file or folder window in the desktop app (window.msrShell).
        shiny::tags$script(shiny::HTML(chooserShellScript())),
        # VAL-1254: Load waits for a chosen session file to arrive.
        shiny::tags$script(shiny::HTML(sessionUploadWatchScript())),
        # A press on an import button while its file is uploading would be read before the file is there. Before the
        # press guard, so that a stopped press is not held.
        shiny::tags$script(shiny::HTML(uploadGateScript())),
        shiny::tags$style(shiny::HTML(".msr-loading { opacity: 0.65; cursor: not-allowed; }")),
        # While it is off for that reason, or while the arrived file is being read, the page's "Ready" or "choose a
        # file" words would say otherwise.
        shiny::tags$style(shiny::HTML(paste(".omic-bar:has(.msr-loading) .omic-status,",
            ".tab-pane:has(.omic-bar .msr-loading) .omic-next,",
            "body:has(.omics-reading) .omic-bar .omic-status, body:has(.omics-reading) .omic-next",
            "{ visibility: hidden; }"))),
        # A step button is held from its click until the application is idle, so that a second click does not run it twice.
        shiny::tags$script(shiny::HTML(pressGuardScript())),
        shiny::tags$style(shiny::HTML(".msr-pressed { opacity: 0.65; cursor: wait; }"))
      ),

      # CSS for better styling - use shiny:: prefix
      shiny::tags$head(
        shiny::tags$style(shiny::HTML("
        /* KIT-381: the folder choosers do not offer new-folder creation (shinyFiles 0.9.3 cannot hide the button by argument) */
        .sF-modalContainer .sF-newDir { display: none; }
        /* UX A17: threshold explanation and detected-value boxes: readable in both themes */
        .qc-info-box { background-color: #f0f0f0; color: #333333; padding: 10px; border-radius: 5px; }
        .qc-info-box-blue { background-color: #e7f3ff; border-left: 4px solid #2196F3; border-radius: 4px; margin-top: 10px; }
        .qc-info-box-mono { background-color: #f5f5f5; border-left: 4px solid #9E9E9E; border-radius: 4px; margin-top: 10px; font-family: monospace; font-size: 13px; }
        .help-text-muted { color: #595959; }
        /* ========== DARK MODE STYLES ========== */
        body.dark-mode .qc-info-box,
        body.dark-mode .qc-info-box-blue,
        body.dark-mode .qc-info-box-mono {
          background-color: #1a4a6e !important;
          color: #e4e4e4 !important;
        }
        body.dark-mode .qc-info-box p, body.dark-mode .qc-info-box strong { color: #e4e4e4 !important; }
        /* The RUV-III skip box of the Normalization page has inline light colours (markup unchanged). */
        body.dark-mode div[style*='background-color: #fff3cd'] { background-color: #4a3b00 !important; border-color: #b8860b !important; }
        body.dark-mode div[style*='background-color: #fff3cd'] h5,
        body.dark-mode div[style*='background-color: #fff3cd'] .help-block { color: #ffe8a1 !important; }
        body.dark-mode .help-block,
        body.dark-mode .help-text-muted {
          color: #c8cfd8 !important;
        }
        body.dark-mode {
          background-color: #1a1a2e !important;
        }
        body.dark-mode .wrapper,
        body.dark-mode .content-wrapper,
        body.dark-mode .right-side {
          background-color: #1a1a2e !important;
        }
        body.dark-mode .main-header .navbar,
        body.dark-mode .main-header .logo {
          background-color: #16213e !important;
        }
        body.dark-mode .main-sidebar,
        body.dark-mode .left-side {
          background-color: #0f3460 !important;
        }
        body.dark-mode .sidebar-menu > li > a {
          color: #e4e4e4 !important;
        }
        body.dark-mode .sidebar-menu > li.active > a,
        body.dark-mode .sidebar-menu > li:hover > a {
          background-color: #1a1a2e !important;
          color: #fff !important;
        }
        body.dark-mode .box,
        body.dark-mode .well,
        body.dark-mode .nav-tabs-custom,
        body.dark-mode .omic-selection-box {
          background-color: #16213e !important;
          border-color: #0f3460 !important;
          color: #e4e4e4 !important;
        }
        body.dark-mode .omic-selection-box:hover {
          box-shadow: 0 4px 8px rgba(0,0,0,0.4) !important;
        }
        body.dark-mode .omic-selection-box.selected {
          background-color: #1a4a6e !important;
          border-color: #3498db !important;
        }
        body.dark-mode h1, body.dark-mode h2, body.dark-mode h3,
        body.dark-mode h4, body.dark-mode h5, body.dark-mode p,
        body.dark-mode label, body.dark-mode .box-title {
          color: #e4e4e4 !important;
        }
        body.dark-mode .form-control {
          background-color: #1a1a2e !important;
          border-color: #0f3460 !important;
          color: #e4e4e4 !important;
        }
        body.dark-mode .nav-tabs > li > a {
          color: #e4e4e4 !important;
        }
        body.dark-mode .nav-tabs > li.active > a {
          background-color: #16213e !important;
          border-color: #0f3460 !important;
        }
        body.dark-mode .dataTables_wrapper {
          color: #e4e4e4 !important;
        }
        body.dark-mode table.dataTable {
          background-color: #16213e !important;
          color: #e4e4e4 !important;
        }
        body.dark-mode table.dataTable thead th {
          background-color: #0f3460 !important;
          color: #e4e4e4 !important;
        }
        body.dark-mode table.dataTable tbody tr {
          background-color: #16213e !important;
        }
        body.dark-mode table.dataTable tbody tr:hover {
          background-color: #1a4a6e !important;
        }
        /* Modals */
        body.dark-mode .modal-content {
          background-color: #16213e !important;
          border-color: #0f3460 !important;
          color: #e4e4e4 !important;
        }
        body.dark-mode .modal-header {
          background-color: #0f3460 !important;
          border-bottom-color: #1a4a6e !important;
          color: #e4e4e4 !important;
        }
        body.dark-mode .modal-header .close {
          color: #e4e4e4 !important;
          opacity: 0.8;
        }
        body.dark-mode .modal-title {
          color: #e4e4e4 !important;
        }
        body.dark-mode .modal-body {
          background-color: #16213e !important;
          color: #e4e4e4 !important;
        }
        body.dark-mode .modal-footer {
          background-color: #16213e !important;
          border-top-color: #0f3460 !important;
        }
        body.dark-mode .modal-body .form-control,
        body.dark-mode .modal-body input,
        body.dark-mode .modal-body select,
        body.dark-mode .modal-body textarea {
          background-color: #1a1a2e !important;
          border-color: #0f3460 !important;
          color: #e4e4e4 !important;
        }
        body.dark-mode .modal-body .form-control::placeholder {
          color: #888 !important;
        }
        body.dark-mode .modal-body label {
          color: #e4e4e4 !important;
        }
        body.dark-mode .modal-body .help-block,
        body.dark-mode .modal-body .shiny-input-container .control-label {
          color: #b0b0b0 !important;
        }
        /* Selectize/select2 dropdowns in modals */
        body.dark-mode .selectize-input,
        body.dark-mode .selectize-dropdown {
          background-color: #1a1a2e !important;
          border-color: #0f3460 !important;
          color: #e4e4e4 !important;
        }
        body.dark-mode .selectize-dropdown-content .option {
          color: #e4e4e4 !important;
        }
        body.dark-mode .selectize-dropdown-content .option:hover,
        body.dark-mode .selectize-dropdown-content .option.active {
          background-color: #1a4a6e !important;
        }
        /* Smooth transition */
        body, .wrapper, .content-wrapper, .main-header, .main-sidebar,
        .box, .well, .form-control, .nav-tabs-custom, .omic-selection-box {
          transition: background-color 0.3s ease, color 0.3s ease, border-color 0.3s ease;
        }
        /* Toggle icon styling */
        #dark_mode_toggle {
          color: #fff;
          font-size: 18px;
        }
        body.dark-mode #dark_mode_toggle .fa-moon::before {
          content: '\\f185'; /* sun icon */
        }

        /* ========== LIGHT MODE (DEFAULT) ========== */
        /* Keep main content at normal position */
        .content-wrapper, .right-side {
          background-color: #f4f4f4;
        }
        .omic-selection-box {
          border: 2px solid #3c8dbc;
          border-radius: 10px;
          padding: 20px;
          margin: 10px;
          background-color: white;
          cursor: pointer;
          transition: all 0.3s;
        }
        .omic-selection-box:hover {
          transform: scale(1.05);
          box-shadow: 0 4px 8px rgba(0,0,0,0.1);
        }
        .omic-selection-box.selected {
          background-color: #d1ecf1;
          border-color: #bee5eb;
        }
        #log-terminal-wrapper {
          position: fixed;
          bottom: 10px;
          left: 10px;
          width: 230px;
          height: 250px;
          z-index: 1050; /* Above most other elements */
        }
        #log-terminal-panel {
          background-color: #2b3e50;
          border-radius: 5px;
          box-shadow: 0 4px 8px rgba(0,0,0,0.2);
          color: #ecf0f1;
          height: 100%;
          display: flex;
          flex-direction: column;
        }
        #log-terminal-header {
          padding: 5px 10px;
          background-color: #34495e;
          cursor: pointer;
          border-bottom: 1px solid #2c3e50;
          border-top-left-radius: 5px;
          border-top-right-radius: 5px;
        }
        #log-terminal-header h5 {
          margin: 0;
          color: #ecf0f1;
          font-weight: bold;
        }
        /* The open log scrolls inside the box; its text keeps the panel's colours in both themes. */
        #log-content-wrapper {
          flex: 1;
          min-height: 0;
          overflow-y: auto;
        }
        #log_terminal_content {
          margin: 0;
          padding: 10px;
          border: 0;
          background: transparent;
          color: #ecf0f1;
          font-family: 'Courier New', Courier, monospace;
          font-size: 0.8em;
          white-space: pre-wrap;
          overflow-wrap: anywhere;
          display: block;
        }

        /* ========== WORKFLOW STEPPER ========== */
        .workflow-stepper {
          display: flex;
          align-items: flex-start;
          justify-content: center;
          padding: 24px 16px;
          margin-bottom: 20px;
          background: linear-gradient(135deg, #f8f9fa 0%, #e9ecef 100%);
          border-radius: 12px;
          box-shadow: 0 2px 8px rgba(0,0,0,0.06);
          overflow-x: auto;
        }
        .stepper-step {
          display: flex;
          flex-direction: column;
          align-items: center;
          position: relative;
          flex: 1;
          min-width: 80px;
          max-width: 140px;
        }
        .stepper-step:not(:last-child)::after {
          content: '';
          position: absolute;
          top: 20px;
          left: calc(50% + 24px);
          width: calc(100% - 48px);
          height: 3px;
          background-color: #dee2e6;
          z-index: 0;
          transition: background-color 0.4s ease;
        }
        .stepper-step.step-completed:not(:last-child)::after {
          background: linear-gradient(90deg, #27ae60 0%, #2ecc71 100%);
        }
        .stepper-step.step-current:not(:last-child)::after {
          background: linear-gradient(90deg, #3498db 0%, #dee2e6 100%);
        }
        .stepper-circle {
          width: 40px;
          height: 40px;
          border-radius: 50%;
          display: flex;
          align-items: center;
          justify-content: center;
          font-size: 14px;
          font-weight: 600;
          z-index: 1;
          transition: all 0.3s ease;
          border: 3px solid transparent;
        }
        .stepper-circle.completed {
          background: linear-gradient(135deg, #27ae60 0%, #2ecc71 100%);
          color: white;
          box-shadow: 0 3px 10px rgba(39, 174, 96, 0.35);
        }
        .stepper-circle.current {
          background: linear-gradient(135deg, #3498db 0%, #5dade2 100%);
          color: white;
          box-shadow: 0 3px 12px rgba(52, 152, 219, 0.45);
          animation: pulse-current 2s infinite;
        }
        .stepper-circle.pending {
          background-color: #fff;
          color: #adb5bd;
          border-color: #dee2e6;
        }
        @keyframes pulse-current {
          0%, 100% { box-shadow: 0 3px 12px rgba(52, 152, 219, 0.45); }
          50% { box-shadow: 0 3px 20px rgba(52, 152, 219, 0.7); }
        }
        .stepper-label {
          margin-top: 10px;
          font-size: 0.8em;
          font-weight: 500;
          color: #495057;
          text-align: center;
          white-space: nowrap;
          transition: color 0.3s ease;
        }
        .stepper-step.step-completed .stepper-label {
          color: #27ae60;
          font-weight: 600;
        }
        .stepper-step.step-current .stepper-label {
          color: #3498db;
          font-weight: 600;
        }
        .stepper-step.step-pending .stepper-label {
          color: #adb5bd;
        }

        /* Dark mode stepper */
        body.dark-mode .workflow-stepper {
          background: linear-gradient(135deg, #16213e 0%, #1a1a2e 100%);
          box-shadow: 0 2px 12px rgba(0,0,0,0.3);
        }
        body.dark-mode .stepper-step:not(:last-child)::after {
          background-color: #3d4f6f;
        }
        body.dark-mode .stepper-step.step-completed:not(:last-child)::after {
          background: linear-gradient(90deg, #2ecc71 0%, #27ae60 100%);
        }
        body.dark-mode .stepper-step.step-current:not(:last-child)::after {
          background: linear-gradient(90deg, #5dade2 0%, #3d4f6f 100%);
        }
        body.dark-mode .stepper-circle.pending {
          background-color: #1a1a2e;
          color: #6c7a89;
          border-color: #3d4f6f;
        }
        body.dark-mode .stepper-label {
          color: #b0b0b0;
        }
        body.dark-mode .stepper-step.step-completed .stepper-label {
          color: #2ecc71;
        }
        body.dark-mode .stepper-step.step-current .stepper-label {
          color: #5dade2;
        }
        body.dark-mode .stepper-step.step-pending .stepper-label {
          color: #6c7a89;
        }
        /* ========== RUV DESIGN SECTION (normalisation tab; mod_omic_norm_panels.R) ========== */
        .ruv-design {
          --ruv-rule: #d5d5d5;
          --ruv-muted: #555;
          --ruv-selected: #d1ecf1;
          --ruv-accent: #3c8dbc;
          --ruv-columns: 140px minmax(0, 1.7fr) minmax(0, 2fr);
          background-color: #fff;
        }
        body.dark-mode .ruv-design {
          --ruv-rule: #33466b;
          --ruv-muted: #b8c0cc;
          --ruv-selected: #1a4a6e;
          --ruv-accent: #5dade2;
        }
        .ruv-design > h4 {
          margin-top: 0;
        }
        .ruv-design .help-block {
          max-width: 110ch;
          color: var(--ruv-muted);
        }
        /* The designs: one comparison list, a row per radio choice, the columns shared with the headings. */
        .ruv-design-header,
        .ruv-design-option {
          display: grid;
          grid-template-columns: var(--ruv-columns);
          column-gap: 24px;
          align-items: start;
        }
        .ruv-design-header {
          align-items: end;
          padding: 6px 12px 6px 35px;
          border-bottom: 2px solid var(--ruv-rule);
          color: var(--ruv-muted);
          font-size: 12px;
          font-weight: 600;
        }
        /* Shiny pulls a radio group up under its label by the rows' own top margin, which these rows do not have. */
        .ruv-design .ruv-design-header + .shiny-options-group {
          margin-top: 0;
          margin-bottom: 12px;
        }
        .ruv-design-header + .shiny-options-group > .radio {
          margin: 0;
          padding: 10px 12px;
          border-bottom: 1px solid var(--ruv-rule);
          border-left: 3px solid transparent;
        }
        .ruv-design-header + .shiny-options-group > .radio:has(input:checked) {
          background-color: var(--ruv-selected);
          border-left-color: var(--ruv-accent);
        }
        .ruv-design-header + .shiny-options-group > .radio > label {
          display: block;
        }
        .ruv-design-header + .shiny-options-group > .radio:has(input:disabled) > label {
          cursor: not-allowed;
        }
        /* A design: what is done, then how on a second, lighter line. */
        .ruv-design-option > .ruv-design-label {
          font-weight: 600;
        }
        .ruv-design-description {
          display: block;
          margin-top: 2px;
          color: var(--ruv-muted);
          font-size: 13px;
          font-weight: 400;
          line-height: 1.45;
        }
        .ruv-design-note,
        .ruv-design-status {
          color: var(--ruv-muted);
          font-size: 13px;
          line-height: 1.45;
        }
        /* The reason an approach cannot be chosen, under its note. */
        .ruv-design-status {
          display: block;
          margin-top: 4px;
        }
        .ruv-design-option.is-unavailable .ruv-design-label {
          color: var(--ruv-muted);
        }
        .ruv-design-tier > strong {
          display: inline-block;
          padding: 1px 8px;
          border: 1px solid var(--ruv-muted);
          border-radius: 3px;
          color: var(--ruv-muted);
          font-size: 12px;
          line-height: 18px;
          white-space: normal;
        }
        .ruv-design-tier > strong.ruv-design-tier-recommended {
          border-color: #1e7b45;
          background-color: #1e7b45;
          color: #fff;
        }
        .ruv-design-tier > strong.ruv-design-tier-legacy {
          border-color: #8a5a00;
          color: #8a5a00;
        }
        body.dark-mode .ruv-design-tier > strong.ruv-design-tier-legacy {
          border-color: #f0c36a;
          color: #f0c36a;
        }
        /* The settings of the selected design: the k rules side by side, rows aligned; today's controls. */
        .ruv-design-k,
        .ruv-design-today {
          margin-top: 16px;
        }
        .ruv-design-k > h5 {
          font-weight: 600;
        }
        .ruv-design-k-choice {
          display: flex;
          flex-wrap: wrap;
          align-items: flex-start;
          column-gap: 3em;
        }
        .ruv-design-k-choice .shiny-input-container {
          width: auto !important;
        }
        .ruv-design-k-choice .shiny-options-group {
          display: flex;
          flex-wrap: wrap;
          column-gap: 2em;
          margin-bottom: 0;
        }
        .ruv-design .ruv-design-k-choice .shiny-options-group {
          margin-top: 0;
        }
        .ruv-design-k-choice .shiny-options-group > .radio {
          margin: 0;
        }
        .ruv-design-k-choice input[type='number'] {
          width: 8em;
        }
        /* The rules' explanation: a native disclosure, closed until opened. */
        .ruv-design-k-why {
          margin: 8px 0 10px;
        }
        .ruv-design-k-why > summary {
          display: list-item;
          width: fit-content;
          padding: 4px 0;
          color: var(--ruv-accent);
          font-weight: 600;
          cursor: pointer;
        }
        .ruv-design-k-why > summary:focus-visible {
          outline: 2px solid var(--ruv-accent);
          outline-offset: 2px;
        }
        .ruv-design-k-rules {
          display: grid;
          grid-auto-flow: column;
          grid-auto-columns: minmax(0, 1fr);
          grid-template-rows: repeat(5, auto);
          column-gap: 2em;
          margin: 4px 0 12px;
          padding-top: 10px;
          border-top: 1px solid var(--ruv-rule);
          max-width: 180ch;
        }
        .ruv-design-k-rule {
          display: grid;
          grid-row: span 5;
          grid-template-rows: subgrid;
        }
        .ruv-design-k-rule > p {
          margin: 0 0 8px;
          font-size: 13px;
          line-height: 1.45;
        }
        .ruv-design-k-rule > p.ruv-design-k-rule-name {
          font-size: 14px;
        }
        .ruv-design-today {
          max-width: 34em;
        }
        @media (max-width: 1279px) {
          /* Narrow window: the tier, the design and its note share one column. */
          .ruv-design {
            --ruv-columns: minmax(0, 1fr);
          }
          .ruv-design-header > .ruv-design-tier,
          .ruv-design-header > .ruv-design-note {
            display: none;
          }
          .ruv-design-option > .ruv-design-tier,
          .ruv-design-option > .ruv-design-label,
          .ruv-design-option > .ruv-design-note {
            grid-column: 1;
          }
          .ruv-design-option > .ruv-design-tier {
            margin-bottom: 4px;
          }
          .ruv-design-option > .ruv-design-note {
            margin-top: 4px;
          }
          /* The k rules one under another, each rule's name beside its texts. */
          .ruv-design-k-rules {
            display: block;
            max-width: 100ch;
          }
          .ruv-design-k-rule {
            grid-template-columns: 9em minmax(0, 1fr);
            grid-template-rows: none;
            column-gap: 1.5em;
            padding-bottom: 6px;
          }
          .ruv-design-k-rule > p {
            grid-column: 2;
          }
          .ruv-design-k-rule > p.ruv-design-k-rule-name {
            grid-column: 1;
            grid-row: 1 / span 4;
          }
        }

        /* A long name in a comparison list stays inside its own box and wraps, at any character if it has no space.
           The comparison lists have an id ending in _contrast, the integration tab's in -comparison. */
        select[id$='_contrast'] ~ .selectize-control .selectize-input > .item,
        select[id$='_contrast'] ~ .selectize-control .selectize-dropdown-content .option,
        select[id$='-comparison'] ~ .selectize-control .selectize-input > .item,
        select[id$='-comparison'] ~ .selectize-control .selectize-dropdown-content .option {
          max-width: 100%;
          white-space: normal;
          overflow-wrap: anywhere;
        }
        /* room for the arrow of these boxes, so that a wrapped name does not run under it */
        select[id$='_contrast'] ~ .selectize-control.single .selectize-input,
        select[id$='-comparison'] ~ .selectize-control.single .selectize-input {
          padding-right: 32px;
        }
        /* The three stage figures of a normalisation tab: at least 250 px each, never more than three across. The
           clearfix boxes of a Bootstrap row would otherwise each take a place in the grid. */
        .row.omic-stage-row {
          display: grid;
          grid-template-columns: repeat(auto-fill, minmax(max(250px, 33%), 1fr));
        }
        .row.omic-stage-row::before,
        .row.omic-stage-row::after {
          content: none;
        }
        .row.omic-stage-row > [class*='col-'] {
          width: auto;
        }

        /* KIT-344 (DRAFT wording): long status lines wrap instead of being cut off (M13, M20) */
        pre.shiny-text-output {
          white-space: pre-wrap;
          word-break: break-word;
        }
        /* KIT-344 (T16, DRAFT wording): a plot that is not there shows a plain note, not a broken image with its file name */
        .shiny-image-output img[alt^='Plot not generated yet'],
        .shiny-image-output img[alt^='Plot could not be drawn'],
        .shiny-image-output img[alt^='Plot not produced for this route'],
        .shiny-image-output img[alt^='No RUV in this run'],
        .shiny-image-output img[alt^='Appears after you press'],
        .shiny-image-output img[alt='Assay not detected yet'],
        .shiny-image-output img[alt='QC directory not configured'],
        .shiny-image-output img[alt='RUVIII export not run yet'] {
          display: none;
        }
        .shiny-image-output:has(img[alt^='Plot not generated yet'])::before,
        .shiny-image-output:has(img[alt^='Plot could not be drawn'])::before,
        .shiny-image-output:has(img[alt^='Plot not produced for this route'])::before,
        .shiny-image-output:has(img[alt^='No RUV in this run'])::before,
        .shiny-image-output:has(img[alt^='Appears after you press'])::before,
        .shiny-image-output:has(img[alt='Assay not detected yet'])::before,
        .shiny-image-output:has(img[alt='QC directory not configured'])::before,
        .shiny-image-output:has(img[alt='RUVIII export not run yet'])::before {
          color: #8a94a6;
          font-style: italic;
        }
        .shiny-image-output:has(img[alt^='Plot not generated yet'])::before {
          content: 'This plot appears after you run normalisation.';
        }
        .shiny-image-output:has(img[alt^='Plot could not be drawn'])::before,
        .shiny-image-output:has(img[alt='QC directory not configured'])::before {
          content: 'This plot could not be drawn.';
        }
        .shiny-image-output:has(img[alt^='Plot not produced for this route'])::before {
          content: 'No RUV was used in this run. Nothing to show here.';
        }
        .shiny-image-output:has(img[alt^='Appears after you press'])::before {
          content: 'Appears after you press Compute RUV-III Covariates.';
        }
        .shiny-image-output:has(img[alt^='No RUV in this run'])::before {
          content: 'No RUV in this run, so there is no RUV view.';
        }
        .shiny-image-output:has(img[alt='Assay not detected yet'])::before {
          content: 'No assay in this row.';
        }
        .shiny-image-output:has(img[alt='RUVIII export not run yet'])::before {
          content: 'This figure appears after you run the RUVIII export.';
        }
      "))
      ),
      appAccessibilityHead(),
      shinydashboard::tabItems(
        # Home tab with omics selection
        shinydashboard::tabItem(
          tabName = "home",
          homeTopUi(),
          fluidRow(
            column(
              4,
              testid(
                shiny::div(
                  id = "proteomics_box",
                  class = "omic-selection-box",
                  onclick = "toggleOmicSelection('proteomics')",
                  h3(shiny::icon("dna"), "Proteomics"),
                  p("The main report of DIA-NN or Spectronaut (DIA), or the protein table of FragPipe or MaxQuant (label-free) or Proteome Discoverer (TMT). You also need the FASTA file of your search.")
                ),
                "tile-proteomics"
              )
            ),
            column(
              4,
              testid(
                shiny::div(
                  id = "metabolomics_box",
                  class = "omic-selection-box",
                  onclick = "toggleOmicSelection('metabolomics')",
                  h3(shiny::icon("flask"), "Metabolomics"),
                  p("Peak tables from MS-DIAL, or another table with one row per metabolite and one column per sample.")
                ),
                "tile-metabolomics"
              )
            ),
            column(
              4,
              testid(
                shiny::div(
                  id = "transcriptomics_box",
                  class = "omic-selection-box",
                  onclick = "toggleOmicSelection('transcriptomics')",
                  h3(shiny::icon("chart-line"), "Transcriptomics"),
                  p("One table of RNA-seq read counts: gene ID, gene name (if you have it) and one column per sample.")
                ),
                "tile-transcriptomics"
              )
            )
          ),
          fluidRow(
            column(
              4,
              testid(
                shiny::div(
                  id = "lipidomics_box",
                  class = "omic-selection-box",
                  onclick = "toggleOmicSelection('lipidomics')",
                  h3(shiny::icon("oil-can"), "Lipidomics"),
                  p("Peak tables from MS-DIAL or LipidSearch, or another table with one row per lipid and one column per sample.")
                ),
                "tile-lipidomics"
              )
            ),
            column(
              4,
              # KIT-138: with the gate `MultiScholaR.integration_gui` on (the default since KIT-240), the tile is live
              # (mod_integration_*). Set FALSE: the placeholder selector as before (finding m-2).
              if (integrationGuiEnabled()) integrationHomeTile() else testid(
                shiny::div(
                  id = "integration_box",
                  class = "omic-selection-box disabled",
                  h3(shiny::icon("project-diagram"), "Integration"),
                  p("Multi-omics integration (available when 2+ omics selected)")
                ),
                "tile-integration"
              )
            )
          ),
          # Hidden inputs to track selections
          shinyjs::hidden(
            shiny::div(
              id = "selection_tracker",
              checkboxInput("proteomics_selected", "Proteomics", FALSE),
              checkboxInput("metabolomics_selected", "Metabolomics", FALSE),
              checkboxInput("transcriptomics_selected", "Transcriptomics", FALSE),
              checkboxInput("lipidomics_selected", "Lipidomics", FALSE),
              checkboxInput("integration_selected", "Integration", FALSE)
            )
          )
        ),

        # Dynamic tab items will be added here
        testid(uiOutput("dynamic_tabs", class = "tab-content", `aria-live` = "off"), "dynamic-tabs-container")
      ),

      # Log Terminal UI
      shiny::uiOutput("log_terminal_ui"),

      # App-level state digest for test automation; NULL uses identity NS (no module prefix)
      test_mode_digest_ui(NULL),

      # KIT-342 (T13): the omic's menu entry and workflow page are rendered inside uiOutput wrappers, so Bootstrap's tab
      # switch never deactivates the Home page or Home entry, and the sidebar's own padding rule does not reach the entry.
      shiny::tags$style(shiny::HTML("
        #dynamic_menu > li > a { display: block; position: relative; padding: 12px 5px 12px 15px; }
        #dynamic_menu > li > a > .fa, #dynamic_menu > li > a > .fas { width: 20px; }
      ")),
      shiny::tags$script(shiny::HTML("
        $(document).on('show.bs.tab', '.sidebar-menu a[data-toggle=\"tab\"]', function(e) {
          var link = $(e.target);
          var value = link.attr('data-value');
          $('.sidebar-menu li').not(link.closest('li')).removeClass('active');
          // only the dashboard's own pages (shiny-tab-*), never the nested step tabs
          $('.tab-pane[id^=\"shiny-tab-\"]').not('#shiny-tab-' + value).removeClass('active');
        });
      ")),

      # JavaScript for handling omics selection - use shiny:: prefix
      # KIT-138: the selection script as it is; with the integration gate on, Integration is selectable.
      shiny::tags$script(shiny::HTML(integrationHomeScript("
      // ========== DARK MODE TOGGLE ==========
      function toggleDarkMode() {
        document.body.classList.toggle('dark-mode');
        var isDark = document.body.classList.contains('dark-mode');
        saveDarkMode(isDark);
        // Update icon
        var icon = document.querySelector('#dark_mode_toggle i');
        if (icon) {
          icon.className = isDark ? 'fa fa-sun' : 'fa fa-moon';
        }
      }

      // G6-07: a cookie, because the desktop app's address (the port) changes at each start and localStorage
      // belongs to one address. Cookies are shared by every port of one host.
      function saveDarkMode(isDark) {
        localStorage.setItem('darkMode', isDark ? 'true' : 'false');
        document.cookie = 'msrDarkMode=' + (isDark ? 'true' : 'false') + '; max-age=31536000; path=/; SameSite=Strict';
      }

      // The theme itself is set before the page is drawn (themeStartScript); only the switch's icon is left.
      document.addEventListener('DOMContentLoaded', function() {
        if (document.body.classList.contains('dark-mode')) {
          var icon = document.querySelector('#dark_mode_toggle i');
          if (icon) icon.className = 'fa fa-sun';
        }
      });

      // ========== OMICS SELECTION ==========
      var selectedOmics = [];

      function toggleOmicSelection(omic) {
        if (omic === 'integration') return; // Integration is auto-enabled

        var box = document.getElementById(omic + '_box');
        var checkbox = document.getElementById(omic + '_selected');

        if (selectedOmics.includes(omic)) {
          selectedOmics = selectedOmics.filter(item => item !== omic);
          box.classList.remove('selected');
        } else {
          selectedOmics.push(omic);
          box.classList.add('selected');
        }

        // Update hidden checkboxes
        checkbox.checked = selectedOmics.includes(omic);
        checkbox.dispatchEvent(new Event('change'));

        // Enable/disable integration based on selection count
        var integrationBox = document.getElementById('integration_box');
        if (selectedOmics.length >= 2) {
          integrationBox.classList.remove('disabled');
          integrationBox.onclick = function() { toggleOmicSelection('integration'); };
        } else {
          integrationBox.classList.add('disabled');
          integrationBox.classList.remove('selected');
          integrationBox.onclick = null;
          selectedOmics = selectedOmics.filter(item => item !== 'integration');
          document.getElementById('integration_selected').checked = false;
          document.getElementById('integration_selected').dispatchEvent(new Event('change'));
        }

        Shiny.setInputValue('selected_omics', selectedOmics);
      }
    ")))
    )
  )
  attr(page, "lang") <- "en"
  page
}
