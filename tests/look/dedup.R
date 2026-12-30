# One look at the Duplicate Removal tab with the earlier-run sentence, light and dark. Made-up data only. Not for merging.
root <- normalizePath(".")
out <- file.path(root, "screens"); dir.create(out, showWarnings = FALSE)
app_dir <- tempfile("look"); dir.create(app_dir)
writeLines(c(
  "suppressMessages({ library(MultiScholaR); library(shiny); library(testthat) })",
  sprintf("tests <- %s", deparse(file.path(root, "tests", "testthat"))),
  "test_path <- function(...) file.path(tests, ...)",
  "dedupKit <- new.env(parent = asNamespace('MultiScholaR'))",
  "lines <- readLines(test_path('test-kit280-prot-threshold-values.R'))",
  "eval(parse(text = lines[seq_len(grep('^# ---- T1', lines)[1L] - 1L)]), dedupKit)",
  "look <- new.env(parent = asNamespace('MultiScholaR')); look$dedupKit <- dedupKit",
  "for (e in parse(test_path('test-ux-fix3-dedup-missing.R'))) if (is.call(e) && identical(e[[1L]], as.name('<-')) && as.character(e[[2L]]) %in% c('dedupFixture', 'dedupOwner')) eval(e, look)",
  "manager <- look$dedupOwner('DIA', 'max', TRUE, env = globalenv())",
  "styles <- regmatches(a <- as.character(MultiScholaR:::app_ui(NULL)), gregexpr('(?s)<style.*?</style>', a, perl = TRUE))[[1L]]",
  "ui <- shinydashboard::dashboardPage(shinydashboard::dashboardHeader(), shinydashboard::dashboardSidebar(disable = TRUE),",
  "  shinydashboard::dashboardBody(HTML(paste(styles, collapse = '')), MultiScholaR:::mod_prot_qc_protein_dedup_ui('card')))",
  "server <- function(input, output, session) MultiScholaR:::mod_prot_qc_protein_dedup_server('card',",
  "  reactiveValues(state_manager = manager), omic_type = 'proteomics', experiment_label = 'made-up')",
  "shinyApp(ui, server)"), file.path(app_dir, "app.R"))
app <- shinytest2::AppDriver$new(app_dir, name = "look-dedup", load_timeout = 180000, width = 1366, height = 768)
app$wait_for_js("!!document.querySelector('#card-duplicate_missing_note p')", timeout = 60000)
contrast <- "(function() {
  function rgb(s) { return s.match(/[0-9.]+/g).map(Number); }
  function lum(c) { var v = c.slice(0, 3).map(function(x) { x /= 255; return x <= 0.03928 ? x / 12.92 : Math.pow((x + 0.055) / 1.055, 2.4); });
    return 0.2126 * v[0] + 0.7152 * v[1] + 0.0722 * v[2]; }
  var p = document.querySelector('#card-duplicate_missing_note p strong'), bg = null;
  for (var e = p; e && !bg; e = e.parentElement) { var c = rgb(getComputedStyle(e).backgroundColor); if (c.length < 4 || c[3] > 0.5) bg = c; }
  var a = lum(rgb(getComputedStyle(p).color)), b = lum(bg || [255, 255, 255]), r = p.getBoundingClientRect();
  return 'contrast ' + ((Math.max(a, b) + 0.05) / (Math.min(a, b) + 0.05)).toFixed(2) + ', top ' + Math.round(r.top) +
    ', bottom ' + Math.round(r.bottom) + ', in a fold ' + !!p.closest('details') + ', text: ' + p.textContent;
})()"
for (theme in c("light", "dark")) {
  app$run_js(sprintf("document.body.classList.toggle('dark-mode', %s)", tolower(theme == "dark")))
  Sys.sleep(2)
  app$get_screenshot(file.path(out, paste0("dedup-", theme, ".png")), selector = "viewport")
  cat(theme, app$get_js(contrast), "\n", file = file.path(out, "checks.txt"), append = TRUE)
}
app$stop()
writeLines(readLines(file.path(out, "checks.txt")))
