# Check of the capture and control tool on a tiny synthetic page (no MultiScholaR workflow), from the package root:
#   MULTISCHOLAR_UX_CAPTURE_DIR=ux-out Rscript tests/ux-capture/self-test.R
# The page repeats what made the first runs crawl (an output recalculating every 250 ms) and has a button that never
# returns, a download, a pop-up, a tab set and ordinary inputs. Exits 1 if any check fails.

root <- Sys.getenv("MULTISCHOLAR_UX_CAPTURE_DIR")
if (!nzchar(root)) stop("MULTISCHOLAR_UX_CAPTURE_DIR is not set")
out <- file.path(root, "self-test")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
out <- normalizePath(out)
for (file in c("capture.R", "pages.R", "controls.R")) sys.source(file.path("tests", "ux-capture", file), envir = globalenv())

app <- function() {
  ui <- shiny::fluidPage(
    shiny::tabsetPanel(id = "tabs",
      shiny::tabPanel("One", shiny::actionButton("ok", "Say hello"), shiny::actionButton("popup", "Open pop-up"),
        shiny::downloadButton("table", "Download table"), shiny::numericInput("number", "A number", 5),
        shiny::selectInput("letter", "A letter", c("a", "b", "c")), shiny::checkboxInput("box", "A box"),
        shiny::fileInput("file", "A file"), shiny::textOutput("said")),
      shiny::tabPanel("Two", shiny::actionButton("hang", "Never returns"), shiny::actionButton("after", "After the hang"))),
    shiny::div(style = "visibility:hidden", shiny::textOutput("test_state_digest")))
  server <- function(input, output, session) {
    output$test_state_digest <- shiny::renderText({ shiny::invalidateLater(250); Sys.sleep(0.05); format(Sys.time(), "%OS3") })
    shiny::outputOptions(output, "test_state_digest", suspendWhenHidden = FALSE)
    output$said <- shiny::renderText(if (input$ok) "hello" else "")
    shiny::observeEvent(input$popup, shiny::showModal(shiny::modalDialog("A pop-up", footer = shiny::tagList(
      shiny::modalButton("Cancel"), shiny::actionButton("yes", "Yes", class = "btn-primary")))))
    shiny::observeEvent(input$yes, { shiny::removeModal(); shiny::showNotification("confirmed") })
    shiny::observeEvent(input$hang, Sys.sleep(600))
    output$table <- shiny::downloadHandler("table.csv", function(file) utils::write.csv(data.frame(a = 1:3), file, row.names = FALSE))
  }
  shiny::shinyApp(ui, server)
}

make <- function(name) {
  x <- new.env()
  x$dir <- out
  x$project_root <- tempfile("self-"); dir.create(x$project_root)
  x$driver <- shinytest2::AppDriver$new(app(), name = name, width = 1440L, height = 900L, load_timeout = 120000L, timeout = 60000L)
  .ux$console_seen <- 0L
  x
}
close <- function(x) tryCatch(uxBounded(x$driver$stop(), 30), error = function(e) cat("stop:", conditionMessage(e), "\n"))

started <- Sys.time()
uxCaptureStart(out)
x <- make("journey")
for (i in 1:3) uxShot(x$driver, paste0("shot", i), "self-test", force = TRUE)
uxPagePass(x$driver, out, deadline = Sys.time() + 180)
close(x)
.uxc$limit <- 20L
.uxc$sweep_home <- TRUE
done <- uxControlPhase("after", make, function(x) TRUE, close, 420, finding = function(...) cat("finding", ..., "\n"))
uxWriteControls(out)
uxWriteInventory()

controls <- jsonlite::fromJSON(file.path(out, "controls.json"), simplifyVector = FALSE)$controls
result <- function(id) paste(unlist(lapply(Filter(function(r) identical(r$id, id) && isTRUE(r$operated), controls), `[[`, "result")), collapse = "; ")
a11y <- jsonlite::fromJSON(file.path(out, "a11y.json"), simplifyVector = FALSE)
downloads <- jsonlite::fromJSON(file.path(out, "downloads", "downloads.json"), simplifyVector = FALSE)
pngs <- list.files(out, "[.]png$", full.names = TRUE)
checks <- c(
  "button operated" = grepl("page changed", result("ok")),
  "pop-up seen" = grepl("dialog", result("popup")),
  "dialog buttons operated" = nzchar(result("yes")),
  "hang reported as timed out" = grepl("timed out", result("hang")),
  "control after the hang operated" = nzchar(result("after")),
  "download opens" = any(grepl("^yes", vapply(downloads, function(d) d$opens %||% "", ""))),
  "download operated in the control test" = grepl("downloaded", result("table")),
  "number, select, box, file operated" = all(nzchar(vapply(c("number", "letter", "box", "file"), result, ""))),
  "axe ran on both tabs" = sum(vapply(a11y, function(p) !is.null(p$axe$passes), logical(1))) >= 2L,
  "tab walk visited elements" = isTRUE(a11y[[1L]]$keyboard$visited > 3L),
  "PNGs written and not tiny" = length(pngs) >= 4L && all(file.size(pngs) > 3000),
  "a capture takes under 20 s" = max(diff(file.mtime(sort(pngs[grepl("shot", pngs) & grepl("@1366", pngs)])))) < 20,
  "under 8 minutes" = as.numeric(difftime(Sys.time(), started, units = "mins")) < 8
)
for (name in names(checks)) cat(sprintf("SELF-TEST %-40s %s\n", name, if (isTRUE(checks[[name]])) "PASS" else "FAIL"))
for (r in controls) cat("control", r$phase, r$control, "|", r$result %||% r$reason, "\n")
cat(sprintf("SELF-TEST minutes %.1f\n", as.numeric(difftime(Sys.time(), started, units = "mins"))))
if (!all(vapply(checks, isTRUE, logical(1)))) quit(save = "no", status = 1L)
