# The step of the second crash: an engine that has finished work draws a heat map, answers the page, and idles while
# finished workers, database connections and readers are collected. 60 rounds in one process.
source(file.path(Sys.getenv("HUNT"), "common.R"))
load_imports()
for (n in c("qs2", "duckdb", "arrow", "ComplexHeatmap")) suppressMessages(requireNamespace(n, quietly = TRUE))
rounds <- as.integer(Sys.getenv("HUNT_ROUNDS", "60")); i <- 0L
ui <- shiny::fluidPage(shiny::plotOutput("hm"), shiny::textOutput("t"))
f <- tempfile(fileext = ".parquet")
arrow::write_parquet(data.frame(a = 1:5e4, b = as.character(1:5e4), c = runif(5e4)), f)
app <- shiny::shinyApp(ui, function(input, output, session) NULL)
draw <- function() {
  m <- matrix(rnorm(16 * 8), 16, dimnames = list(paste0("p", 1:16), paste0("s", 1:8)))
  g <- tempfile(fileext = ".png")
  dev <- if (i %% 2L) ragg::agg_png(g, 800, 600) else grDevices::png(g, 800, 600)
  ht <- ComplexHeatmap::Heatmap(m, name = "z", row_split = 4); ComplexHeatmap::draw(ht)
  grDevices::dev.off(); unlink(g)
}
work <- function() {
  i <<- i + 1L
  say("round", i)
  u <- unit("invisible(1)"); if (i %% 2L) finish(u); rm(u)
  s <- arrow::ReadableFile$create(f); r <- arrow::ParquetFileReader$create(s); r$ReadTable(); rm(s, r)
  con <- DBI::dbConnect(duckdb::duckdb(), ":memory:"); DBI::dbGetQuery(con, "select 1"); rm(con)
  say("draw"); draw(); say("drawn")
  later::later(function() { gc(); say("gc") }, 0.3)
  if (i >= rounds) later::later(function() { say("end"); shiny::stopApp() }, 1) else later::later(work, 0.7)
}
beat <- function() { ps::ps_is_running(ps::ps_handle()); later::later(beat, 0.1) }
later::later(work, 0.2); later::later(beat, 0.1)
if (nzchar(Sys.getenv("HUNT_TORTURE"))) gctorture2(as.integer(Sys.getenv("HUNT_TORTURE")), wait = 1000)
port <- as.integer(Sys.getenv("HUNT_PORT")); shiny::runApp(app, host = "127.0.0.1", port = port, launch.browser = FALSE)
say("DONE")
