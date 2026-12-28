# The step of the first crash: a started engine (web server up, one trial worker run) loads qs2, duckdb and arrow for the
# first time inside a callback, then uses them, with a collection after each.
source(file.path(Sys.getenv("HUNT"), "common.R"))
load_imports()
finish(unit())
port <- httpuv::randomPort()
app <- shiny::shinyApp(shiny::fluidPage("x"), function(input, output, session) NULL)
step <- function() {
  say("dlls", length(getLoadedDLLs()))
  for (n in c("qs2", "duckdb", "arrow")) { say("load", n); requireNamespace(n, quietly = TRUE); say("loaded", n) }
  gc(); say("gc")
  f <- tempfile(fileext = ".parquet")
  arrow::write_parquet(data.frame(a = 1:2e4, b = as.character(1:2e4), c = runif(2e4)), f); say("written")
  x <- arrow::read_parquet(f); say("read")
  con <- DBI::dbConnect(duckdb::duckdb(), ":memory:"); DBI::dbGetQuery(con, sprintf("select count(*) n from read_parquet('%s')", gsub("\\\\", "/", f)))
  DBI::dbDisconnect(con, shutdown = TRUE); say("duckdb")
  y <- qs2::qs_deserialize(qs2::qs_serialize(x)); rm(x, y); gc(); say("gc2")
  later::later(function() { say("end"); shiny::stopApp() }, 0.5)
}
later::later(step, as.numeric(Sys.getenv("HUNT_WAIT", "0.2")))
shiny::runApp(app, host = "127.0.0.1", port = port, launch.browser = FALSE)
say("DONE")
