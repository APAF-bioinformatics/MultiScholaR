# An engine with a busy worker, to be ended by force: the state before the starts that crashed.
source(file.path(Sys.getenv("HUNT"), "common.R"))
if (nzchar(Sys.getenv("HUNT_WORKER"))) {
  load_imports()
  for (n in c("qs2", "duckdb", "arrow")) requireNamespace(n, quietly = TRUE)
  repeat {
    f <- tempfile(fileext = ".parquet"); d <- data.frame(a = 1:2e5, b = as.character(1:2e5), c = runif(2e5))
    arrow::write_parquet(d, f); arrow::read_parquet(f); qs2::qs_deserialize(qs2::qs_serialize(d))
    con <- DBI::dbConnect(duckdb::duckdb(), ":memory:")
    DBI::dbGetQuery(con, sprintf("select b, sum(c) from read_parquet('%s') group by b", gsub("\\\\", "/", f))); DBI::dbDisconnect(con, shutdown = TRUE)
    limma::eBayes(limma::lmFit(matrix(rnorm(2e5), ncol = 12), cbind(1, rep(0:1, each = 6)))); unlink(f)
  }
}
load_imports()
for (n in c("qs2", "duckdb", "arrow")) requireNamespace(n, quietly = TRUE)
Sys.setenv(HUNT_WORKER = "1")
p <- processx::process$new(file.path(R.home("bin"), "Rscript.exe"), c("--vanilla", file.path(Sys.getenv("HUNT"), "victim.R")),
  stdout = tempfile(), stderr = "2>&1", cleanup = TRUE, cleanup_tree = TRUE)
repeat { p$is_alive(); Sys.sleep(0.1) }
