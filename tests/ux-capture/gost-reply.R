# Throwaway: what the real g:Profiler service sends back for lists with no term (public gene names only).
dir.create("ux-out", showWarnings = FALSE)
ask <- function(label, genes, threshold = 0.05, sources = "GO:BP") {
  cat("\n=====", label, "\n")
  body <- jsonlite::toJSON(list(organism = jsonlite::unbox("hsapiens"), query = genes, sources = I(sources),
    user_threshold = jsonlite::unbox(threshold), all_results = jsonlite::unbox(FALSE),
    significance_threshold_method = jsonlite::unbox("g_SCS")), auto_unbox = FALSE)
  raw <- system2("curl", c("-s", "-m", "60", "-w", shQuote("\nHTTP %{http_code}"), "-H",
    shQuote("Content-Type: application/json"), "-d", shQuote(body),
    "https://biit.cs.ut.ee/gprofiler/api/gost/profile/"), stdout = TRUE)
  text <- paste(raw, collapse = "\n")
  cat("length", nchar(text), "\n", substr(text, 1, 400), "\n...\n", substr(text, max(1, nchar(text) - 200), nchar(text)), "\n")
}
ask("unrecognised names", c("NOTAGENE1", "NOTAGENE2"))
ask("real genes, a threshold nothing passes", c("TP53", "BRCA1", "EGFR"), threshold = 1e-300)
ask("one real gene, a source without a hit", "TP53", sources = "HP", threshold = 1e-200)
ask("real genes with terms", c("TP53", "BRCA1", "EGFR"))
reply <- gprofiler2:::gprofiler_request(file.path(gprofiler2::get_base_url(), "api", "gost", "profile/"),
  jsonlite::toJSON(list(organism = jsonlite::unbox("hsapiens"), query = c("NOTAGENE1"), sources = I("GO:BP")),
    auto_unbox = FALSE))
cat("\nparsed names:", names(reply), "\n"); str(reply$result)
