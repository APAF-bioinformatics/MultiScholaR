# Renders the integration enrichment plot of a synthetic STRING-shaped table (a sample for review; not a result).
# Runs after the package is installed (run-tests `scripts`); writes under out/enrichment-plot-sample.
out <- file.path("out", "enrichment-plot-sample")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(1)
n <- 40L
category <- sample(c("Process", "Function", "Component", "KEGG", "Reactome", "Publications"), n, replace = TRUE)
terms <- data.frame(category = category, termID = paste0("T", seq_len(n)),
    termDescription = paste("synthetic term number", seq_len(n), "of an enriched pathway with a long name"),
    genesMapped = sample(5:60, n, TRUE), genesInSet = sample(60:400, n, TRUE), enrichmentScore = round(stats::runif(n, 0.5, 4), 2),
    direction = sample(c("top", "bottom", "both ends"), n, TRUE, prob = c(0.5, 0.4, 0.1)),
    falseDiscoveryRate = 10^-stats::runif(n, 1.5, 9), method = "afc", stringsAsFactors = FALSE)
value <- list(database = "string", factor = "Factor1", view = "proteomics", terms = terms)
written <- MultiScholaR:::integrationEnrichmentWriteFiles(value, "enrichment_Factor1_proteomics_string", out, out)
print(written)
