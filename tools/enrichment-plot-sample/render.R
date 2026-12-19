# Renders the integration enrichment plot of a synthetic STRING-shaped table (a sample for review; not a result). The table
# holds a Publications term with the best FDR, two terms that collide after the seven-word cut (one top, one bottom), a term
# whose direction is missing, and only Negative and Both among the best terms of one case (the colours are named).
# Runs after the package is installed (run-tests `scripts`); writes under out/enrichment-plot-sample.
out <- file.path("out", "enrichment-plot-sample")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
set.seed(1)
n <- 40L
category <- sample(c("Process", "Function", "Component", "KEGG", "Reactome"), n, replace = TRUE)
terms <- data.frame(category = category, termID = paste0("T", seq_len(n)),
    termDescription = paste("synthetic term number", seq_len(n), "of an enriched pathway with a long name"),
    genesMapped = sample(5:60, n, TRUE), genesInSet = sample(60:400, n, TRUE), enrichmentScore = round(stats::runif(n, 0.5, 4), 2),
    direction = sample(c("top", "bottom", "both ends"), n, TRUE, prob = c(0.5, 0.4, 0.1)),
    falseDiscoveryRate = 10^-stats::runif(n, 1.5, 9), method = "afc", stringsAsFactors = FALSE)
collide <- terms[1:2, ]
collide$termID <- c("GO:0051279", "GO:0051282")
collide$termDescription <- paste("regulation of release of sequestered calcium ion", c("into cytosol", "by sarcoplasmic reticulum"))
collide$direction <- c("top", "bottom")
collide$falseDiscoveryRate <- c(1e-10, 2e-10)
collide$category <- "Process"
extra <- terms[1:2, ]
extra$termID <- c("P1", "M1")
extra$termDescription <- c("a publication with the best FDR", "a term with no direction")
extra$category <- c("Publications", "Process")
extra$direction <- c("top", NA)
extra$falseDiscoveryRate <- c(1e-12, 1e-11)
terms <- rbind(terms, collide, extra)
value <- list(database = "string", factor = "Factor1", view = "proteomics", reference_route = list(a = 1), terms = terms)
written <- MultiScholaR:::integrationEnrichmentWriteFiles(value, "enrichment_Factor1_proteomics_string", out, out)
print(written)
print(attr(MultiScholaR:::integrationEnrichmentPlotTable(value), "unplaced"))
# a KEGG table with Down only
kegg <- list(database = "kegg", factor = "Factor2", view = "metabolomics", test = "camera", design_detail = list(x = 1),
    terms = data.frame(ID = paste0("hsa", 1:6), Description = paste("pathway", LETTERS[1:6]), setSize = 12L, Direction = "Down",
        pvalue = 1:6 * 1e-4, p.adjust = 1:6 * 2e-3, stringsAsFactors = FALSE))
print(MultiScholaR:::integrationEnrichmentWriteFiles(kegg, "enrichment_Factor2_metabolomics_kegg", out, out))
