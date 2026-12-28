# Audit only, never merged. Synthetic. The figures' titles, sides and plotted data, printed to compare head and base.
show <- function(name, plot) {
    b <- ggplot2::ggplot_build(plot)
    keep <- lapply(b$data, function(l) l[, intersect(c("x", "y", "xmin", "xmax", "ymin", "ymax", "colour", "fill", "label", "PANEL"), names(l))])
    keep <- lapply(keep, function(l) { l[] <- lapply(l, function(v) if (is.numeric(v)) signif(as.numeric(v), 8) else as.character(v)); l })
    cat("AUDP", name, "|", plot$labels$title, "| data", digest::digest(keep), "\n")
    invisible(plot)
}
test_that("audit: titles and data", {
    n <- 60L; lfc <- c(rep(3, 20), rep(-3, 5), rep(0.1, 35)); p <- c(rep(1e-6, 25), rep(0.6, 35)); fdr <- stats::p.adjust(p, "BH")
    long <- c("2h_Knockout_high_dose_treated_with_compound", "2h_Knockout")
    for (pair in list(c("KO", "WT"), long, c("KO.1", "KO"), c("24h", "2h"))) for (rev in c(FALSE, TRUE)) {
        g <- if (rev) rev(pair) else pair; s <- if (rev) -1 else 1
        built <- buildOmicsDesignSaveContrastsTable(data.frame(contrast_name = paste0(g[1], ".vs.", g[2]), numerator = g[1], denominator = g[2]), "~ 0 + group")
        fr <- built$friendly_names; raw <- built$contrasts; tag <- paste(g, collapse = "/")
        rows <- function(id) { o <- data.frame(comparison = raw, friendly_name = fr, assay = "A1", logFC = s * lfc, raw_pvalue = p, fdr_value_bh = fdr, fdr_qvalue = fdr, significant = ifelse(fdr < .05, ifelse(s * lfc > 0, "Up", "Down"), "NS")); o[[paste0(id, "_id")]] <- o[[paste0(id, "_name")]] <- paste0("F", 1:n); o }
        show(paste("lipid", tag), generateLipidDAVolcanoStatic(list(da_lipids_long = rows("lipid")), fr, show_labels = FALSE))
        v <- show(paste("metab", tag), generateMetabDAVolcanoStatic(list(da_metabolites_long = rows("metabolite")), fr, show_labels = FALSE))
        cat("AUDP width", tag, "| title inch at size:", grid::convertWidth(grid::grobWidth(grid::textGrob(v$labels$title, gp = grid::gpar(fontsize = 16))), "in", TRUE), "\n")
        prot <- data.frame(comparison = fr, Protein.Ids = paste0("P", 1:n), log2FC = s * lfc, raw_pvalue = p, fdr_qvalue = fdr, fdr_value_bh = fdr)
        show(paste("prot", tag), suppressMessages(generateProtDAVolcanoStatic(list(da_proteins_long = prot), fr, show_labels = FALSE)))
        genes <- data.frame(GeneID = paste0("g", 1:n), DisplaySymbol = paste0("s", 1:n), logFC = s * lfc, PValue = p, FDR = fdr)
        show(paste("trx", tag), trxVolcano(genes, fr)$plot); show(paste("trxbar", tag), trxSignificanceBar(genes, fr)$plot %||% trxSignificanceBar(genes, fr))
        terms <- list(result = data.frame(source = "GO:BP", p_value = 0.01, term_size = 10L, intersection_size = 3L, term_name = "a term", term_id = "GO:1"), meta = list(query_metadata = list(user_threshold = 0.05)))
        for (dir in c("up", "down")) show(paste("enrich", tag, dir), buildEnrichmentGgplot(terms, fr, dir))
    }
    expect_true(TRUE)
})
test_that("audit: every step a route can record has the name of its tab", {
    known <- setdiff(unique(unlist(regmatches(x <- unlist(lapply(list.files(test_path("..", "..", "R"), "[.]R$", full.names = TRUE), readLines, warn = FALSE)), gregexpr('"(1|2|3|4|5|6|7|8|9|10|11|12|13|14)_[a-zA-Z0-9_]+"', x)))), character())
    if (exists("protStepDisplayLabels")) for (k in gsub('"', "", known)) cat("AUDS", k, "=>", protStepDisplayLabels(k), "\n")
    expect_true(TRUE)
})
