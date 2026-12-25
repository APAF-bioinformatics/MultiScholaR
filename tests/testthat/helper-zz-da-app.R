# Temporary app probe for the differential analysis repairs (not for merge): prints what the page and the files hold.

da_obs <- function(name, ...) cat(sprintf("\nOBS %s: %s\n", name, paste(c(...), collapse = " | ")))

da_js <- function(driver, script) tryCatch(as.character(driver$get_js(script) %||% ""), error = function(e) paste("JS-ERR", conditionMessage(e)))

da_text <- function(driver, selector) da_js(driver, sprintf(
    "(function(){var e=document.querySelector(%s); return e ? e.innerText.replace(/\\n+/g,' / ').slice(0,4000) : '<absent>';})()",
    jsonlite::toJSON(selector, auto_unbox = TRUE)))

da_page <- function(driver, omic, label) {
    ns <- paste0(omic, "_workflow-", if (omic == "proteomics") "differential_expression" else "de", "-")
    for (id in c("da_status", "da_summary_stats")) da_obs(paste(label, id), da_text(driver, paste0("#", ns, id)))
    tabs <- sprintf("#%sda_results_tabs", ns)
    count <- suppressWarnings(as.integer(da_js(driver, sprintf("document.querySelectorAll('%s a').length", tabs))))
    for (i in seq_len(if (is.na(count)) 0L else count) - 1L) {
        da_js(driver, sprintf("(function(){document.querySelectorAll('%s a')[%d].click(); return 1;})()", tabs, i))
        Sys.sleep(8)
        pane <- da_js(driver, sprintf(paste0("(function(){var p=[].slice.call(document.querySelectorAll('.tab-pane.active'))",
            ".filter(function(e){return e.offsetParent!==null && e.querySelector('[id^=\"%s\"]');}).pop();",
            "if(!p) return '<nopane>'; var t=p.innerText.replace(/\\n+/g,' / ').slice(0,2500);",
            "var a=[].slice.call(p.querySelectorAll('img')).map(function(i){return i.alt;});",
            "var f=[].slice.call(p.querySelectorAll('iframe')).map(function(i){try{return i.contentDocument.body.innerText.replace(/\\n+/g,' / ').slice(0,600);}catch(e){return 'blocked';}});",
            "return t+' ||IMG-ALT: '+a.join(' ;; ')+' ||IFRAMES('+f.length+'): '+f.join(' ;; ');})()"), ns))
        da_obs(paste(label, "subtab", i), pane)
    }
}

da_notices <- function(driver, label) {
    da_obs(paste(label, "notifications"), da_text(driver, "#shiny-notification-panel"))
    da_obs(paste(label, "modal"), da_text(driver, "#shiny-modal .modal-content"))
    da_obs(paste(label, "disconnected"), da_js(driver, "document.getElementById('shiny-disconnected-overlay') ? 'yes' : 'no'"))
}

da_dismiss <- function(driver) {
    da_js(driver, "(function(){var b=[].slice.call(document.querySelectorAll('#shiny-modal button')).filter(function(e){return /cancel|dismiss|close|ok/i.test(e.innerText);})[0]; if(b) b.click(); return 1;})()")
    Sys.sleep(3)
}

da_files <- function(base_dir) {
    files <- list.files(base_dir, recursive = TRUE)
    da_obs("files", grep("da_|DA_|Heatmap|heatmap|Volcano|volcano|publication", files, value = TRUE, ignore.case = TRUE))
    tables <- grep("(da_|DA_|differential).*[.](csv|tsv)$", files, value = TRUE, ignore.case = TRUE)
    for (file in utils::head(tables, 8L)) {
        table <- utils::read.table(file.path(base_dir, file), header = TRUE, sep = if (grepl("tsv$", file)) "\t" else ",",
            quote = "\"", comment.char = "", check.names = FALSE)
        da_obs(paste("columns", file), sprintf("%d rows", nrow(table)), names(table))
        before <- grep("^(raw|log2_before_normalisation)[.]", names(table))
        other <- setdiff(seq_along(table), before)
        key <- do.call(order, lapply(table[utils::head(other, 3L)], as.character))
        da_obs(paste("hash statistics", file), digest::digest(table[key, other, drop = FALSE]))
        if (length(before)) {
            values <- unlist(table[key, before], use.names = FALSE)
            da_obs(paste("before-values", file), digest::digest(unname(values)), signif(stats::quantile(values, c(0, .5, 1), na.rm = TRUE), 5))
        }
    }
}

da_download <- function(driver, omic, label) {
    ns <- paste0(omic, "_workflow-", if (omic == "proteomics") "differential_expression" else "de", "-")
    tryCatch({
        path <- driver$get_download(paste0(ns, "download_da_results"))
        lines <- readLines(path)
        da_obs(paste(label, "download"), sprintf("%d lines", length(lines)), utils::head(lines, 3L))
    }, error = function(e) da_obs(paste(label, "download"), paste("ERROR", conditionMessage(e))))
}

da_logs <- function(driver) {
    logs <- tryCatch(as.data.frame(driver$get_logs()), error = function(e) NULL)
    if (!is.null(logs)) da_obs("server errors", utils::head(unique(grep("Error|error in", logs$message, value = TRUE)), 25L))
}

da_sample_values <- function(base_dir) {
    samples <- c("control", "WT_a", "wt_4", "wt_5", "plain", "treated", "ko_3", "ko_4")
    read <- function(file) tryCatch(utils::read.table(file.path(base_dir, file), header = TRUE, quote = "\"", comment.char = "",
        sep = if (grepl("tsv$", file)) "\t" else ",", check.names = FALSE), error = function(e) NULL)
    files <- grep("[.](csv|tsv)$", list.files(base_dir, recursive = TRUE), value = TRUE)
    tables <- stats::setNames(lapply(files, read), files)
    matrices <- Filter(function(t) !is.null(t) && all(samples %in% names(t)) && "Protein.Ids" %in% names(t), tables)
    da_obs("sample matrices", names(matrices))
    for (file in files) {
        long <- tables[[file]]
        columns <- grep("^(log2norm|log2_before_normalisation)[.]", names(long), value = TRUE)
        if (!length(columns) || !"Protein.Ids" %in% names(long)) next
        da_obs(paste("per-sample columns", file), columns)
        for (column in columns) da_obs("digest", column,
            digest::digest(signif(long[[column]][order(long$Protein.Ids, method = "radix")], 6)))
        for (column in columns) {
            sample <- sub("[.][^.]+$", "", sub("^[^.]+[.]", "", column))
            found <- unlist(lapply(names(matrices), function(m) {
                rows <- match(long$Protein.Ids, matrices[[m]]$Protein.Ids)
                hit <- samples[vapply(samples, function(s) isTRUE(all.equal(long[[column]], matrices[[m]][[s]][rows],
                    tolerance = 1e-8, check.attributes = FALSE)), logical(1L))]
                if (length(hit)) paste(hit, "in", basename(m))
            }))
            own <- any(startsWith(found %||% "", paste0(sample, " in ")))
            da_obs("column", basename(file), column, if (own) "OWN" else "NOT-OWN", found)
        }
    }
}
