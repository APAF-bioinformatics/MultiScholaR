# probe: where the proteomics lanes differ, under the fixture's Min Groups Required (1) and under the default (2).
probeState <- new.env()

test_that("probe: values at Min Groups Required 1 and 2", {
    real_settings <- guiEntryProtQcSettings
    real_digests <- guiEntryStateDigests
    env <- environment(guiEntryProtSteps)
    say <- function(...) message(paste("MG", paste0(...)))
    assign("guiEntryStateDigests", function(manager, cache) {
        history <- guiEntryHistory(manager)
        for (name in intersect(c("protein_intensity_filtered", "protein_replicate_filtered"), history)) {
            key <- paste(probeState$tag, name)
            if (isTRUE(probeState[[key]])) next
            probeState[[key]] <- TRUE
            x <- withWorkflowStateScope(manager, function() manager$getState(name))
            table <- as.data.frame(x@protein_quant_table)
            id <- x@protein_id_column
            say(key, " table ", digest::digest(table), " rows ", nrow(table), " design ", digest::digest(as.data.frame(x@design_matrix)),
                " args ", paste(sort(names(x@args)), collapse = "|"), " replicate_arg ",
                paste(deparse(x@args$removeProteinsWithOnlyOneReplicate), collapse = ""))
            if (identical(name, "protein_replicate_filtered")) probeState[[paste(probeState$tag, "kept")]] <- as.character(table[[id]])
            if (identical(name, "protein_intensity_filtered")) {
                runs <- as.character(x@design_matrix[[x@sample_id]])
                groups <- as.character(x@design_matrix[[x@group_id]])
                counts <- vapply(split(runs, groups), function(r) rowSums(!is.na(as.matrix(table[, r, drop = FALSE]))), numeric(nrow(table)))
                rownames(counts) <- table[[id]]
                probeState[[paste(probeState$tag, "counts")]] <- counts
                probeState[[paste(probeState$tag, "groups")]] <- table(groups)
            }
        }
        real_digests(manager, cache)
    }, envir = environment(guiEntryRunLane))
    for (groups in c(1, 2)) for (lane in c("prot_dia", "prot_tmt", "prot_lfq", "prot_lfq_fragpipe")) {
        assign("guiEntryProtQcSettings", function() utils::modifyList(real_settings(), list(min_groups = groups)), envir = env)
        probeState$tag <- paste0(lane, " mg", groups)
        record <- guiEntryRunLane(lane)
        for (step in record$steps) {
            say(probeState$tag, " STEP ", step$step, " states ", paste(names(step$states), substr(unlist(step$states), 1, 12), sep = "=", collapse = " "))
            say(probeState$tag, " ART ", step$step, " ", digest::digest(step$artifacts), " ",
                paste(basename(names(step$artifacts)), substr(vapply(step$artifacts, function(a) paste(unlist(a), collapse = ""), ""), 1, 10), sep = "=", collapse = " "))
            for (note in step$notifications) if (grepl("remain", note$message)) say(probeState$tag, " NOTE ", step$step, " ", note$message)
        }
        kept <- probeState[[paste(probeState$tag, "kept")]]
        counts <- probeState[[paste(probeState$tag, "counts")]]
        say(probeState$tag, " KEPT ", length(kept), " groups ", paste(names(probeState[[paste(probeState$tag, "groups")]]), probeState[[paste(probeState$tag, "groups")]], collapse = " "))
        if (length(kept)) for (p in kept[rowSums(counts[kept, , drop = FALSE] >= 2) < 2]) say(probeState$tag, " ONEGROUP ", p, " ",
            paste(colnames(counts), counts[p, ], sep = ":", collapse = " "))
    }
    assign("guiEntryProtQcSettings", real_settings, envir = env)
    assign("guiEntryStateDigests", real_digests, envir = environment(guiEntryRunLane))
    expect_true(TRUE)
})
