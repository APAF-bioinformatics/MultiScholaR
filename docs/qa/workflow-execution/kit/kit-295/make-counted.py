# Generates counted.R from lifecycle.R: the per-unit part of the lifecycle is run once for every unit of a counted request (the ticket is fetched and
# prepared ONCE). Usage: python3 make-counted.py   (writes counted.R beside it). The units come from the `units=` token of the request's `only` argument:
# `units=<id>[,<id>...]` or `units=re:<regex>` (no semicolon or comma inside a regex).
import re, os
here = os.path.dirname(os.path.abspath(__file__))
L = open(os.path.join(here, "lifecycle.R")).read().split("\n")
def find(pat, start=0):
    for i in range(start, len(L)):
        if re.search(pat, L[i]): return i
    raise SystemExit("pattern not found: " + pat)
i_units = find(r'^units <- prep\$units')
i_unit_check = find(r'^if \(is.null\(units\[\[unit_id\]\]\)\) stop')
i_final = find(r'^sink\(type = "message"\); sink\(type = "output"\)')
head = L[:i_units + 1]
body = L[i_unit_check:i_final]
tail = L[i_final:]
sel = '''# counted: the units of this request, from the `units=` token of `only`
unit_tok <- { t <- strsplit(only, ";", fixed = TRUE)[[1L]]; t <- t[startsWith(t, "units=")]; if (length(t)) sub("^units=", "", t[[1L]]) else "" }
unit_ids <- if (startsWith(unit_tok, "re:")) grep(sub("^re:", "", unit_tok), names(units), value = TRUE) else if (nzchar(unit_tok)) strsplit(unit_tok, ",", fixed = TRUE)[[1L]] else unit_id
if (!length(unit_ids)) stop("no unit of the request is prepared: ", unit_tok, call. = FALSE)
k295Write(data.frame(unit = unit_ids), file.path(out, "units-of-request.tsv"))
out_root <- out'''.split("\n")
loop = ['for (unit_id in unit_ids) {', '    out <- file.path(out_root, gsub("[^A-Za-z0-9_.-]", "_", unit_id)); dir.create(out, recursive = TRUE, showWarnings = FALSE)'] + ["    " + x for x in body] + ['}']
# the final prints of the lifecycle (summary tables of the last unit) are not repeated: only the sinks are restored
fin = ['sink(type = "message"); sink(type = "output")', 'cat(sprintf("counted request: %d unit(s)\\n", length(unit_ids)))']
open(os.path.join(here, "counted.R"), "w").write("\n".join(head + sel + loop + fin) + "\n")
print("counted.R written:", len(head), "head lines,", len(body), "body lines")
