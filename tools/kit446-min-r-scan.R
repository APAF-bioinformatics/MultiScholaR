# KIT-446: the highest `Depends: R (>= x)` among the packages of the lock, read from the library the run installed
# (the KIT-134 snapshot library on R 4.6.1), not from available.packages(). Run as a run-tests `scripts` entry from the
# package root. Prints one line per requirement above 0 and the maximum with the packages that set it.
lock <- jsonlite::read_json(file.path("packaging", "multischolar.lock.json"))
rows <- lock$Packages
names_hard <- names(Filter(function(p) identical(p$Closure, "hard"), rows))
names_all <- names(rows)
installed <- installed.packages(fields = "Depends")
pick <- function(pkgs) {
    pkgs <- intersect(pkgs, rownames(installed))
    dep <- installed[pkgs, "Depends"]
    found <- regmatches(dep, regexpr("R \\(>= *[0-9][0-9.-]*\\)", dep))
    req <- sub("^R \\(>= *([0-9][0-9.-]*)\\)$", "\\1", found)
    names(req) <- pkgs[!is.na(dep) & grepl("R \\(>= *[0-9][0-9.-]*\\)", dep)]
    req
}
report <- function(label, pkgs) {
    req <- pick(pkgs)
    cat(sprintf("KIT446 %s: %d lock names, %d installed, %d with an R requirement\n", label, length(pkgs),
        length(intersect(pkgs, rownames(installed))), length(req)))
    if (length(req)) {
        top <- req[order(package_version(req), decreasing = TRUE)]
        print(utils::head(data.frame(package = names(top), requires_R = unname(top)), 10L), row.names = FALSE)
        max_v <- max(package_version(req))
        cat(sprintf("KIT446 %s: maximum R requirement R (>= %s) set by %s\n", label, as.character(max_v),
            paste(names(req)[package_version(req) == max_v], collapse = ", ")))
    } else cat(sprintf("KIT446 %s: no package states R (>= x)\n", label))
}
cat(sprintf("KIT446 R %s, lock hard %d, lock total %d\n", getRversion(), length(names_hard), length(names_all)))
report("hard closure", names_hard)
report("whole lock", names_all)
