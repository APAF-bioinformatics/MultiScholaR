source("R/utils_save_figure.R"); library(ggplot2)
out <- commandArgs(TRUE)[1]; dir.create(out, showWarnings=FALSE); setwd(out)
g <- "\u03b2-lactam \u0391\u03a9 a\u0301cute \u00e9 \u4e2d \u2212 \u2265"
p <- ggplot(data.frame(x=1:3,y=1:3,z=letters[1:3]), aes(x,y,fill=z)) + geom_col(alpha=.5) + labs(title=g)
say <- function(...) cat(..., "\n")
say("cap", capabilities("cairo"))
v <- function(e) withCallingHandlers(tryCatch({e;"ok"}, error=function(e) paste("ERROR", conditionMessage(e))), warning=function(w){say("  warn:",conditionMessage(w)); invokeRestart("muffleWarning")})
size <- function(f) say("  pages", pdftools::pdf_length(f), "size", unlist(pdftools::pdf_pagesize(f)[1,5:6]))
txt <- function(f) say("  text:", substr(gsub("\\s+"," ",paste(pdftools::pdf_text(f), collapse="|")),1,60), "| fonts:", pdftools::pdf_fonts(f)$name)
r <- saveFigureFile("a.pdf", p, width=10, height=5, units="in", dpi=300, bg="white"); size("a.pdf"); txt("a.pdf")
say("open devices after", length(dev.list()))
saveFigureFile("mm.PDF", p, width=100, height=50, units="mm", dpi=300); size("mm.PDF")
v(saveFigureFile("b.pdf", p, width=10, height=5, units="in", dpi=300, bg="white", cairo=FALSE)); txt("b.pdf")
v(saveFigureFile("named.pdf", p, width=4, height=5, cairo=NA)); 
for (e in c("png","svg")) { saveFigureFile(paste0("s.",e),p,width=4,height=3,units="in",dpi=100); ggsave(paste0("g.",e),p,width=4,height=3,units="in",dpi=100)
 say(e,"same as ggsave", identical(unname(tools::md5sum(paste0("s.",e))), unname(tools::md5sum(paste0("g.",e))))) }
# failing plot, with an earlier device open
pdf("other.pdf"); before <- dev.cur()
bad <- ggplot(data.frame(x=1), aes(x, nothere)) + geom_point()
say("bad build", v(saveFigureFile("bad.pdf", bad, width=4, height=3))); say("  devs", names(dev.list()), "cur same", identical(dev.cur(),before), "file", file.size("bad.pdf"))
late <- ggplot(data.frame(x=1,y=1),aes(x,y))+geom_point()
GeomBad <- ggproto("GeomBad", GeomPoint, draw_panel=function(...) grid::grob(cl="badgrob"))
drawDetails.badgrob <- function(x, recording) stop("late failure"); registerS3method("drawDetails","badgrob",drawDetails.badgrob, asNamespace("grid"))
late <- late + layer(geom=GeomBad, stat="identity", position="identity")
file.copy("a.pdf","late.pdf"); say("late", v(saveFigureFile("late.pdf", late, width=4, height=3))); say("  devs", names(dev.list()), "cur same", identical(dev.cur(),before), "size", file.size("late.pdf"))
v(ggsave("late0.pdf", late, width=4, height=3)); say("  ggsave late size", file.size("late0.pdf"))
dev.off()
# paths
for (n in c("a%b.pdf","100%d.pdf","sp ace \u00e9\u03b2.pdf")) for (f in list(saveFigureFile, function(...) ggsave(...), function(p2,q,...) {openFigurePdf(p2,4,3); print(q); dev.off()})) { say(n, v(f(n,p,width=4,height=3)), "exists", file.exists(n), "| files:", list.files(pattern="^(a%|a|100|sp).*pdf$")); unlink(n) }
say("missing dir", v(saveFigureFile("no/such/x.pdf", p, width=4,height=3)), "devs", length(dev.list()))
say("missing dir open", v(openFigurePdf("no/such/x.pdf")), "devs", length(dev.list())); while(length(dev.list())) dev.off()
for (cc in c(TRUE,FALSE)) { f <- sprintf("pages%s.pdf",cc); openFigurePdf(f,5,4,cairo=cc); say("cur",names(dev.cur())); for(i in 1:3) print(p+labs(subtitle=i)); dev.off(); size(f); txt(f)}
say("note", saveFigurePdfNote(c("a.png","b.PDF"),cairo=FALSE)); say("null", is.null(saveFigurePdfNote("a.png",FALSE)), is.null(saveFigurePdfNote(character(),FALSE)), is.null(saveFigurePdfNote(NULL,FALSE)), is.null(saveFigurePdfNote("a.pdf")))
list.files()
