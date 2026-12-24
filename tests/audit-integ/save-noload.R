source("R/utils_save_figure.R"); suppressMessages(library(ggplot2)); options(warn=-1)
p <- ggplot(data.frame(x=1,y=1),aes(x,y))+geom_point(); setwd(commandArgs(TRUE)[1])
png("user.png"); d<-dev.cur(); r<-tryCatch({saveFigureFile("x.pdf",p,width=4,height=3);"returned ok"},error=function(e)conditionMessage(e))
cat("saveFigureFile:",r,"| x.pdf exists",file.exists("x.pdf"),"| earlier device still open",d %in% dev.list(),"\n")
graphics.off(); openFigurePdf("y.pdf"); cat("openFigurePdf: devices",length(dev.list()),"\n"); print(p); graphics.off(); cat("y.pdf",file.exists("y.pdf"),"files:",list.files(),"\n")
cat("note:",is.null(saveFigurePdfNote("x.pdf")),"\n")
open2 <- function(path,width=7,height=7,onefile=TRUE,cairo=capabilities("cairo"),bg="white",...){ n<-length(dev.list())
 if(isTRUE(unname(cairo))) suppressWarnings(cairo_pdf(path,width=width,height=height,onefile=onefile,bg=bg)); if(length(dev.list())==n) pdf(path,width=width,height=height,onefile=onefile,bg=bg)}
ggsave("z.pdf",p,width=4,height=3,device=function(filename,width,height,bg="white",...)open2(filename,width,height,bg=bg)); cat("repair z.pdf",file.size("z.pdf"),"devs",length(dev.list()),"\n")
