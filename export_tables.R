entry <- tryCatch(sys.frame(1)$ofile,error=function(e)NULL)
args <- if(is.null(entry))commandArgs(trailingOnly=TRUE)else character()
if(is.null(entry)) {
    files <- grep("^--file=",commandArgs(),value=TRUE)
    if(length(files))entry <- sub("^--file=","",files[1L])
}
if(is.null(entry))stop("Run with Rscript or source this file with UTF-8 encoding.")
root <- dirname(normalizePath(entry,mustWork=TRUE))
source(file.path(root,"R","project.R"),encoding="UTF-8")
project_report(root,figures=FALSE)
