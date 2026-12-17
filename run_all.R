entry <- tryCatch(sys.frame(1)$ofile,error=function(e)NULL)
args <- if(is.null(entry))commandArgs(trailingOnly=TRUE)else character()
if(is.null(entry)) {
    files <- grep("^--file=",commandArgs(),value=TRUE)
    if(length(files))entry <- sub("^--file=","",files[1L])
}
if(is.null(entry))stop("Run with Rscript or source this file with UTF-8 encoding.")
root <- dirname(normalizePath(entry,mustWork=TRUE))
source(file.path(root,"R","project.R"),encoding="UTF-8")
mode <- if(length(args))args[1L]else'report'
if(!mode %in% c('report','full'))stop('Usage: Rscript run_all.R report|full [repetitions] [workers]')
if(mode=='report') {
    project_report(root)
} else {
    repetitions <- if(length(args)>1)as.integer(args[2L])else 100L
    workers <- if(length(args)>2)as.integer(args[3L])else 1L
    application_dir <- file.path(root,'outputs','application')
    if (dir.exists(application_dir))
        stop('Move the previous outputs/application directory before starting a new fit.')
    d <- project_simulation(root,'full',repetitions,workers)
    app <- project_namespace(root,'application')
    a <- app$run_application_analysis(application_dir)
    project_report(root,d,a,destination=file.path(root,'outputs','full'))
}
