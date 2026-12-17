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
if(!mode %in% c('report','full'))stop('Usage: Rscript run_application.R report|full [output]')
output <- if(length(args)>1)args[2L]else file.path(root,'outputs',if(mode=='full')'application'else'report')
app <- project_namespace(root,'application')
a <- if (mode == 'full') app$run_application_analysis(output) else app$archived_application(root)
destination <- output
project_export_tables(app$application_manuscript_tables(a),destination)
graphics <- project_graphics(root)
graphics$draw_application_figure(app$application_figure_data(a),file.path(destination,'figures','Figure_2'))
