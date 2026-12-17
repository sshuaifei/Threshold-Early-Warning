entry <- tryCatch(sys.frame(1)$ofile,error=function(e)NULL)
args <- if(is.null(entry))commandArgs(trailingOnly=TRUE)else character()
if(is.null(entry)) {
    files <- grep("^--file=",commandArgs(),value=TRUE)
    if(length(files))entry <- sub("^--file=","",files[1L])
}
if(is.null(entry))stop("Run with Rscript or source this file with UTF-8 encoding.")
root <- dirname(normalizePath(entry,mustWork=TRUE))
source(file.path(root,"R","project.R"),encoding="UTF-8")
mode <- if(length(args))args[1L]else'plan'
if(!mode %in% c('plan','full'))stop('Usage: Rscript run_simulation.R plan|full [repetitions] [workers] [output]')
repetitions <- if(length(args)>1)as.integer(args[2L])else 100L
workers <- if(length(args)>2)as.integer(args[3L])else 1L
output <- if(length(args)>3)args[4L]else file.path(root,'outputs','simulation')
d <- project_simulation(root,mode,repetitions,workers,output)
if (mode=='full') {
    sim <- project_namespace(root,'simulation')
    project_export_tables(sim$simulation_manuscript_tables(d),output)
    graphics <- project_graphics(root)
    graphics$draw_simulation_figure(sim$simulation_figure_data(d),file.path(output,'figures','Figure_1'))
}
