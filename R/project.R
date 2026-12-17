project_namespace <- function(root, name) {
    if(!requireNamespace('survival',quietly=TRUE)) stop('Install the R package survival.')
    e <- new.env(parent=.GlobalEnv)
    if(name=='simulation')e$.cr_script_dir <- file.path(root,'R','simulation')
    for (file in c('model.R','analysis.R','summaries.R','report.R'))
        sys.source(file.path(root,'R',name,file),envir=e,keep.source=FALSE)
    e
}

project_graphics <- function(root) {
    e <- new.env(parent=.GlobalEnv)
    for (file in c('graphics.R','figures.R'))sys.source(file.path(root,'R','common',file),envir=e)
    e
}

project_write <- function(d,file) {
    dir.create(dirname(file),recursive=TRUE,showWarnings=FALSE)
    write.csv(d,file,row.names=FALSE,na='NA',fileEncoding='UTF-8')
}

project_simulation <- function(root,mode='plan',repetitions=100L,workers=1L,
                               output=file.path(root,'outputs','simulation')) {
    sim <- project_namespace(root,'simulation')
    results <- list()
    for (stage in c('main','validation')) {
        cfg <- sim$cr_config(repetitions,scope=stage)
        if(stage=='validation') {
            sc <- sim$cr_scenarios(cfg)
            cfg$scenario_names <- c(sc$scenario[sc$group=='R'],'A_asym_pi00','A_asym_pi20')
        }
        folder <- file.path(output,stage)
        results[[stage]] <- sim$run_complete_results(cfg,folder,workers,plan_only=mode=='plan')
    }
    if(mode=='plan')return(invisible(results))
    sim$lt3_prepare(sim$nb_bind(lapply(results,`[[`,'all')))
}

project_table_path <- function(destination, name) {
    folder <- if (grepl('^Table_S',name)) 'supplement' else 'main'
    file.path(destination,'tables',folder,paste0(name,'.csv'))
}

project_export_tables <- function(tables,destination) {
    for (name in names(tables))
        project_write(tables[[name]],project_table_path(destination,name))
}

project_report <- function(root,simulation=NULL,application=NULL,figures=TRUE,destination=file.path(root,"outputs","report")) {
    sim <- project_namespace(root,'simulation')
    app <- project_namespace(root,'application')
    archived <- is.null(simulation) && is.null(application)
    if (archived) {
        simulation <- sim$archived_simulation_results(root)
        application <- app$archived_application(root)
    } else {
        stopifnot(!is.null(simulation),!is.null(application),
                  normalizePath(destination,mustWork=FALSE)!=normalizePath(root))
    }
    out <- file.path(destination,'summaries')
    project_write(application$anchoring,file.path(out,'anchoring.csv'))
    tables <- c(sim$simulation_manuscript_tables(simulation),app$application_manuscript_tables(application))
    stopifnot(identical(names(tables),c(paste0('Table_',1:4),paste0('Table_S',1:5))))
    project_export_tables(tables,destination)
    f1 <- sim$simulation_figure_data(simulation)
    f2 <- app$application_figure_data(application)
    project_write(simulation,file.path(out,'all_simulation_comparisons.csv'))
    project_write(f1,file.path(out,'Figure_1_source_data.csv'))
    project_write(f2,file.path(out,'Figure_2_source_data.csv'))
    if(figures) {
        graphics <- project_graphics(root)
        graphics$draw_simulation_figure(f1,file.path(destination,'figures','Figure_1'))
        graphics$draw_application_figure(f2,file.path(destination,'figures','Figure_2'))
    }
    info <- sessionInfo()
    for (key in c('BLAS','LAPACK')) if (length(info[[key]]))
        info[[key]] <- basename(info[[key]])
    capture.output(print(info),file=file.path(out,'sessionInfo.txt'))
    cat('Exported four main tables, five supplementary tables and',if(figures)'two figures.'else'figure source data.','\n')
    message('Output directory: ', normalizePath(destination))
    invisible(list(simulation=simulation,application=application,tables=tables))
}
