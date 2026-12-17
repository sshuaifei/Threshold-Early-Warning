entry <- grep('^--file=',commandArgs(),value=TRUE)
root <- dirname(normalizePath(sub('^--file=','',entry[1L]),mustWork=TRUE))
source(file.path(root,'R','project.R'))
if (!file.exists(file.path(root,'outputs','report','figures','Figure_2.png')))
    project_report(root)
sim <- project_namespace(root,'simulation')
app <- project_namespace(root,'application')
checks <- list()
add <- function(name,pass) {
    if (!isTRUE(pass)) stop('Check failed: ',name)
    checks[[length(checks)+1L]] <<- data.frame(check=name,pass=TRUE)
}
for (folder in c('R','')) {
    files <- list.files(file.path(root,folder),pattern='[.]R$',recursive=folder=='R',full.names=TRUE)
    for (f in files)parse(f)
}
add('all_R_files_parse',TRUE)
for (e in list(sim,app)) for (C in 3:4) {
    M <- e$misclass_matrix(C,.20,.30)
    add(paste0(if(identical(e,sim))'simulation'else'application','_matrix_C',C),
        max(abs(rowSums(M)-1))<1e-12 && all(M>=0))
    set.seed(912L+C)
    score <- rnorm(400)
    y <- sample.int(C,400,replace=TRUE)
    t <- seq(-.6,.6,length.out=C-1L)
    p <- e$encode_parameters(t,rep(2,C-1L))
    fn <- e$likelihood_evaluator(score,y,C,M,1)
    h <- 1e-5
    numeric_gradient <- vapply(seq_along(p),function(j) {
        left <- right <- p; left[j] <- left[j]-h;right[j] <- right[j]+h
        (fn(right)-fn(left))/(2*h)
    },numeric(1))
    add(paste0(if(identical(e,sim))'simulation'else'application','_likelihood_gradient_C',C),
        max(abs(numeric_gradient-fn(p,TRUE)))/(1+max(abs(numeric_gradient)))<1e-6)
}
d <- sim$archived_simulation_results(root)
fig <- sim$simulation_figure_data(d)
add('32_Figure_1_comparisons',nrow(fig)==32L && all(fig$n_paired_error==100L))
tables <- sim$simulation_manuscript_tables(d)
add('45_grading_rows',nrow(tables$Table_1)==45L)
add('22_H_width_scenarios',nrow(tables$Table_2)==22L)
add('20_known_change_point_rows',nrow(tables$Table_3)==20L)
w <- tables$Table_2
add('main_scenario_order',identical(unique(tables$Table_1$scenario),w$scenario) &&
    identical(w$scenario[2:7],paste0('A_asym_pi',c('00','05','10','15','20','25'))))
nr <- w$corrected_available_requested=='NR'
add('archived_H_request_counts',sum(nr)==6L && all(nr==(w$n_corrected_requested==0L)) &&
    all(w$n_range_complete==100L) && all(w$n_corrected_estimated[nr]==0L))
a <- app$archived_application(root)
emp <- app$application_manuscript_tables(a)
add('7_empirical_threshold_rows',identical(emp$Table_4$parameter,c('t1','t2','H1','H2','H3','H1-t1','H2-t2')))
add('54_empirical_grid_points',nrow(emp$Table_S3)==54L && max(abs(emp$Table_S3$pi-seq(0,.53,.01)))<1e-12)
h1 <- is.finite(emp$Table_S3$H1)
add('H1_estimability',sum(h1)==32L && all(h1==(emp$Table_S3$pi>=.22)) &&
    emp$Table_4$n_estimable[3]==sum(h1))
add('270_Figure_2_values',nrow(app$application_figure_data(a))==270L)
p <- emp$Table_S5
add('18_risk_rows',nrow(p)==18L)
p <- p[p$scope=='paired' & p$grade==3, ]
add('196_jointly_comparable_patients',nrow(p)==2L && all(p$n==196L))
add('shared_risk_difference_preserved',all(round(p$risk_difference_pp,1)==44.1) &&
    max(p$risk_difference_pp)-min(p$risk_difference_pp)<1e-10)
cls <- emp$Table_S4
add('312_patient_classifications',nrow(cls)==6L && sum(cls$naive_n[1:3])==312L && sum(cls$corrected_n[1:3])==312L)
for (i in 1:2) {
    transition <- emp[[paste0('Table_S',i)]]
    counts <- as.matrix(transition[,2:4])
    index <- 1:3+3L*(i-1L)
    add(paste0('S',i,'_transition_margins'),nrow(counts)==3L && sum(counts)==312L &&
        all(rowSums(counts)==cls$naive_n[index]) && all(colSums(counts)==cls$corrected_n[index]))
}
# Compare the repository tables and local report with the archived estimates.
matches_export <- function(x,path) {
    if (!file.exists(path)) return(FALSE)
    y <- read.csv(path,check.names=FALSE,stringsAsFactors=FALSE,na.strings='NA')
    if (!identical(names(x),names(y)) || nrow(x)!=nrow(y)) return(FALSE)
    all(vapply(names(x),function(k) {
        a <- x[[k]]
        b <- y[[k]]
        if (!identical(is.na(a),is.na(b))) return(FALSE)
        if (all(is.na(a))) return(TRUE)
        if (is.numeric(a)) return(is.numeric(b) &&
            isTRUE(all.equal(as.numeric(a),as.numeric(b),tolerance=1e-11)))
        identical(as.character(a),as.character(b))
    },logical(1)))
}
expected <- c(tables,emp)
add('published_table_sequence',identical(names(expected),c(paste0('Table_',1:4),paste0('Table_S',1:5))))
report <- file.path(root,'outputs','report')
for (name in names(expected)) {
    add(paste0(name,'_reference'),matches_export(expected[[name]],project_table_path(root,name)))
    add(paste0(name,'_export'),matches_export(expected[[name]],project_table_path(report,name)))
}
for (i in 1:2) {
    x <- if (i==1L) fig else app$application_figure_data(a)
    stem <- paste0('Figure_',i)
    add(paste0(stem,'_source'),matches_export(x,file.path(report,'summaries',paste0(stem,'_source_data.csv'))))
    for (ext in c('pdf','eps','png')) {
        file <- file.path(report,'figures',paste0(stem,'.',ext))
        add(paste0(stem,'_',ext,'_exists'),file.exists(file) && file.size(file)>0)
    }
}
project_write(do.call(rbind,checks),file.path(report,'verification.csv'))
cat(length(checks),'checks passed.\n')
