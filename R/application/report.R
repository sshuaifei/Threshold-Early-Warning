application_manuscript_tables <- function(a) {
    cfg <- a$config
    stopifnot(!is.null(a$dense), length(unique(a$dense$thresholds$pi))==54L)
    th <- a$description$thresholds
    grid <- a$dense$thresholds
    parameters <- c('t1','t2','H1','H2','H3','H1-t1','H2-t2')
    thresholds <- lapply(parameters,function(parameter) {
        gap <- grepl('-',parameter,fixed=TRUE)
        g <- as.integer(sub('^[tH]([0-9]+).*','\\1',parameter))
        kind <- substr(parameter,1,1)
        z <- grid[grid$grade==g, ];z <- z[order(z$pi), ]
        vals <- if(gap)z$H-z$t else z[[kind]]
        n <- th[abs(th$pi)<1e-9 & th$grade==g, ]
        c <- th[abs(th$pi-cfg$anchor_pi)<1e-9 & th$grade==g, ]
        n <- if(gap)n$H-n$t else n[[kind]]
        c <- if(gap)c$H-c$t else c[[kind]]
        ok <- is.finite(vals)
        data.frame(parameter=parameter,naive=n,corrected=c,difference=n-c,
                   lower=min(vals[ok]),upper=max(vals[ok]),width=diff(range(vals[ok])),
                   n_estimable=sum(ok),n_grid=nrow(z),pi_domain=lt4_domain(z$pi[ok],.01))
    })
    risks <- lt4_risks(a)
    risks <- risks[order(match(risks$scope,c('full_cohort','by_rule','paired')),risks$grade,
                         match(risks$method,c('Naive','Corrected'))), ]
    risks$below_risk_percent <- 100*risks$below_risk
    risks$above_risk_percent <- 100*risks$above_risk
    risks$risk_difference_pp <- 100*risks$risk_difference
    labels <- a$description$labels
    n <- labels[abs(labels$pi)<1e-9, ]
    c <- labels[abs(labels$pi-cfg$anchor_pi)<1e-9, ]
    c <- c[match(n$id,c$id), ];stopifnot(identical(n$id,c$id))
    N <- nrow(n)
    classification <- data.frame(category=c(paste('Grade',1:3),'Below H','At or above H','Unavailable'),
        naive_n=c(tabulate(n$grade,3),sum(n$warning==FALSE,na.rm=TRUE),
                  sum(n$warning==TRUE,na.rm=TRUE),sum(is.na(n$warning))),
        corrected_n=c(tabulate(c$grade,3),sum(c$warning==FALSE,na.rm=TRUE),
                      sum(c$warning==TRUE,na.rm=TRUE),sum(is.na(c$warning))))
    classification$naive_percent <- 100*classification$naive_n/N
    classification$corrected_percent <- 100*classification$corrected_n/N
    transition <- function(n,c,levels) {
        d <- as.data.frame.matrix(table(factor(n,levels=levels),factor(c,levels=levels)))
        d$Naive <- rownames(d);d <- d[c('Naive',setdiff(names(d),'Naive'))]
        d$total_n <- rowSums(d[setdiff(names(d),'Naive')]);d
    }
    grade_transitions <- transition(n$grade,c$grade,1:3)
    status <- function(x)ifelse(is.na(x),'Unavailable',ifelse(x,'At or above H','Below H'))
    warning_transitions <- transition(status(n$warning),status(c$warning),c('Below H','At or above H','Unavailable'))
    wide <- data.frame(pi=sort(unique(grid$pi)))
    for (k in c('t1','t2','H1','H2','H3')) {
        g <- as.integer(substr(k,2,2));z <- grid[grid$grade==g, ]
        wide[[k]] <- z[[substr(k,1,1)]][match(wide$pi,z$pi)]
    }
    list(Table_4=bind_fill(thresholds),Table_S1=grade_transitions,
         Table_S2=warning_transitions,Table_S3=wide,Table_S4=classification,Table_S5=risks)
}

application_figure_data <- function(a) {
    g <- a$dense$thresholds
    rows <- lapply(c('t1','t2','H1','H2','H3'),function(k) {
        z <- g[g$grade==as.integer(substr(k,2,2)), ]
        data.frame(parameter=k,pi=z$pi,value=z[[substr(k,1,1)]])
    })
    bind_fill(rows)
}

# Reapply the cohort and fold-specific thresholds without retaining patient records.
archived_rules <- function(x, pi_values, cfg) {
    stopifnot(nrow(x)==length(pi_values)*cfg$C)
    rules <- list()
    for (p in pi_values) {
        z <- x[abs(x$pi-p)<1e-10, ]
        z <- z[order(z$grade), ]
        stopifnot(identical(z$grade,seq_len(cfg$C)),all(z$t_status=="ok"),
                  all(is.finite(z$t[-cfg$C])),all(diff(z$t[-cfg$C])>0))
        rules[[pi_label(p)]] <- list(
            pi=p, grading=list(t=z$t[-cfg$C],status="ok"),
            scan=list(H=z$H,status=z$H_status,diagnostics=z[c("grade","H","H_status")]))
    }
    rules
}

read_threshold_archive <- function(root, name) {
    file <- file.path(root,"results","archive","application",paste0(name,"_thresholds.csv"))
    read.csv(file,stringsAsFactors=FALSE,check.names=FALSE)
}

archived_application <- function(root) {
    cfg <- application_config()
    input <- load_observations(cfg)
    visits <- input$visits
    transform <- learn_transform(visits,sort(unique(visits$id)),cfg)
    prepared <- transform_observations(visits,transform,cfg)
    cohort <- read_threshold_archive(root,"cohort")
    folds <- read_threshold_archive(root,"fold")
    grid <- read_threshold_archive(root,"grid")
    stopifnot(identical(sort(unique(folds$fold)),seq_len(cfg$folds)),
              nrow(grid)==length(cfg$dense_pi_grid)*cfg$C,
              !anyDuplicated(grid[c("pi","grade")]),
              all(grid$t_status=="ok"),all(grid$grade %in% seq_len(cfg$C)),
              isTRUE(all.equal(sort(unique(grid$pi)),cfg$dense_pi_grid)))
    rules <- archived_rules(cohort,cfg$pi_grid,cfg)
    labels <- bind_fill(lapply(rules,function(rule) apply_baseline_rule(prepared,rule,cfg)))
    validation <- validate_frozen_thresholds(visits,cfg,folds)
    stopifnot(all(validation$fold_log$no_patient_overlap),
              all(validation$fold_log$training_scaling_verified),
              !anyDuplicated(validation$labels[c("id","pi")]),
              all(is.na(validation$labels$warning[!is.finite(validation$labels$H)])))
    list(config=cfg,description=list(thresholds=cohort,labels=labels),
         dense=list(thresholds=grid),use_level=use_level_comparison(prepared,rules,cfg),
         validation=validation,anchoring=anchoring_table(grade_marginals(input,cfg),cfg))
}

run_application_analysis <- function(output_directory) {
    cfg <- application_config()
    input <- load_observations(cfg)
    if(dir.exists(output_directory)) stop('Choose a new output directory for model fitting.')
    dir.create(output_directory,recursive=TRUE)
    ids <- sort(unique(input$visits$id))
    transform <- learn_transform(input$visits,ids,cfg)
    prepared <- transform_observations(input$visits,transform,cfg)
    rules <- estimate_rules(prepared,ids,cfg$pi_grid,cfg,'full cohort')
    description <- describe_rules(prepared,rules,cfg)
    marg <- grade_marginals(input,cfg)
    anchoring <- anchoring_table(marg,cfg)
    implication <- grade_implication(prepared,rules,marg,cfg)
    use_level <- use_level_comparison(prepared,rules,cfg)
    validation <- validate_frozen_thresholds(input$visits,cfg)
    a <- list(config=cfg,full_transform=transform,full_rules=rules,description=description,
              marg=marg,anchoring=anchoring,implication=implication,use_level=use_level,validation=validation)
    a$dense <- run_dense_sensitivity(prepared,cfg,file.path(output_directory,'dense_grid'))
    checks <- check_application(input,prepared,a$full_rules,a$description,a$validation,
                                a$marg,a$anchoring,a$use_level,cfg)
    audit <- application_comparison_audit(a$description,a$validation,cfg)
    a$checks <- bind_fill(list(checks,audit$checks))
    stopifnot(all(a$checks$pass))
    for(nm in setdiff(names(audit),c('checks','paired_patient_membership')))write_csv(audit[[nm]],file.path(output_directory,paste0('audit_',nm,'.csv')))
    write_csv(a$checks,file.path(output_directory,'implementation_checks.csv'))
    write_csv(a$anchoring,file.path(output_directory,'anchoring.csv'))
    write_csv(a$description$thresholds,file.path(output_directory,'design_point_thresholds.csv'))
    write_csv(a$dense$thresholds,file.path(output_directory,'dense_grid_thresholds.csv'))
    saveRDS(a,file.path(output_directory,'analysis.rds'))
    a
}
