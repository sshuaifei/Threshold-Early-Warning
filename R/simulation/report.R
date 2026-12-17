# Assemble the simulation batches used in the manuscript.
archived_simulation_results <- function(root) {
    folder <- file.path(root, 'results', 'archive', 'simulation')
    read_batch <- function(name) {
        p <- file.path(folder, name)
        read_simulation_batch(file.path(p,'naive_paired_improvement.csv'),
                   file.path(p,'naive_method_summary.csv'),
                   file.path(p,'sensitivity_range_separate.csv'), name)
    }
    original <- read_batch('original')
    sample_size <- read_batch('sample_size')
    sample_size <- sample_size[sample_size$group == 'E', ]
    robustness <- lt_read(file.path(folder,'robustness','all_threshold_comparisons.csv'))
    robustness$origin <- 'robustness'
    d <- nb_bind(list(original, sample_size, robustness))
    raw <- lt_read(file.path(folder,'original','replicate_results.csv'))
    for (sid in unique(original$scenario[original$group == 'J'])) for (g in 1:2) {
        z <- raw[raw$scenario == sid, ]
        truth <- z[[paste0('H_star_c',g)]]
        n <- z[[paste0('H_c',g,'_p000')]] - truth
        tag <- sprintf('p%03d',round(100*z$pi_true[1]))
        c <- z[[paste0('H_c',g,'_',tag)]] - truth
        ok <- is.finite(n) & is.finite(c)
        k <- which(d$scenario==sid & d$kind=='H' & d$level==g)
        stopifnot(length(k)==1L, sum(ok)==d$n_paired_error[k],
                  abs(mean(n[ok])-d$naive_bias[k])<1e-12,
                  abs(mean(c[ok])-d$corrected_bias[k])<1e-12)
        lo <- z[[paste0('Hset_lower_c',g)]]
        hi <- z[[paste0('Hset_upper_c',g)]]
        complete <- z[[paste0('Hset_complete_c',g)]]==1 & is.finite(lo) & is.finite(hi)
        evaluate <- complete & is.finite(truth)
        d$n_range_complete[k] <- sum(complete)
        d$n_range_truth_evaluable[k] <- sum(evaluate)
        d$mean_sensitivity_range_width[k] <- mean(hi[complete]-lo[complete])
        d$truth_inclusion_fraction[k] <- mean(lo[evaluate]<=truth[evaluate] & truth[evaluate]<=hi[evaluate])
    }
    lt3_prepare(d)
}

simulation_manuscript_tables <- function(d) {
    d <- lt3_prepare(d)
    # Within each design, list constant progression before the other shapes.
    d <- d[with(d,order(C,N,rho,omega1!=0,omega1,pi_true,level)), ]
    grading <- d[d$stage=='main' & d$kind=='t', ]
    validation <- d[d$stage=='validation' & d$kind=='H' & d$n_paired_error>0 & is.finite(d$mean_truth), ]
    h <- d[d$stage=='main' & d$kind=='H', ]
    rows <- lapply(unique(h$scenario),function(sid) {
        z <- h[h$scenario==sid, ]
        row <- z[1,c('scenario','C','N','rho','omega1','pi_true','n_total')]
        for (g in 1:4) {
            x <- z$mean_sensitivity_range_width[z$level==g]
            row[[paste0('H',g,'_width')]] <- if(length(x))x else NA_real_
        }
        for (name in c('n_naive_estimated','n_naive_requested','n_corrected_estimated',
                       'n_corrected_requested','n_range_complete')) {
            vals <- unique(z[[name]])
            row[[name]] <- if(length(vals)==1L)vals else NA_real_
        }
        row
    })
    widths <- nb_bind(rows)
    availability <- function(estimated,requested) {
        ifelse(requested==0L,'NR',ifelse(is.na(estimated),NA_character_,
                                          paste(estimated,requested,sep='/')))
    }
    widths$naive_available_requested <- with(widths,availability(n_naive_estimated,n_naive_requested))
    widths$corrected_available_requested <- with(widths,availability(n_corrected_estimated,n_corrected_requested))
    list(Table_1=grading,Table_2=widths,Table_3=validation)
}

simulation_figure_data <- function(d) {
    d <- lt3_prepare(d)
    selected <- d[d$case_id %in% paste0('R',1:8) &
                   ((d$stage=='main' & d$kind=='t') |
                    (d$stage=='validation' & d$kind=='H' & d$level<=2)), ]
    selected$parameter <- paste0(selected$kind,selected$level)
    selected$display_group <- as.integer(sub('R','',selected$case_id))
    selected <- selected[order(selected$display_group,match(selected$parameter,c('t1','t2','H1','H2'))), ]
    stopifnot(nrow(selected)==32L)
    selected
}

# Aggregate checkpoints produced by run_complete_results().
cr_report <- function(output, cfg=readRDS(file.path(output,'manifest.rds'))$cfg) {
    files <- list.files(file.path(output,'checkpoints'),pattern='_rep[0-9]+[.]rds$',full.names=TRUE)
    if(!length(files)) stop('No simulation checkpoints were found.')
    chunks <- lapply(files,readRDS)
    estimates <- nb_bind(lapply(chunks,`[[`,'estimates'))
    ranges <- nb_bind(lapply(chunks,`[[`,'ranges'))
    tables <- cr_build_tables(estimates,ranges)
    for (nm in c('table1','table2','all')) {
        tables[[nm]]$R_planned <- cfg$repetitions
        tables[[nm]]$all_planned_records_present <- tables[[nm]]$n_total==cfg$repetitions
    }
    cr_csv(tables$all,file.path(output,'all_threshold_comparisons.csv'))
    cr_csv(tables$method_summary,file.path(output,'method_summary.csv'))
    cr_csv(estimates,file.path(output,'replicate_method_estimates.csv'))
    cr_csv(ranges,file.path(output,'replicate_sensitivity_ranges.csv'))
    for (nm in c('parameters','diagnostics','maximizers','design_checks','process_checks','errors'))
        cr_csv(nb_bind(lapply(chunks,`[[`,nm)),file.path(output,paste0(nm,'.csv')))
    invisible(tables)
}
