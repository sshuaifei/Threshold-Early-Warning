cr_config <- function (repetitions = 100L, scope = c("all", "main", "validation"), design = c("targeted", "factorial"))
{
    stopifnot(length(repetitions) == 1L, is.finite(repetitions), repetitions >= 1, repetitions == as.integer(repetitions))
    cfg <- default_config("full")
    cfg$version <- "threshold-analysis-1.0"
    cfg$repetitions <- as.integer(repetitions)
    cfg$scope <- match.arg(scope)
    cfg$design <- match.arg(design)
    cfg$sensitivity_pi <- c(0, 0.2, 0.45)
    cfg$save_full_profiles <- FALSE
    cfg$H_anchor_C3 <- c(-1.175, -0.125)
    cfg$H_rates_C3 <- c(0.7, 0.35)
    cfg$H_rates_C4 <- c(0.7, 0.35, 0.25)
    cfg$validation_HR <- 4
    cfg$rng_kind <- c("Mersenne-Twister", "Inversion", "Rejection")
    cfg$seed_cohort_offset <- 10000L
    cfg$seed_risk_offset <- 10000000L
    cfg
}

cr_scenarios <- function (cfg)
{
    cr_validate_config(cfg)
    original <- scenario_table("full")
    if (cfg$design == "targeted") {
        extra <- rbind(data.frame(pi_true = c(0, 0.1, 0.2, 0.3), rho = 0.5, omega1 = 0), data.frame(pi_true = 0.2,
            rho = c(0.3, 0.7), omega1 = 0), data.frame(pi_true = 0.2, rho = 0.5, omega1 = c(-0.1, 0.1)))
        extra$group <- "R"
    }
    else {
        extra <- expand.grid(pi_true = c(0, 0.1, 0.2, 0.3), rho = c(0.3, 0.5, 0.7), omega1 = c(-0.1,
            0, 0.1), KEEP.OUT.ATTRS = FALSE)
        extra$group <- "F"
    }
    extra$scenario <- sprintf("%s_pi%02d_rho%02d_w%+.2f", extra$group, round(100 * extra$pi_true), round(100 *
        extra$rho), extra$omega1)
    extra$C <- 3L
    extra$N <- 312L
    extra$margin <- "balanced"
    extra$label_model <- "exact_adjacent"
    sc <- nb_bind(list(original, extra))
    key <- do.call(paste, c(sc[c("C", "N", "pi_true", "rho", "omega1", "margin", "label_model")], sep = "|"))
    sc <- sc[!duplicated(key), ]
    if (!is.null(cfg$scenario_names)) sc <- sc[sc$scenario %in% cfg$scenario_names, ]
    rownames(sc) <- NULL
    stopifnot(!anyDuplicated(sc$scenario))
    sc
}

cr_one_replication <- function (sc, rp, design, anchor, cfg)
{
    do.call(RNGkind, as.list(cfg$rng_kind))
    set.seed(as.integer(cfg$seed + cfg$seed_cohort_offset + rp))
    d <- generate_cohort(sc$C, sc$omega1, design, cfg, N = sc$N, anchor = anchor, margin = sc$margin,
        label_model = sc$label_model)
    d$visits <- add_misclassification(d$visits, sc$C, sc$pi_true, sc$rho)
    stages <- cr_stages(cfg)
    C <- sc$C
    hstar <- rep(NA_real_, C)
    truth_checks <- data.frame()
    generated <- NULL
    if ("validation" %in% stages) {
        hdesign <- cr_H_design(C, anchor, cfg)
        raw <- anchor$center + anchor$scale * hdesign$anchor
        hstar[seq_len(C - 1L)] <- (raw - d$center)/d$scale
        bounds <- c(-Inf, d$tstar, Inf)
        truth_checks <- nb_bind(lapply(seq_len(C - 1L), function(c) cbind(cr_meta(sc, rp, "validation"),
            level = c, H_star = hstar[c], H_raw = raw[c], t_lower = bounds[c], t_upper = bounds[c + 1L],
            inside_true_grade = is.finite(hstar[c]) && bounds[c] < hstar[c] && hstar[c] < bounds[c +
                1L], target_HR = cfg$validation_HR, baseline_rate = hdesign$rates[c], truth_design = if (C ==
                3L)
                "original_fixed_anchor_targets"
            else "prespecified_population_anchor_midpoints")))
        if (!all(truth_checks$inside_true_grade))
            stop("Prespecified H truth outside true grade; no resampling allowed.")
        oracle <- build_risk_intervals(d, d$tstar, C)
        set.seed(as.integer(cfg$seed + cfg$seed_risk_offset + sc$N + rp))
        E <- matrix(rexp(sc$N * (C - 1L)), ncol = C - 1L)
        generated <- simulate_progression_times(oracle, d$subjects, E, hstar[seq_len(C - 1L)], hdesign$rates,
            cfg$validation_HR)
        truth_checks$generated_events <- colSums(is.finite(generated$times))
    }
    eval_pi <- cfg$sensitivity_pi
    if (!any(cr_same_pi(eval_pi, sc$pi_true)))
        eval_pi <- c(eval_pi, sc$pi_true)
    fits <- vector("list", length(eval_pi))
    warm <- NULL
    parameters <- errors <- list()
    for (j in seq_along(eval_pi)) {
        start <- warm
        if (j > length(cfg$sensitivity_pi)) {
            ref <- which(cr_same_pi(eval_pi, cfg$H_reference_pi))
            start <- if (length(ref) && fits[[ref[1L]]]$status == "ok")
                fits[[ref[1L]]]$par
            else NULL
        }
        fits[[j]] <- tryCatch(fit_grading_thresholds(d$visits$S, d$visits$Y, C, eval_pi[j], sc$rho, cfg,
            start), error = function(e) {
            errors[[length(errors) + 1L]] <<- cbind(cr_meta(sc, rp, "grading"), pi_assumed = eval_pi[j],
                message = conditionMessage(e))
            cr_fit_failure(C, "grading_exception")
        })
        if (j <= length(cfg$sensitivity_pi) && fits[[j]]$status == "ok")
            warm <- fits[[j]]$par
        parameters[[j]] <- cbind(cr_meta(sc, rp, "grading"), pi_assumed = eval_pi[j], level = seq_len(C -
            1L), t = fits[[j]]$t, gamma = fits[[j]]$gamma, status = fits[[j]]$status, nll = fits[[j]]$nll,
            max_gradient = fits[[j]]$max_gradient, included_in_range_grid = j <= length(cfg$sensitivity_pi))
    }
    i0 <- which(cr_same_pi(eval_pi, 0))
    ic <- which(cr_same_pi(eval_pi, sc$pi_true))
    stopifnot(length(i0) == 1L, length(ic) == 1L)
    estimates <- ranges <- diagnostics <- maxima <- profiles <- checks <- list()
    for (stage in stages) {
        meta <- cr_meta(sc, rp, stage)
        scans <- vector("list", length(eval_pi))
        for (j in seq_along(eval_pi)) {
            if (fits[[j]]$status != "ok")
                scans[[j]] <- cr_scan_failure(C, paste0("grading_", fits[[j]]$status))
            else {
                scans[[j]] <- tryCatch({
                  risk <- build_risk_intervals(d, fits[[j]]$t, C)
                  if (stage == "validation")
                    risk <- validation_intervals(risk, generated$times, C)
                  scan_warning_thresholds(risk, fits[[j]]$t, C, cfg)
                }, error = function(e) {
                  errors[[length(errors) + 1L]] <<- cbind(meta, pi_assumed = eval_pi[j], message = conditionMessage(e))
                  cr_scan_failure(C, "H_scan_exception")
                })
            }
            dg <- scans[[j]]$diagnostics
            cv <- scans[[j]]$curves
            if (nrow(dg))
                diagnostics[[length(diagnostics) + 1L]] <- cbind(meta, pi_assumed = eval_pi[j], included_in_range_grid = j <=
                  length(cfg$sensitivity_pi), dg)
            if (nrow(cv)) {
                mm <- cv[cv$profile_maximizer, , drop = FALSE]
                if (nrow(mm))
                  maxima[[length(maxima) + 1L]] <- cbind(meta, pi_assumed = eval_pi[j], mm)
                if (isTRUE(cfg$save_full_profiles))
                  profiles[[length(profiles) + 1L]] <- cbind(meta, pi_assumed = eval_pi[j], cv)
            }
        }
        for (kind in c("t", "H")) for (lev in seq_len(if (kind == "t") C - 1L else C)) {
            truth <- if (kind == "t")
                d$tstar[lev]
            else if (stage == "validation")
                hstar[lev]
            else NA_real_
            for (method in c("Naive", "Corrected")) {
                j <- if (method == "Naive")
                  i0
                else ic
                value <- if (kind == "t")
                  fits[[j]]$t[lev]
                else scans[[j]]$H[lev]
                status <- if (kind == "t")
                  fits[[j]]$status
                else scans[[j]]$status[lev]
                estimates[[length(estimates) + 1L]] <- cbind(meta, kind = kind, level = lev, method = method,
                  pi_assumed = eval_pi[j], estimate = value, truth = truth, error = if (is.finite(truth))
                    value - truth
                  else NA_real_, status = status, warning = "")
            }
            vals <- vapply(seq_along(cfg$sensitivity_pi), function(j) if (kind == "t")
                fits[[j]]$t[lev]
            else scans[[j]]$H[lev], numeric(1))
            ranges[[length(ranges) + 1L]] <- cr_range_record(meta, kind, lev, vals, truth, cfg)
        }
        checks[[length(checks) + 1L]] <- cbind(meta, seed_cohort = cfg$seed + cfg$seed_cohort_offset +
            rp, seed_step_events = if (stage == "validation")
            cfg$seed + cfg$seed_risk_offset + sc$N + rp
        else NA_integer_, n_visits = nrow(d$visits), score_center = d$center, score_scale = d$scale,
            true_pi_was_fitted = TRUE, same_observations_for_both_methods = TRUE, same_step_events_for_both_methods = stage ==
                "validation", pi_zero_shared_fit_and_scan = sc$pi_true == 0)
    }
    list(estimates = nb_bind(estimates), ranges = nb_bind(ranges), errors = nb_bind(errors), parameters = nb_bind(parameters),
        diagnostics = nb_bind(diagnostics), maximizers = nb_bind(maxima), profiles = nb_bind(profiles),
        design_checks = truth_checks, process_checks = nb_bind(checks))
}

cr_failed_replication <- function (sc, rp, cfg, message)
{
    estimates <- ranges <- list()
    for (stage in cr_stages(cfg)) {
        meta <- cr_meta(sc, rp, stage)
        for (kind in c("t", "H")) for (lev in seq_len(if (kind == "t") sc$C - 1L else sc$C)) {
            for (method in c("Naive", "Corrected")) estimates[[length(estimates) + 1L]] <- cbind(meta,
                kind = kind, level = lev, method = method, pi_assumed = if (method == "Naive")
                  0
                else sc$pi_true, estimate = NA_real_, truth = NA_real_, error = NA_real_, status = "replication_error",
                warning = message)
            ranges[[length(ranges) + 1L]] <- cr_range_record(meta, kind, lev, rep(NA_real_, length(cfg$sensitivity_pi)),
                NA_real_, cfg, "replication_error")
        }
    }
    list(estimates = nb_bind(estimates), ranges = nb_bind(ranges), errors = cbind(cr_meta(sc, rp, "replication"),
        message = message), parameters = data.frame(), diagnostics = data.frame(), maximizers = data.frame(),
        profiles = data.frame(), design_checks = data.frame(), process_checks = data.frame())
}

cr_build_tables <- function (estimates, ranges)
{
    stopifnot(nrow(estimates) > 0L, !anyDuplicated(estimates[c("scenario", "stage", "repetition", "kind",
        "level", "method")]), !anyDuplicated(ranges[c("scenario", "stage", "repetition", "kind", "level")]))
    keys <- unique(estimates[c("scenario", "stage", "kind", "level")])
    rows <- supplemental <- list()
    for (i in seq_len(nrow(keys))) {
        k <- keys[i, ]
        ze <- estimates[estimates$scenario == k$scenario & estimates$stage == k$stage & estimates$kind ==
            k$kind & estimates$level == k$level, ]
        zr <- ranges[ranges$scenario == k$scenario & ranges$stage == k$stage & ranges$kind == k$kind &
            ranges$level == k$level, ]
        rows[[i]] <- cr_comparison_row(ze, zr)
        supplemental[[i]] <- cr_method_summaries(ze)
    }
    all <- nb_bind(rows)
    t <- all[all$kind == "t" & all$stage == "main", ]
    if (!nrow(t))
        t <- all[all$kind == "t", ]
    H <- all[all$kind == "H", ]
    H$Section <- ifelse(H$stage == "main", "A. Main scenarios", "B. Known-change-point validation")
    H <- H[c("Section", setdiff(names(H), "Section"))]
    list(table1 = t, table2 = H, all = all, method_summary = nb_bind(supplemental))
}

cr_source_hashes <- function (script_dir)
{
    paths <- file.path(script_dir, c("model.R", "summaries.R", "analysis.R", "report.R"))
    data.frame(file = basename(paths), md5 = unname(tools::md5sum(paths)))
}

run_complete_results <- function (cfg = cr_config(), output = NULL, workers = 1L, plan_only = FALSE, script_dir = .cr_script_dir)
{
    cr_validate_config(cfg)
    stopifnot(length(workers) == 1L, is.finite(workers), workers >= 1L, workers == as.integer(workers))
    sc <- cr_scenarios(cfg)
    if (is.null(output))
        output <- file.path(dirname(dirname(script_dir)), "outputs", paste0("complete_", format(Sys.time(), "%Y%m%d_%H%M%S"),
            "_R", cfg$repetitions))
    dir.create(output, recursive = TRUE, showWarnings = FALSE)
    output <- normalizePath(output, winslash = "/", mustWork = TRUE)
    mf <- file.path(output, "manifest.rds")
    if (isTRUE(plan_only) && file.exists(mf))
        stop("Use a separate new folder for a plan preview.")
    manifest <- list(cfg = cfg, scenarios = sc, R = R.version.string, survival = as.character(utils::packageVersion("survival")),
        sources = cr_source_hashes(script_dir))
    if (!isTRUE(plan_only)) {
        if (file.exists(mf)) {
            if (!identical(readRDS(mf), manifest))
                stop("Configuration, source or R version differs: use a new output folder.")
        }
        else {
            if (dir.exists(file.path(output, "checkpoints")))
                stop("Checkpoints without manifest: choose a new folder.")
            cr_atomic_rds(manifest, mf)
        }
    }
    plan <- sc
    plan$repetitions <- cfg$repetitions
    plan$stages <- paste(cr_stages(cfg), collapse = ";")
    plan$sensitivity_pi_grid <- cr_grid_label(cfg$sensitivity_pi)
    plan$benchmark_pi <- plan$pi_true
    cr_csv(plan, file.path(output, "scenario_plan.csv"))
    capture.output(dput(cfg), file = file.path(output, "config_snapshot.R"))
    if (isTRUE(plan_only)) {
        message("PLAN ONLY: ", nrow(sc), " scenarios x ", cfg$repetitions, " replicates; stages=", paste(cr_stages(cfg),
            collapse = ","), ". No simulation or fitting.")
        return(invisible(plan))
    }
    cpdir <- file.path(output, "checkpoints")
    dir.create(cpdir, showWarnings = FALSE)
    do.call(RNGkind, as.list(cfg$rng_kind))
    af <- file.path(cpdir, "anchor.rds")
    if (file.exists(af))
        anchor <- readRDS(af)
    else {
        anchor <- prepare_anchor(cfg)
        cr_atomic_rds(anchor, af)
    }
    keys <- unique(sc[c("omega1", "N")])
    designs <- list()
    for (i in seq_len(nrow(keys))) {
        k <- keys[i, ]
        key <- paste(k$omega1, k$N, sep = "_")
        f <- file.path(cpdir, paste0("design_", key, ".rds"))
        if (file.exists(f))
            d <- readRDS(f)
        else {
            d <- calibrate_design(k$omega1, cfg, k$N)
            cr_atomic_rds(d, f)
        }
        designs[[key]] <- d
    }
    do_scenario <- function(s) {
        for (rp in seq_len(cfg$repetitions)) {
            file <- file.path(cpdir, sprintf("%s_rep%04d.rds", s$scenario, rp))
            if (!file.exists(file)) {
                x <- tryCatch(cr_one_replication(s, rp, designs[[paste(s$omega1, s$N, sep = "_")]], anchor,
                  cfg), error = function(e) cr_failed_replication(s, rp, cfg, conditionMessage(e)))
                cr_atomic_rds(x, file)
            }
            if (rp%%10L == 0L || rp == 1L || rp == cfg$repetitions)
                message(s$scenario, " ", rp, "/", cfg$repetitions)
        }
        s$scenario
    }
    jobs <- lapply(seq_len(nrow(sc)), function(i) sc[i, ])
    if (workers == 1L)
        done <- lapply(jobs, do_scenario)
    else if (.Platform$OS.type != "windows") {
        done <- parallel::mclapply(jobs, do_scenario, mc.cores = min(workers, length(jobs)), mc.preschedule = FALSE,
            mc.set.seed = FALSE)
    }
    else {
        cl <- parallel::makePSOCKcluster(min(workers, length(jobs)))
        on.exit(parallel::stopCluster(cl), add = TRUE)
        parallel::clusterCall(cl, function(path) source(path, local = .GlobalEnv, encoding = "UTF-8"),
            file.path(script_dir, "run_complete_results.R"))
        done <- parallel::parLapply(cl, jobs, do_scenario)
    }
    if (any(vapply(done, inherits, logical(1), "try-error")))
        stop("A worker failed. Checkpoints retained; resume with identical settings.")
    cr_csv(manifest$sources, file.path(output, "source_fingerprints.csv"))
    capture.output(sessionInfo(), file = file.path(output, "sessionInfo.txt"))
    result <- cr_report(output, cfg)
    message("Complete tables: ", output)
    invisible(result)
}

cr_validate_config <- function (cfg)
{
    stopifnot(cfg$repetitions >= 1L, cfg$repetitions == as.integer(cfg$repetitions), length(cfg$sensitivity_pi) >=
        2L, all(is.finite(cfg$sensitivity_pi)), all(cfg$sensitivity_pi >= 0 & cfg$sensitivity_pi < 0.5),
        !anyDuplicated(cfg$sensitivity_pi), all(diff(cfg$sensitivity_pi) > 0), any(abs(cfg$sensitivity_pi) <
            1e-10), cfg$scope %in% c("all", "main", "validation"), cfg$design %in% c("targeted", "factorial"),
        cfg$validation_HR > 1)
    invisible(TRUE)
}

cr_stages <- function (cfg)
{
    if (cfg$scope == "all")
        c("main", "validation")
    else cfg$scope
}

cr_H_design <- function (C, anchor, cfg)
{
    spec <- anchor$specs[[paste0(C, "_balanced")]]
    if (C == 3L)
        return(list(anchor = cfg$H_anchor_C3, rates = cfg$H_rates_C3))
    t <- spec$t_anchor
    list(anchor = c(t[1L] - 0.8, (t[1L] + t[2L])/2, (t[2L] + t[3L])/2), rates = cfg$H_rates_C4)
}

cr_meta <- function (sc, rp, stage)
{
    data.frame(scenario = sc$scenario, group = sc$group, stage = stage, repetition = as.integer(rp),
        pi_true = sc$pi_true, rho = sc$rho, omega1 = sc$omega1, C = sc$C, N = sc$N, stringsAsFactors = FALSE)
}

cr_same_pi <- function (x, y)
abs(x - y) < 1e-10

cr_fit_failure <- function (C, status)
{
    list(t = rep(NA_real_, C - 1L), gamma = rep(NA_real_, C - 1L), par = NULL, nll = NA_real_, max_gradient = NA_real_,
        status = status)
}

cr_scan_failure <- function (C, status)
{
    list(H = rep(NA_real_, C), status = rep(status, C), diagnostics = data.frame(), curves = data.frame())
}

cr_range_record <- function (meta, kind, level, values, truth, cfg, failure = "")
{
    ok <- is.finite(values)
    complete <- length(values) == length(cfg$sensitivity_pi) && all(ok)
    delta <- if (complete)
        diff(values)
    else NA_real_
    tol <- 1e-10
    direction <- if (!complete)
        NA_integer_
    else if (all(abs(delta) <= tol))
        0L
    else if (all(delta >= -tol))
        1L
    else if (all(delta <= tol))
        -1L
    else 2L
    low <- if (complete)
        min(values)
    else NA_real_
    high <- if (complete)
        max(values)
    else NA_real_
    cbind(meta, kind = kind, level = level, truth = truth, pi_grid = cr_grid_label(cfg$sensitivity_pi),
        n_pi_required = length(cfg$sensitivity_pi), n_pi_available = sum(ok), complete = complete, lower = low,
        upper = high, width = high - low, grid_estimates = paste(ifelse(ok, formatC(values, format = "g",
            digits = 16), "NA"), collapse = ";"), monotone_direction = direction, endpoint_shift = if (complete)
            tail(values, 1L) - values[1L]
        else NA_real_, truth_included = if (complete && is.finite(truth))
            as.integer(low <= truth && truth <= high)
        else NA_integer_, available_width_diagnostic = if (sum(ok) >= 2L)
            diff(range(values[ok]))
        else NA_real_, reason = if (complete)
            "complete_grid"
        else if (nzchar(failure))
            failure
        else "at_least_one_grid_fit_unavailable", range_type = "misclassification_assumption_grid_range_not_95CI")
}

cr_comparison_row <- function (z, rg)
{
    p <- cr_method_rows(z)
    a <- p$a
    b <- p$b
    stopifnot(nrow(rg) == nrow(a), !anyDuplicated(rg$repetition), setequal(a$repetition, rg$repetition))
    rg <- rg[match(a$repetition, rg$repetition), ]
    n <- nrow(a)
    ok <- p$pair_error
    ea <- a$error[ok]
    eb <- b$error[ok]
    gain <- abs(ea) - abs(eb)
    sqgain <- ea^2 - eb^2
    se <- nb_mcse(gain)
    critical <- if (sum(ok) >= 2L)
        qt(0.975, sum(ok) - 1L)
    else NA_real_
    wm <- is.finite(rg$width)
    cm <- is.finite(rg$truth_included)
    sampling_sd <- function(x) if (sum(is.finite(x)) >= 2L)
        sd(x[is.finite(x)])
    else NA_real_
    range_and_pair <- wm & p$pair_est
    sd_a <- sampling_sd(a$estimate[range_and_pair])
    sd_b <- sampling_sd(b$estimate[range_and_pair])
    common_width <- nb_mean(rg$width[range_and_pair])
    dirs <- if ("monotone_direction" %in% names(rg))
        rg$monotone_direction
    else rep(NA_integer_, nrow(rg))
    nd <- sum(is.finite(dirs))
    dominant <- if (nd)
        max(sum(dirs == 1L, na.rm = TRUE), sum(dirs == -1L, na.rm = TRUE))/nd
    else NA_real_
    naive_rmse <- if (length(ea))
        sqrt(mean(ea^2))
    else NA_real_
    corrected_rmse <- if (length(eb))
        sqrt(mean(eb^2))
    else NA_real_
    cbind(a[1L, c("scenario", "group", "stage", "pi_true", "rho", "omega1", "C", "N", "kind", "level")],
        naive_pi = 0, corrected_pi = b$pi_assumed[1L], n_total = n, n_truth_available = sum(is.finite(a$truth)),
        n_naive_estimated = sum(is.finite(a$estimate)), n_corrected_estimated = sum(is.finite(b$estimate)),
        n_paired_estimates = sum(p$pair_est), n_paired_error = sum(ok), naive_success_fraction = mean(is.finite(a$estimate)),
        corrected_success_fraction = mean(is.finite(b$estimate)), mean_truth = nb_mean(a$truth), naive_mean_estimate = nb_mean(a$estimate),
        corrected_mean_estimate = nb_mean(b$estimate), naive_bias = nb_mean(ea), corrected_bias = nb_mean(eb),
        mcse_naive_bias = nb_mcse(ea), mcse_corrected_bias = nb_mcse(eb), naive_mae = nb_mean(abs(ea)),
        corrected_mae = nb_mean(abs(eb)), naive_rmse = naive_rmse, corrected_rmse = corrected_rmse, rmse_reduction_pct = if (is.finite(naive_rmse) &&
            naive_rmse > 1e-12)
            100 * (naive_rmse - corrected_rmse)/naive_rmse
        else NA_real_, naive_sampling_sd_paired = sampling_sd(a$estimate[p$pair_est]), corrected_sampling_sd_paired = sampling_sd(b$estimate[p$pair_est]),
        n_range_and_paired_estimates = sum(range_and_pair), mean_width_on_range_and_paired = common_width,
        naive_sd_on_range_and_paired = sd_a, corrected_sd_on_range_and_paired = sd_b, width_to_naive_sampling_sd = if (is.finite(sd_a) &&
            sd_a > 0)
            common_width/sd_a
        else NA_real_, width_to_corrected_sampling_sd = if (is.finite(sd_b) && sd_b > 0)
            common_width/sd_b
        else NA_real_, n_direction_evaluable = nd, increasing_fraction = if (nd)
            mean(dirs[is.finite(dirs)] == 1L)
        else NA_real_, decreasing_fraction = if (nd)
            mean(dirs[is.finite(dirs)] == -1L)
        else NA_real_, flat_fraction = if (nd)
            mean(dirs[is.finite(dirs)] == 0L)
        else NA_real_, nonmonotone_fraction = if (nd)
            mean(dirs[is.finite(dirs)] == 2L)
        else NA_real_, dominant_strict_monotone_fraction = dominant, mean_signed_shift_naive_minus_corrected = nb_mean(a$estimate -
            b$estimate), mean_absolute_error_reduction = nb_mean(gain), mcse_absolute_error_reduction = se,
        mc95_lower_mean_loss_gain = nb_mean(gain) - critical * se, mc95_upper_mean_loss_gain = nb_mean(gain) +
            critical * se, mean_squared_error_reduction = nb_mean(sqgain), mcse_squared_error_reduction = nb_mcse(sqgain),
        sensitivity_pi_grid = rg$pi_grid[1L], n_range_complete = sum(wm), range_complete_fraction = mean(wm),
        mean_sensitivity_range_width = nb_mean(rg$width), mcse_sensitivity_width = nb_mcse(rg$width),
        n_range_truth_evaluable = sum(cm), truth_inclusion_fraction = nb_mean(rg$truth_included), mcse_truth_inclusion = cr_binary_mcse(rg$truth_included),
        complete_and_contains_truth_fraction_of_all_planned = if (any(is.finite(a$truth)))
            sum(rg$truth_included[cm])/n
        else NA_real_, error_status = if (!any(is.finite(a$truth)))
            "truth_unavailable"
        else if (!sum(ok))
            "no_common_estimable_error"
        else if (sum(ok) == 1L)
            "single_replication_descriptive_only"
        else "paired_supported_replicates", range_interpretation = "fixed_assumption_grid_range_not_95CI")
}

cr_method_summaries <- function (z)
{
    p <- cr_method_rows(z)
    out <- list()
    for (method in c("Naive", "Corrected")) for (sample in c("all_available", "paired")) {
        x <- if (method == "Naive")
            p$a
        else p$b
        e <- x$error[if (sample == "paired")
            p$pair_error
        else is.finite(x$error)]
        out[[length(out) + 1L]] <- cbind(x[1L, c("scenario", "stage", "kind", "level")], method = method,
            sample = sample, n_total = nrow(x), n_estimated = sum(is.finite(x$estimate)), n_error = length(e),
            bias = nb_mean(e), mcse_bias = nb_mcse(e), mae = nb_mean(abs(e)), rmse = if (length(e))
                sqrt(mean(e^2))
            else NA_real_)
    }
    nb_bind(out)
}

cr_atomic_rds <- function (x, path)
{
    tmp <- paste0(path, ".pending")
    saveRDS(x, tmp)
    if (!file.rename(tmp, path))
        stop("Cannot commit checkpoint: ", path)
}

cr_grid_label <- function (x)
paste(formatC(x, format = "f", digits = 2), collapse = ";")

cr_csv <- function (x, file)
{
    if (is.null(x))
        x <- data.frame()
    utils::write.csv(x, file, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
}

cr_method_rows <- function (z)
{
    a <- z[z$method == "Naive", ]
    b <- z[z$method == "Corrected", ]
    stopifnot(!anyDuplicated(a$repetition), !anyDuplicated(b$repetition), setequal(a$repetition, b$repetition))
    b <- b[match(a$repetition, b$repetition), ]
    list(a = a, b = b, pair_est = is.finite(a$estimate) & is.finite(b$estimate), pair_error = is.finite(a$error) &
        is.finite(b$error))
}

cr_binary_mcse <- function (x)
{
    x <- x[is.finite(x)]
    if (length(x) < 2L)
        return(NA_real_)
    sqrt(mean(x) * (1 - mean(x))/length(x))
}
