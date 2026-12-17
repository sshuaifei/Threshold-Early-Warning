read_simulation_batch <- function (pair_file, method_file, range_file, origin)
{
    p <- lt_read(pair_file)
    m <- lt_read(method_file)
    rg <- lt_read(range_file)
    p <- p[p$group != "J" | p$risk_shape == "step", ]
    key <- function(x) paste(x$scenario, x$kind, x$level)
    a <- m[m$method == "Naive" & m$sample == "all_available", ]
    b <- m[m$method == "Corrected" & m$sample == "all_available", ]
    a <- a[match(key(p), key(a)), ]
    b <- b[match(key(p), key(b)), ]
    rg <- rg[match(key(p), key(rg)), ]
    p$stage <- ifelse(p$group == "J", "validation", "main")
    p$n_naive_estimated <- a$n_estimated
    p$n_corrected_estimated <- b$n_estimated
    p$n_naive_requested <- a$n_requested
    p$n_corrected_requested <- b$n_requested
    p$mean_truth <- a$mean_truth
    p$n_range_complete <- rg$n_complete_width
    p$n_range_truth_evaluable <- rg$n_truth_inclusion
    p$mean_sensitivity_range_width <- rg$mean_sensitivity_width
    p$truth_inclusion_fraction <- rg$truth_inclusion_fraction
    p$origin <- origin
    p
}

lt3_prepare <- function (d)
{
    defaults <- list(n_naive_requested = d$n_total, n_corrected_requested = d$n_total, mean_truth = rep(NA_real_,
        nrow(d)), origin = rep("complete_run", nrow(d)))
    for (nm in names(defaults)) if (!nm %in% names(d))
        d[[nm]] <- defaults[[nm]]
    for (nm in c("n_naive_requested", "n_corrected_requested")) d[[nm]][is.na(d[[nm]])] <- d$n_total[is.na(d[[nm]])]
    d$case_id <- lt3_case_ids(d)
    d$rmse_gain_percent <- 100 * (d$naive_rmse - d$corrected_rmse)/d$naive_rmse
    d$target <- paste0(d$kind, d$level)
    stopifnot(!anyDuplicated(d[c("scenario", "stage", "kind", "level")]))
    d
}

naive_replication_table <- function (results, pi_grid = c(0, 0.2, 0.45))
{
    stopifnot(!anyDuplicated(results[c("scenario", "repetition")]), all(c("scenario", "repetition", "C",
        "pi_true") %in% names(results)))
    out <- list()
    for (i in seq_len(nrow(results))) {
        z <- results[i, ]
        C <- as.integer(z$C)
        context <- data.frame(scenario = z$scenario, repetition = z$repetition, group = nb_get(z, "group",
            "unknown"), C = C, N = nb_get(z, "n_patients", nb_get(z, "N")), pi_true = z$pi_true, rho = nb_get(z,
            "rho"), omega1 = nb_get(z, "omega1"), event_source = nb_get(z, "event_source", "score_crossing"),
            risk_shape = nb_get(z, "risk_shape", "original_smooth"), dgp = nb_get(z, "dgp", "unspecified"),
            label_model = nb_get(z, "label_model", "unspecified"))
        true_on_grid <- any(abs(pi_grid - z$pi_true) < 1e-09)
        kinds <- if (identical(nb_get(z, "analysis_scope", "full"), "grading_only"))
            "t"
        else c("t", "H")
        for (kind in kinds) for (c in seq_len(if (kind == "t") C - 1L else C)) {
            truth <- nb_get(z, paste0(if (kind == "t")
                "t_star_c"
            else "H_star_c", c))
            for (method in c("Naive", "Corrected")) {
                pi <- if (method == "Naive")
                  0
                else z$pi_true
                tag <- sprintf("p%03d", round(100 * pi))
                if (kind == "t") {
                  value <- nb_get(z, paste0(if (method == "Naive")
                    "t_naive_c"
                  else "t_corr_c", c))
                  status <- nb_get(z, if (method == "Naive")
                    "fit_status_p000"
                  else "t_benchmark_status", if (is.finite(value))
                    "ok"
                  else "missing_grading_estimate")
                }
                else {
                  value <- if (method == "Naive" || true_on_grid)
                    nb_get(z, paste0("H_c", c, "_", tag))
                  else NA_real_
                  status <- if (method == "Corrected" && !true_on_grid)
                    "true_pi_not_scanned"
                  else if (is.finite(value))
                    "supported_H"
                  else "H_unavailable"
                }
                out[[length(out) + 1L]] <- cbind(context, kind = kind, level = c, method = method, pi_assumed = pi,
                  estimate = value, truth = truth, error = if (is.finite(truth))
                    value - truth
                  else NA_real_, status = status, interpretation = if (method == "Naive")
                    "uncorrected_same_framework"
                  else "known_pi_benchmark")
            }
        }
    }
    nb_bind(out)
}

naive_method_summary <- function (long)
{
    if (!nrow(long))
        return(data.frame())
    out <- list()
    for (sid in unique(long$scenario)) for (kind in c("t", "H")) {
        s <- long[long$scenario == sid & long$kind == kind, ]
        for (c in sort(unique(s$level))) {
            d <- s[s$level == c, ]
            a <- d[d$method == "Naive", ]
            b <- d[d$method == "Corrected", ]
            b <- b[match(a$repetition, b$repetition), ]
            paired_est <- is.finite(a$estimate) & is.finite(b$estimate)
            paired_err <- is.finite(a$error) & is.finite(b$error)
            for (method in c("Naive", "Corrected")) for (sample in c("all_available", "paired")) {
                x <- if (method == "Naive")
                  a
                else b
                est <- x$estimate[if (sample == "paired")
                  paired_est
                else is.finite(x$estimate)]
                e <- x$error[if (sample == "paired")
                  paired_err
                else is.finite(x$error)]
                requested <- x$status != "true_pi_not_scanned"
                meta <- x[1L, c("scenario", "group", "C", "N", "pi_true", "rho", "omega1", "event_source",
                  "risk_shape", "dgp", "label_model", "kind", "level")]
                out[[length(out) + 1L]] <- cbind(meta, method = method, sample = sample, pi_assumed = x$pi_assumed[1L],
                  n_total = nrow(x), n_requested = sum(requested), n_not_evaluated = sum(!requested),
                  n_estimated = sum(is.finite(x$estimate)), failure_rate = if (any(requested))
                    mean(!is.finite(x$estimate[requested]))
                  else NA_real_, missing_fraction_all_replicates = mean(!is.finite(x$estimate)), n_estimates_in_summary = length(est),
                  n_error = length(e), mean_estimate = nb_mean(est), mean_truth = nb_mean(x$truth), bias = nb_mean(e),
                  mcse_bias = nb_mcse(e), empirical_sd_error = if (length(e) > 1L)
                    sd(e)
                  else NA_real_, mae = nb_mean(abs(e)), mcse_mae = nb_mcse(abs(e)), rmse = if (length(e))
                    sqrt(mean(e^2))
                  else NA_real_, reporting_status = if (!length(e))
                    "no_supported_truth_based_error"
                  else if (length(e) == 1L)
                    "single_replication_descriptive_only"
                  else "Monte_Carlo_summary")
            }
        }
    }
    nb_bind(out)
}

naive_paired_gains <- function (long)
{
    if (!nrow(long))
        return(data.frame())
    out <- list()
    for (sid in unique(long$scenario)) for (kind in c("t", "H")) {
        s <- long[long$scenario == sid & long$kind == kind, ]
        for (c in sort(unique(s$level))) {
            d <- s[s$level == c, ]
            a <- d[d$method == "Naive", ]
            b <- d[d$method == "Corrected", ]
            b <- b[match(a$repetition, b$repetition), ]
            ok <- is.finite(a$error) & is.finite(b$error)
            n <- sum(ok)
            ea <- a$error[ok]
            eb <- b$error[ok]
            gain <- abs(ea) - abs(eb)
            squared_gain <- ea^2 - eb^2
            se <- nb_mcse(gain)
            crit <- if (n >= 2L)
                qt(0.975, n - 1L)
            else NA_real_
            ma <- nb_mean(abs(ea))
            ra <- if (n)
                sqrt(mean(ea^2))
            else NA_real_
            rb <- if (n)
                sqrt(mean(eb^2))
            else NA_real_
            meta <- a[1L, c("scenario", "group", "C", "N", "pi_true", "rho", "omega1", "event_source",
                "risk_shape", "dgp", "label_model", "kind", "level")]
            out[[length(out) + 1L]] <- cbind(meta, n_total = nrow(a), n_paired_estimates = sum(is.finite(a$estimate) &
                is.finite(b$estimate)), n_paired_error = n, paired_available_fraction = n/nrow(a), naive_bias = nb_mean(ea),
                corrected_bias = nb_mean(eb), naive_mae = ma, corrected_mae = nb_mean(abs(eb)), naive_rmse = ra,
                corrected_rmse = rb, mean_signed_shift_naive_minus_corrected = nb_mean(a$estimate - b$estimate),
                mean_absolute_error_reduction = nb_mean(gain), mcse_absolute_error_reduction = se, mc95_lower_mean_absolute_error_reduction = nb_mean(gain) -
                  crit * se, mc95_upper_mean_absolute_error_reduction = nb_mean(gain) + crit * se, mean_squared_error_reduction = nb_mean(squared_gain),
                mcse_squared_error_reduction = nb_mcse(squared_gain), mae_reduction_pct = if (is.finite(ma) &&
                  ma > 1e-12)
                  100 * nb_mean(gain)/ma
                else NA_real_, rmse_reduction_pct = if (is.finite(ra) && ra > 1e-12)
                  100 * (ra - rb)/ra
                else NA_real_, corrected_better_fraction = nb_mean(as.numeric(gain > 1e-12)), tied_fraction = nb_mean(as.numeric(abs(gain) <=
                  1e-12)), uncertainty = "Monte_Carlo_interval_for_mean_loss_gain_not_threshold_CI")
        }
    }
    nb_bind(out)
}

naive_sensitivity_summary <- function (results)
{
    out <- list()
    for (sid in unique(results$scenario)) {
        d <- results[results$scenario == sid, ]
        kinds <- if ("analysis_scope" %in% names(d) && all(d$analysis_scope == "grading_only"))
            "t"
        else c("t", "H")
        for (kind in kinds) for (c in seq_len(if (kind == "t") d$C[1L] - 1L else d$C[1L])) {
            prefix <- if (kind == "t")
                "T_"
            else "Hset_"
            nm <- paste0(prefix, "width_c", c)
            if (!nm %in% names(d))
                next
            width <- d[[nm]]
            cn <- if (kind == "t")
                paste0("T_sensitivity_includes_truth_c", c)
            else "no_H_range_truth_column"
            cover <- if (cn %in% names(d))
                d[[cn]]
            else rep(NA_real_, nrow(d))
            out[[length(out) + 1L]] <- data.frame(scenario = sid, kind = kind, level = c, n_total = nrow(d),
                n_complete_width = sum(is.finite(width)), mean_sensitivity_width = nb_mean(width), mcse_width = nb_mcse(width),
                n_truth_inclusion = sum(is.finite(cover)), truth_inclusion_fraction = nb_mean(cover),
                interpretation = "assumption_grid_range_not_confidence_interval_or_method_accuracy")
        }
    }
    nb_bind(out)
}

nb_bind <- function (rows)
{
    rows <- Filter(function(x) !is.null(x) && nrow(x) > 0L, rows)
    if (!length(rows))
        return(data.frame())
    cols <- unique(unlist(lapply(rows, names)))
    do.call(rbind, lapply(rows, function(x) {
        for (nm in setdiff(cols, names(x))) x[[nm]] <- NA
        x[, cols, drop = FALSE]
    }))
}

lt_read <- function (file)
read.csv(file, check.names = FALSE, fileEncoding = "UTF-8-BOM", stringsAsFactors = FALSE)

lt3_case_ids <- function (d)
{
    id <- d$scenario
    for (p in seq(0, 0.25, 0.05)) id[d$group == "A" & abs(d$pi_true - p) < 1e-09] <- paste0("A", round(p/0.05) +
        1)
    id[d$scenario == "B_symmetric"] <- "B1"
    id[d$scenario == "B_upward"] <- "B2"
    id[d$group == "C"] <- "C1"
    id[d$scenario == "D_decelerate"] <- "D1"
    id[d$scenario == "D_accelerate05"] <- "D2"
    id[d$scenario == "D_accelerate10"] <- "D3"
    id[d$group == "E"] <- paste0("E", d$N[d$group == "E"])
    id[d$group == "J"] <- paste0("J", round(100 * d$pi_true[d$group == "J"]))
    spec <- data.frame(pi = c(0, 0.1, 0.2, 0.3, 0.2, 0.2, 0.2, 0.2), rho = c(0.5, 0.5, 0.5, 0.5, 0.3,
        0.7, 0.5, 0.5), w = c(0, 0, 0, 0, 0, 0, -0.1, 0.1))
    for (i in seq_len(nrow(spec))) {
        s <- spec[i, ]
        ok <- d$C == 3 & d$N == 312 & abs(d$pi_true - s$pi) < 1e-09 & abs(d$rho - s$rho) < 1e-09 & abs(d$omega1 -
            s$w) < 1e-09
        id[ok] <- paste0("R", i)
    }
    id
}

nb_get <- function (z, nm, default = NA_real_)
{
    if (nm %in% names(z))
        z[[nm]][1L]
    else default
}

nb_mean <- function (x)
{
    x <- x[is.finite(x)]
    if (length(x))
        mean(x)
    else NA_real_
}

nb_mcse <- function (x)
{
    x <- x[is.finite(x)]
    if (length(x) >= 2L)
        sd(x)/sqrt(length(x))
    else NA_real_
}
