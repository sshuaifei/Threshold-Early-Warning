application_config <- function ()
{
    mode <- "full"
    list(mode = mode, seed = 20261108L, folds = 10L, min_supported_fold_fraction = 0.8, C = 3L, pi_grid = c(0,
        0.2, 0.53), include_dense_sensitivity = TRUE, dense_pi_grid = seq(0, 0.53, by = 0.01), reference_pi = 0.2,
        anchor_pi = 0.53, reference_pi_three_grade = 0.59, validation_pis = c(0, 0.53), kappa_target = 0.385,
        pi_upper = 2/3, rho = 0.5, markers = c("alk.phos", "ast", "bili", "albumin", "platelet"), reference_limits = c(115,
            40, 1, 3.5, 140), horizon_years = 3, cost_ratio = 1, fit_starts = 3L, optim_maxit = 600L,
        cox_iter_max = 60L, min_group_events = 10L, min_group_patients = 20L, min_person_time_fraction = 0.1,
        profile_tie_tolerance = 1e-08, edge_fraction = 0.1, alpha_test = 0.05, validation_min_group_patients = 20L,
        validation_min_group_events = 5L, agreement_curve_points = 201L)
}

load_observations <- function (cfg)
{
    x <- survival::pbcseq
    # Match the 15 significant digits of the original CSV import.
    x$age <- as.numeric(sprintf("%.15g", x$age))
    x$sex <- as.character(x$sex)
    stopifnot(nrow(x) == 1945L, length(unique(x$id)) == 312L)
    required <- c("id", "day", "futime", "status", "age", "sex", "stage", cfg$markers)
    stopifnot(all(required %in% names(x)))
    x <- x[order(x$id, x$day), ]
    rownames(x) <- NULL
    stopifnot(!anyDuplicated(x[c("id", "day")]), !anyNA(x[c("id", "day", "futime", "status", "age", "sex",
        "stage")]), all(x$stage %in% 1:4), all(x$status %in% 0:2), all(x$sex %in% c("f", "m")), all(x$day >=
        0), all(x$day < x$futime))
    for (ii in split(seq_len(nrow(x)), x$id)) {
        stopifnot(sum(x$day[ii] == 0) == 1L, length(unique(x$futime[ii])) == 1L, length(unique(x$status[ii])) ==
            1L)
    }
    original_ids <- sort(unique(x$id))
    x$original_id <- x$id
    x$id <- match(x$id, original_ids)
    x$time <- x$day/365.25
    x$Y <- pmax(as.integer(x$stage) - 1L, 1L)
    b <- x[x$day == 0, ]
    list(visits = x, baseline = b, missingness = data.frame(marker = cfg$markers, baseline_missing = vapply(b[cfg$markers],
        function(v) sum(!is.finite(v) | v <= 0), integer(1)), visit_missing = vapply(x[cfg$markers],
        function(v) sum(!is.finite(v) | v <= 0), integer(1))))
}

learn_transform <- function (observations, training_ids, cfg)
{
    b <- observations[observations$day == 0 & observations$id %in% training_ids, ]
    medians <- vapply(b[cfg$markers], function(v) median(v[is.finite(v) & v > 0]), numeric(1))
    stopifnot(all(is.finite(medians)), all(medians > 0))
    X <- as.matrix(b[cfg$markers])
    for (j in seq_along(cfg$markers)) X[!is.finite(X[, j]) | X[, j] <= 0, j] <- medians[j]
    S <- ukpbc_score(sweep(X, 2, cfg$reference_limits, "/"))
    ans <- list(medians = medians, score_mean = mean(S), score_sd = sd(S), age_mean = mean(b$age), age_sd = sd(b$age),
        training_ids = sort(unique(b$id)))
    stopifnot(is.finite(ans$score_sd), ans$score_sd > 0, ans$age_sd > 0)
    ans
}

transform_observations <- function (observations, transform, cfg)
{
    v <- observations
    for (name in cfg$markers) {
        z <- v[[name]]
        for (ii in split(seq_len(nrow(v)), v$id)) {
            previous <- transform$medians[[name]]
            for (k in ii) {
                if (is.finite(z[k]) && z[k] > 0)
                  previous <- z[k]
                z[k] <- previous
            }
        }
        v[[name]] <- z
    }
    v$score_raw <- ukpbc_score(sweep(as.matrix(v[cfg$markers]), 2, cfg$reference_limits, "/"))
    v$S <- (v$score_raw - transform$score_mean)/transform$score_sd
    b <- v[v$day == 0, ]
    b <- b[order(b$id), ]
    rownames(b) <- NULL
    subjects <- data.frame(id = b$id, original_id = b$original_id, end = b$futime/365.25, event = as.integer(b$status >
        0), W1 = (b$age - transform$age_mean)/transform$age_sd, W2 = as.integer(b$sex == "m"))
    stopifnot(identical(subjects$id, seq_len(nrow(subjects))))
    list(visits = v, subjects = subjects, baseline = b, transform = transform)
}

estimate_rules <- function (prepared, training_ids, pi_values, cfg, label = "all")
{
    v <- prepared$visits[prepared$visits$id %in% training_ids, ]
    fits <- list()
    previous <- NULL
    for (pi in pi_values) {
        cat(sprintf("[%s] pi=%.3f: estimate t and profile every score partition\n", label, pi))
        flush.console()
        fit <- fit_grading_thresholds(v$S, v$Y, cfg$C, pi, cfg$rho, cfg, previous)
        scan <- risk <- NULL
        if (identical(fit$status, "ok")) {
            previous <- fit$par
            risk <- build_risk_intervals(list(visits = v, subjects = prepared$subjects), fit$t, cfg$C)
            scan <- scan_warning_thresholds(risk, fit$t, cfg$C, cfg)
            cat("  t =", paste(round(fit$t, 3), collapse = ", "), "; H =", paste(round(scan$H, 3), collapse = ", "),
                "\n")
        }
        else cat("  grading status:", fit$status, "\n")
        fits[[pi_label(pi)]] <- list(pi = pi, grading = fit, scan = scan, risk = risk)
    }
    attr(fits, "training_ids") <- sort(unique(v$id))
    attr(fits, "training_visit_count") <- nrow(v)
    fits
}

describe_rules <- function (prepared, rules, cfg)
{
    thresholds <- diagnostics <- profiles <- labels <- changes <- list()
    ref <- apply_baseline_rule(prepared, rules[[pi_label(0)]], cfg)
    for (key in names(rules)) {
        rule <- rules[[key]]
        pi <- rule$pi
        lab <- apply_baseline_rule(prepared, rule, cfg)
        labels[[key]] <- lab
        changes[[key]] <- compare_labels(lab, ref)
        if (!is.null(rule$scan)) {
            dg <- rule$scan$diagnostics
            dg$pi <- pi
            diagnostics[[key]] <- dg
            pr <- rule$scan$curves
            pr$pi <- pi
            profiles[[key]] <- pr
        }
        for (c in seq_len(cfg$C)) {
            dg <- if (!is.null(rule$scan))
                rule$scan$diagnostics[c, ]
            else NULL
            chosen <- if (!is.null(rule$scan))
                rule$scan$curves[rule$scan$curves$grade == c & rule$scan$curves$selected_representative,
                  , drop = FALSE]
            else NULL
            thresholds[[length(thresholds) + 1L]] <- data.frame(pi = pi, grade = c, t = if (c < cfg$C)
                rule$grading$t[c]
            else NA_real_, t_status = rule$grading$status, H = if (!is.null(dg))
                dg$H
            else NA_real_, H_status = if (!is.null(dg))
                dg$H_status
            else "grading_failed", HR_descriptive = if (!is.null(chosen) && nrow(chosen))
                chosen$HR[1L]
            else NA_real_, training_events_D0 = if (!is.null(chosen) && nrow(chosen))
                chosen$events_D0[1L]
            else NA_integer_, training_events_D1 = if (!is.null(chosen) && nrow(chosen))
                chosen$events_D1[1L]
            else NA_integer_, H_cell_lower = if (!is.null(dg))
                dg$H_cell_lower
            else NA_real_, H_cell_upper = if (!is.null(dg))
                dg$H_cell_upper
            else NA_real_)
        }
    }
    th <- bind_fill(thresholds)
    th$t_raw <- th$t * prepared$transform$score_sd + prepared$transform$score_mean
    th$H_raw <- th$H * prepared$transform$score_sd + prepared$transform$score_mean
    th$n_patients_in_grade <- NA_integer_
    th$n_patients_above_H <- NA_integer_
    labs <- bind_fill(labels)
    for (k in seq_len(nrow(th))) {
        step_same_grade <- !is.na(labs$grade) & labs$pi == th$pi[k] & labs$grade == th$grade[k]
        th$n_patients_in_grade[k] <- sum(step_same_grade)
        th$n_patients_above_H[k] <- sum(step_same_grade & !is.na(labs$warning) & labs$warning == 1L)
    }
    sens <- list()
    for (type in c("t", "H")) for (c in seq_len(if (type == "t") cfg$C - 1L else cfg$C)) {
        x <- th[th$grade == c, type]
        z <- range_summary(x)
        z["available_width"] <- if (sum(is.finite(x)) >= 2L)
            z["available_width"]
        else NA_real_
        sens[[length(sens) + 1L]] <- data.frame(parameter = type, grade = c, as.list(z))
    }
    list(thresholds = th, labels = labs, reclassification = bind_fill(changes), sensitivity = bind_fill(sens),
        diagnostics = bind_fill(diagnostics), profiles = bind_fill(profiles))
}

grade_marginals <- function (observations, cfg)
{
    b <- observations$baseline
    m <- cfg$markers
    complete <- complete.cases(b[, m]) & apply(b[, m], 1L, function(v) all(is.finite(v) & v > 0))
    tab <- function(stage) as.numeric(table(factor(stage, levels = 1:4))/length(stage))
    p4 <- tab(b$stage[complete])
    p4_all <- tab(b$stage)
    merge3 <- function(p) c(p[1L] + p[2L], p[3L], p[4L])
    list(n_all = nrow(b), n_complete = sum(complete), p4_complete = p4, p4_all = p4_all, p3_complete = merge3(p4),
        p3_all = merge3(p4_all), observed_3_all = data.frame(grade = seq_len(cfg$C), proportion = merge3(p4_all),
            n = nrow(b)))
}

anchoring_table <- function (marg, cfg)
{
    specs <- list(list(name = "recorded grade, four levels, complete markers", p = marg$p4_complete,
        n = marg$n_complete), list(name = "recorded grade, four levels, all baseline", p = marg$p4_all,
        n = marg$n_all), list(name = "recorded grade, three levels used here, complete markers", p = marg$p3_complete,
        n = marg$n_complete), list(name = "recorded grade, three levels used here, all baseline", p = marg$p3_all,
        n = marg$n_all))
    rows <- lapply(specs, function(s) {
        pi_hat <- solve_pi_for_kappa(s$p, cfg$kappa_target, cfg$rho, cfg$pi_upper)
        z <- if (is.finite(pi_hat))
            agreement_at(s$p, pi_hat, cfg$rho)
        else c(crude = NA, chance = NA, kappa = NA)
        data.frame(marginal = s$name, levels = length(s$p), n = s$n, proportions = paste(formatC(s$p,
            format = "f", digits = 4), collapse = ", "), s_index = sum(s$p^2), a_index = 1 - (s$p[1L] +
            s$p[length(s$p)])/2, b_index = 0.5 * sum(diff(s$p)^2), kappa_target = cfg$kappa_target, pi_solving_target = pi_hat,
            crude_at_solution = z[["crude"]], chance_at_solution = z[["chance"]], kappa_at_solution = z[["kappa"]],
            admissible = is.finite(pi_hat) && pi_hat < cfg$pi_upper)
    })
    bind_fill(rows)
}

grade_implication <- function (prepared, rules, marg, cfg)
{
    b <- prepared$baseline
    rows <- list(data.frame(source = "recorded grade", pi = NA_real_, grade = seq_len(cfg$C), proportion = marg$observed_3_all$proportion,
        n = nrow(b)))
    for (key in names(rules)) {
        rule <- rules[[key]]
        if (rule$grading$status != "ok")
            next
        g <- findInterval(b$S, rule$grading$t) + 1L
        rows[[length(rows) + 1L]] <- data.frame(source = "score grade from fitted t", pi = rule$pi, grade = seq_len(cfg$C),
            proportion = as.numeric(table(factor(g, levels = seq_len(cfg$C)))/length(g)), n = length(g))
    }
    bind_fill(rows)
}

use_level_comparison <- function (prepared, rules, cfg)
{
    b <- prepared$baseline
    b_time <- b$futime/365.25
    b_event <- as.integer(b$status > 0)
    rows <- list()
    for (key in names(rules)) {
        rule <- rules[[key]]
        if (rule$grading$status != "ok" || is.null(rule$scan))
            next
        th <- rule$grading$t
        H <- rule$scan$H
        grade <- findInterval(b$S, th) + 1L
        for (cc in seq_len(cfg$C)) {
            h <- H[cc]
            t_upper <- if (cc < cfg$C)
                th[cc]
            else Inf
            in_grade <- grade == cc
            has_h <- is.finite(h)
            below_in <- in_grade & has_h & b$S < h
            incr <- in_grade & has_h & b$S >= h
            above_t <- grade > cc
            below_h <- !incr & !above_t
            km <- function(ii) km_absolute_risk(b_time[ii], b_event[ii], cfg$horizon_years)
            k_below <- km(below_in)
            k_incr <- km(incr)
            k_above_t <- km(above_t)
            k_below_h <- km(below_h)
            rows[[length(rows) + 1L]] <- data.frame(pi = rule$pi, grade = cc, boundary_exists = cc <
                cfg$C, H = h, t_upper = t_upper, n_total = nrow(b), n_grade = sum(in_grade), n_flag_by_t = sum(above_t),
                n_flag_by_H = sum(above_t | incr), flag_rate_by_t = mean(above_t), flag_rate_by_H = mean(above_t |
                  incr), n_below_H_within_grade = sum(below_in), n_at_or_above_H_within_grade = sum(incr),
                n_below_H_all = sum(below_h), n_above_t_all = sum(above_t), risk_below_H_within_grade = k_below$risk,
                events_below_H_within_grade = k_below$events_by_horizon, risk_at_or_above_H_within_grade = k_incr$risk,
                events_at_or_above_H_within_grade = k_incr$events_by_horizon, risk_above_t = k_above_t$risk,
                events_above_t = k_above_t$events_by_horizon, risk_below_H_all = k_below_h$risk, events_below_H_all = k_below_h$events_by_horizon,
                rd_within_grade = if (is.finite(k_incr$risk) && is.finite(k_below$risk))
                  k_incr$risk - k_below$risk
                else NA_real_, rd_boundary = if (is.finite(k_above_t$risk) && is.finite(k_below_h$risk))
                  k_above_t$risk - k_below_h$risk
                else NA_real_, status_within_grade = if (!has_h)
                  "no_H"
                else if (!sum(incr) || !sum(below_in))
                  "empty_group"
                else if (is.finite(k_incr$risk) && is.finite(k_below$risk))
                  "ok"
                else "insufficient_followup")
        }
    }
    out <- bind_fill(rows)
    unavailable <- !is.finite(out$H)
    out$n_flag_by_H_known_lower_bound <- out$n_flag_by_H
    out$n_unknown_H_within_grade <- ifelse(unavailable, out$n_grade, 0L)
    for (nm in c("n_flag_by_H", "flag_rate_by_H", "n_below_H_within_grade", "n_at_or_above_H_within_grade",
        "n_below_H_all", "rd_boundary")) out[[nm]][unavailable] <- NA_real_
    out
}

validate_frozen_thresholds <- function (observations, cfg, fold_thresholds = NULL)
{
    stopifnot(length(cfg$validation_pis) == 2L, 0 %in% cfg$validation_pis)
    assignment <- make_patient_partition(observations, cfg)
    pi_values <- cfg$validation_pis
    labels <- threshold_log <- fold_log <- preprocessing <- list()
    fold_models <- list()
    for (fold in seq_len(cfg$folds)) {
        test_ids <- assignment$id[assignment$fold == fold]
        train_ids <- setdiff(assignment$id, test_ids)
        transform <- learn_transform(observations, train_ids, cfg)
        prepared <- transform_observations(observations, transform, cfg)
        if (is.null(fold_thresholds)) {
            rules <- estimate_rules(prepared, train_ids, pi_values, cfg, paste("validation fold", fold))
        } else {
            rows <- fold_thresholds[fold_thresholds$fold == fold, ]
            rules <- archived_rules(rows, pi_values, cfg)
        }
        preprocessing[[as.character(fold)]] <- transform
        fold_models[[as.character(fold)]] <- rules
        a <- apply_baseline_rule(prepared, rules[[pi_label(pi_values[1L])]], cfg)
        b <- apply_baseline_rule(prepared, rules[[pi_label(pi_values[2L])]], cfg)
        a <- a[a$id %in% test_ids, ]
        b <- b[b$id %in% test_ids, ]
        stopifnot(identical(a$id, b$id))
        grade_agrees <- !is.na(a$grade) & !is.na(b$grade) & a$grade == b$grade
        both_H_known <- is.finite(a$H) & is.finite(b$H)
        for (z in list(a, b)) {
            z$fold <- fold
            z$same_grade <- grade_agrees
            z$common_grade <- ifelse(grade_agrees, a$grade, NA_integer_)
            z$both_H_known <- both_H_known
            z$eligible <- grade_agrees & both_H_known
            z$exclusion_reason <- ifelse(!grade_agrees, "grading_disagreement", ifelse(!both_H_known,
                "training_H_unavailable_in_at_least_one_rule", "included"))
            labels[[length(labels) + 1L]] <- z
        }
        for (key in names(rules)) {
            rule <- rules[[key]]
            dg <- if (!is.null(rule$scan))
                rule$scan$diagnostics
            else data.frame(grade = seq_len(cfg$C), H = NA_real_, H_status = rule$grading$status)
            dg$fold <- fold
            dg$pi <- rule$pi
            threshold_log[[length(threshold_log) + 1L]] <- dg
        }
        fold_log[[fold]] <- data.frame(fold = fold, train_n = length(train_ids), test_n = length(test_ids),
            training_ids_verified = if (is.null(fold_thresholds)) setequal(attr(rules, "training_ids"), train_ids) else NA, training_scaling_verified = identical(transform$training_ids,
                sort(train_ids)), no_patient_overlap = !any(transform$training_ids %in% test_ids),
            common_grade_n = sum(grade_agrees), common_grade_and_H_n = sum(grade_agrees & both_H_known))
    }
    lab <- bind_fill(labels)
    dg <- bind_fill(threshold_log)
    support <- list()
    for (c in seq_len(cfg$C)) for (fold in seq_len(cfg$folds)) {
        rows <- dg[dg$fold == fold & dg$grade == c, ]
        known <- nrow(rows) == length(pi_values) && all(is.finite(rows$H))
        support[[length(support) + 1L]] <- data.frame(grade = c, fold = fold, both_training_H_known = known,
            H_uncorrected = rows$H[match(0, rows$pi)], H_anchored = rows$H[match(cfg$anchor_pi, rows$pi)])
    }
    by_rule <- summarise_contrasts(lab, dg, pi_values, cfg, "by_rule")
    paired <- summarise_contrasts(lab, dg, pi_values, cfg, "paired")
    list(partition = assignment, labels = lab, summary = paired$summary, by_rule = by_rule$summary, km = bind_fill(list(by_rule$km,
        paired$km)), H_support_by_fold = bind_fill(support), training_diagnostics = dg, fold_log = bind_fill(fold_log),
        transforms = preprocessing, training_models = fold_models)
}

check_application <- function (input, prepared, rules, description, validation, marg, anchoring, use_level, cfg)
{
    checks <- list()
    add <- function(name, pass, detail = "") checks[[length(checks) + 1L]] <<- data.frame(check = name,
        pass = isTRUE(pass), detail = detail)
    add("prespecified_pi_grid", identical(cfg$pi_grid, c(0, 0.2, 0.53)), paste(cfg$pi_grid, collapse = ", "))
    add("pi_inside_admissible_domain", all(cfg$pi_grid >= 0 & cfg$pi_grid < cfg$pi_upper))
    add("per_element_diagonal_dominance", all(vapply(cfg$pi_grid, function(p) {
        M <- misclass_matrix(cfg$C, p, cfg$rho)
        all(diag(M) > apply(M - diag(diag(M)), 1L, max))
    }, logical(1))))
    add("misclassification_rows_sum_to_one", all(vapply(cfg$pi_grid, function(p) max(abs(rowSums(misclass_matrix(cfg$C,
        p, cfg$rho)) - 1)) < 1e-12, logical(1))))
    add("four_level_marginal_solves_to_anchor", all(abs(anchoring$pi_solving_target[anchoring$levels ==
        4L] - cfg$anchor_pi) < 0.01), paste(round(anchoring$pi_solving_target[anchoring$levels == 4L],
        4), collapse = ", "))
    add("three_level_resolve_documented", all(abs(anchoring$pi_solving_target[anchoring$levels == 3L] -
        cfg$reference_pi_three_grade) < 0.001), paste(round(anchoring$pi_solving_target[anchoring$levels ==
        3L], 4), collapse = ", "))
    add("closed_form_matches_matrix_definition", all(abs(anchoring$kappa_at_solution - cfg$kappa_target) <
        1e-06))
    add("anchor_is_inside_grid", cfg$anchor_pi %in% cfg$pi_grid && cfg$anchor_pi %in% cfg$validation_pis)
    add("all_full_cohort_grading_fits_converged", all(vapply(rules, function(x) x$grading$status == "ok",
        logical(1))))
    add("same_fixed_score_for_every_pi", all(vapply(split(description$labels, description$labels$pi),
        function(x) isTRUE(all.equal(x$S, prepared$baseline$S)), logical(1))))
    for (key in names(rules)) {
        rule <- rules[[key]]
        if (is.null(rule$scan))
            next
        for (g in seq_len(cfg$C)) {
            rows <- rule$scan$curves[rule$scan$curves$grade == g, ]
            risk <- rule$risk[rule$risk$grade == g, ]
            bounds <- c(-Inf, rule$grading$t, Inf)
            xs <- sort(unique(risk$S))
            expected <- if (length(xs) >= 2L)
                which(head(xs, -1L) < bounds[g + 1L] & tail(xs, -1L) > bounds[g])
            else integer()
            actual <- if (length(xs))
                findInterval(rows$H, xs, left.open = TRUE)
            else integer()
            add(sprintf("every_distinct_partition_pi_%s_grade_%d", key, g), identical(actual, expected))
            selected <- rows$selected_representative
            positive <- rows$status == "ok" & is.finite(rows$delta) & rows$delta > 0
            selected_ok <- if (any(positive))
                sum(selected) == 1L && any(selected & positive) && abs(rows$loglik[selected] - max(rows$loglik[positive])) <=
                  cfg$profile_tie_tolerance
            else !any(selected)
            add(sprintf("H_argmax_supported_loglik_pi_%s_grade_%d", key, g), selected_ok)
            chosen <- rows[selected, ]
            supported <- nrow(chosen) == 0L || all(chosen$status == "ok" & chosen$events_D0 >= cfg$min_group_events &
                chosen$events_D1 >= cfg$min_group_events & chosen$patients_D0 >= cfg$min_group_patients &
                chosen$patients_D1 >= cfg$min_group_patients & chosen$min_person_time_fraction >= cfg$min_person_time_fraction)
            add(sprintf("selected_H_event_support_pi_%s_grade_%d", key, g), supported)
        }
    }
    add("patient_folds_disjoint", all(validation$fold_log$no_patient_overlap))
    add("threshold_fits_training_only", all(validation$fold_log$training_ids_verified))
    add("transform_parameters_training_only", all(validation$fold_log$training_scaling_verified))
    n <- nrow(input$baseline)
    add("one_heldout_label_per_patient_and_version", nrow(validation$labels) == length(cfg$validation_pis) *
        n && !anyDuplicated(validation$labels[c("id", "pi")]))
    labels <- validation$labels
    add("unknown_H_does_not_become_low_risk", all(is.na(labels$warning[!is.finite(labels$H)])))
    add("independent_outcome_matches_original_data", all(labels$terminal_event == as.integer(input$baseline$status[match(labels$id,
        input$baseline$id)] > 0)) && all(abs(labels$time - input$baseline$futime[match(labels$id, input$baseline$id)]/365.25) <
        1e-12))
    for (g in seq_len(cfg$C)) {
        a <- labels[labels$pi == 0 & labels$eligible & labels$common_grade == g, "id"]
        b <- labels[labels$pi == cfg$anchor_pi & labels$eligible & labels$common_grade == g, "id"]
        add(paste0("same_validation_patients_both_rules_grade_", g), identical(sort(a), sort(b)))
    }
    x <- input$visits
    counts <- table(x$id)
    id <- as.integer(names(counts)[which.max(counts)])
    days <- x$day[x$id == id]
    cut <- days[ceiling(length(days)/2)]
    reduced <- x[x$id != id | x$day <= cut, ]
    p2 <- transform_observations(reduced, prepared$transform, cfg)
    add("no_future_measurements_used_for_past_score", isTRUE(all.equal(prepared$visits$S[prepared$visits$id ==
        id & prepared$visits$day <= cut], p2$visits$S[p2$visits$id == id])))
    known <- km_absolute_risk(c(1, 2, 4, 5), c(1L, 0L, 1L, 1L), 4.5)
    add("KM_handles_early_censoring_known_answer", abs(known$risk - 0.625) < 1e-12)
    outside <- km_absolute_risk(c(1, 2), c(1L, 0L), 3)
    add("KM_does_not_extrapolate_after_last_censor", is.na(outside$risk) && outside$status == "no_followup_to_horizon")
    v <- validation$summary
    ok <- startsWith(v$status, "reportable")
    add("reported_paired_contrasts_have_event_support", all(v$below_n[ok] >= cfg$validation_min_group_patients &
        v$above_n[ok] >= cfg$validation_min_group_patients & v$below_events[ok] >= cfg$validation_min_group_events &
        v$above_events[ok] >= cfg$validation_min_group_events))
    add("unsupported_contrasts_left_missing", all(is.na(v$risk_difference[!ok])))
    add("no_missing_H_sensitivity_presented_as_zero_width", all(is.na(description$sensitivity$available_width[description$sensitivity$n_available <
        2L])))
    add("H_rule_contains_t_rule", all(use_level$n_flag_by_H[is.finite(use_level$H)] == use_level$n_flag_by_t[is.finite(use_level$H)] +
        use_level$n_at_or_above_H_within_grade[is.finite(use_level$H)]))
    add("top_grade_has_no_boundary_rule", all(use_level$n_flag_by_t[!use_level$boundary_exists] == 0L))
    add("every_patient_gets_a_grade", all(vapply(split(description$labels, description$labels$pi), function(z) all(!is.na(z$grade)),
        logical(1))))
    bind_fill(checks)
}

run_dense_sensitivity <- function (prepared, cfg, output_directory)
{
    pis <- cfg$dense_pi_grid
    stopifnot(length(pis) >= 2L, !anyDuplicated(pis), all(diff(pis) > 0), all(pis >= 0 & pis < cfg$pi_upper),
        any(abs(pis) < 1e-10))
    dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
    manifest <- list(grid = pis, cfg = cfg, observed = prepared$visits[c("id", "time", "S", "Y")], subjects = prepared$subjects)
    mf <- file.path(output_directory, "dense_manifest.rds")
    if (file.exists(mf)) {
        if (!identical(readRDS(mf), manifest))
            stop("Dense-grid config/data changed; use a new output directory.")
    }
    else saveRDS(manifest, mf)
    rules <- list()
    warm <- NULL
    for (pi in pis) {
        f <- file.path(output_directory, paste0("pi_", pi_label(pi), ".rds"))
        if (file.exists(f))
            rule <- readRDS(f)
        else {
            cat(sprintf("[dense empirical grid] pi=%.3f\n", pi))
            flush.console()
            fit <- fit_grading_thresholds(prepared$visits$S, prepared$visits$Y, cfg$C, pi, cfg$rho, cfg,
                warm)
            scan <- NULL
            if (identical(fit$status, "ok"))
                scan <- scan_warning_thresholds(build_risk_intervals(list(visits = prepared$visits, subjects = prepared$subjects),
                  fit$t, cfg$C), fit$t, cfg$C, cfg)
            rule <- list(pi = pi, grading = fit, scan = scan)
            saveRDS(rule, f)
        }
        if (identical(rule$grading$status, "ok"))
            warm <- rule$grading$par
        rules[[pi_label(pi)]] <- rule
    }
    th <- rows <- list()
    for (rule in rules) for (g in seq_len(cfg$C)) {
        dg <- if (!is.null(rule$scan))
            rule$scan$diagnostics[g, ]
        else NULL
        th[[length(th) + 1L]] <- data.frame(pi = rule$pi, grade = g, t = if (g < cfg$C)
            rule$grading$t[g]
        else NA_real_, t_status = rule$grading$status, H = if (!is.null(rule$scan))
            rule$scan$H[g]
        else NA_real_, H_status = if (!is.null(rule$scan))
            rule$scan$status[g]
        else "grading_failed", H_cell_lower = if (!is.null(dg))
            dg$H_cell_lower
        else NA_real_, H_cell_upper = if (!is.null(dg))
            dg$H_cell_upper
        else NA_real_)
    }
    th <- bind_fill(th)
    for (g in seq_len(cfg$C)) {
        z <- th[th$grade == g, ]
        z <- z[order(z$pi), ]
        for (j in seq_len(nrow(z) - 1L)) rows[[length(rows) + 1L]] <- data.frame(grade = g, pi_left = z$pi[j],
            pi_right = z$pi[j + 1L], H_left = z$H[j], H_right = z$H[j + 1L], delta_H = z$H[j + 1L] -
                z$H[j], both_estimable = is.finite(z$H[j]) && is.finite(z$H[j + 1L]))
    }
    th$t_raw <- th$t * prepared$transform$score_sd + prepared$transform$score_mean
    th$H_raw <- th$H * prepared$transform$score_sd + prepared$transform$score_mean
    result <- list(thresholds = th, changes = bind_fill(rows), rules = rules)
    saveRDS(result, file.path(output_directory, "dense_completed.rds"))
    result
}

pi_label <- function (pi)
sprintf("%.3f", pi)

apply_baseline_rule <- function (prepared, rule, cfg)
{
    b <- prepared$baseline
    ans <- data.frame(id = b$id, original_id = b$original_id, S = b$S, score_raw = b$score_raw, time = b$futime/365.25,
        terminal_event = as.integer(b$status > 0), pi = rule$pi, grade = NA_integer_, H = NA_real_, warning = NA_integer_,
        H_status = "grading_failed")
    if (rule$grading$status != "ok" || is.null(rule$scan))
        return(ans)
    ans$grade <- findInterval(ans$S, rule$grading$t) + 1L
    ans$H <- rule$scan$H[ans$grade]
    ans$H_status <- rule$scan$status[ans$grade]
    ok <- is.finite(ans$H)
    ans$warning[ok] <- as.integer(ans$S[ok] >= ans$H[ok])
    ans
}

compare_labels <- function (new, reference)
{
    stopifnot(identical(new$id, reference$id))
    g <- !is.na(new$grade) & !is.na(reference$grade)
    w <- !is.na(new$warning) & !is.na(reference$warning)
    same_grade <- g & new$grade == reference$grade
    ws <- w & same_grade
    data.frame(pi = new$pi[1L], N = nrow(new), grade_comparable_n = sum(g), grade_changed_n = sum(new$grade[g] !=
        reference$grade[g]), grade_agreement = if (any(g))
        mean(new$grade[g] == reference$grade[g])
    else NA_real_, warning_comparable_n = sum(w), warning_changed_n = sum(new$warning[w] != reference$warning[w]),
        warning_agreement = if (any(w))
            mean(new$warning[w] == reference$warning[w])
        else NA_real_, same_grade_warning_comparable_n = sum(ws), same_grade_warning_changed_n = sum(new$warning[ws] !=
            reference$warning[ws]), warning_unknown_n = sum(is.na(new$warning)), reference_only_known_n = sum(is.na(new$warning) &
            !is.na(reference$warning)), new_only_known_n = sum(!is.na(new$warning) & is.na(reference$warning)))
}

solve_pi_for_kappa <- function (p, target, rho, upper)
{
    s <- sum(p^2)
    a <- 1 - (p[1L] + p[length(p)])/2
    b <- 0.5 * sum(diff(p)^2)
    pi <- (1 - s) * (1 - target)/((a - b) + b * target)
    if (!is.finite(pi) || pi <= 0 || pi >= upper)
        return(NA_real_)
    as.numeric(pi)
}

agreement_at <- function (p, pi, rho)
{
    M <- misclass_matrix(length(p), pi, rho)
    po <- sum(p * diag(M))
    q <- as.vector(p %*% M)
    pe <- sum(p * q)
    c(crude = po, chance = pe, kappa = (po - pe)/(1 - pe))
}

km_absolute_risk <- function (time, event, horizon)
{
    ans <- list(n = length(time), events_by_horizon = sum(event == 1L & time <= horizon), early_censored = sum(event ==
        0L & time < horizon), at_risk_horizon = sum(time >= horizon), risk = NA_real_, status = "empty_group")
    if (!length(time))
        return(ans)
    stopifnot(length(time) == length(event), all(time > 0), all(event %in% 0:1))
    fit <- survival::survfit(survival::Surv(time, event) ~ 1, conf.type = "none")
    ii <- which(fit$time <= horizon)
    s <- if (length(ii))
        fit$surv[max(ii)]
    else 1
    if (max(time) < horizon && s > 0) {
        ans$status <- "no_followup_to_horizon"
        return(ans)
    }
    ans$risk <- as.numeric(1 - s)
    ans$status <- "ok"
    ans
}

make_patient_partition <- function (observations, cfg)
{
    b <- observations[observations$day == 0, ]
    set.seed(cfg$seed)
    stratum <- ifelse(b$status > 0 & b$futime/365.25 <= cfg$horizon_years, "case", ifelse(b$futime/365.25 >
        cfg$horizon_years, "control", "early_censored"))
    fold <- integer(nrow(b))
    for (ii in split(seq_len(nrow(b)), stratum)) fold[ii] <- sample(rep(seq_len(cfg$folds), length.out = length(ii)))
    data.frame(id = b$id, original_id = b$original_id, fold = fold, stratum = stratum)
}

summarise_contrasts <- function (lab, dg, pi_values, cfg, scope)
{
    reports <- km_rows <- list()
    missing_status <- if (scope == "paired")
        "no_common_training_H_support"
    else "no_training_H_support"
    for (pi in pi_values) {
        z_all <- lab[lab$pi == pi, ]
        for (c in seq_len(cfg$C)) {
            if (scope == "by_rule") {
                same <- !is.na(z_all$grade) & z_all$grade == c
                incl <- same & !is.na(z_all$warning) & !is.na(z_all$H)
            }
            else {
                same <- z_all$same_grade & !is.na(z_all$common_grade) & z_all$common_grade == c
                incl <- same & z_all$eligible
            }
            if (scope == "paired") {
                supported <- sort(unique(dg$fold))
                supported <- supported[vapply(supported, function(fd) {
                  v <- dg[dg$fold == fd & dg$grade == c, ]
                  all(vapply(pi_values, function(p) {
                    k <- which(abs(v$pi - p) < 1e-09)
                    length(k) == 1L && is.finite(v$H[k])
                  }, logical(1)))
                }, logical(1))]
            }
            else supported <- sort(unique(dg$fold[dg$pi == pi & dg$grade == c & is.finite(dg$H)]))
            below <- z_all[incl & !is.na(z_all$warning) & z_all$warning == 0L, ]
            above <- z_all[incl & !is.na(z_all$warning) & z_all$warning == 1L, ]
            low <- km_absolute_risk(below$time, below$terminal_event, cfg$horizon_years)
            high <- km_absolute_risk(above$time, above$terminal_event, cfg$horizon_years)
            status <- contrast_status(low, high, sum(incl), length(supported), cfg, missing_status)
            reportable <- startsWith(status, "reportable")
            reports[[length(reports) + 1L]] <- data.frame(scope = scope, pi = pi, grade = c, horizon_years = cfg$horizon_years,
                all_patients = nrow(z_all), same_grade_n = sum(same), evaluated_n = sum(incl), fraction_of_same_grade = if (sum(same))
                  sum(incl)/sum(same)
                else NA_real_, supported_folds = length(supported), intended_folds = cfg$folds, below_n = low$n,
                below_events = low$events_by_horizon, above_n = high$n, above_events = high$events_by_horizon,
                below_early_censor = low$early_censored, above_early_censor = high$early_censored, below_at_risk_horizon = low$at_risk_horizon,
                above_at_risk_horizon = high$at_risk_horizon, below_risk_diagnostic = low$risk, above_risk_diagnostic = high$risk,
                below_risk = if (reportable)
                  low$risk
                else NA_real_, above_risk = if (reportable)
                  high$risk
                else NA_real_, risk_difference = if (reportable)
                  high$risk - low$risk
                else NA_real_, status = status)
            if (nrow(below) && nrow(above))
                km_rows[[length(km_rows) + 1L]] <- rbind(data.frame(scope = scope, pi = pi, grade = c,
                  side = "below H", time = below$time, event = below$terminal_event), data.frame(scope = scope,
                  pi = pi, grade = c, side = "at or above H", time = above$time, event = above$terminal_event))
        }
    }
    list(summary = bind_fill(reports), km = bind_fill(km_rows))
}

contrast_status <- function (low, high, n_evaluable, supported_folds, cfg, missing_status)
{
    if (!n_evaluable)
        return(missing_status)
    if (low$n == 0L || high$n == 0L)
        return("empty_warning_group")
    if (min(low$n, high$n) < cfg$validation_min_group_patients)
        return("insufficient_validation_patients")
    if (low$status != "ok" || high$status != "ok")
        return("insufficient_followup_support")
    if (min(low$events_by_horizon, high$events_by_horizon) < cfg$validation_min_group_events)
        return("insufficient_independent_endpoint_events")
    if (supported_folds < max(2L, ceiling(cfg$folds * cfg$min_supported_fold_fraction)))
        return("reportable_on_supported_folds_only")
    "reportable"
}
