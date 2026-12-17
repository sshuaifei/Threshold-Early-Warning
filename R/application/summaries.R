application_comparison_audit <- function (description, validation, cfg)
{
    checks <- list()
    add <- function(name, pass, detail = "") checks[[length(checks) + 1L]] <<- data.frame(check = name,
        pass = isTRUE(pass), detail = detail)
    mat <- misclassification_matrix_audit(cfg)
    add("actual_misclassification_matrices_full_rank", all(mat$full_rank))
    dg <- validation$training_diagnostics
    lab <- validation$labels
    pi0 <- 0
    pi1 <- cfg$anchor_pi
    support <- list()
    memberships <- list()
    for (g in seq_len(cfg$C)) {
        common <- sort(unique(dg$fold))
        common <- common[vapply(common, function(fd) {
            v <- dg[dg$fold == fd & dg$grade == g, ]
            all(vapply(c(pi0, pi1), function(p) {
                k <- which(abs(v$pi - p) < 1e-09)
                length(k) == 1L && is.finite(v$H[k])
            }, logical(1)))
        }, logical(1))]
        support[[g]] <- data.frame(grade = g, paired_supported_folds = length(common), intended_folds = cfg$folds,
            fold_ids = paste(common, collapse = ";"))
        a <- lab[abs(lab$pi - pi0) < 1e-09 & lab$eligible & lab$common_grade == g, ]
        b <- lab[abs(lab$pi - pi1) < 1e-09 & lab$eligible & lab$common_grade == g, ]
        add(paste0("identical_paired_patient_ids_grade", g), setequal(a$id, b$id))
        add(paste0("paired_patients_use_common_supported_folds_grade", g), all(a$fold %in% common))
        for (p in c(pi0, pi1)) {
            r <- validation$summary[abs(validation$summary$pi - p) < 1e-09 & validation$summary$grade ==
                g, ]
            add(paste0("common_fold_count_grade", g, "_pi", p), nrow(r) == 1L && r$supported_folds ==
                length(common))
        }
        if (nrow(a))
            memberships[[g]] <- a[c("id", "original_id", "fold", "common_grade", "time", "terminal_event")]
    }
    add("unknown_H_keeps_warning_missing", all(is.na(lab$warning[!is.finite(lab$H)])))
    add("all_validation_rows_are_unique_patient_and_method", !anyDuplicated(lab[c("id", "pi")]))
    transitions <- comparison_transition_counts(description$labels, cfg)
    list(checks = bind_fill(checks), matrices = mat, common_support = bind_fill(support), paired_patient_membership = bind_fill(memberships),
        transitions = transitions, frozen_training_thresholds = frozen_training_thresholds(validation,
            cfg), scope_note = data.frame(item = c("full_cohort_assumptions", "heldout_contrast", "empirical_truth"),
            value = c(paste(cfg$pi_grid, collapse = ";"), paste(cfg$validation_pis, collapse = ";"),
                "unknown; no empirical Bias/RMSE/true-threshold coverage claimed")))
}

lt4_domain <- function (p, step)
{
    p <- sort(p[is.finite(p)])
    if (!length(p))
        return("NA")
    gr <- cumsum(c(1, diff(p) > 1.5 * step))
    parts <- vapply(split(p, gr), function(x) if (length(x) == 1)
        sprintf("{%.2f}", x)
    else sprintf("[%.2f,%.2f]", min(x), max(x)), character(1))
    paste(parts, collapse = " union ")
}

lt4_risks <- function (a)
{
    cfg <- a$config
    rows <- list()
    for (scope in c("full_cohort", "paired", "by_rule")) for (g in 1:cfg$C) for (p in c(0, cfg$anchor_pi)) {
        if (scope == "full_cohort") {
            v <- a$use_level[abs(a$use_level$pi - p) < 1e-09 & a$use_level$grade == g, ]
            ok <- is.finite(v$H)
            x <- data.frame(scope = scope, grade = g, method = if (p == 0)
                "Naive"
            else "Corrected", pi = p, n = v$n_grade, same_grade_n = NA_real_, below_n = if (ok)
                v$n_below_H_within_grade
            else NA_real_, above_n = if (ok)
                v$n_at_or_above_H_within_grade
            else NA_real_, below_events = if (ok)
                v$events_below_H_within_grade
            else NA_real_, above_events = if (ok)
                v$events_at_or_above_H_within_grade
            else NA_real_, below_risk = if (ok)
                v$risk_below_H_within_grade
            else NA_real_, above_risk = if (ok)
                v$risk_at_or_above_H_within_grade
            else NA_real_, risk_difference = if (ok)
                v$rd_within_grade
            else NA_real_, supported_folds = NA_integer_, intended_folds = NA_integer_, status = if (ok)
                "descriptive_full_cohort"
            else "no_H")
        }
        else {
            z <- if (scope == "paired")
                a$validation$summary
            else a$validation$by_rule
            v <- z[abs(z$pi - p) < 1e-09 & z$grade == g, ]
            x <- data.frame(scope = scope, grade = g, method = if (p == 0)
                "Naive"
            else "Corrected", pi = p, n = v$evaluated_n, same_grade_n = v$same_grade_n, below_n = v$below_n,
                above_n = v$above_n, below_events = v$below_events, above_events = v$above_events, below_risk = v$below_risk,
                above_risk = v$above_risk, risk_difference = v$risk_difference, supported_folds = v$supported_folds,
                intended_folds = v$intended_folds, status = v$status)
        }
        stopifnot(nrow(x) == 1L)
        rows[[length(rows) + 1L]] <- x
    }
    d <- lt_bind(rows)
    d$rd_naive_minus_corrected_pp <- NA_real_
    for (s in unique(d$scope)) for (g in 1:cfg$C) {
        i <- which(d$scope == s & d$grade == g)
        k <- i[d$method[i] == "Corrected"]
        nn <- i[d$method[i] == "Naive"]
        d$rd_naive_minus_corrected_pp[k] <- 100 * (d$risk_difference[nn] - d$risk_difference[k])
    }
    d$status_code <- ifelse(d$status == "reportable", "R", ifelse(d$status == "descriptive_full_cohort",
        "D", ifelse(d$status %in% c("no_H", "no_common_training_H_support"), "H", ifelse(grepl("events",
            d$status), "E", "P"))))
    d
}

misclassification_matrix_audit <- function (cfg)
{
    bind_fill(lapply(cfg$pi_grid, function(pi) {
        M <- misclass_matrix(cfg$C, pi, cfg$rho)
        sv <- svd(M, nu = 0, nv = 0)$d
        data.frame(C = cfg$C, rho = cfg$rho, pi = pi, row_sum_error = max(abs(rowSums(M) - 1)), minimum_singular_value = min(sv),
            condition_number_2 = max(sv)/min(sv), full_rank = min(sv) > 1e-10, elementwise_diagonal_dominance = all(diag(M) >
                apply(M - diag(diag(M)), 1, max)), interpretation = "full_rank_checked_separately_from_elementwise_dominance")
    }))
}

comparison_transition_counts <- function (labels, cfg)
{
    out <- list()
    a <- labels[abs(labels$pi) < 1e-09, ]
    for (pi in cfg$pi_grid[cfg$pi_grid > 0]) {
        b <- labels[abs(labels$pi - pi) < 1e-09, ]
        b <- b[match(a$id, b$id), ]
        stopifnot(nrow(a) == nrow(b), identical(a$id, b$id))
        for (kind in c("grade", "warning")) {
            encode <- function(v) ifelse(is.na(v), "Unknown", as.character(v))
            levels <- c(if (kind == "grade") as.character(seq_len(cfg$C)) else c("0", "1"), "Unknown")
            z <- as.data.frame(table(naive = factor(encode(a[[kind]]), levels = levels), corrected = factor(encode(b[[kind]]),
                levels = levels)))
            names(z)[3L] <- "n"
            z$corrected_pi <- pi
            z$kind <- kind
            z$n_total <- nrow(a)
            stopifnot(sum(z$n) == nrow(a))
            out[[length(out) + 1L]] <- z
        }
    }
    bind_fill(out)
}

frozen_training_thresholds <- function (validation, cfg)
{
    rows <- list()
    for (fold in names(validation$training_models)) {
        for (key in names(validation$training_models[[fold]])) {
            rule <- validation$training_models[[fold]][[key]]
            for (g in seq_len(cfg$C)) rows[[length(rows) + 1L]] <- data.frame(fold = as.integer(fold),
                pi = rule$pi, grade = g, t = if (g < cfg$C)
                  rule$grading$t[g]
                else NA_real_, t_status = rule$grading$status, H = if (!is.null(rule$scan))
                  rule$scan$H[g]
                else NA_real_, H_status = if (!is.null(rule$scan))
                  rule$scan$status[g]
                else "grading_failed")
        }
    }
    bind_fill(rows)
}

lt_bind <- function (xs)
{
    xs <- Filter(function(x) !is.null(x) && nrow(x) > 0L, xs)
    if (!length(xs))
        return(data.frame())
    nm <- unique(unlist(lapply(xs, names)))
    do.call(rbind, lapply(xs, function(x) {
        for (k in setdiff(nm, names(x))) x[[k]] <- NA
        x[nm]
    }))
}
