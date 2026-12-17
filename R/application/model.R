ukpbc_score <- function (X)
{
    stopifnot(is.matrix(X), ncol(X) == 5L, all(X > 0))
    0.0287854 * (X[, 1] - 1.722136) - 0.0422873 * ((X[, 2]/10)^(-1) - 8.675729) + 1.4199 * (log(X[, 3]/10) +
        2.709608) - 1.960303 * (X[, 4] - 1.17673) - 0.4161954 * (X[, 5] - 1.873565)
}

fit_grading_thresholds <- function (S, Y, C, pi, rho, cfg, warm = NULL)
{
    m <- C - 1L
    fail <- function(status) list(t = rep(NA_real_, m), gamma = rep(NA_real_, m), par = NULL, nll = NA_real_,
        status = status, convergence = NA_integer_, max_gradient = NA_real_)
    if (length(unique(Y)) < C)
        return(fail("missing_observed_class"))
    M <- misclass_matrix(C, pi, rho)
    cum_prop <- cumsum(tabulate(Y, nbins = C))/length(Y)
    t0 <- as.numeric(quantile(S, probs = cum_prop[seq_len(m)], names = FALSE))
    for (j in 2:m) t0[j] <- max(t0[j], t0[j - 1L] + 0.1)
    starts <- lapply(seq_len(cfg$fit_starts), function(j) {
        encode_parameters(t0, rep(c(0.8, 2, 5)[1L + (j - 1L)%%3L], m))
    })
    if (!is.null(warm))
        starts <- c(list(warm), starts)
    span <- diff(range(S)) + 8
    lower <- c(min(S) - 4, rep(log(1e-04), m - 1L), rep(log(0.005), m))
    upper <- c(max(S) + 4, rep(log(span), m - 1L), rep(log(100), m))
    ev <- likelihood_evaluator(S, Y, C, M, cfg$cost_ratio)
    fits <- lapply(starts, function(start) tryCatch(optim(pmin(pmax(start, lower + 1e-06), upper - 1e-06),
        ev, gr = function(p) ev(p, TRUE), method = "L-BFGS-B", lower = lower, upper = upper, control = list(maxit = cfg$optim_maxit,
            factr = 1e+07, pgtol = 1e-06)), error = function(e) NULL))
    fits <- Filter(function(f) !is.null(f) && is.finite(f$value), fits)
    if (!length(fits))
        return(fail("optimizer_error"))
    good <- Filter(function(f) f$convergence == 0L, fits)
    if (!length(good))
        return(fail("not_converged"))
    best <- good[[which.min(vapply(good, function(f) f$value, numeric(1)))]]
    if (any(best$par - lower < 1e-05 | upper - best$par < 1e-05)) {
        return(fail("numerical_boundary"))
    }
    p <- decode_parameters(best$par, C)
    list(t = p$t, gamma = p$gamma, par = best$par, nll = best$value, status = "ok", convergence = best$convergence,
        max_gradient = max(abs(ev(best$par, TRUE))))
}

build_risk_intervals <- function (dat, thresholds, C)
{
    stopifnot(length(thresholds) == C - 1L, all(is.finite(thresholds)), all(diff(thresholds) > 0))
    by_id <- split(dat$visits, dat$visits$id)
    ans <- lapply(by_id, function(v) {
        i <- v$id[1L]
        sub <- dat$subjects[i, ]
        n <- nrow(v)
        Sbar <- cummax(v$S)
        grade <- findInterval(Sbar, thresholds) + 1L
        next_grade <- c(tail(grade, -1L), NA_integer_)
        endpoint <- integer(n)
        if (n > 1L)
            endpoint[seq_len(n - 1L)] <- as.integer(head(grade, -1L) < C & tail(grade, -1L) > head(grade,
                -1L))
        if (grade[n] == C)
            endpoint[n] <- sub$event
        data.frame(id = i, start = v$time, stop = c(tail(v$time, -1L), sub$end), S = v$S, Sbar = Sbar,
            grade = grade, event = endpoint, next_grade = next_grade, W1 = sub$W1, W2 = sub$W2)
    })
    out <- do.call(rbind, ans)
    rownames(out) <- NULL
    lower <- c(-Inf, thresholds)[out$grade]
    upper <- c(thresholds, Inf)[out$grade]
    stopifnot(all(out$stop > out$start), all(out$S <= out$Sbar + 1e-10), all(out$Sbar >= lower), all(out$Sbar <
        upper))
    out
}

scan_warning_thresholds <- function (risk, thresholds, C, cfg)
{
    bounds <- c(-Inf, thresholds, Inf)
    H <- rep(NA_real_, C)
    status <- character(C)
    curves <- diagnostics <- vector("list", C)
    for (c in seq_len(C)) {
        rc <- risk[risk$grade == c, ]
        cuts <- candidate_cutpoints(rc$S, bounds[c], bounds[c + 1L])
        s <- if (nrow(cuts))
            do.call(rbind, lapply(cuts$H, function(h) cox_at_H(rc, h, cfg)))
        else NULL
        if (!is.null(s)) {
            s <- cbind(s, cuts[, setdiff(names(cuts), "H"), drop = FALSE])
            s$profile_maximizer <- FALSE
            s$selected_representative <- FALSE
        }
        valid <- if (!is.null(s))
            s$status == "ok"
        else logical()
        significant <- if (!is.null(s))
            valid & is.finite(s$p) & s$delta > 0 & s$p < cfg$alpha_test
        else logical()
        first_sig <- if (any(significant))
            min(s$H[significant])
        else NA_real_
        hdelta <- first_valid <- NA_real_
        selected_delta <- selected_p <- ev0 <- ev1 <- NA_real_
        left <- right <- NA_real_
        right_closed <- NA
        imax <- integer()
        selected <- NA_integer_
        if (any(valid)) {
            vv <- which(valid)
            first_valid <- min(s$H[vv])
            positive <- vv[s$delta[vv] > 0]
            if (length(positive)) {
                best <- max(s$loglik[positive])
                imax <- positive[s$loglik[positive] >= best - cfg$profile_tie_tolerance]
                selected <- imax[which.min(abs(s$H[imax] - median(s$H[imax])))]
                chosen <- s[selected, ]
                H[c] <- chosen$H
                s$profile_maximizer[imax] <- TRUE
                s$selected_representative[selected] <- TRUE
                selected_delta <- chosen$delta
                selected_p <- chosen$p
                ev0 <- chosen$events_D0
                ev1 <- chosen$events_D1
                left <- chosen$H_left
                right <- chosen$H_right
                right_closed <- chosen$H_right_closed
            }
            if (max(s$delta[vv]) > 0)
                hdelta <- s$H[vv[which.max(s$delta[vv])]]
        }
        rank <- if (is.finite(H[c]))
            match(selected, which(valid))
        else NA_integer_
        position <- if (is.finite(H[c]) && sum(valid) > 1)
            (rank - 1)/(sum(valid) - 1)
        else NA_real_
        lower_edge <- if (is.finite(position))
            as.integer(position <= cfg$edge_fraction)
        else NA_integer_
        upper_edge <- if (is.finite(position))
            as.integer(position >= 1 - cfg$edge_fraction)
        else NA_integer_
        status[c] <- if (!any(valid))
            "no_supported_fit"
        else if (!is.finite(H[c]))
            "no_positive_effect"
        else if (sum(valid) < 3L)
            "too_few_supported_partitions"
        else if (length(imax) > 1L)
            "profile_multiple_maximizing_cells"
        else if (lower_edge == 1L || upper_edge == 1L)
            "profile_at_supported_edge"
        else "profile_candidate"
        diagnostics[[c]] <- data.frame(grade = c, risk_patients = length(unique(rc$id)), risk_intervals = nrow(rc),
            risk_events = sum(rc$event), candidate_partitions = nrow(cuts), valid_points = sum(valid),
            significant_points = sum(significant), significant_fraction = if (any(valid))
                sum(significant)/sum(valid)
            else NA_real_, first_candidate_H = if (nrow(cuts))
                min(cuts$H)
            else NA_real_, first_valid_H = first_valid, H = H[c], H_cell_lower = left, H_cell_upper = right,
            H_cell_left_closed = FALSE, H_cell_right_closed = right_closed, H_maximizer_cells = length(imax),
            H_first_significant = first_sig, H_argmax_loglik = H[c], H_argmax_delta = hdelta, H_is_first_valid = if (is.finite(H[c]))
                as.integer(rank == 1L)
            else NA_integer_, H_valid_rank = rank, H_valid_position = position, H_near_lower_edge = lower_edge,
            H_near_upper_edge = upper_edge, selected_delta = selected_delta, selected_p_pointwise = selected_p,
            selected_events_D0 = ev0, selected_events_D1 = ev1, H_status = status[c], search = "all_distinct_observed_score_partitions",
            stringsAsFactors = FALSE)
        if (!is.null(s))
            s$grade <- c
        curves[[c]] <- s
    }
    list(H = H, status = status, curves = bind_fill(curves), diagnostics = bind_fill(diagnostics))
}

bind_fill <- function (rows)
{
    rows <- Filter(function(x) !is.null(x) && nrow(x) > 0L, rows)
    if (!length(rows))
        return(data.frame())
    nms <- unique(unlist(lapply(rows, names)))
    rows <- lapply(rows, function(x) {
        for (nm in setdiff(nms, names(x))) x[[nm]] <- NA
        x[nms]
    })
    do.call(rbind, rows)
}

range_summary <- function (x)
{
    ok <- is.finite(x)
    k <- sum(ok)
    available <- if (k)
        range(x[ok])
    else c(NA_real_, NA_real_)
    complete <- all(ok)
    c(lower = if (complete) available[1L] else NA_real_, upper = if (complete) available[2L] else NA_real_,
        width = if (complete) diff(available) else NA_real_, available_lower = available[1L], available_upper = available[2L],
        available_width = if (k) diff(available) else NA_real_, n_available = k, n_total = length(x),
        complete = as.integer(complete))
}

misclass_matrix <- function (C, pi, rho)
{
    stopifnot(C >= 2, pi >= 0, pi < 2/3, rho >= 0, rho <= 1)
    u <- rho * pi
    d <- (1 - rho) * pi
    M <- matrix(0, C, C)
    for (j in seq_len(C)) {
        if (j > 1L)
            M[j, j - 1L] <- d
        if (j < C)
            M[j, j + 1L] <- u
        M[j, j] <- 1 - sum(M[j, ])
    }
    stopifnot(max(abs(rowSums(M) - 1)) < 1e-12, all(diag(M) > apply(M - diag(diag(M)), 1, max)))
    M
}

write_csv <- function (x, file)
{
    if (is.null(x) || !ncol(x))
        return(invisible(NULL))
    write.csv(x, file, row.names = FALSE, na = "NA", fileEncoding = "UTF-8")
}

encode_parameters <- function (t, gamma)
{
    c(t[1L], if (length(t) > 1L) log(diff(t)), log(gamma))
}

likelihood_evaluator <- function (S, Y, C, M, cost_ratio)
{
    cache <- new.env(parent = emptyenv())
    function(par, gradient = FALSE) {
        if (is.null(cache$par) || !identical(par, cache$par)) {
            p <- decode_parameters(par, C)
            P <- latent_probabilities(S, p$t, p$gamma, cost_ratio)
            m_y <- t(M[, Y, drop = FALSE])
            weighted <- P * m_y
            q <- pmax(rowSums(weighted), .Machine$double.xmin)
            posterior <- weighted/q
            d_logw <- P - posterior
            m <- C - 1L
            d_eta <- matrix(0, length(S), m)
            for (j in seq_len(m)) d_eta[, j] <- rowSums(d_logw[, (j + 1L):C, drop = FALSE])
            grad_t <- -p$gamma * colSums(d_eta)
            grad_gamma <- colSums(d_eta * sweep(matrix(S, length(S), m), 2, p$t, "-"))
            g <- numeric(2L * m)
            g[1L] <- sum(grad_t)
            if (m > 1L)
                for (j in 2:m) g[j] <- exp(par[j]) * sum(grad_t[j:m])
            g[m + seq_len(m)] <- p$gamma * grad_gamma
            cache$par <- par
            cache$value <- -sum(log(q))
            cache$gradient <- g
        }
        if (gradient)
            cache$gradient
        else cache$value
    }
}

decode_parameters <- function (par, C)
{
    m <- C - 1L
    t <- par[1L]
    if (m > 1L)
        t <- c(t, t + cumsum(exp(par[2:m])))
    list(t = t, gamma = exp(par[m + seq_len(m)]))
}

candidate_cutpoints <- function (S, lower, upper)
{
    x <- sort(unique(S[is.finite(S)]))
    empty <- data.frame(H = numeric(), H_left = numeric(), H_right = numeric(), H_left_closed = logical(),
        H_right_closed = logical(), score_partition_index = integer())
    if (length(x) < 2L || lower >= upper)
        return(empty)
    a <- head(x, -1L)
    b <- tail(x, -1L)
    L <- pmax(a, lower)
    R <- pmin(b, upper)
    keep <- L < R
    if (!any(keep))
        return(empty)
    L <- L[keep]
    R <- R[keep]
    closed <- b[keep] < upper
    h <- L + (R - L)/2
    fallback <- h <= L | h > R | (!closed & h >= R)
    h[fallback & closed] <- R[fallback & closed]
    stopifnot(all(h > L), all(h < R | (closed & h <= R)))
    data.frame(H = h, H_left = L, H_right = R, H_left_closed = FALSE, H_right_closed = closed, score_partition_index = which(keep))
}

cox_at_H <- function (risk, H, cfg)
{
    D <- as.integer(risk$S >= H)
    dt <- risk$stop - risk$start
    pt0 <- sum(dt[D == 0])
    pt1 <- sum(dt[D == 1])
    pt <- pt0 + pt1
    out <- data.frame(H = H, delta = NA_real_, HR = NA_real_, se = NA_real_, se_model = NA_real_, p = NA_real_,
        loglik = NA_real_, n_intervals = nrow(risk), n_patients = length(unique(risk$id)), n_events = sum(risk$event),
        patients_D0 = length(unique(risk$id[D == 0])), patients_D1 = length(unique(risk$id[D == 1])),
        events_D0 = sum(risk$event[D == 0]), events_D1 = sum(risk$event[D == 1]), person_time_D0 = pt0,
        person_time_D1 = pt1, min_person_time_fraction = if (pt > 0)
            min(pt0, pt1)/pt
        else 0, status = "not_fitted", warning = "", stringsAsFactors = FALSE)
    if (length(unique(D)) < 2L) {
        out$status <- "constant_D"
        return(out)
    }
    if (min(out$events_D0, out$events_D1) < cfg$min_group_events) {
        out$status <- "insufficient_group_events"
        return(out)
    }
    if (min(out$patients_D0, out$patients_D1) < cfg$min_group_patients) {
        out$status <- "insufficient_group_patients"
        return(out)
    }
    if (out$min_person_time_fraction < cfg$min_person_time_fraction) {
        out$status <- "insufficient_person_time_support"
        return(out)
    }
    risk$D <- D
    ww <- character()
    fit <- tryCatch(withCallingHandlers(survival::coxph(survival::Surv(start, stop, event) ~ D + W1 +
        W2, data = risk, cluster = id, robust = TRUE, ties = "efron", singular.ok = FALSE, x = FALSE,
        y = FALSE, control = survival::coxph.control(iter.max = cfg$cox_iter_max)), warning = function(w) {
        ww <<- c(ww, conditionMessage(w))
        invokeRestart("muffleWarning")
    }), error = function(e) e)
    if (inherits(fit, "error")) {
        out$status <- "cox_error"
        out$warning <- conditionMessage(fit)
        return(out)
    }
    if (length(ww)) {
        out$status <- "cox_warning"
        out$warning <- paste(unique(ww), collapse = " | ")
        return(out)
    }
    b <- unname(coef(fit)["D"])
    se <- unname(sqrt(diag(vcov(fit)))["D"])
    sem <- sqrt(diag(if (!is.null(fit$naive.var)) fit$naive.var else fit$var))[1L]
    if (!is.finite(b) || !is.finite(se) || se <= 0 || !is.finite(sem) || sem <= 0) {
        out$status <- "invalid_coefficient"
        return(out)
    }
    out$delta <- b
    out$HR <- exp(b)
    out$se <- se
    out$se_model <- sem
    out$p <- 2 * pnorm(-abs(b/se))
    out$loglik <- tail(fit$loglik, 1)
    out$status <- "ok"
    out
}

latent_probabilities <- function (S, t, gamma, cost_ratio = 1)
{
    eta <- sweep(outer(S, gamma), 2, gamma * t, "-") + log(cost_ratio)
    logw <- matrix(0, length(S), length(t) + 1L)
    for (j in seq_along(t)) logw[, j + 1L] <- logw[, j] + eta[, j]
    logw <- logw - apply(logw, 1, max)
    w <- exp(logw)
    w/rowSums(w)
}
