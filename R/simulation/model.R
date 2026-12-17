default_config <- function (mode = c("full", "smoke"))
{
    mode <- match.arg(mode)
    list(version = "8.1", mode = mode, N = 312L, repetitions = if (mode == "smoke") 1L else 100L, sampling_design = "early_enriched",
        marker_phi = 0, enrollment_weights = list(`3` = c(0.5, 0.3, 0.2), `4` = c(0.4, 0.25, 0.2, 0.15)),
        horizon = 12, visit_step = 0.5, target_visits_per_patient = 3000/312, event_target = 0.72, theta = 2.5,
        beta = 0.5, pi_grid = c(0, 0.2, 0.45), H_reference_pi = 0.2, H_search = "all_observed_score_partitions",
        profile_tie_tolerance = 1e-08, stream_candidate_files = TRUE, cost_ratio = 1, alpha_test = 0.05,
        mu = c(log(1.5), log(1.2), log(1.5), 0, 0), loading = c(0.45, 0.3, 0.6, -0.2, -0.28), sigma = c(0.35,
            0.4, 0.45, 0.1, 0.13), integration_step = 0.02, normal_nodes = 801L, anchor_n = 30000L, grading_gamma = 3,
        fit_starts = 3L, optim_maxit = 600L, cox_iter_max = 60L, reference_cohorts = if (mode == "smoke") 16L else 320L,
        reference_density_n = 8192L, reference_bw_adjust = 0.8, edge_fraction = 0.1, min_group_events = 10L,
        min_group_patients = 20L, min_person_time_fraction = 0.1, seed = 20261101L, save_scan_curves = TRUE)
}

scenario_table <- function (mode = c("full", "smoke"))
{
    mode <- match.arg(mode)
    sc <- data.frame(scenario = c(sprintf("A_asym_pi%02d", seq(0, 25, 5)), "B_symmetric", "B_upward",
        "C4_balanced", "D_decelerate", "D_accelerate05", "D_accelerate10"), group = c(rep("A", 6), "B",
        "B", "C", rep("D", 3)), C = c(rep(3L, 8), 4L, rep(3L, 3)), pi_true = c(seq(0, 0.25, 0.05), 0.25,
        0.25, 0.2, 0.2, 0.2, 0.2), rho = c(rep(0.2, 6), 0.5, 0.8, 0.2, 0.2, 0.2, 0.2), omega1 = c(rep(0,
        9), -0.1, 0.05, 0.1), margin = rep("balanced", 12), label_model = rep("exact_adjacent", 12),
        N = rep(312L, 12), stringsAsFactors = FALSE)
    sc <- rbind(sc, data.frame(scenario = c("E_n156_pi20", "E_n624_pi20"), group = "E", C = 3L, pi_true = 0.2,
        rho = 0.2, omega1 = 0, margin = "balanced", label_model = "exact_adjacent", N = c(156L, 624L),
        stringsAsFactors = FALSE))
    if (mode == "smoke")
        sc <- sc[sc$scenario %in% c("A_asym_pi00", "A_asym_pi25", "B_symmetric", "C4_balanced", "D_decelerate",
            "D_accelerate05", "D_accelerate10", "E_n156_pi20"), ]
    rownames(sc) <- NULL
    sc
}

generate_cohort <- function (C, omega1, design, cfg, N = cfg$N, anchor = NULL, margin = "balanced", label_model = "exact_adjacent")
{
    alpha <- rnorm(N)
    enrollment <- NULL
    sampling <- if (is.null(cfg$sampling_design))
        "natural"
    else cfg$sampling_design
    phi <- if (is.null(cfg$marker_phi))
        0
    else cfg$marker_phi
    stopifnot(sampling %in% c("natural", "score_balanced", "early_enriched"), phi >= 0, phi < 1)
    if (sampling != "natural") {
        saved_rng <- .Random.seed
        enrollment_seed <- as.integer((sum(as.double(saved_rng[-1L]) * seq_along(saved_rng[-1L]))%%1e+09) +
            101)
        set.seed(enrollment_seed)
        enrollment <- recruit_baseline(C, N, anchor, margin, cfg)
        assign(".Random.seed", saved_rng, envir = .GlobalEnv)
        alpha <- enrollment$alpha
    }
    event_u <- rexp(N)
    ah <- individual_cumulative_hazard(alpha, design$time, omega1, cfg)
    event_time <- vapply(seq_len(N), function(i) {
        target <- event_u[i]/design$nu
        if (target > tail(ah$A[, i], 1))
            Inf
        else approx(ah$A[, i], design$time, xout = target, rule = 2)$y
    }, numeric(1))
    drop_time <- rweibull(N, 2, design$drop_scale)
    end <- pmin(event_time, drop_time, cfg$horizon)
    event <- as.integer(event_time <= pmin(drop_time, cfg$horizon))
    W <- matrix(rnorm(N * 2L), ncol = 2L)
    planned <- seq(0, cfg$horizon - cfg$visit_step/2, by = cfg$visit_step)
    J <- length(planned)
    id <- rep(seq_len(N), each = J)
    time <- rep(planned, N)
    psi <- severity(alpha[id], time, omega1, cfg$horizon)
    errors <- matrix(rnorm(length(id) * 5L), ncol = 5L)
    bi <- seq(1L, length(id), by = J)
    if (!is.null(enrollment))
        errors[bi, ] <- enrollment$eps0
    if (phi > 0)
        for (j in 2:J) {
            ix <- bi + j - 1L
            errors[ix, ] <- phi * errors[ix - 1L, ] + sqrt(1 - phi^2) * errors[ix, ]
        }
    logX <- sweep(outer(psi, cfg$loading), 2, cfg$mu, "+") + sweep(errors, 2, cfg$sigma, "*")
    raw <- ukpbc_score(exp(logX))
    uz <- runif(length(id))
    uy <- runif(length(id))
    if (!is.null(enrollment))
        stopifnot(max(abs(raw[bi] - enrollment$raw)) < 1e-10)
    keep <- time < end[id]
    id <- id[keep]
    time <- time[keep]
    psi <- psi[keep]
    raw <- raw[keep]
    center <- mean(raw[time == 0])
    scale <- sd(raw[time == 0])
    S <- (raw - center)/scale
    tstar <- gamma_star <- NULL
    probability_identity_error <- NA_real_
    if (label_model == "exact_adjacent") {
        spec <- anchor$specs[[paste(C, margin, sep = "_")]]
        U <- (raw - anchor$center)/anchor$scale
        P <- latent_probabilities(U, spec$t_anchor, spec$gamma_anchor, cfg$cost_ratio)
        Z <- 1L + rowSums(uz[keep] > t(apply(P, 1, cumsum))[, seq_len(C - 1L), drop = FALSE])
        tstar <- (spec$t_raw - center)/scale
        gamma_star <- spec$gamma_anchor * scale/anchor$scale
        probability_identity_error <- max(abs(P - latent_probabilities(S, tstar, gamma_star, cfg$cost_ratio)))
        stopifnot(probability_identity_error < 1e-10)
    }
    else Z <- findInterval(psi, qnorm(F_values(C, margin))) + 1L
    list(subjects = data.frame(id = seq_len(N), alpha = alpha, end = end, event = event, event_time = event_time,
        drop_time = drop_time, W1 = W[, 1], W2 = W[, 2]), visits = data.frame(id = id, time = time, psi = psi,
        S_raw = raw, S = S, Z = as.integer(Z), Umis = uy[keep]), center = center, scale = scale, tstar = tstar,
        gamma_star = gamma_star, sampling_design = sampling, marker_phi = phi, enrollment = enrollment,
        probability_identity_error = probability_identity_error)
}

add_misclassification <- function (visits, C, pi, rho)
{
    M <- misclass_matrix(C, pi, rho)
    U <- if ("Umis" %in% names(visits))
        visits$Umis
    else runif(nrow(visits))
    visits$Y <- vapply(seq_len(nrow(visits)), function(j) which(U[j] <= cumsum(M[visits$Z[j], ]))[1L],
        integer(1))
    visits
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

simulate_progression_times <- function (oracle, subjects, E, Hstar, rates, HR)
{
    N <- nrow(subjects)
    times <- matrix(Inf, N, length(Hstar))
    counts <- matrix(0L, N, length(Hstar))
    for (c in seq_along(Hstar)) {
        rr <- oracle[oracle$grade == c, ]
        for (v in split(rr, rr$id)) {
            i <- v$id[1L]
            haz <- rates[c] * exp(log(HR) * (v$S >= Hstar[c]))
            A <- cumsum(haz * (v$stop - v$start))
            j <- which(A >= E[i, c])[1L]
            counts[i, c] <- sum(diff(as.integer(v$S >= Hstar[c])) == 1L)
            if (is.finite(j))
                times[i, c] <- v$start[j] + (E[i, c] - if (j > 1)
                  A[j - 1L]
                else 0)/haz[j]
        }
    }
    list(times = times, n_upcrossings = counts)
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

validation_intervals <- function (base, times, C)
{
    ans <- list()
    for (c in seq_len(C)) {
        rr <- base[base$grade == c, ]
        if (!nrow(rr))
            next
        if (c < C) {
            ev <- times[rr$id, c]
            keep <- rr$start < ev - 1e-12
            rr <- rr[keep, ]
            ev <- ev[keep]
            rr$event <- as.integer(is.finite(ev) & ev <= rr$stop + 1e-12)
            rr$stop <- pmin(rr$stop, ev)
            rr <- rr[rr$stop > rr$start, ]
        }
        ans[[c]] <- rr
    }
    bind_fill(ans)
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

prepare_anchor <- function (cfg)
{
    set.seed(cfg$seed + 1000000L)
    a <- rnorm(cfg$anchor_n)
    X <- exp(sweep(outer(a, cfg$loading), 2, cfg$mu, "+") + sweep(matrix(rnorm(cfg$anchor_n * 5L), ncol = 5L),
        2, cfg$sigma, "*"))
    raw <- ukpbc_score(X)
    center <- mean(raw)
    scale <- sd(raw)
    U <- (raw - center)/scale
    specs <- list()
    for (key in c("3_balanced", "4_balanced", "4_rare")) {
        C <- as.integer(substr(key, 1, 1))
        margin <- sub("^[34]_", "", key)
        F <- F_values(C, margin)
        m <- C - 1L
        gamma <- rep(cfg$grading_gamma, m)
        init <- as.numeric(quantile(U, F, names = FALSE))
        objective <- function(p) {
            tt <- decode_parameters(c(p, log(gamma)), C)$t
            cumulative <- cumsum(colMeans(latent_probabilities(U, tt, gamma, cfg$cost_ratio)))[seq_len(m)]
            sum((cumulative - F)^2)
        }
        start <- encode_parameters(init, gamma)[seq_len(m)]
        fit <- optim(start, objective, method = "BFGS", control = list(maxit = 300, reltol = 1e-12))
        stopifnot(fit$convergence == 0, fit$value < 1e-08)
        tt <- decode_parameters(c(fit$par, log(gamma)), C)$t
        specs[[key]] <- list(C = C, margin = margin, t_anchor = tt, gamma_anchor = gamma, t_raw = center +
            scale * tt, target_F = F)
    }
    list(center = center, scale = scale, specs = specs)
}

calibrate_design <- function (omega1, cfg, N = cfg$N)
{
    target_visits <- round(cfg$target_visits_per_patient * N)
    time <- seq(0, cfg$horizon, length.out = ceiling(cfg$horizon/cfg$integration_step) + 1L)
    nodes <- qnorm((seq_len(cfg$normal_nodes) - 0.5)/cfg$normal_nodes)
    ah <- individual_cumulative_hazard(nodes, time, omega1, cfg)
    vt <- seq(0, cfg$horizon - cfg$visit_step/2, by = cfg$visit_step)
    vi <- vapply(vt, function(t) which.min(abs(time - t)), integer(1))
    Av <- ah$A[vi, , drop = FALSE]
    potential <- function(z) mean(1 - exp(-exp(z) * tail(ah$A, 1)))
    z0 <- uniroot(function(z) potential(z) - cfg$event_target, c(-25, 5))$root
    maxvis <- function(z) N * sum(rowMeans(exp(-exp(z) * Av)))
    stopifnot(target_visits > N, target_visits < maxvis(z0))
    at_nu <- function(z) {
        nu <- exp(z)
        Sv <- rowMeans(exp(-nu * Av))
        nv <- function(scale) N * sum(Sv * exp(-(vt/scale)^2))
        scale <- exp(uniroot(function(a) nv(exp(a)) - target_visits, c(log(0.001), log(1e+07)), tol = 1e-09)$root)
        f <- rowMeans(nu * ah$h * exp(-nu * ah$A))
        op <- tail(trap_cumulative(time, f * exp(-(time/scale)^2)), 1)
        list(nu = nu, drop_scale = scale, observed_event_probability = op, latent_event_probability = potential(z),
            expected_visits = nv(scale))
    }
    zu <- uniroot(function(z) maxvis(z) - target_visits, c(z0, z0 + 20), tol = 1e-10)$root
    z <- uniroot(function(z) at_nu(z)$observed_event_probability - cfg$event_target, c(z0, zu - 1e-06),
        tol = 1e-08)$root
    c(list(omega1 = omega1, N = N, time = time), at_nu(z))
}

recruit_baseline <- function (C, N, anchor, margin, cfg)
{
    weights <- if (cfg$sampling_design == "early_enriched")
        cfg$enrollment_weights[[as.character(C)]]
    else rep(1/C, C)
    stopifnot(length(weights) == C, all(weights > 0), abs(sum(weights) - 1) < 1e-12)
    quota <- floor(N * weights)
    left <- N - sum(quota)
    if (left) {
        ix <- head(order(N * weights - quota, decreasing = TRUE), left)
        quota[ix] <- quota[ix] + 1L
    }
    aa <- ee <- bb <- vector("list", C)
    count <- integer(C)
    drawn <- 0L
    for (batch in seq_len(100L)) {
        n <- max(2000L, 2L * (N - sum(count)))
        a <- rnorm(n)
        e <- matrix(rnorm(n * 5L), ncol = 5L)
        X <- exp(sweep(outer(a, cfg$loading), 2, cfg$mu, "+") + sweep(e, 2, cfg$sigma, "*"))
        raw <- ukpbc_score(X)
        g <- findInterval(raw, anchor$specs[[paste(C, margin, sep = "_")]]$t_raw) + 1L
        drawn <- drawn + n
        for (c in seq_len(C)) {
            need <- quota[c] - count[c]
            take <- head(which(g == c), need)
            if (length(take)) {
                aa[[c]] <- c(aa[[c]], a[take])
                ee[[c]] <- rbind(ee[[c]], e[take, , drop = FALSE])
                bb[[c]] <- c(bb[[c]], raw[take])
                count[c] <- count[c] + length(take)
            }
        }
        if (all(count == quota))
            break
    }
    if (!all(count == quota))
        stop("Enrollment quotas unattained; no outcome-dependent resampling is allowed.")
    ix <- sample.int(N)
    list(alpha = unlist(aa)[ix], eps0 = do.call(rbind, ee)[ix, , drop = FALSE], raw = unlist(bb)[ix],
        stratum = rep(seq_len(C), quota)[ix], candidates = drawn, quota = quota)
}

individual_cumulative_hazard <- function (alpha, time, omega1, cfg)
{
    psi <- outer(exp(omega1 * time), alpha) + severity_shift(time, omega1, cfg$horizon)
    h <- cfg$theta * time^(cfg$theta - 1) * exp(cfg$beta * psi)
    increments <- (h[-1, , drop = FALSE] + h[-nrow(h), , drop = FALSE]) * diff(time)/2
    A <- rbind(0, apply(increments, 2, cumsum))
    list(A = A, h = h)
}

severity <- function (alpha, time, omega1, horizon = 12)
{
    alpha * exp(omega1 * time) + severity_shift(time, omega1, horizon)
}

ukpbc_score <- function (X)
{
    stopifnot(is.matrix(X), ncol(X) == 5L, all(X > 0))
    0.0287854 * (X[, 1] - 1.722136) - 0.0422873 * ((X[, 2]/10)^(-1) - 8.675729) + 1.4199 * (log(X[, 3]/10) +
        2.709608) - 1.960303 * (X[, 4] - 1.17673) - 0.4161954 * (X[, 5] - 1.873565)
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

F_values <- function (C, margin = "balanced")
{
    if (C == 3L)
        return(c(0.27, 0.64))
    if (C == 4L && margin == "rare")
        return(c(0.05, 0.27, 0.64))
    if (C == 4L)
        return(c(0.2, 0.45, 0.72))
    stop("C must be 3 or 4")
}

misclass_matrix <- function (C, pi, rho)
{
    stopifnot(C >= 2, pi >= 0, pi < 0.5, rho >= 0, rho <= 1)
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

trap_cumulative <- function (x, y)
{
    c(0, cumsum(diff(x) * (head(y, -1L) + tail(y, -1L))/2))
}

severity_shift <- function (time, omega1, horizon = 12)
{
    if (abs(omega1) < 1e-10)
        return(2 * time/horizon)
    2 * expm1(omega1 * time)/expm1(omega1 * horizon)
}
