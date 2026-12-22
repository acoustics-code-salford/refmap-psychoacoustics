require(DEoptim)   # DEoptim::DEoptim(): differential evolution (global stage of the fit)
require(future.apply)

# =============================================================================
# nl_mean_model.R  (v6.3)
#
# Non-linear mean models for a bounded response, fitted by (optionally
# weighted, optionally penalised) least squares: a global search by
# differential evolution (DEoptim), polished by bounded local optimisation
# (nlminb), repeated over several seeds. The predictor is supplied by the user:
#
#   E[y] = lower + (upper - lower) * G(z)
#   z    = z_intercept + z_slope * h(A) + sum_j c_j * L_j
#   A    = the user's predictor: a one-sided formula (an R expression in data
#          columns and named parameters), a function(p, d), or a
#          build_predictor() / pa_predictor() result
#
#   h      "log" (default; A must stay > 0) or "identity";
#   L_j    optional extra linear terms in z (columns of a model matrix from a
#          one-sided formula, e.g. ~ I(log10(Events)) + Group);
#   G      a sigmoid on (0, 1):
#            logistic   G(z) = 1 / (1 + exp(-z))
#            gompertz   G(z) = exp(-exp(-z))
#            richards   G(z) = (1 + nu * exp(-z))^(-1/nu), nu > 0 estimated
#                       (nu = 1: logistic; nu -> 0: Gompertz)
#   lower, upper  the response's asymptotes (fixed, settable).
#
# build_predictor() assembles A = N * (1 + sqrt(sum of component terms)) from
# term templates (power, constant, mixed_power, threshold_log) applied to
# named columns; pa_predictor() is its shortcut for power/constant terms on a
# list of metrics. Both are conveniences only: any predictor can be given.
#
# -----------------------------------------------------------------------------
# USAGE
#   fit_nl_mean(data, response, predictor, params = NULL, vars = NULL,
#               theory = NULL, linear = NULL, h = c("log", "identity"),
#               sigmoid = c("logistic", "gompertz", "richards"),
#               asymptotes = c(0, 1), weights = NULL, fixed = character(0),
#               penalty = 0, penalty_scale = "relative", lower = NULL,
#               upper = NULL, start = NULL, global = TRUE, n_seeds = 3L, parallel = FALSE,
#               seed = 1L, de_control = list(),
#               default_bounds = list(z_intercept = c(-20, 20),
#                                     z_slope = c(-20, 20), c = c(-20, 20)),
#               nu_bounds = c(0.05, 10), refit_global = FALSE, verbose = TRUE)
#   build_predictor(N, components)
#   pa_predictor(N, metrics, weight = c("loudness_power", "constant"))
#   se_weights(se, tau = 0, floor_frac = 0.1)
#   nl_tau(object, se, floor_frac = 0.1)
#   nl_profile(object, param, values, global = FALSE, weights = NULL, parallel = FALSE)
#   nl_mean_refit(object, data, global = object$spec$refit_global, weights = NULL)
#   predict(object, newdata = NULL, params = NULL, average_over = NULL,
#           type = c("response", "z", "A"))
#
# ARGUMENTS (fit_nl_mean)
#   data       Data frame (e.g. stimulus-level data). Rows with a missing value
#              in any column used (or a missing weight) are left out ($rows).
#   response   Name of the response column, on the scale bounded by asymptotes.
#   predictor  A build_predictor()/pa_predictor() result (its parameters,
#              theory values, starts, bounds and fixed parameters are used;
#              arguments given here add to or override them by name), or a
#              one-sided formula whose right-hand side gives A, e.g.
#                ~ N5 * (1 + sqrt((wS * pmax(Sharp - 1.75, 0))^2 + (wT * Tonal / N5^pT)^2))
#              Symbols are resolved as: parameters (params), then data
#              columns, then objects/functions in the formula's environment.
#              Or a function(p, d) returning A for data frame d and the named
#              parameter vector p (then give vars).
#   params     Character vector: the predictor's parameter names (not needed
#              for a builder result). Must not clash with data columns or the
#              sigmoid's parameter names.
#   vars       Function predictor only: the data columns it uses.
#   theory     NULL or a named numeric vector of assumed values, for any
#              parameters. Used for fixed parameters, the penalty, and as the
#              starting point of a local-only fit (global = FALSE).
#   linear     NULL or a one-sided formula of extra linear terms in z, e.g.
#              ~ I(log10(Events) - 1) + Group. Its intercept is dropped. Factor
#              contrasts are taken from the data (set them there, e.g. contr.sum
#              for a factor to be averaged over later). The columns must not be
#              collinear with the intercept (e.g. a factor with a level absent
#              from the data): the fit stops.
#   h          "log" (default) or "identity" (A enters z directly).
#   sigmoid    "logistic" (default), "gompertz" or "richards".
#   asymptotes Numeric c(lower, upper) (fixed); the response must lie within.
#   weights    NULL (unweighted), a column name, or a numeric vector with one
#              value per row of data: the fit minimises
#                sum(weights * (y - E[y])^2) (+ penalty).
#              E.g. weights = se_weights(data$SE, tau) for 1 / (SE^2 + tau^2).
#   fixed      Character vector of parameter names fixed at their theory values.
#   penalty    lambda >= 0. With lambda > 0, every estimated parameter that has
#              a theory value is pulled towards it:
#                objective = weighted SSE + lambda * sum_k ((theta_k - theory_k) / s_k)^2.
#   penalty_scale
#              s_k: "relative" (default; s_k = |theory_k|; needs theory_k != 0),
#              "absolute" (s_k = 1), or a named numeric vector of scales, one
#              per penalised parameter. With lambda = sigma^2 (the residual
#              variance), s_k acts as a prior standard deviation.
#   lower, upper
#              Named numeric vectors of bounds by parameter name, overriding
#              the defaults. Every estimated parameter needs FINITE bounds:
#              the global search samples within them. Defaults: builder bounds
#              for predictor parameters; default_bounds for z_intercept,
#              z_slope and the linear coefficients (c_*); nu_bounds for nu.
#              Predictor parameters without bounds from anywhere stop the fit
#              with a message naming them.
#   start      Named list/vector of starting values, used only with
#              global = FALSE (local fit). Defaults there: theory values, else
#              the middle of the bounds.
#   global     TRUE (default): differential evolution over the bounds, then a
#              local polish, for each of n_seeds seeds; the lowest objective is
#              kept. FALSE: local polish only, from start (fast; used by
#              refits, profiles, bootstrap and CV).
#   n_seeds, seed
#              Number of global runs, with seeds seed, seed + 1, ... (the RNG
#              state is restored afterwards).
#   parallel   TRUE: run the seeds of the global search on parallel workers
#              (future.apply::future_lapply(), with the plan you set, e.g.
#              future::plan(future::multisession, workers = 3); with no plan
#              they run one after another). Each seed sets its own RNG state
#              with your session's RNG kind, so the result is the same as
#              with parallel = FALSE. Gains only with n_seeds > 1 and fits
#              that take more than a few seconds. A predictor that uses
#              objects from your session other than data columns and
#              parameters (your own helper functions, or constants named in a
#              formula predictor) needs them on the workers: they are not sent
#              automatically, and the fit then stops with "No parameter value
#              ... gave a finite objective". Refits (nl_mean_refit(),
#              bootstrap, CV) never use it: those tools parallelise across
#              their own replicates.
#   de_control List of DEoptim.control() settings overriding the defaults
#              (itermax = 200, NP = 10 x number of parameters, trace = FALSE).
#   default_bounds
#              Bounds for z_intercept, z_slope and every linear coefficient
#              (c). Their right width depends on the scale of h(A) (e.g. with
#              h = "identity" and A in sone, z_slope is small); widen them if
#              an estimate lands at one.
#   nu_bounds  Bounds for Richards' nu (default c(0.05, 10)).
#   refit_global
#              Default for nl_mean_refit(): FALSE (local polish from the
#              current estimates).
#   verbose    Print the fitted model.
#
# PARAMETERS (names)
#   z_intercept, z_slope; c_<column> for each linear column; the predictor's
#   params; nu (richards).
#
# VALUE (class "nl_mean_model")
#   $coefficients all parameters (fixed ones included); $estimated names of
#   the estimated ones; $fitted, $residuals (y - fitted), $y, $weights on the
#   used rows ($rows, indices into $data); $stats: SSE, RMSE and R2 (all
#   UNWEIGHTED, so comparable across weighted and unweighted fits), WSSE and
#   reduced_chi2 (weighted fits), objective (WSSE + penalty), n, n_par;
#   $seed_objectives: the objective reached from each seed; $converged;
#   $at_bound; $asymptotic_se (unpenalised fits); $bounds; $spec; $data.
#
# build_predictor(N, components)
#   A = N * (1 + sqrt( sum of the components' terms )), each term a template
#   applied to named columns. Weights sit inside the square, as in the
#   literature, bounded below at 0.
#     N           name of the loudness column.
#     components  named list (names = labels, syntactic, e.g. S, M, T, I), each
#                 a list with
#       type    one of
#                 "power"          (w * X / N^pow)^2
#                 "constant"       (w * X)^2
#                 "mixed_power"    (w * ((1 - mix) * X1 + mix * X2) / N^pow)^2
#                 "threshold_log"  (w * max(X - thr, 0) * log10(N + off))^2
#       x       the column name(s): one, or two for "mixed_power" (X1, X2).
#       threshold
#               optional, TRUE/FALSE (default FALSE); "power" and "mixed_power"
#               only. TRUE replaces the metric by max(metric - thr, 0) (for
#               "mixed_power" the metric is (1 - mix) * X1 + mix * X2) and adds
#               the role thr. Give thr finite lower and upper bounds (or fix it
#               with a theory value). For a metric that is never negative,
#               thr = 0 is the term without a threshold, so lower = c(thr = 0)
#               nests the plain model; compare the two by cross-validation.
#       theory  optional, named by role (w, pow, mix, thr, off): assumed values.
#       start, lower, upper
#               optional, named by role.
#       fixed   optional roles fixed at their theory values.
#     Parameter names are <role>_<label>, e.g. w_S, thr_S, pow_T, mix_M.
#     Default bounds: w >= 0; 0 <= mix <= 1; off >= 0. Give finite upper
#     bounds for w and pow, lower for pow, and both for thr: the global search
#     needs them.
#   Returns an "nl_predictor": predictor (formula; print or edit it), params,
#   theory, start, lower, upper, fixed, components.
#
# pa_predictor(N, metrics, weight)
#   Shortcut: one "power" ("loudness_power", default) or "constant" component
#   per metric, labelled by the metric's column name: parameters w_<metric>
#   (>= 0) and pow_<metric>.
#
# se_weights(se, tau = 0, floor_frac = 0.1)
#   Weights 1 / (SE_floored^2 + tau^2); SEs are floored at floor_frac x the
#   median positive SE, so a zero SE cannot give an infinite weight. tau is
#   model error beyond the SEs (estimate it with nl_tau()).
# nl_tau(object, se, floor_frac = 0.1)
#   tau estimated from an UNWEIGHTED fit: sqrt(max(0, SSE/(n - p) - mean(SE_floored^2))),
#   with se given for every row of the fit's data. A heuristic.
#
# predict(object, newdata = NULL, params = NULL, average_over = NULL,
#         type = c("response", "z", "A"))
#   E[y] (or z, or A) for newdata (default: the fitting data, all rows),
#   with params (default: the fitted coefficients; a full named vector).
#   average_over: variables in `linear` whose model-matrix columns are set to
#   0. For a factor with sum-to-zero contrasts this is the average over its
#   levels on the z scale (as deploy_mean_model() does with a sum-coded
#   factor at 0); with other contrasts it is the reference level, and for a
#   numeric variable the term is dropped (the average only if centred): both
#   give a warning.
#
# nl_mean_refit(object, data, global = object$spec$refit_global)
#   Refits the same specification to data (e.g. a bootstrap replicate or a
#   CV training set), by default a local polish from the current estimates.
#   weights: NULL uses the fit's weight column (re-read from data); a fit
#   with a weight vector needs weights = a vector for data (one per row).
#
# nl_profile(object, param, values, global = FALSE, weights = NULL, parallel = FALSE)
#   Refits with param fixed at each of values and tabulates the objective,
#   SSE, RMSE, R2, convergence and parameters at bounds; the lowest objective
#   is the profile estimate. Suited to parameters that are hard to optimise
#   directly (thresholds). parallel = TRUE fits the values on parallel
#   workers (future.apply, your plan), each fit serial; same results.
#
# NOTES
#   * Reported SSE, RMSE and R2 are unweighted, whatever the fit's weights.
#   * Seeds whose objectives differ by more than 5% indicate local optima: add
#     seeds, raise itermax, or narrow implausible bounds.
#   * Asymptotic SEs (unpenalised fits, parameters not at a bound) assume the
#     model and weights are right; use the bootstrap for intervals.
#   * Weights relative to the "1" in the bracket can trade off with the
#     intercept/slope when the square-root term dominates (flat directions):
#     the penalty or fixing a weight anchors them.
#
# Written without an R runtime. Earlier versions have been run; the changes in
# this version have not: try them on a small case (small B / k) first.
#
# EXAMPLE (column names and assumed values are placeholders)
#   pr <- build_predictor(N = "Loud", components = list(
#     S = list(type = "power", x = "Sharp", lower = c(pow = -1), upper = c(w = 10, pow = 2)),
#     M = list(type = "mixed_power", x = c("Fluct", "Rough"), theory = c(w = 2.18, pow = 0.4, mix = 0.6),
#              lower = c(pow = -1), upper = c(w = 10, pow = 2)),
#     T = list(type = "power", x = "Tonal", theory = c(w = 6.41, pow = 0.52),
#              lower = c(pow = -1), upper = c(w = 20, pow = 2))))
#   # the same with a threshold on the sharpness term (thr = 0: no threshold)
#   pr_t <- build_predictor(N = "Loud", components = list(
#     S = list(type = "power", x = "Sharp", threshold = TRUE,
#              lower = c(pow = -1, thr = 0), upper = c(w = 10, pow = 2, thr = 2.5)),
#     ...))
#   m <- fit_nl_mean(stim, response = "y_median", asymptotes = c(0, 10),
#                    predictor = pr, h = "identity", sigmoid = "gompertz",
#                    default_bounds = list(z_intercept = c(-10, 10), z_slope = c(0, 2), c = c(-5, 5)))
#   w <- se_weights(stim$y_se, tau = nl_tau(m, stim$y_se))
#   m_w <- fit_nl_mean(..., weights = w)
#   predict(m, newdata = grid)
#
# CHANGE LOG
#   v6.3: parallel = TRUE in fit_nl_mean() (the global search's seeds) and in
#       nl_profile() (the profile values), through future.apply; results as
#       with parallel = FALSE.
#   v6.2: build_predictor(): threshold = TRUE on "power" and "mixed_power"
#       components (the metric X becomes max(X - thr, 0)); unknown component
#       fields (e.g. a misspelt name) now stop instead of being ignored.
#   v6.1: internal .nl_apply_constants() (linear-term variables fixed at a
#       factor level or a numeric value), used by boot_mean_model() and
#       cv_mean_model() for deploy_mean_model() (v18) nl deployments.
#   v6: the fit stops if the linear-term columns are collinear with the
#       intercept (e.g. a factor level absent from a resample), and if no
#       parameter value gave a finite objective; average_over warns for
#       non-sum-to-zero contrasts and numeric variables (and accepts a missing
#       numeric column); placeholder names in the examples.
#   v5: engine: differential evolution (DEoptim) + nlminb polish over seeds.
# =============================================================================

fit_nl_mean <- function(data, response, predictor, params = NULL, vars = NULL, theory = NULL, linear = NULL,
                        h = c("log", "identity"), sigmoid = c("logistic", "gompertz", "richards"),
                        asymptotes = c(0, 1), weights = NULL, fixed = character(0), penalty = 0,
                        penalty_scale = "relative", lower = NULL, upper = NULL, start = NULL,
                        global = TRUE, n_seeds = 3L, seed = 1L, parallel = FALSE, de_control = list(),
                        default_bounds = list(z_intercept = c(-20, 20), z_slope = c(-20, 20), c = c(-20, 20)),
                        nu_bounds = c(0.05, 10), refit_global = FALSE, verbose = TRUE) {
  h <- match.arg(h)
  sigmoid <- match.arg(sigmoid)
  data <- as.data.frame(data)
  sig_names <- c("z_intercept", "z_slope", "nu")
  
  # a builder result supplies its parameters, theory values, starts, bounds and
  # fixed parameters; arguments given here add to or override them by name
  if (inherits(predictor, "nl_predictor")) {
    pr <- predictor
    merge_named <- function(base, extra) { if (is.null(base)) return(extra); if (is.null(extra)) return(base); base[names(extra)] <- extra; base }
    if (is.null(params)) params <- pr$params
    theory <- merge_named(pr$theory, theory)
    start <- merge_named(pr$start, start)
    lower <- merge_named(pr$lower, lower)
    upper <- merge_named(pr$upper, upper)
    fixed <- union(pr$fixed, fixed)
    predictor <- pr$predictor
  }
  if (is.null(params)) stop("Give params = the predictor's parameter names (or a build_predictor() result as predictor).", call. = FALSE)
  
  # ---- checks: response, predictor, parameters ------------------------------------------
  if (!(is.character(response) && length(response) == 1L)) stop("response must be one column name.", call. = FALSE)
  if (!(is.character(params) && length(params) >= 1L) || anyDuplicated(params)) {
    stop("params must be a character vector of distinct parameter names.", call. = FALSE)
  }
  if (any(params %in% sig_names) || any(grepl("^c_", params))) {
    stop("params must not use the names z_intercept, z_slope, nu or the prefix c_.", call. = FALSE)
  }
  clash <- intersect(params, names(data))
  if (length(clash) > 0) stop(sprintf("Parameter name(s) also data column(s): %s", paste(clash, collapse = ", ")), call. = FALSE)
  if (inherits(predictor, "formula")) {
    if (length(predictor) != 2L) stop("predictor must be a one-sided formula (~ expression).", call. = FALSE)
    pred_vars <- setdiff(all.vars(predictor), params)
    unused <- setdiff(params, all.vars(predictor))
    if (length(unused) > 0) stop(sprintf("params not used in the predictor: %s", paste(unused, collapse = ", ")), call. = FALSE)
    penv <- environment(predictor)
    unres <- pred_vars[!(pred_vars %in% names(data)) & !vapply(pred_vars, exists, logical(1), envir = penv)]
    if (length(unres) > 0) stop(sprintf("Predictor symbol(s) neither params, data columns nor visible objects: %s",
                                        paste(unres, collapse = ", ")), call. = FALSE)
    pred_vars <- intersect(pred_vars, names(data))
  } else if (is.function(predictor)) {
    if (is.null(vars)) stop("With a function predictor, give vars = the data columns it uses.", call. = FALSE)
    pred_vars <- vars
  } else {
    stop("predictor must be a build_predictor() result, a one-sided formula or a function(p, d).", call. = FALSE)
  }
  lin_vars <- if (is.null(linear)) character(0) else all.vars(linear)
  miss <- setdiff(c(response, pred_vars, lin_vars), names(data))
  if (length(miss) > 0) stop(sprintf("data is missing column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
  if (!(is.numeric(asymptotes) && length(asymptotes) == 2L && all(is.finite(asymptotes)) && asymptotes[1] < asymptotes[2])) {
    stop("asymptotes must be c(lower, upper) with lower < upper.", call. = FALSE)
  }
  if (!(is.numeric(penalty) && length(penalty) == 1L && is.finite(penalty) && penalty >= 0)) {
    stop("penalty must be a single number >= 0.", call. = FALSE)
  }
  if (!(is.numeric(nu_bounds) && length(nu_bounds) == 2L && nu_bounds[1] > 0 && nu_bounds[1] < nu_bounds[2])) {
    stop("nu_bounds must be c(lo, hi) with 0 < lo < hi.", call. = FALSE)
  }
  if (!(is.numeric(n_seeds) && length(n_seeds) == 1L && n_seeds >= 1)) stop("n_seeds must be a positive whole number.", call. = FALSE)
  if (!(is.logical(parallel) && length(parallel) == 1L && !is.na(parallel))) stop("parallel must be TRUE or FALSE.", call. = FALSE)
  if (parallel && isTRUE(global) && !requireNamespace("future.apply", quietly = TRUE)) {
    stop("parallel = TRUE needs the future.apply package.", call. = FALSE)
  }
  
  # ---- weights ------------------------------------------------------------------------------
  w_all <- if (is.null(weights)) rep(1, nrow(data)) else if (is.character(weights) && length(weights) == 1L) {
    if (!weights %in% names(data)) stop(sprintf("weights column '%s' is not in data.", weights), call. = FALSE)
    as.numeric(data[[weights]])
  } else if (is.numeric(weights) && length(weights) == nrow(data)) {
    as.numeric(weights)
  } else {
    stop("weights must be NULL, a column name, or a numeric vector with one value per row of data.", call. = FALSE)
  }
  if (any(is.finite(w_all) & w_all <= 0)) stop("weights must be > 0 (or NA to leave a row out).", call. = FALSE)
  
  # ---- rows and linear terms ----------------------------------------------------------------
  rows <- which(stats::complete.cases(data[, unique(c(response, pred_vars, lin_vars)), drop = FALSE]) & is.finite(w_all))
  if (length(rows) < 3L) stop("Fewer than 3 complete rows.", call. = FALSE)
  y <- data[[response]][rows]
  w <- w_all[rows]
  if (!is.numeric(y)) stop("The response must be numeric.", call. = FALSE)
  if (any(y < asymptotes[1] | y > asymptotes[2])) {
    stop(sprintf("The response lies outside the asymptotes [%g, %g] (range %g to %g).",
                 asymptotes[1], asymptotes[2], min(y), max(y)), call. = FALSE)
  }
  lin_info <- NULL
  if (!is.null(linear)) {
    tt <- stats::delete.response(stats::terms(linear))
    mf <- stats::model.frame(tt, data[rows, , drop = FALSE], na.action = stats::na.fail)
    mm <- stats::model.matrix(tt, mf)
    cols <- colnames(mm)[colnames(mm) != "(Intercept)"]
    if (length(cols) > 0) {
      X1 <- cbind(1, mm[, cols, drop = FALSE])
      if (qr(X1)$rank < ncol(X1)) {
        stop(sprintf(paste0("The linear-term columns (%s) are collinear with the intercept on these data (e.g. a factor ",
                            "level with no rows, or a constant column): the coefficients would not be identified."),
                     paste(cols, collapse = ", ")), call. = FALSE)
      }
      lin_info <- list(terms = tt, xlevels = stats::.getXlevels(tt, mf), contrasts = attr(mm, "contrasts"),
                       term_labels = attr(tt, "term.labels"), columns = cols)
    }
  }
  
  # ---- parameters, theory, fixed, bounds -------------------------------------------------------
  c_names <- if (is.null(lin_info)) character(0) else paste0("c_", lin_info$columns)
  all_p <- c("z_intercept", "z_slope", c_names, params, if (sigmoid == "richards") "nu")
  if (!is.null(theory)) {
    if (!is.numeric(theory) || is.null(names(theory))) stop("theory must be a named numeric vector.", call. = FALSE)
    bad <- setdiff(names(theory), all_p)
    if (length(bad) > 0) stop(sprintf("theory names unknown parameter(s): %s (parameters: %s)",
                                      paste(bad, collapse = ", "), paste(all_p, collapse = ", ")), call. = FALSE)
    if (any(!is.finite(theory))) stop("theory values must be finite.", call. = FALSE)
  }
  bad <- setdiff(fixed, all_p)
  if (length(bad) > 0) stop(sprintf("fixed names unknown parameter(s): %s", paste(bad, collapse = ", ")), call. = FALSE)
  miss_t <- setdiff(fixed, names(theory))
  if (length(miss_t) > 0) stop(sprintf("Fixed parameter(s) without a theory value: %s", paste(miss_t, collapse = ", ")), call. = FALSE)
  pnames <- setdiff(all_p, fixed)
  if (length(pnames) == 0L) stop("No parameters left to estimate.", call. = FALSE)
  p_fixed <- if (length(fixed) > 0) stats::setNames(unname(theory[fixed]), fixed) else numeric(0)
  
  db <- function(nm) { b <- default_bounds[[nm]]; if (is.null(b)) c(-Inf, Inf) else b }
  lo <- stats::setNames(rep(-Inf, length(pnames)), pnames)
  hi <- stats::setNames(rep(Inf, length(pnames)), pnames)
  for (p in intersect(c("z_intercept", "z_slope"), pnames)) { lo[p] <- db(p)[1]; hi[p] <- db(p)[2] }
  for (p in intersect(c_names, pnames)) { lo[p] <- db("c")[1]; hi[p] <- db("c")[2] }
  if ("nu" %in% pnames) { lo["nu"] <- nu_bounds[1]; hi["nu"] <- nu_bounds[2] }
  for (nm in names(lower)) { if (!nm %in% all_p) stop(sprintf("lower names unknown parameter '%s'.", nm), call. = FALSE); if (nm %in% pnames) lo[nm] <- lower[[nm]] }
  for (nm in names(upper)) { if (!nm %in% all_p) stop(sprintf("upper names unknown parameter '%s'.", nm), call. = FALSE); if (nm %in% pnames) hi[nm] <- upper[[nm]] }
  unb <- pnames[!is.finite(lo) | !is.finite(hi)]
  if (length(unb) > 0) {
    stop(sprintf(paste0("Every estimated parameter needs finite bounds (the global search samples within them). Missing for: %s.\n",
                        "Give them with lower = c(...) / upper = c(...), in the builder's components, or default_bounds."),
                 paste(sprintf("%s [%g, %g]", unb, lo[unb], hi[unb]), collapse = ", ")), call. = FALSE)
  }
  if (any(lo >= hi)) stop("Each lower bound must be below its upper bound.", call. = FALSE)
  
  # ---- penalty ------------------------------------------------------------------------------------
  pen_p <- if (penalty > 0) intersect(pnames, names(theory)) else character(0)
  pen_s <- numeric(0)
  if (length(pen_p) > 0) {
    if (is.character(penalty_scale) && length(penalty_scale) == 1L && penalty_scale %in% c("relative", "absolute")) {
      pen_s <- if (penalty_scale == "relative") abs(unname(theory[pen_p])) else rep(1, length(pen_p))
      if (penalty_scale == "relative" && any(pen_s == 0)) {
        stop(sprintf("Relative penalty scale is 0 for parameter(s) with theory 0: %s; give penalty_scale as a named vector of scales.",
                     paste(pen_p[pen_s == 0], collapse = ", ")), call. = FALSE)
      }
    } else if (is.numeric(penalty_scale) && !is.null(names(penalty_scale))) {
      miss_s <- setdiff(pen_p, names(penalty_scale))
      if (length(miss_s) > 0) stop(sprintf("penalty_scale has no scale for: %s", paste(miss_s, collapse = ", ")), call. = FALSE)
      pen_s <- unname(penalty_scale[pen_p])
      if (any(!is.finite(pen_s) | pen_s <= 0)) stop("penalty_scale values must be finite and > 0.", call. = FALSE)
    } else {
      stop("penalty_scale must be \"relative\", \"absolute\" or a named numeric vector.", call. = FALSE)
    }
  }
  
  spec <- list(response = response, predictor = predictor, params = params, vars = pred_vars, theory = theory,
               linear = linear, lin_info = lin_info, h = h, sigmoid = sigmoid, asymptotes = asymptotes,
               weights = if (is.character(weights)) weights else if (is.null(weights)) NULL else "vector",
               fixed = fixed, penalty = penalty, penalty_scale = penalty_scale, lower = lower, upper = upper,
               start = start, n_seeds = n_seeds, seed = seed, de_control = de_control,
               default_bounds = default_bounds, nu_bounds = nu_bounds, refit_global = refit_global)
  d_used <- data[rows, , drop = FALSE]
  L <- if (is.null(lin_info)) NULL else .nl_linear_matrix(lin_info, d_used)
  
  # ---- objective: weighted SSE + penalty (non-finite -> very large) -------------------------------
  full <- function(theta) c(stats::setNames(theta, pnames), p_fixed)
  objective <- function(theta) {
    p <- full(theta)
    e <- tryCatch(suppressWarnings(.nl_mean(p, d_used, L, spec)), error = function(err) rep(NA_real_, length(y)))
    val <- sum(w * (y - e)^2)
    if (length(pen_p) > 0) val <- val + penalty * sum(((p[pen_p] - unname(theory[pen_p])) / pen_s)^2)
    if (is.finite(val)) val else 1e300
  }
  polish <- function(par) {
    r <- stats::nlminb(par, objective, lower = lo, upper = hi, control = list(iter.max = 1000L, eval.max = 2000L))
    list(par = stats::setNames(r$par, pnames), value = r$objective, converged = r$convergence == 0, message = r$message)
  }
  
  # ---- fit: global (DE + polish, per seed) or local only --------------------------------------------
  if (isTRUE(global)) {
    if (!requireNamespace("DEoptim", quietly = TRUE)) stop("global = TRUE needs the DEoptim package.", call. = FALSE)
    seed_old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
    on.exit({
      if (!is.null(seed_old)) assign(".Random.seed", seed_old, envir = globalenv())
      else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
    }, add = TRUE)
    ctrl <- utils::modifyList(list(itermax = 200L, NP = 10L * length(pnames), trace = FALSE), de_control)
    run_seed <- function(i) {
      set.seed(seed + i - 1L)
      de <- DEoptim::DEoptim(objective, lower = unname(lo), upper = unname(hi), control = do.call(DEoptim::DEoptim.control, ctrl))
      pl <- polish(unname(de$optim$bestmem))
      if (pl$value <= de$optim$bestval) pl else list(par = stats::setNames(unname(de$optim$bestmem), pnames),
                                                     value = de$optim$bestval, converged = FALSE, message = "DE best (polish did not improve)")
    }
    runs <- if (parallel) {
      # each worker gets this module's functions and the session's RNG kind, then sets the seed
      # itself, so the runs are those of parallel = FALSE (future.seed = TRUE only silences
      # future's RNG check; its streams are overridden by set.seed())
      kinds <- RNGkind()
      future.apply::future_lapply(seq_len(n_seeds), function(i, fns, kinds) {
        for (nm in names(fns)) assign(nm, fns[[nm]], envir = globalenv())
        do.call(RNGkind, as.list(kinds))
        run_seed(i)
      }, fns = .nl_worker_functions(environment(fit_nl_mean)), kinds = kinds, future.seed = TRUE)
    } else {
      lapply(seq_len(n_seeds), run_seed)
    }
  } else {
    st <- stats::setNames(rep(NA_real_, length(pnames)), pnames)
    for (p in pnames) {
      sv <- if (!is.null(start) && p %in% names(start)) start[[p]] else NULL
      v <- if (length(sv) == 1L && is.finite(sv)) sv
      else if (!is.null(theory) && p %in% names(theory)) theory[[p]] else (lo[[p]] + hi[[p]]) / 2
      st[p] <- min(max(v, lo[[p]]), hi[[p]])
    }
    runs <- list(polish(unname(st)))
  }
  seed_obj <- vapply(runs, function(r) r$value, numeric(1))
  best <- runs[[which.min(seed_obj)]]
  if (!is.finite(best$value) || best$value >= 1e300) {
    stop("No parameter value within the bounds gave a finite objective (the predictor or E[y] failed everywhere); check the predictor and the bounds.", call. = FALSE)
  }
  if (length(runs) > 1L && diff(range(seed_obj)) > 0.05 * max(min(seed_obj), 1e-12)) {
    warning(sprintf("Seeds reached objectives differing by more than 5%% (%s); the lowest was kept. This indicates local optima: add seeds, raise de_control$itermax, or narrow implausible bounds.",
                    paste(signif(seed_obj, 5), collapse = ", ")), call. = FALSE)
  }
  
  # ---- results --------------------------------------------------------------------------------------
  coefs <- full(unname(best$par))[all_p]
  A <- .nl_mean(coefs, d_used, L, spec, type = "A")
  if (any(!is.finite(A)) || (h == "log" && any(A <= 0))) {
    bad_r <- rows[!is.finite(A) | (h == "log" & A <= 0)]
    stop(sprintf("The predictor A is not finite%s on %d row(s) at the solution (data rows %s). Parameters: %s.",
                 if (h == "log") " and > 0" else "", length(bad_r), paste(utils::head(bad_r, 5), collapse = ", "),
                 paste(sprintf("%s = %.4g", names(coefs), coefs), collapse = ", ")), call. = FALSE)
  }
  fitted <- .nl_mean(coefs, d_used, L, spec)
  res <- y - fitted
  sse <- sum(res^2)
  wsse <- sum(w * res^2)
  est <- coefs[pnames]
  tol <- 1e-6 * (hi - lo)
  at_bound <- pnames[est - lo <= tol | hi - est <= tol]
  
  # asymptotic SEs: numerical Jacobian of the weighted residuals (unpenalised; parameters not at a bound)
  se <- stats::setNames(rep(NA_real_, length(pnames)), pnames)
  if (penalty == 0) {
    free_i <- which(!pnames %in% at_bound)
    if (length(free_i) > 0 && length(y) > length(pnames)) {
      rfun <- function(theta) sqrt(w) * (y - .nl_mean(full(theta), d_used, L, spec))
      J <- vapply(free_i, function(j) {
        hj <- 1e-6 * max(1, abs(est[[j]]))
        up <- est; dn <- est
        up[j] <- min(est[[j]] + hj, hi[[j]]); dn[j] <- max(est[[j]] - hj, lo[[j]])
        (rfun(unname(up)) - rfun(unname(dn))) / (up[[j]] - dn[[j]])
      }, numeric(length(y)))
      s2 <- wsse / (length(y) - length(pnames))
      V <- tryCatch(s2 * solve(crossprod(J)), error = function(e) NULL)
      if (!is.null(V)) se[free_i] <- sqrt(pmax(diag(V), 0))
    }
  }
  
  out <- list(coefficients = coefs, estimated = pnames, fixed = p_fixed, asymptotic_se = se,
              fitted = fitted, residuals = res, y = y, weights = if (is.null(weights)) NULL else w, rows = rows,
              stats = list(SSE = sse, RMSE = sqrt(mean(res^2)), R2 = 1 - sse / sum((y - mean(y))^2),
                           WSSE = if (is.null(weights)) NULL else wsse,
                           reduced_chi2 = if (is.null(weights)) NULL else wsse / (length(y) - length(pnames)),
                           objective = best$value, n = length(y), n_par = length(pnames)),
              seed_objectives = seed_obj, converged = isTRUE(best$converged), optimiser_message = best$message,
              global = isTRUE(global), at_bound = at_bound, bounds = list(lower = lo, upper = hi),
              spec = spec, data = data, call = match.call())
  class(out) <- "nl_mean_model"
  if (verbose) print(out)
  invisible(out)
}

# term templates: roles, number of columns, default bounds, whether a threshold
# may be added, the metric text (x: quoted column name(s), p: parameter names
# by role) and the term text built from the metric m and the loudness column N.
.nl_templates <- list(
  power         = list(roles = c("w", "pow"), n_x = 1L, lower = c(w = 0), upper = NULL, can_threshold = TRUE,
                       metric = function(x, p) x[1],
                       term = function(m, N, p) sprintf("(%s * %s / %s^%s)^2", p[["w"]], m, N, p[["pow"]])),
  constant      = list(roles = "w", n_x = 1L, lower = c(w = 0), upper = NULL, can_threshold = FALSE,
                       metric = function(x, p) x[1],
                       term = function(m, N, p) sprintf("(%s * %s)^2", p[["w"]], m)),
  mixed_power   = list(roles = c("w", "pow", "mix"), n_x = 2L, lower = c(w = 0, mix = 0), upper = c(mix = 1),
                       can_threshold = TRUE,
                       metric = function(x, p) sprintf("((1 - %s) * %s + %s * %s)", p[["mix"]], x[1], p[["mix"]], x[2]),
                       term = function(m, N, p) sprintf("(%s * %s / %s^%s)^2", p[["w"]], m, N, p[["pow"]])),
  threshold_log = list(roles = c("w", "thr", "off"), n_x = 1L, lower = c(w = 0, off = 0), upper = NULL,
                       can_threshold = FALSE,   # has its own threshold
                       metric = function(x, p) sprintf("pmax(%s - %s, 0)", x[1], p[["thr"]]),
                       term = function(m, N, p) sprintf("(%s * %s * log10(%s + %s))^2", p[["w"]], m, N, p[["off"]]))
)

build_predictor <- function(N, components) {
  if (!(is.character(N) && length(N) == 1L)) stop("N must be one column name.", call. = FALSE)
  labs <- names(components)
  if (!is.list(components) || length(components) == 0L || is.null(labs) || any(labs == "") || anyDuplicated(labs) ||
      any(make.names(labs) != labs)) {
    stop("components must be a non-empty named list with distinct, syntactic names (labels, e.g. S, M, T).", call. = FALSE)
  }
  q <- function(x) paste0("`", x, "`")
  terms_txt <- character(0); params <- character(0)
  theory <- numeric(0); start <- list(); lower <- numeric(0); upper <- numeric(0); fixed <- character(0)
  for (lab in labs) {
    cp <- components[[lab]]
    if (!is.list(cp)) stop(sprintf("Component '%s' must be a list (type, x, ...).", lab), call. = FALSE)
    bad_f <- setdiff(names(cp), c("type", "x", "threshold", "theory", "start", "lower", "upper", "fixed"))
    if (length(bad_f) > 0) {
      stop(sprintf("Component '%s': unknown field(s) %s (fields: type, x, threshold, theory, start, lower, upper, fixed).",
                   lab, paste(bad_f, collapse = ", ")), call. = FALSE)
    }
    tp <- .nl_templates[[cp$type]]
    if (is.null(tp)) stop(sprintf("Component '%s': unknown type '%s' (types: %s).", lab, format(cp$type),
                                  paste(names(.nl_templates), collapse = ", ")), call. = FALSE)
    thr_on <- !is.null(cp$threshold) && !identical(cp$threshold, FALSE)
    if (thr_on) {
      if (!isTRUE(cp$threshold)) stop(sprintf("Component '%s': threshold must be TRUE or FALSE.", lab), call. = FALSE)
      if (!isTRUE(tp$can_threshold)) {
        stop(sprintf("Component '%s': threshold = TRUE is available for \"power\" and \"mixed_power\" components only%s.",
                     lab, if (identical(cp$type, "threshold_log")) " (\"threshold_log\" has its own threshold)" else ""), call. = FALSE)
      }
      tp$roles <- c(tp$roles, "thr")
      thr_fixed <- "thr" %in% cp$fixed
      bnd <- function(v) if (!is.null(v) && "thr" %in% names(v)) suppressWarnings(as.numeric(unlist(v)[["thr"]])) else NA_real_
      if (!thr_fixed && !(is.finite(bnd(cp$lower)) && is.finite(bnd(cp$upper)))) {
        stop(sprintf(paste0("Component '%s': with threshold = TRUE give thr finite bounds, e.g. lower = c(thr = 0), ",
                            "upper = c(thr = <a high quantile of the metric>), or fix it (theory + fixed)."), lab), call. = FALSE)
      }
    }
    if (!(is.character(cp$x) && length(cp$x) == tp$n_x)) {
      stop(sprintf("Component '%s' (%s): x must give %d column name(s).", lab, cp$type, tp$n_x), call. = FALSE)
    }
    for (fld in c("theory", "start", "lower", "upper")) {
      if (length(cp[[fld]]) > 0 && (is.null(names(cp[[fld]])) || any(names(cp[[fld]]) == ""))) {
        stop(sprintf("Component '%s': %s must be named by role (%s).", lab, fld, paste(tp$roles, collapse = ", ")), call. = FALSE)
      }
      bad <- setdiff(names(cp[[fld]]), tp$roles)
      if (length(bad) > 0) stop(sprintf("Component '%s': %s names unknown role(s) %s (roles: %s).", lab, fld,
                                        paste(bad, collapse = ", "), paste(tp$roles, collapse = ", ")), call. = FALSE)
    }
    bad <- setdiff(cp$fixed, tp$roles)
    if (length(bad) > 0) stop(sprintf("Component '%s': fixed names unknown role(s) %s.", lab, paste(bad, collapse = ", ")), call. = FALSE)
    miss_t <- setdiff(cp$fixed, names(cp$theory))
    if (length(miss_t) > 0) stop(sprintf("Component '%s': fixed role(s) without a theory value: %s.", lab, paste(miss_t, collapse = ", ")), call. = FALSE)
    pn <- stats::setNames(paste0(tp$roles, "_", lab), tp$roles)
    pq <- stats::setNames(q(pn), tp$roles)
    m_txt <- tp$metric(q(cp$x), pq)
    if (thr_on) m_txt <- sprintf("pmax(%s - %s, 0)", m_txt, pq[["thr"]])
    terms_txt <- c(terms_txt, tp$term(m_txt, q(N), pq))
    params <- c(params, unname(pn))
    if (length(cp$theory) > 0) theory <- c(theory, stats::setNames(as.numeric(cp$theory), pn[names(cp$theory)]))
    if (length(cp$start) > 0) start <- c(start, stats::setNames(as.list(cp$start), pn[names(cp$start)]))
    lo <- tp$lower; if (length(cp$lower) > 0) lo[names(cp$lower)] <- unlist(cp$lower)
    hi <- tp$upper; if (length(cp$upper) > 0) hi[names(cp$upper)] <- unlist(cp$upper)
    if (length(lo) > 0) lower <- c(lower, stats::setNames(as.numeric(lo), pn[names(lo)]))
    if (length(hi) > 0) upper <- c(upper, stats::setNames(as.numeric(hi), pn[names(hi)]))
    fixed <- c(fixed, unname(pn[cp$fixed]))
  }
  rhs <- sprintf("%s * (1 + sqrt(%s))", q(N), paste(terms_txt, collapse = " + "))
  out <- list(predictor = stats::as.formula(paste("~", rhs), env = parent.frame()), params = params,
              theory = if (length(theory) > 0) theory else NULL, start = if (length(start) > 0) start else NULL,
              lower = if (length(lower) > 0) lower else NULL, upper = if (length(upper) > 0) upper else NULL,
              fixed = fixed, components = components, N = N)
  class(out) <- "nl_predictor"
  out
}

pa_predictor <- function(N, metrics, weight = c("loudness_power", "constant")) {
  weight <- match.arg(weight)
  if (!(is.character(metrics) && length(metrics) >= 1L) || anyDuplicated(metrics)) stop("metrics must be distinct column names.", call. = FALSE)
  comps <- lapply(metrics, function(m) list(type = if (weight == "loudness_power") "power" else "constant", x = m))
  names(comps) <- make.names(metrics, unique = TRUE)
  out <- build_predictor(N, comps)
  out$predictor <- stats::as.formula(out$predictor, env = parent.frame())
  out
}

print.nl_predictor <- function(x, ...) {
  cat("<nl_predictor>\n  A =", paste(deparse(x$predictor[[2]], width.cutoff = 500L), collapse = " "), "\n")
  cat("  parameters:", paste(x$params, collapse = ", "), "\n")
  if (!is.null(x$theory)) cat("  theory:", paste(sprintf("%s = %g", names(x$theory), x$theory), collapse = ", "), "\n")
  if (length(x$fixed) > 0) cat("  fixed:", paste(x$fixed, collapse = ", "), "\n")
  if (!is.null(x$lower)) cat("  lower:", paste(sprintf("%s = %g", names(x$lower), x$lower), collapse = ", "), "\n")
  if (!is.null(x$upper)) cat("  upper:", paste(sprintf("%s = %g", names(x$upper), x$upper), collapse = ", "), "\n")
  invisible(x)
}

# linear-term model matrix for data d, with the fitted contrasts and levels;
# columns of averaged-out terms set to 0
.nl_linear_matrix <- function(li, d, average_over = NULL) {
  vars_avg <- intersect(average_over, all.vars(li$terms))
  # model.frame(xlev = ) drops (with a warning) any contrasts attribute on the
  # data's factors; the stored contrasts are re-applied below, so clear it first
  for (v in intersect(names(li$xlevels), names(d))) if (is.factor(d[[v]])) attr(d[[v]], "contrasts") <- NULL
  # an averaged-over variable missing from d gets a placeholder (its columns are zeroed below)
  for (v in vars_avg) if (!v %in% names(d)) {
    d[[v]] <- if (is.null(li$xlevels[[v]])) rep(0, nrow(d)) else factor(rep(li$xlevels[[v]][1], nrow(d)), levels = li$xlevels[[v]])
  }
  mf <- stats::model.frame(li$terms, d, xlev = li$xlevels, na.action = stats::na.pass)
  mm <- stats::model.matrix(li$terms, mf, contrasts.arg = li$contrasts)
  miss <- setdiff(li$columns, colnames(mm))
  if (length(miss) > 0) stop(sprintf("Linear-term columns not reproduced for these data: %s", paste(miss, collapse = ", ")), call. = FALSE)
  L <- mm[, li$columns, drop = FALSE]
  if (length(vars_avg) > 0) {
    asg <- attr(mm, "assign")[match(li$columns, colnames(mm))]
    hit <- vapply(asg, function(k) k > 0 && any(all.vars(stats::reformulate(li$term_labels[k])) %in% vars_avg), logical(1))
    L[, hit] <- 0
  }
  L
}

# linear-term variables fixed at a factor level (level_consts) or a numeric
# value (num_consts) in data d, as deploy_mean_model() (v18) does for nl models
.nl_apply_constants <- function(d, li, level_consts = list(), num_consts = list()) {
  for (v in names(level_consts)) d[[v]] <- factor(rep(level_consts[[v]], nrow(d)), levels = li$xlevels[[v]])
  for (v in names(num_consts)) d[[v]] <- rep(num_consts[[v]], nrow(d))
  d
}

# warn when setting columns to 0 is not an average: a factor without
# sum-to-zero contrasts (reference level), or a numeric variable (term dropped)
.nl_check_average <- function(li, average_over) {
  for (v in intersect(average_over, names(li$xlevels))) {
    cm <- li$contrasts[[v]]
    if (is.character(cm)) cm <- tryCatch(do.call(match.fun(cm), list(li$xlevels[[v]])), error = function(e) NULL)
    if (is.matrix(cm) && any(abs(colSums(cm)) > 1e-8)) {
      warning(sprintf(paste0("average_over: '%s' does not have sum-to-zero contrasts, so setting its columns to 0 gives its ",
                             "reference level, not the average over its levels. Set e.g. contr.sum on it before fitting."), v), call. = FALSE)
    }
  }
  num <- setdiff(intersect(average_over, all.vars(li$terms)), names(li$xlevels))
  if (length(num) > 0) {
    warning(sprintf("average_over: numeric variable(s) %s: their terms are dropped (contribution 0), which is an average only if the terms are centred.",
                    paste(num, collapse = ", ")), call. = FALSE)
  }
  invisible(NULL)
}

.nl_sigmoid <- function(z, sigmoid, nu = NULL) {
  switch(sigmoid,
         logistic = stats::plogis(z),
         gompertz = exp(-exp(-z)),
         richards = exp(-log1p(nu * exp(-z)) / nu))
}

# the user's predictor A for data d and full named parameter vector p
.nl_predictor <- function(p, d, spec) {
  A <- if (inherits(spec$predictor, "formula")) {
    eval(spec$predictor[[2]], envir = c(as.list(p[spec$params]), as.list(d)), enclos = environment(spec$predictor))
  } else {
    spec$predictor(p, d)
  }
  if (!is.numeric(A) || length(A) != nrow(d)) stop("The predictor must return a numeric vector with one value per row.", call. = FALSE)
  as.numeric(A)
}

# E[y] (or z, A)
.nl_mean <- function(p, d, L, spec, type = "response") {
  A <- .nl_predictor(p, d, spec)
  if (type == "A") return(A)
  z <- p[["z_intercept"]] + p[["z_slope"]] * (if (spec$h == "log") log(A) else A)
  if (!is.null(L)) z <- z + as.numeric(L %*% p[paste0("c_", spec$lin_info$columns)])
  if (type == "z") return(z)
  G <- .nl_sigmoid(z, spec$sigmoid, if (spec$sigmoid == "richards") p[["nu"]] else NULL)
  spec$asymptotes[1] + diff(spec$asymptotes) * G
}

predict.nl_mean_model <- function(object, newdata = NULL, params = NULL, average_over = NULL,
                                  type = c("response", "z", "A"), ...) {
  type <- match.arg(type)
  spec <- object$spec
  if (is.null(newdata)) newdata <- object$data
  newdata <- as.data.frame(newdata)
  p <- if (is.null(params)) object$coefficients else params
  if (!all(names(object$coefficients) %in% names(p))) {
    stop("params must contain every parameter in object$coefficients (fixed ones included).", call. = FALSE)
  }
  if (!is.null(average_over)) {
    if (is.null(spec$lin_info)) stop("average_over needs linear terms in the model.", call. = FALSE)
    bad <- setdiff(average_over, all.vars(spec$lin_info$terms))
    if (length(bad) > 0) stop(sprintf("average_over names variable(s) not in the linear terms: %s", paste(bad, collapse = ", ")), call. = FALSE)
    .nl_check_average(spec$lin_info, average_over)
  }
  need <- unique(c(spec$vars, if (!is.null(spec$lin_info)) setdiff(all.vars(spec$lin_info$terms), average_over)))
  miss <- setdiff(need, names(newdata))
  if (length(miss) > 0) stop(sprintf("newdata is missing column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
  L <- if (is.null(spec$lin_info)) NULL else .nl_linear_matrix(spec$lin_info, newdata, average_over)
  .nl_mean(p, newdata, L, spec, type)
}

coef.nl_mean_model <- function(object, ...) object$coefficients


nl_mean_refit <- function(object, data, global = object$spec$refit_global, weights = NULL) {
  s <- object$spec
  if (is.null(weights)) {
    if (identical(s$weights, "vector")) {
      stop("The model was fitted with a weight vector, which cannot be matched to new data: give weights = (a column name or a vector for data).", call. = FALSE)
    }
    weights <- s$weights
  }
  fit_nl_mean(data, response = s$response, predictor = s$predictor, params = s$params,
              vars = if (is.function(s$predictor)) s$vars else NULL, theory = s$theory, linear = s$linear,
              h = s$h, sigmoid = s$sigmoid, asymptotes = s$asymptotes, weights = weights, fixed = s$fixed,
              penalty = s$penalty, penalty_scale = s$penalty_scale, lower = s$lower, upper = s$upper,
              start = as.list(object$coefficients[object$estimated]), global = global, n_seeds = s$n_seeds,
              seed = s$seed, de_control = s$de_control, default_bounds = s$default_bounds,
              nu_bounds = s$nu_bounds, refit_global = s$refit_global, verbose = FALSE)
}

nl_profile <- function(object, param, values, global = FALSE, weights = NULL, parallel = FALSE) {
  if (!(is.logical(parallel) && length(parallel) == 1L && !is.na(parallel))) stop("parallel must be TRUE or FALSE.", call. = FALSE)
  if (parallel && !requireNamespace("future.apply", quietly = TRUE)) stop("parallel = TRUE needs the future.apply package.", call. = FALSE)
  if (!inherits(object, "nl_mean_model")) stop("object must be an nl_mean_model.", call. = FALSE)
  if (!(is.character(param) && length(param) == 1L && param %in% names(object$coefficients))) {
    stop(sprintf("param must be one of: %s", paste(names(object$coefficients), collapse = ", ")), call. = FALSE)
  }
  if (!(is.numeric(values) && length(values) >= 1L && all(is.finite(values)))) stop("values must be finite numbers.", call. = FALSE)
  s <- object$spec
  if (is.null(weights)) {
    if (identical(s$weights, "vector")) weights <- { w <- rep(NA_real_, nrow(object$data)); w[object$rows] <- object$weights; w }
    else weights <- s$weights
  }
  fit_one <- function(v) {
    th <- s$theory; if (is.null(th)) th <- numeric(0); th[param] <- v
    tryCatch(fit_nl_mean(object$data, response = s$response, predictor = s$predictor, params = s$params,
                         vars = if (is.function(s$predictor)) s$vars else NULL, theory = th, linear = s$linear,
                         h = s$h, sigmoid = s$sigmoid, asymptotes = s$asymptotes, weights = weights,
                         fixed = union(s$fixed, param), penalty = s$penalty, penalty_scale = s$penalty_scale,
                         lower = s$lower, upper = s$upper,
                         start = as.list(object$coefficients[setdiff(object$estimated, param)]),
                         global = global, n_seeds = s$n_seeds, seed = s$seed, de_control = s$de_control,
                         default_bounds = s$default_bounds, nu_bounds = s$nu_bounds,
                         refit_global = s$refit_global, verbose = FALSE),
             error = function(e) conditionMessage(e))
  }
  # parallel: one profile value per task (each fit itself serial); results as with parallel = FALSE
  fits <- if (parallel) {
    kinds <- RNGkind()
    future.apply::future_lapply(values, function(v, fns, kinds) {
      for (nm in names(fns)) assign(nm, fns[[nm]], envir = globalenv())
      do.call(RNGkind, as.list(kinds))
      fit_one(v)
    }, fns = .nl_worker_functions(environment(nl_profile)), kinds = kinds, future.seed = TRUE)
  } else {
    lapply(values, fit_one)
  }
  ok <- vapply(fits, inherits, logical(1), "nl_mean_model")
  get <- function(f) vapply(seq_along(fits), function(i) if (ok[i]) f(fits[[i]]) else NA_real_, numeric(1))
  tab <- data.frame(value = values, objective = get(function(m) m$stats$objective), SSE = get(function(m) m$stats$SSE),
                    RMSE = get(function(m) m$stats$RMSE), R2 = get(function(m) m$stats$R2),
                    converged = vapply(seq_along(fits), function(i) if (ok[i]) isTRUE(fits[[i]]$converged) else NA, logical(1)),
                    at_bound = vapply(seq_along(fits), function(i) if (ok[i]) paste(fits[[i]]$at_bound, collapse = ", ") else "", character(1)),
                    error = vapply(seq_along(fits), function(i) if (ok[i]) "" else fits[[i]], character(1)))
  names(tab)[1] <- param
  best <- if (any(ok)) values[which.min(tab$objective)] else NA_real_
  structure(list(table = tab, best = best, param = param, fits = fits), class = "nl_profile")
}

# this module's functions, for parallel workers (the fit's closures look them up in the
# workers' global environment, which future does not fill from the session)
.nl_worker_functions <- function(env) {
  nms <- c("fit_nl_mean", ".nl_linear_matrix", ".nl_apply_constants", ".nl_check_average", ".nl_sigmoid",
           ".nl_predictor", ".nl_mean", "predict.nl_mean_model", "coef.nl_mean_model", "print.nl_mean_model")
  mget(nms, envir = env, inherits = TRUE)
}

print.nl_profile <- function(x, digits = 6, ...) {
  cat(sprintf("<nl_profile> %s: lowest objective at %s = %s\n", x$param, x$param, format(x$best, digits = digits)))
  print(x$table, digits = digits, row.names = FALSE)
  cat("objective = weighted SSE + penalty (in-sample; each value fits the same number of free parameters).\n")
  cat("Check the minimum is not at the edge of the grid.\n")
  invisible(x)
}

se_weights <- function(se, tau = 0, floor_frac = 0.1) {
  se <- as.numeric(se)
  pos <- se[is.finite(se) & se > 0]
  if (length(pos) == 0L) stop("No positive standard errors.", call. = FALSE)
  if (!(is.numeric(tau) && length(tau) == 1L && is.finite(tau) && tau >= 0)) stop("tau must be a single number >= 0.", call. = FALSE)
  se_eff <- pmax(se, floor_frac * stats::median(pos))
  1 / (se_eff^2 + tau^2)
}

nl_tau <- function(object, se, floor_frac = 0.1) {
  if (!inherits(object, "nl_mean_model")) stop("object must be an nl_mean_model.", call. = FALSE)
  if (!is.null(object$weights)) warning("nl_tau() expects an UNWEIGHTED fit.", call. = FALSE)
  se <- as.numeric(se)
  if (length(se) != nrow(object$data)) stop("se must have one value per row of the fit's data.", call. = FALSE)
  pos <- se[is.finite(se) & se > 0]
  se_eff <- pmax(se[object$rows], floor_frac * stats::median(pos))
  msr <- object$stats$SSE / (object$stats$n - object$stats$n_par)
  sqrt(max(0, msr - mean(se_eff^2, na.rm = TRUE)))
}

print.nl_mean_model <- function(x, digits = 4, ...) {
  s <- x$spec
  cf <- x$coefficients
  f <- function(v) formatC(v, digits = digits, format = "g")
  cat("<nl_mean_model>\n")
  G_txt <- switch(s$sigmoid, logistic = "1 / (1 + exp(-z))", gompertz = "exp(-exp(-z))",
                  richards = "(1 + nu * exp(-z))^(-1/nu)")
  cat(sprintf("  E[y] = %s + %s * G(z),  G(z) = %s   [%s]\n", f(s$asymptotes[1]), f(diff(s$asymptotes)), G_txt, s$sigmoid))
  lin_txt <- if (is.null(s$lin_info)) "" else paste0(" + ", paste(sprintf("c_[%s] * %s", s$lin_info$columns, s$lin_info$columns), collapse = " + "))
  cat(sprintf("  z = z_intercept + z_slope * %s%s\n", if (s$h == "log") "log(A)" else "A", lin_txt))
  cat(sprintf("  A = %s\n", if (inherits(s$predictor, "formula")) paste(deparse(s$predictor[[2]], width.cutoff = 500L), collapse = " ")
              else "user function (see $spec$predictor)"))
  st <- x$stats
  cat(sprintf("\nFit (%s): n = %d, %d estimated parameters; SSE = %s, RMSE = %s, R2 = %s (unweighted)%s.\n",
              if (is.null(x$weights)) "unweighted" else "weighted", st$n, st$n_par, f(st$SSE), f(st$RMSE), f(st$R2),
              if (is.null(x$weights)) "" else sprintf("; weighted SSE = %s, reduced chi2 = %s", f(st$WSSE), f(st$reduced_chi2))))
  cat(sprintf("Optimiser: %s; objective = %s; converged: %s.\n",
              if (x$global) sprintf("global (DE + nlminb), %d seed(s): objectives %s", length(x$seed_objectives),
                                    paste(signif(x$seed_objectives, 6), collapse = ", ")) else "local (nlminb)",
              f(st$objective), x$converged))
  if (s$penalty > 0) {
    cat(sprintf("Penalty: lambda = %g towards theory values (scale: %s); included in the objective, not in SSE.\n", s$penalty,
                if (is.character(s$penalty_scale)) s$penalty_scale else "user-supplied"))
  }
  tab <- data.frame(parameter = names(cf), estimate = unname(cf),
                    lower = unname(x$bounds$lower[names(cf)]), upper = unname(x$bounds$upper[names(cf)]),
                    status = ifelse(names(cf) %in% names(x$fixed), "fixed (theory)",
                                    ifelse(names(cf) %in% x$at_bound, "at bound", "estimated")),
                    stringsAsFactors = FALSE)
  if (!is.null(s$theory)) tab$theory <- unname(s$theory[tab$parameter])
  if (s$penalty == 0 && any(is.finite(x$asymptotic_se))) tab$asymptotic_se <- unname(x$asymptotic_se[tab$parameter])
  cat("\n")
  print(tab, digits = digits, row.names = FALSE)
  if (length(x$at_bound) > 0) {
    cat(sprintf("\nNOTE: %s at a bound: widen the bound if it is not a real limit; otherwise intervals and tests for them are non-standard.\n",
                paste(x$at_bound, collapse = ", ")))
  }
  if (!is.null(tab$asymptotic_se)) cat("asymptotic_se: assumes the model and weights are right; NA at bounds. Use the bootstrap for intervals.\n")
  invisible(x)
}