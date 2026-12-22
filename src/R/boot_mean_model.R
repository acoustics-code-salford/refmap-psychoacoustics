require(future)         # future::plan() for parallel = TRUE (set the plan yourself)
require(future.apply)   # future.apply::future_lapply() for parallel = TRUE
require(glmmTMB)        # glmmTMB models
require(glmtoolbox)     # glmgee models (only needed if you bootstrap one)

# =============================================================================
# boot_mean_model.R  (v16.7)
#
# Cluster-bootstrap uncertainty intervals for a stimulus-level model that has
# been deployed with deploy_mean_model(), or for a non-linear mean model fitted
# with fit_nl_mean(). Source deploy_mean_model.R (v17+) or nl_mean_model.R
# (v6.1+) first: this file uses their internal functions.
#
# -----------------------------------------------------------------------------
# USAGE
#   boot_mean_model(deployed, trial_data, cluster, response,
#                   stat = c("median", "mean"), by = NULL, strata = NULL,
#                   response_transform = NULL, newdata = NULL, B = 2000L,
#                   level = 0.95, prediction_intervals = FALSE, pi_draws = 10L,
#                   parallel = FALSE, seed = NULL, back_transform = TRUE,
#                   jitter_rows = NULL, jitter_step = 1, jitter_bw = 0.25,
#                   recentre = c("mean", "median", "none"), regrid = NULL,
#                   interval = c("percentile", "bc", "bca"),
#                   pi_dispersion = c("original", "replicate"), max_fail = 0.05,
#                   allow_fixed_weights = FALSE,
#                   resample = c("clusters", "crossed"), stimulus_strata = NULL,
#                   average_over = NULL, verbose = TRUE)
#
# ARGUMENTS
#   deployed   Object returned by deploy_mean_model() (v17+, which stores the
#              model and the call's arguments) for a glmmTMB or glmgee model:
#              its constants (e.g. a sum-coded factor at 0), centring/
#              standardisation, factor contrast codes and frozen data-dependent
#              terms are all reused. Or an nl_mean_model (fit_nl_mean()), or
#              its deployment (deploy_mean_model() v18+, whose constants are then
#              used: a factor at 0 = average_over, a factor at a level or a
#              numeric linear-term variable at a value is substituted): each
#              replicate is a local refit (nl_mean_refit(global = FALSE)) from
#              the full-data estimates; fixed parameters stay fixed; replicates
#              whose refit reports no convergence are kept and counted.
#              Either way the stimulus-level data are taken from the model, so
#              they are not an argument.
#
#   trial_data Long-format trial-level data, one row per trial. Must contain the
#              columns named in cluster, response, by and strata.
#
#   cluster    Name of the column identifying the resampling unit (e.g. the
#              participant ID). Each distinct value is one unit and all of its
#              trials travel together. No missing values. A person with the SAME
#              ID in several strata is one cluster; if IDs were reused for
#              DIFFERENT people across strata, make them unique first (the
#              printed strata sizes show how many clusters span several strata).
#
#   response   Trial-level column to aggregate, on the scale whose median/mean
#              (after response_transform) gives the model's response column.
#              Converted to numeric; NAs are ignored.
#
#   stat       "median" (default), "mean", or a function receiving the NA-free
#              values of one stimulus row and returning one number. Note: the
#              median commutes with any order-preserving transform, the mean
#              only with linear ones; the reproduction check (below) catches a
#              wrong combination.
#
#   by         Column(s) identifying a stimulus row; must exist in trial_data and
#              in the model's stimulus-level data, and identify that data's rows
#              uniquely. Default: the model's predictor variables (raw names for
#              centred/standardised ones). If those do not identify the rows
#              uniquely (rows differing only in variables not in the model), the
#              function stops: give e.g. a stimulus ID. Numeric keys are matched
#              to 12 significant digits.
#
#   strata     NULL (default) or column name(s) in trial_data. Each cluster's
#              stratum is the set of values it has across its trials (e.g.
#              "A", "B" or "A + B" for a two-level column), and every stratum
#              keeps its original number of clusters in each replicate. Use it
#              when group sizes were fixed by design.
#
#   response_transform
#              NULL or a function applied to the aggregated values before they
#              replace the model's response column. Needed when that column was
#              rescaled in the data (e.g. stored as median / 10), not when the
#              formula does the rescaling. If the response is a non-negative
#              quantity built from a variable that can be negative (e.g. an
#              increase defined from a [-10, 10] difference), clip it here, e.g.
#              function(x) pmax(x, 0) / 10: resampled panels can produce
#              negative medians even when the original data have none.
#
#   newdata    Data frame of raw predictor values: the deployed function's
#              required inputs (attr(deployed, "free_vars")). The deployment's
#              constants are applied. nl_mean_model: the predictor's columns and
#              the linear terms' variables, except those in average_over.
#              Default: the model's stimulus-level data.
#
#   B          Number of bootstrap replicates (default 2000). Percentile limits
#              with B below ~1000 are imprecise; use small B only for testing.
#
#   level      Coverage of the confidence and prediction intervals (0.95).
#
#   prediction_intervals
#              TRUE to also compute prediction intervals for a NEW stimulus-level
#              value (a panel aggregate like those fitted): glmmTMB ordbeta, beta
#              or gaussian models without random effects. The dispersion is
#              evaluated with the deployment's constants (a factor fixed at a
#              contrast code is averaged on the log-dispersion scale). Not
#              available for nl_mean_model fits (least squares: no response
#              distribution).
#
#   pi_draws   Draws per replicate per newdata row for the prediction intervals
#              (default 10); pooled over replicates. Memory: about
#              nrow(newdata) * B * pi_draws * 8 bytes.
#
#   parallel   TRUE to use future.apply::future_lapply() with the current
#              future::plan(), e.g. future::plan(future::multisession, workers = 6).
#              All random numbers are drawn in the main session, so results do
#              not depend on the plan or the number of workers.
#
#   seed       NULL (use the current random-number stream) or a number (the run
#              is reproducible and the global RNG state is restored afterwards).
#
#   back_transform
#              TRUE (default): predictions are returned on the scale of the
#              aggregated trial response (e.g. the median rating), by inverting
#              g(x) = formula LHS evaluated on response_transform(x). g is
#              examined over the trial response's range: flat ends (clipping)
#              are allowed and reported; an affine g is inverted exactly (expected
#              values carry over); a monotone NON-LINEAR g is inverted
#              numerically and flagged (limits are exact, but the estimate is
#              then the back-transformed mean, not the mean on that scale); a
#              non-monotone g is not inverted. FALSE: model's response scale.
#
#   jitter_rows, jitter_step, jitter_bw, recentre
#              Smoothed bootstrap for responses on a discrete grid (e.g. integer
#              ratings), whose medians stick and jump under plain resampling so
#              the bootstrap misstates their variability and bias. jitter_rows:
#              NULL (default, off), TRUE (all rows), a logical vector (one per
#              trial row) or the name of a logical column marking the
#              discrete-scale trials (e.g. one experiment's). jitter_step: grid step
#              (1 for integer ratings). jitter_bw: jitter SD as a fraction of the
#              step (0.25). In each replicate the marked resampled values are
#              shrunk towards their stimulus's original aggregate by
#              1 / sqrt(1 + sigma^2 / var) and Gaussian jitter is added. recentre
#              ("mean", default, or TRUE; "median"; "none" or FALSE): each
#              affected stimulus's replicate aggregates are then shifted so their
#              mean (or median) equals its original aggregate. "mean" suits a
#              refit (fits respond to the average of their data, and regrid
#              preserves means, not medians); "median" matches the measurement-
#              data function, whose target is a percentile interval for a single
#              median. regrid (NULL; TRUE = jitter_step / 2, for stat =
#              "median"; or a grid step such as 0.5 for medians of integer
#              ratings; checked: the original aggregates of the smoothed stimuli
#              must lie on that grid): the
#              affected stimuli's replicate aggregates are then rounded
#              stochastically (mean-preserving) back onto that grid, so they take
#              the same values real aggregates take (including exact 0s after
#              clipping). Without it, smoothing turns exact grid values into a
#              continuum (e.g. tiny positive values instead of exact 0s), which
#              a model with a separate 0/1 component, like ordbeta, reacts to. Applied
#              before response_transform; point estimates are unchanged. Same
#              procedure as bias_corrected_jitter_median() for the measurement
#              data, applied at the stimulus level.
#
#   interval   "percentile" (default) or "bc": bias-corrected percentile
#              (Efron), which shifts the quantiles by z0 = qnorm(p_below) to
#              allow for a replicate distribution that is off-centre relative to
#              the estimate (e.g. an estimator pulled by a floor). BC uses more
#              extreme quantiles: use B >= 2000. Applies to the confidence
#              intervals (predictions and coefficients), not to the prediction
#              intervals.
#              "bca": bias-corrected and accelerated (Efron 1987; DiCiccio &
#              Efron 1996): BC plus an acceleration a per quantity, which allows
#              for a standard error that changes with the parameter's value.
#              a comes from a jackknife: the model is refitted once per cluster
#              with that cluster's trials left out (unsmoothed aggregates, then
#              response_transform), i.e. n_clusters extra fits. resample =
#              "clusters" only. Limits are NA where 1 - a (z0 + z) <= 0. The
#              jackknife fits are stored ($replicates$jackknife), so predict()
#              gives BCa intervals for any newdata.
#
#   pi_dispersion
#              "original" (default): prediction-interval draws use the original
#              fit's dispersion, with the replicates supplying the uncertainty in
#              eta and the cutpoints. "replicate": each replicate's own
#              dispersion. Re-aggregated replicates carry a second dose of panel
#              noise, so their dispersion is biased towards more spread and
#              "replicate" overstates the prediction intervals.
#
#   max_fail   Largest acceptable share of failed replicates (default 0.05). Above
#              it a warning is issued; above 4 x max_fail the function stops,
#              because failures can depend on the resampled data, so the
#              survivors may not represent the bootstrap distribution.
#              Replicates without a positive-definite Hessian are NOT failures:
#              they are kept and counted (with an unidentified ordbeta cutpoint,
#              e.g. psi2 when there are no 1s, almost all replicates are like that).
#
#   allow_fixed_weights
#              FALSE (default): models with weights are refused, because the
#              weights are kept from the stimulus-level data, not recomputed per
#              replicate. TRUE only for fixed design weights.
#
#   resample   "clusters" (default): resample clusters (participants) only; the
#              stimuli are fixed. "crossed": also resample the model's stimulus
#              rows with replacement, independently of the clusters, in each
#              replicate (the pigeonhole bootstrap for crossed designs; Owen 2007,
#              Ann. Appl. Stat. 1, 386-411). See INTERPRETATION.
#
#   stimulus_strata
#              resample = "crossed" only. NULL (default) or column name(s) in the
#              model's stimulus-level data; stimulus rows are resampled within
#              these strata, each keeping its original number of rows. Use it for
#              stimulus sets fixed by design (e.g. the column identifying the
#              experiment): without it a replicate can lose a whole group's
#              stimuli (its factor level), and such refits fail.
#
#   average_over
#              nl_mean_model only (a deployed nl model takes it from its
#              constants). NULL (default) or variable(s) of the model's
#              linear terms whose model-matrix columns are set to 0 in the
#              predictions (with sum-to-zero contrasts: the average over their
#              levels on the z scale; the counterpart of deploying a glmmTMB
#              model with a sum-coded factor at 0). newdata then need not
#              contain them.
#
#   verbose    Print progress and the summary.
#
# VALUE (class "boot_mean_model")
#   $predictions    newdata identifiers and predictors, estimate (E[y] from the
#                   original fit), bias (mean of replicates - estimate), p_below
#                   (share of replicates below the estimate; 0.5 = centred), lower and
#                   upper confidence limits, and pi_lower / pi_upper if requested.
#                   The 'by' columns and the newdata inputs identify the rows.
#                   On the aggregated trial response's scale (see back_transform).
#   $coef_model     model coefficients (plus ordbeta cutpoints psi1/psi2 and, with
#                   prediction intervals, dispersion coefficients): estimate,
#                   se (the standard error that goes with the reported interval:
#                   the bootstrap SE, or the model's SE on Wald rows), bootstrap
#                   SE, bootstrap bias, p_below (these three always describe the
#                   bootstrap replicates), limits (percentile, BC or BCa, as set
#                   by interval), ci, notes. For tables: estimate, se, lower,
#                   upper, ci.
#                   Column ci: how the interval was obtained ("bootstrap"; "Wald"
#                   for an ordbeta cutpoint whose replicates sit almost entirely
#                   (all but less than (1 - level)/2) on one side of the
#                   estimate: resampling clusters changes the count of exact 0s
#                   or 1s that sets it, so no bootstrap interval is usable and the
#                   model's Wald interval from its sdreport replaces it, with a
#                   note; "fixed" for a mapped cutpoint; "none" if neither works).
#   $coef_equation  every constant of the deployed (printed) equation: the linear-
#                   predictor coefficients in raw units, constants absorbed,
#                   unsimplified, on the eta scale (NOT sign-reversed for logit),
#                   and for ordbeta the cutpoints psi1 (and psi2 unless the
#                   deployment dropped the P1 terms), which the deployment leaves
#                   unchanged (same values and limits as in $coef_model). With
#                   notes as in $coef_model. nl_mean_model fits: the constants of
#                   the equation predictions use, in deploy_mean_model()'s printed
#                   order (z_intercept, z_slope, nu, linear terms, predictor
#                   parameters, fixed ones noted), on the z scale (NOT
#                   sign-reversed; the printout uses L = -z). From an nl
#                   deployment: its constants absorbed and factor columns
#                   expanded into level terms ("linear: ..."), as printed (needs
#                   deploy_mean_model.R). From an nl_mean_model: its own linear
#                   coefficients (c_...), minus those average_over sets to 0.
#                   NULL if it cannot be built: the reason is in
#                   $checks$equation_unavailable.
#   $replicates     matrices of replicate coefficients, cutpoints, dispersion
#                   coefficients, eta and E (rows = newdata, cols = replicates);
#                   $jackknife (interval = "bca"): the leave-one-cluster-out
#                   coefficients (and cutpoints), clusters left out, failures.
#   $failures       discarded replicates by reason, warnings raised during refits,
#                   usable replicates without a positive-definite Hessian
#                   (glmmTMB) or without reported convergence (nl_mean_model).
#   $settings, $checks
#
# -----------------------------------------------------------------------------
# HOW IT WORKS
#   One replicate: resample clusters with replacement (within strata); recompute
#   the stimulus-level median/mean (NAs removed) and put it, after
#   response_transform, in place of the model's response column in the model's
#   own stimulus-level data (nothing else changes: predictors, centring, factor
#   contrasts); with resample = "crossed", the stimulus rows the model used are
#   then resampled with replacement (within stimulus_strata), a row drawn twice
#   appearing twice with the same aggregate; refit with the model's original call (formula, family, start,
#   map, dispformula, control, ...); keep the conditional-model coefficients
#   (and ordbeta cutpoints; dispersion coefficients for prediction intervals).
#   nl_mean_model: refit with nl_mean_refit(global = FALSE), a bounded local
#   polish from the full-data estimates, and keep all parameters; E[y] for
#   newdata is the model's mean function at each replicate's parameters (no
#   design-matrix checks apply).
#
#   Predictions use the DEPLOYED path (un-scaling, constants, contrast codes,
#   frozen data-dependent terms) through a design matrix built once from
#   deploy_mean_model()'s own evaluator, one unit coefficient vector per column;
#   eta for a replicate is X_new %*% beta_b, exactly what the deployed function
#   computes with beta_b. E[y] uses the full mean map with each replicate's own
#   cutpoints (ordbeta: E = P1 + (P(y > 0) - P1) * mu). Coefficients are the
#   unsimplified estimates (the printed equation's rounded ratios do not enter).
#
#   Prediction intervals pool draws from each replicate's fitted distribution
#   (a single-uniform ordbeta sampler, so P(y = 1) = P1 exactly), so they include
#   parameter uncertainty and the spread of new stimulus-level values.
#
# CHECKS (the function STOPS rather than continue silently)
#   * aggregating the ORIGINAL trial data must reproduce the model's response
#     column exactly (suggests a multiplier when the two differ by a constant);
#   * before any refitting, every replicate's response, as the model sees it
#     (formula LHS), must lie in the family's support;
#   * the training design matrix must reproduce the model's own linear predictor,
#     and the prediction design matrix the deployed function's;
#   * refused: offsets, zero-inflation, weights (unless allow_fixed_weights),
#     non-numeric responses, missing values in 'by'/'strata' columns, partial
#     jitter_rows within a stimulus, non-vectorised response_transform,
#     non-finite back-transformed values, failures above 4 x max_fail.
#   Per replicate (discarded and counted, never silently): fit errors,
#   non-convergence, changed coefficient names, non-finite coefficients, and a
#   refit design matrix (glmmTMB) / linear predictor (glmgee) that differs from
#   the precomputed one on the rows used.
#   Reported: trial rows that match no stimulus row (and clusters with none,
#   which are dropped from the resampling pool), failures above max_fail,
#   replicates without a positive-definite Hessian (kept), estimates whose
#   replicate distribution is off-centre (share of replicates below the estimate
#   outside 0.4-0.6; percentile limits are then shifted), unidentified ordbeta
#   cutpoints, small B. The 0.4-0.6 band is a fixed reporting threshold
#   (a flag only; the limits are computed the same way regardless).
#
# INTERPRETATION
#   * Confidence intervals: uncertainty from resampling clusters (participants),
#     CONDITIONAL on the stimulus set (stimuli and their predictor values are
#     fixed), for the model as specified (the cluster bootstrap does not assume
#     the model is correct; the intervals cover its best-fitting parameters).
#     Same target as a participant-clustered GEE; not generalisation to new stimuli.
#   * resample = "crossed": uncertainty from resampling both participants and
#     stimuli, i.e. a repeat of the study with a new panel AND a new set of
#     comparable stimuli (from the same design strata). Wider than "clusters";
#     still a confidence interval for the curve, so narrower than the prediction
#     intervals. Owen (2007) shows the pigeonhole bootstrap variance tends to be
#     somewhat conservative (too large). Formula terms that depend on the data
#     (e.g. scale(), poly()) would change with the resampled stimuli; the
#     per-replicate design check discards such refits, so a high failure count
#     with "design does not match" means the formula needs fixed constants.
#   * Predictions are fixed-effects predictions (random effects set to 0), as in
#     the deployed function; for a non-identity link this is not the average
#     over the random-effects distribution.
#   * Prediction intervals are for a new stimulus-level aggregate (a panel like
#     those fitted), not individual responses. They rely on the model's response
#     distribution and so inherit any misfit: report their empirical coverage.
#     With pi_dispersion = "original" they include the replicates' uncertainty in
#     eta and the cutpoints but NOT in the dispersion (deliberate; see above).
#   * Smoothing (jitter, shrinkage), recentring and regridding are approximations
#     (the shrinkage factor is a heuristic carried over from the measurement-data
#     procedure); BC adjusts the interval limits, not the point estimate, and
#     acts on the (possibly smoothed) bootstrap distribution. Calibration by
#     simulation has not been done.
#
# LIMITATIONS
#   Percentile or BC intervals (no BCa). Single-column responses only (no
#   cbind()). Zero-inflated and brms models, models with offsets, and (unless
#   allow_fixed_weights) weighted models are refused. The glmgee convergence
#   check uses fit$converged if present (not verified for all glmtoolbox
#   versions). The back-transform inspects the transform on a grid: suitable for
#   smooth transforms and clipping, not a general mathematical inverse.
#
# Written without an R runtime. Earlier versions have been run; the changes in
# this version have not: try them on a small case (small B / k) first.
#
# EXAMPLES (column and object names are placeholders)
#   source("deploy_mean_model.R"); source("boot_mean_model.R")
#   dep <- deploy_mean_model(m1, Group = 0,
#                            centred_vars = list(LevelScl = "Level"))
#   future::plan(future::multisession, workers = 6)
#   bt <- boot_mean_model(dep, trial_data = trials, cluster = "PersonID",
#                         response = "rating", stat = "median", by = "StimID",
#                         strata = "Group",
#                         response_transform = function(x) pmax(x, 0) / 10,
#                         B = 2000, seed = 1, prediction_intervals = TRUE,
#                         parallel = TRUE)
#   bt; bt$predictions; bt$coef_model; bt$coef_equation
#
#   # non-linear mean model (nl_mean_model.R sourced; m_nl fitted with
#   # linear = ~ ... + Group, Group sum-coded):
#   bt_nl <- boot_mean_model(m_nl, trial_data = trials, cluster = "PersonID",
#                            response = "rating", stat = "median", by = "StimID",
#                            strata = "Group", average_over = "Group",
#                            B = 2000, seed = 1, parallel = TRUE)
#   predict(bt_nl, newdata = grid, model = m_nl)       # averaged over Group
#   predict(bt_nl, newdata = grid_g, model = m_nl, target = "original")  # Group in grid_g
#
# -----------------------------------------------------------------------------
# PREDICTIONS FROM AN EXISTING RUN: predict(bt, newdata, model, ...)
#   predict(object, newdata = NULL, model, target = c("deployed", "original"),
#           level = NULL, interval = NULL, prediction_intervals = FALSE,
#           pi_draws = NULL, pi_dispersion = NULL, seed = NULL,
#           marginal_over = NULL, marginal_data = NULL)
#
#   Predictions with intervals for ANY newdata (stimuli, a counterfactual grid)
#   from the replicates stored in a boot_mean_model() result, with no refitting.
#   Each replicate's coefficients (and cutpoints) give E[y] at every newdata
#   row; the limits are taken across replicates, as in boot_mean_model(). The
#   resampling never depends on newdata, so the result is identical to
#   re-running boot_mean_model() with the same seed and settings and this
#   newdata (prediction-interval draws aside, which are random).
#
#   object    A boot_mean_model() result (v11+; v16+ for nl_mean_model runs).
#   newdata   Data frame of raw predictor values. NULL (default): the stimulus
#             rows the model was fitted to.
#             target = "deployed": the deployed function's inputs
#               (attr(deployed, "free_vars")); the deployment's constants are
#               applied (e.g. a sum-coded factor at 0), as in boot_mean_model().
#             target = "original": every variable of the original model in raw
#               units, including those the deployment fixes (e.g. a group factor, as
#               one of its levels): the original model's curve at those values,
#               e.g. for one group.
#   model     The deploy_mean_model() object the run was made from; it carries
#             the original model (attr(, "model")) and the deployment, so it
#             serves both targets. The run stores replicate coefficients but
#             neither of these. Checked against the run: same coefficients and
#             constants. For an nl_mean_model run: that model; "deployed" then
#             applies the run's average_over, "original" none (newdata must
#             contain every linear-term variable). For a run from an nl
#             deployment: that deployment (or the nl_mean_model, "original"
#             only). No prediction intervals.
#   target    "deployed" (default): the deployed function; "original": the
#             original model without the deployment's constants; see newdata.
#             For models with random effects, "original" is population-level
#             (random effects 0).
#   level, interval
#             NULL: as in the run. Otherwise a new level / "percentile" / "bc" /
#             "bca" (the last only for runs made with interval = "bca").
#   prediction_intervals
#             TRUE to add pi_lower / pi_upper (glmmTMB ordbeta, beta, gaussian;
#             no random effects). With pi_dispersion = "original" (the run's
#             default) this works even if the run had no prediction intervals;
#             "replicate" needs the run's stored replicate dispersion.
#   pi_draws, pi_dispersion
#             NULL: as in the run (pi_draws 10 if the run had none).
#   seed      For the prediction-interval draws only (RNG state restored).
#   marginal_over
#             NULL, or input variable(s) to average over (as marginaleffects does
#             with empirical counterfactual grids): each newdata row is
#             predicted at every combination of these variables that occurs in
#             marginal_data, and the predictions are averaged, weighted by how
#             often each combination occurs. The average is on the response
#             (back-transformed) scale and is taken for the estimate and for
#             every replicate, so the limits are those of the averaged
#             quantity. The joint distribution is used (only combinations that
#             occur, at their observed shares), not the product of the separate
#             distributions. newdata's own columns of these variables, if any,
#             are ignored (noted in print). A variable the deployment fixes
#             (e.g. a sum-coded factor at 0) cannot be averaged with target =
#             "deployed": use target = "original", which then needs no constant
#             for it. No prediction intervals. Size: rows x combinations x
#             replicates values are held in memory.
#   marginal_data
#             Data frame giving the distribution. NULL (default): the stimulus
#             rows the model was fitted to (each stimulus counts once). Give
#             trial-level data to weight combinations by number of ratings.
#             Rows with missing values in marginal_over are dropped.
#
#   VALUE (class "boot_mean_predictions")
#     $predictions  newdata's identifying columns, then estimate (original fit),
#                   bias, p_below, lower, upper (and pi_lower, pi_upper), on the
#                   run's back-transformed scale; outside_range names any numeric
#                   input outside the range of the model's data (extrapolation:
#                   intervals there reflect parameter uncertainty only, under
#                   the model's assumed form).
#     $replicates   E (back-transformed; rows = newdata, cols = replicates) and
#                   eta (NULL for nl runs): for contrasts between rows (e.g.
#                   group A minus group B at the same predictor values), computed
#                   replicate by replicate; see the examples.
#                   E_jack: the jackknife fits' E (BCa runs), likewise.
#                   With marginal_over: one row per newdata row, averaged.
#     $settings, $checks (design check against the deployed function, or
#                   against glmmTMB's own linear predictor for target
#                   "original"; skipped (NA) if the deployment froze
#                   data-dependent terms, which glmmTMB would recompute).
#
#   EXAMPLES
#     # 1. stimuli, each at its own group level (model curve, not the deployment)
#     p_stim <- predict(bt, newdata = stim, model = dep, target = "original")
#
#     # 2. a sweep over one predictor through the deployed equation, others fixed
#     grid <- data.frame(Level = seq(-10, 20, by = 0.5),
#                        Events = 10,
#                        Tonality = median(stim$Tonality))
#     # ... one column per name in attr(dep, "free_vars")
#     p_grid <- predict(bt, newdata = grid, model = dep)
#     ggplot2::ggplot(p_grid$predictions, ggplot2::aes(Level, estimate)) +
#       ggplot2::geom_ribbon(ggplot2::aes(ymin = lower, ymax = upper), alpha = 0.3) +
#       ggplot2::geom_line()
#
#     # 3. the same sweep for each group, and their difference with an interval
#     grid_e <- rbind(cbind(grid, Group = "A"), cbind(grid, Group = "B"))
#     p_e <- predict(bt, newdata = grid_e, model = dep, target = "original")
#     n <- nrow(grid)
#     D <- p_e$replicates$E[1:n, ] - p_e$replicates$E[n + 1:n, ]      # replicate by replicate
#     diff_e <- data.frame(grid,
#                          estimate = p_e$predictions$estimate[1:n] - p_e$predictions$estimate[n + 1:n],
#                          lower = apply(D, 1, quantile, 0.025, na.rm = TRUE),
#                          upper = apply(D, 1, quantile, 0.975, na.rm = TRUE))
#
#     # 4. a sweep through the original model, averaged over the empirical mix of
#     #    group, venue and source type (each stimulus counts once)
#     p_m <- predict(bt, newdata = grid, model = dep, target = "original",
#                    marginal_over = c("Group", "Venue", "Source"))
#     p_m$settings$marginal_weights      # the combinations and their weights
#
#     # check: identical to a re-run with newdata (same seed and settings)
#     # bt2 <- boot_mean_model(dep, ..., newdata = grid, seed = 1)
#     # all.equal(bt2$predictions$lower, p_grid$predictions$lower)
#
# CHANGE LOG
#   v16.7: coef_model and coef_equation gain se, the standard error matching
#        each row's interval (model SE on Wald rows).
#   v16.6: ordbeta cutpoints whose replicates sit almost entirely on one side of
#        the estimate get the model's Wald interval (column ci, with a note) in
#        coef_model and coef_equation.
#   v16.5: coef_equation for nl_mean_model runs (it was always NULL): the
#        equation constants with intervals, as deploy_mean_model() v18
#        prints them for a deployment. If the table cannot be built, the
#        reason is kept in $checks$equation_unavailable and printed.
#   v16.4: coef_equation also lists the ordbeta cutpoints in the printed
#        equation, and has a note column (as coef_model).
#   v16.3: interval = "bca" (jackknife acceleration over clusters), in the run,
#        predict() and marginal predictions.
#   v16.2: predict(): marginal_over / marginal_data (predictions averaged over
#        the empirical joint distribution of some inputs, replicate by
#        replicate); unknown arguments now stop instead of being ignored.
#   v16.1: nl deployments (deploy_mean_model() v18) accepted: their
#        constants are applied to newdata (needs nl_mean_model.R v6.1).
#   v16: nl_mean_model fits (fit_nl_mean()) accepted, with average_over; their
#        replicates are local refits (non-converged ones kept and counted;
#        changed parameter names discarded); predict() handles their runs.
#        Placeholder names in the examples.
#   v15: predict() method for boot_mean_model results: predictions and intervals
#        for any newdata, deployed function or original model, from the stored
#        replicates (no refitting).
#   v14: resample = "crossed" (participants and stimuli, pigeonhole bootstrap)
#        with stimulus_strata. The worker now receives the replicate's stimulus
#        rows with its response; the per-replicate design check maps the refit's
#        rows back to the original stimulus rows.
#   v13: regrid = TRUE (= jitter_step / 2, medians only); regrid is checked
#        against the original aggregates (must lie on its grid; warning if finer
#        than jitter_step / 2; note if the whole-step grid fits).
#   v12: recentre now defaults to "mean" (TRUE = "mean").
#   v11: response to the third-party review. Stops for: zero-inflated glmmTMB
#        models; weights (unless allow_fixed_weights = TRUE); a non-numeric
#        (e.g. factor) response; missing values in 'by' or 'strata' columns; a
#        stimulus whose trials are only partly marked by jitter_rows; a
#        non-vectorised response_transform; non-finite back-transformed values;
#        zero-row newdata; failures above 4 x max_fail (warning above max_fail).
#        Clusters with no matching trials are dropped from the resampling pool.
#        Offsets also detected from the terms. Scalar argument validation.
#        glmgee: fit$converged checked if present. Interpretation notes added.
#   v10: interval = "bc" (bias-corrected percentile). pi_dispersion: prediction
#        intervals now use the original fit's dispersion by default. p_below
#        counts ties as half. Fixed (since v6): confidence limits were swapped
#        for a decreasing back-transform although they are taken from the
#        back-transformed replicates (already ordered); PI limits, which are
#        back-transformed quantiles, still swap correctly.
#   v9: regrid: mean-preserving stochastic rounding of smoothed replicate
#       aggregates back onto the real aggregates' grid (smoothing alone gave
#       fewer exact 0s and spurious tiny values, which shifted ordbeta's psi1,
#       dispersion and slope in the refits).
#   v8: back-transform: the clip kink no longer makes an affine transform
#       look non-linear (flat-end points excluded from the linearity test).
#       recentre = "median" (default; TRUE), "mean" or "none" (FALSE).
#       Replicate stimulus responses stored ($replicates$response_raw,
#       $replicates$response_original). New p_below columns (share of
#       replicates below the estimate); off-centre flags now use p_below
#       (outside 0.4-0.6) instead of mean bias / SE.
#   v7: optional smoothed bootstrap for discrete-scale responses (jitter_rows,
#       jitter_step, jitter_bw, recentre), mirroring the measurement-data
#       bias_corrected_jitter_median(). Replicate responses are now built in the
#       main session (all random numbers there); workers only refit.
#   v6: response_factor support removed (dropped from deploy_mean_model());
#       predictions are instead back-transformed by inverting response_transform
#       (and any transform in the formula LHS): affine exactly, monotone
#       non-linear numerically and flagged, non-monotone not at all. New
#       argument back_transform.
#   v5: documentation block; checks that deploy_mean_model.R is loaded, that
#       pi_draws is valid and that the model has no offset; reports unmatched
#       trial rows/clusters, model weights, bootstrap bias (new boot_bias /
#       bias columns, flagged when > 0.25 SE), unidentified ordbeta cutpoints and
#       small B; predictions now include the 'by' identifier columns.
#   v4: the refit call is passed to the worker wrapped in a list (a bare call
#       object passed through do.call() was evaluated when first used).
#   v3: the refit call carries the resampled data frame itself, not a symbol
#       (glmmTMB evaluates its model frame in environment(formula)).
#   v2: every replicate's response is checked against the family's support
#       before any refitting.
# =============================================================================

boot_mean_model <- function(deployed, trial_data, cluster, response,
                            stat = c("median", "mean"),
                            by = NULL,
                            strata = NULL,
                            response_transform = NULL,
                            newdata = NULL,
                            B = 2000L,
                            level = 0.95,
                            prediction_intervals = FALSE,
                            pi_draws = 10L,
                            parallel = FALSE,
                            seed = NULL,
                            back_transform = TRUE,
                            jitter_rows = NULL,
                            jitter_step = 1,
                            jitter_bw = 0.25,
                            recentre = c("mean", "median", "none"),
                            regrid = NULL,
                            interval = c("percentile", "bc", "bca"),
                            pi_dispersion = c("original", "replicate"),
                            max_fail = 0.05,
                            allow_fixed_weights = FALSE,
                            resample = c("clusters", "crossed"),
                            stimulus_strata = NULL,
                            average_over = NULL,
                            verbose = TRUE) {
  
  # an nl deployment (deploy_mean_model() v18) carries the nl_mean_model and its constants:
  # factors at 0 -> average_over; factors at a level / numeric linear-term variables at a value
  dep_nl <- inherits(deployed, "deployed_nl_mean_model")
  is_nl <- dep_nl || inherits(deployed, "nl_mean_model")
  nl_lvc <- list(); nl_nmc <- list()
  if (dep_nl) {
    if (!is.null(average_over)) stop("For a deployed nl model the averaging comes from the deployment (a factor constant of 0): do not give average_over.", call. = FALSE)
    ni <- attr(deployed, "nl_info")
    if (is.null(ni) || !inherits(attr(deployed, "model"), "nl_mean_model")) {
      stop("The nl deployment lacks attr(, \"nl_info\") or attr(, \"model\"): re-run deploy_mean_model() (v18+).", call. = FALSE)
    }
    if (length(ni$average_over) > 0) average_over <- ni$average_over
    nl_lvc <- ni$level_constants; nl_nmc <- ni$numeric_constants
  }
  if (!is.null(average_over) && !is_nl) stop("average_over applies to nl_mean_model objects only (glmmTMB models: deploy them).", call. = FALSE)
  if (is_nl) {
    # ---- non-linear mean model (nl_mean_model.R v5+) ----------------------------
    nl_fns <- c("fit_nl_mean", "nl_mean_refit", "predict.nl_mean_model", ".nl_linear_matrix", ".nl_sigmoid",
                ".nl_predictor", ".nl_mean", ".nl_check_average", ".nl_apply_constants")
    miss_fn <- nl_fns[!vapply(nl_fns, exists, logical(1), mode = "function")]
    if (length(miss_fn) > 0) stop("Source nl_mean_model.R (v6.1+) first; missing: ", paste(miss_fn, collapse = ", "), call. = FALSE)
    model <- if (dep_nl) attr(deployed, "model") else deployed
    cls <- "nl"
    spec <- NULL; scaling <- list(); numeric_codes <- list(); constants_levels <- list(); constants_model <- list()
    inv_link <- NULL; fam <- NA_character_; ordb <- FALSE; psi0 <- NULL
    cf0 <- model$coefficients
    cf_names <- names(cf0)
  } else {
    
    # ---- deploy_mean_model.R must be loaded ------------------------------------
    internals <- c(".eval_eta", ".eval_eta_codes", ".apply_scaling", ".ensure_raw_columns", ".aligned_rows",
                   ".code_weights", ".contrast_matrix", ".build_column_map", ".reduce_columns",
                   ".expand_affine_pieces", ".unscale_reduced", ".format_piece_display", ".get_inverse_link")
    miss_int <- internals[!vapply(internals, exists, logical(1), mode = "function")]
    if (length(miss_int) > 0 || !exists(".DATA_SUMMARY_FNS")) {
      stop("Source deploy_mean_model.R (v17+) before using boot_mean_model(); missing: ",
           paste(c(miss_int, if (!exists(".DATA_SUMMARY_FNS")) ".DATA_SUMMARY_FNS"), collapse = ", "), call. = FALSE)
    }
    
    # ---- Inputs from the deployed object -------------------------------------
    if (!inherits(deployed, "deployed_mean_model")) stop("'deployed' must be an object returned by deploy_mean_model().", call. = FALSE)
    model <- attr(deployed, "model")
    if (is.null(model)) stop("The deployed object has no attr(, \"model\"): re-run deploy_mean_model() (v17 or later).", call. = FALSE)
    cls <- if (inherits(model, "glmmTMB")) "glmmTMB" else if (inherits(model, "glmgee")) "glmgee" else if (inherits(model, "brmsfit")) "brmsfit" else class(model)[1]
    if (cls == "brmsfit") {
      stop("brms models are not supported: refitting a Bayesian model thousands of times is impractical, and its posterior already provides uncertainty intervals.", call. = FALSE)
    }
    if (!cls %in% c("glmmTMB", "glmgee")) stop(sprintf("Models of class '%s' are not supported (glmmTMB, glmgee).", cls), call. = FALSE)
    if (cls == "glmmTMB" && length(tryCatch(glmmTMB::fixef(model)$zi, error = function(e) NULL)) > 0) {
      stop("Zero-inflated models are not supported: E[y] and the prediction draws would need the zero-inflation component.", call. = FALSE)
    }
    
    env <- environment(deployed)
    needed <- c("spec", "scaling", "numeric_codes", "constants_levels", "constants_model", "eta_with_constants")
    miss <- needed[!vapply(needed, exists, logical(1), envir = env, inherits = FALSE)]
    if (length(miss) > 0) {
      stop(sprintf("The deployed function's environment lacks: %s. Re-run deploy_mean_model() with the current version.", paste(miss, collapse = ", ")), call. = FALSE)
    }
    spec <- env$spec                       # frozen spec (data-dependent terms fixed)
    scaling <- env$scaling
    numeric_codes <- env$numeric_codes
    constants_levels <- env$constants_levels
    constants_model <- env$constants_model
    inv_link <- .get_inverse_link(spec$link)
    fam <- if (cls == "glmmTMB") spec$family_name else NA_character_
    ordb <- identical(fam, "ordbeta")
    psi0 <- if (ordb) spec$mean_info$psi else NULL
    cf0 <- spec$coefficients               # names as in the frozen spec; order = model order
    cf_names <- if (cls == "glmmTMB") names(glmmTMB::fixef(model)$cond) else rownames(model[["coefficients"]])
    if (length(cf_names) != length(cf0)) stop("Coefficient count differs between the model and the deployed spec.", call. = FALSE)
  }   # end of deployed glmmTMB/glmgee inputs
  
  stat_fn <- if (is.function(stat)) stat else switch(match.arg(stat), median = stats::median, mean = mean)
  stat_label <- if (is.function(stat)) "user function" else match.arg(stat)
  if (!is.null(response_transform) && !is.function(response_transform)) stop("response_transform must be a function or NULL.", call. = FALSE)
  .scalar_num <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!.scalar_num(B) || B < 2 || B != round(B)) stop("B must be a single whole number >= 2.", call. = FALSE)
  B <- as.integer(B)
  if (!.scalar_num(level) || !(level > 0 && level < 1)) stop("level must be a single number between 0 and 1.", call. = FALSE)
  if (!.scalar_num(max_fail) || max_fail < 0 || max_fail >= 1) stop("max_fail must be a single number in [0, 1).", call. = FALSE)
  if (!(is.numeric(jitter_step) && length(jitter_step) == 1L && jitter_step > 0)) stop("jitter_step must be a positive number.", call. = FALSE)
  if (!(is.numeric(jitter_bw) && length(jitter_bw) == 1L && jitter_bw > 0)) stop("jitter_bw must be a positive number.", call. = FALSE)
  if (isFALSE(regrid)) regrid <- NULL
  if (isTRUE(regrid)) {
    if (!identical(stat_label, "median")) {
      stop("regrid = TRUE (= jitter_step / 2, the grid of medians of step-spaced data) is only defined for stat = \"median\"; give a number instead.", call. = FALSE)
    }
    regrid <- jitter_step / 2
  }
  if (!is.null(regrid) && !(is.numeric(regrid) && length(regrid) == 1L && is.finite(regrid) && regrid > 0)) {
    stop("regrid must be NULL, TRUE or a positive number.", call. = FALSE)
  }
  interval <- match.arg(interval)
  resample <- match.arg(resample)
  if (interval == "bca" && resample != "clusters") {
    stop("interval = \"bca\" needs resample = \"clusters\": its acceleration comes from a leave-one-cluster-out jackknife, which has no standard counterpart for crossed resampling.", call. = FALSE)
  }
  pi_dispersion <- match.arg(pi_dispersion)
  recentre <- if (isTRUE(recentre)) "mean" else if (isFALSE(recentre)) "none" else match.arg(recentre)
  if (prediction_intervals && (!.scalar_num(pi_draws) || pi_draws < 1 || pi_draws != round(pi_draws))) {
    stop("pi_draws must be a single positive whole number.", call. = FALSE)
  }
  pi_draws <- as.integer(pi_draws)
  probs <- c((1 - level) / 2, 1 - (1 - level) / 2)
  
  # ---- Stimulus-level data and the response column ------------------------
  if (is_nl) {
    if (isTRUE(prediction_intervals)) {
      stop("Prediction intervals are not available for nl_mean_model fits (least squares: no response distribution to draw from).", call. = FALSE)
    }
    stim <- model$data
    rownames(stim) <- NULL
    idx0 <- model$rows
    target <- model$spec$response
    lhs <- as.name(target)
    env_eval <- globalenv()
  } else {
    if (!isTRUE(spec$data_is_raw) || !is.data.frame(spec$data)) {
      stop("The model's stimulus-level data (with raw columns) could not be recovered by deploy_mean_model().", call. = FALSE)
    }
    stim_orig <- spec$data
    idx0 <- .aligned_rows(spec)             # rows of the ORIGINAL data used by the model (before renaming rows)
    stim <- .ensure_raw_columns(stim_orig, scaling)
    rownames(stim) <- NULL
    
    f_full <- if (cls == "glmmTMB") stats::formula(model) else stats::formula(model[["terms"]])
    target <- all.vars(f_full[[2]])
    if (length(target) != 1L) {
      stop(sprintf("The model's response (%s) uses %d data columns; only a single response column is supported.",
                   paste(deparse(f_full[[2]]), collapse = ""), length(target)), call. = FALSE)
    }
    if (!target %in% names(stim)) stop(sprintf("Response column '%s' is not in the model's stimulus-level data.", target), call. = FALSE)
    lhs <- f_full[[2]]
    env_eval <- tryCatch(environment(f_full), error = function(e) NULL)
    if (!is.environment(env_eval)) env_eval <- globalenv()
  }   # end of deployed-model stimulus data
  
  # ---- Trial-level data ----------------------------------------------------
  trial_data <- as.data.frame(trial_data)
  model_vars <- if (is_nl) unique(c(model$spec$vars, if (!is.null(model$spec$lin_info)) all.vars(model$spec$lin_info$terms)))
  else all.vars(stats::formula(spec$terms))
  if (is.null(by)) {
    by <- unique(vapply(model_vars, function(v) if (v %in% names(scaling)) scaling[[v]]$raw_name else v, character(1)))
    by_source <- "the model's predictor variables (raw names for centred/standardised ones)"
  } else {
    by_source <- "user-supplied"
  }
  need_tr <- unique(c(cluster, response, by, strata))
  miss_tr <- setdiff(need_tr, names(trial_data))
  if (length(miss_tr) > 0) stop(sprintf("trial_data is missing column(s): %s", paste(miss_tr, collapse = ", ")), call. = FALSE)
  miss_st <- setdiff(by, names(stim))
  if (length(miss_st) > 0) stop(sprintf("The stimulus-level data is missing 'by' column(s): %s", paste(miss_st, collapse = ", ")), call. = FALSE)
  
  na_st <- by[vapply(by, function(v) anyNA(stim[[v]]), logical(1))]
  if (length(na_st) > 0) stop(sprintf("The stimulus-level data have missing values in 'by' column(s): %s.", paste(na_st, collapse = ", ")), call. = FALSE)
  na_tr <- by[vapply(by, function(v) anyNA(trial_data[[v]]), logical(1))]
  if (length(na_tr) > 0) {
    stop(sprintf("trial_data has missing values in 'by' column(s): %s. Remove or fix those rows first.", paste(na_tr, collapse = ", ")), call. = FALSE)
  }
  if (!is.null(strata)) {
    na_s <- strata[vapply(strata, function(v) anyNA(trial_data[[v]]), logical(1))]
    if (length(na_s) > 0) stop(sprintf("trial_data has missing values in strata column(s): %s.", paste(na_s, collapse = ", ")), call. = FALSE)
  }
  stim_key <- .boot_key(stim, by)
  if (anyDuplicated(stim_key)) {
    stop(sprintf(paste0("The 'by' columns (%s; %s) do not identify the rows of the stimulus-level data uniquely ",
                        "(%d rows share their values with another row). Aggregating over them would merge rows the model ",
                        "treats as separate. Supply by = the column(s) that identify a stimulus row (e.g. a stimulus ID)."),
                 paste(by, collapse = ", "), by_source, sum(duplicated(stim_key) | duplicated(stim_key, fromLast = TRUE))), call. = FALSE)
  }
  tr_key <- .boot_key(trial_data, by)
  r_col <- trial_data[[response]]
  if (!(is.numeric(r_col) || is.logical(r_col))) {
    stop(sprintf("Trial-level response '%s' must be numeric or logical (it is %s); convert it explicitly first.",
                 response, paste(class(r_col), collapse = "/")), call. = FALSE)
  }
  resp <- as.numeric(r_col)
  if (all(is.na(resp))) stop(sprintf("Trial-level response '%s' has no numeric values.", response), call. = FALSE)
  
  # ---- Reproduce the model's response from the original trial data --------
  if (!is.null(response_transform)) {
    tt <- tryCatch(response_transform(c(0, 1, 2)), error = function(e) e)
    if (inherits(tt, "error") || !is.numeric(tt) || length(tt) != 3L) {
      stop("response_transform must be vectorised: given a numeric vector it must return a numeric vector of the same length.", call. = FALSE)
    }
  }
  y0 <- .boot_aggregate(resp, tr_key, seq_along(resp), stim_key, stat_fn, response_transform)
  yt <- suppressWarnings(as.numeric(stim[[target]]))
  same <- (is.na(y0) & is.na(yt)) | (!is.na(y0) & !is.na(yt) & abs(y0 - yt) <= 1e-8 * pmax(1, abs(yt)))
  if (!all(same)) {
    bad <- which(!same)
    no_trials <- sum(!stim_key %in% tr_key)
    ratio <- yt[bad] / y0[bad]
    ratio <- ratio[is.finite(ratio)]
    hint <- if (length(ratio) >= 3 && diff(range(ratio)) <= 1e-6 * max(1, abs(mean(ratio)))) {
      sprintf(" The model's column equals the aggregate times %.6g on these rows: pass response_transform = function(x) x * %.6g.", mean(ratio), mean(ratio))
    } else ""
    ex <- utils::head(bad, 5)
    stop(sprintf(paste0("Aggregating '%s' (%s per %s) over the original trial data does not reproduce the model's response column '%s' ",
                        "on %d of %d rows (e.g. rows %s: aggregate %s vs model data %s). %d stimulus rows have no matching trials.%s"),
                 response, stat_label, paste(by, collapse = " + "), target, length(bad), length(same),
                 paste(ex, collapse = ", "), paste(format(signif(y0[ex], 6)), collapse = ", "),
                 paste(format(signif(yt[ex], 6)), collapse = ", "), no_trials, hint), call. = FALSE)
  }
  
  # ---- Clusters and strata -------------------------------------------------
  cl_id <- as.character(trial_data[[cluster]])
  if (anyNA(cl_id)) stop(sprintf("Cluster column '%s' contains missing values.", cluster), call. = FALSE)
  rows_by_id <- split(seq_len(nrow(trial_data)), cl_id)
  ids <- names(rows_by_id)
  # trial rows / clusters that contribute to no stimulus row (silently ignored by
  # the aggregation, so reported)
  matched <- tr_key %in% stim_key
  n_unmatched_rows <- sum(!matched)
  has_match <- vapply(rows_by_id, function(r) any(matched[r]), logical(1))
  n_unmatched_clusters <- sum(!has_match)
  # clusters with no trial matching any stimulus row contribute nothing to any
  # aggregate; keeping them in the pool would dilute every replicate, so they are
  # dropped from the resampling population (and reported)
  ids <- ids[has_match[ids]]
  if (length(ids) < 2L) stop("Fewer than 2 clusters have trials matching the stimulus rows.", call. = FALSE)
  if (is.null(strata)) {
    st <- stats::setNames(rep("all", length(ids)), ids)
  } else {
    sv <- do.call(paste, c(lapply(strata, function(v) as.character(trial_data[[v]])), sep = "/"))
    st <- vapply(split(sv, cl_id)[ids], function(s) paste(sort(unique(s)), collapse = " + "), character(1))
  }
  strata_ids <- split(ids, st[ids])
  
  # ---- Stimulus resampling (resample = "crossed") ----------------------------
  stim_strata_rows <- NULL; sst_sizes <- NULL
  if (resample == "crossed") {
    pool <- if (is.null(idx0)) seq_len(nrow(stim)) else idx0      # stimulus rows the model used
    if (!is.null(stimulus_strata)) {
      miss_ss <- setdiff(stimulus_strata, names(stim))
      if (length(miss_ss) > 0) stop(sprintf("The stimulus-level data is missing stimulus_strata column(s): %s", paste(miss_ss, collapse = ", ")), call. = FALSE)
      na_ss <- stimulus_strata[vapply(stimulus_strata, function(v) anyNA(stim[[v]][pool]), logical(1))]
      if (length(na_ss) > 0) stop(sprintf("The stimulus-level data have missing values in stimulus_strata column(s): %s.", paste(na_ss, collapse = ", ")), call. = FALSE)
      sst <- do.call(paste, c(lapply(stimulus_strata, function(v) as.character(stim[[v]][pool])), sep = "/"))
    } else {
      sst <- rep("all", length(pool))
    }
    stim_strata_rows <- split(pool, sst)
    sst_sizes <- lengths(stim_strata_rows)
    if (any(sst_sizes < 2L)) {
      stop(sprintf("Crossed resampling needs at least 2 stimulus rows in every stimulus stratum (sizes: %s).",
                   paste(sprintf("%s: %d", names(sst_sizes), sst_sizes), collapse = "; ")), call. = FALSE)
    }
  } else if (!is.null(stimulus_strata)) {
    warning("stimulus_strata is ignored unless resample = \"crossed\".", call. = FALSE)
  }
  
  # ---- Design matrices (deployed path) -------------------------------------
  if (is_nl) {
    dev_train <- NA_real_; dev_new <- NA_real_; X_new <- NULL; eta0 <- NULL
    if (is.null(newdata)) newdata <- stim
    newdata <- as.data.frame(newdata)
    if (nrow(newdata) == 0L) stop("newdata has no rows.", call. = FALSE)
    li <- model$spec$lin_info
    if (!is.null(average_over)) {
      if (is.null(li)) stop("average_over needs linear terms in the model.", call. = FALSE)
      bad_av <- setdiff(average_over, all.vars(li$terms))
      if (length(bad_av) > 0) stop(sprintf("average_over names variable(s) not in the linear terms: %s", paste(bad_av, collapse = ", ")), call. = FALSE)
      .nl_check_average(li, average_over)
    }
    free_vars <- unique(c(model$spec$vars, if (!is.null(li)) setdiff(all.vars(li$terms), c(average_over, names(nl_lvc), names(nl_nmc)))))
    miss_nd <- setdiff(free_vars, names(newdata))
    if (length(miss_nd) > 0) stop(sprintf("newdata is missing required column(s): %s", paste(miss_nd, collapse = ", ")), call. = FALSE)
    nd_eval <- if (is.null(li)) newdata else .nl_apply_constants(newdata, li, nl_lvc, nl_nmc)
    L_new <- if (is.null(li)) NULL else .nl_linear_matrix(li, nd_eval, average_over)
    E0_nl <- .nl_mean(cf0, nd_eval, L_new, model$spec)
  } else {
    data_train <- .apply_scaling(stim, scaling)
    X_train <- .boot_design(spec, data_train, list())
    dev_train <- NA_real_
    if (!is.null(idx0) && is.numeric(spec$fitted)) {
      dev_train <- max(abs(as.numeric(X_train[idx0, , drop = FALSE] %*% cf0) - spec$fitted))
      if (dev_train > 1e-7 * max(1, max(abs(spec$fitted)))) {
        stop(sprintf("The training design matrix does not reproduce the model's own linear predictor (max|dev| = %.3g).", dev_train), call. = FALSE)
      }
    }
    
    if (is.null(newdata)) newdata <- stim
    newdata <- as.data.frame(newdata)
    if (nrow(newdata) == 0L) stop("newdata has no rows.", call. = FALSE)
    miss_nd <- setdiff(attr(deployed, "free_vars"), names(newdata))
    if (length(miss_nd) > 0) stop(sprintf("newdata is missing required column(s): %s", paste(miss_nd, collapse = ", ")), call. = FALSE)
    data_new <- .apply_scaling(newdata, scaling)
    for (v in names(constants_levels)) {
      data_new[[v]] <- if (!is.null(spec$xlevels[[v]])) as.character(constants_levels[[v]]) else constants_levels[[v]]
    }
    X_new <- .boot_design(spec, data_new, numeric_codes)
    eta0 <- as.numeric(X_new %*% cf0)
    eta_dep <- env$eta_with_constants(data_new)
    dev_new <- max(abs(eta0 - eta_dep), na.rm = TRUE)
    if (dev_new > 1e-7 * max(1, max(abs(eta_dep), na.rm = TRUE))) {
      stop(sprintf("The prediction design matrix does not reproduce the deployed linear predictor (max|dev| = %.3g).", dev_new), call. = FALSE)
    }
    free_vars <- attr(deployed, "free_vars")
  }   # end of deployed-model design
  
  # ---- Dispersion design (prediction intervals only) -----------------------
  X_disp <- NULL; disp0 <- NULL
  if (prediction_intervals) {
    if (cls != "glmmTMB") stop("Prediction intervals need a full response distribution: glmmTMB models only.", call. = FALSE)
    if (isTRUE(spec$has_re)) stop("Prediction intervals are not implemented for models with random effects.", call. = FALSE)
    if (!fam %in% c("ordbeta", "beta", "gaussian")) {
      stop(sprintf("Prediction intervals are implemented for the ordbeta, beta and gaussian families, not '%s'.", fam), call. = FALSE)
    }
    dform <- tryCatch(model[["modelInfo"]][["allForm"]][["dispformula"]], error = function(e) NULL)
    if (is.null(dform)) dform <- ~1
    if (any(all.names(dform) %in% .DATA_SUMMARY_FNS)) stop("The dispersion formula contains a data-dependent term (e.g. mean(x)); not supported.", call. = FALSE)
    disp0 <- tryCatch(glmmTMB::fixef(model)$disp, error = function(e) NULL)
    if (is.null(disp0) || length(disp0) == 0) stop("Could not read the dispersion coefficients (fixef(model)$disp).", call. = FALSE)
    X_disp <- .boot_disp_design(dform, data_new, stim, spec, numeric_codes)
    if (!identical(colnames(X_disp), names(disp0))) {
      stop(sprintf("Dispersion design columns (%s) do not match the model's dispersion coefficients (%s).",
                   paste(colnames(X_disp), collapse = ", "), paste(names(disp0), collapse = ", ")), call. = FALSE)
    }
  }
  
  # ---- Refit call ------------------------------------------------------------
  if (is_nl) {
    w_spec <- model$spec$weights
    has_weights <- !is.null(w_spec)
    if (has_weights && !isTRUE(allow_fixed_weights)) {
      stop(paste0("The model was fitted with weights. They would be kept from the stimulus-level data, NOT recomputed for each replicate ",
                  "(e.g. 1 / (SE^2 + tau^2) from each resampled panel), which is only right for fixed design weights. ",
                  "Refit unweighted, or set allow_fixed_weights = TRUE if they are fixed design weights."), call. = FALSE)
    }
    w_full <- NULL
    if (identical(w_spec, "vector")) { w_full <- rep(NA_real_, nrow(stim)); w_full[model$rows] <- model$weights }
  } else {
    fit_call <- stats::getCall(model)
    if (is.null(fit_call)) stop("Could not retrieve the model's call.", call. = FALSE)
    has_offset_term <- tryCatch(!is.null(attr(stats::terms(f_full), "offset")), error = function(e) FALSE)
    if (!is.null(fit_call$offset) || has_offset_term || any(grepl("offset(", deparse(f_full), fixed = TRUE))) {
      stop("Models with an offset are not supported (the deployed linear predictor has no offset).", call. = FALSE)
    }
    has_weights <- !is.null(fit_call$weights)
    if (has_weights && !isTRUE(allow_fixed_weights)) {
      stop(paste0("The model has weights. They would be kept from the stimulus-level data, NOT recomputed for each replicate, ",
                  "which is only right for fixed design weights (not, e.g., numbers of responses or inverse variances). ",
                  "If they are fixed design weights, set allow_fixed_weights = TRUE."), call. = FALSE)
    }
    fit_call$data <- quote(.boot_data)
    fit_call[[1]] <- if (cls == "glmmTMB") quote(glmmTMB::glmmTMB) else quote(glmtoolbox::glmgee)
    free <- setdiff(unique(unlist(lapply(as.list(fit_call)[-1], all.vars))), c(names(stim), ".boot_data"))
    ext <- list()
    for (v in free) if (exists(v, envir = env_eval)) ext[[v]] <- get(v, envir = env_eval)
    pkgs <- if (cls == "glmmTMB") "glmmTMB" else "glmtoolbox"
  }   # end of deployed-model refit call
  
  # ---- Resamples (all random numbers drawn here, in the main session) -------
  if (!is.null(seed)) {
    seed_old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
    on.exit({
      if (!is.null(seed_old)) assign(".Random.seed", seed_old, envir = globalenv())
      else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
    }, add = TRUE)
    set.seed(seed)
  }
  samples <- lapply(seq_len(B), function(b) {
    unlist(lapply(strata_ids, function(v) v[sample.int(length(v), length(v), replace = TRUE)]), use.names = FALSE)
  })
  stim_samples <- if (resample == "crossed") lapply(seq_len(B), function(b) {
    unlist(lapply(stim_strata_rows, function(v) v[sample.int(length(v), length(v), replace = TRUE)]), use.names = FALSE)
  }) else NULL
  
  # ---- Replicate responses (all built here, before any refitting) ---------
  # Optional smoothed bootstrap for responses on a discrete grid (e.g. integer
  # ratings), mirroring the measurement-data procedure: in each replicate the
  # resampled values of the marked trials are shrunk towards their stimulus's
  # ORIGINAL aggregate (factor 1 / sqrt(1 + sigma^2 / var), offsetting the
  # variance the jitter adds) and Gaussian jitter (sigma = jitter_bw * jitter_step)
  # is added, so the aggregate moves smoothly instead of sticking and jumping.
  # With recentre = "mean" (default) or "median", each stimulus containing
  # jittered trials then has its replicate aggregates shifted so that their mean
  # (or median) equals its original aggregate (removes the shift that jittering
  # introduces). Optional regrid, then response_transform (e.g. clipping), are
  # applied afterwards. Point estimates are not affected.
  stim_f <- factor(tr_key, levels = stim_key)
  raw0 <- .boot_aggregate(resp, tr_key, seq_along(resp), stim_key, stat_fn, NULL)   # original aggregates, untransformed
  jit <- .boot_jitter_rows(jitter_rows, trial_data)
  smooth_info <- NULL
  if (!is.null(jit)) {
    sigma <- jitter_bw * jitter_step
    row_stim <- match(tr_key, stim_key)
    v_stim <- vapply(split(resp[jit], stim_f[jit]), function(v) { v <- v[!is.na(v)]; if (length(v) > 1L) stats::var(v) else NA_real_ }, numeric(1))
    k_stim <- ifelse(is.finite(v_stim) & v_stim > 0, 1 / sqrt(1 + sigma^2 / v_stim), 1)
    m_row <- raw0[row_stim]
    k_row <- unname(k_stim[row_stim])
    stim_jit <- vapply(split(jit, stim_f), any, logical(1))
    stim_all <- vapply(split(jit, stim_f), function(v) length(v) == 0L || all(v), logical(1))
    if (any(stim_jit & !stim_all)) {
      stop(sprintf(paste0("jitter_rows marks only some of the trials of %d stimulus row(s); smoothing must apply to all or none of ",
                          "a stimulus's trials (the centre is the aggregate of all of them)."), sum(stim_jit & !stim_all)), call. = FALSE)
    }
    smooth_info <- list(n_rows = sum(jit), n_stimuli = sum(stim_jit), step = jitter_step, bw = jitter_bw,
                        sigma = sigma, recentre = recentre)
  }
  Yraw <- vapply(samples, function(s) {
    idx <- unlist(rows_by_id[s], use.names = FALSE)
    x <- resp[idx]
    if (!is.null(jit)) {
      j <- jit[idx] & !is.na(x) & !is.na(m_row[idx])
      x[j] <- (x[j] - m_row[idx][j]) * k_row[idx][j] + m_row[idx][j] + stats::rnorm(sum(j), 0, sigma)
    }
    .boot_aggregate(x, tr_key[idx], seq_along(x), stim_key, stat_fn, NULL)
  }, numeric(length(stim_key)))
  Yraw <- matrix(Yraw, nrow = length(stim_key))
  if (!is.null(jit) && recentre != "none") {
    centre_fn <- if (recentre == "median") stats::median else mean
    shift <- apply(Yraw, 1, centre_fn, na.rm = TRUE) - raw0
    shift[!stim_jit | !is.finite(shift)] <- 0
    Yraw <- Yraw - shift
    smooth_info$shift <- stats::setNames(shift, stim_key)
  }
  if (is.null(jit) && !is.null(regrid)) warning("regrid is ignored because no trials are smoothed (jitter_rows is NULL or marks none).", call. = FALSE)
  if (!is.null(jit) && !is.null(regrid)) {
    # the grid must be one the ORIGINAL aggregates of the smoothed stimuli lie on,
    # otherwise rounding would move replicates onto values real aggregates cannot take
    on_grid <- function(v, g) { v <- v[is.finite(v)]; all(abs(v / g - round(v / g)) < 1e-8) }
    orig_j <- raw0[stim_jit]
    if (!on_grid(orig_j, regrid)) {
      fits <- c(jitter_step, jitter_step / 2)[vapply(c(jitter_step, jitter_step / 2), function(g) on_grid(orig_j, g), logical(1))]
      off <- orig_j[is.finite(orig_j) & abs(orig_j / regrid - round(orig_j / regrid)) >= 1e-8]
      stop(sprintf("regrid = %g: the original aggregates of the smoothed stimuli are not all multiples of %g (e.g. %s). %s",
                   regrid, regrid, paste(format(utils::head(off, 3)), collapse = ", "),
                   if (length(fits)) sprintf("They do lie on multiples of %g: use that.", fits[length(fits)]) else
                     "They are not on the jitter_step grid or its half either: check jitter_step, jitter_rows and stat."), call. = FALSE)
    }
    if (regrid < jitter_step / 2 - 1e-12) {
      warning(sprintf("regrid = %g is finer than jitter_step / 2 = %g, the finest grid medians of step-spaced data can take.", regrid, jitter_step / 2), call. = FALSE)
    }
    if (abs(regrid - jitter_step / 2) < 1e-12 && on_grid(orig_j, jitter_step) && verbose) {
      cat(sprintf("Note: all original aggregates of the smoothed stimuli are multiples of jitter_step = %g; regrid = %g would match the data more exactly.\n",
                  jitter_step, jitter_step))
    }
    # Mean-preserving stochastic rounding of the smoothed stimuli's replicate
    # aggregates back onto the grid the real aggregates take (e.g. 0.5 for medians
    # of integer ratings): v -> floor(v/g)*g, or one step up with probability equal
    # to the fractional position. Restores exact grid values (including exact 0s
    # after clipping), so the refitted model sees data shaped like the original.
    rows <- which(stim_jit)
    V <- Yraw[rows, , drop = FALSE]
    lo <- floor(V / regrid) * regrid
    up <- matrix(stats::runif(length(V)), nrow(V)) < (V - lo) / regrid
    V <- lo + regrid * up
    Yraw[rows, ] <- V
    smooth_info$regrid <- regrid
  }
  Y <- if (is.null(response_transform)) Yraw else matrix(as.numeric(response_transform(as.vector(Yraw))), nrow = nrow(Yraw))
  
  # ---- Pre-check: every replicate's response must be valid for the family ----
  # The reproduction check above cannot see a transform that is a no-op on the
  # original data but matters for resampled panels (e.g. clipping at 0); such
  # replicates would fail to refit, and discarding them would bias the
  # intervals. So all replicates are checked before any refitting, on the
  # response as the model sees it (formula LHS evaluated).
  fam_check <- if (is_nl) "nl" else if (cls == "glmmTMB") fam else tryCatch(model[["family"]][["family"]], error = function(e) NA_character_)
  support_txt <- if (is_nl) sprintf("[%g, %g], the model's asymptotes", model$spec$asymptotes[1], model$spec$asymptotes[2]) else .boot_support_label(fam_check)
  pre <- vapply(seq_len(B), function(b) {
    sb <- stim
    sb[[target]] <- Y[, b]
    v <- suppressWarnings(as.numeric(eval(lhs, sb, env_eval)))
    inside <- if (is_nl) v >= model$spec$asymptotes[1] & v <= model$spec$asymptotes[2] else .boot_in_support(fam_check, v)
    c(n_out = sum(!is.na(v) & !inside), lo = suppressWarnings(min(v, na.rm = TRUE)), hi = suppressWarnings(max(v, na.rm = TRUE)),
      n_na = sum(is.na(v)))
  }, numeric(4))
  if (any(pre["n_out", ] > 0)) {
    k <- sum(pre["n_out", ] > 0)
    stop(sprintf(paste0("In %d of %d replicates the re-aggregated response (as the model sees it, %s) falls outside what the '%s' ",
                        "model accepts (%s); across replicates it ranges from %.4g to %.4g. Those refits would fail, and ",
                        "discarding them would bias the intervals. The original data are within range, so the transform that ",
                        "defines the response must also hold for resampled panels: give a response_transform that maps every ",
                        "possible aggregate into that range (e.g. clipping with pmax()/pmin(), then the same rescaling as the stored response)."),
                 k, B, paste(deparse(lhs), collapse = ""), fam_check, support_txt,
                 min(pre["lo", ]), max(pre["hi", ])), call. = FALSE)
  }
  Y_list <- lapply(seq_len(B), function(b) list(y = Y[, b], rows = if (is.null(stim_samples)) NULL else stim_samples[[b]]))
  # BCa: leave-one-cluster-out (jackknife) responses for the acceleration. They use
  # the original trial values (no smoothing, recentring or regridding: those are
  # bootstrap devices), aggregated and transformed as the model's response.
  n_jack <- 0L
  if (interval == "bca") {
    Y_jack <- vapply(ids, function(i) {
      .boot_aggregate(resp, tr_key, unlist(rows_by_id[setdiff(ids, i)], use.names = FALSE), stim_key, stat_fn, response_transform)
    }, numeric(length(stim_key)))
    Y_jack <- matrix(Y_jack, nrow = length(stim_key))
    n_jack <- ncol(Y_jack)
    Y_list <- c(Y_list, lapply(seq_len(n_jack), function(j) list(y = Y_jack[, j], rows = NULL)))
  }
  
  t0 <- Sys.time()
  if (verbose) cat(sprintf("Refitting %d bootstrap replicates%s (%s)...\n", B,
                           if (n_jack > 0) sprintf(" + %d leave-one-cluster-out (jackknife) fits", n_jack) else "",
                           if (parallel) "future.apply" else "serial"))
  if (is_nl) {
    # local polish from the full-data estimates (nl_mean_refit, global = FALSE)
    nl_boot_worker <- function(item, model, target, w_full, cf_names, fns = NULL) {
      # parallel workers start empty: install the nl functions in the worker's global environment
      if (!is.null(fns)) for (nm in names(fns)) assign(nm, fns[[nm]], envir = globalenv())
      ws <- character(0)
      d <- model$data
      d[[target]] <- item$y
      w <- w_full
      if (!is.null(item$rows)) { d <- d[item$rows, , drop = FALSE]; if (!is.null(w)) w <- w[item$rows] }
      tryCatch(withCallingHandlers({
        fit <- nl_mean_refit(model, d, global = FALSE, weights = w)
        cf <- fit$coefficients
        # a resample can lose a factor level of the linear terms (different c_ columns)
        if (!identical(names(cf), cf_names)) list(ok = FALSE, reason = "parameter names differ from the original model (e.g. a factor level missing from the resample)", warnings = ws)
        else if (!all(is.finite(cf))) list(ok = FALSE, reason = "non-finite parameters", warnings = ws)
        else list(ok = TRUE, cf = unname(cf), n_rows = fit$stats$n, converged = isTRUE(fit$converged), warnings = ws)
      }, warning = function(wr) { ws <<- c(ws, conditionMessage(wr)); invokeRestart("muffleWarning") }),
      error = function(e) list(ok = FALSE, reason = conditionMessage(e), warnings = ws))
    }
    res <- if (parallel) {
      if (!requireNamespace("future.apply", quietly = TRUE)) stop("parallel = TRUE needs the future.apply package.", call. = FALSE)
      future.apply::future_lapply(Y_list, nl_boot_worker, model = model, target = target, w_full = w_full, cf_names = cf_names,
                                  fns = mget(nl_fns, envir = globalenv(), inherits = TRUE), future.seed = FALSE)
    } else {
      lapply(Y_list, nl_boot_worker, model = model, target = target, w_full = w_full, cf_names = cf_names)
    }
  } else {
    worker_args <- list(stim = stim, target = target, fit_spec = list(call = fit_call), ext = ext, cls = cls, fam = fam,
                        cf_names = cf_names, X_train = X_train, want_disp = prediction_intervals)
    res <- if (parallel) {
      if (!requireNamespace("future.apply", quietly = TRUE)) stop("parallel = TRUE needs the future.apply package.", call. = FALSE)
      do.call(future.apply::future_lapply, c(list(X = Y_list, FUN = .boot_refit_one), worker_args,
                                             list(future.packages = pkgs, future.seed = FALSE)))
    } else {
      do.call(lapply, c(list(X = Y_list, FUN = .boot_refit_one), worker_args))
    }
  }   # end of deployed-model refits
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  res_j <- if (n_jack > 0) res[B + seq_len(n_jack)] else list()
  res <- res[seq_len(B)]
  
  # ---- Collect -----------------------------------------------------------------
  ok <- vapply(res, function(r) isTRUE(r$ok), logical(1))
  n_ok <- sum(ok)
  reasons <- vapply(res[!ok], function(r) if (is.null(r$reason) || is.na(r$reason)) "unknown" else r$reason, character(1))
  warn_tab <- sort(table(unlist(lapply(res, `[[`, "warnings"))), decreasing = TRUE)
  if (n_ok < 2L) stop(sprintf("Only %d of %d replicates gave a usable fit. First failure: %s", n_ok, B, reasons[1]), call. = FALSE)
  fail_rate <- (B - n_ok) / B
  if (fail_rate > 4 * max_fail) {
    stop(sprintf(paste0("%d of %d replicates (%.0f%%) failed, more than 4 x max_fail = %.0f%%. The surviving replicates may not ",
                        "represent the bootstrap distribution (failures can depend on the resampled data). Most common reason: %s"),
                 B - n_ok, B, 100 * fail_rate, 400 * max_fail, names(sort(table(reasons), decreasing = TRUE))[1]), call. = FALSE)
  }
  if (fail_rate > max_fail) {
    warning(sprintf("%d of %d replicates (%.1f%%) failed, more than max_fail = %.1f%%; the intervals rest on the surviving replicates. See $failures.",
                    B - n_ok, B, 100 * fail_rate, 100 * max_fail), call. = FALSE)
  }
  if (n_ok < B && verbose) cat(sprintf("%d of %d replicates discarded (see $failures).\n", B - n_ok, B))
  CF <- do.call(rbind, lapply(res[ok], `[[`, "cf"))
  colnames(CF) <- cf_names
  PSI <- if (ordb) do.call(rbind, lapply(res[ok], `[[`, "psi")) else NULL
  DISP <- if (prediction_intervals) do.call(rbind, lapply(res[ok], `[[`, "disp")) else NULL
  n_rows <- vapply(res, function(r) if (is.null(r$n_rows)) NA_real_ else as.numeric(r$n_rows), numeric(1))
  design_dev <- vapply(res[ok], function(r) if (is.null(r$design_dev)) NA_real_ else as.numeric(r$design_dev), numeric(1))
  n_no_pd <- if (cls == "glmmTMB") sum(!vapply(res[ok], function(r) isTRUE(r$pdHess), logical(1))) else 0L
  n_no_conv <- if (is_nl) sum(!vapply(res[ok], function(r) isTRUE(r$converged), logical(1))) else NA_integer_
  JK <- NULL; CFJ <- NULL; PSIJ <- NULL; DISPJ <- NULL
  if (n_jack > 0) {
    okj <- vapply(res_j, function(r) isTRUE(r$ok), logical(1))
    if (sum(okj) < 3L) {
      stop(sprintf("Only %d of %d leave-one-cluster-out (jackknife) fits succeeded: the BCa acceleration cannot be estimated. Use interval = \"bc\".",
                   sum(okj), n_jack), call. = FALSE)
    }
    if (any(!okj)) {
      warning(sprintf("%d of %d leave-one-cluster-out (jackknife) fits failed (clusters left out in those fits: %s); the BCa acceleration uses the other %d. See $replicates$jackknife.",
                      sum(!okj), n_jack, paste(utils::head(ids[!okj], 5), collapse = ", "), sum(okj)), call. = FALSE)
    }
    CFJ <- do.call(rbind, lapply(res_j[okj], `[[`, "cf"))
    colnames(CFJ) <- cf_names
    PSIJ <- if (ordb) do.call(rbind, lapply(res_j[okj], `[[`, "psi")) else NULL
    DISPJ <- if (prediction_intervals) do.call(rbind, lapply(res_j[okj], `[[`, "disp")) else NULL
    JK <- list(coef = CFJ, psi = PSIJ, disp = DISPJ, n = n_jack, n_failed = sum(!okj), left_out = ids[okj],
               failed = ids[!okj],
               reasons = vapply(res_j[!okj], function(r) if (is.null(r$reason) || is.na(r$reason)) "unknown" else r$reason, character(1)),
               n_not_converged = if (is_nl) sum(!vapply(res_j[okj], function(r) isTRUE(r$converged), logical(1))) else NA_integer_)
  }
  
  # ---- Predictions: E[y] for newdata -------------------------------------------
  if (is_nl) {
    ETA <- NULL
    E <- matrix(vapply(seq_len(nrow(CF)), function(b) .nl_mean(CF[b, ], nd_eval, L_new, model$spec), numeric(nrow(newdata))),
                nrow = nrow(newdata))
    E0 <- E0_nl
  } else {
    ETA <- X_new %*% t(CF)                                     # rows = newdata, cols = replicates
    E <- .boot_mean_map(ETA, inv_link, PSI)
    E0 <- as.numeric(.boot_mean_map(matrix(eta0, ncol = 1), inv_link, if (ordb) matrix(psi0, nrow = 1) else NULL))
  }
  # ---- Back-transform to the scale of the aggregated trial response --------
  # The model's response is g(aggregate) = formula LHS evaluated on
  # response_transform(aggregate). Its inverse is applied to the predictions
  # (estimate, limits, PI limits; bias recomputed from the replicates), so they
  # are on the scale of the median/mean of the trial-level 'response' column.
  bt_info <- if (isTRUE(back_transform)) .boot_back_transform(resp, target, lhs, response_transform, env_eval) else
    list(type = "none", note = "back_transform = FALSE: predictions are on the model's response scale.")
  inv <- if (is.function(bt_info$inverse)) bt_info$inverse else identity
  E_out <- matrix(inv(as.vector(E)), nrow = nrow(E))
  E0_out <- inv(E0)
  n_bad_inv <- sum(is.finite(E) & !is.finite(E_out)) + sum(is.finite(E0) & !is.finite(E0_out))
  if (n_bad_inv > 0) {
    stop(sprintf("The back-transform gave %d non-finite value(s) from finite model-scale predictions; use back_transform = FALSE.", n_bad_inv), call. = FALSE)
  }
  # BCa acceleration per prediction row, from the jackknife fits (same scale as the limits)
  accel_E <- NULL
  if (!is.null(JK)) {
    EJ <- if (is_nl) {
      matrix(vapply(seq_len(nrow(CFJ)), function(j) .nl_mean(CFJ[j, ], nd_eval, L_new, model$spec), numeric(nrow(newdata))), nrow = nrow(newdata))
    } else {
      .boot_mean_map(X_new %*% t(CFJ), inv_link, PSIJ)
    }
    accel_E <- .boot_accel(matrix(inv(as.vector(EJ)), nrow = nrow(EJ)))
  }
  # limits from the back-transformed replicates themselves, so they are already
  # ordered whatever the direction of the transform (no swap needed here)
  ci_E <- .boot_limits(E_out, E0_out, probs, interval, accel_E)
  pred <- data.frame(estimate = E0_out, bias = rowMeans(E_out, na.rm = TRUE) - E0_out,
                     p_below = .boot_p_below(E_out, E0_out),
                     lower = ci_E[, 1], upper = ci_E[, 2])
  pred_se <- apply(E_out, 1, stats::sd, na.rm = TRUE)
  
  if (prediction_intervals) {
    LPHI <- if (pi_dispersion == "original") {
      matrix(as.numeric(X_disp %*% disp0), nrow = nrow(X_disp), ncol = ncol(ETA))
    } else {
      X_disp %*% t(DISP)
    }
    draws <- matrix(NA_real_, nrow(ETA), ncol(ETA) * pi_draws)
    for (b in seq_len(ncol(ETA))) {
      cols <- (b - 1L) * pi_draws + seq_len(pi_draws)
      draws[, cols] <- .boot_draw(fam, ETA[, b], exp(LPHI[, b]), if (ordb) PSI[b, ] else NULL, inv_link, pi_draws)
    }
    ci_P <- matrix(inv(as.vector(.boot_q(draws, probs))), ncol = 2)
    if (isTRUE(bt_info$decreasing)) ci_P <- ci_P[, 2:1, drop = FALSE]
    pred$pi_lower <- ci_P[, 1]
    pred$pi_upper <- ci_P[, 2]
  }
  id_cols <- unique(c(intersect(by, names(newdata)), free_vars))
  pred <- cbind(newdata[, id_cols, drop = FALSE], pred)
  
  # ---- Coefficient tables ----------------------------------------------------------
  est_model <- cf0; names(est_model) <- cf_names
  M_model <- CF; MJ_model <- CFJ         # bootstrap and jackknife (BCa only) matrices, same columns
  if (is_nl) {                       # estimated parameters only (fixed ones have no distribution)
    est_model <- est_model[model$estimated]
    M_model <- CF[, model$estimated, drop = FALSE]
    if (!is.null(MJ_model)) MJ_model <- CFJ[, model$estimated, drop = FALSE]
  }
  if (ordb) {
    est_model <- c(est_model, psi1 = psi0[1], psi2 = psi0[2])
    M_model <- cbind(M_model, psi1 = PSI[, 1], psi2 = PSI[, 2])
    if (!is.null(MJ_model)) MJ_model <- cbind(MJ_model, psi1 = PSIJ[, 1], psi2 = PSIJ[, 2])
  }
  if (prediction_intervals) {
    est_model <- c(est_model, stats::setNames(disp0, paste0("disp:", names(disp0))))
    D <- DISP
    colnames(D) <- paste0("disp:", names(disp0))
    M_model <- cbind(M_model, D)
    if (!is.null(MJ_model)) { DJ <- DISPJ; colnames(DJ) <- colnames(D); MJ_model <- cbind(MJ_model, DJ) }
  }
  coef_model <- .boot_coef_table(est_model, M_model, probs, interval, MJ_model)
  # se: the standard error that goes with the reported interval (the bootstrap SE, or
  # the model's SE where a Wald interval replaces the bootstrap one); boot_se, boot_bias
  # and p_below always describe the bootstrap replicates
  coef_model$se <- coef_model$boot_se
  coef_model <- coef_model[, c("term", "estimate", "se", setdiff(names(coef_model), c("term", "estimate", "se")))]
  coef_model$ci <- "bootstrap"
  coef_model$note <- ""
  psi_wald <- NULL
  if (ordb) {
    psi_fixed <- spec$mean_info$psi_status == "fixed via map"
    coef_model$note[coef_model$term %in% c("psi1", "psi2")[psi_fixed]] <- "fixed via map"
    coef_model$ci[coef_model$term %in% c("psi1", "psi2")[psi_fixed]] <- "fixed"
    yl <- suppressWarnings(as.numeric(eval(f_full[[2]], stim, env_eval)))
    if (!psi_fixed[1] && sum(yl == 0, na.rm = TRUE) == 0) coef_model$note[coef_model$term == "psi1"] <- "not identified (no 0s): interval meaningless"
    if (!psi_fixed[2] && sum(yl == 1, na.rm = TRUE) == 0) coef_model$note[coef_model$term == "psi2"] <- "not identified (no 1s): interval meaningless"
    # A cutpoint is set by the count of exact 0s (psi1) or 1s (psi2) among the stimulus
    # responses. Resampling clusters with replacement changes that count systematically
    # (fewer distinct raters per stimulus), which can shift the whole replicate
    # distribution to one side of the estimate. When fewer than (1 - level)/2 of the
    # replicates lie on one side, no bootstrap interval is usable (the percentile one
    # excludes the estimate, BC/BCa ones are NA or sit at the extreme replicate): the
    # model's own Wald interval (from its sdreport) replaces it.
    tail_min <- (1 - level) / 2
    for (k in which(!psi_fixed)) {
      tm <- c("psi1", "psi2")[k]; i <- which(coef_model$term == tm)
      if (length(i) != 1L || grepl("^not identified", coef_model$note[i])) next
      pb <- coef_model$p_below[i]
      if (!(is.finite(pb) && min(pb, 1 - pb) < tail_min)) next
      if (is.null(psi_wald)) psi_wald <- .boot_psi_wald(model, psi0, psi_fixed, level)
      side <- if (pb < 0.5) "above" else "below"
      share <- sprintf("%.2g%%", 100 * min(pb, 1 - pb))
      if (all(is.finite(psi_wald$ci[k, ]))) {
        coef_model$lower[i] <- psi_wald$ci[k, 1]; coef_model$upper[i] <- psi_wald$ci[k, 2]
        coef_model$se[i] <- psi_wald$se[[k]]
        coef_model$ci[i] <- "Wald"
        coef_model$note[i] <- sprintf(paste0("Wald (model-based) interval: only %s of the bootstrap replicates lie %s the ",
                                             "estimate (a systematic shift: resampling clusters changes the count of exact %ss)"),
                                      share, if (side == "above") "below" else "above", if (k == 1L) "0" else "1")
      } else {
        coef_model$lower[i] <- NA_real_; coef_model$upper[i] <- NA_real_
        coef_model$se[i] <- NA_real_
        coef_model$ci[i] <- "none"
        coef_model$note[i] <- sprintf("no usable interval: only %s of the replicates lie on one side of the estimate, and the Wald interval is unavailable (%s)",
                                      share, psi_wald$reason)
      }
    }
  }
  off_centre <- with(coef_model, is.finite(p_below) & (p_below < 0.4 | p_below > 0.6))
  coef_model$note[off_centre & coef_model$note == ""] <- "off-centre (p_below outside 0.4-0.6)"
  
  coef_equation <- NULL; EQ <- NULL
  eq <- tryCatch({
    eqf <- if (is_nl) {
      .boot_nl_equation_fun(model, if (dep_nl) attr(deployed, "constants") else NULL, average_over)
    } else {
      cmap <- .build_column_map(spec$terms, names(cf0), spec$data, spec$contrasts, spec$xlevels)
      function(cf) .boot_equation_coefs(stats::setNames(as.numeric(cf), names(cf0)), cmap, constants_model, spec$data, scaling)
    }
    e0 <- eqf(cf0)
    reps <- lapply(seq_len(nrow(CF)), function(i) eqf(CF[i, ]))
    repsJ <- if (is.null(CFJ)) list() else lapply(seq_len(nrow(CFJ)), function(i) eqf(CFJ[i, ]))
    keys <- unique(c(names(e0$coef), unlist(lapply(c(reps, repsJ), function(r) names(r$coef)))))
    labs <- e0$label
    for (r in c(reps, repsJ)) labs <- c(labs, r$label[setdiff(names(r$label), names(labs))])
    to_mat <- function(rr) {
      m <- t(vapply(rr, function(r) { v <- r$coef[keys]; v[is.na(v)] <- 0; v }, numeric(length(keys))))
      if (length(keys) == 1L) m <- matrix(m, ncol = 1)
      m
    }
    M <- to_mat(reps)
    MJ <- if (length(repsJ)) to_mat(repsJ) else NULL
    est <- e0$coef[keys]; est[is.na(est)] <- 0
    tab <- .boot_coef_table(stats::setNames(est, labs[keys]), M, probs, interval, MJ)
    list(tab = tab, M = stats::setNames(as.data.frame(M), labs[keys]))
  }, error = function(e) e)
  eq_error <- NULL
  if (inherits(eq, "error")) {
    eq_error <- conditionMessage(eq)
    if (verbose) cat(sprintf("Deployed-equation coefficient intervals unavailable: %s\n", eq_error))
  } else if (!is.null(eq)) {
    coef_equation <- eq$tab
    EQ <- as.matrix(eq$M)
    # ordbeta: the cutpoints appear in the printed equation too (unchanged by the
    # deployment, so identical to coef_model's rows); psi2 only if the P1 terms are kept
    if (ordb) {
      keep_psi <- if (isTRUE(attr(deployed, "mean_info")$drop_p1)) 1L else 1:2
      pn <- c("psi1", "psi2")[keep_psi]
      P_eq <- PSI[, keep_psi, drop = FALSE]; colnames(P_eq) <- pn
      PJ_eq <- if (is.null(PSIJ)) NULL else { m <- PSIJ[, keep_psi, drop = FALSE]; colnames(m) <- pn; m }
      coef_equation <- rbind(coef_equation, .boot_coef_table(stats::setNames(psi0[keep_psi], pn), P_eq, probs, interval, PJ_eq))
      EQ <- cbind(EQ, P_eq)
    }
    # notes as in coef_model: cutpoint rows (limits, interval method, note) copied, off-centre flags
    coef_equation$se <- coef_equation$boot_se
    coef_equation <- coef_equation[, c("term", "estimate", "se", setdiff(names(coef_equation), c("term", "estimate", "se")))]
    coef_equation$ci <- "bootstrap"
    coef_equation$note <- ""
    m_note <- match(coef_equation$term, c("psi1", "psi2"))
    for (i in which(!is.na(m_note))) {
      j <- which(coef_model$term == coef_equation$term[i])
      coef_equation[i, c("se", "lower", "upper", "ci", "note")] <- coef_model[j, c("se", "lower", "upper", "ci", "note")]
    }
    # a fixed parameter keeps its value in every replicate (z_intercept can still vary when
    # a deployment's constants are absorbed into it, hence the check on the spread)
    if (is_nl && length(model$fixed) > 0) {
      fx <- coef_equation$term %in% names(model$fixed) & is.finite(coef_equation$boot_se) & coef_equation$boot_se == 0
      coef_equation$note[fx] <- "fixed (not estimated)"
      coef_equation$ci[fx] <- "fixed"
    }
    off_eq <- is.finite(coef_equation$p_below) & (coef_equation$p_below < 0.4 | coef_equation$p_below > 0.6)
    coef_equation$note[off_eq & coef_equation$note == ""] <- "off-centre (p_below outside 0.4-0.6)"
  }
  
  out <- list(
    predictions = pred,
    coef_model = coef_model,
    coef_equation = coef_equation,
    replicates = list(coef = CF, psi = PSI, disp = DISP, eta = ETA, E = E, equation = EQ, jackknife = JK,
                      response_raw = Yraw[, ok, drop = FALSE], response_original = stats::setNames(raw0, stim_key)),
    failures = list(n_failed = B - n_ok, reasons = sort(table(reasons), decreasing = TRUE),
                    warnings = warn_tab, n_without_pd_hessian = n_no_pd, n_not_converged = n_no_conv),
    settings = list(B = B, B_ok = n_ok, level = level, interval = interval, pi_dispersion = pi_dispersion, stat = stat_label,
                    cluster = cluster, n_clusters = length(ids), strata = strata,
                    strata_sizes = table(st), by = by, by_source = by_source, response = response,
                    target = target, family = if (is_nl) paste0("nl:", model$spec$sigmoid) else if (cls == "glmmTMB") fam else "glmgee",
                    constants = if (!is_nl || dep_nl) attr(deployed, "constants") else if (!is.null(average_over)) list(average_over = paste(average_over, collapse = ", ")) else list(),
                    nl = is_nl, nl_deployed = dep_nl, nl_level_constants = nl_lvc, nl_numeric_constants = nl_nmc,
                    average_over = average_over, free_vars = free_vars,
                    back_transform = bt_info, smoothing = smooth_info,
                    prediction_intervals = prediction_intervals, pi_draws = pi_draws,
                    rows_per_replicate = range(n_rows, na.rm = TRUE), seed = seed,
                    parallel = parallel, elapsed_sec = elapsed,
                    unmatched_trial_rows = n_unmatched_rows, unmatched_clusters = n_unmatched_clusters,
                    has_weights = has_weights, resample = resample, stimulus_strata = stimulus_strata,
                    stimulus_strata_sizes = sst_sizes,
                    pred_off_centre = sum(is.finite(pred$p_below) & (pred$p_below < 0.4 | pred$p_below > 0.6))),
    checks = list(train_design_dev = dev_train, newdata_design_dev = dev_new,
                  replicate_design_dev_max = if (all(is.na(design_dev))) NA_real_ else max(design_dev, na.rm = TRUE),
                  replicates_design_unchecked = if (is_nl) 0L else sum(is.na(design_dev)),
                  equation_unavailable = eq_error)
  )
  class(out) <- "boot_mean_model"
  if (verbose) print(out)
  invisible(out)
}

# ---- Worker: one replicate ----------------------------------------------------
# Self-contained (base R plus the fitting package), so it can run on future
# workers without the rest of this file.
.boot_refit_one <- function(item, stim, target, fit_spec, ext, cls, fam, cf_names, X_train, want_disp) {
  # the call arrives wrapped in a list: a bare call object passed through do.call()
  # would be EVALUATED when the argument is first used (the v3 bug)
  fit_call <- fit_spec$call
  out <- list(ok = FALSE, reason = NA_character_, warnings = character(0))
  # item: the replicate's response for every stimulus row, and (crossed
  # resampling) the stimulus rows drawn; row_map[i] = original row of row i
  stim[[target]] <- item$y
  row_map <- seq_len(nrow(stim))
  if (!is.null(item$rows)) {
    stim <- stim[item$rows, , drop = FALSE]
    row_map <- item$rows
  }
  rownames(stim) <- NULL
  out$n_rows <- sum(!is.na(stim[[target]]))
  warns <- character(0)
  # The data frame itself goes into the call: glmmTMB evaluates its model frame
  # in environment(formula), which is usually NOT where the call is evaluated,
  # so a data argument given as a symbol might not be found there.
  fit_call$data <- stim
  fenv <- list2env(ext, parent = globalenv())
  fit <- withCallingHandlers(
    tryCatch(eval(fit_call, envir = fenv), error = function(e) e),
    warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") })
  out$warnings <- unique(warns)
  if (inherits(fit, "error")) { out$reason <- paste("fit failed:", conditionMessage(fit)); return(out) }
  
  eta_fit <- NULL; X_fit <- NULL
  if (cls == "glmmTMB") {
    conv <- fit[["fit"]][["convergence"]]
    if (!isTRUE(conv == 0)) { out$reason <- sprintf("optimiser did not converge (code %s)", format(conv)); return(out) }
    out$pdHess <- isTRUE(fit[["sdr"]][["pdHess"]])
    cf <- glmmTMB::fixef(fit)$cond
    used <- suppressWarnings(as.integer(rownames(fit[["frame"]])))
    X_fit <- tryCatch(as.matrix(glmmTMB::getME(fit, "X")), error = function(e) NULL)
    if (is.null(X_fit)) X_fit <- tryCatch(as.matrix(fit[["obj"]][["env"]][["data"]][["X"]]), error = function(e) NULL)
    if (identical(fam, "ordbeta")) {
      psi <- tryCatch(unname(fit[["obj"]][["env"]][["parList"]](fit[["fit"]][["par"]], fit[["fit"]][["parfull"]])$psi),
                      error = function(e) NULL)
      if (length(psi) != 2L || !all(is.finite(psi))) { out$reason <- "could not read the ordbeta cutpoints"; return(out) }
      out$psi <- psi
    }
    if (want_disp) {
      d <- tryCatch(glmmTMB::fixef(fit)$disp, error = function(e) NULL)
      if (is.null(d) || !all(is.finite(d))) { out$reason <- "could not read the dispersion coefficients"; return(out) }
      out$disp <- d
    }
  } else {
    cf <- stats::setNames(as.numeric(fit[["coefficients"]]), rownames(fit[["coefficients"]]))
    used <- suppressWarnings(as.integer(rownames(fit[["model"]])))
    eta_fit <- as.numeric(fit[["linear.predictors"]])
    # convergence flag, if this glmtoolbox version stores one (not verified)
    conv_g <- fit[["converged"]]
    if (!is.null(conv_g) && !isTRUE(as.logical(conv_g))) { out$reason <- "glmgee did not converge"; return(out) }
  }
  if (!identical(names(cf), cf_names)) { out$reason <- "coefficient names differ from the original model"; return(out) }
  if (!all(is.finite(cf))) { out$reason <- "non-finite coefficients"; return(out) }
  
  # the replicate's own design (glmmTMB) or linear predictor (glmgee) must match the precomputed one
  dev <- NA_real_
  if (!anyNA(used) && length(used) > 0 && max(used) <= length(row_map)) {
    Xt <- X_train[row_map[used], , drop = FALSE]
    if (!is.null(X_fit) && identical(dim(X_fit), dim(Xt))) {
      dev <- max(abs(X_fit - Xt))
      tol <- 1e-8 * max(1, max(abs(Xt)))
    } else if (!is.null(eta_fit) && length(eta_fit) == nrow(Xt)) {
      dev <- max(abs(eta_fit - as.numeric(Xt %*% cf)))
      tol <- 1e-7 * max(1, max(abs(eta_fit)))
    }
    if (is.finite(dev) && dev > tol) {
      out$reason <- sprintf("the refit's design does not match the deployed design (max|dev| = %.3g)", dev)
      return(out)
    }
  }
  out$design_dev <- dev
  out$cf <- unname(cf)
  out$ok <- TRUE
  out
}

# ---- Helpers ------------------------------------------------------------------
.boot_key <- function(d, by) {
  do.call(paste, c(lapply(by, function(v) {
    x <- d[[v]]
    if (is.numeric(x)) formatC(x, digits = 12, format = "g") else as.character(x)
  }), sep = "\r"))
}

# stimulus-level statistic of the trial rows idx, aligned with the stimulus rows
.boot_aggregate <- function(resp, key, idx, stim_key, stat_fn, transform) {
  k <- factor(key[idx], levels = unique(stim_key))
  agg <- vapply(split(resp[idx], k), function(x) {
    x <- x[!is.na(x)]
    if (length(x) == 0L) NA_real_ else as.numeric(stat_fn(x))
  }, numeric(1))
  y <- unname(agg[stim_key])
  if (!is.null(transform)) y <- transform(y)
  as.numeric(y)
}

# Which trial rows get the smoothed (jittered) bootstrap: NULL/FALSE = none,
# TRUE = all, a logical vector (one per trial row), or the name of a logical
# column of trial_data. NA counts as FALSE.
.boot_jitter_rows <- function(jitter_rows, trial_data) {
  n <- nrow(trial_data)
  if (is.null(jitter_rows) || identical(jitter_rows, FALSE)) return(NULL)
  if (identical(jitter_rows, TRUE)) return(rep(TRUE, n))
  if (is.character(jitter_rows) && length(jitter_rows) == 1L) {
    if (!jitter_rows %in% names(trial_data)) stop(sprintf("jitter_rows: column '%s' is not in trial_data.", jitter_rows), call. = FALSE)
    jitter_rows <- trial_data[[jitter_rows]]
  }
  if (!is.logical(jitter_rows) || length(jitter_rows) != n) {
    stop("jitter_rows must be NULL, TRUE, a logical vector with one value per trial row, or the name of a logical column.", call. = FALSE)
  }
  out <- jitter_rows & !is.na(jitter_rows)
  if (!any(out)) return(NULL)
  out
}

# Inverse of g(x) = formula LHS evaluated on response_transform(x), the map from
# an aggregate of the trial response to the model's response. g is evaluated on
# a fine grid over the trial response's range. Flat ends (clipping, e.g.
# pmax(x, 0)) are allowed and reported; the strictly monotone part between them
# is tested for linearity. Affine -> exact inverse; monotone non-linear ->
# numerical inverse, flagged (the back-transformed mean is not the mean on the
# original scale); not monotone -> no back-transform.
.boot_back_transform <- function(resp, target, lhs, transform, env_eval, n_grid = 2001L) {
  none <- function(msg) list(type = "none", inverse = NULL, decreasing = FALSE,
                             note = paste0(msg, " Predictions are left on the model's response scale."))
  if (is.null(transform) && identical(lhs, as.name(target))) {
    return(list(type = "identity", inverse = identity, decreasing = FALSE,
                note = "none needed (the model's response is the aggregate itself)."))
  }
  r <- suppressWarnings(range(resp[is.finite(resp)]))
  if (!all(is.finite(r)) || r[1] == r[2]) return(none("The trial response has no usable range."))
  xs <- seq(r[1], r[2], length.out = n_grid)
  d <- list()
  d[[target]] <- if (is.null(transform)) xs else transform(xs)
  gs <- tryCatch(suppressWarnings(as.numeric(eval(lhs, d, env_eval))), error = function(e) rep(NA_real_, length(xs)))
  keep <- is.finite(gs)
  xs <- xs[keep]; gs <- gs[keep]
  if (length(gs) < 3L || length(unique(gs)) < 3L) return(none("The response transform could not be evaluated over the trial response's range, or is constant."))
  
  decreasing <- gs[length(gs)] < gs[1]
  lo_val <- if (decreasing) max(gs) else min(gs)
  hi_val <- if (decreasing) min(gs) else max(gs)
  i1 <- max(which(gs == lo_val))            # end of a flat (clipped) start, if any
  i2 <- min(which(gs == hi_val))            # start of a flat (clipped) end, if any
  # the kink of a clip lies BETWEEN grid points, so the last flat point (i1 > 1)
  # and the first flat point of a flat end (i2 < n) are left out of the
  # linearity test; the line through the remaining points still meets the
  # clipped value exactly at the clip point
  c1 <- if (i1 > 1L) i1 + 1L else i1
  c2 <- if (i2 < length(gs)) i2 - 1L else i2
  if (c2 - c1 < 2L) return(none("The response transform has no monotone range to invert."))
  core <- c1:c2
  dd <- diff(gs[core])
  if (!(all(dd > 0) || all(dd < 0))) {
    return(none("The response transform is NOT monotone over the trial response's range, so it cannot be inverted."))
  }
  clip <- character(0)
  if (i1 > 1L) clip <- c(clip, sprintf("flat (clipped) for aggregates below about %.4g", xs[i1]))
  if (i2 < length(xs)) clip <- c(clip, sprintf("flat (clipped) for aggregates above about %.4g", xs[i2]))
  clip_txt <- if (length(clip)) paste0("; the transform is ", paste(clip, collapse = " and "),
                                       ", so model values at a clipped bound map back to that bound") else ""
  
  slope <- (gs[c2] - gs[c1]) / (xs[c2] - xs[c1])
  icpt <- gs[c1] - slope * xs[c1]
  resid <- max(abs(gs[core] - (icpt + slope * xs[core])))
  if (resid <= 1e-9 * max(1, max(abs(gs)))) {
    a <- -icpt / slope; b <- 1 / slope
    return(list(type = "affine", inverse = function(y) a + b * y, intercept = a, slope = b, decreasing = decreasing,
                note = sprintf("affine inverse, aggregate = %.6g + %.6g * (model value)%s. Expected values carry over exactly.",
                               a, b, clip_txt)))
  }
  xc <- xs[i1:i2]; gc <- gs[i1:i2]
  inverse <- function(y) stats::approx(gc, xc, xout = y, rule = 2, ties = mean)$y
  list(type = "non-linear", inverse = inverse, decreasing = decreasing,
       note = paste0("NON-LINEAR monotone inverse (numerical, ", n_grid, "-point grid)", clip_txt,
                     ". Interval limits back-transform exactly (quantiles commute), but the estimate is the back-transformed ",
                     "model-scale mean, NOT the mean on the original scale; bias is computed on the original scale. ",
                     "Model values outside the transform's range are clamped to its ends."))
}

# response values each family accepts (unknown families: no restriction)
.boot_in_support <- function(fam, v) {
  if (is.na(fam)) return(rep(TRUE, length(v)))
  switch(fam,
         ordbeta = , binomial = , betabinomial = , quasibinomial = v >= 0 & v <= 1,
         beta = , beta_family = v > 0 & v < 1,
         poisson = , quasipoisson = , nbinom1 = , nbinom2 = , nbinom12 = , genpois = , compois = , bell = ,
         tweedie = v >= 0,
         Gamma = , lognormal = , inverse.gaussian = v > 0,
         rep(TRUE, length(v)))
}
.boot_support_label <- function(fam) {
  if (is.na(fam)) return("no restriction")
  switch(fam,
         ordbeta = , binomial = , betabinomial = , quasibinomial = "[0, 1]",
         beta = , beta_family = "(0, 1)",
         poisson = , quasipoisson = , nbinom1 = , nbinom2 = , nbinom12 = , genpois = , compois = , bell = , tweedie = ">= 0",
         Gamma = , lognormal = , inverse.gaussian = "> 0",
         "no restriction")
}

# design matrix of the deployed path: column j is eta with the j-th unit coefficient vector
.boot_design <- function(spec, data, codes) {
  cn <- names(spec$coefficients)
  p <- length(cn)
  cols <- lapply(seq_len(p), function(j) {
    s <- spec
    s$coefficients <- stats::setNames(as.numeric(seq_len(p) == j), cn)
    .eval_eta_codes(s, data, codes)
  })
  matrix(unlist(cols, use.names = FALSE), nrow = nrow(data), ncol = p, dimnames = list(NULL, cn))
}

# dispersion-model design for newdata; factors fixed at contrast codes are averaged
# over levels with the same weights as the linear predictor (so on the log-dispersion scale)
.boot_disp_design <- function(dform, data, stim, spec, codes) {
  dterms <- stats::delete.response(stats::terms(dform))
  dvars <- all.vars(stats::formula(dterms))
  if (length(dvars) == 0L) return(matrix(1, nrow(data), 1, dimnames = list(NULL, "(Intercept)")))
  mini <- list(xlevels = list(), contrasts = list())
  for (v in dvars) {
    col <- stim[[v]]
    if (!(is.factor(col) || is.character(col))) next
    lv <- if (!is.null(spec$xlevels[[v]])) spec$xlevels[[v]] else if (is.factor(col)) levels(col) else sort(unique(as.character(col)))
    mini$xlevels[[v]] <- lv
    if (length(lv) >= 2L) {
      mini$contrasts[[v]] <- if (!is.null(spec$contrasts[[v]])) spec$contrasts[[v]] else
        .contrast_matrix(if (is.factor(col)) attr(col, "contrasts") else NULL, lv, ordered = is.ordered(col))
    }
  }
  mm_at <- function(d) {
    for (v in names(mini$xlevels)) if (v %in% names(d) && is.factor(d[[v]])) attr(d[[v]], "contrasts") <- NULL
    mf <- stats::model.frame(dterms, d, xlev = mini$xlevels, na.action = stats::na.pass)
    stats::model.matrix(dterms, mf, contrasts.arg = if (length(mini$contrasts)) mini$contrasts else NULL)
  }
  rec <- function(d, cds) {
    if (length(cds) == 0L) return(mm_at(d))
    nm <- names(cds)[1]
    w <- .code_weights(mini, nm, cds[[nm]])
    X <- 0
    for (l in names(w)) {
      if (abs(w[[l]]) < 1e-14) next
      d2 <- d; d2[[nm]] <- l
      X <- X + w[[l]] * rec(d2, cds[-1])
    }
    X
  }
  rec(data, codes[intersect(names(codes), dvars)])
}

# E[y] from eta (matrix: rows = cases, cols = replicates); PSI has one row per replicate
.boot_mean_map <- function(ETA, inv_link, PSI = NULL) {
  MU <- array(inv_link(ETA), dim = dim(ETA))
  if (is.null(PSI)) return(MU)
  P1 <- array(stats::plogis(sweep(ETA, 2, PSI[, 2])), dim = dim(ETA))
  PP <- array(stats::plogis(sweep(ETA, 2, PSI[, 1])), dim = dim(ETA))
  P1 + (PP - P1) * MU
}

# k draws per case from the fitted response distribution (single uniform for ordbeta,
# so P(y = 1) = P1 exactly, unlike glmmTMB's simulate() before issue 1359 is fixed)
.boot_draw <- function(fam, eta, phi, psi, inv_link, k) {
  n <- length(eta)
  etaK <- rep(eta, k); muK <- rep(inv_link(eta), k); phiK <- rep(phi, k)
  y <- switch(fam,
              ordbeta = {
                p0 <- 1 - stats::plogis(etaK - psi[1])
                p1 <- stats::plogis(etaK - psi[2])
                u <- stats::runif(n * k)
                yb <- stats::rbeta(n * k, muK * phiK, (1 - muK) * phiK)
                ifelse(u < p0, 0, ifelse(u > 1 - p1, 1, yb))
              },
              beta = stats::rbeta(n * k, muK * phiK, (1 - muK) * phiK),
              gaussian = stats::rnorm(n * k, muK, phiK),
              stop(sprintf("No sampler for family '%s'.", fam)))
  matrix(y, nrow = n, ncol = k)
}

# row-wise percentile limits of a cases x replicates matrix
.boot_q <- function(M, probs) {
  q <- apply(M, 1, stats::quantile, probs = probs, na.rm = TRUE, names = FALSE)
  matrix(q, ncol = 2, byrow = TRUE)
}

# share of replicates below the estimate, ties counted half (rows = cases)
.boot_p_below <- function(M, est) {
  vapply(seq_len(nrow(M)), function(i) {
    m <- M[i, ]; m <- m[is.finite(m)]
    if (!length(m) || !is.finite(est[i])) return(NA_real_)
    (sum(m < est[i]) + 0.5 * sum(m == est[i])) / length(m)
  }, numeric(1))
}

# interval limits per case (rows = cases, cols = replicates).
# percentile: quantiles at probs. bc (bias-corrected percentile, Efron 1981):
# z0 = qnorm(share of replicates below the estimate); limits are the quantiles at
# pnorm(2 * z0 + qnorm(probs)). bca (Efron 1987): with acceleration a (one per
# case, from .boot_accel()), the quantiles at pnorm(z0 + (z0 + za) / (1 - a (z0 + za)));
# a = 0 gives bc. NA when the estimate lies outside the replicates, the
# acceleration is unavailable, or 1 - a (z0 + za) <= 0 (the adjustment breaks down).
.boot_limits <- function(M, est, probs, method, accel = NULL) {
  if (method == "percentile") return(.boot_q(M, probs))
  if (method == "bca" && (is.null(accel) || length(accel) != nrow(M))) {
    stop("Internal error: interval = \"bca\" needs one acceleration value per row.", call. = FALSE)
  }
  za <- stats::qnorm(probs)
  p <- .boot_p_below(M, est)
  out <- matrix(NA_real_, nrow(M), 2)
  for (i in seq_len(nrow(M))) {
    if (!is.finite(p[i]) || p[i] <= 0 || p[i] >= 1) next
    z0 <- stats::qnorm(p[i])
    a <- if (method == "bca") accel[i] else 0
    if (!is.finite(a)) next
    den <- 1 - a * (z0 + za)
    if (any(den <= 0)) next
    m <- M[i, ]; m <- m[is.finite(m)]
    out[i, ] <- stats::quantile(m, stats::pnorm(z0 + (z0 + za) / den), names = FALSE)
  }
  out
}

# BCa acceleration per case from jackknife values (rows = cases, cols = leave-one-out
# fits): a = sum(d^3) / (6 * sum(d^2)^1.5), d = mean - value (Efron 1987;
# DiCiccio & Efron 1996). 0 when all jackknife values are equal; NA with < 3 finite values.
.boot_accel <- function(J) {
  vapply(seq_len(nrow(J)), function(i) {
    v <- J[i, ]; v <- v[is.finite(v)]
    if (length(v) < 3L) return(NA_real_)
    d <- mean(v) - v
    s2 <- sum(d^2)
    if (s2 <= 0) return(0)
    sum(d^3) / (6 * s2^1.5)
  }, numeric(1))
}

# estimate, bootstrap SE, bias, p_below and interval limits; M = replicates x terms
.boot_coef_table <- function(est, M, probs, method = "percentile", MJ = NULL) {
  accel <- if (method == "bca") .boot_accel(t(MJ)) else NULL
  lim <- .boot_limits(t(M), unname(est), probs, method, accel)
  data.frame(term = names(est), estimate = unname(est), boot_se = unname(apply(M, 2, stats::sd, na.rm = TRUE)),
             boot_bias = unname(colMeans(M, na.rm = TRUE)) - unname(est),
             p_below = .boot_p_below(t(M), unname(est)),
             lower = lim[, 1], upper = lim[, 2], row.names = NULL, stringsAsFactors = FALSE)
}

# Wald intervals for the free ordbeta cutpoints from the model's own sdreport (TMB):
# estimate +/- z * SE. Rows psi1, psi2 (NA where fixed or unavailable), with the
# reason when unavailable. The sdreport's "psi" rows are the free cutpoints in order;
# their estimates are checked against the extracted cutpoints.
.boot_psi_wald <- function(model, psi0, psi_fixed, level) {
  ci <- matrix(NA_real_, 2, 2, dimnames = list(c("psi1", "psi2"), c("lower", "upper")))
  se_out <- c(psi1 = NA_real_, psi2 = NA_real_)
  fail <- function(why) list(ci = ci, se = se_out, reason = why)
  sdr <- tryCatch(model[["sdr"]], error = function(e) NULL)
  if (is.null(sdr)) return(fail("the model has no sdreport ($sdr)"))
  s <- tryCatch(summary(sdr, "fixed"), error = function(e) NULL)
  if (is.null(s) || !all(c("Estimate", "Std. Error") %in% colnames(s))) return(fail("summary(model$sdr, \"fixed\") gave no estimates/SEs"))
  r <- s[rownames(s) == "psi", , drop = FALSE]
  free <- which(!psi_fixed)
  if (nrow(r) != length(free)) return(fail(sprintf("%d 'psi' rows in the sdreport for %d free cutpoint(s)", nrow(r), length(free))))
  est <- unname(r[, "Estimate"]); se <- unname(r[, "Std. Error"])
  if (!isTRUE(all.equal(est, unname(psi0[free]), tolerance = 1e-6))) return(fail("the sdreport's cutpoints differ from the extracted ones"))
  if (any(!is.finite(se) | se <= 0)) return(fail("no finite standard error (is the Hessian positive definite?)"))
  z <- stats::qnorm(1 - (1 - level) / 2)
  ci[free, ] <- cbind(est - z * se, est + z * se)
  se_out[free] <- se
  list(ci = ci, se = se_out, reason = NULL)
}

# Non-linear mean models: a function giving, for one parameter vector, the constants
# of the equation that predictions use, in the order deploy_mean_model() (v18)
# prints them: z_intercept, z_slope, nu (Richards), the linear terms, the predictor
# parameters (fixed ones included). z scale, NOT sign-reversed (the printout uses
# L = -z). With a deployment (dep_constants = its constants, possibly none): the
# linear terms reduced as deploy_mean_model() does (constants absorbed into
# z_intercept, factor contrast columns expanded into level terms, labelled
# "linear: <term>"); needs deploy_mean_model.R. Without one: the model's own
# linear coefficients (c_<column>), minus the columns that average_over sets to 0.
.boot_nl_equation_fun <- function(model, dep_constants, average_over) {
  sp <- model$spec
  li <- sp$lin_info
  cn <- names(model$coefficients)
  richards <- identical(sp$sigmoid, "richards")
  lin_fun <- if (is.null(li)) {
    function(cf) list(z0 = cf[["z_intercept"]], coef = numeric(0))
  } else if (!is.null(dep_constants)) {
    need <- c(".build_column_map", ".reduce_columns", ".format_piece_display")
    miss <- need[!vapply(need, exists, logical(1), mode = "function")]
    if (length(miss) > 0) stop(sprintf("source deploy_mean_model.R (v18+) to rebuild the deployed equation (missing: %s)", paste(miss, collapse = ", ")))
    cmap <- .build_column_map(li$terms, c("(Intercept)", li$columns), model$data, contrasts = li$contrasts, xlevels = li$xlevels)
    function(cf) {
      lc <- c("(Intercept)" = cf[["z_intercept"]], stats::setNames(unname(cf[paste0("c_", li$columns)]), li$columns))
      red <- .reduce_columns(lc, cmap, dep_constants, model$data)
      lab <- vapply(red$terms, function(t) paste(vapply(t$pieces, .format_piece_display, character(1)), collapse = "*"), character(1))
      list(z0 = red$beta0, coef = stats::setNames(vapply(red$terms, `[[`, numeric(1), "coef"), paste0("linear: ", lab)))
    }
  } else {
    keep <- li$columns[!.boot_nl_averaged_columns(li, model$data[model$rows, , drop = FALSE], average_over)]
    function(cf) list(z0 = cf[["z_intercept"]], coef = cf[paste0("c_", keep)])
  }
  function(cf) {
    cf <- stats::setNames(as.numeric(cf), cn)
    l <- lin_fun(cf)
    th <- c(z_intercept = l$z0, z_slope = cf[["z_slope"]], if (richards) c(nu = cf[["nu"]]), l$coef, cf[sp$params])
    if (anyDuplicated(names(th))) stop(sprintf("duplicate equation term names: %s", paste(unique(names(th)[duplicated(names(th))]), collapse = ", ")))
    list(coef = th, label = stats::setNames(names(th), names(th)))
  }
}

# which linear-term columns average_over sets to 0 (the rule of .nl_linear_matrix():
# every column of a term that involves an averaged variable)
.boot_nl_averaged_columns <- function(li, data, average_over) {
  vars_avg <- intersect(average_over, all.vars(li$terms))
  if (length(vars_avg) == 0L) return(rep(FALSE, length(li$columns)))
  d <- data[1, , drop = FALSE]
  for (v in intersect(names(li$xlevels), names(d))) if (is.factor(d[[v]])) attr(d[[v]], "contrasts") <- NULL
  mf <- stats::model.frame(li$terms, d, xlev = li$xlevels, na.action = stats::na.pass)
  mm <- stats::model.matrix(li$terms, mf, contrasts.arg = li$contrasts)
  asg <- attr(mm, "assign")[match(li$columns, colnames(mm))]
  if (anyNA(asg)) stop("the linear-term columns could not be matched to the model's terms")
  vapply(asg, function(k) k > 0 && any(all.vars(stats::reformulate(li$term_labels[k])) %in% vars_avg), logical(1))
}

# coefficients of the deployed (printed) equation for one coefficient vector:
# constants absorbed, affine shifts folded, un-scaled to raw units (not simplified)
.boot_equation_coefs <- function(cf, cmap, constants_model, data, scaling) {
  red <- .reduce_columns(cf, cmap, constants_model, data)
  ae <- .expand_affine_pieces(red$beta0, red$terms)
  if (length(scaling) > 0) ae <- .unscale_reduced(ae$beta0, ae$terms, scaling)
  keys <- names(ae$terms)
  lab <- vapply(ae$terms, function(t) paste(vapply(t$pieces, .format_piece_display, character(1)), collapse = ":"), character(1))
  list(coef = c("(Intercept)" = ae$beta0, stats::setNames(vapply(ae$terms, `[[`, numeric(1), "coef"), keys)),
       label = c("(Intercept)" = "(Intercept)", stats::setNames(lab, keys)))
}

# ---- S3 methods ------------------------------------------------------------------
print.boot_mean_model <- function(x, digits = 4, ...) {
  s <- x$settings
  cat("<boot_mean_model>\n")
  cat(sprintf("Cluster bootstrap: %d of %d replicates usable (%.0f s). Clusters: %d '%s'%s.\n",
              s$B_ok, s$B, s$elapsed_sec, s$n_clusters, s$cluster,
              if (is.null(s$strata)) ", unstratified" else sprintf(", resampled within strata of %s", paste(s$strata, collapse = "/"))))
  if (!is.null(s$strata)) {
    cat("  strata (clusters):", paste(sprintf("%s: %d", names(s$strata_sizes), as.integer(s$strata_sizes)), collapse = "; "), "\n")
  }
  if (identical(s$resample, "crossed")) {
    cat(sprintf("Crossed resampling: stimulus rows also resampled%s (%s). Target: new participants AND new comparable stimuli.\n",
                if (is.null(s$stimulus_strata)) ", unstratified" else sprintf(" within strata of %s", paste(s$stimulus_strata, collapse = "/")),
                paste(sprintf("%s: %d", names(s$stimulus_strata_sizes), as.integer(s$stimulus_strata_sizes)), collapse = "; ")))
  } else {
    cat("Stimuli fixed (resample = \"clusters\"): intervals are conditional on this stimulus set.\n")
  }
  cat(sprintf("Stimulus response: %s of trial column '%s' per %s (%s), replacing model column '%s'. Rows per replicate: %s.\n",
              s$stat, s$response, paste(s$by, collapse = " + "), s$by_source, s$target,
              paste(unique(s$rows_per_replicate), collapse = "-")))
  cat(sprintf("Intervals: %s, level %.3g.", switch(s$interval, bc = "bias-corrected percentile (BC)",
                                                   bca = "bias-corrected and accelerated (BCa)", "percentile"), s$level))
  if (isTRUE(s$nl) && !isTRUE(s$nl_deployed)) {
    if (length(s$average_over) > 0) cat(sprintf(" Predictions average over %s (its linear-term columns set to 0).", paste(s$average_over, collapse = ", ")))
  } else if (length(s$constants) > 0) {
    cat(sprintf(" Predictions use the deployed constants (%s).",
                paste(sprintf("%s = %s", names(s$constants), unlist(s$constants)), collapse = ", ")))
  }
  cat("\n")
  cat(sprintf("Back-transform of predictions: %s\n", s$back_transform$note))
  if (!is.null(s$smoothing)) {
    sm <- s$smoothing
    cat(sprintf(paste0("Smoothed bootstrap: %d trial rows (%d stimuli) shrunk and jittered (Gaussian sigma = %.3g = %.3g x step %.3g)%s%s.\n"),
                sm$n_rows, sm$n_stimuli, sm$sigma, sm$bw, sm$step,
                if (sm$recentre != "none") sprintf("; replicate aggregates recentred (%s) on the originals (|shift| median %.3g, max %.3g)",
                                                   sm$recentre, stats::median(abs(sm$shift[sm$shift != 0])), max(abs(sm$shift))) else ", not recentred",
                if (!is.null(sm$regrid)) sprintf("; then stochastically rounded to a %.3g grid (mean-preserving)", sm$regrid) else ""))
  }
  if (s$interval %in% c("bc", "bca") && s$B_ok < 1000) {
    cat(sprintf("  NOTE: only %d usable replicates; bias-corrected limits use more extreme quantiles and need B of about 1000-2000 or more (fine for testing).\n", s$B_ok))
  } else if (s$B_ok < 1000) {
    cat(sprintf("  NOTE: only %d usable replicates; percentile limits are imprecise below ~1000 (fine for testing).\n", s$B_ok))
  }
  if (s$interval %in% c("bc", "bca")) {
    n_na <- sum(is.na(x$predictions$lower)) + sum(is.na(x$coef_model$lower))
    if (n_na > 0) {
      cat(sprintf("  NOTE: %d bias-corrected interval(s) are NA: the estimate lies outside all its replicates%s.\n", n_na,
                  if (s$interval == "bca") ", or the acceleration made the adjustment break down (|a| large)" else ""))
    }
  }
  jk <- x$replicates$jackknife
  if (!is.null(jk)) {
    cat(sprintf("  BCa acceleration from %d leave-one-cluster-out fits%s%s.\n", jk$n - jk$n_failed,
                if (jk$n_failed > 0) sprintf(" (%d failed and were left out)", jk$n_failed) else "",
                if (isTRUE(jk$n_not_converged > 0)) sprintf("; %d did not report convergence (kept)", jk$n_not_converged) else ""))
  }
  if (s$unmatched_trial_rows > 0) {
    cat(sprintf("  NOTE: %d trial rows match no stimulus row and were ignored; %d clusters with no matching trials at all were dropped from the resampling pool. Check that this is intended (e.g. excluded conditions).\n",
                s$unmatched_trial_rows, s$unmatched_clusters))
  }
  n_wald <- sum(x$coef_model$ci == "Wald")
  if (n_wald > 0) {
    cat(sprintf(paste0("  NOTE: %d cutpoint interval(s) are the model's Wald intervals (column ci): their bootstrap replicates sit ",
                       "almost entirely on one side of the estimate, a systematic shift from resampling (see note).\n"), n_wald))
  }
  if (!is.null(x$checks$equation_unavailable)) {
    cat(sprintf("  NOTE: equation coefficient intervals unavailable ($coef_equation is NULL): %s\n", x$checks$equation_unavailable))
  }
  if (x$checks$replicates_design_unchecked > 0) {
    cat(sprintf("  NOTE: the refit design could not be compared with the deployed design for %d usable replicate(s) (rows used or model matrix unavailable); they were kept unchecked.\n",
                x$checks$replicates_design_unchecked))
  }
  if (isTRUE(s$has_weights)) cat("  NOTE: the model has weights; they are kept from the stimulus-level data, NOT recomputed for each replicate.\n")
  nb <- sum(grepl("^off-centre", x$coef_model$note))
  if (nb > 0 || s$pred_off_centre > 0) {
    cat(sprintf(paste0("  NOTE: for %d coefficient(s) and %d prediction row(s) the share of replicates below the estimate (p_below) ",
                       "lies outside 0.4-0.6: the replicate distribution is off-centre, so the percentile limits are shifted ",
                       "relative to the estimate. See the p_below and bias columns.\n"), nb, s$pred_off_centre))
  }
  
  cat(if (isTRUE(s$nl)) "\nModel parameters (estimated ones):\n" else "\nModel coefficients (link scale):\n")
  print(format(x$coef_model, digits = digits), row.names = FALSE)
  if (!is.null(x$coef_equation)) {
    cat(paste0(if (isTRUE(s$nl)) "\nEquation constants (as predictions use them; z scale, i.e. NOT sign-reversed: the deployed printout uses L = -z" else
      "\nDeployed-equation coefficients (raw units, constants absorbed, unsimplified; eta scale, i.e. NOT sign-reversed for logit",
      if (identical(s$family, "ordbeta")) "; cutpoints as printed, unchanged by the deployment" else "", "):\n"))
    print(format(x$coef_equation, digits = digits), row.names = FALSE)
  }
  cat(sprintf("\nPredictions (%d rows; first 6):\n", nrow(x$predictions)))
  print(format(utils::head(x$predictions), digits = digits), row.names = FALSE)
  if (s$prediction_intervals) {
    cat(sprintf(paste0("Prediction intervals: %d draws per replicate from each refit's fitted distribution (a new stimulus-level ",
                       "value, i.e. a panel aggregate like those fitted), using the %s dispersion. Dispersion evaluated with the same ",
                       "constants as the mean; a factor fixed at a contrast code is averaged on the log-dispersion scale.\n"),
                s$pi_draws, if (s$pi_dispersion == "original") "ORIGINAL fit's" else "replicates' own"))
  }
  f <- x$failures
  if (f$n_failed > 0) {
    cat(sprintf("\nDiscarded replicates: %d\n", f$n_failed))
    print(f$reasons)
  }
  if (length(f$warnings) > 0) {
    cat("\nWarnings during refits (count over replicates, top 5):\n")
    print(utils::head(f$warnings, 5))
  }
  if (isTRUE(f$n_not_converged > 0)) {
    cat(sprintf("Usable replicates whose local refit did not report convergence: %d (%.0f%%); they are KEPT. If many, check the full-data fit and the bounds.\n",
                f$n_not_converged, 100 * f$n_not_converged / s$B_ok))
  }
  if (f$n_without_pd_hessian > 0) {
    unident <- any(grepl("^not identified", x$coef_model$note))
    share <- f$n_without_pd_hessian / s$B_ok
    cat(sprintf("Usable replicates without a positive-definite Hessian: %d (%.0f%%); they are KEPT (excluding them would select replicates non-randomly). %s\n",
                f$n_without_pd_hessian, 100 * share,
                if (unident) "Likely cause: an unidentified ordbeta cutpoint (see notes); fixing it via start/map removes this." else
                  if (share > 0.1) "WARNING: no unidentified cutpoint explains this; check for weakly identified parameters." else ""))
  }
  invisible(x)
}

# ---- Predictions from an existing run (no refitting) -------------------------
predict.boot_mean_model <- function(object, newdata = NULL, model, target = c("deployed", "original"),
                                    level = NULL, interval = NULL, prediction_intervals = FALSE,
                                    pi_draws = NULL, pi_dispersion = NULL, seed = NULL,
                                    marginal_over = NULL, marginal_data = NULL, ...) {
  target <- match.arg(target)
  if (!inherits(object, "boot_mean_model")) stop("object must be a boot_mean_model() result.", call. = FALSE)
  if (missing(model)) stop("Give model = the deploy_mean_model() object (or nl_mean_model) the run was made from.", call. = FALSE)
  if (...length() > 0) {
    nm <- names(list(...)); nm <- if (is.null(nm)) rep("", ...length()) else nm
    stop(sprintf("Unknown argument(s): %s.", paste(ifelse(nm == "", "(unnamed)", nm), collapse = ", ")), call. = FALSE)
  }
  if (!is.null(marginal_over)) {
    return(.boot_predict_marginal(object, newdata = newdata, model = model, target = target, level = level,
                                  interval = interval, prediction_intervals = prediction_intervals,
                                  marginal_over = marginal_over, marginal_data = marginal_data))
  }
  if (!is.null(marginal_data)) stop("marginal_data is used only with marginal_over.", call. = FALSE)
  if (is.null(level)) level <- object$settings$level
  if (!(is.numeric(level) && length(level) == 1L && level > 0 && level < 1)) stop("level must be a single number in (0, 1).", call. = FALSE)
  interval <- if (is.null(interval)) object$settings$interval else match.arg(interval, c("percentile", "bc", "bca"))
  JK <- object$replicates$jackknife
  if (interval == "bca" && is.null(JK)) {
    stop("interval = \"bca\" needs the run's jackknife fits: re-run boot_mean_model() with interval = \"bca\".", call. = FALSE)
  }
  probs <- c((1 - level) / 2, 1 - (1 - level) / 2)
  
  if (isTRUE(object$settings$nl)) {
    # ---- run made from an nl_mean_model ----------------------------------------------
    run_dep <- isTRUE(object$settings$nl_deployed)
    if (inherits(model, "deployed_nl_mean_model")) {
      if (!run_dep || !identical(attr(model, "constants"), object$settings$constants)) {
        stop("The run was not made from this nl deployment (different constants, or made from the nl_mean_model itself).", call. = FALSE)
      }
      model <- attr(model, "model")
    } else if (inherits(model, "nl_mean_model")) {
      if (run_dep && target == "deployed") {
        stop("This run was made from an nl deployment: give model = that deploy_mean_model() object (or target = \"original\").", call. = FALSE)
      }
    } else {
      stop("This run was made from a non-linear mean model: give model = that nl_mean_model (or its deployment).", call. = FALSE)
    }
    if (isTRUE(prediction_intervals)) stop("Prediction intervals are not available for nl_mean_model runs.", call. = FALSE)
    CF <- object$replicates$coef
    est_run <- object$coef_model$estimate[match(model$estimated, object$coef_model$term)]
    if (is.null(CF) || !identical(colnames(CF), names(model$coefficients)) || anyNA(est_run) ||
        !isTRUE(all.equal(as.numeric(est_run), as.numeric(model$coefficients[model$estimated]), tolerance = 1e-8)) ||
        (length(model$fixed) > 0 && !isTRUE(all.equal(as.numeric(CF[1, names(model$fixed)]), as.numeric(model$fixed))))) {
      stop("The run's parameters do not match this model: it was not made from it.", call. = FALSE)
    }
    av <- if (target == "deployed") object$settings$average_over else NULL
    lvc <- if (target == "deployed" && run_dep) object$settings$nl_level_constants else list()
    nmc <- if (target == "deployed" && run_dep) object$settings$nl_numeric_constants else list()
    li <- model$spec$lin_info
    stim <- model$data
    rows_used <- model$rows
    if (is.null(newdata)) newdata <- stim[rows_used, , drop = FALSE]
    newdata <- as.data.frame(newdata)
    if (nrow(newdata) == 0L) stop("newdata has no rows.", call. = FALSE)
    need <- unique(c(model$spec$vars, if (!is.null(li)) setdiff(all.vars(li$terms), c(av, names(lvc), names(nmc)))))
    miss <- setdiff(need, names(newdata))
    if (length(miss) > 0) stop(sprintf("newdata is missing required column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
    if (!is.null(av)) .nl_check_average(li, av)
    nd_eval <- if (is.null(li)) newdata else .nl_apply_constants(newdata, li, lvc, nmc)
    L <- if (is.null(li)) NULL else .nl_linear_matrix(li, nd_eval, av)
    E <- matrix(vapply(seq_len(nrow(CF)), function(b) .nl_mean(CF[b, ], nd_eval, L, model$spec), numeric(nrow(newdata))),
                nrow = nrow(newdata))
    E0 <- .nl_mean(model$coefficients, nd_eval, L, model$spec)
    bt_info <- object$settings$back_transform
    inv <- if (is.function(bt_info$inverse)) bt_info$inverse else identity
    E_out <- matrix(inv(as.vector(E)), nrow = nrow(E))
    E0_out <- inv(E0)
    if (sum(is.finite(E) & !is.finite(E_out)) + sum(is.finite(E0) & !is.finite(E0_out)) > 0) {
      stop("The run's back-transform gave non-finite values for these predictions.", call. = FALSE)
    }
    EJ_out <- NULL
    if (!is.null(JK)) {
      EJ <- matrix(vapply(seq_len(nrow(JK$coef)), function(j) .nl_mean(JK$coef[j, ], nd_eval, L, model$spec), numeric(nrow(newdata))),
                   nrow = nrow(newdata))
      EJ_out <- matrix(inv(as.vector(EJ)), nrow = nrow(EJ))
    }
    ci <- .boot_limits(E_out, E0_out, probs, interval, if (interval == "bca") .boot_accel(EJ_out) else NULL)
    pred <- data.frame(estimate = E0_out, bias = rowMeans(E_out, na.rm = TRUE) - E0_out,
                       p_below = .boot_p_below(E_out, E0_out), lower = ci[, 1], upper = ci[, 2])
    num_in <- need[vapply(need, function(v) v %in% names(stim) && is.numeric(stim[[v]]) && is.numeric(newdata[[v]]), logical(1))]
    outside <- vapply(seq_len(nrow(newdata)), function(i) {
      paste(num_in[vapply(num_in, function(v) {
        r <- range(stim[[v]][rows_used], na.rm = TRUE)
        x <- newdata[[v]][i]
        is.finite(x) && (x < r[1] - 1e-9 * max(1, abs(r[1])) || x > r[2] + 1e-9 * max(1, abs(r[2])))
      }, logical(1))], collapse = ", ")
    }, character(1))
    pred$outside_range <- outside
    id_cols <- intersect(names(newdata), unique(c(object$settings$by, need)))
    out <- list(
      predictions = cbind(newdata[, id_cols, drop = FALSE], pred),
      replicates = list(E = E_out, eta = NULL, E_jack = EJ_out),
      settings = list(target = target, level = level, interval = interval, B_ok = nrow(CF),
                      resample = if (is.null(object$settings$resample)) "clusters" else object$settings$resample,
                      constants = if (target != "deployed") NULL else if (run_dep) object$settings$constants else
                        if (!is.null(av)) list(average_over = paste(av, collapse = ", ")) else NULL,
                      back_transform = bt_info$type, prediction_intervals = FALSE,
                      n_outside_range = sum(outside != "")),
      checks = list(design_dev = NA_real_)
    )
    class(out) <- "boot_mean_predictions"
    return(out)
  }
  
  if (!inherits(model, "deployed_mean_model")) stop("'model' must be the deploy_mean_model() object the run was made from.", call. = FALSE)
  fit0 <- attr(model, "model")
  if (is.null(fit0)) stop("The deployed object has no attr(, \"model\"): re-run deploy_mean_model() (v17 or later).", call. = FALSE)
  env <- environment(model)
  spec <- env$spec
  scaling <- env$scaling
  numeric_codes <- env$numeric_codes
  constants_levels <- env$constants_levels
  cls <- if (inherits(fit0, "glmmTMB")) "glmmTMB" else "glmgee"
  
  # ---- the run must come from this deployment ----------------------------------
  CF <- object$replicates$coef
  if (is.null(CF)) stop("object has no stored replicate coefficients ($replicates$coef).", call. = FALSE)
  cf0 <- spec$coefficients
  est_run <- object$coef_model$estimate[match(colnames(CF), object$coef_model$term)]
  if (ncol(CF) != length(cf0) || anyNA(est_run) ||
      !isTRUE(all.equal(as.numeric(est_run), as.numeric(cf0), tolerance = 1e-8))) {
    stop("The run's coefficients do not match this deployment's model: it was not made from this deployment.", call. = FALSE)
  }
  if (!identical(object$settings$constants, attr(model, "constants"))) {
    stop("The run's deployment constants differ from this deployment's.", call. = FALSE)
  }
  inv_link <- .get_inverse_link(spec$link)
  fam <- object$settings$family
  ordb <- identical(fam, "ordbeta")
  PSI <- object$replicates$psi
  psi0 <- if (ordb) spec$mean_info$psi else NULL
  if (ordb && is.null(PSI)) stop("object has no stored replicate cutpoints ($replicates$psi).", call. = FALSE)
  
  # ---- design for newdata -----------------------------------------------------------
  stim <- .ensure_raw_columns(spec$data, scaling)
  idx0 <- .aligned_rows(spec)
  if (is.null(newdata)) newdata <- if (is.null(idx0)) stim else stim[idx0, , drop = FALSE]
  newdata <- as.data.frame(newdata)
  if (nrow(newdata) == 0L) stop("newdata has no rows.", call. = FALSE)
  if (target == "deployed") {
    need <- attr(model, "free_vars")
    miss <- setdiff(need, names(newdata))
    if (length(miss) > 0) stop(sprintf("newdata is missing required column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
    data_new <- .apply_scaling(newdata, scaling)
    for (v in names(constants_levels)) {
      data_new[[v]] <- if (!is.null(spec$xlevels[[v]])) as.character(constants_levels[[v]]) else constants_levels[[v]]
    }
    codes <- numeric_codes
    X <- .boot_design(spec, data_new, codes)
    eta0 <- as.numeric(X %*% cf0)
    eta_chk <- env$eta_with_constants(data_new)
    dev <- max(abs(eta0 - eta_chk), na.rm = TRUE)
    if (dev > 1e-7 * max(1, max(abs(eta_chk), na.rm = TRUE))) {
      stop(sprintf("The prediction design does not reproduce the deployed linear predictor (max|dev| = %.3g).", dev), call. = FALSE)
    }
    id_cols <- intersect(names(newdata), unique(c(object$settings$by, need)))
  } else {
    # every model variable, in raw units: the deployed inputs plus the variables the
    # deployment fixes (factor levels AND contrast codes; scaled ones by raw name)
    fixed_vars <- unique(c(names(constants_levels), names(numeric_codes)))
    fixed_raw <- vapply(fixed_vars, function(v) if (v %in% names(scaling)) scaling[[v]]$raw_name else v, character(1))
    need <- unique(c(attr(model, "free_vars"), unname(fixed_raw)))
    miss <- setdiff(need, names(newdata))
    if (length(miss) > 0) {
      stop(sprintf("target = \"original\": newdata is missing column(s): %s (the variables the deployment fixes are needed too).",
                   paste(miss, collapse = ", ")), call. = FALSE)
    }
    for (v in intersect(names(spec$xlevels), names(newdata))) {
      bad <- setdiff(unique(as.character(newdata[[v]])), spec$xlevels[[v]])
      if (length(bad) > 0) stop(sprintf("'%s' has value(s) not among the model's levels (%s): %s", v,
                                        paste(spec$xlevels[[v]], collapse = ", "), paste(bad, collapse = ", ")), call. = FALSE)
    }
    data_new <- .apply_scaling(newdata, scaling)
    for (v in intersect(names(spec$xlevels), names(data_new))) data_new[[v]] <- as.character(data_new[[v]])
    codes <- list()
    X <- .boot_design(spec, data_new, codes)
    eta0 <- as.numeric(X %*% cf0)
    dev <- NA_real_
    frozen <- exists("frozen_info", envir = env, inherits = FALSE) && NROW(env$frozen_info) > 0
    if (cls == "glmmTMB" && !frozen) {
      # (skipped with frozen data-dependent terms: glmmTMB would recompute them on newdata)
      # (warnings suppressed: glmmTMB warns of a contrasts mismatch whenever a
      #  factor in newdata carries default contrasts; the check is unaffected)
      eta_chk <- tryCatch(suppressWarnings(as.numeric(stats::predict(fit0, newdata = data_new, type = "link", re.form = NA))),
                          error = function(e) NULL)
      if (!is.null(eta_chk) && length(eta_chk) == length(eta0)) {
        dev <- max(abs(eta0 - eta_chk), na.rm = TRUE)
        if (dev > 1e-6 * max(1, max(abs(eta_chk), na.rm = TRUE))) {
          stop(sprintf("The prediction design does not reproduce glmmTMB's own linear predictor (max|dev| = %.3g).", dev), call. = FALSE)
        }
      }
    }
    id_cols <- intersect(names(newdata), unique(c(object$settings$by, need)))
  }
  
  # ---- E[y] from the stored replicates, back-transformed as in the run ------------
  ETA <- X %*% t(CF)
  E <- .boot_mean_map(ETA, inv_link, PSI)
  E0 <- as.numeric(.boot_mean_map(matrix(eta0, ncol = 1), inv_link, if (ordb) matrix(psi0, nrow = 1) else NULL))
  bt_info <- object$settings$back_transform
  inv <- if (is.function(bt_info$inverse)) bt_info$inverse else identity
  E_out <- matrix(inv(as.vector(E)), nrow = nrow(E))
  E0_out <- inv(E0)
  if (sum(is.finite(E) & !is.finite(E_out)) + sum(is.finite(E0) & !is.finite(E0_out)) > 0) {
    stop("The run's back-transform gave non-finite values for these predictions.", call. = FALSE)
  }
  EJ_out <- NULL
  if (!is.null(JK)) {
    EJ <- .boot_mean_map(X %*% t(JK$coef), inv_link, JK$psi)
    EJ_out <- matrix(inv(as.vector(EJ)), nrow = nrow(EJ))
  }
  ci <- .boot_limits(E_out, E0_out, probs, interval, if (interval == "bca") .boot_accel(EJ_out) else NULL)
  pred <- data.frame(estimate = E0_out, bias = rowMeans(E_out, na.rm = TRUE) - E0_out,
                     p_below = .boot_p_below(E_out, E0_out), lower = ci[, 1], upper = ci[, 2])
  
  # ---- prediction intervals (optional) ----------------------------------------------
  if (isTRUE(prediction_intervals)) {
    if (cls != "glmmTMB" || !fam %in% c("ordbeta", "beta", "gaussian")) {
      stop("Prediction intervals are implemented for glmmTMB ordbeta, beta and gaussian models only.", call. = FALSE)
    }
    if (isTRUE(spec$has_re)) stop("Prediction intervals are not implemented for models with random effects.", call. = FALSE)
    if (is.null(pi_dispersion)) pi_dispersion <- object$settings$pi_dispersion
    pi_dispersion <- match.arg(pi_dispersion, c("original", "replicate"))
    if (is.null(pi_draws)) pi_draws <- if (isTRUE(object$settings$prediction_intervals)) object$settings$pi_draws else 10L
    if (!(is.numeric(pi_draws) && length(pi_draws) == 1L && pi_draws >= 1 && pi_draws == round(pi_draws))) {
      stop("pi_draws must be a single positive whole number.", call. = FALSE)
    }
    dform <- tryCatch(fit0[["modelInfo"]][["allForm"]][["dispformula"]], error = function(e) NULL)
    if (is.null(dform)) dform <- ~1
    if (exists(".DATA_SUMMARY_FNS") && any(all.names(dform) %in% .DATA_SUMMARY_FNS)) {
      stop("The dispersion formula contains a data-dependent term (e.g. mean(x)); not supported.", call. = FALSE)
    }
    disp0 <- glmmTMB::fixef(fit0)$disp
    X_disp <- .boot_disp_design(dform, data_new, stim, spec, codes)
    if (!identical(colnames(X_disp), names(disp0))) stop("Dispersion design columns do not match the model's dispersion coefficients.", call. = FALSE)
    if (pi_dispersion == "replicate") {
      if (is.null(object$replicates$disp)) {
        stop("pi_dispersion = \"replicate\" needs the run's replicate dispersion: re-run with prediction_intervals = TRUE, or use \"original\".", call. = FALSE)
      }
      LPHI <- X_disp %*% t(object$replicates$disp)
    } else {
      LPHI <- matrix(as.numeric(X_disp %*% disp0), nrow = nrow(X_disp), ncol = ncol(ETA))
    }
    if (!is.null(seed)) {
      seed_old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
      on.exit({
        if (!is.null(seed_old)) assign(".Random.seed", seed_old, envir = globalenv())
        else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
      }, add = TRUE)
      set.seed(seed)
    }
    pi_draws <- as.integer(pi_draws)
    draws <- matrix(NA_real_, nrow(ETA), ncol(ETA) * pi_draws)
    for (b in seq_len(ncol(ETA))) {
      cols <- (b - 1L) * pi_draws + seq_len(pi_draws)
      draws[, cols] <- .boot_draw(fam, ETA[, b], exp(LPHI[, b]), if (ordb) PSI[b, ] else NULL, inv_link, pi_draws)
    }
    ci_P <- matrix(inv(as.vector(.boot_q(draws, probs))), ncol = 2)
    if (isTRUE(bt_info$decreasing)) ci_P <- ci_P[, 2:1, drop = FALSE]
    pred$pi_lower <- ci_P[, 1]
    pred$pi_upper <- ci_P[, 2]
  }
  
  # ---- extrapolation flag: numeric inputs outside the model data's range ------------
  rows_used <- if (is.null(idx0)) seq_len(nrow(stim)) else idx0
  num_in <- need[vapply(need, function(v) v %in% names(stim) && is.numeric(stim[[v]]) && is.numeric(newdata[[v]]), logical(1))]
  outside <- vapply(seq_len(nrow(newdata)), function(i) {
    paste(num_in[vapply(num_in, function(v) {
      r <- range(stim[[v]][rows_used], na.rm = TRUE)
      x <- newdata[[v]][i]
      is.finite(x) && (x < r[1] - 1e-9 * max(1, abs(r[1])) || x > r[2] + 1e-9 * max(1, abs(r[2])))
    }, logical(1))], collapse = ", ")
  }, character(1))
  pred$outside_range <- outside
  
  out <- list(
    predictions = cbind(newdata[, id_cols, drop = FALSE], pred),
    replicates = list(E = E_out, eta = ETA, E_jack = EJ_out),
    settings = list(target = target, level = level, interval = interval, B_ok = ncol(ETA),
                    resample = if (is.null(object$settings$resample)) "clusters" else object$settings$resample,
                    constants = if (target == "deployed") attr(model, "constants") else NULL,
                    back_transform = bt_info$type, prediction_intervals = isTRUE(prediction_intervals),
                    n_outside_range = sum(outside != "")),
    checks = list(design_dev = dev)
  )
  class(out) <- "boot_mean_predictions"
  out
}

# ---- predictions averaged over the empirical distribution of some inputs -----------
# Each newdata row is crossed with every combination of the marginal_over variables
# that occurs in marginal_data; predictions (point estimate and every replicate) are
# averaged within each newdata row, weighted by how often the combination occurs.
.boot_predict_marginal <- function(object, newdata, model, target, level, interval, prediction_intervals,
                                   marginal_over, marginal_data) {
  if (isTRUE(prediction_intervals)) {
    stop("Prediction intervals are not available with marginal_over (they would be mixtures over the combinations).", call. = FALSE)
  }
  if (!(is.character(marginal_over) && length(marginal_over) >= 1L && !anyNA(marginal_over) && !anyDuplicated(marginal_over))) {
    stop("marginal_over must be distinct variable names.", call. = FALSE)
  }
  
  # ---- the inputs this target reads, and the default data for the distribution -------
  if (isTRUE(object$settings$nl)) {
    m <- if (inherits(model, "deployed_nl_mean_model")) attr(model, "model") else model
    if (!inherits(m, "nl_mean_model")) stop("This run was made from a non-linear mean model: give model = that nl_mean_model (or its deployment).", call. = FALSE)
    li <- m$spec$lin_info
    lin_vars <- if (is.null(li)) character(0) else all.vars(li$terms)
    fixed_by_dep <- if (target == "deployed") {
      unique(c(object$settings$average_over, names(object$settings$nl_level_constants), names(object$settings$nl_numeric_constants)))
    } else character(0)
    inputs <- setdiff(unique(c(m$spec$vars, lin_vars)), fixed_by_dep)
    default_data <- m$data[m$rows, , drop = FALSE]
    xlev <- if (is.null(li)) list() else li$xlevels
  } else {
    if (!inherits(model, "deployed_mean_model")) stop("'model' must be the deploy_mean_model() object the run was made from.", call. = FALSE)
    env <- environment(model)
    sc <- env$scaling
    fixed_vars <- unique(c(names(env$constants_levels), names(env$numeric_codes)))
    fixed_raw <- unname(vapply(fixed_vars, function(v) if (v %in% names(sc)) sc[[v]]$raw_name else v, character(1)))
    fixed_by_dep <- if (target == "deployed") fixed_raw else character(0)
    inputs <- unique(c(attr(model, "free_vars"), if (target == "original") fixed_raw))
    stim <- .ensure_raw_columns(env$spec$data, sc)
    idx0 <- .aligned_rows(env$spec)
    default_data <- if (is.null(idx0)) stim else stim[idx0, , drop = FALSE]
    xlev <- env$spec$xlevels
  }
  by_dep <- intersect(marginal_over, fixed_by_dep)
  if (length(by_dep) > 0) {
    stop(sprintf(paste0("%s fixed by the deployment for target = \"deployed\", so averaging over it would change nothing. ",
                        "Use target = \"original\" to average over it with its empirical shares."),
                 paste(sprintf("'%s' is", by_dep), collapse = " and ")), call. = FALSE)
  }
  not_in <- setdiff(marginal_over, inputs)
  if (length(not_in) > 0) {
    stop(sprintf("marginal_over names variable(s) the predictions do not use: %s (inputs: %s).",
                 paste(not_in, collapse = ", "), paste(inputs, collapse = ", ")), call. = FALSE)
  }
  
  # ---- empirical joint distribution of the marginal_over variables -------------------
  md <- if (is.null(marginal_data)) default_data else as.data.frame(marginal_data)
  miss_md <- setdiff(marginal_over, names(md))
  if (length(miss_md) > 0) stop(sprintf("marginal_data is missing column(s): %s", paste(miss_md, collapse = ", ")), call. = FALSE)
  md <- md[, marginal_over, drop = FALSE]
  n_na <- sum(!stats::complete.cases(md))
  md <- md[stats::complete.cases(md), , drop = FALSE]
  if (nrow(md) == 0L) stop("marginal_data has no complete rows for the marginal_over variables.", call. = FALSE)
  key <- do.call(paste, c(lapply(md, as.character), sep = "\r"))
  tab <- table(key)
  combos <- md[match(names(tab), key), , drop = FALSE]
  rownames(combos) <- NULL
  w <- as.numeric(tab) / sum(tab)
  # factor values the model has no level for would give NA predictions
  for (v in intersect(marginal_over, names(xlev))) {
    bad <- setdiff(unique(as.character(combos[[v]])), xlev[[v]])
    if (length(bad) > 0) {
      stop(sprintf("marginal_data: '%s' has value(s) not among the model's levels (%s): %s", v,
                   paste(xlev[[v]], collapse = ", "), paste(bad, collapse = ", ")), call. = FALSE)
    }
  }
  
  # ---- newdata crossed with the combinations -------------------------------------------
  if (is.null(newdata)) stop("Give newdata (the rows to average over the marginal_over variables at).", call. = FALSE)
  nd <- as.data.frame(newdata)
  if (nrow(nd) == 0L) stop("newdata has no rows.", call. = FALSE)
  replaced <- intersect(marginal_over, names(nd))
  nd <- nd[, setdiff(names(nd), marginal_over), drop = FALSE]
  n <- nrow(nd); k <- nrow(combos)
  B_run <- NROW(object$replicates$coef)
  if (as.numeric(n) * k * B_run > 1e8) {
    warning(sprintf("%d rows x %d combinations x %d replicates: a large replicate matrix; consider fewer rows.", n, k, B_run),
            call. = FALSE)
  }
  grp <- rep(seq_len(n), each = k)
  long <- cbind(nd[grp, , drop = FALSE], combos[rep(seq_len(k), times = n), , drop = FALSE])
  rownames(long) <- NULL
  w_long <- rep(w, times = n)
  
  inner <- predict.boot_mean_model(object, newdata = long, model = model, target = target, level = level, interval = interval)
  E_long <- inner$replicates$E
  est_long <- inner$predictions$estimate
  if (nrow(E_long) != nrow(long) || length(est_long) != nrow(long)) stop("Internal error: prediction rows do not match.", call. = FALSE)
  
  # ---- weighted averages within each newdata row, replicate by replicate -------------
  E_avg <- rowsum(E_long * w_long, grp, reorder = TRUE)
  est <- as.numeric(rowsum(est_long * w_long, grp, reorder = TRUE))
  dimnames(E_avg) <- NULL
  EJ_avg <- NULL
  if (!is.null(inner$replicates$E_jack)) {
    EJ_avg <- rowsum(inner$replicates$E_jack * w_long, grp, reorder = TRUE)
    dimnames(EJ_avg) <- NULL
  }
  level <- inner$settings$level; interval <- inner$settings$interval
  probs <- c((1 - level) / 2, 1 - (1 - level) / 2)
  ci <- .boot_limits(E_avg, est, probs, interval, if (interval == "bca") .boot_accel(EJ_avg) else NULL)
  pred <- data.frame(estimate = est, bias = rowMeans(E_avg, na.rm = TRUE) - est,
                     p_below = .boot_p_below(E_avg, est), lower = ci[, 1], upper = ci[, 2])
  flags <- split(inner$predictions$outside_range, grp)
  pred$outside_range <- vapply(flags, function(f) paste(unique(unlist(strsplit(f[f != ""], ", ", fixed = TRUE))), collapse = ", "),
                               character(1), USE.NAMES = FALSE)
  id_cols <- setdiff(intersect(names(nd), names(inner$predictions)), names(pred))
  
  st <- inner$settings
  st$n_outside_range <- sum(pred$outside_range != "")
  st$marginal_over <- marginal_over
  st$marginal_weights <- cbind(combos, weight = w)
  st$marginal_n <- nrow(md)
  st$marginal_n_dropped_na <- n_na
  st$marginal_replaced <- replaced
  st$marginal_data_default <- is.null(marginal_data)
  out <- list(predictions = cbind(nd[, id_cols, drop = FALSE], pred),
              replicates = list(E = E_avg, eta = NULL, E_jack = EJ_avg),
              settings = st, checks = inner$checks)
  class(out) <- "boot_mean_predictions"
  out
}

print.boot_mean_predictions <- function(x, digits = 4, n = 10L, ...) {
  s <- x$settings
  cat("<boot_mean_predictions>\n")
  cat(sprintf("Target: %s. %d rows; %d replicates (%s resampling); %s %.0f%% intervals; back-transform: %s.\n",
              if (s$target == "deployed") sprintf("deployed function (constants: %s)",
                                                  if (length(s$constants) == 0) "none" else
                                                    paste(sprintf("%s = %s", names(s$constants), unlist(s$constants)), collapse = ", "))
              else "original model at the given values (no deployment constants)",
              nrow(x$predictions), s$B_ok, s$resample, s$interval, 100 * s$level, s$back_transform))
  if (length(s$marginal_over) > 0) {
    cat(sprintf(paste0("Averaged over %s: %d combination(s), weighted by their shares in %s (%d rows%s); the average is ",
                       "taken on the response scale, for the estimate and every replicate.%s\n"),
                paste(s$marginal_over, collapse = ", "), nrow(s$marginal_weights),
                if (isTRUE(s$marginal_data_default)) "the model's data" else "marginal_data", s$marginal_n,
                if (s$marginal_n_dropped_na > 0) sprintf("; %d with missing values dropped", s$marginal_n_dropped_na) else "",
                if (length(s$marginal_replaced) > 0) sprintf(" newdata's own %s ignored.", paste(s$marginal_replaced, collapse = ", ")) else ""))
  }
  if (s$n_outside_range > 0) {
    cat(sprintf("%d row(s) outside the range of the model's data (see outside_range): intervals there assume the model's form holds.\n",
                s$n_outside_range))
  }
  print(utils::head(x$predictions, n), digits = digits, row.names = FALSE)
  if (nrow(x$predictions) > n) cat(sprintf("... %d more rows ($predictions).\n", nrow(x$predictions) - n))
  invisible(x)
}