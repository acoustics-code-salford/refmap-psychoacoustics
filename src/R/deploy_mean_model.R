require(reformulas)
require(lme4)
require(brms)
require(glmmTMB)

# =============================================================================
# deploy_mean_model.R  (v18)
#
# A model-type-agnostic "deployment" toolkit that extracts the FIXED-EFFECTS
# MEAN STRUCTURE of a fitted model (glmtoolbox::glmgee, glmmTMB, or brms) and
# turns it into a standalone R function of the predictor variables.
#
# CHANGE LOG vs v17 (this version):
#   - NEW: non-linear least-squares mean models (class nl_mean_model, from
#     nl_mean_model.R v6): deploy_mean_model.nl_mean_model(). Source nl_mean_model.R
#     first. E[y] = lower + (upper - lower) * G(z) (logistic, Gompertz or Richards),
#     z = z_intercept + z_slope * h(A) + linear terms. The deployed function calls
#     predict.nl_mean_model() with the constants applied (a factor at 0 ->
#     average_over; a factor at a level or a numeric linear-term variable at a
#     value -> substituted into newdata); constants for columns used inside the
#     predictor A, and centred_vars / stdised_vars / scaling_data / scaling_values /
#     fit_data, are not supported (error). The printed equation uses L = -z (all
#     coefficients of z sign-reversed), with the fitted parameters substituted
#     into the predictor expression. coef_simplify applies to every constant
#     (z parameters, linear coefficients, predictor parameters, nu; not the
#     asymptotes) with the aggregate check on the E scale; the new on_imprecise
#     argument ("drop" = warn and leave at 0, "decimal" = show as scientific
#     decimals) says what happens to constants no ratio within max_denominator
#     can reproduce. Checks: no-constants reproduction of $fitted, end-to-end vs
#     predict(), printed equation vs predict(), batch independence.
#
# CHANGE LOG vs v16:
#   - FIXED a correctness flaw for formulas containing a summary of the data
#     inside a term, e.g. I(log10(x) - log10(mean(x))). The deployed function
#     re-ran model.frame() on the data it was given, so mean(x) was silently
#     recomputed from the NEW data (for one new row the shifted term was
#     always 0), while the coefficients were estimated with the mean of the
#     FITTING data. None of the earlier checks could see this, because they
#     all evaluate on the training data. Now:
#       * summary calls (mean, median, sd, var, min, max, sum, mad, IQR,
#         length, weighted.mean) involving a variable are replaced by the
#         number they took at fitting time, and coefficient names are
#         updated to match the new model-matrix column names;
#       * which data the summary was computed over (all rows passed to the
#         fitting function vs only the rows kept after NA removal) is not
#         assumed: both candidates are tested against the model's own linear
#         predictor, and the function STOPS if neither reproduces it (use
#         the new fit_data argument to supply the exact fitting data);
#       * constant shifts/scalings inside transformed pieces,
#         I(log10(x) - c), I(x/k), I(a*x + b), are folded into the
#         intercept and lower-order terms of the printed / simplified
#         equation (.affine_decompose, .expand_affine_pieces), so the
#         printed equation shows e.g. 0.127*log10(x) with the shift absorbed;
#       * a NEW end-to-end check runs the real deployed path (raw inputs,
#         un-scaling, frozen terms) against the model's own linear predictor
#         on the rows the model used, for every call - this would have
#         caught the problem above, and also verifies un-scaling.
#       * REMOVED: the scaled_suffix argument. Nothing is inferred from
#         variable names; only variables passed in centred_vars /
#         stdised_vars (with explicit raw names) are un-scaled.
#       * constants for a variable inside such a term (e.g. UASEvents = 5)
#         now behave correctly (mean() of a single constant was 0 shift).
#
#       * NEW: batch-independence check of the returned function (single rows,
#         reversed, split batches must all match the full batch).
#
#       * exp() of a scaled variable (e.g. I(exp(0.03*z))): the centring
#         constant is absorbed into the coefficient (exp(0.03*(x-c)) =
#         exp(-0.03*c)*exp(0.03*x)) instead of being left inside the exp().
#
#       * logit equations are printed as 1 / (1 + exp(L)), with the coefficient
#         signs reversed (L = -linear predictor), so no minus sign sits inside
#         the exponent.
#
#       * glmmTMB (and any model) with NON-DEFAULT FACTOR CONTRASTS (sum,
#         Helmert, polynomial, user-defined): the levels and contrast matrix of
#         every factor are now captured explicitly (glmmTMB: modelInfo$contrasts
#         and the model frame's factor attributes), used for predictions, and used
#         to build the printed equation (a contrast column is expanded into
#         weighted level indicators). Constants for a factor may be a level name
#         or a number that is not a level name, read as a contrast code (0 =
#         all contrast columns zero: the average over levels for sum coding).
#
#       * glmmTMB EXPECTED VALUE. The deployed function/equation now returns E[y],
#         not just linkinv(eta). Whitelisted families (gaussian, binomial, beta,
#         betabinomial, poisson, Gamma, nbinom1, nbinom2, nbinom12, tweedie, lognormal,
#         genpois, compois, skewnormal, bell; and t when exp(psi) > 1): linkinv(eta).
#         ordbeta: E = P1 + (P(y>0) - P1) * mu with the cutpoints psi read from
#         TMB's full parameter list parList(fit$par, fit$parfull), so FIXED (mapped)
#         cutpoints are supported (never from family_params()); the P1 terms are dropped
#         only if that changes E by <= tolerance/100 over the fitting data. Zero-
#         inflated models and every other family STOP with an error. Does not
#         use predict(type = "response") (returns mu for ordbeta in glmmTMB
#         versions with issue 1359 unfixed).
#         Diagnostics printed for ordbeta: cutpoints, E-scale equation check,
#         glmmTMB behaviour detector, simulation check (models without random
#         effects), cutpoint notes. brms/glmgee are unchanged (linkinv(eta)).
#
#       * the returned function also stores attr(f, "model") (the input model)
#         and attr(f, "deploy_args") (a list of the arguments the call was made with).
#
#       * stats::glm objects are supported (deploy_mean_model.glm); offsets are not.
#
#       * the returned function now returns a data frame with one column, `estimate`
#         (row names taken from newdata), instead of an unnamed vector.
#
# CHANGE LOG vs v15:
#   - NEW: un-centring / un-standardising. New arguments centred_vars,
#     stdised_vars (model variables that were centred, or centred AND
#     divided by a scale factor), scaling_data, scaling_values. The deployed function then takes the RAW variable as
#     input, and the printed equation is written in raw units.
#       * A scaled column alone cannot reveal its shift/scale (a
#         standardised column always has mean 0, SD 1), so these are
#         recovered from, in priority order: scaling_values (explicit
#         numbers); an exact linear fit between the scaled column and its
#         raw column (in scaling_data, else the model's data), which is
#         verified to be linear and also gives the exact values used even
#         if they were computed on a different subset of rows; or
#         base::scale() "scaled:center"/"scaled:scale" attributes.
#       * Raw column names must be given explicitly: a named vector
#         c(ModelVar = "RawCol"). NOTHING is inferred from variable names
#         (no suffix convention); any model variable not listed in
#         centred_vars / stdised_vars is treated as being on its natural
#         scale. The matched names are printed so you can check.
#       * Bare scaled terms and interactions are expanded algebraically
#         (z = (x - c)/k  =>  coefficient/k on x and -coefficient*c/k folded
#         into the lower-order terms / intercept, merged with existing
#         terms). Transformed terms such as I(exp(0.03*z)) cannot be
#         absorbed into one coefficient, so z is substituted inside the
#         expression instead.
#       * Constants may be given on either scale: a raw variable name
#         (raw units) or the model variable name (model units); raw ones are
#         translated before absorption.
#       * Declaring a variable "centred" is checked: if its recovered scale
#         factor is not 1 it is rejected (list it in stdised_vars).
#       * The internal cross-check now verifies the un-scaled equation
#         against the model.matrix() path end to end.
#       * deployed_scaling() returns the recovered shift/scale as a table.
#
# CHANGE LOG vs v14:
#   - Addressed a structural issue, not just a tuning issue: m11's default
#     run gave individual coefficients only accurate to 2-3 decimal places
#     (e.g. 1/22 = 0.04545 vs the true 0.04468) even though the AGGREGATE
#     mu-based tolerance (1%) was satisfied. Root cause: with ~10 terms
#     across ~4000 observations, individual coefficient errors can partly
#     cancel out in the aggregate prediction error, letting the search stop
#     early on an aggregate basis while some individual coefficients are far
#     less precise than that number suggests. Tightening the default
#     tolerance alone would only have band-aided this specific case — the
#     same failure mode could recur for any tolerance given enough terms/
#     cancellation.
#   - Fixed structurally: added a direct per-coefficient relative-precision
#     constraint (new coef_tolerance argument, default 0.001 = 0.1%),
#     checked independently of the aggregate tolerance. The denominator
#     search now continues until EVERY coefficient (intercept included) is
#     individually within coef_tolerance of its original value, AND the
#     aggregate tolerance is met, AND no originally-nonzero coefficient has
#     been zeroed — stopping only once all three hold, or at max_denominator
#     (with a warning naming which coefficients, if any, couldn't reach the
#     required precision within that cap). The printed report and
#     deployed_coef_precision() accessor now show the worst individual
#     coefficient's achieved relative error directly, not just the
#     aggregate prediction deviation, so this is visible going forward
#     rather than silently assumed.
#   - Removed allow_zero_coefficients entirely, per your observation that
#     there's no real use case for permitting it — zeroing an originally-
#     nonzero coefficient is now unconditionally disallowed (within the
#     denominator budget available).
#   - Tightened defaults given the above: tolerance 0.01 -> 0.001,
#     max_denominator 500 -> 2000. These are no longer the ONLY thing
#     standing between you and an imprecise result (coef_tolerance now
#     does the real work), but the looser previous defaults were themselves
#     part of what made the problem easy to hit.
#
# CHANGE LOG vs v13:
#   - Fixed a real simplification flaw flagged on m11: a small coefficient
#     (0.04468 for dTonalSHMIntAvgMaxLRScl) was rounded all the way to
#     exactly 0 at the shared denominator (11) the search stopped at —
#     silently deleting that main-effect term from the model while its
#     interaction with the same variable was kept — even though the
#     AGGREGATE mu-based tolerance was satisfied (a small coefficient has a
#     small effect on the aggregate deviation even when zeroed entirely).
#     This is a structural change to the model, not a numeric approximation,
#     and could happen silently. Fixed in .simplify_reduced(): by default
#     (allow_zero_coefficients = FALSE, new argument on deploy_mean_model())
#     the denominator search now continues past the point where aggregate
#     tolerance is met, until EVERY originally-nonzero coefficient also has
#     a nonzero approximation, stopping only at max_denominator — with an
#     explicit warning naming any term(s) that still couldn't get a nonzero
#     fraction within that cap, rather than silently dropping them. Pass
#     allow_zero_coefficients = TRUE to opt back into the old, more lenient
#     behaviour if deliberately dropping negligible terms is desired.
#
# CHANGE LOG vs v12:
#   - Fixed a real bug (not a false alarm): the internal reduced-equation-
#     vs-model.matrix cross-check compared .eval_eta(spec, cc_data) — the
#     FULL model using the REAL values of every variable in the training
#     data — against the reduced-terms evaluator, which already has any
#     requested constants folded in. Whenever deploy_mean_model() was called
#     with a constant (e.g. TrialNumberScl = 0), these were two genuinely
#     different linear predictors for any row where the real value wasn't
#     the constant, so the check spuriously "disagreed" every time —
#     nothing to do with whether the deployed function's actual predictions
#     were correct (they weren't affected; predict_fn already applied
#     constants correctly). Fixed by substituting the same constants into
#     the data used for the "robust" side of the comparison before
#     evaluating it, so both sides now describe the same scenario.
#   - Confirmed (per your test) that a constant of exactly 0 for a variable
#     with no interactions correctly leaves the intercept unchanged, since
#     its contribution is coefficient * 0 = 0 — this was working correctly
#     already; the concern was understandable but not a bug.
#
# CHANGE LOG vs v11:
#   - Addressed a real robustness concern raised about v11: explaining away
#     brms's small mu-scale deviation as an "expected Jensen's-inequality
#     gap" was correct, but risked MASKING a genuine extraction bug behind
#     that same explanation, since both look like "a small nonzero number".
#     Fixed by removing the confound entirely rather than just explaining
#     it: the self-check now compares on the LINEAR PREDICTOR (eta) scale
#     for all three model types, not the response (mu) scale.
#       - glmgee: model$linear.predictors (confirmed from glmtoolbox source
#         to be exactly eta = X %*% beta_hat + offset) instead of
#         model$fitted.values.
#       - glmmTMB: stats::predict(..., type = "link") instead of
#         type = "response".
#       - brms: stats::fitted(..., scale = "linear") instead of the default
#         scale = "response" — confirmed from brms's posterior_epred.R
#         source (which we fetched and read) to return "results on the
#         scale of the linear predictor term, that is without applying the
#         inverse link function".
#     Since eta = X %*% beta is LINEAR in beta, E[eta] over posterior draws
#     is EXACTLY X %*% E[beta] for any model — no Jensen's-inequality gap is
#     possible on this scale, for any link function. A deviation here can
#     only mean the coefficient/design-matrix extraction itself is wrong
#     (for brms, what small residual remains reflects only Monte Carlo
#     sampling noise from a finite posterior draw count, not a structural
#     approximation) — a genuinely harder-to-fool check than v11's, per the
#     concern raised. The printed report now shows both max|dev| and a
#     scale-invariant relative deviation, with thresholds tightened
#     accordingly (0.1% for point-estimate models, 1% for brms, both much
#     stricter than v11's mu-scale thresholds since there's no more
#     legitimate gap to allow room for).
#
# CHANGE LOG vs v10:
#   - m3b's fitted-value self-check now runs and reports max|dev| = 0.00251,
#     RMSE = 0.00194 (a small but nonzero deviation). This is EXPECTED and
#     not a bug: brms's fitted(re_formula=NA) averages mu = g^-1(eta) across
#     posterior draws (i.e. reports E[g^-1(eta)]), while this deployment
#     evaluates g^-1 once at the posterior MEAN of the coefficients (i.e.
#     g^-1(E[eta])). For any nonlinear link these differ by a Jensen's-
#     inequality gap that grows with posterior uncertainty/correlation and
#     link curvature — unlike glmgee/glmmTMB, which are single-point-
#     estimate models with nothing to average over, hence their exact
#     (~1e-16) match. The 1e-4 alarm threshold was calibrated for those
#     point-estimate models and was misleadingly firing for a Bayesian
#     model's expected residual. Added a point_estimate_model flag (TRUE for
#     glmgee/glmmTMB, FALSE for brms) so the printed message and threshold
#     now correctly reflect which kind of gap is expected for each model
#     type, with an explanation of Jensen's inequality shown for brms models
#     and a much larger (0.05) threshold before flagging genuine concern.
#
# CHANGE LOG vs v9:
#   - Fixed "'fitted' is not an exported object from 'namespace:brms'",
#     surfaced by v9's error-capture change. Root cause: fitted() is a base-R
#     generic owned by 'stats'; brms only registers the S3 method
#     fitted.brmsfit against it and does not re-export a standalone symbol
#     named 'fitted' from its own namespace, so brms::fitted(...) fails even
#     though the method exists and dispatches fine. Changed to
#     stats::fitted(model, ...), which is the actual generic and correctly
#     dispatches to fitted.brmsfit regardless of which package the call is
#     qualified through, as long as brms is loaded. (fixef() was unaffected
#     by this because fixef is NOT a base-R generic — brms/glmmTMB each
#     define and export it themselves.)
#
# CHANGE LOG vs v8:
#   - m3b's equation now builds and simplifies correctly (deviation 0.0074
#     vs a 0.01 tolerance) — the name-translation fix worked. The one
#     remaining gap was "Model's fitted values could not be extracted" with
#     no further detail: brms::fitted(model, re_formula = NA) was failing
#     silently, since the error was being swallowed (tryCatch(..., error =
#     function(e) NULL)) rather than surfaced. Now the actual error message
#     is captured and reported in the fitted-value self-check's "reason"
#     text, and a fallback attempt with re_formula = ~0 (lme4-style syntax,
#     in case this fork/version prefers it over NA) is tried before giving
#     up. Please re-run and share the actual error text this surfaces —
#     I can't diagnose further without seeing it.
#
# CHANGE LOG vs v7:
#   - Fixed the 'Ilog10UASEvents' error on m3b. Root cause: brms sanitizes
#     population-level coefficient names for Stan compatibility, stripping
#     parentheses (e.g. "I(log10(UASEvents))" -> "Ilog10UASEvents"). Every
#     other part of this script assumes standard stats::model.matrix()
#     column naming, so these are now translated back to that standard form
#     using a synthetic reference frame (.make_synthetic_frame_for_colnames,
#     also now used generally inside .build_column_map, decoupling column-
#     name/term-association from raw-data availability everywhere, not just
#     for brms).
#   - Per brmsfit-class.R's own documentation ("@slot data A data.frame
#     containing all variables used in the model"), model$data is now tried
#     FIRST as the raw-data source for brms, ahead of the more fragile
#     call$data-evaluation trick (which remains as a fallback). This should
#     resolve the "Could not recover the original raw fitting data" warning
#     you saw even though m3Data/m3b$data was clearly present and correct.
#
# CHANGE LOG vs v6:
#   - Fixed the 'phi_Intercept' error you hit on the ordered-beta brms model
#     (m3b, which has a phi ~ AmbientEnv precision submodel). brms::fixef()
#     returns coefficients for ALL distributional parameters in one matrix,
#     prefixed by dpar name for anything other than the primary mu parameter
#     (phi_Intercept, phi_AmbientEnvStreet, etc.). Since this tool is
#     deliberately mean(mu)-only, those rows are now filtered out before
#     column_map construction, using the brms formula object's own list of
#     additional-dpar formulas (model$formula$pforms) where available, or a
#     heuristic prefix match as a fallback. This is working as intended, not
#     a flaw in your ordbeta model — the precision/phi submodel is real and
#     estimated, it's just out of scope for a MEAN-only deployment.
#   - Widened .recover_raw_data()'s environment search to try each candidate
#     environment in turn (including globalenv() explicitly) rather than
#     picking the first non-null one and giving up — this is what caused
#     raw-data recovery to fail for m3b even though m3Data clearly existed.
#
# CHANGE LOG vs v5:
#   - Simplified coefficients are now printed as whole-number ratios, e.g.
#     "(55/9)", instead of the decimal approximation (0.03279*log10(...) is
#     no longer misleading about the fact that it's actually a ratio search
#     result). See .format_coef_display() / .format_equation(). Unsimplified
#     coefficients still print as decimals, as before.
#   - Confirmed via brms source (posterior_epred.R): fitted.brmsfit() is a
#     thin wrapper around posterior_epred(..., scale="response"), which by
#     its own documentation returns draws of E[Y|X] = mu (the mean), with
#     SMALLER variance than posterior_predict() because posterior_predict
#     additionally includes residual/observation-level noise. This confirms
#     brms::fitted(model, re_formula = NA) (already used in .extract_spec_
#     brmsfit) is the right call — posterior_predict is not what a mean-
#     prediction self-check should use, and is not referenced anywhere in
#     this script.
#
# CHANGE LOG vs v4:
#   - Fixed the large (~0.38) fitted-value deviation seen for m1 (glmmTMB),
#     confirmed resolved by your test (max|dev| = 0 for m1). Root cause:
#     stats::fitted(model) for a model with random effects returns
#     CONDITIONAL fitted values (including each group's BLUPs); our
#     deployment is deliberately fixed-effects-only, so the comparison
#     target is now the population-level/marginal prediction via
#     stats::predict(model, re.form = ~0, type = "response").
#
# CHANGE LOG vs v3:
#   - Fixed the large (~0.38) fitted-value deviation seen for m1 (glmmTMB).
#     Root cause: stats::fitted(model) for a model with random effects
#     returns CONDITIONAL fitted values (including each group's estimated
#     random effects / BLUPs), but our deployment is deliberately fixed-
#     effects-only. Comparing against fitted() therefore always shows a
#     real discrepancy reflecting between-group variation, not a bug. Now
#     compares against the POPULATION-level/marginal prediction instead,
#     via stats::predict(model, re.form = ~0, type = "response") for
#     glmmTMB and brms::fitted(model, re_formula = NA) for brms — the
#     documented convention in both ecosystems for excluding all random/
#     group-level effects. m2 (glmgee, no random effects) was already
#     essentially exact (max|dev| ~ 2e-16), which is what confirmed the
#     core reconstruction logic itself was correct and the issue was
#     specific to what glmmTMB's default fitted() represents.
#
# CHANGE LOG vs v3:
#   - Fixed the na.omit-driven row-count mismatch: the fitted-value self-
#     check now uses the model's own stored fit frame (already post-na.omit,
#     already has I(...) evaluated) directly with stats::model.matrix(),
#     instead of trying to rebuild from raw data. See .eval_eta_from_frame()
#     and the updated .validate_against_fitted().
#   - The internal reduced-equation-vs-model.matrix cross-check, and the
#     default validation data used by coef_simplify, are now filtered to
#     complete cases first, so NA rows no longer turn tolerance comparisons
#     into NA (which previously also crashed the simplification loop).
#   - .simplify_reduced() now treats an NA deviation as a stop-and-warn
#     condition instead of erroring on if(NA).
#
# CHANGE LOG vs v2:
#   - FIXED: "object 'x' not found" for I(...) terms. Root cause: the model
#     frame stored on a fitted model (model$model / stats::model.frame(model))
#     has ALREADY had transforms like I(log10(UASEvents)) evaluated, and does
#     NOT retain the raw column ("UASEvents") the transform depended on. Using
#     that stored frame as input to a fresh stats::model.frame() call (to
#     re-derive predvars) therefore fails for any I(...) term. Fixed by
#     recovering the ORIGINAL raw data frame via the model's stored call
#     (model$call$data, evaluated in the formula's environment) instead of
#     using the post-transformation model frame. See .recover_raw_data().
#   - ADDED: automatic, unconditional validation against the model's own
#     fitted values (model$fitted.values for glmgee; stats::fitted() for
#     glmmTMB; brms::fitted() for brmsfit), run every time regardless of
#     coef_simplify. Reported via attr(f, "fitted_validation") and printed.
#   - lme4::nobars() now tried via the reformulas package first (nobars has
#     moved there as of a recent lme4 release, per the deprecation warning
#     you saw), falling back to lme4::nobars(), then a regex strip.
#
# Supported classes: glm (stats), glmgee (glmtoolbox), glmmTMB, brmsfit (brms),
# nl_mean_model (nl_mean_model.R v6+).
# =============================================================================

# ---- Generic ----------------------------------------------------------

deploy_mean_model <- function(model, ...,
                              coef_simplify = FALSE,
                              tolerance = 0.001,
                              tolerance_type = c("relative", "absolute"),
                              max_denominator = 2000,
                              coef_tolerance = 0.001,
                              centred_vars = NULL,
                              stdised_vars = NULL,
                              scaling_data = NULL,
                              scaling_values = NULL,
                              fit_data = NULL,
                              validation_data = NULL,
                              verbose = TRUE) {
  UseMethod("deploy_mean_model")
}

deploy_mean_model.default <- function(model, ...) {
  stop(sprintf(
    "deploy_mean_model() does not support objects of class '%s'. Supported: glm, glmgee, glmmTMB, brmsfit, nl_mean_model.",
    paste(class(model), collapse = "/")
  ))
}

deploy_mean_model.glm <- function(model, ...,
                                  coef_simplify = FALSE,
                                  tolerance = 0.001,
                                  tolerance_type = c("relative", "absolute"),
                                  max_denominator = 2000,
                                  coef_tolerance = 0.001,
                                  centred_vars = NULL,
                                  stdised_vars = NULL,
                                  scaling_data = NULL,
                                  scaling_values = NULL,
                                  fit_data = NULL,
                                  validation_data = NULL,
                                  verbose = TRUE) {
  spec <- .extract_spec_glm(model)
  f <- .deploy_from_spec(spec, ...,
                         coef_simplify = coef_simplify, tolerance = tolerance,
                         tolerance_type = tolerance_type, max_denominator = max_denominator,
                         coef_tolerance = coef_tolerance,
                         centred_vars = centred_vars, stdised_vars = stdised_vars,
                         scaling_data = scaling_data, scaling_values = scaling_values,
                         fit_data = fit_data,
                         validation_data = validation_data, verbose = verbose)
  attr(f, "model") <- model
  attr(f, "deploy_args") <- list(
    constants = list(...),
    coef_simplify = coef_simplify, tolerance = tolerance,
    tolerance_type = match.arg(tolerance_type), max_denominator = max_denominator,
    coef_tolerance = coef_tolerance, centred_vars = centred_vars, stdised_vars = stdised_vars,
    scaling_data = scaling_data, scaling_values = scaling_values, fit_data = fit_data,
    validation_data = validation_data, verbose = verbose)
  f
}

deploy_mean_model.glmgee <- function(model, ...,
                                     coef_simplify = FALSE,
                                     tolerance = 0.001,
                                     tolerance_type = c("relative", "absolute"),
                                     max_denominator = 2000,
                                     coef_tolerance = 0.001,
                                     centred_vars = NULL,
                                     stdised_vars = NULL,
                                     scaling_data = NULL,
                                     scaling_values = NULL,
                                     fit_data = NULL,
                                     validation_data = NULL,
                                     verbose = TRUE) {
  spec <- .extract_spec_glmgee(model)
  f <- .deploy_from_spec(spec, ...,
                         coef_simplify = coef_simplify, tolerance = tolerance,
                         tolerance_type = tolerance_type, max_denominator = max_denominator,
                         coef_tolerance = coef_tolerance,
                         centred_vars = centred_vars, stdised_vars = stdised_vars,
                         scaling_data = scaling_data, scaling_values = scaling_values,
                         fit_data = fit_data,
                         validation_data = validation_data, verbose = verbose)
  attr(f, "model") <- model
  attr(f, "deploy_args") <- list(
    constants = list(...),
    coef_simplify = coef_simplify, tolerance = tolerance,
    tolerance_type = match.arg(tolerance_type), max_denominator = max_denominator,
    coef_tolerance = coef_tolerance, centred_vars = centred_vars, stdised_vars = stdised_vars,
    scaling_data = scaling_data, scaling_values = scaling_values, fit_data = fit_data,
    validation_data = validation_data, verbose = verbose)
  f
}

deploy_mean_model.glmmTMB <- function(model, ...,
                                      coef_simplify = FALSE,
                                      tolerance = 0.001,
                                      tolerance_type = c("relative", "absolute"),
                                      max_denominator = 2000,
                                      coef_tolerance = 0.001,
                                      centred_vars = NULL,
                                      stdised_vars = NULL,
                                      scaling_data = NULL,
                                      scaling_values = NULL,
                                      fit_data = NULL,
                                      validation_data = NULL,
                                      verbose = TRUE) {
  spec <- .extract_spec_glmmTMB(model)
  f <- .deploy_from_spec(spec, ...,
                         coef_simplify = coef_simplify, tolerance = tolerance,
                         tolerance_type = tolerance_type, max_denominator = max_denominator,
                         coef_tolerance = coef_tolerance,
                         centred_vars = centred_vars, stdised_vars = stdised_vars,
                         scaling_data = scaling_data, scaling_values = scaling_values,
                         fit_data = fit_data,
                         validation_data = validation_data, verbose = verbose)
  attr(f, "model") <- model
  attr(f, "deploy_args") <- list(
    constants = list(...),
    coef_simplify = coef_simplify, tolerance = tolerance,
    tolerance_type = match.arg(tolerance_type), max_denominator = max_denominator,
    coef_tolerance = coef_tolerance, centred_vars = centred_vars, stdised_vars = stdised_vars,
    scaling_data = scaling_data, scaling_values = scaling_values, fit_data = fit_data,
    validation_data = validation_data, verbose = verbose)
  f
}

deploy_mean_model.brmsfit <- function(model, ...,
                                      coef_simplify = FALSE,
                                      tolerance = 0.001,
                                      tolerance_type = c("relative", "absolute"),
                                      max_denominator = 2000,
                                      coef_tolerance = 0.001,
                                      centred_vars = NULL,
                                      stdised_vars = NULL,
                                      scaling_data = NULL,
                                      scaling_values = NULL,
                                      fit_data = NULL,
                                      validation_data = NULL,
                                      verbose = TRUE,
                                      point_estimate = c("mean", "median")) {
  point_estimate <- match.arg(point_estimate)
  spec <- .extract_spec_brmsfit(model, point_estimate = point_estimate)
  f <- .deploy_from_spec(spec, ...,
                         coef_simplify = coef_simplify, tolerance = tolerance,
                         tolerance_type = tolerance_type, max_denominator = max_denominator,
                         coef_tolerance = coef_tolerance,
                         centred_vars = centred_vars, stdised_vars = stdised_vars,
                         scaling_data = scaling_data, scaling_values = scaling_values,
                         fit_data = fit_data,
                         validation_data = validation_data, verbose = verbose)
  attr(f, "model") <- model
  attr(f, "deploy_args") <- list(
    constants = list(...),
    coef_simplify = coef_simplify, tolerance = tolerance,
    tolerance_type = match.arg(tolerance_type), max_denominator = max_denominator,
    coef_tolerance = coef_tolerance, centred_vars = centred_vars, stdised_vars = stdised_vars,
    scaling_data = scaling_data, scaling_values = scaling_values, fit_data = fit_data,
    validation_data = validation_data, verbose = verbose,
    point_estimate = point_estimate)
  f
}

# ---- Raw-data recovery (shared across all three extraction methods) -------
# The model frame stored ON the fitted object has already evaluated any
# I(...) transforms and does not retain the raw columns they depended on
# (confirmed: this was the direct cause of the "object 'UASEvents' not
# found" error). We instead recover the ORIGINAL data frame by evaluating
# the model's stored call$data in the environment the formula was created
# in — a standard technique (used by e.g. car::Anova, update()), but one I
# have not been able to execute myself; if it fails, we fall back to the
# post-transformation model frame with an explicit warning about the
# consequences (see NOTES).
.recover_raw_data <- function(model, terms_obj) {
  cl <- tryCatch(stats::getCall(model), error = function(e) NULL)
  if (is.null(cl)) cl <- tryCatch(model[["call"]], error = function(e) NULL)
  if (is.null(cl) || is.null(cl[["data"]])) return(NULL)
  
  env_candidates <- list(
    tryCatch(attr(terms_obj, ".Environment"), error = function(e) NULL),
    tryCatch(environment(model[["formula"]]), error = function(e) NULL),
    tryCatch(environment(stats::formula(model)), error = function(e) NULL),
    globalenv(),
    parent.frame(2)
  )
  for (env in env_candidates) {
    if (is.null(env) || !is.environment(env)) next
    out <- tryCatch(eval(cl[["data"]], envir = env), error = function(e) NULL)
    if (is.data.frame(out)) return(out)
  }
  NULL
}

.data_has_required_vars <- function(data, terms_obj) {
  if (is.null(data) || !is.data.frame(data)) return(FALSE)
  needed <- all.vars(stats::formula(terms_obj))
  all(needed %in% names(data))
}

.nobars <- function(formula_obj) {
  if (requireNamespace("reformulas", quietly = TRUE)) {
    return(reformulas::nobars(formula_obj))
  }
  if (requireNamespace("lme4", quietly = TRUE)) {
    return(lme4::nobars(formula_obj))
  }
  warning("Neither the 'reformulas' nor 'lme4' package is available to strip random-effect ('(...|...)') ",
          "terms from the formula; falling back to a crude regex strip. Verify the resulting equation carefully.")
  .strip_bars_regex(formula_obj)
}

.strip_bars_regex <- function(formula_obj) {
  txt <- paste(deparse(formula_obj), collapse = " ")
  txt <- gsub("\\+?\\s*\\([^()]*\\|[^()]*\\)", "", txt)
  stats::as.formula(txt, env = environment(formula_obj))
}

# glmmTMB's predict() method partially matches `object$fr` to `object$frame`; with
# options(warnPartialMatchDollar = TRUE) that raises a harmless warning. Only that
# exact message is muffled; every other warning passes through.
.mute_fr_partial_match <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("partial match of 'fr' to 'frame'", conditionMessage(w), fixed = TRUE)) invokeRestart("muffleWarning")
  })
}

# ---- Extraction: glmgee (glmtoolbox) ---------------------------------
# Verified 2026-07 against glmtoolbox source (github.com/cran/glmtoolbox/
# blob/master/R/geeglm.R). See NOTES.
.extract_spec_glmgee <- function(model) {
  cf_mat <- model[["coefficients"]]
  if (is.null(cf_mat)) stop("model$coefficients not found on this glmgee object.")
  cf <- stats::setNames(as.numeric(cf_mat), rownames(cf_mat))
  
  fam <- model[["family"]]
  if (is.null(fam) || is.null(fam$link)) stop("Could not find model$family$link on this glmgee object.")
  link <- fam$link
  
  terms_full <- model[["terms"]]
  if (is.null(terms_full)) stop("model$terms not found on this glmgee object.")
  terms_obj <- stats::delete.response(terms_full)
  
  raw_data <- .recover_raw_data(model, terms_obj)
  data_is_raw <- .data_has_required_vars(raw_data, terms_obj)
  if (!data_is_raw) {
    warning("Could not recover the original raw fitting data for this glmgee model (tried evaluating ",
            "model$call$data). Falling back to the stored model frame (model$model), which will fail for ",
            "any I(...)-transformed term when used as default validation data or in the automatic fitted-",
            "value self-check. Supply 'validation_data' explicitly (with raw, untransformed columns) for ",
            "coef_simplify, or pass raw data with matching column names via that argument to enable the ",
            "self-check.")
    raw_data <- model[["model"]]
  }
  
  xlevels <- model[["levels"]]
  contrasts_arg <- model[["contrasts"]]
  # Compare on the LINEAR PREDICTOR (eta) scale, not the response (mu) scale:
  # eta = X %*% beta is linear in beta, so there is no link-function-related
  # approximation gap to worry about here (unlike comparing on the mu scale
  # for a Bayesian model — see the brms extraction below). model$linear.
  # predictors is confirmed directly from glmtoolbox source (geeglm.R) to be
  # exactly eta = X %*% beta_hat + offset.
  fitted_vals <- tryCatch(as.numeric(model[["linear.predictors"]]), error = function(e) NULL)
  
  # The frame actually used in fitting (post-na.omit, with I(...) already
  # evaluated) — exactly row-aligned with fitted_vals, and usable directly
  # with stats::model.matrix() without needing raw columns. See NOTES.
  fit_frame <- model[["model"]]
  
  list(coefficients = cf, link = link, terms = terms_obj, data = raw_data,
       xlevels = xlevels, contrasts = contrasts_arg, fitted = fitted_vals,
       data_is_raw = data_is_raw, fit_frame = fit_frame, point_estimate_model = TRUE)
}

# ---- Extraction: glm (stats) ---------------------------------------------
# For every glm family the mean is mu = linkinv(eta) by definition, so no
# per-family mapping is needed. Components used (documented in ?glm, Value):
# coefficients, family, terms, linear.predictors, model, xlevels, contrasts,
# data, call, offset. Not executed here (no R available); see NOTES.
.extract_spec_glm <- function(model) {
  if (!is.null(model[["offset"]]) || !is.null(attr(stats::terms(model), "offset"))) {
    stop("This glm has an offset: the deployed mean would also need the offset values for new data, which is not supported.", call. = FALSE)
  }
  cf <- stats::coef(model)
  if (anyNA(cf)) {
    warning(sprintf("glm coefficient(s) not estimable (aliased) and treated as zero: %s",
                    paste(names(cf)[is.na(cf)], collapse = ", ")))
    cf <- cf[!is.na(cf)]
  }
  fam <- model[["family"]]
  if (is.null(fam) || is.null(fam$link)) stop("Could not find model$family$link on this glm object.")
  link <- fam$link
  
  terms_obj <- stats::delete.response(stats::terms(model))
  
  raw_data <- .recover_raw_data(model, terms_obj)
  data_is_raw <- .data_has_required_vars(raw_data, terms_obj)
  if (!data_is_raw && .data_has_required_vars(model[["data"]], terms_obj)) {
    raw_data <- model[["data"]]       # the 'data' component stored on the glm
    data_is_raw <- TRUE
  }
  if (!data_is_raw) {
    warning("Could not recover the original raw fitting data for this glm (tried evaluating model$call$data ",
            "and model$data). Falling back to the stored model frame, which will fail for any I(...)-transformed ",
            "term when used as default validation data or in the automatic fitted-value self-check. Supply ",
            "'validation_data' explicitly (with raw, untransformed columns) for coef_simplify.")
    raw_data <- tryCatch(model[["model"]], error = function(e) NULL)
    if (is.null(raw_data)) raw_data <- stats::model.frame(model)
  }
  
  # eta (linear predictor) is the comparison target, as for the other model types
  fitted_vals <- tryCatch(as.numeric(model[["linear.predictors"]]), error = function(e) NULL)
  fit_frame <- model[["model"]]
  if (is.null(fit_frame)) fit_frame <- tryCatch(stats::model.frame(model), error = function(e) NULL)
  
  list(coefficients = cf, link = link, terms = terms_obj, data = raw_data,
       xlevels = model[["xlevels"]], contrasts = model[["contrasts"]], fitted = fitted_vals,
       data_is_raw = data_is_raw, fit_frame = fit_frame, point_estimate_model = TRUE)
}

# ---- Extraction: glmmTMB -----------------------------------------------
.extract_spec_glmmTMB <- function(model) {
  cf <- glmmTMB::fixef(model)$cond
  fam <- stats::family(model)
  if (is.null(fam$link)) stop("Could not determine link from stats::family(model)$link.")
  link <- fam$link
  
  full_formula <- tryCatch(
    stats::formula(model, component = "cond"),
    error = function(e) tryCatch(stats::formula(model), error = function(e2) NULL)
  )
  if (is.null(full_formula)) stop("Could not retrieve the conditional-model formula from this glmmTMB object.")
  fixed_formula <- .nobars(full_formula)
  terms_obj <- stats::delete.response(stats::terms(fixed_formula))
  
  # ---- Expected value E[y] of the response, by family (whitelist) ----
  # linkinv(eta) is the expected value for the families below, in which glmmTMB
  # parameterises the model so that mu is the data-scale mean (lognormal:
  # "mean and SD on data scale"; genpois: mean theta/(1 - lambda) = mu; compois,
  # nbinom12, tweedie, Gamma: mean mu; bell: mu = theta*exp(theta) via Lambert W;
  # skewnormal: parameterised by the mean per glmmTMB's documentation). `t` has
  # a mean only if its df = exp(psi) > 1. For ordbeta, linkinv(eta) is just the
  # beta-component mean mu; the full E[y] also needs the two cutpoints psi (logit
  # scale). These are read from TMB's full parameter list (free AND fixed/mapped
  # values), never from family_params(), which reports them on the probability
  # scale and was seen to disagree with the fitted parameters. glmmTMB's own
  # predict(type = "response") returns mu for ordbeta in versions with the
  # unfixed bug (glmmTMB issue 1359), so it is never relied on. Everything
  # else stops. (Whitelist and cutpoint handling follow the project spec
  # claude/ordbeta_deploy_spec.md.)
  if (length(glmmTMB::fixef(model)$zi) > 0) {
    stop("This glmmTMB model has a zero-inflation component: E[y] would also need the zero-inflation linear predictor, which is not yet supported.", call. = FALSE)
  }
  fam_name <- fam$family
  psi <- NULL
  psi_status <- NULL
  if (fam_name %in% c("ordbeta", "t")) {
    env <- model[["obj"]][["env"]]
    psi_full <- tryCatch(unname(env[["parList"]](model[["fit"]][["par"]], model[["fit"]][["parfull"]])$psi),
                         error = function(e) NULL)
    if (is.null(psi_full) || length(psi_full) == 0L) {
      stop(sprintf("Could not rebuild the full parameter list (model$obj$env$parList) to read the 'psi' parameter(s) of the %s family.", fam_name), call. = FALSE)
    }
    # verification 1: the free elements must equal the "psi" entries of fit$par, in order
    free <- unname(model[["fit"]][["par"]][names(model[["fit"]][["par"]]) == "psi"])
    mp <- tryCatch(env[["map"]][["psi"]], error = function(e) NULL)
    fixed <- if (is.null(mp)) rep(FALSE, length(psi_full)) else is.na(mp)
    if (length(fixed) != length(psi_full) || sum(!fixed) != length(free) ||
        !isTRUE(all.equal(psi_full[!fixed], free, tolerance = 1e-10, check.attributes = FALSE))) {
      stop(paste0("The 'psi' values rebuilt by TMB do not agree with the free 'psi' entries of model$fit$par ",
                  "(or with the map). The cutpoints cannot be extracted reliably for this model."), call. = FALSE)
    }
    psi_status <- ifelse(fixed, "fixed via map", "estimated")
    # verification 2 (best effort): fixed elements should equal the values given in start
    start_psi <- tryCatch(eval(model[["call"]][["start"]], baseenv())$psi, error = function(e) NULL)
    if (any(fixed) && !is.null(start_psi) && length(start_psi) == length(psi_full) &&
        !isTRUE(all.equal(psi_full[fixed], start_psi[fixed], tolerance = 1e-10, check.attributes = FALSE))) {
      warning("The fixed 'psi' value(s) rebuilt by TMB differ from those in the model's start argument; ",
              "the log-likelihood rebuild below is the decisive check on which cutpoints were used.")
    }
    if (identical(fam_name, "ordbeta")) {
      if (length(psi_full) != 2L || !(psi_full[1] < psi_full[2])) {
        stop("ordbeta: need exactly 2 cutpoints with psi1 < psi2.", call. = FALSE)
      }
      psi <- psi_full
    } else if (exp(psi_full[1]) <= 1) {
      stop(sprintf("t family: df = exp(psi) = %.4g <= 1, so the mean is undefined.", exp(psi_full[1])), call. = FALSE)
    }
  } else if (!fam_name %in% c("gaussian", "binomial", "beta", "betabinomial", "poisson", "Gamma",
                              "nbinom1", "nbinom2", "nbinom12", "tweedie", "lognormal", "genpois",
                              "compois", "skewnormal", "bell")) {
    stop(sprintf("glmmTMB family '%s': the mapping from the linear predictor to E[y] is not implemented/verified, so the deployed function would not be a reliable mean.", fam_name), call. = FALSE)
  }
  has_re <- grepl("|", paste(deparse(full_formula), collapse = ""), fixed = TRUE)
  
  raw_data <- .recover_raw_data(model, terms_obj)
  data_is_raw <- .data_has_required_vars(raw_data, terms_obj)
  if (!data_is_raw) {
    warning("Could not recover the original raw fitting data for this glmmTMB model (tried evaluating ",
            "model$call$data). Falling back to the stored model frame, which will fail for any I(...)-",
            "transformed term when used as default validation data or in the automatic fitted-value ",
            "self-check. Supply 'validation_data' explicitly (with raw, untransformed columns) for ",
            "coef_simplify, or pass raw data via that argument to enable the self-check.")
    raw_data <- tryCatch(stats::model.frame(model), error = function(e) NULL)
    if (is.null(raw_data)) raw_data <- tryCatch(model[["frame"]], error = function(e) NULL)
  }
  if (is.null(raw_data)) stop("Could not recover any training data frame from this glmmTMB object.")
  
  # IMPORTANT: stats::fitted(model) for a mixed model returns CONDITIONAL
  # fitted values (i.e. including each group's estimated random effects/
  # BLUPs). Our deployable function is deliberately fixed-effects-only, so
  # the correct comparison target is the POPULATION-level / marginal
  # prediction with random effects excluded, obtained via re.form = ~0
  # (glmmTMB's documented convention, mirroring lme4). Compare on the
  # LINEAR PREDICTOR (eta) scale via type = "link", not type = "response":
  # eta = X %*% beta is linear in beta, so there's no link-function-related
  # approximation gap possible here, giving a cleaner, harder-to-fool check
  # than comparing on the mu scale — NOT verified by execution here.
  fitted_vals <- tryCatch(
    as.numeric(.mute_fr_partial_match(stats::predict(model, re.form = ~0, type = "link"))),
    error = function(e) tryCatch(
      as.numeric(.mute_fr_partial_match(stats::predict(model, re.form = NA, type = "link"))),
      error = function(e2) NULL
    )
  )
  
  fit_frame <- tryCatch(stats::model.frame(model), error = function(e) NULL)
  if (is.null(fit_frame)) fit_frame <- tryCatch(model[["frame"]], error = function(e) NULL)
  
  # contrasts supplied through glmmTMB(contrasts = ...), if any (the factors'
  # own "contrasts" attributes are picked up later from the model frame by
  # .factor_var_info()). Source: predict.glmmTMB passes object$modelInfo$contrasts
  # on to mkTMBStruc (rdrr.io/cran/glmmTMB/src/R/predict.R).
  ctr_given <- tryCatch(model[["modelInfo"]][["contrasts"]], error = function(e) NULL)
  
  list(coefficients = cf, link = link, terms = terms_obj, data = raw_data,
       xlevels = NULL, contrasts = ctr_given, fitted = fitted_vals, data_is_raw = data_is_raw,
       fit_frame = fit_frame, point_estimate_model = TRUE,
       mean_info = if (!is.null(psi)) list(family = "ordbeta", psi = psi, psi_status = psi_status) else NULL,
       family_name = fam_name, has_re = has_re, model = model)
}

# ---- Extraction: brmsfit (brms) ----------------------------------------
.extract_spec_brmsfit <- function(model, point_estimate = c("mean", "median")) {
  point_estimate <- match.arg(point_estimate)
  fx <- brms::fixef(model, robust = (point_estimate == "median"))
  cf <- fx[, "Estimate"]
  names(cf) <- rownames(fx)
  names(cf)[names(cf) == "Intercept"] <- "(Intercept)"
  
  link <- tryCatch(model[["family"]][["link"]], error = function(e) NULL)
  if (is.null(link)) {
    warning("Could not read model$family$link. Defaulting to 'logit' for the mean, consistent with the ",
            "published ordered-beta-regression mean-link convention (Kubinec; verify the exact citation ",
            "yourself). Confirm this is correct for your specific model before relying on it.")
    link <- "logit"
  }
  
  bf_obj <- tryCatch(stats::formula(model), error = function(e) NULL)
  mu_formula <- tryCatch(bf_obj[["formula"]], error = function(e) NULL)
  if (is.null(mu_formula)) mu_formula <- bf_obj
  if (is.null(mu_formula)) stop("Could not retrieve the mu-formula from this brmsfit object.")
  fixed_formula <- .nobars(mu_formula)
  terms_obj <- stats::delete.response(stats::terms(fixed_formula))
  
  # brms::fixef() returns coefficients for ALL distributional parameters in
  # one matrix, prefixed by dpar name for anything other than the primary
  # mu parameter (e.g. "phi_Intercept", "phi_AmbientEnvStreet" for an
  # ordered-beta model's precision submodel). Since this tool is
  # deliberately mean(mu)-only, those must be dropped before they ever
  # reach column_map/model.matrix construction. Preferred approach: read
  # the actual additional-dpar formula names directly off the brms formula
  # object (bf_obj$pforms, a named list keyed by dpar name) — NOT verified
  # by execution, so a heuristic prefix-based fallback is used if it's
  # unavailable or structured differently than expected. See NOTES.
  other_dpars <- tryCatch(names(bf_obj[["pforms"]]), error = function(e) NULL)
  if (is.null(other_dpars)) other_dpars <- character(0)
  if (length(other_dpars) == 0) {
    known_dpars <- c("sigma", "phi", "zi", "hu", "shape", "nu", "xi", "kappa",
                     "disc", "bs", "ndt", "bias", "alpha", "beta", "quantile")
    other_dpars <- known_dpars[vapply(known_dpars, function(d) {
      any(grepl(paste0("^", d, "_"), names(cf)))
    }, logical(1))]
    if (length(other_dpars) > 0) {
      warning("Could not read additional distributional-parameter names from the brms formula object ",
              "(model$formula$pforms); inferred them heuristically from coefficient name prefixes instead (",
              paste(other_dpars, collapse = ", "), "). Please double-check that only mean(mu)-related ",
              "coefficients remain in the deployed equation.")
    }
  }
  if (length(other_dpars) > 0) {
    drop_pattern <- paste0("^(", paste(other_dpars, collapse = "|"), ")_")
    cf <- cf[!grepl(drop_pattern, names(cf))]
  }
  
  # The @data slot is documented directly in brmsfit-class.R as "A
  # data.frame containing all variables used in the model" — i.e. the raw
  # variables the formula references (including e.g. UASEvents behind
  # I(log10(UASEvents))), NOT a post-transformation model frame like
  # glmgee/glmmTMB store. So try it FIRST, before the more fragile
  # call$data-evaluation trick, which is now just a fallback.
  raw_data <- tryCatch(model[["data"]], error = function(e) NULL)
  data_is_raw <- .data_has_required_vars(raw_data, terms_obj)
  if (!data_is_raw) {
    alt <- .recover_raw_data(model, terms_obj)
    if (.data_has_required_vars(alt, terms_obj)) {
      raw_data <- alt
      data_is_raw <- TRUE
    }
  }
  if (is.null(raw_data)) stop("Could not recover any training data frame (model$data) from this brmsfit object.")
  if (!data_is_raw) {
    warning("Neither model$data nor model$call$data (evaluated) contained all the raw variables this formula ",
            "needs. coef_simplify and the fitted-value self-check may not work reliably. Supply 'validation_data' ",
            "explicitly (with raw, untransformed columns) if needed.")
  }
  
  # brms sanitizes population-level coefficient names for Stan compatibility
  # — in particular, I(...) transforms lose their parentheses (e.g.
  # "I(log10(UASEvents))" becomes "Ilog10UASEvents"). Every other part of
  # this script assumes standard stats::model.matrix() column naming, so
  # translate brms's sanitized names back to that standard form here, using
  # a synthetic reference frame (structure/levels only — doesn't need real
  # raw data to work). NOT verified by execution — see NOTES.
  standard_cols <- tryCatch({
    synth <- .make_synthetic_frame_for_colnames(terms_obj, raw_data)
    colnames(stats::model.matrix(terms_obj, synth))
  }, error = function(e) NULL)
  if (!is.null(standard_cols)) {
    sanitized_lookup <- stats::setNames(standard_cols, gsub("[()]", "", standard_cols))
    matched <- names(cf) %in% names(sanitized_lookup)
    names(cf)[matched] <- sanitized_lookup[names(cf)[matched]]
    unmatched <- setdiff(names(cf)[!matched], "(Intercept)")
    if (length(unmatched) > 0) {
      warning("Could not translate brms coefficient name(s) to standard model.matrix column names: ",
              paste(unmatched, collapse = ", "), ". The printed equation / coefficient simplification may fail ",
              "for these terms even though predictions from the deployed function remain unaffected.")
    }
  } else {
    warning("Could not build a reference model.matrix to translate brms's sanitized coefficient names; the ",
            "printed equation and coefficient simplification will likely be unavailable for this model.")
  }
  
  # NOTE: fitted is a base-R generic owned by 'stats', not something brms
  # itself exports as a standalone symbol (brms only registers the S3
  # method fitted.brmsfit against that generic) — calling brms::fitted(...)
  # therefore fails with "'fitted' is not an exported object from
  # 'namespace:brms'" even though the method exists and dispatches fine via
  # stats::fitted(...). Confirmed by your v9 test run's captured error
  # message. fixef() worked directly via brms:: earlier because fixef is
  # NOT a base-R generic — brms has to define and export that one itself.
  #
  # scale = "linear" is critical here: per brms's own posterior_epred.R
  # source (which we fetched and read directly), scale="linear" returns
  # "results on the scale of the linear predictor term, that is without
  # applying the inverse link function" — i.e. eta, not mu. Comparing on
  # the mu scale confounds two different things (our reconstruction's
  # g^-1(E[eta]) vs brms's E[g^-1(eta)] averaged over posterior draws),
  # which differ by a real but harmless Jensen's-inequality gap for any
  # nonlinear link. Comparing on the eta scale instead removes that
  # confound entirely: eta = X %*% beta is LINEAR in beta, so E[eta] over
  # posterior draws is EXACTLY X %*% E[beta] — no approximation gap, only
  # ordinary Monte Carlo sampling noise from a finite number of draws. A
  # deviation here can only mean the coefficient/design-matrix extraction
  # itself is wrong, which is a much more trustworthy signal.
  fitted_error <- NULL
  fitted_vals <- tryCatch({
    fv <- stats::fitted(model, re_formula = NA, scale = "linear", robust = (point_estimate == "median"))
    as.numeric(fv[, "Estimate"])
  }, error = function(e) {
    fitted_error <<- conditionMessage(e)
    tryCatch({
      fv2 <- stats::fitted(model, re_formula = ~0, scale = "linear", robust = (point_estimate == "median"))
      as.numeric(fv2[, "Estimate"])
    }, error = function(e2) {
      fitted_error <<- paste0(fitted_error, " | re_formula=~0 also failed: ", conditionMessage(e2))
      NULL
    })
  })
  
  fit_frame <- tryCatch(model[["data"]], error = function(e) NULL)
  
  list(coefficients = cf, link = link, terms = terms_obj, data = raw_data,
       xlevels = NULL, contrasts = NULL, fitted = fitted_vals, data_is_raw = data_is_raw,
       fit_frame = fit_frame, fitted_error = fitted_error, point_estimate_model = FALSE)
}

# ---- Factor levels and contrasts ------------------------------------------
# A factor's model-matrix columns depend on its CONTRAST coding (treatment,
# sum, Helmert, polynomial, user-defined), which is stored as an attribute of
# the factor and/or given to the fitting function. Predictions and the printed
# equation must use the coding the model was fitted with, so the levels and
# contrast matrix of every factor are captured once, explicitly.
.contrast_matrix <- function(cs, lv, ordered = FALSE) {
  if (is.null(cs)) cs <- getOption("contrasts")[[if (ordered) 2L else 1L]]
  m <- if (is.matrix(cs)) {
    cs
  } else if (is.function(cs)) {
    cs(lv)
  } else if (is.character(cs) && length(cs) == 1L) {
    match.fun(cs)(lv)
  } else {
    stop("Unrecognised contrast specification (expected a matrix, a function or the name of a contrast function).")
  }
  m <- as.matrix(m)
  if (nrow(m) != length(lv)) {
    stop(sprintf("A contrast matrix has %d rows but the factor has %d levels.", nrow(m), length(lv)))
  }
  rownames(m) <- lv
  m
}

# Levels and contrast matrices for every factor-like variable of the model.
# Sources, in priority order: what the fitting function recorded (spec$xlevels /
# spec$contrasts), then the factor's own "contrasts" attribute (model frame
# first, then the data), then R's default contrasts.
.factor_var_info <- function(spec) {
  var_strs <- vapply(attr(spec$terms, "variables")[-1], function(e) paste(deparse(e), collapse = ""), character(1))
  srcs <- list(spec$fit_frame, spec$data)
  xlev <- list(); ctr <- list()
  for (v in var_strs) {
    col <- NULL
    for (src in srcs) {
      if (is.data.frame(src) && v %in% names(src) && (is.factor(src[[v]]) || is.character(src[[v]]))) {
        col <- src[[v]]; break
      }
    }
    if (is.null(col)) next
    fac <- is.factor(col)
    lv <- spec$xlevels[[v]]
    if (is.null(lv)) lv <- if (fac) levels(col) else sort(unique(as.character(col[!is.na(col)])))
    xlev[[v]] <- lv
    if (length(lv) < 2L) next
    given <- spec$contrasts[[v]]
    if (is.null(given) && fac) given <- attr(col, "contrasts")
    ctr[[v]] <- .contrast_matrix(given, lv, ordered = is.ordered(col))
  }
  list(xlevels = if (length(xlev)) xlev else NULL, contrasts = if (length(ctr)) ctr else NULL)
}

# ---- Robust numeric evaluator (authoritative for predictions) -----------
.eval_eta <- function(spec, data) {
  # The contrast coding is supplied explicitly to model.matrix() below, so a
  # "contrasts" attribute carried by a factor column is redundant; when xlev
  # is used, stats::model.frame() re-levels the factor and warns that it
  # "dropped" that attribute. Remove it first (no effect on the result).
  for (v in names(spec$xlevels)) {
    if (v %in% names(data) && is.factor(data[[v]]) && !is.null(attr(data[[v]], "contrasts"))) {
      attr(data[[v]], "contrasts") <- NULL
    }
  }
  mf <- stats::model.frame(spec$terms, data, xlev = spec$xlevels, na.action = stats::na.pass)
  mm <- stats::model.matrix(spec$terms, mf, contrasts.arg = spec$contrasts)
  
  missing_cols <- setdiff(names(spec$coefficients), colnames(mm))
  if (length(missing_cols) > 0) {
    stop(sprintf(
      "Model-matrix columns built from the supplied data do not include: %s.\nColumns present: %s\nThis usually means a factor is missing a level, or its contrast coding differs from the one the model was fitted with.",
      paste(missing_cols, collapse = ", "), paste(colnames(mm), collapse = ", ")))
  }
  mm <- mm[, names(spec$coefficients), drop = FALSE]
  as.numeric(mm %*% spec$coefficients)
}

# eta when some FACTOR variables are fixed at a numeric contrast code rather
# than at a level (e.g. Experiment = 0 for a sum-coded factor, meaning "all of
# its contrast columns equal 0", the average over its levels). eta is linear
# in a factor's contrast row, so a code c equals a weighted sum of the level
# rows, sum_l p_l * C[l, ] = c with sum_l p_l = 1, and
#   eta(code) = sum_l p_l * eta(factor fixed at level l).
# This keeps the authoritative path on stats::model.matrix() with real levels.
.code_weights <- function(spec, nm, code) {
  lv <- spec$xlevels[[nm]]; C <- spec$contrasts[[nm]]
  if (is.null(lv) || is.null(C)) stop(sprintf("No level/contrast information is available for factor '%s'.", nm))
  A <- rbind(t(C), rep(1, length(lv)))
  p <- tryCatch(solve(A, c(rep(code, ncol(C)), 1)), error = function(e) NULL)
  if (is.null(p)) {
    stop(sprintf(paste0("Cannot interpret the numeric constant %s for factor '%s' as a contrast code: its contrast ",
                        "matrix does not span the levels. Give a level name instead."), format(code), nm))
  }
  stats::setNames(as.numeric(p), lv)
}

.eval_eta_codes <- function(spec, data, codes) {
  if (length(codes) == 0L) return(.eval_eta(spec, data))
  nm <- names(codes)[1]
  p <- .code_weights(spec, nm, codes[[nm]])
  eta <- 0
  for (l in names(p)) {
    if (abs(p[[l]]) < 1e-14) next
    d <- data
    d[[nm]] <- l
    eta <- eta + p[[l]] * .eval_eta_codes(spec, d, codes[-1])
  }
  eta
}

# Evaluates eta directly from an ALREADY-BUILT model frame (e.g. the frame
# a package used internally when fitting), skipping stats::model.frame()'s
# re-derivation of predvars. This is exactly what predict.glmgee-style code
# does when the frame is already in the right shape, and — critically — it
# does NOT need the raw columns behind any I(...) transform, since those are
# already evaluated in the stored frame. Use this only with a frame that
# genuinely came from the model (row-aligned with fitted values); for
# arbitrary new/raw data use .eval_eta() instead.
.eval_eta_from_frame <- function(spec, frame) {
  mm <- stats::model.matrix(spec$terms, frame, contrasts.arg = spec$contrasts)
  missing_cols <- setdiff(names(spec$coefficients), colnames(mm))
  if (length(missing_cols) > 0) {
    stop(sprintf("Model-matrix columns from the stored fit frame do not include: %s.",
                 paste(missing_cols, collapse = ", ")))
  }
  mm <- mm[, names(spec$coefficients), drop = FALSE]
  as.numeric(mm %*% spec$coefficients)
}

.complete_cases_for <- function(data, vars) {
  vars <- intersect(vars, names(data))
  cc <- stats::complete.cases(data[, vars, drop = FALSE])
  data[cc, , drop = FALSE]
}

.get_inverse_link <- function(link) {
  switch(link,
         logit    = stats::plogis,
         log      = exp,
         identity = identity,
         probit   = stats::pnorm,
         cloglog  = function(eta) 1 - exp(-exp(eta)),
         stop(sprintf("Inverse link for '%s' is not implemented. Add it to .get_inverse_link().", link))
  )
}

# ---- Synthetic reference frame (for column-name/assign lookups only) ------
# stats::model.matrix()'s column names and "assign" attribute depend only on
# the TERMS STRUCTURE, factor LEVELS and CONTRAST coding — not on the actual
# row values. So for purposes of naming/term-association (never for real
# prediction), we can build a minimal 1-row frame: real factor columns get a
# value drawn from their actual levels (with the full level set attached, so
# all columns still appear), and every other variable (including raw variables
# an I(...) transform depends on, which may be genuinely unavailable — see
# NOTES) gets an arbitrary numeric placeholder. This decouples column-name/
# term-association logic from whether raw training data was recoverable.
.make_synthetic_frame_for_colnames <- function(terms_obj, data, xlev = NULL) {
  vars <- all.vars(stats::formula(terms_obj))
  cols <- lapply(vars, function(v) {
    if (!is.null(xlev[[v]])) {
      factor(xlev[[v]][1], levels = xlev[[v]])
    } else if (!is.null(data) && v %in% names(data) && (is.factor(data[[v]]) || is.character(data[[v]]))) {
      lv <- if (is.factor(data[[v]])) levels(data[[v]]) else sort(unique(as.character(data[[v]])))
      if (length(lv) == 0) lv <- "L1"
      factor(lv[1], levels = lv)
    } else {
      1
    }
  })
  names(cols) <- vars
  as.data.frame(cols, stringsAsFactors = FALSE)
}

# ---- Term/column parsing for the printable "reduced" equation -----------
# Uses terms()'s own factors/variables/term.labels attributes and
# model.matrix()'s "assign" attribute (documented outputs, not guesswork).
# Factor coding is taken from the supplied contrast matrices: a factor column
# is represented by its WEIGHTS over the factor's levels (w_l = C[l, j] for
# contrast column j, or an indicator for a full dummy-coded factor). With
# treatment contrasts each column is a single level indicator; with sum,
# Helmert, polynomial or user contrasts a column is a weighted sum of level
# indicators and is expanded into them in .reduce_columns().
.build_column_map <- function(terms_obj, coef_names, data, contrasts = NULL, xlevels = NULL) {
  term_labels <- attr(terms_obj, "term.labels")
  if (length(term_labels) == 0) return(stats::setNames(list(), character(0)))
  
  var_exprs <- attr(terms_obj, "variables")[-1]
  var_expr_strs <- vapply(var_exprs, function(e) paste(deparse(e), collapse = ""), character(1))
  factors_tab <- attr(terms_obj, "factors")
  
  factor_like <- stats::setNames(
    vapply(var_expr_strs, function(ve) !is.null(xlevels[[ve]]) ||
             (ve %in% names(data) && (is.factor(data[[ve]]) || is.character(data[[ve]]))), logical(1)),
    var_expr_strs
  )
  factor_levels <- stats::setNames(
    lapply(var_expr_strs[factor_like], function(v) {
      if (!is.null(xlevels[[v]])) return(xlevels[[v]])
      col <- data[[v]]
      if (is.factor(col)) levels(col) else sort(unique(as.character(col)))
    }),
    var_expr_strs[factor_like]
  )
  # contrast matrix for each factor (explicit ones first, then R's defaults)
  Cs <- stats::setNames(lapply(names(factor_levels), function(v) {
    if (!is.null(contrasts[[v]])) .contrast_matrix(contrasts[[v]], factor_levels[[v]])
    else if (length(factor_levels[[v]]) >= 2L) .contrast_matrix(NULL, factor_levels[[v]],
                                                                ordered = is.ordered(data[[v]]))
    else NULL
  }), names(factor_levels))
  Cs_arg <- Filter(Negate(is.null), Cs)
  if (length(Cs_arg) == 0L) Cs_arg <- NULL
  
  term_pieces_list <- stats::setNames(vector("list", length(term_labels)), term_labels)
  for (tl in term_labels) {
    idx <- which(factors_tab[, tl] > 0)
    piece_names <- rownames(factors_tab)[idx]
    term_pieces_list[[tl]] <- lapply(piece_names, function(pn) {
      if (isTRUE(factor_like[[pn]])) {
        list(type = "factor", raw_var = pn, expr = NA_character_, coding = factors_tab[pn, tl])
      } else {
        rv <- all.vars(str2lang(pn))
        if (length(rv) != 1) {
          stop(sprintf(
            "Term '%s' depends on %d raw variables (%s); this function currently only supports transformations of a single raw variable (e.g. I(log10(x)), I(x^2), I(exp(x))). Multi-variable I() expressions are not supported.",
            pn, length(rv), paste(rv, collapse = ", ")))
        }
        list(type = "continuous", raw_var = rv, expr = pn)
      }
    })
  }
  
  ref_mm <- stats::model.matrix(terms_obj, .make_synthetic_frame_for_colnames(terms_obj, data, factor_levels),
                                contrasts.arg = Cs_arg)
  assign_vec <- attr(ref_mm, "assign")
  mm_colnames <- colnames(ref_mm)
  colname_to_term <- stats::setNames(vector("list", length(mm_colnames)), mm_colnames)
  for (i in seq_along(mm_colnames)) {
    if (assign_vec[i] == 0) next
    colname_to_term[[mm_colnames[i]]] <- term_labels[assign_vec[i]]
  }
  
  col_names <- setdiff(coef_names, "(Intercept)")
  column_map <- stats::setNames(vector("list", length(col_names)), col_names)
  for (cn in col_names) {
    tl <- colname_to_term[[cn]]
    if (is.null(tl)) {
      fdesc <- if (length(Cs_arg) == 0L) "no factor variables" else paste(vapply(names(Cs_arg), function(v) {
        cc <- colnames(Cs_arg[[v]]); if (is.null(cc)) cc <- seq_len(ncol(Cs_arg[[v]]))
        sprintf("%s: levels {%s}, contrast columns {%s}", v, paste(factor_levels[[v]], collapse = ", "), paste(cc, collapse = ", "))
      }, character(1)), collapse = "; ")
      stop(sprintf(paste0(
        "Could not associate coefficient '%s' with a model term via model.matrix()'s assign attribute. ",
        "Column names this function expects: %s. Factor information used: %s. If a coefficient name does ",
        "not appear in that list, the variable's coding differs from the one detected (check ",
        "levels() and contrasts() of that variable in the data used to fit the model)."),
        cn, paste(mm_colnames, collapse = ", "), fdesc), call. = FALSE)
    }
    pieces_template <- term_pieces_list[[tl]]
    subtokens <- strsplit(cn, ":", fixed = TRUE)[[1]]
    resolved <- vector("list", length(pieces_template))
    for (i in seq_along(pieces_template)) {
      pt <- pieces_template[[i]]
      if (pt$type == "continuous") {
        resolved[[i]] <- pt
      } else {
        lv <- factor_levels[[pt$raw_var]]
        C <- Cs[[pt$raw_var]]
        cc <- if (!is.null(C)) colnames(C) else NULL
        if (!is.null(C) && is.null(cc)) cc <- as.character(seq_len(ncol(C)))
        coded <- pt$coding == 1L && !is.null(C)
        labels <- if (coded) cc else lv
        cand <- which(vapply(subtokens, function(s) {
          startsWith(s, pt$raw_var) && substring(s, nchar(pt$raw_var) + 1) %in% labels
        }, logical(1)))
        if (length(cand) != 1) {
          stop(sprintf("Could not match a factor level/contrast column for '%s' within coefficient column '%s'.", pt$raw_var, cn))
        }
        lab <- substring(subtokens[cand], nchar(pt$raw_var) + 1)
        w <- if (coded) C[, match(lab, cc)] else as.numeric(lv == lab)
        w <- stats::setNames(as.numeric(w), lv)
        onehot <- sum(w == 1) == 1L && sum(w == 0) == length(w) - 1L
        resolved[[i]] <- list(type = "factor", raw_var = pt$raw_var,
                              level = if (onehot) lv[w == 1] else NA_character_,
                              weights = w, coded = coded, expr = NA_character_)
      }
    }
    column_map[[cn]] <- resolved
  }
  column_map
}

# Value taken by a factor column piece when its variable is fixed at a constant:
# a LEVEL name gives that level's weight; a numeric value that is not a level
# name is taken as the value of the factor's contrast columns (so 0 means
# "all contrast columns zero": the reference level for treatment contrasts,
# the average over levels for sum/Helmert contrasts).
.factor_piece_const <- function(p, const) {
  key <- as.character(const)
  if (length(key) == 1L && key %in% names(p$weights)) return(unname(p$weights[[key]]))
  if (is.numeric(const) && length(const) == 1L && isTRUE(p$coded)) return(as.numeric(const))
  stop(sprintf(paste0("Constant %s for factor '%s' is neither one of its levels (%s) nor usable as a contrast ",
                      "code (this coefficient is not contrast-coded)."),
               format(const), p$raw_var, paste(names(p$weights), collapse = ", ")), call. = FALSE)
}

.reduce_columns <- function(coefficients, column_map, constants, data) {
  beta0 <- unname(coefficients[["(Intercept)"]])
  reduced <- list()
  
  for (cn in names(column_map)) {
    pieces <- column_map[[cn]]
    coef_val <- unname(coefficients[[cn]])
    
    # Each coefficient becomes one or more (coefficient, pieces) alternatives:
    # constants multiply the coefficient; a contrast column that is a weighted
    # sum of level indicators expands into one alternative per level.
    alts <- list(list(coef = coef_val, pieces = list()))
    for (p in pieces) {
      is_fixed <- p$raw_var %in% names(constants)
      if (p$type == "continuous") {
        if (is_fixed) {
          env <- list2env(stats::setNames(list(constants[[p$raw_var]]), p$raw_var), parent = baseenv())
          val <- eval(str2lang(p$expr), envir = env)
          alts <- lapply(alts, function(a) { a$coef <- a$coef * val; a })
        } else {
          alts <- lapply(alts, function(a) { a$pieces <- c(a$pieces, list(p)); a })
        }
      } else if (is_fixed) {
        val <- .factor_piece_const(p, constants[[p$raw_var]])
        alts <- lapply(alts, function(a) { a$coef <- a$coef * val; a })
      } else {
        nz <- names(p$weights)[p$weights != 0]
        alts <- unlist(lapply(alts, function(a) lapply(nz, function(l) {
          list(coef = a$coef * p$weights[[l]],
               pieces = c(a$pieces, list(list(type = "factor", raw_var = p$raw_var, level = l, expr = NA_character_))))
        })), recursive = FALSE)
      }
    }
    
    for (a in alts) {
      new_coef <- a$coef
      if (new_coef == 0) next
      if (length(a$pieces) == 0) {
        beta0 <- beta0 + new_coef
      } else {
        key <- paste(sort(vapply(a$pieces, function(p)
          if (p$type == "continuous") p$expr else paste0(p$raw_var, "==", p$level),
          character(1))), collapse = " : ")
        if (is.null(reduced[[key]])) {
          reduced[[key]] <- list(coef = new_coef, pieces = a$pieces)
        } else {
          reduced[[key]]$coef <- reduced[[key]]$coef + new_coef
        }
      }
    }
  }
  list(beta0 = beta0, terms = reduced)
}

.eval_reduced_mu <- function(beta0, reduced_terms, data, link, mean_fn = NULL) {
  inv_link <- if (is.null(mean_fn)) .get_inverse_link(link) else mean_fn
  n <- nrow(data)
  eta <- rep(beta0, n)
  for (term in reduced_terms) {
    contrib <- rep(1, n)
    for (p in term$pieces) {
      piece_val <- if (p$type == "continuous") {
        eval(str2lang(p$expr), envir = data)
      } else {
        as.numeric(as.character(data[[p$raw_var]]) == p$level)
      }
      contrib <- contrib * piece_val
    }
    eta <- eta + term$coef * contrib
  }
  inv_link(eta)
}

# ---- Coefficient simplification (rational approximation) -----------------
.rational_approx <- function(x, max_denominator) {
  if (x == 0) return(list(num = 0, den = 1, value = 0))
  s <- sign(x); x <- abs(x)
  h0 <- 0; h1 <- 1; k0 <- 1; k1 <- 0
  b <- x
  num <- round(x); den <- 1
  repeat {
    a <- floor(b)
    h2 <- a * h1 + h0
    k2 <- a * k1 + k0
    if (k2 > max_denominator || !is.finite(k2)) break
    num <- h2; den <- k2
    h0 <- h1; h1 <- h2
    k0 <- k1; k1 <- k2
    if (b == a) break
    b <- 1 / (b - a)
    if (!is.finite(b)) break
  }
  list(num = s * num, den = den, value = s * num / den)
}

.simplify_reduced <- function(beta0, reduced_terms, data, link, original_mu,
                              tolerance, tolerance_type, max_denominator,
                              coef_tolerance, mean_fn = NULL,
                              psi = NULL, psi_fun = NULL, psi_idx = NULL) {
  # psi / psi_fun / psi_idx (ordbeta only): the cutpoints are approximated with the
  # same denominator bound and held to the same per-coefficient rules as the
  # regression coefficients; psi_fun(psi_vector) returns the E map for those
  # cutpoints and psi_idx says which cutpoints appear in the equation.
  denom_bound <- 1
  approx_psi <- NULL
  deviation <- Inf
  approx_beta0 <- NULL
  approx_terms <- NULL
  zeroed_labels <- character(0)
  imprecise_labels <- character(0)
  
  repeat {
    denom_bound <- denom_bound + 1
    approx_beta0 <- .rational_approx(beta0, denom_bound)
    approx_terms <- lapply(reduced_terms, function(t) {
      ap <- .rational_approx(t$coef, denom_bound)
      list(coef = ap$value, pieces = t$pieces, num = ap$num, den = ap$den)
    })
    mean_use <- mean_fn
    if (!is.null(psi)) {
      approx_psi <- lapply(psi, function(v) .rational_approx(v, denom_bound))
      mean_use <- psi_fun(vapply(approx_psi, `[[`, numeric(1), "value"))
    }
    approx_mu <- .eval_reduced_mu(approx_beta0$value, approx_terms, data, link, mean_use)
    
    deviation <- if (tolerance_type == "relative") {
      max(abs((approx_mu - original_mu) / pmax(abs(original_mu), 1e-8)))
    } else {
      max(abs(approx_mu - original_mu))
    }
    if (is.na(deviation)) {
      warning("Deviation could not be computed (NA), likely due to missing values in the validation data. ",
              "Stopping simplification search at the current denominator bound; treat the result with caution.")
      break
    }
    
    # Two per-coefficient checks, independent of the aggregate mu-based
    # tolerance above. The aggregate check alone is not a reliable proxy
    # for "each coefficient is a good approximation" — with many terms,
    # individual coefficient errors can partially cancel in aggregate,
    # letting the search stop early with some coefficients only accurate
    # to 2-3 decimal places even when the overall prediction looks fine.
    # (1) Never silently zero an originally-nonzero coefficient — that
    #     deletes a real term from the model, a structural change rather
    #     than a numeric approximation, regardless of tolerance.
    # (2) Every originally-nonzero coefficient (and the intercept) must
    #     individually be within coef_tolerance relative error of its own
    #     original value — a direct, aggregate-proof precision guarantee.
    zeroed_idx <- which(vapply(seq_along(reduced_terms), function(i) {
      reduced_terms[[i]]$coef != 0 && approx_terms[[i]]$num == 0
    }, logical(1)))
    zeroed_labels <- vapply(reduced_terms[zeroed_idx], function(t) {
      paste(vapply(t$pieces, .format_piece_display, character(1)), collapse = "*")
    }, character(1))
    
    beta0_rel_err <- if (beta0 != 0) abs(approx_beta0$value - beta0) / abs(beta0) else 0
    term_rel_err <- vapply(seq_along(reduced_terms), function(i) {
      orig <- reduced_terms[[i]]$coef
      if (orig == 0) return(0)
      abs(approx_terms[[i]]$coef - orig) / abs(orig)
    }, numeric(1))
    imprecise_idx <- which(term_rel_err > coef_tolerance)
    imprecise_labels <- vapply(reduced_terms[imprecise_idx], function(t) {
      paste(vapply(t$pieces, .format_piece_display, character(1)), collapse = "*")
    }, character(1))
    psi_rel_err <- numeric(0)
    if (!is.null(psi)) {
      psi_rel_err <- vapply(psi_idx, function(k) {
        if (psi[k] == 0) 0 else abs(approx_psi[[k]]$value - psi[k]) / abs(psi[k])
      }, numeric(1))
      psi_zero <- psi_idx[vapply(psi_idx, function(k) psi[k] != 0 && approx_psi[[k]]$num == 0, logical(1))]
      zeroed_labels <- c(zeroed_labels, sprintf("cutpoint psi%d", psi_zero))
      imprecise_labels <- c(imprecise_labels, sprintf("cutpoint psi%d", psi_idx[psi_rel_err > coef_tolerance]))
    }
    
    tolerance_met <- deviation <= tolerance
    no_bad_zeros <- length(zeroed_labels) == 0
    coefs_precise <- beta0_rel_err <= coef_tolerance && length(imprecise_labels) == 0
    if ((tolerance_met && no_bad_zeros && coefs_precise) || denom_bound >= max_denominator) break
  }
  
  if (length(zeroed_labels) > 0) {
    warning(sprintf(
      "Reached max_denominator = %d while %d originally-nonzero coefficient(s) still round to exactly 0: ",
      max_denominator, length(zeroed_labels)),
      paste(zeroed_labels, collapse = ", "),
      ". No nonzero whole-number-ratio approximation was found for these within the allowed denominator, so ",
      "they are left at 0 in this output — effectively DROPPED from the deployed equation. Increase ",
      "max_denominator if you need them retained with a genuine nonzero ratio.")
  }
  if (length(imprecise_labels) > 0) {
    warning(sprintf(
      "Reached max_denominator = %d with %d coefficient(s) still more than %.3g%% relative error from their original value: ",
      max_denominator, length(imprecise_labels), coef_tolerance * 100),
      paste(imprecise_labels, collapse = ", "),
      ". Increase max_denominator for tighter individual coefficients, or raise coef_tolerance to accept this.")
  }
  if (is.na(deviation) || deviation > tolerance) {
    warning(sprintf("Simplification did not reach the aggregate tolerance %.4g within max_denominator = %d; achieved deviation = %.4g.",
                    tolerance, max_denominator, deviation))
  }
  list(beta0 = approx_beta0, terms = approx_terms, deviation = deviation, denom_bound = denom_bound,
       max_coef_rel_err = max(c(beta0_rel_err, term_rel_err, psi_rel_err)),
       psi = approx_psi)
}

# ---- Validation against the model's own fitted values ---------------------
# Runs unconditionally (regardless of coef_simplify): reconstructs eta (the
# LINEAR PREDICTOR, before any link function) on the raw training data using
# ONLY spec$coefficients/spec$terms (i.e. ignoring any constants requested in
# THIS deploy_mean_model() call) and compares against the model's own
# in-sample linear predictor. Comparing on the eta scale rather than the mu
# (response) scale is deliberate: eta = X %*% beta is LINEAR in beta, so
# there is no link-function-related approximation gap possible for ANY
# model type — a deviation here can only mean the coefficient/design-matrix
# extraction itself is wrong, not an artifact of a nonlinear link or of
# averaging over a posterior distribution. See the v12 changelog note.
.validate_against_fitted <- function(spec) {
  if (is.null(spec$fitted)) {
    reason <- "Model's linear predictor could not be extracted."
    if (!is.null(spec$fitted_error)) {
      reason <- paste0(reason, " Underlying error: ", spec$fitted_error)
    }
    return(list(ok = FALSE, reason = reason))
  }
  if (is.null(spec$fit_frame)) {
    return(list(ok = FALSE, reason = "The model's internal fit frame could not be recovered; self-check skipped."))
  }
  eta_hat <- tryCatch(.eval_eta_from_frame(spec, spec$fit_frame), error = function(e) e)
  if (inherits(eta_hat, "error")) {
    return(list(ok = FALSE, reason = sprintf("Reconstruction from the stored fit frame failed: %s", conditionMessage(eta_hat))))
  }
  if (length(eta_hat) != length(spec$fitted)) {
    return(list(ok = FALSE, reason = sprintf(
      "Row-count mismatch even using the model's own stored fit frame (reconstructed: %d, model's eta: %d) — this is unexpected and worth investigating; self-check skipped.",
      length(eta_hat), length(spec$fitted))))
  }
  dev <- eta_hat - spec$fitted
  max_abs_dev <- max(abs(dev))
  rel_dev <- max(abs(dev) / pmax(abs(spec$fitted), 1e-8))
  list(ok = TRUE, max_abs_dev = max_abs_dev, rel_dev = rel_dev,
       rmse = sqrt(mean(dev^2)), n = length(dev),
       point_estimate_model = isTRUE(spec$point_estimate_model))
}


# ---- Equation formatting -------------------------------------------------
# Display only: numeric literals with 8+ decimals (as produced when a shift/
# scale is substituted inside a transformed expression) are shown to 6
# significant digits. The expression actually EVALUATED keeps full precision.
.round_numerics_in_expr <- function(txt, digits = 6) {
  m <- gregexpr("[0-9]+\\.[0-9]{8,}([eE][+-]?[0-9]+)?", txt)
  toks <- regmatches(txt, m)[[1]]
  if (length(toks) == 0) return(txt)
  rounded <- vapply(toks, function(tk) as.character(signif(as.numeric(tk), digits)), character(1))
  regmatches(txt, m) <- list(unname(rounded))
  txt
}

.format_piece_display <- function(p) {
  if (p$type == "continuous") {
    expr <- p$expr
    if (grepl("^I\\(.*\\)$", expr)) expr <- sub("^I\\((.*)\\)$", "\\1", expr)
    .round_numerics_in_expr(expr)
  } else {
    sprintf('[%s=="%s"]', p$raw_var, p$level)
  }
}

# Displays a coefficient as a whole-number ratio "(num/den)" when num/den are
# available (i.e. this coefficient came from .rational_approx()), otherwise
# falls back to a decimal. den is always a positive integer by construction
# (.rational_approx folds sign into num); den == 1 collapses to a bare
# integer rather than "(n/1)".
.format_coef_display <- function(coef_val, num = NULL, den = NULL, digits = 4) {
  if (!is.null(num) && !is.null(den)) {
    num_i <- as.integer(round(num)); den_i <- as.integer(round(den))
    if (den_i == 1) as.character(num_i) else sprintf("(%d/%d)", num_i, den_i)
  } else {
    as.character(signif(coef_val, digits))
  }
}

.format_equation <- function(beta0, reduced_terms, link, digits = 4,
                             beta0_num = NULL, beta0_den = NULL, ordbeta = NULL) {
  # Logit link: written as 1 / (1 + exp(L)) with L = -(linear predictor), i.e.
  # every coefficient is displayed with its sign reversed so that no minus sign
  # is needed inside the exponent. Display only; predictions are unaffected.
  sg <- if (identical(link, "logit")) -1 else 1
  nm <- function(x) if (is.null(x)) NULL else sg * x
  term_strs <- vapply(reduced_terms, function(t) {
    piece_strs <- vapply(t$pieces, .format_piece_display, character(1))
    coef_str <- .format_coef_display(sg * t$coef, nm(t[["num"]]), t[["den"]], digits)
    paste0(coef_str, "*", paste(piece_strs, collapse = "*"))
  }, character(1))
  
  beta0_str <- .format_coef_display(sg * beta0, nm(beta0_num), beta0_den, digits)
  eta_terms <- c(beta0_str, term_strs)
  linear_predictor <- paste(eta_terms, collapse = " + ")
  linear_predictor <- gsub("\\+ -", "- ", linear_predictor)
  eta_str <- paste0("(", linear_predictor, ")")
  
  rhs <- switch(link,
                logit    = sprintf("1 / (1 + exp(%s))", eta_str),
                log      = sprintf("exp(%s)", eta_str),
                identity = eta_str,
                probit   = sprintf("Phi(%s)", eta_str),
                cloglog  = sprintf("1 - exp(-exp(%s))", eta_str),
                sprintf("g^-1(%s)  [link = %s]", eta_str, link)
  )
  if (!is.null(ordbeta)) {
    # ordbeta: E[y] = P1 + (P(y > 0) - P1) * mu, with P(y > 0) = plogis(eta - psi1)
    # and P1 = plogis(eta - psi2) (cutpoints always on the logit scale). For the
    # logit link, with L = -eta: plogis(eta - psi) = 1 / (1 + exp(L + psi)).
    psi <- ordbeta$psi
    # |psi_k| as text: a whole-number ratio when simplified, otherwise 10 significant digits
    fmt_abs <- function(k) {
      if (!is.null(ordbeta$psi_num)) .format_coef_display(abs(psi[k]), abs(ordbeta$psi_num[k]), ordbeta$psi_den[k])
      else format(abs(psi[k]), digits = 10, trim = TRUE)
    }
    mu_str <- switch(link,
                     logit = "1 / (1 + exp(L))", log = "exp(eta)", identity = "eta", probit = "Phi(eta)",
                     cloglog = "1 - exp(-exp(eta))", sprintf("g^-1(eta)  [link = %s]", link))
    if (identical(link, "logit")) {
      shift <- function(k) sprintf("L %s %s", if (psi[k] < 0) "-" else "+", fmt_abs(k))
      ppos <- sprintf("1 / (1 + exp(%s))", shift(1))
      p1   <- sprintf("1 / (1 + exp(%s))", shift(2))
      lhs  <- sprintf("  L = %s     [L = -(linear predictor)]", eta_str)
      e_drop <- sprintf("1 / ((1 + exp(L)) * (1 + exp(%s)))", shift(1))
    } else {
      cut <- function(k) sprintf("1 / (1 + exp(%s - eta))", if (psi[k] < 0) paste0("(-", fmt_abs(k), ")") else fmt_abs(k))
      ppos <- cut(1); p1 <- cut(2)
      lhs  <- sprintf("  eta = %s", eta_str)
      e_drop <- "P(y > 0) * mu"
    }
    lines <- c("E[y] = expected value of the response, INCLUDING the point masses at 0 and 1 (not the beta-component mean mu):",
               lhs,
               sprintf("  P(y > 0) = %s", ppos))
    if (!isTRUE(ordbeta$drop_p1)) lines <- c(lines, sprintf("  P1 = P(y = 1) = %s", p1))
    lines <- c(lines, sprintf("  mu = %s", mu_str))
    lines <- c(lines, if (isTRUE(ordbeta$drop_p1)) {
      sprintf("  E = %s     [P1 terms dropped]", e_drop)
    } else {
      "  E = P1 + (P(y > 0) - P1) * mu"
    })
    return(paste(lines, collapse = "\n"))
  }
  sprintf("mu = %s", rhs)
}

# ---- Un-centring / un-standardising ----------------------------------------
# A model fitted on z = (x_raw - center)/scale can be re-expressed in terms of
# x_raw by substituting that relation into the linear predictor and
# collecting terms:
#   * a bare z piece becomes (1/scale)*x_raw + (-center/scale)*1, so every
#     term containing z expands into 2 sub-terms (3-way interactions of two
#     scaled variables expand into 4, etc.). The pieces that now carry no
#     variable fold into lower-order terms or the intercept, and terms with
#     identical remaining pieces are merged (summed).
#   * a TRANSFORMED piece such as I(exp(0.03*z)) or I(log10(z)) cannot in
#     general be absorbed into a coefficient, so z is substituted textually
#     by ((x_raw - center)/scale) inside the expression instead.
# The shift/scale themselves cannot be read off a scaled column alone (a
# standardised column always has mean 0 / SD 1), so they are recovered, in
# priority order, from (1) user-supplied values, (2) an exact linear fit
# between the scaled column and its raw column, (3) base::scale() attributes.

.fit_linear_relation <- function(z, x, v, raw) {
  z <- as.numeric(z); x <- as.numeric(x)
  ok <- is.finite(z) & is.finite(x)
  if (sum(ok) < 3) {
    stop(sprintf("Too few complete rows (%d) pairing '%s' with raw column '%s' to recover its shift/scale.",
                 sum(ok), v, raw))
  }
  zo <- z[ok]; xo <- x[ok]
  if (stats::sd(xo) == 0) {
    stop(sprintf("Raw column '%s' is constant, so the shift/scale for '%s' cannot be recovered from it.", raw, v))
  }
  fit <- stats::lm.fit(cbind(1, xo), zo)
  a <- unname(fit$coefficients[1]); b <- unname(fit$coefficients[2])
  if (!is.finite(a) || !is.finite(b) || b == 0) {
    stop(sprintf("Could not fit a usable linear relation between '%s' and raw column '%s'.", v, raw))
  }
  resid <- zo - (a + b * xo)
  max_resid <- max(abs(resid))
  zsd <- stats::sd(zo)
  rel <- if (zsd > 0) max_resid / zsd else max_resid
  if (rel > 1e-2) {
    stop(sprintf(paste0("'%s' is not an exact linear (centred/standardised) transformation of raw column '%s': ",
                        "largest residual %.3g (%.3g of its SD). Check that '%s' really is the raw version of '%s' ",
                        "(supply a named vector such as c(%s = \"<raw column>\") if not), and that no other ",
                        "transformation (log, rank, winsorising...) was applied."),
                 v, raw, max_resid, rel, raw, v, v))
  }
  if (rel > 1e-6) {
    warning(sprintf(paste0("'%s' deviates slightly from an exact linear transformation of '%s' (largest residual ",
                           "%.3g). If the scaled column was rounded before model fitting, the recovered shift/scale ",
                           "are approximate."), v, raw, max_resid))
  }
  list(center = -a / b, scale = 1 / b, max_resid = max_resid,
       raw_mean = mean(xo), raw_sd = stats::sd(xo))
}

.resolve_scaling <- function(centred_vars, stdised_vars,
                             scaling_data, scaling_values, model_data, model_vars) {
  norm_spec <- function(x, arg) {
    if (is.null(x) || length(x) == 0) return(list(vars = character(0), raw = character(0)))
    x <- unlist(x)
    if (!is.character(x)) {
      stop(sprintf(paste0("'%s' must be a character vector (or list of strings) of model variable names. To map a ",
                          "model variable to a differently-named raw column use a named vector, ",
                          "c(modelvar = \"rawcolumn\")."), arg))
    }
    nm <- names(x)
    if (is.null(nm)) nm <- rep("", length(x))
    list(vars = unname(ifelse(nzchar(nm), nm, x)),
         raw  = unname(ifelse(nzchar(nm), x, NA_character_)))
  }
  cs <- norm_spec(centred_vars, "centred_vars")
  ss <- norm_spec(stdised_vars, "stdised_vars")
  all_vars <- c(cs$vars, ss$vars)
  if (length(all_vars) == 0) return(list())
  
  dup <- unique(all_vars[duplicated(all_vars)])
  if (length(dup) > 0) {
    stop(sprintf("Variable(s) listed more than once across centred_vars / stdised_vars: %s", paste(dup, collapse = ", ")))
  }
  not_in_model <- setdiff(all_vars, model_vars)
  if (length(not_in_model) > 0) {
    stop(sprintf("centred_vars / stdised_vars contain name(s) that are not variables in this model: %s. Model variables are: %s",
                 paste(not_in_model, collapse = ", "), paste(model_vars, collapse = ", ")))
  }
  kinds <- c(rep("centred", length(cs$vars)), rep("standardised", length(ss$vars)))
  raws  <- c(cs$raw, ss$raw)
  
  frames <- list(scaling_data = scaling_data, model_data = model_data)
  frames <- frames[!vapply(frames, is.null, logical(1))]
  frame_label <- c(scaling_data = "scaling_data", model_data = "the model's data")
  
  scaling <- list()
  for (i in seq_along(all_vars)) {
    v <- all_vars[i]; kind <- kinds[i]; raw <- raws[i]
    if (is.na(raw)) {
      stop(sprintf(paste0("No raw variable was named for '%s'. Nothing is inferred from variable names (e.g. suffixes); ",
                          "name the raw input explicitly with a named vector, e.g. stdised_vars = c(%s = \"<raw variable name>\"). ",
                          "Any model variable not listed in centred_vars / stdised_vars is treated as being on its natural scale."),
                   v, v))
    }
    if (raw %in% model_vars) {
      stop(sprintf("Raw variable '%s' (for '%s') is itself a variable in the model formula; this is not supported.", raw, v))
    }
    
    center <- NA_real_; scale <- NA_real_; source <- NA_character_
    max_resid <- NA_real_; raw_mean <- NA_real_; raw_sd <- NA_real_
    found <- FALSE
    
    if (!is.null(scaling_values) && v %in% names(scaling_values)) {
      vals <- scaling_values[[v]]
      if (is.null(names(vals))) {
        if (length(vals) == 1) vals <- c(center = vals, scale = 1)
        else if (length(vals) == 2) names(vals) <- c("center", "scale")
        else stop(sprintf("scaling_values[['%s']] must be c(center=, scale=) or a single centre value.", v))
      }
      center <- if ("center" %in% names(vals)) as.numeric(vals[["center"]]) else 0
      scale  <- if ("scale"  %in% names(vals)) as.numeric(vals[["scale"]])  else 1
      source <- "user-supplied scaling_values"
      found <- TRUE
    }
    if (!found) {
      for (fn in names(frames)) {
        f <- frames[[fn]]
        if (is.data.frame(f) && raw %in% names(f) && v %in% names(f)) {
          fit <- .fit_linear_relation(f[[v]], f[[raw]], v, raw)
          center <- fit$center; scale <- fit$scale; max_resid <- fit$max_resid
          raw_mean <- fit$raw_mean; raw_sd <- fit$raw_sd
          source <- sprintf("exact linear fit of '%s' against raw column '%s' in %s", v, raw, frame_label[[fn]])
          found <- TRUE
          break
        }
      }
    }
    if (!found) {
      for (fn in names(frames)) {
        f <- frames[[fn]]
        if (is.data.frame(f) && v %in% names(f)) {
          ctr <- attr(f[[v]], "scaled:center"); scl <- attr(f[[v]], "scaled:scale")
          if (!is.null(ctr) || !is.null(scl)) {
            center <- if (!is.null(ctr)) as.numeric(ctr)[1] else 0
            scale  <- if (!is.null(scl)) as.numeric(scl)[1] else 1
            source <- sprintf("base::scale() attributes on '%s' in %s", v, frame_label[[fn]])
            found <- TRUE
            break
          }
        }
      }
    }
    if (!found) {
      stop(sprintf(paste0("Could not recover the shift/scale for '%s'. A scaled column alone does not determine them. ",
                          "Provide ONE of: (a) the raw column '%s' alongside '%s' in scaling_data (e.g. the full source ",
                          "data frame the model data was taken from) or in the model data; (b) explicit values via ",
                          "scaling_values = list(%s = c(center = <value>, scale = <value>)); (c) a scaled column ",
                          "created with base::scale(), which carries the needed attributes."),
                   v, raw, v, v))
    }
    if (!is.finite(center) || !is.finite(scale) || scale == 0) {
      stop(sprintf("Recovered an unusable shift/scale for '%s' (center = %s, scale = %s).", v, center, scale))
    }
    if (kind == "centred") {
      if (abs(scale - 1) > 1e-6) {
        stop(sprintf(paste0("'%s' was declared as centred (shift only), but the recovered scale factor is %.6g rather than 1. ",
                            "If it was also divided by a factor (standardised), list it in stdised_vars instead."),
                     v, scale))
      }
      scale <- 1
    }
    scaling[[v]] <- list(kind = kind, raw_name = raw, center = center, scale = scale, source = source,
                         max_resid = max_resid, raw_mean = raw_mean, raw_sd = raw_sd)
  }
  raw_names <- vapply(scaling, function(s) s$raw_name, character(1))
  if (anyDuplicated(raw_names) > 0) {
    stop("Two different model variables map to the same raw variable; each scaled variable needs its own raw column.")
  }
  scaling
}

# Model-scale columns (z) computed from raw inputs; leaves z untouched if the
# raw column is absent.
.apply_scaling <- function(data, scaling) {
  for (v in names(scaling)) {
    s <- scaling[[v]]
    if (s$raw_name %in% names(data)) {
      data[[v]] <- (as.numeric(data[[s$raw_name]]) - s$center) / s$scale
    }
  }
  data
}

# Raw columns reconstructed from z (x = center + scale*z) when only the
# model-scale column is present, so validation can run on the model's own rows.
.ensure_raw_columns <- function(data, scaling) {
  for (v in names(scaling)) {
    s <- scaling[[v]]
    if (!(s$raw_name %in% names(data)) && v %in% names(data)) {
      data[[s$raw_name]] <- s$center + s$scale * as.numeric(data[[v]])
    }
  }
  data
}

.term_key <- function(pieces) {
  paste(sort(vapply(pieces, function(p)
    if (p$type == "continuous") p$expr else paste0(p$raw_var, "==", p$level),
    character(1))), collapse = " : ")
}

.substitute_scaled_expr <- function(expr_str, v, raw, center, scale) {
  repl <- as.name(raw)
  if (center != 0) {
    repl <- call("(", if (center > 0) call("-", as.name(raw), center) else call("+", as.name(raw), -center))
  }
  if (scale != 1) repl <- call("(", call("/", repl, scale))
  e <- do.call("substitute", list(str2lang(expr_str), stats::setNames(list(repl), v)))
  paste(trimws(deparse(e, width.cutoff = 500L)), collapse = " ")
}

# exp() of something linear in a scaled variable z = (x - c)/k can be absorbed
# EXACTLY into the term's coefficient:
#   exp(a*z + b) = exp(b - a*c/k) * exp((a/k)*x)
# so only the multiplier changes (no extra terms, unlike polynomial pieces).
# Returns NULL when the piece is not of that form (or the multiplier would
# overflow/underflow), in which case z is substituted inside the expression.
.exp_absorb <- function(expr_str, v, raw, center, scale) {
  e <- tryCatch(str2lang(expr_str), error = function(err) NULL)
  if (is.null(e)) return(NULL)
  repeat {   # strip I( ) and ( )
    if (is.call(e) && is.name(e[[1]]) && as.character(e[[1]]) %in% c("I", "(") && length(e) == 2L) e <- e[[2]] else break
  }
  if (!(is.call(e) && is.name(e[[1]]) && as.character(e[[1]]) == "exp" && length(e) == 2L)) return(NULL)
  d <- .affine_decompose(e[[2]])
  if (is.null(d$inner) || !identical(d$inner, as.name(v))) return(NULL)
  rate <- d$a / scale
  logmult <- d$b - d$a * center / scale
  if (!is.finite(rate) || !is.finite(logmult) || abs(logmult) > 600) return(NULL)
  rate_txt <- format(rate, digits = 15, scientific = FALSE, trim = TRUE)
  arg <- if (rate == 1) raw else paste0(rate_txt, " * ", raw)
  list(mult = exp(logmult), expr = paste0("exp(", arg, ")"))
}

.unscale_reduced <- function(beta0, reduced_terms, scaling) {
  out <- list()
  beta0_new <- beta0
  add_term <- function(coef, pieces) {
    if (coef == 0) return(invisible(NULL))
    if (length(pieces) == 0) {
      beta0_new <<- beta0_new + coef
      return(invisible(NULL))
    }
    key <- .term_key(pieces)
    if (is.null(out[[key]])) {
      out[[key]] <<- list(coef = coef, pieces = pieces)
    } else {
      out[[key]]$coef <<- out[[key]]$coef + coef
    }
    invisible(NULL)
  }
  
  for (term in reduced_terms) {
    kept <- list()      # pieces carried over unchanged (or with z substituted inside an expression)
    lin <- list()       # bare scaled pieces, which expand into (x term) + (constant term)
    mult <- 1           # multiplier from exp() pieces whose shift is absorbed into the coefficient
    for (p in term$pieces) {
      if (p$type == "continuous" && p$raw_var %in% names(scaling)) {
        s <- scaling[[p$raw_var]]
        if (identical(p$expr, p$raw_var)) {
          lin[[length(lin) + 1]] <- s
        } else {
          ab <- .exp_absorb(p$expr, p$raw_var, s$raw_name, s$center, s$scale)
          if (!is.null(ab)) {
            mult <- mult * ab$mult
            kept[[length(kept) + 1]] <- list(type = "continuous", raw_var = s$raw_name, expr = ab$expr)
          } else {
            kept[[length(kept) + 1]] <- list(
              type = "continuous", raw_var = s$raw_name,
              expr = .substitute_scaled_expr(p$expr, p$raw_var, s$raw_name, s$center, s$scale))
          }
        }
      } else {
        kept[[length(kept) + 1]] <- p
      }
    }
    m <- length(lin)
    for (mask in 0:(2^m - 1)) {
      coef <- term$coef * mult
      pieces <- kept
      for (j in seq_len(m)) {
        s <- lin[[j]]
        if (bitwAnd(mask, 2^(j - 1)) != 0) {
          coef <- coef / s$scale
          pieces[[length(pieces) + 1]] <- list(type = "continuous", raw_var = s$raw_name, expr = s$raw_name)
        } else {
          coef <- coef * (-s$center / s$scale)
        }
      }
      add_term(coef, pieces)
    }
  }
  
  # Drop terms that cancelled to numerical noise (e.g. 1e-17 from coefficients
  # that sum to zero mathematically), which would otherwise be treated as
  # genuine nonzero coefficients downstream.
  if (length(out) > 0) {
    cmax <- max(abs(c(beta0_new, vapply(out, function(t) t$coef, numeric(1)))))
    keep <- vapply(out, function(t) abs(t$coef) > 1e-12 * cmax, logical(1))
    out <- out[keep]
  }
  list(beta0 = beta0_new, terms = out)
}

.scaling_formula_string <- function(s, digits = 6) {
  num <- if (s$center == 0) {
    s$raw_name
  } else if (s$center > 0) {
    sprintf("%s - %s", s$raw_name, format(signif(s$center, digits)))
  } else {
    sprintf("%s + %s", s$raw_name, format(signif(-s$center, digits)))
  }
  if (s$scale == 1) num else sprintf("(%s)/%s", num, format(signif(s$scale, digits)))
}

# ---- Data-dependent terms (mean(x) etc. inside a formula) -------------------
# A term such as I(log10(x) - log10(mean(x))) contains a summary of the DATA.
# stats::model.frame()/model.matrix() re-evaluate that summary on whatever data
# they are given, so evaluating the model's terms on NEW data silently
# recomputes mean(x) from the new data (for a single new row,
# log10(x) - log10(mean(x)) is always 0), whereas the coefficients were
# estimated using the mean of the FITTING data. Each such call is therefore
# replaced by the number it took at fitting time. Which data that number was
# computed over (all rows passed to the fitting function, or only the rows
# kept after missing-value removal) is not assumed: each candidate is tested
# by comparing the deployed linear predictor with the model's own.

.DATA_SUMMARY_FNS <- c("mean", "median", "sd", "var", "min", "max", "sum",
                       "mad", "IQR", "length", "weighted.mean")

.dp <- function(x) paste(trimws(deparse(x, width.cutoff = 500L)), collapse = " ")

.call_fn_name <- function(x) {
  fn <- x[[1]]
  if (is.name(fn)) return(as.character(fn))
  if (is.call(fn) && length(fn) == 3 && is.name(fn[[1]]) &&
      as.character(fn[[1]]) %in% c("::", ":::")) return(as.character(fn[[3]]))
  NA_character_
}

# Replaces every summary call that involves a variable by its numeric value.
.freeze_expr <- function(e, data, env) {
  items <- list()
  walk <- function(x) {
    if (!is.call(x)) return(x)
    fname <- .call_fn_name(x)
    if (!is.na(fname) && fname %in% .DATA_SUMMARY_FNS && length(all.vars(x)) > 0) {
      txt <- .dp(x)
      val <- tryCatch(eval(x, data, env), error = function(err) err)
      if (inherits(val, "error")) {
        stop(sprintf("Could not evaluate '%s' on the fitting data: %s", txt, conditionMessage(val)), call. = FALSE)
      }
      if (!is.numeric(val) || length(val) != 1L || !is.finite(val)) {
        stop(sprintf(paste0("'%s' did not evaluate to a single finite number on the fitting data. Data-dependent ",
                            "terms must reduce to one number (e.g. mean(x)); vector-valued ones such as ",
                            "cumsum(x) or rank(x) are not supported."), txt), call. = FALSE)
      }
      items[[length(items) + 1L]] <<- list(call = txt, value = as.numeric(val))
      return(as.numeric(val))
    }
    for (i in seq_along(x)[-1L]) x[i] <- list(walk(x[[i]]))
    x
  }
  list(expr = walk(e), items = items)
}

# Rebuilds the terms with the data-dependent calls frozen. The model-matrix
# column names contain the deparsed expression (and so change when a call is
# replaced by a number), so the coefficients are renamed to the new column
# names; old and new columns correspond one-to-one by position.
.make_frozen_spec <- function(spec, data) {
  f <- stats::formula(spec$terms)
  env <- environment(f)
  if (is.null(env)) env <- globalenv()
  rhs_i <- length(f)
  fr <- .freeze_expr(f[[rhs_i]], data, env)
  if (length(fr$items) == 0L) return(NULL)
  
  f2 <- f
  f2[[rhs_i]] <- fr$expr
  environment(f2) <- env
  terms2 <- stats::delete.response(stats::terms(f2))
  
  cn_old <- colnames(stats::model.matrix(spec$terms, .make_synthetic_frame_for_colnames(spec$terms, data, spec$xlevels),
                                         contrasts.arg = spec$contrasts))
  cn_new <- colnames(stats::model.matrix(terms2,     .make_synthetic_frame_for_colnames(terms2, data, spec$xlevels),
                                         contrasts.arg = spec$contrasts))
  idx <- match(names(spec$coefficients), cn_old)
  if (anyNA(idx) || length(cn_old) != length(cn_new)) {
    stop(paste0("Could not map the model's coefficient names onto the model-matrix columns after replacing ",
                "data-dependent terms (coefficient names not found: ",
                paste(names(spec$coefficients)[is.na(idx)], collapse = ", "), ")."), call. = FALSE)
  }
  cf2 <- spec$coefficients
  names(cf2) <- cn_new[idx]
  
  spec2 <- spec
  spec2$terms <- terms2
  spec2$coefficients <- cf2
  list(spec = spec2, items = fr$items)
}

# Row positions in the raw data that correspond to the model's own fitted
# values (same rows, same order). Alignment is by row names and is then
# double-checked against any variables present in both frames, so a frame
# whose row names were reset cannot silently produce a wrong pairing.
.aligned_rows <- function(spec) {
  raw <- spec$data
  if (!isTRUE(spec$data_is_raw) || !is.data.frame(raw) || is.null(spec$fitted)) return(NULL)
  n_fit <- length(spec$fitted)
  ff <- spec$fit_frame
  ff_ok <- is.data.frame(ff) && nrow(ff) == n_fit
  shared <- character(0)
  if (ff_ok) {
    shared <- intersect(names(ff), names(raw))
    shared <- shared[vapply(shared, function(v) is.atomic(ff[[v]]) && !is.matrix(ff[[v]]), logical(1))]
  }
  # a candidate alignment is only accepted if every variable present in both
  # frames (up to 5) agrees row for row
  verified <- function(idx) {
    if (is.null(idx) || length(idx) != n_fit) return(FALSE)
    for (v in utils::head(shared, 5L)) {
      a <- as.character(raw[[v]][idx]); b <- as.character(ff[[v]])
      if (!isTRUE(all(a == b | (is.na(a) & is.na(b))))) return(FALSE)
    }
    TRUE
  }
  cands <- list()
  if (ff_ok) {
    m <- match(rownames(ff), rownames(raw))                      # 1. by row names
    if (!anyNA(m) && !anyDuplicated(m)) cands[[length(cands) + 1L]] <- m
    if (length(shared) > 0 && nrow(raw) > n_fit) {               # 2. complete cases (row names reset)
      cc <- which(stats::complete.cases(raw[, shared, drop = FALSE]))
      if (length(cc) == n_fit) cands[[length(cands) + 1L]] <- cc
    }
  }
  if (nrow(raw) == n_fit) cands[[length(cands) + 1L]] <- seq_len(n_fit)   # 3. identical row sets
  for (cd in cands) if (verified(cd)) return(cd)
  NULL
}

# End-to-end check of the DEPLOYED path: raw inputs (un-scaled variables,
# untransformed columns) -> linear predictor, compared with the model's own
# linear predictor on the rows the model used. Unlike the stored-frame check,
# this exercises the same code path as the returned function, so it catches
# data-dependent terms, un-scaling mistakes and similar problems.
.validate_deployment_path <- function(spec, scaling) {
  idx <- .aligned_rows(spec)
  if (is.null(idx)) {
    return(list(ok = FALSE, reason = paste0("the raw fitting data could not be matched row-for-row to the model's ",
                                            "own fitted values (row names/values did not align, or the raw data was unavailable)")))
  }
  rows <- spec$data[idx, , drop = FALSE]
  eta <- tryCatch(.eval_eta(spec, .apply_scaling(.ensure_raw_columns(rows, scaling), scaling)),
                  error = function(e) e)
  if (inherits(eta, "error")) {
    return(list(ok = FALSE, reason = sprintf("evaluating the deployed path failed: %s", conditionMessage(eta))))
  }
  dev <- eta - spec$fitted
  list(ok = TRUE, max_abs_dev = max(abs(dev), na.rm = TRUE), rmse = sqrt(mean(dev^2, na.rm = TRUE)),
       n = length(dev), n_na = sum(is.na(dev)))
}

.freeze_data_dependent <- function(spec, fit_data, scaling) {
  if (!any(all.names(stats::formula(spec$terms)) %in% .DATA_SUMMARY_FNS)) {
    return(list(spec = spec, info = NULL))
  }
  if (!is.null(fit_data)) {
    if (!is.data.frame(fit_data)) stop("fit_data must be a data frame.", call. = FALSE)
    spec$data <- fit_data
    spec$data_is_raw <- TRUE
  }
  base_data <- if (isTRUE(spec$data_is_raw)) spec$data else NULL
  if (is.null(base_data) || !is.data.frame(base_data)) {
    stop(paste0("The model formula contains data-dependent term(s) (a summary such as mean(x) inside the formula), ",
                "which must be fixed at their fitting-data values, but the fitting data could not be recovered. ",
                "Supply the data frame the model was fitted to via fit_data = <data frame>."), call. = FALSE)
  }
  missing_vars <- setdiff(all.vars(stats::formula(spec$terms)), names(base_data))
  if (length(missing_vars) > 0) {
    stop(sprintf("The fitting data is missing variable(s) needed to evaluate the data-dependent term(s): %s",
                 paste(missing_vars, collapse = ", ")), call. = FALSE)
  }
  
  candidates <- list(list(label = sprintf("all %d rows of the fitting data", nrow(base_data)), data = base_data))
  idx <- .aligned_rows(spec)
  if (!is.null(idx) && length(idx) < nrow(base_data)) {
    candidates[[2]] <- list(label = sprintf("the %d rows kept by the model (after missing-value removal)", length(idx)),
                            data = base_data[idx, , drop = FALSE])
  }
  
  tol <- 1e-7 * (if (is.null(spec$fitted)) 1 else max(1, max(abs(spec$fitted), na.rm = TRUE)))
  best <- NULL
  tried <- character(0)
  verified <- FALSE
  for (cand in candidates) {
    fz <- .make_frozen_spec(spec, cand$data)
    if (is.null(fz)) return(list(spec = spec, info = NULL))
    chk <- .validate_deployment_path(fz$spec, scaling)
    tried <- c(tried, sprintf("%s: %s", cand$label,
                              if (isTRUE(chk$ok)) sprintf("max|dev| = %.3g", chk$max_abs_dev) else "could not be checked"))
    res <- list(label = cand$label, fz = fz, chk = chk)
    if (isTRUE(chk$ok) && chk$max_abs_dev <= tol) { best <- res; verified <- TRUE; break }
    if (is.null(best) || (isTRUE(chk$ok) && (!isTRUE(best$chk$ok) || chk$max_abs_dev < best$chk$max_abs_dev))) best <- res
  }
  
  if (!verified && isTRUE(best$chk$ok)) {
    stop(sprintf(paste0("The data-dependent term(s) (%s) could not be reproduced: for every candidate the deployed ",
                        "linear predictor differs from the model's own by more than %.2g. Candidates tried -- %s. ",
                        "The summary was probably computed over different data to that available here; supply the ",
                        "exact data frame passed to the fitting function via fit_data = <data frame>."),
                 paste(vapply(best$fz$items, function(it) it$call, character(1)), collapse = "; "), tol,
                 paste(tried, collapse = "; ")), call. = FALSE)
  }
  if (!verified) {
    warning(sprintf(paste0("Data-dependent term(s) (%s) were fixed at their values over %s, but this could not be ",
                           "verified against the model's own linear predictor (%s). Check deployed(newdata) against ",
                           "the original model before relying on it."),
                    paste(vapply(best$fz$items, function(it) it$call, character(1)), collapse = "; "),
                    best$label, best$chk$reason), call. = FALSE)
  }
  list(spec = best$fz$spec,
       info = list(items = best$fz$items, source = best$label, verified = verified,
                   max_abs_dev = if (isTRUE(best$chk$ok)) best$chk$max_abs_dev else NA_real_))
}

# ---- Shifts / scalings inside transformed pieces ----------------------------
# Writes a piece expression e as a*inner + b, where a and b are numbers, by
# looking through I(), brackets, + and - (binary/unary), and * or / by a
# constant. E.g. I(log10(x) - 0.7) -> a = 1, b = -0.7, inner = log10(x).
# Anything else is returned as a = 1, b = 0 (unchanged).
.affine_decompose <- function(e) {
  const_val <- function(x) {
    if (length(all.vars(x)) == 0L) {
      v <- tryCatch(eval(x, baseenv()), error = function(err) NULL)
      if (is.numeric(v) && length(v) == 1L && is.finite(v)) return(as.numeric(v))
    }
    NULL
  }
  rec <- function(x) {
    cv <- const_val(x)
    if (!is.null(cv)) return(list(a = 0, b = cv, inner = NULL))
    if (is.call(x) && is.name(x[[1]])) {
      op <- as.character(x[[1]]); n <- length(x)
      if (op %in% c("(", "I") && n == 2L) return(rec(x[[2]]))
      if (op == "+" && n == 2L) return(rec(x[[2]]))
      if (op == "-" && n == 2L) {
        r <- rec(x[[2]]); return(list(a = -r$a, b = -r$b, inner = r$inner))
      }
      if (op %in% c("+", "-") && n == 3L) {
        l <- rec(x[[2]]); r <- rec(x[[3]]); sg <- if (op == "+") 1 else -1
        if (is.null(l$inner)) return(list(a = sg * r$a, b = l$b + sg * r$b, inner = r$inner))
        if (is.null(r$inner)) return(list(a = l$a, b = l$b + sg * r$b, inner = l$inner))
        if (identical(l$inner, r$inner)) {
          return(list(a = l$a + sg * r$a, b = l$b + sg * r$b, inner = l$inner))
        }
      }
      if (op == "*" && n == 3L) {
        l <- rec(x[[2]]); r <- rec(x[[3]])
        if (is.null(l$inner) && !is.null(r$inner)) return(list(a = l$b * r$a, b = l$b * r$b, inner = r$inner))
        if (is.null(r$inner) && !is.null(l$inner)) return(list(a = r$b * l$a, b = r$b * l$b, inner = l$inner))
      }
      if (op == "/" && n == 3L) {
        l <- rec(x[[2]]); r <- rec(x[[3]])
        if (is.null(r$inner) && !is.null(l$inner) && r$b != 0) {
          return(list(a = l$a / r$b, b = l$b / r$b, inner = l$inner))
        }
      }
    }
    list(a = 1, b = 0, inner = x)
  }
  rec(e)
}

# Re-expresses pieces of the form (a*inner + b) as a*inner plus a constant b,
# distributing across the term: coef*(a*inner + b)*rest becomes
# (coef*a)*inner*rest + (coef*b)*rest. The constant parts merge into
# lower-order terms (or the intercept), exactly as for centring/scaling.
# Terms with no such piece are left untouched.
.expand_affine_pieces <- function(beta0, reduced_terms) {
  decomp_piece <- function(p) {
    if (p$type != "continuous") return(NULL)
    d <- tryCatch(.affine_decompose(str2lang(p$expr)), error = function(e) NULL)
    if (is.null(d) || is.null(d$inner)) return(NULL)
    if (d$a == 1 && d$b == 0) return(NULL)
    inner_txt <- .dp(d$inner)
    list(a = d$a, b = d$b,
         piece = list(type = "continuous", raw_var = p$raw_var,
                      expr = if (is.name(d$inner)) inner_txt else paste0("I(", inner_txt, ")")))
  }
  any_aff <- any(vapply(reduced_terms, function(t)
    any(vapply(t$pieces, function(p) !is.null(decomp_piece(p)), logical(1))), logical(1)))
  if (!any_aff) return(list(beta0 = beta0, terms = reduced_terms))
  
  out <- list(); beta0_new <- beta0
  add_term <- function(coef, pieces) {
    if (coef == 0) return(invisible(NULL))
    if (length(pieces) == 0) { beta0_new <<- beta0_new + coef; return(invisible(NULL)) }
    key <- .term_key(pieces)
    if (is.null(out[[key]])) out[[key]] <<- list(coef = coef, pieces = pieces)
    else out[[key]]$coef <<- out[[key]]$coef + coef
    invisible(NULL)
  }
  for (term in reduced_terms) {
    kept <- list(); aff <- list()
    for (p in term$pieces) {
      d <- decomp_piece(p)
      if (is.null(d)) kept[[length(kept) + 1L]] <- p else aff[[length(aff) + 1L]] <- d
    }
    m <- length(aff)
    for (mask in 0:(2^m - 1)) {
      coef <- term$coef; pieces <- kept
      for (j in seq_len(m)) {
        if (bitwAnd(mask, 2^(j - 1)) != 0) {
          coef <- coef * aff[[j]]$a
          pieces[[length(pieces) + 1L]] <- aff[[j]]$piece
        } else {
          coef <- coef * aff[[j]]$b
        }
      }
      add_term(coef, pieces)
    }
  }
  # drop terms that cancelled to numerical noise
  if (length(out) > 0) {
    cmax <- max(abs(c(beta0_new, vapply(out, function(t) t$coef, numeric(1)))))
    out <- out[vapply(out, function(t) abs(t$coef) > 1e-12 * cmax, logical(1))]
  }
  list(beta0 = beta0_new, terms = out)
}

# Batch-independence check of the RETURNED function. Each row's prediction
# must not depend on which other rows are passed alongside it (a formula term
# such as mean(x) recomputed from the input would break this). A deterministic
# sample of rows is predicted (a) as one batch, (b) one row at a time,
# (c) in reverse order and (d) as two halves; all must agree with (a).
# Which rows are used does not matter here, so any data frame holding the
# required input columns will do.
.validate_batch_independence <- function(predict_fn, required_inputs, pools, max_rows = 40L) {
  pool <- NULL
  for (cand in pools) {
    if (is.data.frame(cand) && nrow(cand) > 1L && all(required_inputs %in% names(cand))) { pool <- cand; break }
  }
  if (is.null(pool)) {
    return(list(ok = FALSE, reason = "no data frame containing all the required input columns was available"))
  }
  pool <- pool[stats::complete.cases(pool[, required_inputs, drop = FALSE]), required_inputs, drop = FALSE]
  if (nrow(pool) < 2L) return(list(ok = FALSE, reason = "fewer than 2 complete rows were available"))
  n <- min(nrow(pool), as.integer(max_rows))
  rows <- pool[unique(round(seq(1, nrow(pool), length.out = n))), , drop = FALSE]
  rownames(rows) <- NULL
  n <- nrow(rows)
  
  base <- tryCatch(predict_fn(rows), error = function(e) e)
  if (inherits(base, "error")) {
    return(list(ok = FALSE, reason = sprintf("evaluating the deployed function failed: %s", conditionMessage(base))))
  }
  one_by_one <- tryCatch(vapply(seq_len(n), function(i) as.numeric(predict_fn(rows[i, , drop = FALSE])), numeric(1)),
                         error = function(e) e)
  if (inherits(one_by_one, "error")) {
    return(list(ok = FALSE, reason = sprintf("evaluating one row at a time failed: %s", conditionMessage(one_by_one))))
  }
  rev_pred <- rev(as.numeric(predict_fn(rows[rev(seq_len(n)), , drop = FALSE])))
  h <- n %/% 2L
  halves <- c(as.numeric(predict_fn(rows[seq_len(h), , drop = FALSE])),
              as.numeric(predict_fn(rows[(h + 1L):n, , drop = FALSE])))
  scale_ref <- max(1, max(abs(base), na.rm = TRUE))
  dev <- max(abs(one_by_one - base), abs(rev_pred - base), abs(halves - base), na.rm = TRUE) / scale_ref
  list(ok = TRUE, max_rel_dev = dev, n = n, passed = is.finite(dev) && dev <= 1e-10)
}

# ---- glmmTMB: diagnostics for the expected-value (E[y]) map ----------------
# Reported by print(); except for the ordbeta log-likelihood rebuild (which
# stops the deployment on a mismatch) none of this changes the deployed function.
#   * simulation (all whitelisted families, models without random effects):
#     E[y] from the map vs the mean of simulate(model). With random effects
#     simulate() draws NEW random effects from their estimated distribution
#     (see its documentation; re.form is not implemented), so it is not
#     comparable with a population-level mean and the check is skipped. For
#     ordbeta the pre-fix simulate() draws ones with probability (1 - P0) * P1
#     instead of P1, biasing its mean down by P0 * P1 * (1 - mu); the correction
#     is applied only when the installed sampler is detected to behave that way.
#   * ordbeta only: which glmmTMB behaviour is installed (predict(type =
#     "response") equals mu before the fix for glmmTMB issue 1359, E after it;
#     report only, never used as a reference); notes on cutpoints the data
#     cannot identify; and a rebuild of logLik(model) from the closed-form
#     ordbeta density using the extracted cutpoints and phi.
.mean_checks <- function(spec, mean_full, inv_link, nsim = 2000L) {
  eta <- spec$fitted
  out <- list()
  if (!is.numeric(eta)) {
    out$note <- "the model's link-scale predictions were unavailable"
    return(out)
  }
  ordb <- !is.null(spec$mean_info)
  mu <- inv_link(eta)
  if (ordb) {
    psi <- spec$mean_info$psi
    p0 <- 1 - stats::plogis(eta - psi[1])
    p1 <- stats::plogis(eta - psi[2])
    out$p1_max <- max(p1)
    out$p0_max <- max(p0)
    y <- tryCatch(as.numeric(spec$model$frame[[1]]), error = function(e) NULL)
    out$n_zeros <- if (is.null(y)) NA_integer_ else sum(y == 0, na.rm = TRUE)
    out$n_ones  <- if (is.null(y)) NA_integer_ else sum(y == 1, na.rm = TRUE)
    
    resp <- tryCatch(as.numeric(.mute_fr_partial_match(stats::predict(spec$model, re.form = ~0, type = "response"))),
                     error = function(e) NULL)
    if (is.null(resp) || length(resp) != length(eta)) {
      out$version <- "could not be determined (predict(type = \"response\") failed)"
    } else {
      d_mu <- max(abs(resp - mu)); d_e <- max(abs(resp - mean_full(eta)))
      out$version <- if (d_mu <= 1e-6 && d_e <= 1e-6) {
        "indistinguishable here (mu and E differ by less than 1e-6 on these rows)"
      } else if (d_mu <= 1e-6) {
        "predict(type = \"response\") returns mu: the pre-fix glmmTMB behaviour"
      } else if (d_e <= 1e-6) {
        "predict(type = \"response\") returns the full mean E: the post-fix glmmTMB behaviour"
      } else {
        sprintf("predict(type = \"response\") matches neither mu nor E (max|dev| %.3g and %.3g)", d_mu, d_e)
      }
    }
    
    # log-likelihood rebuild from the closed-form ordbeta density
    out$ll <- if (isTRUE(spec$has_re)) {
      list(ok = FALSE, reason = "the model has random effects (logLik() is then a Laplace-approximated marginal likelihood)")
    } else {
      tryCatch({
        dat <- spec$model[["obj"]][["env"]][["data"]]
        yo <- dat[["yobs"]]; w <- dat[["weights"]]
        if (is.null(yo) || is.null(w)) {
          stop("model$obj$env$data has no 'yobs' and/or 'weights' (glmmTMB internals may have changed)")
        }
        phi <- as.numeric(.mute_fr_partial_match(stats::predict(spec$model, type = "disp")))
        el <- as.numeric(.mute_fr_partial_match(stats::predict(spec$model, type = "link")))
        if (length(unique(c(length(yo), length(w), length(phi), length(el)))) != 1L) {
          stop("yobs, weights and the predictions have different lengths")
        }
        mu_l <- inv_link(el)
        ll <- ifelse(yo == 0, stats::plogis(psi[1] - el, log.p = TRUE),
                     ifelse(yo == 1, stats::plogis(el - psi[2], log.p = TRUE),
                            log(stats::plogis(el - psi[1]) - stats::plogis(el - psi[2])) +
                              stats::dbeta(yo, mu_l * phi, (1 - mu_l) * phi, log = TRUE)))
        ll_re <- sum(w * ll)
        ll_mod <- as.numeric(stats::logLik(spec$model))
        rel <- abs(ll_re - ll_mod) / max(abs(ll_mod), 1)
        list(ok = TRUE, rebuilt = ll_re, model = ll_mod, rel_diff = rel,
             match = is.finite(rel) && rel <= 1e-6)
      }, error = function(e) list(ok = FALSE, reason = conditionMessage(e)))
    }
  }
  
  if (isTRUE(spec$has_re)) {
    out$sim <- list(ok = FALSE, reason = "the model has random effects (simulate() draws new random effects, so it is not comparable with a population-level mean)")
    return(out)
  }
  # keep the user's random-number stream untouched
  seed_old <- if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    get(".Random.seed", envir = globalenv(), inherits = FALSE)
  } else NULL
  out$sim <- tryCatch({
    set.seed(20260101L)
    sims_raw <- stats::simulate(spec$model, nsim = nsim)
    sims <- if (spec$family_name %in% c("binomial", "betabinomial")) {
      # each simulation is a two-column (successes, failures) matrix; the response is the proportion
      sz <- spec$model[["obj"]][["env"]][["data"]][["size"]]
      if (is.null(sz)) stop("binomial family: could not read the binomial sizes from model$obj$env$data$size")
      vapply(seq_len(nsim), function(i) as.numeric(sims_raw[[i]][, 1]) / sz, numeric(length(sz)))
    } else {
      as.matrix(sims_raw)
    }
    if (nrow(sims) != length(eta)) stop("simulate() returned a different number of rows from the model")
    ey <- rowMeans(sims)
    se <- apply(sims, 1, stats::sd) / sqrt(ncol(sims))
    corr <- rep(0, length(eta))
    sampler <- NA_character_
    if (ordb) {
      rows1 <- p1 > 0.01
      if (sum(rows1) >= 5) {
        obs <- mean(rowMeans(sims[rows1, , drop = FALSE] == 1))
        lik <- mean(p1[rows1]); bug <- mean((1 - p0[rows1]) * p1[rows1])
        if (abs(obs - bug) < abs(obs - lik)) {
          sampler <- "biased (draws ones with probability (1 - P0) * P1): correction applied"
          corr <- p0 * p1 * (1 - mu)
        } else {
          sampler <- "consistent with the likelihood (no correction applied)"
        }
      } else {
        sampler <- "not detectable (P1 is negligible on these rows); no correction applied"
      }
    }
    ok <- is.finite(se) & se > 0 & is.finite(ey)
    d <- (mean_full(eta) - (ey + corr))[ok]
    z <- d / se[ok]
    list(ok = TRUE, n = sum(ok), nsim = ncol(sims), frac_within3 = mean(abs(z) <= 3),
         mean_z = mean(z), max_abs_z = max(abs(z)), mean_diff = mean(d), max_abs_diff = max(abs(d)),
         max_p0p1 = if (ordb) max(p0 * p1) else NA_real_, sampler = sampler)
  }, error = function(e) list(ok = FALSE, reason = conditionMessage(e)),
  finally = {
    if (!is.null(seed_old)) assign(".Random.seed", seed_old, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  })
  out
}

# ---- Orchestrator ---------------------------------------------------------
.deploy_from_spec <- function(spec, ..., coef_simplify, tolerance, tolerance_type,
                              max_denominator, coef_tolerance, validation_data, verbose,
                              centred_vars = NULL, stdised_vars = NULL, scaling_data = NULL,
                              scaling_values = NULL, fit_data = NULL) {
  constants <- list(...)
  tolerance_type <- match.arg(tolerance_type, c("relative", "absolute"))
  
  cf <- spec$coefficients
  if (!"(Intercept)" %in% names(cf)) {
    stop("No intercept term found among model coefficients; models fitted without an intercept are not currently supported.")
  }
  
  all_raw_vars <- all.vars(stats::formula(spec$terms))
  
  # ---- Factor levels and contrast coding (captured explicitly) ----
  fi <- .factor_var_info(spec)
  spec$xlevels <- fi$xlevels
  spec$contrasts <- fi$contrasts
  
  # ---- Optional un-centring / un-standardising ----
  scaling <- .resolve_scaling(centred_vars, stdised_vars,
                              scaling_data, scaling_values, spec$data, all_raw_vars)
  scaling_raw_names <- unname(vapply(scaling, function(s) s$raw_name, character(1)))
  
  # Constants may be given for a model variable (on the model's own, scaled
  # scale — as before) or for the raw variable behind it (on the raw scale,
  # which is what the deployed function takes as input). Raw-scale constants
  # are translated to the model scale here, so absorption into the equation
  # always happens on the scale the coefficients were estimated on.
  constants_user <- constants
  unknown_constants <- setdiff(names(constants_user), c(all_raw_vars, scaling_raw_names))
  if (length(unknown_constants) > 0) {
    stop(sprintf("Variable(s) not found among model fixed-effect terms: %s", paste(unknown_constants, collapse = ", ")))
  }
  constants_model <- list()
  for (nm in names(constants_user)) {
    val <- constants_user[[nm]]
    owner <- names(scaling)[scaling_raw_names == nm]
    if (length(owner) == 1) {
      if (owner %in% names(constants_user)) {
        stop(sprintf("Constants were supplied for both '%s' and its raw variable '%s'; supply only one.", owner, nm))
      }
      s <- scaling[[owner]]
      constants_model[[owner]] <- (val - s$center) / s$scale
    } else {
      constants_model[[nm]] <- val
    }
  }
  # A constant for a FACTOR variable is either one of its levels, or a number
  # that is not a level name, which is read as a contrast code (see
  # .code_weights()). The latter are evaluated by .eval_eta_codes().
  numeric_codes <- list()
  for (nm in names(constants_model)) {
    if (!is.null(spec$xlevels[[nm]])) {
      val <- constants_model[[nm]]
      if (!(length(val) == 1L && as.character(val) %in% spec$xlevels[[nm]])) {
        if (!(is.numeric(val) && length(val) == 1L)) {
          stop(sprintf("Constant for factor '%s' must be one of its levels (%s) or a single number (a contrast code).",
                       nm, paste(spec$xlevels[[nm]], collapse = ", ")), call. = FALSE)
        }
        numeric_codes[[nm]] <- val
      }
    }
  }
  constants_levels <- constants_model[setdiff(names(constants_model), names(numeric_codes))]
  eta_with_constants <- function(d) {
    for (v in names(constants_levels)) {
      d[[v]] <- if (!is.null(spec$xlevels[[v]])) as.character(constants_levels[[v]]) else constants_levels[[v]]
    }
    .eval_eta_codes(spec, d, numeric_codes)
  }
  free_model_vars <- setdiff(all_raw_vars, names(constants_model))
  required_inputs <- unname(vapply(free_model_vars, function(v) {
    if (v %in% names(scaling)) scaling[[v]]$raw_name else v
  }, character(1)))
  
  # ---- Unconditional self-check against the model's own fitted values ----
  # (uses the ORIGINAL terms and the model's own stored fit frame, so it must
  # run before any data-dependent term is replaced below)
  fitted_check <- .validate_against_fitted(spec)
  
  # ---- Data-dependent terms, e.g. I(log10(x) - log10(mean(x))) ----
  # Fixed at the value they took when the model was fitted; the coefficient
  # names are updated to match, so everything below uses the frozen spec.
  fz <- .freeze_data_dependent(spec, fit_data, scaling)
  spec <- fz$spec
  cf <- spec$coefficients
  frozen_info <- fz$info
  
  # ---- End-to-end check of the deployed path (raw inputs -> eta) ----
  path_check <- .validate_deployment_path(spec, scaling)
  
  # ---- Robust prediction function (authoritative) ----
  # Takes RAW variables for any centred/standardised model variable, converts
  # them to the model's scale internally, then evaluates via model.matrix().
  force(spec); force(constants_model); force(scaling); force(required_inputs); force(numeric_codes); force(constants_levels)
  inv_link <- .get_inverse_link(spec$link)
  
  # ---- Mean map: linear predictor -> E[y] ----
  # linkinv(eta) for every supported family except ordbeta, where
  # E = P1 + (P(y > 0) - P1) * mu (see .extract_spec_glmmTMB). The P1 terms are
  # dropped from the DEPLOYED function and equation only if that changes the
  # model-implied E, over the fitting data, by no more than tolerance / 100
  # (so that almost all of the tolerance is left for the coefficient simplification).
  mean_full <- inv_link
  mean_fn <- inv_link
  ord_info <- NULL
  ord_psi_fun <- NULL
  ord_psi_idx <- NULL
  if (!is.null(spec$mean_info)) {
    psi <- spec$mean_info$psi
    # builds the E map for any cutpoint vector (used with approximated cutpoints during simplification)
    ord_mean <- function(psi_v, drop) {
      if (drop) {
        function(eta) stats::plogis(eta - psi_v[1]) * inv_link(eta)
      } else {
        function(eta) {
          p1 <- stats::plogis(eta - psi_v[2])
          p1 + (stats::plogis(eta - psi_v[1]) - p1) * inv_link(eta)
        }
      }
    }
    mean_full <- ord_mean(psi, FALSE)
    mean_nop1 <- ord_mean(psi, TRUE)
    drop_p1 <- FALSE
    p1_max <- NA_real_
    dev_drop <- NA_real_
    if (is.numeric(spec$fitted)) {
      e_ref <- mean_full(spec$fitted)
      d_abs <- abs(e_ref - mean_nop1(spec$fitted))
      dev_drop <- if (tolerance_type == "relative") max(d_abs / pmax(abs(e_ref), 1e-8)) else max(d_abs)
      p1_max <- max(stats::plogis(spec$fitted - psi[2]))
      drop_p1 <- is.finite(dev_drop) && dev_drop <= tolerance / 100
    }
    mean_fn <- if (drop_p1) mean_nop1 else mean_full
    ord_info <- list(psi = psi, psi_status = spec$mean_info$psi_status, drop_p1 = drop_p1, p1_max = p1_max, dev_drop = dev_drop,
                     tolerance = tolerance / 100, tolerance_type = tolerance_type)
    ord_psi_fun <- function(psi_v) ord_mean(psi_v, drop_p1)
    ord_psi_idx <- if (drop_p1) 1L else 1:2
  }
  mean_checks <- if (!is.null(spec$family_name)) .mean_checks(spec, mean_full, inv_link) else NULL
  if (isTRUE(mean_checks$ll$ok) && !isTRUE(mean_checks$ll$match)) {
    stop(sprintf(paste0("ordbeta log-likelihood rebuild failed: the likelihood rebuilt from the extracted cutpoints and phi (%.10g) ",
                        "differs from logLik(model) (%.10g) by a relative %.3g (limit 1e-6). The extracted cutpoints/density are not those the model used, so the ",
                        "deployed E would not be reliable."), mean_checks$ll$rebuilt, mean_checks$ll$model, mean_checks$ll$rel_diff), call. = FALSE)
  }
  
  predict_fn <- function(newdata) {
    stopifnot(is.data.frame(newdata))
    missing_vars <- setdiff(required_inputs, names(newdata))
    if (length(missing_vars) > 0) {
      stop(sprintf("newdata is missing required column(s): %s", paste(missing_vars, collapse = ", ")))
    }
    full_data <- .apply_scaling(newdata, scaling)
    data.frame(estimate = mean_fn(eta_with_constants(full_data)), row.names = rownames(newdata))
  }
  
  # ---- Batch-independence check of the returned function ----
  batch_check <- .validate_batch_independence(
    function(d) predict_fn(d)[["estimate"]], required_inputs,
    pools = list(spec$data, fit_data, scaling_data, validation_data))
  if (isTRUE(batch_check$ok) && !isTRUE(batch_check$passed)) {
    stop(sprintf(paste0("The deployed function's predictions depend on which other rows are passed with them ",
                        "(max relative difference %.3g between a batch and the same rows one at a time / reordered / split). ",
                        "A formula term probably recomputes a data summary from the input data; the deployment is not reliable."),
                 batch_check$max_rel_dev), call. = FALSE)
  }
  
  # ---- Reduced-term representation (for printing / simplification) ----
  reduced_ok <- TRUE
  reduced_terms <- list()
  beta0 <- unname(cf[["(Intercept)"]])
  tryCatch({
    column_map <- .build_column_map(spec$terms, names(cf), spec$data, spec$contrasts, spec$xlevels)
    red <- .reduce_columns(cf, column_map, constants_model, spec$data)
    beta0 <- red$beta0
    reduced_terms <- red$terms
    # Constant shifts/scalings inside transformed pieces, e.g.
    # I(log10(x) - c), are folded into the intercept / lower-order terms.
    ae <- .expand_affine_pieces(beta0, reduced_terms)
    beta0 <- ae$beta0
    reduced_terms <- ae$terms
    # Constants are absorbed first (on the model scale); the remaining free
    # centred/standardised variables are then re-expressed in raw units.
    if (length(scaling) > 0) {
      un <- .unscale_reduced(beta0, reduced_terms, scaling)
      beta0 <- un$beta0
      reduced_terms <- un$terms
    }
  }, error = function(e) {
    reduced_ok <<- FALSE
    warning(sprintf(
      "Could not build a merged/reduced printable equation (%s). Predictions from the returned function are unaffected (they use stats::model.matrix() directly), but the printed equation and coefficient simplification are unavailable.",
      conditionMessage(e)))
  })
  
  simp <- NULL
  if (reduced_ok) {
    if (!isTRUE(spec$data_is_raw) && is.null(validation_data)) {
      warning("Skipping the internal reduced-equation-vs-model.matrix cross-check: raw training data with the ",
              "original (untransformed) columns is unavailable for this model (see extraction warning above). ",
              "The returned function's predictions still use the robust model.matrix()-based path; treat the ",
              "printed equation with a little extra caution until it can be checked, e.g. by supplying ",
              "'validation_data' with raw columns.")
    } else {
      cc_data <- if (!is.null(validation_data)) validation_data else spec$data
      cc_data <- .ensure_raw_columns(cc_data, scaling)
      cc_data <- .complete_cases_for(cc_data, c(all_raw_vars, scaling_raw_names))
      # The reduced/printable equation (beta0, reduced_terms) already has
      # any requested constants folded in, and (if scaling was requested) is
      # written in RAW units. For a fair comparison, the "robust" side must
      # evaluate the SAME scenario: model-scale columns derived from the raw
      # ones, with the same constants substituted — otherwise this check
      # compares two different models and will spuriously "disagree". With
      # scaling, this also verifies the algebraic un-scaling end to end.
      cc_data_model <- .apply_scaling(cc_data, scaling)
      check_ok <- tryCatch({
        check_mu_robust  <- mean_fn(eta_with_constants(cc_data_model))
        check_mu_reduced <- .eval_reduced_mu(beta0, reduced_terms, cc_data, spec$link, mean_fn)
        if (!is.null(ord_info)) {
          # printed equation vs the model-implied E (full map, no P1 drop)
          ord_info$eq_dev <- max(abs(mean_full(eta_with_constants(cc_data_model)) - check_mu_reduced))
          ord_info$eq_n <- length(check_mu_reduced)
        }
        max(abs(check_mu_robust - check_mu_reduced)) <= 1e-6
      }, error = function(e) NA)
      if (!isTRUE(check_ok)) {
        warning("Could not confirm that the reduced/printable equation numerically matches the ",
                "stats::model.matrix()-based predictions on (complete cases of) the training data (either the ",
                "check failed to run, or the two disagreed by more than 1e-6). The returned function's ",
                "predictions always use the model.matrix()-based path and should still be correct, but treat ",
                "the printed equation and any coefficient simplification with caution until you've verified ",
                "deployed(newdata) against predict() from the original model.")
      }
    }
    
    if (coef_simplify) {
      if (!isTRUE(spec$data_is_raw) && is.null(validation_data)) {
        stop("coef_simplify = TRUE requires raw training data with the original (untransformed) columns, ",
             "which could not be recovered automatically for this model (see warning above). Supply it via ",
             "the 'validation_data' argument.")
      }
      val_data <- if (!is.null(validation_data)) validation_data else spec$data
      val_data <- .ensure_raw_columns(val_data, scaling)
      required_vars <- unique(c(required_inputs,
                                unlist(lapply(reduced_terms, function(t) vapply(t$pieces, `[[`, character(1), "raw_var")))))
      missing_cols <- setdiff(required_vars, names(val_data))
      if (length(missing_cols) > 0) {
        stop(sprintf("Validation data is missing required column(s): %s", paste(missing_cols, collapse = ", ")))
      }
      val_data <- .complete_cases_for(val_data, required_vars)
      full_val <- .apply_scaling(val_data, scaling)
      original_mu <- mean_full(eta_with_constants(full_val))
      simp <- .simplify_reduced(beta0, reduced_terms, val_data, spec$link, original_mu,
                                tolerance, tolerance_type, max_denominator, coef_tolerance, mean_fn,
                                psi = if (!is.null(ord_info)) ord_info$psi else NULL,
                                psi_fun = ord_psi_fun, psi_idx = ord_psi_idx)
    }
  } else if (coef_simplify) {
    stop("coef_simplify = TRUE requires the reduced/printable equation, which could not be built for this model (see warning above).")
  }
  
  f <- predict_fn
  attr(f, "link") <- spec$link
  attr(f, "constants") <- constants_user
  attr(f, "constants_model") <- constants_model
  attr(f, "free_vars") <- required_inputs
  attr(f, "scaling") <- scaling
  attr(f, "fitted_validation") <- fitted_check
  attr(f, "frozen") <- frozen_info
  attr(f, "path_check") <- path_check
  attr(f, "factor_codes") <- lapply(names(numeric_codes), function(nm) list(var = nm, code = numeric_codes[[nm]], weights = .code_weights(spec, nm, numeric_codes[[nm]])))
  attr(f, "batch_check") <- batch_check
  attr(f, "mean_info") <- ord_info
  attr(f, "mean_checks") <- mean_checks
  if (reduced_ok) {
    disp_beta0 <- if (!is.null(simp)) simp$beta0$value else beta0
    disp_terms <- if (!is.null(simp)) simp$terms else reduced_terms
    beta0_num <- if (!is.null(simp)) simp$beta0$num else NULL
    beta0_den <- if (!is.null(simp)) simp$beta0$den else NULL
    ord_eq <- ord_info
    if (!is.null(ord_eq) && !is.null(simp) && !is.null(simp$psi)) {
      ord_eq$psi_num <- vapply(simp$psi, `[[`, numeric(1), "num")
      ord_eq$psi_den <- vapply(simp$psi, `[[`, numeric(1), "den")
      ord_eq$psi <- vapply(simp$psi, `[[`, numeric(1), "value")
    }
    attr(f, "equation") <- .format_equation(disp_beta0, disp_terms, spec$link,
                                            beta0_num = beta0_num, beta0_den = beta0_den,
                                            ordbeta = ord_eq)
    attr(f, "coefficients") <- list(intercept = disp_beta0, terms = disp_terms,
                                    cutpoints = if (!is.null(ord_eq)) ord_eq$psi else NULL)
    if (!is.null(simp)) {
      attr(f, "simplification") <- list(
        deviation = simp$deviation, denom_bound = simp$denom_bound,
        tolerance = tolerance, tolerance_type = tolerance_type,
        max_coef_rel_err = simp$max_coef_rel_err, coef_tolerance = coef_tolerance,
        raw_beta0 = beta0, raw_terms = reduced_terms
      )
    }
  } else {
    attr(f, "equation") <- sprintf("%s = g^-1(eta)  [link = %s; printable equation unavailable, see warning]",
                                   if (is.null(ord_info)) "mu" else "E[y]", spec$link)
  }
  class(f) <- c("deployed_mean_model", class(f))
  
  if (verbose) print(f)
  f
}

# ---- S3 methods -----------------------------------------------------------
print.deployed_mean_model <- function(x, ...) {
  cat("<deployed_mean_model>\n")
  cat(attr(x, "equation"), "\n")
  cat("link:", attr(x, "link"), "\n")
  if (identical(attr(x, "link"), "logit")) {
    cat("  (logit written as 1 / (1 + exp(L)): the coefficients shown are those of L = -(linear predictor), i.e. sign-reversed)\n")
  }
  cat("required input columns:", paste(attr(x, "free_vars"), collapse = ", "), "\n")
  
  sc <- attr(x, "scaling")
  cm <- attr(x, "constants_model")
  co <- attr(x, "constants")
  if (length(co) > 0) {
    cat("\nConstants absorbed:\n")
    for (nm in names(co)) {
      owner <- if (length(sc) > 0) {
        names(sc)[vapply(sc, function(s) identical(s$raw_name, nm), logical(1))]
      } else character(0)
      note <- if (length(owner) == 1) {
        sprintf("   (raw scale; i.e. model variable %s = %s)", owner, format(signif(cm[[owner]], 6)))
      } else ""
      cat(sprintf("  %s = %s%s\n", nm, co[[nm]], note))
    }
    fcs <- attr(x, "factor_codes")
    for (fc in fcs) {
      wts <- fc$weights[abs(fc$weights) > 1e-12]
      cat(sprintf(paste0("  note: factor '%s' fixed at contrast code %s (not a level name): all of its contrast columns ",
                         "are set to %s, i.e. level weights {%s}. The mean is evaluated at that average linear predictor; with a non-linear link or mean map this is not the average of the level-specific means.\n"),
                  fc$var, format(fc$code), format(fc$code),
                  paste(sprintf("%s: %s", names(wts), format(signif(wts, 4))), collapse = ", ")))
    }
  }
  
  if (length(sc) > 0) {
    cat("\nCentred / standardised variables un-scaled (the deployed function takes the RAW variable):\n")
    for (v in names(sc)) {
      s <- sc[[v]]
      fixed_note <- if (v %in% names(cm)) "  [fixed as a constant; absorbed into the equation]" else ""
      cat(sprintf("  %s  [%s]:  %s = %s%s\n", v, s$kind, v, .scaling_formula_string(s), fixed_note))
      cat(sprintf("      shift (centre) = %s, scale factor = %s\n",
                  format(signif(s$center, 6)), format(signif(s$scale, 6))))
      cat(sprintf("      source: %s\n", s$source))
      if (is.finite(s$raw_mean)) {
        cat(sprintf("      fit check: max|residual| = %.3g; raw column mean = %s, SD = %s\n",
                    s$max_resid, format(signif(s$raw_mean, 6)), format(signif(s$raw_sd, 6))))
      }
    }
  }
  
  fz <- attr(x, "frozen")
  if (!is.null(fz)) {
    cat("\nData-dependent terms fixed at their fitting-data values (NOT recomputed from new data):\n")
    for (it in fz$items) cat(sprintf("  %s = %s\n", it$call, format(signif(it$value, 8))))
    cat(sprintf("  evaluated over %s\n", fz$source))
    if (isTRUE(fz$verified)) {
      cat(sprintf("  verified against the model's own linear predictor: max|dev| = %.3g\n", fz$max_abs_dev))
    } else {
      cat("  ** NOT verified against the model's own linear predictor (see warning) **\n")
    }
  }
  
  fc <- attr(x, "fitted_validation")
  if (!is.null(fc)) {
    if (isTRUE(fc$ok)) {
      cat(sprintf("\nValidated against the model's own linear predictor (eta scale, random effects excluded, n=%d):\n",
                  fc$n))
      cat(sprintf("  max|dev| = %.4g, max relative dev = %.4g, RMSE = %.4g\n",
                  fc$max_abs_dev, fc$rel_dev, fc$rmse))
      if (isTRUE(fc$point_estimate_model)) {
        if (fc$rel_dev > 0.001) {
          cat("  ** relative deviation exceeds 0.1% — this is a point-estimate model with no averaging\n")
          cat("     involved, so this should match to floating-point precision; inspect the extraction **\n")
        }
      } else {
        cat("  Compared on the eta (linear predictor) scale specifically to avoid the Jensen's-inequality\n")
        cat("  gap that would arise from comparing on the mu scale (since eta = X %*% beta is linear in\n")
        cat("  beta, E[eta] over posterior draws equals X %*% E[beta] exactly). A small residual here\n")
        cat("  reflects only Monte Carlo sampling noise from a finite number of posterior draws, not a\n")
        cat("  structural approximation — so this check is NOT masked by that effect.\n")
        if (fc$rel_dev > 0.01) {
          cat("  ** relative deviation exceeds 1% — larger than typical MCMC noise; inspect the extraction **\n")
        }
      }
    } else {
      cat(sprintf("\nFitted-value self-check NOT performed: %s\n", fc$reason))
    }
  }
  
  pc <- attr(x, "path_check")
  if (!is.null(pc)) {
    if (isTRUE(pc$ok)) {
      cat(sprintf("\nEnd-to-end check (raw inputs -> linear predictor, vs the model's own; n=%d): max|dev| = %.4g, RMSE = %.4g\n",
                  pc$n, pc$max_abs_dev, pc$rmse))
      if (pc$max_abs_dev > 1e-6) {
        cat("  ** deviation exceeds 1e-6 on the eta scale: the deployed path does not reproduce the model\n")
        cat("     (check un-scaling and any data-dependent terms) **\n")
      }
    } else {
      cat(sprintf("\nEnd-to-end check NOT performed: %s\n", pc$reason))
    }
  }
  
  bc <- attr(x, "batch_check")
  if (!is.null(bc)) {
    if (isTRUE(bc$ok)) {
      cat(sprintf("\nBatch-independence check (%d rows: whole batch vs one at a time, reversed, split): max relative difference = %.3g\n",
                  bc$n, bc$max_rel_dev))
    } else {
      cat(sprintf("\nBatch-independence check NOT performed: %s\n", bc$reason))
    }
  }
  
  oi <- attr(x, "mean_info")
  ck <- attr(x, "mean_checks")
  if (!is.null(oi)) {
    cat(sprintf("\nordbeta cutpoints (logit scale, from the full TMB parameter list): psi1 = %s (%s), psi2 = %s (%s)\n",
                format(oi$psi[1], digits = 10), oi$psi_status[1], format(oi$psi[2], digits = 10), oi$psi_status[2]))
    if (!is.na(oi$p1_max)) {
      if (isTRUE(oi$drop_p1)) {
        cat(sprintf("P1 terms dropped: max P1 over the fitting data = %.3g; the drop changes E by at most %.3g (%s; limit tolerance/100 = %.3g).\n",
                    oi$p1_max, oi$dev_drop, oi$tolerance_type, oi$tolerance))
      } else {
        cat(sprintf("P1 terms kept: max P1 over the fitting data = %.3g (dropping them would change E by up to %.3g, above the limit tolerance/100 = %.3g).\n",
                    oi$p1_max, oi$dev_drop, oi$tolerance))
      }
    }
    if (!is.null(oi$eq_dev)) {
      cat(sprintf("Printed equation vs model-implied E (full map, factors fixed as requested; n=%d): max|dev| = %.4g\n", oi$eq_n, oi$eq_dev))
    }
  }
  if (!is.null(ck)) {
    if (!is.null(ck$note)) cat(sprintf("E[y] checks not performed: %s\n", ck$note))
    if (!is.null(ck$version)) cat(sprintf("Installed glmmTMB: %s (report only; never used as a reference).\n", ck$version))
    if (!is.null(ck$ll)) {
      if (isTRUE(ck$ll$ok)) {
        cat(sprintf("Log-likelihood rebuild from the closed-form ordbeta density: %.10g vs logLik(model) %.10g (relative difference %.2g; limit 1e-6)  [%s]\n",
                    ck$ll$rebuilt, ck$ll$model, ck$ll$rel_diff, if (isTRUE(ck$ll$match)) "match" else "MISMATCH"))
      } else {
        cat(sprintf("Log-likelihood rebuild NOT performed: %s\n", ck$ll$reason))
      }
    }
    sm <- ck$sim
    if (!is.null(sm)) {
      if (isTRUE(sm$ok)) {
        pass <- sm$frac_within3 >= 0.99 && abs(sm$mean_z) <= 3 / sqrt(sm$n)
        cat(sprintf("Simulation check of the E[y] map (%d simulations, n=%d rows): %.1f%% of rows within |z| <= 3, mean z = %.3f, max|z| = %.2f, mean difference = %.3g, max|difference| = %.3g  [%s]\n",
                    sm$nsim, sm$n, 100 * sm$frac_within3, sm$mean_z, sm$max_abs_z, sm$mean_diff, sm$max_abs_diff,
                    if (pass) "consistent" else "INCONSISTENT: inspect"))
        if (!is.na(sm$sampler)) cat(sprintf("  simulate() sampler: %s; max(P0*P1) = %.3g\n", sm$sampler, sm$max_p0p1))
      } else {
        cat(sprintf("Simulation check NOT performed: %s\n", sm$reason))
      }
    }
    if (!is.null(oi)) {
      psi <- oi$psi
      if (!is.null(ck$n_ones) && !is.na(ck$n_ones) && ck$n_ones == 0) {
        if (identical(oi$psi_status[2], "estimated")) {
          cat(sprintf(paste0("Cutpoint note: no exact 1s in the fitting data, so psi2 is not identified: its estimate is just where the optimiser stopped (the likelihood keeps rising as psi2 -> +Inf) and its standard error is meaningless. Harmless for E while P1 stays negligible (max P1 here = %.3g). ",
                             "To pin it, refit with e.g. update(model, start = list(psi = c(%s, 15)), map = list(psi = factor(c(1, NA)))) and check the result is insensitive to the fixed value (try 12, 15, 20).\n"),
                      ck$p1_max, format(psi[1], digits = 7)))
        } else {
          cat(sprintf("Cutpoint note: no exact 1s in the fitting data; psi2 is fixed (%s), as appropriate for an unidentified cutpoint (max P1 here = %.3g).\n", format(psi[2], digits = 7), ck$p1_max))
        }
      }
      if (!is.null(ck$n_zeros) && !is.na(ck$n_zeros) && ck$n_zeros == 0) {
        if (identical(oi$psi_status[1], "estimated")) {
          cat(sprintf("Cutpoint note: no exact 0s in the fitting data, so psi1 is not identified (its estimate is where the optimiser stopped); consider fixing it at a large negative value via map. Max P0 here = %.3g.\n", ck$p0_max))
        } else {
          cat(sprintf("Cutpoint note: no exact 0s in the fitting data; psi1 is fixed (%s) (max P0 here = %.3g).\n", format(psi[1], digits = 7), ck$p0_max))
        }
      }
    }
  }
  
  s <- attr(x, "simplification")
  if (!is.null(s)) {
    cat(sprintf("\nCoefficients simplified as ratios of whole numbers (denominator <= %d)\n", s$denom_bound))
    cat(sprintf("Aggregate prediction deviation vs original (unsimplified) model: %.4g (%s tolerance requested: %.4g)\n",
                s$deviation, s$tolerance_type, s$tolerance))
    cat(sprintf("Worst individual coefficient's relative error from its original value: %.4g (tolerance requested: %.4g)\n",
                s$max_coef_rel_err, s$coef_tolerance))
  }
  invisible(x)
}

coef.deployed_mean_model <- function(object, ...) {
  co <- attr(object, "coefficients")
  if (is.null(co)) return(NULL)
  term_disp <- vapply(co$terms, function(t) {
    piece_strs <- vapply(t$pieces, .format_piece_display, character(1))
    paste(piece_strs, collapse = ":")
  }, character(1))
  stats::setNames(c(co$intercept, vapply(co$terms, `[[`, numeric(1), "coef")),
                  c("(Intercept)", term_disp))
}

deployed_equation  <- function(x) attr(x, "equation")
deployed_deviation <- function(x) {
  s <- attr(x, "simplification")
  if (is.null(s)) NA_real_ else s$deviation
}
deployed_coef_precision <- function(x) {
  s <- attr(x, "simplification")
  if (is.null(s)) NA_real_ else s$max_coef_rel_err
}
deployed_fit_check <- function(x) attr(x, "fitted_validation")
deployed_scaling <- function(x) {
  sc <- attr(x, "scaling")
  if (length(sc) == 0) return(NULL)
  data.frame(
    model_variable = names(sc),
    kind           = vapply(sc, function(s) s$kind, character(1)),
    raw_variable   = vapply(sc, function(s) s$raw_name, character(1)),
    center         = vapply(sc, function(s) s$center, numeric(1)),
    scale          = vapply(sc, function(s) s$scale, numeric(1)),
    source         = vapply(sc, function(s) s$source, character(1)),
    row.names = NULL, stringsAsFactors = FALSE
  )
}

# =============================================================================
# Non-linear mean models: nl_mean_model objects (nl_mean_model.R v6)
#
#   E[y] = lower + (upper - lower) * G(z),  z = z_intercept + z_slope * h(A) + linear terms
#
# deploy_mean_model(<nl_mean_model>, <constants>, ...) returns a function of the raw
# predictor columns, E[y] from predict.nl_mean_model() with the constants applied
# (a factor at 0 -> average_over; a factor at a level, or a numeric linear-term
# variable at a value -> substituted into newdata), and a printed equation with the
# fitted values substituted. nl_mean_model.R must be sourced (this code uses its
# .nl_predictor(), .nl_sigmoid(), .nl_check_average() and predict method).
#
# Arguments that do not apply to this model type (centred_vars, stdised_vars,
# scaling_data, scaling_values, fit_data) stop with an error. Constants may be
# given for the variables of the linear terms only, not for columns used inside
# the predictor A. on_imprecise (coef_simplify = TRUE only): "drop" (default)
# warns about, and leaves at 0, parameters that no whole-number ratio within
# max_denominator reproduces to coef_tolerance; "decimal" prints those parameters
# as decimals in scientific notation instead.
# =============================================================================

.nl_not_applicable <- c("centred_vars", "stdised_vars", "scaling_data", "scaling_values", "fit_data",
                        "point_estimate")

deploy_mean_model.nl_mean_model <- function(model, ...,
                                            coef_simplify = FALSE,
                                            tolerance = 0.001,
                                            tolerance_type = c("relative", "absolute"),
                                            max_denominator = 2000,
                                            coef_tolerance = 0.001,
                                            on_imprecise = c("drop", "decimal"),
                                            validation_data = NULL,
                                            verbose = TRUE) {
  tolerance_type <- match.arg(tolerance_type)
  on_imprecise <- match.arg(on_imprecise)
  constants <- list(...)
  if (length(constants) > 0 && (is.null(names(constants)) || any(names(constants) == ""))) {
    stop("Constants must be named, e.g. Group = 0.", call. = FALSE)
  }
  not_app <- intersect(names(constants), .nl_not_applicable)
  if (length(not_app) > 0) {
    stop(sprintf(paste0("Argument(s) %s do not apply to nl_mean_model objects (there is no centring or scaling of ",
                        "the predictors to undo, and the model's own data are used for checks; use validation_data ",
                        "to check on other data)."), paste(not_app, collapse = ", ")), call. = FALSE)
  }
  f <- .deploy_nl(model, constants, coef_simplify = coef_simplify, tolerance = tolerance,
                  tolerance_type = tolerance_type, max_denominator = max_denominator,
                  coef_tolerance = coef_tolerance, on_imprecise = on_imprecise,
                  validation_data = validation_data)
  attr(f, "model") <- model
  attr(f, "deploy_args") <- list(
    constants = constants,
    coef_simplify = coef_simplify, tolerance = tolerance,
    tolerance_type = tolerance_type, max_denominator = max_denominator,
    coef_tolerance = coef_tolerance, on_imprecise = on_imprecise,
    validation_data = validation_data, verbose = verbose)
  if (verbose) print(f)
  f
}

# Replaces the parameter symbols in an expression by the given values
# (numbers or calls); function names and everything else are left alone.
.nl_subst <- function(e, vals) {
  if (is.name(e)) {
    nm <- as.character(e)
    return(if (nzchar(nm) && nm %in% names(vals)) vals[[nm]] else e)
  }
  if (is.call(e)) {
    for (i in seq_along(e)[-1]) e[[i]] <- .nl_subst(e[[i]], vals)
    return(e)
  }
  e
}

# Rational simplification of the constants of an nl deployment. theta: named
# numeric vector of every simplifiable constant; eval_E(values) gives E[y] on the
# validation rows for a vector of values; original_E is the model's own E on those rows.
# Same rules as .simplify_reduced(): one denominator bound for all constants,
# raised until the aggregate E-scale deviation is within tolerance, no non-zero
# constant becomes 0 and every constant is within coef_tolerance of its own value.
# on_imprecise = "decimal": constants that no ratio within max_denominator can
# reproduce to coef_tolerance are kept as decimals (signif digits chosen from
# coef_tolerance) and excluded from the ratio search.
.nl_simplify <- function(theta, eval_E, original_E, tolerance, tolerance_type, max_denominator,
                         coef_tolerance, on_imprecise) {
  n <- length(theta)
  labs <- names(theta)
  dec_digits <- max(4L, as.integer(ceiling(-log10(coef_tolerance))) + 1L)
  rel_err <- function(a, b) if (b == 0) 0 else abs(a - b) / abs(b)
  at_max <- lapply(unname(theta), .rational_approx, max_denominator)
  unrep <- vapply(seq_len(n), function(i) {
    theta[[i]] != 0 && (at_max[[i]]$num == 0 || rel_err(at_max[[i]]$value, theta[[i]]) > coef_tolerance)
  }, logical(1))
  use_dec <- if (identical(on_imprecise, "decimal")) unrep else rep(FALSE, n)
  dec_val <- signif(unname(theta), dec_digits)
  
  denom_bound <- 1L
  repeat {
    denom_bound <- denom_bound + 1L
    ap <- lapply(unname(theta), .rational_approx, denom_bound)
    val <- vapply(seq_len(n), function(i) if (use_dec[i]) dec_val[[i]] else ap[[i]]$value, numeric(1))
    e_app <- tryCatch(eval_E(val), error = function(e) rep(NA_real_, length(original_E)))
    deviation <- if (length(e_app) != length(original_E) || any(!is.finite(e_app))) {
      Inf
    } else if (tolerance_type == "relative") {
      max(abs((e_app - original_E) / pmax(abs(original_E), 1e-8)))
    } else {
      max(abs(e_app - original_E))
    }
    zeroed <- vapply(seq_len(n), function(i) !use_dec[i] && theta[[i]] != 0 && ap[[i]]$num == 0, logical(1))
    rerr <- vapply(seq_len(n), function(i) {
      rel_err(if (use_dec[i]) dec_val[[i]] else ap[[i]]$value, theta[[i]])
    }, numeric(1))
    imprecise <- rerr > coef_tolerance
    if ((deviation <= tolerance && !any(zeroed) && !any(imprecise)) || denom_bound >= max_denominator) break
  }
  
  if (any(zeroed)) {
    warning(sprintf(paste0("Reached max_denominator = %d while %d originally-nonzero constant(s) still round to exactly 0: %s. ",
                           "No nonzero whole-number ratio within the allowed denominator reproduces them, so they are left at 0 ",
                           "(effectively DROPPED from the deployed equation). Increase max_denominator, or use ",
                           "on_imprecise = \"decimal\" to keep them as decimals."),
                    max_denominator, sum(zeroed), paste(labs[zeroed], collapse = ", ")), call. = FALSE)
  }
  if (any(imprecise & !zeroed)) {
    warning(sprintf(paste0("Reached max_denominator = %d with %d constant(s) still more than %.3g%% relative error from their ",
                           "original value: %s. Increase max_denominator, raise coef_tolerance, or use on_imprecise = \"decimal\"."),
                    max_denominator, sum(imprecise & !zeroed), coef_tolerance * 100,
                    paste(labs[imprecise & !zeroed], collapse = ", ")), call. = FALSE)
  }
  if (!is.finite(deviation) || deviation > tolerance) {
    warning(sprintf("Simplification did not reach the aggregate tolerance %.4g within max_denominator = %d; achieved deviation = %.4g.",
                    tolerance, max_denominator, deviation), call. = FALSE)
  }
  list(value = val,
       num = vapply(ap, function(a) as.numeric(a$num), numeric(1)),
       den = vapply(ap, function(a) as.numeric(a$den), numeric(1)),
       is_ratio = !use_dec, deviation = deviation, denom_bound = denom_bound,
       max_coef_rel_err = max(rerr), zeroed = labs[zeroed], imprecise = labs[imprecise & !zeroed],
       decimal = labs[use_dec], dec_digits = dec_digits)
}

.deploy_nl <- function(model, constants, coef_simplify, tolerance, tolerance_type, max_denominator,
                       coef_tolerance, on_imprecise, validation_data) {
  if (!all(vapply(c(".nl_predictor", ".nl_sigmoid", ".nl_check_average"), exists, logical(1), mode = "function"))) {
    stop("Source nl_mean_model.R (v6) before deploying an nl_mean_model.", call. = FALSE)
  }
  spec <- model$spec
  if (is.null(spec) || !all(c("sigmoid", "h", "asymptotes", "params", "predictor", "lin_info", "vars") %in% names(spec)) ||
      is.null(model$coefficients) || is.null(model$rows) || !is.data.frame(model$data)) {
    stop(paste0("This object does not have the structure of an nl_mean_model.R v6 fit (needs $spec with sigmoid, h, ",
                "asymptotes, params, predictor, lin_info and vars; and $coefficients, $rows, $data). Refit it with the ",
                "current fit_nl_mean()."), call. = FALSE)
  }
  cf <- model$coefficients
  li <- spec$lin_info
  richards <- identical(spec$sigmoid, "richards")
  a_vars <- spec$vars
  lin_vars <- if (is.null(li)) character(0) else all.vars(li$terms)
  
  # ---- constants: only variables of the linear terms ----
  if (length(constants) > 0) {
    in_a <- intersect(names(constants), a_vars)
    if (length(in_a) > 0) {
      stop(sprintf(paste0("Constant(s) given for %s, which the predictor A uses: fixing predictor columns is not supported. ",
                          "Constants can be given for the variables of the linear terms (%s)."),
                   paste(in_a, collapse = ", "), if (length(lin_vars)) paste(lin_vars, collapse = ", ") else "none: the model has none"),
           call. = FALSE)
    }
    unknown <- setdiff(names(constants), lin_vars)
    if (length(unknown) > 0) {
      stop(sprintf("Unknown variable(s) in the constants: %s. Variables of the linear terms: %s.",
                   paste(unknown, collapse = ", "), if (length(lin_vars)) paste(lin_vars, collapse = ", ") else "none"),
           call. = FALSE)
    }
  }
  avg_vars <- character(0); level_consts <- list(); num_consts <- list()
  for (v in names(constants)) {
    val <- constants[[v]]
    if (length(val) != 1L || is.na(val)) stop(sprintf("The constant for '%s' must be a single non-missing value.", v), call. = FALSE)
    lv <- li$xlevels[[v]]
    if (!is.null(lv)) {
      if (as.character(val) %in% lv) {
        level_consts[[v]] <- as.character(val)
      } else if (is.numeric(val) && val == 0) {
        avg_vars <- c(avg_vars, v)
      } else {
        stop(sprintf(paste0("Constant %s for factor '%s' is neither one of its levels (%s) nor 0 (all contrast columns zero: the ",
                            "average over the levels for sum-to-zero contrasts). Other contrast codes are not supported for ",
                            "nl_mean_model objects."), format(val), v, paste(lv, collapse = ", ")), call. = FALSE)
      }
    } else {
      if (!(is.numeric(val) && is.finite(val))) stop(sprintf("The constant for numeric variable '%s' must be a finite number.", v), call. = FALSE)
      num_consts[[v]] <- as.numeric(val)
    }
  }
  if (length(avg_vars) > 0) .nl_check_average(li, avg_vars)   # warns for non-sum-to-zero contrasts
  
  free_lin <- setdiff(lin_vars, names(constants))
  required_inputs <- unique(c(a_vars, free_lin))
  
  # ---- the deployed function: predict.nl_mean_model() with the constants applied ----
  quiet_avg <- function(expr) withCallingHandlers(expr, warning = function(w) {
    if (startsWith(conditionMessage(w), "average_over:")) invokeRestart("muffleWarning")
  })
  make_predict <- function(lvc, nmc, avg) {
    function(newdata) {
      d <- as.data.frame(newdata)
      for (v in names(lvc)) d[[v]] <- factor(rep(lvc[[v]], nrow(d)), levels = li$xlevels[[v]])
      for (v in names(nmc)) d[[v]] <- rep(nmc[[v]], nrow(d))
      as.numeric(quiet_avg(stats::predict(model, newdata = d, average_over = if (length(avg)) avg else NULL,
                                          type = "response")))
    }
  }
  raw_predict <- make_predict(level_consts, num_consts, avg_vars)
  predict_fn <- function(newdata) {
    stopifnot(is.data.frame(newdata))
    missing_vars <- setdiff(required_inputs, names(newdata))
    if (length(missing_vars) > 0) {
      stop(sprintf("newdata is missing required column(s): %s", paste(missing_vars, collapse = ", ")))
    }
    data.frame(estimate = raw_predict(newdata), row.names = rownames(newdata))
  }
  
  # ---- data for the checks ----
  d_all <- model$data[model$rows, , drop = FALSE]
  d_val <- if (!is.null(validation_data)) as.data.frame(validation_data) else d_all
  miss <- setdiff(required_inputs, names(d_val))
  if (length(miss) > 0) stop(sprintf("validation_data is missing required column(s): %s", paste(miss, collapse = ", ")), call. = FALSE)
  d_val <- .complete_cases_for(d_val, required_inputs)
  if (nrow(d_val) < 2L) stop("Fewer than 2 complete rows are available for the checks.", call. = FALSE)
  dev_stats <- function(a, b) list(ok = TRUE, n = length(a), max_abs_dev = max(abs(a - b)),
                                   max_rel_dev = max(abs(a - b) / pmax(abs(b), 1e-8)), rmse = sqrt(mean((a - b)^2)))
  
  # (1) no constants: the same machinery must reproduce the model's own fitted values
  fit_check <- tryCatch(dev_stats(make_predict(list(), list(), character(0))(d_all), as.numeric(model$fitted)),
                        error = function(e) list(ok = FALSE, reason = conditionMessage(e)))
  # (2) end to end: the deployed function on the required inputs only vs predict() on the full data
  d_ref <- d_val
  for (v in names(level_consts)) d_ref[[v]] <- factor(rep(level_consts[[v]], nrow(d_ref)), levels = li$xlevels[[v]])
  for (v in names(num_consts)) d_ref[[v]] <- rep(num_consts[[v]], nrow(d_ref))
  ref <- as.numeric(quiet_avg(stats::predict(model, newdata = d_ref, average_over = if (length(avg_vars)) avg_vars else NULL,
                                             type = "response")))
  path_check <- tryCatch(dev_stats(predict_fn(d_val[, required_inputs, drop = FALSE])[["estimate"]], ref),
                         error = function(e) list(ok = FALSE, reason = conditionMessage(e)))
  # (3) batch independence
  batch_check <- .validate_batch_independence(function(d) predict_fn(d)[["estimate"]], required_inputs,
                                              pools = list(validation_data, d_all, model$data))
  
  # ---- the equation: constants of the linear terms reduced, then everything as one flat vector ----
  lin_terms <- list(); z0 <- cf[["z_intercept"]]
  if (!is.null(li)) {
    lin_coefs <- c("(Intercept)" = unname(cf[["z_intercept"]]),
                   stats::setNames(unname(cf[paste0("c_", li$columns)]), li$columns))
    cmap <- .build_column_map(li$terms, names(lin_coefs), model$data, contrasts = li$contrasts, xlevels = li$xlevels)
    red <- .reduce_columns(lin_coefs, cmap, constants, model$data)
    z0 <- red$beta0; lin_terms <- red$terms
  }
  term_labels <- vapply(lin_terms, function(t) paste(vapply(t$pieces, .format_piece_display, character(1)), collapse = "*"), character(1))
  n_lin <- length(lin_terms)
  theta0 <- c(z_intercept = z0, z_slope = cf[["z_slope"]],
              if (richards) c(nu = cf[["nu"]]),
              stats::setNames(vapply(lin_terms, `[[`, numeric(1), "coef"), if (n_lin) paste0("linear: ", term_labels) else character(0)),
              stats::setNames(unname(cf[spec$params]), spec$params))
  i_nu <- if (richards) 3L else NA_integer_
  i_lin <- if (n_lin) (3L + richards) + seq_len(n_lin) - 1L else integer(0)
  i_par <- (3L + richards + n_lin) + seq_along(spec$params) - 1L
  unpack <- function(th) {
    terms <- lin_terms
    for (j in seq_len(n_lin)) terms[[j]]$coef <- th[[i_lin[j]]]
    list(z0 = th[[1L]], slope = th[[2L]], nu = if (richards) th[[i_nu]] else NULL, terms = terms,
         params = stats::setNames(th[i_par], spec$params))
  }
  eval_E <- function(th, d) {
    P <- unpack(th)
    A <- .nl_predictor(P$params, d, spec)
    z <- .eval_reduced_mu(P$z0, P$terms, d, "identity", identity) + P$slope * (if (spec$h == "log") log(A) else A)
    spec$asymptotes[1] + diff(spec$asymptotes) * .nl_sigmoid(z, spec$sigmoid, P$nu)
  }
  
  S <- NULL
  if (coef_simplify) {
    S <- .nl_simplify(theta0, function(v) eval_E(v, d_val), ref, tolerance, tolerance_type, max_denominator,
                      coef_tolerance, on_imprecise)
    disp_val <- S$value; is_ratio <- S$is_ratio
  } else {
    disp_val <- signif(unname(theta0), 6); is_ratio <- rep(FALSE, length(theta0))
  }
  eq_check <- tryCatch(dev_stats(eval_E(disp_val, d_val), ref), error = function(e) list(ok = FALSE, reason = conditionMessage(e)))
  
  fmt_c <- function(i, sg = 1) {
    v <- sg * disp_val[[i]]
    if (!is.null(S) && is_ratio[i]) {
      .format_coef_display(v, sg * S$num[[i]], S$den[[i]])
    } else if (!is.null(S)) {
      format(signif(v, S$dec_digits), scientific = TRUE, trim = TRUE)
    } else {
      as.character(v)
    }
  }
  num_expr <- function(i) {
    v <- disp_val[[i]]
    if (!is.null(S) && is_ratio[i]) {
      n_ <- S$num[[i]]; d_ <- S$den[[i]]
      if (d_ == 1) { if (n_ < 0) call("(", n_) else n_ } else call("(", call("/", n_, d_))
    } else if (v < 0) call("(", v) else v
  }
  
  sg <- -1   # L = -z: every coefficient of z is displayed with its sign reversed
  l_parts <- c(fmt_c(1L, sg),
               paste0(fmt_c(2L, sg), "*", if (spec$h == "log") "log(A)" else "A"),
               vapply(seq_len(n_lin), function(j) {
                 paste0(fmt_c(i_lin[j], sg), "*", paste(vapply(lin_terms[[j]]$pieces, .format_piece_display, character(1)), collapse = "*"))
               }, character(1)))
  L_txt <- gsub("\\+ -", "- ", paste(l_parts, collapse = " + "))
  fnum <- function(x) format(x, digits = 10, trim = TRUE)
  lo <- spec$asymptotes[1]; wd <- diff(spec$asymptotes)
  nu_txt <- if (richards) fmt_c(i_nu, 1) else NULL
  E_txt <- switch(spec$sigmoid,
                  logistic = if (lo == 0) sprintf("%s / (1 + exp(L))", fnum(wd)) else sprintf("%s + %s / (1 + exp(L))", fnum(lo), fnum(wd)),
                  gompertz = if (lo == 0) sprintf("%s * exp(-exp(L))", fnum(wd)) else sprintf("%s + %s * exp(-exp(L))", fnum(lo), fnum(wd)),
                  richards = {
                    g <- sprintf("(1 + %s * exp(L))^(-1/%s)", nu_txt, nu_txt)
                    if (lo == 0) sprintf("%s * %s", fnum(wd), g) else sprintf("%s + %s * %s", fnum(lo), fnum(wd), g)
                  })
  if (inherits(spec$predictor, "formula")) {
    vals <- stats::setNames(lapply(i_par, num_expr), spec$params)
    A_txt <- paste(trimws(deparse(.nl_subst(spec$predictor[[2]], vals), width.cutoff = 500L)), collapse = " ")
    A_lines <- sprintf("  A = %s", A_txt)
  } else {
    A_lines <- c(sprintf("  A = predictor(p, d), a user function of the parameters p (%s) and the data d:",
                         paste(sprintf("%s = %s", spec$params, vapply(i_par, fmt_c, character(1))), collapse = ", ")),
                 paste0("    ", deparse(spec$predictor)))
  }
  eq_lines <- c(sprintf("E[y] = %s     [%s sigmoid, asymptotes %s and %s]", E_txt, spec$sigmoid, fnum(lo), fnum(lo + wd)),
                sprintf("  L = %s     [L = -z: the coefficients of z are shown with reversed signs]", L_txt),
                A_lines)
  ext <- if (inherits(spec$predictor, "formula")) setdiff(all.vars(spec$predictor), c(spec$params, names(model$data))) else character(0)
  
  f <- predict_fn
  attr(f, "link") <- paste0("nl:", spec$sigmoid)
  attr(f, "constants") <- constants
  attr(f, "free_vars") <- required_inputs
  attr(f, "equation") <- paste(eq_lines, collapse = "\n")
  attr(f, "coefficients") <- stats::setNames(disp_val, names(theta0))
  attr(f, "fitted_validation") <- fit_check
  attr(f, "path_check") <- path_check
  attr(f, "batch_check") <- batch_check
  attr(f, "nl_info") <- list(sigmoid = spec$sigmoid, h = spec$h, asymptotes = spec$asymptotes,
                             average_over = avg_vars, level_constants = level_consts, numeric_constants = num_consts,
                             external_objects = ext, equation_check = eq_check, theta = theta0)
  if (!is.null(S)) {
    attr(f, "simplification") <- list(
      deviation = S$deviation, denom_bound = S$denom_bound, tolerance = tolerance, tolerance_type = tolerance_type,
      max_coef_rel_err = S$max_coef_rel_err, coef_tolerance = coef_tolerance, on_imprecise = on_imprecise,
      zeroed = S$zeroed, imprecise = S$imprecise, decimal = S$decimal, raw = theta0)
  }
  class(f) <- c("deployed_nl_mean_model", "deployed_mean_model", class(f))
  f
}

print.deployed_nl_mean_model <- function(x, ...) {
  nl <- attr(x, "nl_info")
  cat("<deployed_mean_model: non-linear mean model>\n")
  cat(attr(x, "equation"), "\n")
  cat("required input columns:", paste(attr(x, "free_vars"), collapse = ", "), "\n")
  if (length(nl$external_objects) > 0) {
    cat(sprintf(paste0("NOTE: the predictor formula also uses object(s) from its environment (%s); they are not part of the ",
                       "printed equation and the deployed function needs them to exist when it is called.\n"),
                paste(nl$external_objects, collapse = ", ")))
  }
  co <- attr(x, "constants")
  if (length(co) > 0) {
    cat("\nConstants absorbed:\n")
    for (v in names(co)) {
      how <- if (v %in% nl$average_over) {
        "all contrast columns 0 (the average over its levels on the z scale, for sum-to-zero contrasts)"
      } else if (v %in% names(nl$level_constants)) "factor level" else "value substituted"
      cat(sprintf("  %s = %s   [%s]\n", v, format(co[[v]]), how))
    }
    if (length(nl$average_over) > 0) {
      cat("  note: E is evaluated at the averaged z; it is not the average of the level-specific E values.\n")
    }
  }
  fc <- attr(x, "fitted_validation")
  if (!is.null(fc)) {
    if (isTRUE(fc$ok)) {
      cat(sprintf("\nNo constants, same machinery vs the model's own fitted values (n=%d): max|dev| = %.4g, max relative dev = %.4g\n",
                  fc$n, fc$max_abs_dev, fc$max_rel_dev))
    } else cat(sprintf("\nFitted-value check NOT performed: %s\n", fc$reason))
  }
  pc <- attr(x, "path_check")
  if (!is.null(pc)) {
    if (isTRUE(pc$ok)) {
      cat(sprintf("End-to-end check (deployed function on the required inputs vs predict() with the constants, n=%d): max|dev| = %.4g, max relative dev = %.4g\n",
                  pc$n, pc$max_abs_dev, pc$max_rel_dev))
    } else cat(sprintf("End-to-end check NOT performed: %s\n", pc$reason))
  }
  ec <- nl$equation_check
  if (isTRUE(ec$ok)) {
    cat(sprintf("Printed equation (as displayed, constants as shown) vs the model's E: max|dev| = %.4g, max relative dev = %.4g\n",
                ec$max_abs_dev, ec$max_rel_dev))
  } else cat(sprintf("Printed-equation check NOT performed: %s\n", ec$reason))
  bc <- attr(x, "batch_check")
  if (!is.null(bc)) {
    if (isTRUE(bc$ok)) {
      cat(sprintf("Batch-independence check (%d rows: whole batch vs one at a time, reversed, split): max relative difference = %.3g\n",
                  bc$n, bc$max_rel_dev))
    } else cat(sprintf("Batch-independence check NOT performed: %s\n", bc$reason))
  }
  s <- attr(x, "simplification")
  if (!is.null(s)) {
    cat(sprintf("\nConstants simplified as ratios of whole numbers (denominator <= %d)\n", s$denom_bound))
    cat(sprintf("Aggregate E deviation vs the original model: %.4g (%s tolerance requested: %.4g)\n",
                s$deviation, s$tolerance_type, s$tolerance))
    cat(sprintf("Worst individual constant's relative error from its original value: %.4g (tolerance requested: %.4g)\n",
                s$max_coef_rel_err, s$coef_tolerance))
    if (length(s$decimal) > 0) {
      cat(sprintf("Shown as decimals (no ratio within the allowed denominator reaches coef_tolerance): %s\n",
                  paste(s$decimal, collapse = ", ")))
    }
  }
  invisible(x)
}

coef.deployed_nl_mean_model <- function(object, ...) attr(object, "coefficients")

# =============================================================================
# NOTES / VERIFICATION STATUS (v18)
#   * Written without an R runtime. glmgee, glmmTMB (including ordbeta) and
#     brms deployments of earlier versions have been run; the nl_mean_model
#     method is new in v18 and has not: compare deployed(newdata) with
#     predict(model, newdata, average_over = ...) on a few rows first.
#   * brms: the distributional-parameter filter relies on model$formula$pforms,
#     with a warned fallback to coefficient-name prefixes.
#   * Raw-data recovery evaluates the model's call$data in the formula's
#     environment, so it assumes that data object is unchanged since fitting
#     (fit_data / validation_data supply it otherwise).
#   * Factor contrasts are captured explicitly (since v17); multi-variable I()
#     expressions in the linear predictor are not supported.
# =============================================================================