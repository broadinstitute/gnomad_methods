"""
Functions to model a regional mutation rate from de novo mutations.

A regional mutation rate scales a site's expected variant count by how much more or
less often sites like it mutate in its region than on average. As in Gnocchi
(`Chen et al., Nature 2024 <https://doi.org/10.1038/s41586-023-06045-0>`_; code at
https://github.com/atgu/gnomad_nc_constraint), one logistic model per trinucleotide
context separates sites with a de novo mutation (DNM) from a sample of non-mutated
sites, using regional genomic features of the window around each site. A window's
rate is the model's prediction for the window divided by its prediction for the
average window, and it is then normalized so that its expected-weighted mean over a
set of sites is 1 in each context.

The training rows are collected to the driver in one pass, and each context's model
is fit there by statsmodels, by default with the call Gnocchi made
(``Logit.fit_regularized(method="l1", alpha=0)``). The fitted models are applied to
every window in Hail.

The functions are used in this order:

1. :func:`prepare_regional_mutation_rate_training_ht` builds the training Table.
2. :func:`fit_regional_mutation_rate_models` fits a model for each context.
3. :func:`regional_mutation_rate_expr` gets each window's rate in each context.
4. :func:`regional_mutation_rate_normalization_factors_agg_expr` aggregates each
   context's normalization factor over a set of sites.
5. :func:`normalize_regional_mutation_rate_expr` divides the rates by the factors.
"""

import logging
import sys
import warnings
from typing import Any, Dict, List, Optional, Tuple, Union

import hail as hl
import numpy as np
import scipy.optimize
import statsmodels.api as sm

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("constraint_utils")
logger.setLevel(logging.INFO)

MODELS_HT_SCHEMA = hl.tstruct(
    context=hl.tstr,
    features=hl.tarray(hl.tstr),
    mean=hl.tarray(hl.tfloat64),
    sd=hl.tarray(hl.tfloat64),
    coefs=hl.tarray(hl.tfloat64),
    intercept=hl.tfloat64,
    ave=hl.tfloat64,
    n_mutated=hl.tint32,
    n_background=hl.tint32,
    converged=hl.tbool,
)
"""
Row type of a regional mutation rate models Table.

:func:`fit_regional_mutation_rate_models` returns a Table of this type, and
:func:`regional_mutation_rate_expr` applies one.
"""

_SATURATED_PROBABILITY = 10 * sys.float_info.epsilon
"""
A fitted probability within this of 0 or 1 is numerically 0 or 1, as in R's glm.fit.
"""

_SEPARATION_MARGIN = 1e-6
"""
Margin above which a row counts as separated in :func:`_separates`.

The margins are on the standardized features, with each coefficient in [-1, 1]:
separated rows get margins of about 1, and the rest are 0 to rounding.
"""

_UNPENALIZED_METHODS = ("fit_regularized", "newton")
"""
statsmodels fits available for the models.

``"fit_regularized"`` is the call Gnocchi made, ``Logit.fit_regularized(method="l1",
alpha=0)``: an L1 fit with no penalty, by SciPy's SLSQP, so close to the maximum
likelihood fit. ``"newton"`` is ``Logit.fit(method="newton")``. See
:func:`_fit_logistic`.
"""


def _check_feature_types(
    ht: hl.Table, features: Union[List[str], Dict[str, List[str]]]
) -> None:
    """
    Check that the features are numeric or boolean fields.

    ``hl.float64`` also parses strings, so a string feature would only fail, or be
    misread, when the models are fit.

    :param ht: Training Table with the feature fields.
    :param features: Feature fields: one list, or a dict of context to list.
    :return: None.
    """
    feature_fields = (
        [f for fs in features.values() for f in fs]
        if isinstance(features, dict)
        else features
    )
    not_numeric = [
        f
        for f in dict.fromkeys(feature_fields)
        if not isinstance(ht[f], hl.expr.NumericExpression)
    ]
    if not_numeric:
        raise ValueError(
            "Features must be numeric or boolean fields; these are not:"
            f" {', '.join(not_numeric)}."
        )


def prepare_regional_mutation_rate_training_ht(
    ht: hl.Table,
    features: Union[List[str], Dict[str, List[str]]],
    label_expr: Optional[hl.expr.NumericExpression] = None,
    context_expr: Optional[hl.expr.StringExpression] = None,
) -> hl.Table:
    """
    Prepare a training Table for fitting regional mutation rate models.

    Each row gets its 0/1 label, its context, and the values of its features in
    order: the same ``features`` for every context, or its context's features when
    ``features`` is a dict. ``features`` is recorded in the globals, so the fit uses
    the same ones. Rows with a missing value are kept;
    :func:`fit_regional_mutation_rate_models` leaves them out.

    :param ht: Training Table with the feature fields.
    :param features: Feature fields to model, which must be numeric or boolean and
        are converted to float64: one list for every context, or a dict of context to
        its own list.
    :param label_expr: 0/1 label of each row (1 for a site with a DNM), a number or a
        boolean. Default is ``ht.y``.
    :param context_expr: Context of each row. Default is ``ht.context``.
    :return: Table keyed as ``ht`` with only ``label`` (float64), ``context``, and
        ``x``, the float64 values of the row's features in order (missing, with a
        dict, for a context not in it). Its only global is ``features``.
    """
    _check_feature_types(ht, features)
    context_expr = ht.context if context_expr is None else context_expr
    # x holds a row's features in one array, so they are all converted to float64.
    if isinstance(features, dict):
        # Each row gets its own context's features.
        x = hl.switch(context_expr)
        for context, context_features in features.items():
            x = x.when(context, hl.array([hl.float64(ht[f]) for f in context_features]))
        x = x.or_missing()
        features_expr = hl.literal(features, hl.tdict(hl.tstr, hl.tarray(hl.tstr)))
    else:
        x = hl.array([hl.float64(ht[f]) for f in features])
        features_expr = hl.literal(list(features), hl.tarray(hl.tstr))
    ht = ht.select(
        label=hl.float64(ht.y if label_expr is None else label_expr),
        context=context_expr,
        x=x,
    )

    return ht.select_globals(features=features_expr)


def _complete_training_rows(
    ht: hl.Table, fields: List[str]
) -> Tuple[hl.Table, Dict[str, List[str]]]:
    """
    Check a prepared training Table and drop rows missing a context, label, or feature.

    NaN counts as defined in Hail, and one NaN or infinite feature value would make
    its context's model NaN, so the remaining rows' features must all be finite, and
    their labels 0 or 1.

    :param ht: Table from :func:`prepare_regional_mutation_rate_training_ht`.
    :param fields: Row fields ``ht`` must have.
    :return: ``ht`` without incomplete rows, and the features of each context, from
        its ``features`` global. With one list for every context, the contexts are
        those of every row, so a context none of whose rows is complete is still
        listed, and gets no model.
    """
    missing = [f for f in fields if f not in ht.row]
    if "features" not in ht.globals:
        missing.append("the features global")
    if missing:
        raise ValueError(
            f"The training Table has no {', '.join(missing)}. Prepare it with"
            " prepare_regional_mutation_rate_training_ht."
        )
    complete = (
        hl.is_defined(ht.label)
        & hl.is_defined(ht.context)
        & hl.is_defined(ht.x)
        & hl.all(hl.is_defined, ht.x)
    )
    rows = ht.aggregate(
        hl.struct(
            contexts=hl.agg.collect_as_set(ht.context),
            complete=hl.agg.filter(
                complete,
                hl.struct(
                    n_not_finite=hl.agg.count_where(~hl.all(hl.is_finite, ht.x)),
                    # NaN, like any other label but 0 or 1, is counted here.
                    n_bad_label=hl.agg.count_where((ht.label != 0) & (ht.label != 1)),
                ),
            ),
        )
    )
    ht = ht.filter(complete)
    checks = rows.complete
    if checks.n_not_finite:
        raise ValueError(
            f"{checks.n_not_finite} training rows have a NaN or infinite feature value."
            " Make those values missing, or remove the rows."
        )
    if checks.n_bad_label:
        raise ValueError(
            f"{checks.n_bad_label} training rows have a label other than 0 or 1."
        )

    features = hl.eval(ht.features)
    if isinstance(features, list):
        # With one list for every context, model each context the rows have,
        # including any whose rows are all incomplete, so it is logged.
        features = {c: features for c in sorted(rows.contexts - {None})}

    return ht, {c: list(f) for c, f in features.items()}


def _expit(eta: np.ndarray) -> np.ndarray:
    """
    Get the logistic function of ``eta`` without overflow.

    :param eta: Linear predictors.
    :return: Probabilities.
    """
    return np.exp(-np.logaddexp(0, -eta))


def _collect_context_rows(ht: hl.Table) -> Dict[str, hl.Struct]:
    """
    Collect each context's training rows to the driver as numpy arrays.

    The rows are gathered in one pass, grouped by context. gnomad-constraint's
    training Table has about 440,000 rows of 53 features, about 190 MB as float64.

    :param ht: Training rows with ``label``, ``context``, and ``x``, all defined.
    :return: Dictionary of context to a struct with ``label`` (float array) and ``x``
        (float matrix, NaN for a missing value).
    """
    rows = ht.aggregate(
        hl.agg.group_by(ht.context, hl.agg.collect(hl.tuple([ht.label, ht.x])))
    )
    contexts = {}
    for context, context_rows in rows.items():
        columns = list(zip(*context_rows))
        n = len(context_rows)
        contexts[context] = hl.Struct(
            label=np.array(columns[0], dtype=float),
            # None becomes NaN.
            x=np.array(columns[1], dtype=float).reshape(n, -1),
        )

    return contexts


def _varying_features(y: np.ndarray, x: np.ndarray) -> Optional[List[int]]:
    """
    Get the positions of the features that vary, if the rows can be modeled.

    :param y: 0/1 labels.
    :param x: Feature matrix, one row per label.
    :return: Positions of the features with more than one value, or None when the
        rows have one label or no feature varies.
    """
    n_mutated = int(round(y.sum()))
    keep = [i for i in range(x.shape[1]) if len(y) and x[:, i].min() < x[:, i].max()]

    return keep if keep and 0 < n_mutated < len(y) else None


def _separates(y: np.ndarray, exog: np.ndarray) -> Optional[bool]:
    """
    Check whether the features separate the labels, even in part.

    The labels are separated when some linear predictor is at least 0 on every
    mutated row and at most 0 on every background row, and not 0 on every row. The
    log loss then has no minimum, so no fit can converge (Albert and Anderson,
    1984). This solves Konis's (2007) linear program, as R's `detectseparation
    <https://cran.r-project.org/package=detectseparation>`_ package does: maximize
    the summed margins ``s * (exog @ beta)``, with ``s`` 1 on mutated rows and -1 on
    background rows, keeping every margin at least 0 and each coefficient in [-1, 1].
    ``beta = 0`` gives 0, so the labels are separated when some margin is above
    :data:`_SEPARATION_MARGIN`.

    :param y: 0/1 labels.
    :param exog: Standardized feature matrix with a leading column of ones.
    :return: Whether the features separate the labels, or None if the linear
        program wasn't solved.
    """
    a = np.where(y == 1, 1.0, -1.0)[:, None] * exog
    result = scipy.optimize.linprog(
        -a.sum(axis=0),
        A_ub=-a,
        b_ub=np.zeros(len(y)),
        bounds=(-1, 1),
        method="highs",
    )
    if result.status != 0:
        return None

    return bool((a @ result.x).max() > _SEPARATION_MARGIN)


def _check_unpenalized_method(unpenalized_method: str) -> None:
    """
    Check that ``unpenalized_method`` is one of :data:`_UNPENALIZED_METHODS`.

    :param unpenalized_method: statsmodels fit for unpenalized models.
    :return: None.
    """
    if unpenalized_method not in _UNPENALIZED_METHODS:
        raise ValueError(
            f"unpenalized_method must be one of {_UNPENALIZED_METHODS}, not"
            f" {unpenalized_method!r}."
        )


def _fit_logistic(
    y: np.ndarray,
    x: np.ndarray,
    max_iter: Optional[int] = None,
    tol: Optional[float] = None,
    unpenalized_method: str = "fit_regularized",
) -> Optional[Dict[str, Any]]:
    """
    Fit a logistic model of the labels on the standardized features, on the driver.

    Features with a single value carry no information and can't be standardized, so
    they are left out; the others are standardized with their mean and standard
    deviation (ddof=0). The fit is by statsmodels, with ``unpenalized_method``:

    - ``"fit_regularized"``, the call Gnocchi made for its screen and models:
      ``Logit.fit_regularized(method="l1", alpha=0)``, an L1 fit with no penalty by
      SciPy's SLSQP. It stops when a step changes the loss by less than its
      accuracy, at a gradient of about 1e-6, so it is close to, but not exactly, the
      maximum likelihood fit. See Gnocchi's `screen
      <https://github.com/atgu/gnomad_nc_constraint/blob/3a264effa5b1197cac6ceff5756a60585b396e10/analyze_individual_feature_effects.py#L49>`_
      and Ruchit Panchal's `refit of the models
      <https://github.com/Ruchit10/gene_deserts/blob/ce4fedb8e09c91857b1334749cdf80b17ddfaa76/regional_corrections/generate_context_models.py#L262>`_;
      Gnocchi's own model fitting code isn't published, but its saved models are
      fits of this kind. ``max_iter`` and ``tol`` are
      SLSQP's iteration limit and accuracy, by default statsmodels' 1000 and 1e-10, as
      Gnocchi used. SLSQP can stop normally even when the features separate the
      labels and the loss has no minimum.
    - ``"newton"``: ``Logit.fit(method="newton")`` from 0. It has converged when a step
      changes no coefficient by more than ``tol`` before it has taken ``max_iter``
      steps, by default statsmodels' 1e-8 and 35; statsmodels reports a fit that
      takes all ``max_iter`` steps as not converged. A fit whose features separate
      the labels doesn't converge. It has no step halving, and statsmodels adds
      only an absolute ridge of 1e-10 to the Hessian, so nearly collinear features
      can keep it from converging.

    Either way, whether the features separate the labels, even in part, is checked
    by linear programming (:func:`_separates`), and a fit whose features separate
    them is reported not converged.

    After either fit, statsmodels also inverts the Hessian for standard errors, which
    the models don't use. On exactly collinear features that can fail, depending on
    rounding in the platform's linear algebra library and so on the row order, and
    raise numpy's LinAlgError, so the fit is left out even when it worked: on 300
    random orders of 2,000 such rows on macOS, 10 ``"fit_regularized"`` and 16
    ``"newton"`` fits raised, and 32 more ``"newton"`` fits didn't converge.

    :param y: 0/1 labels.
    :param x: Feature matrix, one row per label.
    :param max_iter: Maximum number of iterations, or None for the default of the
        fit used. Default is None.
    :param tol: Convergence tolerance, or None for the default of the fit used.
        Default is None.
    :param unpenalized_method: statsmodels fit, one of
        :data:`_UNPENALIZED_METHODS`. Default is ``"fit_regularized"``.
    :return: The model, with the positions of the features kept (``keep``), their
        ``mean`` and ``sd``, ``intercept``, ``coefs``, ``n``, ``n_mutated``,
        ``converged``, whether the features separate the labels (``separated``, None
        if that couldn't be checked), the number of rows with a fitted probability
        numerically 0 or 1 (``n_saturated``), and statsmodels' results
        (``result``); only ``keep``, ``n``, ``n_mutated``, and ``error``, the
        message, when the fit raised numpy's LinAlgError (a singular or non-finite
        Hessian); or None when the rows have one label or no feature varies.
    """
    keep = _varying_features(y, x)
    if keep is None:
        return None
    n = len(y)
    n_mutated = int(round(y.sum()))
    x = x[:, keep]
    mean = x.mean(axis=0)
    sd = np.sqrt(((x - mean) ** 2).mean(axis=0))
    z = (x - mean) / sd
    exog = np.c_[np.ones(n), z]
    with warnings.catch_warnings():
        # Non-convergence is reported by the caller.
        warnings.simplefilter("ignore")
        try:
            beta, converged, result = _solve_logistic(
                y, exog, max_iter, tol, unpenalized_method
            )
        except np.linalg.LinAlgError as error:
            # A singular or non-finite Hessian, usually when statsmodels inverts it
            # for standard errors after the fit. The callers leave the fit out, as
            # Gnocchi's screen and Ruchit's refits did.
            return {"keep": keep, "n": n, "n_mutated": n_mutated, "error": str(error)}
    p = _expit(beta[0] + z @ beta[1:])
    separated = _separates(y, exog)

    return {
        "keep": keep,
        "mean": mean.tolist(),
        "sd": sd.tolist(),
        "intercept": float(beta[0]),
        "coefs": beta[1:].tolist(),
        "n": n,
        "n_mutated": n_mutated,
        "converged": converged and not separated,
        "separated": separated,
        "n_saturated": int(
            np.sum((p < _SATURATED_PROBABILITY) | (p > 1 - _SATURATED_PROBABILITY))
        ),
        "result": result,
    }


def _solve_logistic(
    y: np.ndarray,
    exog: np.ndarray,
    max_iter: Optional[int],
    tol: Optional[float],
    unpenalized_method: str,
) -> Tuple[np.ndarray, bool, Any]:
    """
    Fit the coefficients of a logistic model with the fit :func:`_fit_logistic` picks.

    :param y: 0/1 labels.
    :param exog: Standardized feature matrix with a leading column of ones.
    :param max_iter: Maximum number of iterations, or None for the fit's default.
    :param tol: Convergence tolerance, or None for the fit's default.
    :param unpenalized_method: statsmodels fit.
    :return: The intercept and coefficients, whether the fit converged, and
        statsmodels' results.
    """
    if unpenalized_method == "fit_regularized":
        # Without max_iter or tol, statsmodels' own defaults, as Gnocchi used.
        limits = {
            **({"maxiter": max_iter} if max_iter is not None else {}),
            **({"acc": tol} if tol is not None else {}),
        }
        result = sm.Logit(y, exog).fit_regularized(
            method="l1", alpha=0.0, disp=False, **limits
        )
    else:
        limits = {
            **({"maxiter": max_iter} if max_iter is not None else {}),
            **({"tol": tol} if tol is not None else {}),
        }
        result = sm.Logit(y, exog).fit(
            method="newton", disp=False, warn_convergence=False, **limits
        )

    return np.asarray(result.params), bool(result.mle_retvals["converged"]), result


def fit_regional_mutation_rate_models(
    ht: hl.Table,
    max_iter: Optional[int] = None,
    tol: Optional[float] = None,
    unpenalized_method: str = "fit_regularized",
) -> hl.Table:
    """
    Fit a logistic regional mutation rate model for each context.

    Rows missing the context, the label, or any of the features are dropped, and in
    each context, features with a single value in the remaining rows are left out,
    since they carry no information and can't be standardized. The features are
    standardized with their mean and standard deviation (ddof=0), and the fit
    minimizes the mean log loss. A site's linear predictor is
    ``intercept + sum(coefs * (x - mean) / sd)``.

    ``ht`` is read twice, once to check its rows and once to collect them to the
    driver, so checkpoint it first if it is expensive to compute. Each context is fit
    on the driver by statsmodels (:func:`_fit_logistic`), by default with Gnocchi's
    ``Logit.fit_regularized(method="l1", alpha=0)``. Features that separate the
    labels, even in part, leave the loss without a minimum, though SLSQP can still
    stop normally. So each fit is checked for separation by linear programming, as
    in R's detectseparation package, and a fit whose features separate the labels
    is marked not converged, whichever method fit it. Fitted probabilities
    numerically 0 or 1 are logged, as R's glm.fit warns, without changing
    ``converged``. ``"newton"`` may also not converge on collinear or nearly
    collinear features, though its predictions are right. A fit that raises numpy's
    LinAlgError (a singular or non-finite Hessian) leaves its context without a
    model, as Ruchit's refits did. Contexts with no model, features left out because
    they are constant, fits that raise, and fits that don't converge are logged
    (:func:`_log_model_fits`).
    Feature values must be finite and labels 0 or 1: anything else raises an error.

    :param ht: Training Table from
        :func:`prepare_regional_mutation_rate_training_ht`.
    :param max_iter: Maximum number of iterations of each fit, or None for the
        default of the fit used (see :func:`_fit_logistic`). Default is None.
    :param tol: Convergence tolerance of each fit, or None for the default of the fit
        used (see :func:`_fit_logistic`). Default is None.
    :param unpenalized_method: statsmodels fit:
        ``"fit_regularized"``, Gnocchi's, or ``"newton"``. Default is
        ``"fit_regularized"``.
    :return: Table keyed by ``context`` with one row per modeled context: the kept
        ``features``, their training ``mean`` and ``sd``, ``coefs``, ``intercept``,
        ``ave`` (the predicted probability with every feature at its mean),
        ``n_mutated`` and ``n_background`` (rows of each label), and ``converged``
        (see :data:`MODELS_HT_SCHEMA`).
    """
    _check_unpenalized_method(unpenalized_method)
    ht, context_features = _complete_training_rows(ht, ["label", "context", "x"])
    rows = _collect_context_rows(ht)
    models, failed = {}, {}
    for context, features in context_features.items():
        r = rows.get(context)
        model = (
            _fit_logistic(r.label, r.x, max_iter, tol, unpenalized_method)
            if r
            else None
        )
        if model is None:
            continue
        if "error" in model:
            failed[context] = model["error"]
            continue
        # statsmodels' results hold a copy of the context's rows; they aren't needed.
        del model["result"]
        models[context] = {**model, "features": [features[i] for i in model["keep"]]}
    _log_model_fits(context_features, models, failed)

    return _models_ht(models)


def _log_model_fits(
    context_features: Dict[str, List[str]],
    models: Dict[str, Dict[str, Any]],
    failed: Dict[str, str],
) -> None:
    """
    Log each context with no model, and each model's constant features and problems.

    :param context_features: Features of each context that was to be modeled.
    :param models: Model of each modeled context, from :func:`_fit_logistic`.
    :param failed: Error message of each context whose fit raised LinAlgError.
    :return: None.
    """
    for context, features in context_features.items():
        if context in failed:
            continue
        model = models.get(context)
        if model is None:
            logger.info(
                "No model for %s: no complete rows of one label, or no feature"
                " varies.",
                context,
            )
            continue
        if len(model["keep"]) < len(features):
            constant = [f for i, f in enumerate(features) if i not in model["keep"]]
            logger.info("%s: features left out (constant): %s", context, constant)
        if model["separated"]:
            logger.warning(
                "The model fit for %s did not converge: its features separate the"
                " labels, at least in part, so the loss has no minimum.",
                context,
            )
        elif not model["converged"]:
            logger.warning(
                "The model fit for %s did not converge: it may need more iterations,"
                " or its features may be collinear.",
                context,
            )
        if model["separated"] is None:
            logger.warning(
                "%s: whether its features separate the labels couldn't be checked.",
                context,
            )
        if model["n_saturated"]:
            logger.warning(
                "%s: %d training rows have a fitted probability numerically 0 or 1.",
                context,
                model["n_saturated"],
            )
    if failed:
        logger.warning(
            "The model fits of these contexts raised LinAlgError (a singular or"
            " non-finite Hessian), so they have no model: %s.",
            ", ".join(f"{c} ({e})" for c, e in failed.items()),
        )
    logger.info("%d of %d contexts modeled.", len(models), len(context_features))


def _models_ht(models: Dict[str, Dict[str, Any]]) -> hl.Table:
    """
    Make a models Table from the fitted models.

    :param models: Model of each modeled context, from :func:`_fit_logistic`, with
        its ``features``.
    :return: Table keyed by ``context`` (see :data:`MODELS_HT_SCHEMA`).
    """
    return hl.Table.parallelize(
        [
            {
                "context": context,
                "features": m["features"],
                "mean": m["mean"],
                "sd": m["sd"],
                "coefs": m["coefs"],
                "intercept": m["intercept"],
                # At the feature means every standardized value is 0.
                "ave": float(_expit(np.array(m["intercept"]))),
                "n_mutated": m["n_mutated"],
                "n_background": m["n"] - m["n_mutated"],
                "converged": m["converged"],
            } for context, m in models.items()
        ],
        MODELS_HT_SCHEMA,
        key="context",
    )


def _model_rate_expr(
    features_expr: hl.expr.StructExpression, model: hl.Struct
) -> hl.expr.Float64Expression:
    """
    Get a window's regional mutation rate under one context's model.

    The rate is ``expit(intercept + sum(coefs * (x - mean) / sd)) / ave``, and is
    missing if any of the model's features is missing, NaN, or infinite. The model's
    values go into the expression as constants, so it compiles to plain arithmetic.
    Applying the models through literals and array functions instead was several
    times slower and, with 32 models, made a class too large for the JVM.

    :param features_expr: Struct with the model's feature fields.
    :param model: Row of a models Table (:data:`MODELS_HT_SCHEMA`).
    :return: Regional mutation rate expression.
    """
    eta = model.intercept + sum(
        coef * (hl.float64(features_expr[f]) - mean) / sd
        for f, mean, sd, coef in zip(model.features, model.mean, model.sd, model.coefs)
    )

    # A NaN or infinite feature makes eta NaN or infinite; treat it as missing.
    return hl.bind(
        lambda eta: hl.or_missing(hl.is_finite(eta), hl.expit(eta) / model.ave), eta
    )


def regional_mutation_rate_expr(
    features_expr: hl.expr.StructExpression,
    models_ht: hl.Table,
    contexts: List[str],
    missing_feature_rate: Optional[float] = None,
    skip_non_converged: bool = True,
) -> hl.expr.DictExpression:
    """
    Get a window's regional mutation rate in each context.

    A window's rate in a context is ``expit(intercept + sum(coefs * (x - mean) /
    sd)) / ave`` of that context's model, as in Gnocchi. Contexts without a model get
    a rate of 1.0, and contexts whose model needs a feature the window is missing get
    ``missing_feature_rate``, which leaves their rates missing by default; a NaN or
    infinite feature value counts as missing.
    Models of contexts not in ``contexts`` are ignored. The rates are missing when
    every modeled context in ``contexts`` is missing one of its model's features, so
    filtering to defined rates keeps the windows the models cover. With one feature
    list for every context, that is any window missing a feature every model uses.
    When no context in ``contexts`` has a model to apply, no window is covered, so
    every window's rates are missing.

    Models that didn't converge (``converged`` is False) are skipped by default, with
    a warning naming them: their contexts get a rate of 1.0, as if they had no model.
    These include models whose features separate the labels, which can give rates
    far from 1 that mean nothing. With ``skip_non_converged`` False they are applied
    as fit, still with the warning.

    .. note::

        Because the non-mutated sites are a sample, the model is case-control, and
        the ratio of mutation rates between a window and the average window is
        closer to the odds ratio than to this ratio of probabilities. This form
        multiplies the log-scale regional effect by about ``1 - ave``, which pulls
        it toward 1, and caps the rate at ``1 / ave``. That is negligible when DNMs
        are a few percent of the training rows, but not when they are a large
        share, as for CpG contexts.

    :param features_expr: Struct with the models' feature fields, e.g. the row of a
        feature Table with one row per window.
    :param models_ht: Models Table (:func:`fit_regional_mutation_rate_models`). It
        has one small row per context and is collected.
    :param contexts: Contexts to include in the rates.
    :param missing_feature_rate: Rate of a context whose model needs a feature the
        window is missing, or None to leave it missing. Default is None: a missing
        rate is left out of the normalization factors and stays missing when the
        rates are normalized, so it can be filled afterwards, e.g. with 1.0 for no
        regional effect. A value given here is normalized like the other rates.
    :param skip_non_converged: Whether to skip the models that didn't converge, so
        their contexts get a rate of 1.0, instead of applying them. Default is True.
    :return: Dict of each context in ``contexts`` to the window's rate, missing when
        no modeled context has a rate. With ``missing_feature_rate`` None, the
        default, the rates of contexts missing a model feature are missing within the
        dict.
    """
    models = _models_to_apply(models_ht, contexts, skip_non_converged)
    if not models:
        return hl.missing(hl.tdict(hl.tstr, hl.tfloat64))

    def _rates(*model_rates: hl.expr.Float64Expression) -> hl.expr.DictExpression:
        rates = dict(zip([m.context for m in models], model_rates))
        if missing_feature_rate is not None:
            rates = {c: hl.or_else(r, missing_feature_rate) for c, r in rates.items()}

        # A context without a model has no regional effect.
        return hl.or_missing(
            hl.any(*[hl.is_defined(r) for r in model_rates]),
            hl.dict({c: rates.get(c, 1.0) for c in contexts}),
        )

    # Bind the models' rates so each is computed once per window.
    return hl.bind(_rates, *[_model_rate_expr(features_expr, m) for m in models])


def _models_to_apply(
    models_ht: hl.Table, contexts: List[str], skip_non_converged: bool
) -> List[hl.Struct]:
    """
    Collect the models of ``contexts`` to apply, warning about those not converged.

    :param models_ht: Models Table (:func:`fit_regional_mutation_rate_models`).
    :param contexts: Contexts to include in the rates.
    :param skip_non_converged: Whether to leave out the models that didn't converge.
    :return: The models to apply. When there are none, that is logged in a warning.
    """
    models = [m for m in models_ht.collect() if m.context in contexts]
    non_converged = sorted(m.context for m in models if not m.converged)
    if non_converged:
        logger.warning(
            "The models of %s didn't converge; %s.",
            ", ".join(non_converged),
            (
                "they are skipped, as if those contexts had no model"
                if skip_non_converged
                else "they are applied as fit"
            ),
        )
        if skip_non_converged:
            models = [m for m in models if m.converged]
    if not models:
        logger.warning(
            "None of the contexts has a model to apply, so every rate is missing."
        )

    return models


def regional_mutation_rate_normalization_factors_agg_expr(
    context_expr: hl.expr.StringExpression,
    rate_expr: hl.expr.Float64Expression,
    weight_expr: hl.expr.Float64Expression,
) -> hl.expr.DictExpression:
    """
    Get an aggregation of the weighted mean regional mutation rate per context.

    Each context's factor is ``sum(weight * rate) / sum(weight)`` over the rows with
    a finite rate and a positive weight; dividing the rates by it makes their
    weighted mean 1. Contexts with no such rows are left out.

    :param context_expr: Each row's context.
    :param rate_expr: Each row's regional mutation rate, e.g. from a rate Table
        looked up by locus; missing outside a window.
    :param weight_expr: Each row's weight, e.g. its expected variant count.
    :return: Aggregation expression for a dict of context to normalization factor.
    """
    return hl.agg.filter(
        hl.or_else(hl.is_finite(rate_expr) & (weight_expr > 0), False),
        hl.agg.group_by(
            context_expr,
            hl.agg.sum(weight_expr * rate_expr) / hl.agg.sum(weight_expr),
        ),
    )


def normalize_regional_mutation_rate_expr(
    rate_expr: hl.expr.DictExpression,
    normalization_factors: Union[Dict[str, float], hl.expr.DictExpression],
) -> hl.expr.DictExpression:
    """
    Divide each context's regional mutation rate by its normalization factor.

    Contexts without a factor are left unchanged.

    :param rate_expr: Dict of context to rate, e.g. from
        :func:`regional_mutation_rate_expr`.
    :param normalization_factors: Dict, or dict expression, of context to factor,
        e.g. from :func:`regional_mutation_rate_normalization_factors_agg_expr`.
    :return: Dict of context to normalized rate.
    """
    if isinstance(normalization_factors, dict):
        normalization_factors = hl.literal(
            normalization_factors, hl.tdict(hl.tstr, hl.tfloat64)
        )

    return hl.dict(
        rate_expr.items().map(
            lambda kv: (kv[0], kv[1] / normalization_factors.get(kv[0], 1.0))
        )
    )
