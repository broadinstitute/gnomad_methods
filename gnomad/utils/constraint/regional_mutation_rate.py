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
is fit there: without a penalty by statsmodels, by default with the call Gnocchi made
(``Logit.fit_regularized(method="l1", alpha=0)``), and with a ridge penalty by
scikit-learn's L-BFGS. The objective is the log loss summed over the context's
rows, plus an optional ridge penalty on the coefficients. The penalty is a total
for the context, not per row: it is the precision of a Gaussian prior on the
coefficients of the standardized features, so the same penalty shrinks a context
with fewer rows more, and a penalty chosen on part of the rows applies as is to a
fit on all of them. The penalty can be chosen by the
held-out log loss of models fit on all but one fold of the training rows
(:func:`tune_regional_mutation_rate_penalty` and
:func:`choose_regional_mutation_rate_penalty`). Alternatively, as in Gnocchi, each
context's features can first be screened one at a time
(:func:`screen_regional_mutation_rate_features`), and only those associated with the
label kept.

The functions are used in this order:

1. :func:`prepare_regional_mutation_rate_training_ht` builds the training Table.
2. Optionally, :func:`screen_regional_mutation_rate_features` screens each context's
   features one at a time, and the training Table is prepared again with only the
   features kept.
3. Optionally, :func:`tune_regional_mutation_rate_penalty` and
   :func:`choose_regional_mutation_rate_penalty` choose the ridge penalty.
4. :func:`fit_regional_mutation_rate_models` fits a model for each context.
5. :func:`regional_mutation_rate_expr` gets each window's rate in each context.
6. :func:`regional_mutation_rate_normalization_factors_agg_expr` aggregates each
   context's normalization factor over a set of sites.
7. :func:`normalize_regional_mutation_rate_expr` divides the rates by the factors.
"""

import logging
import numbers
import sys
import warnings
from typing import Any, Dict, Iterable, List, Optional, Tuple, Union

import hail as hl
import numpy as np
import scipy.optimize
import statsmodels.api as sm
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression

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
statsmodels fits available for unpenalized models and the feature screen.

``"fit_regularized"`` is the call Gnocchi made, ``Logit.fit_regularized(method="l1",
alpha=0)``: an L1 fit with no penalty, by SciPy's SLSQP, so close to the maximum
likelihood fit. ``"newton"`` is ``Logit.fit(method="newton")``. See
:func:`_fit_logistic`.
"""

_RIDGE_FIT_KWARGS = {"max_iter": 1000, "tol": 1e-8}
"""
scikit-learn settings of the ridge fit, in place of its defaults (100 and 1e-4).

scikit-learn's L-BFGS applies ``tol`` to the gradient of the objective divided by
the number of rows. On synthetic contexts shaped like the rr training rows (14,000
to 56,000 rows of 53 correlated, heavy-tailed features), its default of 1e-4
stopped most fits with the most affected site's linear predictor 0.005 to 0.1 from
the optimum, and a few further. At 1e-8 most fits stop on its fixed tolerance
on the change in the objective instead, within about 1e-4 of the optimum, but at
small penalties on large contexts with correlated features they can need a few
hundred iterations.
"""


def _check_feature_types(
    ht: hl.Table,
    features: Union[List[str], Dict[str, List[str]]],
    fold_expr: Optional[hl.expr.StringExpression],
) -> None:
    """
    Check that the features are numeric or boolean fields and the fold is a string.

    ``hl.float64`` also parses strings, so a string feature would only fail, or be
    misread, when the models are fit.

    :param ht: Training Table with the feature fields.
    :param features: Feature fields: one list, or a dict of context to list.
    :param fold_expr: Fold of each row, or None.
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
    if fold_expr is not None and fold_expr.dtype != hl.tstr:
        raise ValueError(
            f"fold_expr must be a string expression, not {fold_expr.dtype}."
        )


def prepare_regional_mutation_rate_training_ht(
    ht: hl.Table,
    features: Union[List[str], Dict[str, List[str]]],
    label_expr: Optional[hl.expr.NumericExpression] = None,
    context_expr: Optional[hl.expr.StringExpression] = None,
    fold_expr: Optional[hl.expr.StringExpression] = None,
) -> hl.Table:
    """
    Prepare a training Table for fitting and tuning regional mutation rate models.

    Each row gets its 0/1 label, its context, its fold if ``fold_expr`` is given, and
    the values of its features in order: the same ``features`` for every context, or
    its context's features when ``features`` is a dict. ``features`` is recorded in
    the globals, so the fit and the tuning use the same ones. Rows with a missing
    value are kept; :func:`fit_regional_mutation_rate_models` and
    :func:`tune_regional_mutation_rate_penalty` leave them out.

    :param ht: Training Table with the feature fields.
    :param features: Feature fields to model, which must be numeric or boolean and
        are converted to float64: one list for every context, or a dict of context to
        its own list.
    :param label_expr: 0/1 label of each row (1 for a site with a DNM), a number or a
        boolean. Default is ``ht.y``.
    :param context_expr: Context of each row. Default is ``ht.context``.
    :param fold_expr: Fold of each row, a string such as ``"odd"`` or ``"even"``
        for the chromosome number, needed for
        :func:`tune_regional_mutation_rate_penalty`. Rows with a missing fold are
        only used for fitting. Default is None.
    :return: Table keyed as ``ht`` with only ``label`` (float64), ``context``,
        ``fold`` (if ``fold_expr`` is given), and ``x``, the float64 values of the
        row's features in order (missing, with a dict, for a context not in it). Its
        only global is ``features``.
    """
    _check_feature_types(ht, features, fold_expr)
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
    fields = {
        "label": hl.float64(ht.y if label_expr is None else label_expr),
        "context": context_expr,
        **({"fold": fold_expr} if fold_expr is not None else {}),
    }
    ht = ht.select(**fields, x=x)

    return ht.select_globals(features=features_expr)


def _check_training_fields(ht: hl.Table, fields: List[str]) -> None:
    """
    Check that a training Table has the fields and ``features`` global it needs.

    :param ht: Table from :func:`prepare_regional_mutation_rate_training_ht`.
    :param fields: Row fields ``ht`` must have.
    :return: None.
    """
    missing = [f for f in fields if f not in ht.row]
    if "features" not in ht.globals:
        missing.append("the features global")
    if missing:
        raise ValueError(
            f"The training Table has no {', '.join(missing)}. Prepare it with"
            " prepare_regional_mutation_rate_training_ht"
            + (", with a fold_expr." if "fold" in missing else ".")
        )


def _check_training_rows(
    ht: hl.Table, used: Optional[hl.expr.BooleanExpression] = None
) -> Dict[str, List[str]]:
    """
    Check the labels and features of the rows used, and get each context's features.

    NaN counts as defined in Hail, and one NaN or infinite feature value would make
    its context's model NaN, so the defined features of the rows used must all be
    finite, and their labels 0 or 1. Each row is counted once, however many of its
    features are bad.

    :param ht: Training rows with ``label``, ``context``, and ``x``, and a
        ``features`` global (:func:`prepare_regional_mutation_rate_training_ht`).
    :param used: Which rows are used, or None for every row. Only those are
        checked, but the contexts come from every row. Default is None.
    :return: The features of each context, from the ``features`` global. With one
        list for every context, the contexts are those of every row, so a context
        none of whose rows is used is still listed, and gets no model.
    """
    checks = hl.struct(
        n_not_finite=hl.agg.count_where(
            hl.any(lambda v: hl.is_defined(v) & ~hl.is_finite(v), ht.x)
        ),
        # NaN, like any other label but 0 or 1, is counted here.
        n_bad_label=hl.agg.count_where((ht.label != 0) & (ht.label != 1)),
    )
    rows = ht.aggregate(
        hl.struct(
            contexts=hl.agg.collect_as_set(ht.context),
            checks=checks if used is None else hl.agg.filter(used, checks),
        )
    )
    if rows.checks.n_not_finite:
        raise ValueError(
            f"{rows.checks.n_not_finite} training rows have a NaN or infinite feature"
            " value. Make those values missing, or remove the rows."
        )
    if rows.checks.n_bad_label:
        raise ValueError(
            f"{rows.checks.n_bad_label} training rows have a label other than 0 or 1."
        )

    features = hl.eval(ht.features)
    if isinstance(features, list):
        # With one list for every context, use each context the rows have,
        # including any whose rows are all left out, so it is logged.
        features = {c: features for c in sorted(rows.contexts - {None})}

    return {c: list(f) for c, f in features.items()}


def _complete_training_rows(
    ht: hl.Table, fields: List[str]
) -> Tuple[hl.Table, Dict[str, List[str]]]:
    """
    Check a prepared training Table and drop rows missing a context, label, or feature.

    The remaining rows' features must all be finite, and their labels 0 or 1
    (:func:`_check_training_rows`).

    :param ht: Table from :func:`prepare_regional_mutation_rate_training_ht`.
    :param fields: Row fields ``ht`` must have.
    :return: ``ht`` without incomplete rows, and the features of each context, from
        its ``features`` global. With one list for every context, the contexts are
        those of every row, so a context none of whose rows is complete is still
        listed, and gets no model.
    """
    _check_training_fields(ht, fields)
    complete = (
        hl.is_defined(ht.label)
        & hl.is_defined(ht.context)
        & hl.is_defined(ht.x)
        & hl.all(hl.is_defined, ht.x)
    )
    features = _check_training_rows(ht, complete)

    return ht.filter(complete), features


def _expit(eta: np.ndarray) -> np.ndarray:
    """
    Get the logistic function of ``eta`` without overflow.

    :param eta: Linear predictors.
    :return: Probabilities.
    """
    return np.exp(-np.logaddexp(0, -eta))


def _collect_context_rows(
    ht: hl.Table, with_fold: bool = False
) -> Dict[str, hl.Struct]:
    """
    Collect each context's training rows to the driver as numpy arrays.

    The rows are gathered in one pass, grouped by context. gnomad-constraint's
    training Table has about 440,000 rows of 53 features, about 190 MB as float64.

    :param ht: Training rows with ``label``, ``context``, and ``x``, and ``fold`` if
        ``with_fold`` is True, with ``label`` and ``context`` defined.
    :param with_fold: Whether to collect each row's fold too. Default is False.
    :return: Dictionary of context to a struct with ``label`` (float array), ``x``
        (float matrix, NaN for a missing value), and, with ``with_fold``, ``fold``
        (object array, None for a missing fold).
    """
    fields = [ht.label, ht.x] + ([ht.fold] if with_fold else [])
    rows = ht.aggregate(hl.agg.group_by(ht.context, hl.agg.collect(hl.tuple(fields))))
    contexts = {}
    for context, context_rows in rows.items():
        columns = list(zip(*context_rows))
        n = len(context_rows)
        contexts[context] = hl.Struct(
            label=np.array(columns[0], dtype=float),
            # None becomes NaN.
            x=np.array(columns[1], dtype=float).reshape(n, -1),
            **({"fold": np.array(columns[2], dtype=object)} if with_fold else {}),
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
    penalty: float,
    max_iter: Optional[int] = None,
    tol: Optional[float] = None,
    unpenalized_method: str = "fit_regularized",
    check_separation: bool = True,
) -> Optional[Dict[str, Any]]:
    """
    Fit a logistic model of the labels on the standardized features, on the driver.

    Features with a single value carry no information and can't be standardized, so
    they are left out; the others are standardized with their mean and standard
    deviation (ddof=0). Without a penalty the fit is by statsmodels, with
    ``unpenalized_method``:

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

    Either way, with ``check_separation``, whether the features separate the labels,
    even in part, is checked by linear programming (:func:`_separates`), and a fit
    whose features separate them is reported not converged.

    After either fit, statsmodels also inverts the Hessian for standard errors, which
    the models don't use. On exactly collinear features that can fail, depending on
    rounding in the platform's linear algebra library and so on the row order, and
    raise numpy's LinAlgError, so the fit is left out even when it worked: on 300
    random orders of 2,000 such rows on macOS, 10 ``"fit_regularized"`` and 16
    ``"newton"`` fits raised, and 32 more ``"newton"`` fits didn't converge.

    With a penalty the fit is scikit-learn's L-BFGS on summed log loss + ``penalty`` /
    2 * sum(coef ** 2), with the intercept unpenalized (scikit-learn's ``C`` is
    ``1 / penalty``). ``max_iter`` is its iteration limit and ``tol`` its tolerance on
    the gradient of that objective divided by the number of rows, by default 1000
    and 1e-8 (:data:`_RIDGE_FIT_KWARGS`) rather than scikit-learn's looser defaults.
    It has converged when SciPy's L-BFGS-B stops normally, on ``tol`` or on its fixed
    tolerance on the change in the objective; scikit-learn warns otherwise, when the
    fit runs out of iterations or its line search fails.

    :param y: 0/1 labels.
    :param x: Feature matrix, one row per label.
    :param penalty: Ridge penalty on the summed log loss of the rows, 0 for none.
    :param max_iter: Maximum number of iterations, or None for the default of the
        fit used. Default is None.
    :param tol: Convergence tolerance, or None for the default of the fit used.
        Default is None.
    :param unpenalized_method: statsmodels fit without a penalty, one of
        :data:`_UNPENALIZED_METHODS`. Default is ``"fit_regularized"``.
    :param check_separation: Whether to check a fit without a penalty for features
        that separate the labels. Default is True.
    :return: The model, with the positions of the features kept (``keep``), their
        ``mean`` and ``sd``, ``intercept``, ``coefs``, ``n``, ``n_mutated``,
        ``converged``, whether the features separate the labels (``separated``: None
        if that couldn't be checked, False if they don't or it wasn't checked, with
        a penalty or without ``check_separation``), the number of rows with a
        fitted probability numerically 0 or 1 (``n_saturated``), and statsmodels'
        results without a penalty (``result``, else None); only ``keep``, ``n``,
        ``n_mutated``, and ``error``, the message, when the fit raised numpy's
        LinAlgError (a singular or non-finite Hessian); or None when the rows have
        one label or no feature varies.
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
                y, z, exog, penalty, max_iter, tol, unpenalized_method
            )
        except np.linalg.LinAlgError as error:
            # A singular or non-finite Hessian, usually when statsmodels inverts it
            # for standard errors after the fit. The callers leave the fit out, as
            # Gnocchi's screen and Ruchit's refits did.
            return {"keep": keep, "n": n, "n_mutated": n_mutated, "error": str(error)}
    p = _expit(beta[0] + z @ beta[1:])
    separated = _separates(y, exog) if penalty == 0 and check_separation else False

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
    z: np.ndarray,
    exog: np.ndarray,
    penalty: float,
    max_iter: Optional[int],
    tol: Optional[float],
    unpenalized_method: str,
) -> Tuple[np.ndarray, bool, Any]:
    """
    Fit the coefficients of a logistic model with the fit :func:`_fit_logistic` picks.

    :param y: 0/1 labels.
    :param z: Standardized feature matrix.
    :param exog: ``z`` with a leading column of ones.
    :param penalty: Ridge penalty on the summed log loss of the rows, 0 for none.
    :param max_iter: Maximum number of iterations, or None for the fit's default.
    :param tol: Convergence tolerance, or None for the fit's default.
    :param unpenalized_method: statsmodels fit without a penalty.
    :return: The intercept and coefficients, whether the fit converged, and
        statsmodels' results (None with a penalty).
    """
    if penalty > 0:
        settings = {
            **_RIDGE_FIT_KWARGS,
            **({"max_iter": max_iter} if max_iter is not None else {}),
            **({"tol": tol} if tol is not None else {}),
        }
        with warnings.catch_warnings(record=True) as caught:
            # scikit-learn warns when SciPy's L-BFGS-B doesn't stop normally.
            warnings.simplefilter("always", ConvergenceWarning)
            fit = LogisticRegression(C=1.0 / penalty, **settings).fit(z, y)
        converged = not any(issubclass(w.category, ConvergenceWarning) for w in caught)
        return np.r_[fit.intercept_, fit.coef_[0]], converged, None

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


def _wald_test(result: Any) -> Tuple[Optional[float], Optional[float]]:
    """
    Get statsmodels' Wald standard error and p-value of a univariate fit's coefficient.

    :param result: statsmodels' results of a fit with an intercept and one feature.
    :return: The standard error and two-sided p-value of the feature's coefficient,
        or None for both when the Hessian can't be inverted or they aren't finite.
    """
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        try:
            se, p_value = float(result.bse[1]), float(result.pvalues[1])
        except np.linalg.LinAlgError:
            return None, None

    return (se, p_value) if np.isfinite(se) and np.isfinite(p_value) else (None, None)


def _log_loss(model: Dict[str, Any], y: np.ndarray, x: np.ndarray) -> float:
    """
    Sum the log loss of rows under a model from :func:`_fit_logistic`.

    :param model: Model, with the positions of its features in ``x``.
    :param y: 0/1 labels.
    :param x: Feature matrix, one row per label.
    :return: Summed log loss.
    """
    z = (x[:, model["keep"]] - model["mean"]) / model["sd"]
    eta = model["intercept"] + z @ np.array(model["coefs"])

    return float(np.sum(np.logaddexp(0, eta) - y * eta))


def _check_penalties(penalties: List[float]) -> None:
    """
    Check that ridge penalties were given and that each is finite and at least 0.

    :param penalties: Ridge penalties, as a list.
    :return: None.
    """
    # len, not truthiness: a numpy array's truth value is ambiguous, and
    # np.array([0.0]) is falsy.
    if len(penalties) == 0:
        raise ValueError("No ridge penalties were given.")
    bad = [
        p
        for p in penalties
        if isinstance(p, bool)
        or not isinstance(p, numbers.Real)
        or not (np.isfinite(p) and p >= 0)
    ]
    if bad:
        raise ValueError(
            f"Ridge penalties must be numbers, finite and at least 0, not {bad}."
        )


def fit_regional_mutation_rate_models(
    ht: hl.Table,
    ridge_penalty: float = 0.0,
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
    minimizes the summed log loss of the context's rows + ``ridge_penalty`` / 2 *
    sum(coef ** 2), with the intercept unpenalized. A site's linear predictor is
    ``intercept + sum(coefs * (x - mean) / sd)``.

    The penalty is a total for each context, not per row: it is the precision of a
    Gaussian prior on the coefficients of the standardized features. Every context
    gets the same prior, so a context with fewer rows is shrunk more, and a penalty
    chosen by :func:`tune_regional_mutation_rate_penalty` from fits on part of the
    rows applies as is to a fit on all of them. A per-row penalty chosen on two-fold
    tuning fits would instead be about twice the best per-row penalty for the fit on
    all the rows.

    ``ht`` is read twice, once to check its rows and once to collect them to the
    driver, so checkpoint it first if it is expensive to compute. Each context is fit
    on the driver (:func:`_fit_logistic`): without a penalty by statsmodels, by
    default with Gnocchi's ``Logit.fit_regularized(method="l1", alpha=0)``, and with
    one by scikit-learn's L-BFGS. Without a penalty, features that separate the
    labels, even in part, leave the loss without a minimum, though SLSQP can still
    stop normally. So each unpenalized fit is checked for separation by linear
    programming, as in R's detectseparation package, and a fit whose features
    separate the labels is marked not converged, whichever method fit it; with a
    penalty the loss always has a minimum. Fitted probabilities numerically 0 or 1
    are logged for unpenalized fits, as R's glm.fit warns, without changing
    ``converged``. ``"newton"`` may also not converge on collinear or nearly
    collinear features, though its predictions are right. A fit that raises numpy's
    LinAlgError (a singular or non-finite Hessian) leaves its context without a
    model, as Ruchit's refits did. Contexts with no model, features left out because
    they are constant, fits that raise, and fits that don't converge are logged
    (:func:`_log_model_fits`).
    Feature values must be finite and labels 0 or 1: anything else raises an error.

    :param ht: Training Table from
        :func:`prepare_regional_mutation_rate_training_ht`.
    :param ridge_penalty: Ridge penalty on the summed log loss of each context's rows,
        finite and at least 0. Default is 0.0, no penalty.
    :param max_iter: Maximum number of iterations of each fit, or None for the
        default of the fit used (see :func:`_fit_logistic`). Default is None.
    :param tol: Convergence tolerance of each fit, or None for the default of the fit
        used (see :func:`_fit_logistic`). Default is None.
    :param unpenalized_method: statsmodels fit without a penalty:
        ``"fit_regularized"``, Gnocchi's, or ``"newton"``. Default is
        ``"fit_regularized"``.
    :return: Table keyed by ``context`` with one row per modeled context: the kept
        ``features``, their training ``mean`` and ``sd``, ``coefs``, ``intercept``,
        ``ave`` (the predicted probability with every feature at its mean),
        ``n_mutated`` and ``n_background`` (rows of each label), and ``converged``
        (see :data:`MODELS_HT_SCHEMA`), and a ``ridge_penalty`` global (float64).
    """
    _check_penalties([ridge_penalty])
    _check_unpenalized_method(unpenalized_method)
    ht, context_features = _complete_training_rows(ht, ["label", "context", "x"])
    rows = _collect_context_rows(ht)
    models, failed = {}, {}
    for context, features in context_features.items():
        r = rows.get(context)
        model = (
            _fit_logistic(
                r.label, r.x, ridge_penalty, max_iter, tol, unpenalized_method
            )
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
    _log_model_fits(context_features, models, failed, ridge_penalty)

    return _models_ht(models).annotate_globals(ridge_penalty=float(ridge_penalty))


def _log_model_fits(
    context_features: Dict[str, List[str]],
    models: Dict[str, Dict[str, Any]],
    failed: Dict[str, str],
    penalty: float,
) -> None:
    """
    Log each context with no model, and each model's constant features and problems.

    :param context_features: Features of each context that was to be modeled.
    :param models: Model of each modeled context, from :func:`_fit_logistic`.
    :param failed: Error message of each context whose fit raised LinAlgError.
    :param penalty: Ridge penalty the models were fit with.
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
                "The model fit for %s did not converge: it may need more iterations"
                " (max_iter)%s.",
                context,
                "" if penalty else ", or its features may be collinear",
            )
        if model["separated"] is None:
            logger.warning(
                "%s: whether its features separate the labels couldn't be checked.",
                context,
            )
        if model["n_saturated"] and not penalty:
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


def screen_regional_mutation_rate_features(
    ht: hl.Table,
    max_iter: Optional[int] = None,
    tol: Optional[float] = None,
    unpenalized_method: str = "fit_regularized",
) -> hl.Table:
    """
    Test each feature of each context on its own for an association with the label.

    This is the univariate screen of Gnocchi's feature selection (`its code
    <https://github.com/atgu/gnomad_nc_constraint/blob/3a264effa5b1197cac6ceff5756a60585b396e10/analyze_individual_feature_effects.py#L31-L68>`_).
    For each context and each of its features, an unpenalized logistic model of the
    label on that feature alone, standardized (ddof=0), is fit with statsmodels on the
    context's rows where the label and that feature are defined, so a row missing
    another feature still counts: by default with
    ``Logit.fit_regularized(method="l1", alpha=0)``, the call Gnocchi's screen made
    (see :func:`_fit_logistic`). statsmodels' Wald test of the feature's coefficient
    gives its standard error and two-sided p-value. The rows are collected to the
    driver in one pass.

    A fit that doesn't converge has a missing ``coef``, ``se``, and ``p_value``, so a
    cutoff on the p-value never selects it; these fits are counted in a warning.
    Gnocchi's screen kept such a fit's p-value, though SLSQP rarely stops abnormally
    on one feature. With
    ``"newton"`` that includes a feature that separates the labels; with
    ``"fit_regularized"`` such a fit usually converges, with a large standard error,
    since the screen, like Gnocchi's, doesn't check for separation.
    A fit that raises numpy's LinAlgError (a singular or non-finite Hessian) has a
    missing ``coef`` too, as in Gnocchi's screen, and a fit whose standard error
    can't be computed, or isn't finite, has a missing ``se`` and ``p_value``; both are
    counted in a warning (:func:`_log_screen_fits`).
    A feature with a single value in a context's rows, or none, and a context with no
    rows or whose rows all have one label, have no row, and these are counted in a
    warning too. Feature values must be finite and labels 0 or 1, and no feature may
    be listed twice for a context, since its rows would be fit twice: anything else
    raises an error. The features screened are recorded, so a selection from the
    screen can check it was made from the features it expects.

    :param ht: Training Table from
        :func:`prepare_regional_mutation_rate_training_ht`.
    :param max_iter: Maximum number of iterations of each fit, or None for the
        default of the fit used (see :func:`_fit_logistic`). Default is None.
    :param tol: Convergence tolerance of each fit, or None for the default of the fit
        used (see :func:`_fit_logistic`). Default is None.
    :param unpenalized_method: statsmodels fit: ``"fit_regularized"``, Gnocchi's, or
        ``"newton"``. Default is ``"fit_regularized"``.
    :return: Table keyed by ``context`` and ``feature`` (str) with the feature's
        coefficient per standard deviation (``coef``), its standard error (``se``) and
        two-sided Wald p-value (``p_value``), all float64, the number of rows fit
        (``n``) and of mutated rows among them (``n_mutated``), both int32, and whether
        the fit converged (``converged``, bool). Its ``features`` global is the
        features screened, a dict of context to list; a single list in ``ht``'s
        ``features`` global is recorded for each context the rows have, including any
        none of whose rows has a label.
    """
    _check_unpenalized_method(unpenalized_method)
    _check_training_fields(ht, ["label", "context", "x"])
    # Rows missing some features are kept: each feature is fit on the rows where it
    # is defined. With one feature list, a context none of whose rows is used is
    # still listed, so it is counted in the warning.
    used = hl.is_defined(ht.label) & hl.is_defined(ht.context) & hl.is_defined(ht.x)
    features = _check_training_rows(ht, used)
    _check_features_listed_once(features)
    rows = _collect_context_rows(ht.filter(used))
    results, failed = [], []
    for context, context_features in features.items():
        r = rows.get(context)
        for i, feature in enumerate(context_features):
            screened = (
                _screen_feature(r.label, r.x[:, i], max_iter, tol, unpenalized_method)
                if r
                else None
            )
            if screened is None:
                continue
            result, fit_failed = screened
            results.append({"context": context, "feature": feature, **result})
            if fit_failed:
                failed.append(f"{context}|{feature}")
    _log_screen_fits(features, results, failed)

    return hl.Table.parallelize(
        results,
        hl.tstruct(
            context=hl.tstr,
            feature=hl.tstr,
            coef=hl.tfloat64,
            se=hl.tfloat64,
            p_value=hl.tfloat64,
            n=hl.tint32,
            n_mutated=hl.tint32,
            converged=hl.tbool,
        ),
        key=["context", "feature"],
    ).annotate_globals(
        features=hl.literal(features, hl.tdict(hl.tstr, hl.tarray(hl.tstr)))
    )


def _check_features_listed_once(features: Dict[str, List[str]]) -> None:
    """
    Check that no context lists a feature more than once.

    :param features: Features of each context.
    :return: None.
    """
    repeated = {
        c: sorted({f for f in fs if fs.count(f) > 1}) for c, fs in features.items()
    }
    repeated = {c: fs for c, fs in repeated.items() if fs}
    if repeated:
        raise ValueError(
            "These contexts list a feature more than once, which would fit its rows"
            f" twice: {repeated}."
        )


def _screen_feature(
    y: np.ndarray,
    x: np.ndarray,
    max_iter: Optional[int],
    tol: Optional[float],
    unpenalized_method: str,
) -> Optional[Tuple[Dict[str, Any], bool]]:
    """
    Fit the label on one feature, where it is defined, and test its coefficient.

    :param y: 0/1 labels.
    :param x: The feature's values, one per label, NaN where missing.
    :param max_iter: Maximum number of iterations, or None for the fit's default.
    :param tol: Convergence tolerance, or None for the fit's default.
    :param unpenalized_method: statsmodels fit.
    :return: The feature's ``coef``, ``se``, and ``p_value`` (all None if the fit
        raised or didn't converge, since it stopped short of its estimate, and
        ``se`` and ``p_value`` None if the standard error can't be computed), the
        ``n`` rows fit, ``n_mutated``, and ``converged``, with whether the fit
        raised LinAlgError or gave no standard error; or None when those rows have
        one label or the feature doesn't vary.
    """
    # NaN is a missing value here: the defined values are all finite.
    defined = ~np.isnan(x)
    y, x = y[defined], x[defined]
    model = _fit_logistic(
        y,
        x[:, None],
        0.0,
        max_iter,
        tol,
        unpenalized_method,
        check_separation=False,
    )
    if model is None:
        return None
    coef = se = p_value = None
    failed = "error" in model
    if not failed and model["converged"]:
        coef = model["coefs"][0]
        se, p_value = _wald_test(model["result"])
        failed = se is None

    return (
        {
            "coef": coef,
            "se": se,
            "p_value": p_value,
            "n": model["n"],
            "n_mutated": model["n_mutated"],
            "converged": model.get("converged", False),
        },
        failed,
    )


def _log_screen_fits(
    features: Dict[str, List[str]], results: List[Dict[str, Any]], failed: List[str]
) -> None:
    """
    Warn about the screen's (context, feature) pairs with no fit, or no p-value.

    :param features: Features of each context that were to be screened.
    :param results: One row per screen fit, from
        :func:`screen_regional_mutation_rate_features`.
    :param failed: The "context|feature" pairs whose fit raised LinAlgError or gave
        no standard error.
    :return: None.
    """
    fit = {(r["context"], r["feature"]) for r in results}
    no_fit = [f"{c}|{f}" for c, fs in features.items() for f in fs if (c, f) not in fit]
    not_converged = [
        f"{r['context']}|{r['feature']}"
        for r in results
        if not r["converged"] and f"{r['context']}|{r['feature']}" not in failed
    ]
    if no_fit:
        logger.warning(
            "%d of %d (context, feature) pairs have no screen fit, so no row: the"
            " feature has a single value or none in the context's rows, or those rows"
            " all have one label: %s.",
            len(no_fit),
            sum(len(fs) for fs in features.values()),
            ", ".join(sorted(no_fit)),
        )
    if not_converged:
        logger.warning(
            "%d of %d screen fits (one per context and feature) did not converge, so"
            " they have no p-value: %s.",
            len(not_converged),
            len(results),
            ", ".join(sorted(not_converged)),
        )
    if failed:
        logger.warning(
            "%d of %d screen fits (one per context and feature) raised LinAlgError, or"
            " gave no finite standard error (a singular or non-finite Hessian), so they"
            " have no p-value: %s.",
            len(failed),
            len(results),
            ", ".join(sorted(failed)),
        )


def tune_regional_mutation_rate_penalty(
    ht: hl.Table,
    penalties: Iterable[float],
    max_iter: Optional[int] = None,
    tol: Optional[float] = None,
    unpenalized_method: str = "fit_regularized",
) -> hl.Table:
    """
    Get the held-out log loss of regional mutation rate models for each ridge penalty.

    For each penalty, context, and fold, the context's model is fit on the rows
    outside the fold, as :func:`fit_regional_mutation_rate_models` fits it, and scored
    on the rows in it. Rows with a missing fold are only used for fitting. The rows
    are collected to the driver in one pass. The penalty is a total for each context's
    training rows (see :func:`fit_regional_mutation_rate_models`), so the penalty chosen
    from these fits applies as is to the fit on all the rows. Fits that don't converge
    are counted, with their penalties, in a warning and still scored; at a penalty of
    0 that includes fits whose features separate the labels, which the fit checks
    (see :func:`fit_regional_mutation_rate_models`). Contexts and folds
    with no model are logged, saying when that is because there are fewer than two
    folds, as when only one chromosome has features, and so are contexts and folds with
    no held-out rows, which aren't fit. A context and fold whose fit raises numpy's
    LinAlgError (a singular or non-finite Hessian) at any penalty is left out at every
    penalty, with a warning, so each penalty is still scored on the same contexts and
    folds (:func:`_log_tuning_fits`). Feature values must be finite: a NaN or
    infinite value raises an error.

    :param ht: Training Table from
        :func:`prepare_regional_mutation_rate_training_ht`, with a ``fold``.
    :param penalties: Ridge penalties to try, on the summed log loss of each
        context's training rows, each finite and at least 0: a list, numpy array, or
        other iterable. Repeats are tried once.
    :param max_iter: Maximum number of iterations of each fit, or None for the
        default of the fit used (see :func:`_fit_logistic`). Default is None.
    :param tol: Convergence tolerance of each fit, or None for the default of the fit
        used (see :func:`_fit_logistic`). Default is None.
    :param unpenalized_method: statsmodels fit at a penalty of 0:
        ``"fit_regularized"``, Gnocchi's, or ``"newton"``. Default is
        ``"fit_regularized"``.
    :return: Table keyed by ``penalty`` (float64), ``context`` (str), and ``fold``
        (str), with the number of held-out rows with no missing label or feature
        (``n_test``, int64), their summed log loss (``log_loss``, float64), and
        whether the fit converged (``converged``, bool). A
        context and fold with no model (its training rows have only one label, or no
        feature varies) or no held-out rows has no rows, at every penalty alike, so
        each penalty's loss is summed over the same contexts and folds. The Table is
        empty when no held-out rows could be scored.
    """
    # A generator would be used up by the checks, and a numpy array has no truth
    # value.
    penalties = list(penalties)
    _check_penalties(penalties)
    _check_unpenalized_method(unpenalized_method)
    ht, context_features = _complete_training_rows(
        ht, ["label", "context", "fold", "x"]
    )
    rows = _collect_context_rows(ht, with_fold=True)
    folds = sorted({f for r in rows.values() for f in r.fold if f is not None})
    penalties = sorted({float(p) for p in penalties})

    results, no_model, no_test, failed = [], [], [], []
    for context in context_features:
        r = rows.get(context)
        for fold in folds:
            # A row with a missing fold trains every fit and is never held out.
            train = (r.fold != fold) if r else None
            test = (r.fold == fold) if r else None
            # Whether a context has a model in a fold depends only on its training
            # rows, so it is the same at every penalty.
            if r is None or _varying_features(r.label[train], r.x[train]) is None:
                no_model.append((context, fold))
                continue
            if not test.any():
                no_test.append((context, fold))
                continue
            models = {
                penalty: _fit_logistic(
                    r.label[train],
                    r.x[train],
                    penalty,
                    max_iter,
                    tol,
                    unpenalized_method,
                )
                for penalty in penalties
            }
            # A fit that raised at one penalty leaves its context and fold out at
            # every penalty, so each penalty is scored on the same ones.
            errors = [f"{p}: {m['error']}" for p, m in models.items() if "error" in m]
            if errors:
                failed.append(f"{context} ({fold}; {'; '.join(errors)})")
                continue
            for penalty, model in models.items():
                results.append(
                    {
                        "penalty": penalty,
                        "context": context,
                        "fold": fold,
                        "n_test": int(test.sum()),
                        "log_loss": _log_loss(model, r.label[test], r.x[test]),
                        "converged": model["converged"],
                    }
                )
    _log_tuning_fits(folds, no_model, no_test, failed, results)

    return hl.Table.parallelize(
        results,
        hl.tstruct(
            penalty=hl.tfloat64,
            context=hl.tstr,
            fold=hl.tstr,
            n_test=hl.tint64,
            log_loss=hl.tfloat64,
            converged=hl.tbool,
        ),
        key=["penalty", "context", "fold"],
    )


def _log_tuning_fits(
    folds: List[str],
    no_model: List[Tuple[str, str]],
    no_test: List[Tuple[str, str]],
    failed: List[str],
    results: List[Dict[str, Any]],
) -> None:
    """
    Warn about the contexts and folds left out of the tuning, and fits not converged.

    :param folds: Folds of the training rows.
    :param no_model: (context, fold) pairs with no tuning model.
    :param no_test: (context, fold) pairs with no held-out rows.
    :param failed: Contexts and folds with a fit that raised LinAlgError, with the
        errors.
    :param results: One row per tuning fit, from
        :func:`tune_regional_mutation_rate_penalty`.
    :return: None.
    """
    if not folds:
        logger.warning(
            "The training rows have no fold, so no rows are held out to score the"
            " penalties on."
        )
    if no_model:
        # With one fold, a fit trains only on rows with a missing fold, if any.
        reason = (
            f"there is only one fold ({folds[0]}), so their fits train only on rows"
            " with a missing fold"
            if len(folds) == 1
            else "their training rows have one label or no feature varies"
        )
        logger.warning(
            "These contexts and folds have no tuning model, since %s, and are left"
            " out: %s.",
            reason,
            ", ".join(f"{c} ({f})" for c, f in sorted(no_model)),
        )
    if no_test:
        logger.warning(
            "These contexts have no rows in these folds, so nothing is held out to"
            " score them on, and they are left out: %s.",
            ", ".join(f"{c} ({f})" for c, f in sorted(no_test)),
        )
    if failed:
        logger.warning(
            "These contexts and folds have a tuning fit that raised LinAlgError (a"
            " singular or non-finite Hessian), and are left out at every penalty: %s.",
            ", ".join(failed),
        )
    not_converged = [r["penalty"] for r in results if not r["converged"]]
    if not_converged:
        logger.warning(
            "%d of %d tuning models (one per penalty, fold, and context) did not"
            " converge, at penalties %s; they are still scored.",
            len(not_converged),
            len(results),
            sorted(set(not_converged)),
        )


def choose_regional_mutation_rate_penalty(
    ht: hl.Table, default_penalty: float
) -> float:
    """
    Choose the ridge penalty with the lowest held-out log loss.

    The log loss is summed over contexts and folds, so one penalty is chosen for
    every context; on a tie, the smaller penalty is chosen. Every penalty must have
    been scored on the same contexts, folds, and numbers of held-out rows, as
    :func:`tune_regional_mutation_rate_penalty` does, so the summed loss ranks the
    penalties as the mean loss per held-out row does.

    A penalty with a tuning fit that didn't converge isn't chosen, with a warning:
    that fit was scored wherever its steps stopped. At a penalty of 0 that includes
    fits whose features separate the labels, which the fit marks not converged (see
    :func:`fit_regional_mutation_rate_models`), so a penalty of 0 isn't chosen when
    a context's features separate its labels. The whole penalty is skipped, not just
    that context and fold: the final fit of that context at that penalty would likely
    not converge either, so :func:`regional_mutation_rate_expr` would skip its model
    by default, and leaving out only that context and fold would let the others
    choose such a penalty for it. If every penalty has one, they are all compared,
    with a warning (:func:`_penalties_to_compare`). A warning is also logged when
    the chosen penalty is at either end of those compared, since the best one may
    then lie outside them (except below a penalty of 0); a skipped penalty beyond it
    doesn't count.

    Each tuning fit is on the rows outside its fold, about half of them with two
    folds. The penalty is a total for each context's training rows (see
    :func:`fit_regional_mutation_rate_models`), so the chosen penalty applies as is
    to the fit on all the rows.

    Each penalty must have one row per context and fold, with a log loss: a repeated
    row, e.g. from joining two tuning runs that share a penalty, or a missing log
    loss raises an error, since it would add to or leave out of that penalty's sum
    (:func:`_check_tuning_rows`).

    :param ht: Held-out log loss per penalty, with whether each fit converged
        (:func:`tune_regional_mutation_rate_penalty`).
    :param default_penalty: Penalty returned, as a float, with a warning, when ``ht``
        is empty; finite and at least 0.
    :return: Chosen ridge penalty, on the summed log loss of each context's rows.
    """
    _check_penalties([default_penalty])
    rows = ht.aggregate(
        hl.agg.group_by(
            ht.penalty,
            hl.struct(
                log_loss=hl.agg.sum(ht.log_loss),
                scored=hl.agg.collect_as_set(
                    hl.struct(context=ht.context, fold=ht.fold, n_test=ht.n_test)
                ),
                n_rows=hl.agg.count(),
                n_missing_loss=hl.agg.count_where(hl.is_missing(ht.log_loss)),
                n_not_converged=hl.agg.count_where(~ht.converged),
            ),
        )
    )
    if not rows:
        logger.warning(
            "No held-out rows to score the ridge penalties on; using %s.",
            default_penalty,
        )
        return float(default_penalty)

    _check_tuning_rows(rows)
    compared = _penalties_to_compare(rows)
    loss = {p: rows[p].log_loss for p in compared}
    # A skipped penalty's loss may not be finite, e.g. from a fitted probability of
    # 0 or 1, so only the penalties compared are checked.
    not_finite = [p for p in compared if not np.isfinite(loss[p])]
    if not_finite:
        raise ValueError(f"The held-out log loss isn't finite at {not_finite}.")
    # min keeps the first of tied penalties, so the smallest.
    penalty = min(compared, key=lambda p: loss[p])
    # Nothing lies below a penalty of 0.
    if len(compared) > 1 and (penalty == compared[-1] or 0 < penalty == compared[0]):
        logger.warning(
            "The chosen ridge penalty %s is at the end of those compared (%s).",
            penalty,
            compared,
        )

    return penalty


def _check_tuning_rows(rows: Dict[float, hl.Struct]) -> None:
    """
    Check that every penalty was scored once on the same rows, with a log loss.

    :param rows: Per penalty, its summed ``log_loss``, the ``scored`` (context, fold,
        n_test) structs, ``n_rows``, and ``n_missing_loss``.
    :return: None.
    """
    tried = sorted(rows)
    # The scored set holds each (context, fold, n_test) once, so a repeated row
    # would pass the comparison below while adding to its penalty's sum.
    repeated = [
        p
        for p in tried
        if rows[p].n_rows != len({(s.context, s.fold) for s in rows[p].scored})
    ]
    if repeated:
        raise ValueError(
            "These ridge penalties have more than one row for a context and fold,"
            f" which would add to their summed loss: {repeated}."
        )
    # hl.agg.sum skips a missing value, so a missing log loss would leave its row
    # out of the sum.
    missing = [p for p in tried if rows[p].n_missing_loss]
    if missing:
        raise ValueError(f"These ridge penalties have a missing log loss: {missing}.")
    if any(rows[p].scored != rows[tried[0]].scored for p in tried):
        raise ValueError(
            "The ridge penalties weren't all scored on the same contexts, folds, and"
            " numbers of held-out rows, so their summed losses can't be compared."
        )


def _penalties_to_compare(rows: Dict[float, hl.Struct]) -> List[float]:
    """
    Get the penalties whose tuning fits all converged, or every penalty if none.

    A fit that didn't converge was scored wherever its steps stopped. The penalties
    with one are logged in a warning.

    :param rows: Per penalty, its ``n_not_converged`` tuning fits.
    :return: The penalties to compare, in increasing order.
    """
    tried = sorted(rows)
    not_converged = {
        p: rows[p].n_not_converged for p in tried if rows[p].n_not_converged
    }
    compared = [p for p in tried if p not in not_converged] or tried
    if not_converged:
        logger.warning(
            "These ridge penalties have tuning fits that didn't converge (penalty:"
            " number of fits): %s; %s.",
            not_converged,
            (
                "they aren't chosen"
                if len(compared) < len(tried)
                else "every penalty has one, so they are all compared"
            ),
        )

    return compared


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
