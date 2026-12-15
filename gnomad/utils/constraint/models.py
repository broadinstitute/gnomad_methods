"""Functions to build and apply the plateau and coverage models."""

import logging
from typing import Any, Dict, List, Optional, Tuple, Union

import hail as hl
import numpy as np
import scipy.optimize
from scipy.special import expit, logit, xlogy  # pylint: disable=no-name-in-module

from gnomad.utils.constraint.constants import COVERAGE_CUTOFF, PLATEAU_MODEL_FORMS
from gnomad.utils.constraint.context import annotate_mutation_type
from gnomad.utils.constraint.counts import _build_sum_agg_struct

logging.basicConfig(
    format="%(asctime)s (%(name)s %(lineno)s): %(message)s",
    datefmt="%m/%d/%Y %I:%M:%S %p",
)
logger = logging.getLogger("constraint_utils")
logger.setLevel(logging.INFO)

_EXPONENTIAL_PLATEAU_STARTING_POINTS = tuple(
    (c, 0.9, k_mean_mu) for c in (0.02, 0.2) for k_mean_mu in (0.1, 1.0, 10.0)
)
"""
Starting points of the exponential plateau model fit.

Each is ``(c, c0 / (1 - c), k * mean_mu)``, where ``mean_mu`` is the mean mutation
rate over possible variants, so the starting points don't depend on the units of the
mutation rate. They pair two values of ``c`` with ``k * mean_mu`` of 0.1, 1, and 10.
``k * mean_mu`` is smaller for smaller cohorts, such as downsamplings, but the fit
moves far from its starting points, and the best of the six fits is kept.
"""

_EXPONENTIAL_PLATEAU_MODEL_TYPE = hl.tstruct(
    c=hl.tfloat64, c0=hl.tfloat64, k=hl.tfloat64
)
"""Type of an exponential plateau model, ``1 - c - c0 * exp(-k * mu)``."""


def calibration_model_group_expr(
    exomes_coverage_expr: hl.expr.Int32Expression,
    cpg_expr: hl.expr.BooleanExpression,
    low_cov_cutoff: Optional[int] = None,
    high_cov_cutoff: int = COVERAGE_CUTOFF,
    upper_cov_cutoff: Optional[int] = None,
    skip_coverage_model: bool = False,
    additional_grouping_exprs: Optional[Dict[str, hl.expr.StringExpression]] = None,
    cpg_in_high_only: bool = False,
) -> hl.expr.StructExpression:
    """
    Get the calibration model grouping annotation for a variant.

    The calibration model expression is a struct with the following fields:

        - high_or_low_coverage: Whether the variant belongs to the high or low coverage
          calibration model. The variant is assigned to the high coverage model if the
          exome coverage is greater than or equal to 'high_cov_cutoff' and less than or
          equal to 'upper_cov_cutoff' (if provided). The variant is assigned to the low
          coverage model if `skip_coverage_model` is False and the exome coverage is
          greater than 'low_cov_cutoff' (if provided) and less than 'high_cov_cutoff'.
        - model_group: Struct of the fields the models are grouped by:

            - cpg: Whether the variant is a CpG (`cpg_expr`).
            - Any fields in `additional_grouping_exprs` (e.g. ``genomic_region``).

    The expression is missing for variants that belong to neither model.

    :param exomes_coverage_expr: Exome coverage expression.
    :param cpg_expr: CpG expression.
    :param low_cov_cutoff: Low coverage cutoff. Default is None.
    :param high_cov_cutoff: High coverage cutoff. Default is COVERAGE_CUTOFF.
    :param upper_cov_cutoff: Upper coverage cutoff. Default is None.
    :param skip_coverage_model: Whether to skip the coverage model. Default is False.
    :param additional_grouping_exprs: Optional Dictionary of additional expressions to
        group by. Default is None.
    :param cpg_in_high_only: Whether to only include `cpg_expr` in the model grouping
        for the high coverage model. Default is False.
    :return: StructExpression with ``high_or_low_coverage`` and ``model_group``
        fields.
    """
    high_cov_expr = exomes_coverage_expr >= high_cov_cutoff
    if upper_cov_cutoff is not None:
        high_cov_expr &= exomes_coverage_expr <= upper_cov_cutoff

    # Sites above `upper_cov_cutoff` fail the high coverage check, so the upper bound
    # on low coverage keeps them out of both models.
    low_cov_expr = hl.bool(False) if skip_coverage_model else hl.bool(True)
    low_cov_expr &= exomes_coverage_expr < high_cov_cutoff
    if low_cov_cutoff is not None:
        low_cov_expr &= exomes_coverage_expr > low_cov_cutoff

    # Define whether the variant should be included in the high or low coverage model.
    model_expr = (
        hl.case().when(high_cov_expr, "high").when(low_cov_expr, "low").or_missing()
    )

    cpg_expr = (
        hl.or_missing(model_expr == "high", cpg_expr) if cpg_in_high_only else cpg_expr
    )
    return hl.or_missing(
        hl.is_defined(model_expr),
        hl.struct(
            high_or_low_coverage=model_expr,
            model_group=hl.struct(
                cpg=cpg_expr,
                **(additional_grouping_exprs or {}),
            ),
        ),
    )


def build_models(
    ht: hl.Table,
    coverage_expr: hl.expr.Int32Expression,
    weighted: bool = False,
    keys: Tuple[str, ...] = (
        "context",
        "ref",
        "alt",
        "methylation_level",
    ),
    model_group_expr: Optional[hl.expr.StructExpression] = None,
    high_cov_definition: int = COVERAGE_CUTOFF,
    upper_cov_cutoff: Optional[int] = None,
    skip_coverage_model: bool = False,
    log10_coverage: bool = True,
    additional_grouping: Tuple[str, ...] = (),
    plateau_model_form: str = "linear",
) -> Tuple[Optional[hl.expr.ArrayNumericExpression], hl.expr.DictExpression]:
    """
    Build coverage and plateau models.

    This function builds models (plateau_models) to calibrate mutation rate estimates
    against the proportion observed of each substitution, context, and methylation
    level in `ht`, one per model group (``model_group`` of ``model_group_expr``) and
    frequency entry.

    With the default grouping, two plateau models are fit, one for CpG transitions,
    and one for the remainder of sites (transversions and non CpG transitions).

    The plateau models only consider high coverage sites, or sites above a median
    coverage of `high_cov_definition` and median coverage below `upper_cov_cutoff`.

    Plateau model: adjusts proportion of expected variation based on location in the
    genome and CpG status.

    The x and y of the plateau models:
        - x: `mu_snp` - mutation rate
        - y: proportion observed ('observed_variants' / 'possible_variants')

    ``plateau_model_form`` sets the form of the plateau models:

        - "linear": a linear regression of y on x, ``[intercept, slope]``.
        - "exponential": ``1 - c - c0 * exp(-k * x)``, a struct of ``c``, ``c0``, and
          ``k``, fit to the counts by binomial maximum likelihood on the driver. It
          levels off at high mutation rates, where a line keeps rising, so one model
          can fit CpG and non-CpG sites: leave ``cpg`` out of ``model_group`` for that.

    This function also builds models (coverage models) to calibrate the proportion of
    expected variation at low coverage sites (sites below `high_cov_definition`).

    The coverage models are built by creating a scaling factor across all high coverage
    sites, applying this ratio to the low coverage sites, and running a linear
    regression.

    Coverage model: corrects proportion of expected variation at low coverage sites.
    Low coverage sites are defined as sites with median coverage < `high_cov_definition`.

    The x and y of the coverage model:

        - x: groupings of exome coverage at low coverage sites (log10 transformed if
          requested)
        - y: sum('observed_variants') / (``high_coverage_scale_factor`` *
          sum('possible_variants' * 'mu_snp')) at low coverage sites

    ``high_coverage_scale_factor`` = sum('observed_variants') /
    sum('possible_variants' * 'mu_snp') at high coverage sites

    .. note::

        This function expects that the input Table (`ht`) contains only high quality
        synonymous variants below 0.1% frequency.

    The following fields are expected in `ht`:

        - context: trinucleotide genomic context.
        - ref: the reference allele.
        - alt: the alternate allele.
        - methylation_level: methylation level.
        - mu_snp: mutation rate.
        - cpg: whether the variant is a CpG.
        - observed_variants: the number of observed variants in the dataset for each
          variant. Note that the term "variant" here refers to a specific substitution,
          context, methylation level, and coverage combination.
        - possible_variants: the number of possible variants in the dataset for each
          variant.

    :param ht: Input Table.
    :param coverage_expr: Expression that defines the coverage metric.
    :param weighted: Whether to weight the linear plateau models by
        'possible_variants'. The exponential fit already weighs each point by its
        possible variants, so it can't be combined with "exponential". Default is
        False.
    :param keys: Annotations used to group observed and possible variant counts.
        Default is ("context", "ref", "alt", "methylation_level").
    :param model_group_expr: Expression with ``high_or_low_coverage`` and
        ``model_group`` annotations to group variants into high or low coverage models.
        If ``model_group`` includes a ``genomic_region`` field, the coverage model is
        built only on sites where it is "autosome_or_par"; otherwise all sites are
        used. If not provided, the ``calibration_model_group_expr`` function is used to
        define the grouping, which does not include ``genomic_region``.
    :param high_cov_definition: Coverage threshold for high/low classification.
        Sites with coverage above this cutoff are considered well covered. Default is
        ``COVERAGE_CUTOFF``.
    :param upper_cov_cutoff: Upper coverage cutoff. Sites with coverage above this
        cutoff are excluded from the high coverage Table. Default is None.
    :param skip_coverage_model: Whether to skip generating the coverage model. If set
        to True, None is returned instead of the coverage model. Default is False.
    :param log10_coverage: Whether to convert coverage sites with log10 when building
        the coverage model. Default is True.
    :param additional_grouping: Additional annotations to group by before
        counting the observed and possible variants. Default is ().
    :param plateau_model_form: Form of the plateau models, one of
        ``PLATEAU_MODEL_FORMS``: "linear" or "exponential". Default is "linear".
    :return: Tuple of (coverage model, plateau models). The coverage model is an
        ``[intercept, slope]`` ArrayNumericExpression, or None when
        ``skip_coverage_model`` is True; it is the same for both plateau model forms.
        The plateau models are a DictExpression of each model group's model, or an
        array of them, one per frequency entry, when the counts are arrays.
    """
    if plateau_model_form not in PLATEAU_MODEL_FORMS:
        raise ValueError(
            f"plateau_model_form must be one of {PLATEAU_MODEL_FORMS}, not"
            f" {plateau_model_form!r}."
        )
    if weighted and plateau_model_form == "exponential":
        raise ValueError(
            "weighted applies only to the linear plateau models: the exponential fit"
            " already weighs each point by its possible variants."
        )

    if model_group_expr is None:
        # Define whether the variant should be included in the high or low coverage
        # model.
        model_group_expr = calibration_model_group_expr(
            coverage_expr,
            ht.cpg,
            low_cov_cutoff=0,
            high_cov_cutoff=high_cov_definition,
            upper_cov_cutoff=upper_cov_cutoff,
            skip_coverage_model=skip_coverage_model,
            cpg_in_high_only=True,
        )

    grouping = keys + additional_grouping
    mu_type_fields = ("cpg", "transition", "mutation_type", "mutation_type_model")
    # all() accepts a generator expression directly (no list needed) and
    # short-circuits on the first False.
    has_mu_type = all(x in ht.row for x in mu_type_fields)
    grouping += mu_type_fields if has_mu_type else ()

    grouping_exprs = {"build_model": model_group_expr}
    if not skip_coverage_model:
        grouping_exprs["exomes_coverage"] = hl.or_missing(
            model_group_expr.high_or_low_coverage == "low", coverage_expr
        )

    # Collapse per-site rows into one row per (context, ref, alt,
    # methylation_level, …) group with summed observed/possible counts.
    # model_group_expr and (optionally) exomes_coverage are carried along so
    # that plateau and coverage models can be built on the grouped table.
    # mu_snp is identical for all rows within a group so grabbing one value suffices.
    ht = (
        ht.group_by(*grouping, **grouping_exprs)
        .aggregate(
            mu_snp=hl.agg.take(ht.mu_snp, 1)[0],
            **_build_sum_agg_struct(
                fields_to_sum=["observed_variants", "possible_variants"], t=ht
            ),
        )
        .key_by(*keys)
    )

    if not has_mu_type:
        ht = annotate_mutation_type(ht)

    # Build plateau models.
    is_high_expr = ht.build_model.high_or_low_coverage == "high"
    if plateau_model_form == "linear":
        plateau_agg_expr = build_plateau_models(
            ht.mu_snp,
            ht.observed_variants,
            ht.possible_variants,
            model_group_expr=ht.build_model.model_group,
            weighted=weighted,
        )
    else:
        # The exponential models are fit on the driver, so collect each model
        # group's points.
        plateau_agg_expr = hl.agg.group_by(
            ht.build_model.model_group,
            hl.agg.collect(
                hl.struct(
                    mu_snp=ht.mu_snp,
                    observed_variants=ht.observed_variants,
                    possible_variants=ht.possible_variants,
                )
            ),
        )
    agg_expr = {"plateau": hl.agg.filter(is_high_expr, plateau_agg_expr)}

    if not skip_coverage_model:
        # The coverage model is only built using the full dataset observed variants
        # so use the first element if the observed_variants is an array.
        obs_is_array = isinstance(ht.observed_variants, hl.expr.ArrayExpression)
        obs_expr = ht.observed_variants[0] if obs_is_array else ht.observed_variants

        # Restrict the coverage model to autosome/PAR sites when the model grouping
        # includes a genomic region, otherwise use all sites.
        model_group = ht.build_model.model_group
        autosome_or_par_expr = (
            model_group.genomic_region == "autosome_or_par"
            if "genomic_region" in model_group
            else hl.bool(True)
        )

        # Create a metric that represents the relative mutability of the exome calculated
        # on high coverage sites and will be used as scaling factor when building the
        # coverage model.
        agg_expr["high_coverage_scale_factor"] = hl.agg.filter(
            is_high_expr & autosome_or_par_expr,
            hl.agg.sum(obs_expr) / hl.agg.sum(ht.possible_variants * ht.mu_snp),
        )

        # Get the observed variant count and mu_snp for low coverage sites.
        agg_expr["coverage"] = hl.agg.filter(
            (ht.build_model.high_or_low_coverage == "low") & autosome_or_par_expr,
            hl.agg.group_by(
                ht.exomes_coverage,
                hl.struct(
                    obs=hl.agg.sum(obs_expr),
                    mu_snp=hl.agg.sum(ht.possible_variants * ht.mu_snp),
                ),
            ),
        )

    models = ht.aggregate(hl.struct(**agg_expr), _localize=False)
    plateau_models = models.plateau
    if plateau_model_form == "exponential":
        # Evaluate the aggregation once: fit the plateau models from its points, and
        # build the coverage model from its value rather than aggregating again.
        local_models = hl.eval(models)
        plateau_models = _fit_exponential_plateau_models(
            local_models.plateau,
            models.dtype["plateau"].key_type,
            array_counts=any(
                isinstance(expr, hl.expr.ArrayExpression)
                for expr in (ht.observed_variants, ht.possible_variants)
            ),
        )
        models = hl.literal(local_models, dtype=models.dtype)

    # Build coverage model.
    coverage_model = None
    if not skip_coverage_model:
        coverage_model = models.coverage.map_values(
            lambda x: x.annotate(
                low_coverage_oe=x.obs / (models.high_coverage_scale_factor * x.mu_snp)
            )
        )

        # TODO: consider weighting here as well.
        coverage_model = (
            coverage_model.items()
            .aggregate(
                lambda x: build_coverage_model(
                    x[1].low_coverage_oe, x[0], log10_coverage=log10_coverage
                )
            )
            .beta
        )

    return coverage_model, plateau_models


def build_plateau_models(
    mu_snp_expr: hl.expr.Float64Expression,
    observed_variants_expr: Union[hl.expr.ArrayExpression, hl.expr.Int64Expression],
    possible_variants_expr: Union[hl.expr.ArrayExpression, hl.expr.Int64Expression],
    weighted: bool = False,
    cpg_expr: Optional[hl.expr.BooleanExpression] = None,
    model_group_expr: Optional[hl.expr.StructExpression] = None,
) -> Union[hl.expr.DictExpression, hl.expr.ArrayExpression, hl.expr.StructExpression]:
    """
    Build plateau models to calibrate mutation rate against proportion observed.

    Fits a linear regression of ``observed_variants_expr / possible_variants_expr``
    on ``mu_snp_expr``. When either observed or possible expressions are arrays
    (e.g., one model per downsampling), the regression is applied element-wise
    via ``hl.agg.array_agg``.

    When ``model_group_expr`` or ``cpg_expr`` is provided, the result is a
    ``DictExpression`` keyed by the grouping struct. Otherwise the result is the
    regression beta directly.

    These are the linear plateau models; ``build_models`` with
    ``plateau_model_form="exponential"`` fits the exponential ones.

    :param mu_snp_expr: Mutation rate expression.
    :param observed_variants_expr: Observed variant counts (scalar or array).
    :param possible_variants_expr: Possible variant counts (scalar or array).
    :param weighted: If True, use weighted least squares with
        ``possible_variants_expr`` as weights. Default is False.
    :param cpg_expr: Boolean expression indicating CpG sites. When provided,
        adds a ``cpg`` field to the grouping struct.
    :param model_group_expr: Struct expression to group by in the aggregation.
    :return: Regression betas, optionally grouped by ``model_group_expr``
        (and/or ``cpg_expr``).
    """
    obs_is_array = isinstance(observed_variants_expr, hl.expr.ArrayExpression)
    pos_is_array = isinstance(possible_variants_expr, hl.expr.ArrayExpression)

    def _linreg(
        o: hl.expr.NumericExpression,
        p: hl.expr.NumericExpression,
    ) -> hl.expr.StructExpression:
        """
        Run linear regression of observed/possible on mutation rate.

        :param o: Observed variant count expression.
        :param p: Possible variant count expression.
        :return: Regression beta coefficients.
        """
        return hl.agg.linreg(
            o / p, [1, mu_snp_expr], weight=p if weighted else None
        ).beta

    if obs_is_array and pos_is_array:
        agg_expr = hl.agg.array_agg(
            lambda x: _linreg(*x),
            hl.zip(observed_variants_expr, possible_variants_expr),
        )
    elif obs_is_array:
        agg_expr = hl.agg.array_agg(
            lambda x: _linreg(x, possible_variants_expr), observed_variants_expr
        )
    elif pos_is_array:
        agg_expr = hl.agg.array_agg(
            lambda x: _linreg(observed_variants_expr, x), possible_variants_expr
        )
    else:
        agg_expr = _linreg(observed_variants_expr, possible_variants_expr)

    if model_group_expr is None and cpg_expr is None:
        return agg_expr

    model_group_expr = model_group_expr or hl.struct()
    if cpg_expr is not None:
        model_group_expr = model_group_expr.annotate(cpg=cpg_expr)

    return hl.agg.group_by(model_group_expr, agg_expr)


def _fit_exponential_plateau_model(
    mu: np.ndarray,
    possible_variants: np.ndarray,
    observed_variants: np.ndarray,
    weighted: bool = True,
    starting_points: Tuple[
        Tuple[float, float, float], ...
    ] = _EXPONENTIAL_PLATEAU_STARTING_POINTS,
) -> Dict[str, Any]:
    """
    Fit the exponential plateau model to the observed and possible counts of each mutation rate.

    The model gives the probability that a possible variant of mutation rate ``mu`` is
    observed as ``1 - c - c0 * exp(-k * mu)``. It rises with ``mu`` and levels off at
    ``1 - c``, below 1, where a straight line would keep rising, and it is
    ``1 - c - c0`` at a ``mu`` of 0. If the number of times a variant arose is Poisson
    with mean ``k * mu``, the probability that it arose at least once is
    ``1 - exp(-k * mu)``.

    The fit maximizes the binomial log-likelihood of the observed counts. With
    ``weighted``, that is the likelihood of all the possible variants, so each point
    counts by its number of possible variants; otherwise each point's log-likelihood
    is divided by its possible variants, so every point counts the same. The
    parameters are kept to ``0 < c < 1``, ``0 <= c0 <= 1 - c``, and ``k > 0`` by
    fitting ``t`` in ``c = expit(t[0])``, ``c0 = (1 - c) * sin(t[1]) ** 2``, and
    ``k = exp(t[2])``; the sine reaches ``c0 = 1 - c``, a probability of 0 at a
    ``mu`` of 0. Nelder-Mead runs from each starting point on ``mu`` divided by its
    mean over possible variants, so the fit doesn't depend on the units of ``mu``,
    and the best fit is kept.

    With no observed variants, the model is 0 at every ``mu``: ``c = 1``, ``c0 = 0``,
    and ``k = 0``, as a line fit to zeros is ``[0, 0]``.

    :param mu: Mutation rate of each point, e.g. each context, substitution, and
        methylation level. A rate of 0 is allowed (the model gives ``1 - c - c0``
        there), but some point with possible variants must have a positive rate.
    :param possible_variants: Number of possible variants of each point.
    :param observed_variants: Number of observed variants of each point.
    :param weighted: Whether to weight each point by its possible variants. Default is
        True.
    :param starting_points: Starting points as ``(c, c0 / (1 - c), k * mean_mu)``,
        where ``mean_mu`` is the mean of ``mu`` over possible variants. Default is
        ``_EXPONENTIAL_PLATEAU_STARTING_POINTS``.
    :return: Dictionary with the fitted ``c``, ``c0``, and ``k`` (per unit of ``mu``),
        and ``converged``, whether Nelder-Mead converged from the best starting point.
    """
    mu, n, o = (
        np.asarray(x, dtype=np.float64)
        for x in (mu, possible_variants, observed_variants)
    )
    if mu.ndim != 1 or not mu.shape == n.shape == o.shape:
        raise ValueError(
            "mu, possible_variants, and observed_variants must be 1-D arrays of the"
            " same length."
        )
    if not np.all(np.isfinite(mu) & (mu >= 0)):
        raise ValueError("mu must be finite and not negative.")
    if not np.all((o >= 0) & (o <= n)):
        raise ValueError("observed_variants must be between 0 and possible_variants.")

    # Points with no possible variants have none observed either, so they add nothing
    # to the likelihood or the mean of mu.
    if o.sum() == 0:
        return {"c": 1.0, "c0": 0.0, "k": 0.0, "converged": True}

    mean_mu = np.average(mu, weights=n)
    if mean_mu == 0:
        raise ValueError("mu must be positive at some point with possible variants.")
    x = mu / mean_mu
    # Weighted, each point's log-likelihood counts in full, which gives the likelihood
    # of all the possible variants. Unweighted, it's divided by the point's possible
    # variants, so every point counts the same.
    scale = np.ones_like(n) if weighted else 1 / np.maximum(n, 1)
    total = (scale * n).sum()

    def _neg_log_likelihood(t: np.ndarray) -> float:
        """
        Return the mean negative binomial log-likelihood.

        :param t: Transformed parameters.
        :return: Negative log-likelihood divided by the total weight of the points.
        """
        c = expit(t[0])
        c0_share = np.sin(t[1]) ** 2
        k = np.exp(t[2])
        # The probability observed, with expm1 so it stays exact when k * x is small,
        # and its complement computed directly.
        p = (1 - c) * ((1 - c0_share) - c0_share * np.expm1(-k * x))
        q = c + (1 - c) * c0_share * np.exp(-k * x)
        log_likelihood = xlogy(o, p) + xlogy(n - o, q)
        return -(scale * log_likelihood).sum() / total

    fits = []
    for c_start, c0_share_start, k_mean_mu_start in starting_points:
        t_start = np.array(
            [
                logit(c_start),
                np.arcsin(np.sqrt(c0_share_start)),
                np.log(k_mean_mu_start),
            ]
        )
        fits.append(
            scipy.optimize.minimize(
                _neg_log_likelihood,
                t_start,
                method="Nelder-Mead",
                options={
                    # A simplex 0.5 wide, so a start can move across orders of
                    # magnitude of k.
                    "initial_simplex": np.vstack([t_start, t_start + 0.5 * np.eye(3)]),
                    "xatol": 1e-8,
                    "fatol": 1e-12,
                    "maxiter": 10000,
                    "maxfev": 20000,
                },
            )
        )
    best = min(fits, key=lambda fit: fit.fun)

    c = float(expit(best.x[0]))
    return {
        "c": c,
        "c0": (1 - c) * float(np.sin(best.x[1]) ** 2),
        "k": float(np.exp(best.x[2]) / mean_mu),
        "converged": bool(best.success),
    }


def _fit_exponential_plateau_models(
    points: Dict[hl.Struct, List[hl.Struct]],
    model_group_type: hl.tstruct,
    array_counts: bool,
) -> hl.expr.DictExpression:
    """
    Fit the exponential plateau model of each model group and frequency entry.

    :param points: Each model group's points, structs of ``mu_snp``,
        ``observed_variants``, and ``possible_variants``. The counts are single counts
        or, when ``array_counts`` is True, arrays with one per frequency entry (a
        single count then serves every entry).
    :param model_group_type: Type of the model groups.
    :param array_counts: Whether ``observed_variants`` or ``possible_variants`` is an
        array, so that each model group gets an array of models, one per frequency
        entry.
    :return: DictExpression of each model group's model, a struct of ``c``, ``c0``,
        and ``k``, or an array of them when ``array_counts`` is True.
    """
    models = {}
    for group, group_points in points.items():
        mu = np.array([point.mu_snp for point in group_points], dtype=np.float64)
        counts = []
        for field in ("observed_variants", "possible_variants"):
            values = np.array(
                [point[field] for point in group_points], dtype=np.float64
            )
            # One column per frequency entry.
            counts.append(values if values.ndim == 2 else values[:, np.newaxis])
        observed, possible = np.broadcast_arrays(*counts)

        group_models = []
        for entry in range(observed.shape[1]):
            fit = _fit_exponential_plateau_model(
                mu, possible[:, entry], observed[:, entry]
            )
            if not fit["converged"]:
                logger.warning(
                    "The exponential plateau model of %s, frequency entry %d, didn't"
                    " converge; the fit with the highest likelihood is kept.",
                    group,
                    entry,
                )
            group_models.append(hl.Struct(c=fit["c"], c0=fit["c0"], k=fit["k"]))
        models[group] = group_models if array_counts else group_models[0]

    model_type = _EXPONENTIAL_PLATEAU_MODEL_TYPE
    if array_counts:
        model_type = hl.tarray(model_type)
    return hl.literal(models, dtype=hl.tdict(model_group_type, model_type))


def build_coverage_model(
    low_coverage_oe_expr: hl.expr.Float64Expression,
    coverage_expr: hl.expr.Float64Expression,
    log10_coverage: bool = False,
) -> hl.expr.StructExpression:
    """
    Build coverage model.

    This function uses linear regression to build a model of coverage to correct
    proportion of expected variation at low coverage sites.

    The x and y of the coverage model:

        - x: `coverage_expr`
        - y: `low_coverage_oe_expr`

    :param low_coverage_oe_expr: The Float64Expression of observed:expected ratio
        for a given coverage level.
    :param coverage_expr: The Float64Expression of the coverage expression.
    :param log10_coverage: Whether to convert coverage sites by log10 when building the
        coverage model. Default is False.
    :return: StructExpression with intercept and slope of the model.
    """
    if log10_coverage:
        logger.info(
            "Converting coverage sites by log10 when building the coverage model."
        )
        coverage_expr = hl.log10(coverage_expr)

    return hl.agg.linreg(low_coverage_oe_expr, [1, coverage_expr])


def apply_plateau_models(
    mu_expr: hl.Float64Expression,
    plateau_models_expr: Union[hl.ArrayExpression, hl.StructExpression],
) -> Union[hl.ArrayExpression, hl.Float64Expression]:
    """
    Compute the predicted probability observed.

    The predicted probability observed is computed as the mutation rate adjusted by the
    plateau model, in either form ``build_models`` fits, read from the model's type: a
    linear model, ``[intercept, slope]``, gives ``intercept + slope * mu``, and an
    exponential model, a struct of ``c``, ``c0``, and ``k``, gives
    ``1 - c - c0 * exp(-k * mu)``.

    :param mu_expr: Mutation rate expression.
    :param plateau_models_expr: This can be either a single plateau model, linear (an
        array where the first element is the intercept and the second element is the
        slope) or exponential (a struct of float64 ``c``, ``c0``, and ``k``), or an
        array of plateau models.
    :return: Float64Expression of the predicted probability observed, or an
        ArrayExpression of them when ``plateau_models_expr`` is an array of models.
    """

    def _apply_model(plateau_model: hl.ArrayExpression) -> hl.Float64Expression:
        """
        Apply the plateau model to the mutation rate expression.

        :param plateau_model: ArrayExpression of the plateau model.
        :return: Float64Expression of the predicted probability observed.
        """
        slope = plateau_model[1]
        intercept = plateau_model[0]
        ppo_expr = mu_expr * slope + intercept

        return ppo_expr

    def _apply_exponential_model(
        plateau_model: hl.StructExpression,
    ) -> hl.Float64Expression:
        """
        Apply the exponential plateau model to the mutation rate expression.

        :param plateau_model: StructExpression of the plateau model.
        :return: Float64Expression of the predicted probability observed.
        """
        return (
            1 - plateau_model.c - plateau_model.c0 * hl.exp(-plateau_model.k * mu_expr)
        )

    model_type = plateau_models_expr.dtype
    if model_type == _EXPONENTIAL_PLATEAU_MODEL_TYPE:
        return _apply_exponential_model(plateau_models_expr)
    if model_type == hl.tarray(_EXPONENTIAL_PLATEAU_MODEL_TYPE):
        return plateau_models_expr.map(_apply_exponential_model)
    if not isinstance(model_type, hl.tarray) or isinstance(
        model_type.element_type, hl.tstruct
    ):
        raise ValueError(
            "A plateau model must be [intercept, slope] or a struct of float64 c, c0,"
            f" and k, or an array of them, not {model_type}."
        )

    if plateau_models_expr.dtype.element_type == hl.tarray(hl.tfloat64):
        return plateau_models_expr.map(lambda x: _apply_model(x))

    return _apply_model(plateau_models_expr)


def coverage_correction_expr(
    coverage_expr: hl.Float64Expression,
    coverage_model: Union[Tuple[float, float], hl.expr.ArrayNumericExpression],
    low_coverage_expr: Optional[hl.BooleanExpression] = None,
    coverage_cutoff: Optional[int] = None,
    log10_coverage: bool = False,
    max_coverage_correction: Optional[float] = None,
) -> hl.Float64Expression:
    """
    Compute the coverage correction expression.

    .. note::

        One and only one of `low_coverage_expr` or `coverage_cutoff` must be specified.

    The coverage correction expression is computed as follows:

        - If the coverage is 0, the coverage correction is 0.
        - If the low coverage expression (`low_coverage_expr`) is True, or the
          coverage (`coverage_expr`) is below the coverage cutoff (`coverage_cutoff`),
          the coverage model is applied to the coverage, and capped at
          `max_coverage_correction` if it is set.
        - Otherwise, the coverage correction is 1.

    :param coverage_expr: Float64Expression of the coverage.
    :param coverage_model: Coverage model as ``[intercept, slope]``, either a tuple of
        floats or an ArrayNumericExpression (as returned by ``build_models``).
    :param low_coverage_expr: Optional BooleanExpression indicating whether the site is
        a low coverage site, and the coverage model should be applied. Default is None.
    :param coverage_cutoff: Optional coverage cutoff. If specified, the coverage model
        is applied to sites with coverage below this cutoff. Default is None.
    :param log10_coverage: Whether to convert coverage sites by log10 when applying the
        coverage model. Default is False.
    :param max_coverage_correction: Optional upper bound on the correction the
        coverage model gives. For example, 1 keeps a low coverage site from getting
        more expected variants than a high coverage site, which a linear model can
        give just below the cutoff. Default is None (no bound).
    :return: Float64Expression of the coverage correction.
    """
    if low_coverage_expr is None and coverage_cutoff is None:
        raise ValueError(
            "Either 'low_coverage_expr' or 'coverage_cutoff' must be specified!"
        )
    if low_coverage_expr is not None and coverage_cutoff is not None:
        raise ValueError(
            "Only one of 'low_coverage_expr' or 'coverage_cutoff' can be specified!"
        )

    if coverage_cutoff is not None:
        low_coverage_expr = coverage_expr < coverage_cutoff

    if log10_coverage:
        cov_corr_expr = hl.log10(coverage_expr)
    else:
        cov_corr_expr = coverage_expr

    model_corr_expr = coverage_model[1] * cov_corr_expr + coverage_model[0]
    if max_coverage_correction is not None:
        # hl.min drops missing values by default, which would turn a missing model
        # correction into the cap.
        model_corr_expr = hl.min(
            model_corr_expr, max_coverage_correction, filter_missing=False
        )

    return (
        hl.case()
        .when(coverage_expr == 0, 0)
        .when(low_coverage_expr, model_corr_expr)
        .default(1)
    )


def apply_models(
    mu_expr: hl.expr.Float64Expression,
    plateau_models_expr: Union[hl.expr.ArrayExpression, hl.expr.StructExpression],
    possible_variants_expr: hl.expr.Int64Expression,
    coverage_model: Optional[
        Union[Tuple[float, float], hl.expr.ArrayNumericExpression]
    ] = None,
    coverage_expr: Optional[hl.expr.Int32Expression] = None,
    cpg_expr: Optional[hl.expr.BooleanExpression] = None,
    model_group_expr: Optional[hl.expr.StructExpression] = None,
    high_cov_definition: int = COVERAGE_CUTOFF,
    log10_coverage: bool = True,
    max_coverage_correction: Optional[float] = None,
) -> hl.expr.StructExpression:
    """
    Apply calibration models to compute expected variant counts.

    Applies plateau and (optionally) coverage models to produce a struct with
    ``mu``, ``predicted_proportion_observed``, ``expected_variants``, and
    (when a coverage model is provided) ``coverage_correction``.

    .. note::

        When a coverage model is applied, a row whose ``model_group_expr`` is
        missing gets missing ``mu``, ``expected_variants``, and
        ``coverage_correction`` (unless its coverage is 0, which always gives a
        correction of 0). ``calibration_model_group_expr`` is missing for sites in
        neither model, such as sites above ``upper_cov_cutoff`` or at or below
        ``low_cov_cutoff``. ``hl.agg.sum`` skips missing values, so filter these rows
        out before applying the models if they should not silently drop out of
        aggregated expected counts.

    :param mu_expr: Mutation rate expression.
    :param plateau_models_expr: Single plateau model, linear (array of [intercept,
        slope]) or exponential (struct of ``c``, ``c0``, and ``k``), or an array of
        plateau models, as returned by ``build_models``. The form is read from the
        type (see :func:`apply_plateau_models`).
    :param possible_variants_expr: Possible variant counts to multiply the
        predicted proportion observed by.
    :param coverage_model: Coverage model as ``[intercept, slope]``, either a tuple of
        floats or an ArrayNumericExpression (as returned by ``build_models``).
        Default is None.
    :param coverage_expr: Int32Expression of the coverage. Required when
        ``coverage_model`` is provided or ``model_group_expr`` is None.
    :param cpg_expr: BooleanExpression indicating CpG sites. Required when
        ``model_group_expr`` is None.
    :param model_group_expr: Expression with ``high_or_low_coverage``
        annotation to group variants into high or low coverage models. If not
        provided, ``calibration_model_group_expr`` is used. Default is None.
    :param high_cov_definition: Coverage threshold for high/low classification.
        Default is ``COVERAGE_CUTOFF``.
    :param log10_coverage: Whether to log10-transform coverage when applying
        the coverage model. Default is True.
    :param max_coverage_correction: Optional upper bound on the coverage
        correction, passed to :func:`coverage_correction_expr`. Default is None (no
        bound).
    :return: StructExpression with "mu", "predicted_proportion_observed",
        "expected_variants", and optionally "coverage_correction".
    """
    if coverage_model is not None and coverage_expr is None:
        raise ValueError(
            "If 'coverage_model' is specified, 'coverage_expr' must also be specified!"
        )
    if model_group_expr is None and (coverage_expr is None or cpg_expr is None):
        raise ValueError(
            "If 'model_group_expr' is not specified, 'coverage_expr' and 'cpg_expr' must"
            " be specified!"
        )

    if model_group_expr is None:
        # Get the annotations relevant for applying the calibration models.
        model_group_expr = calibration_model_group_expr(
            coverage_expr,
            cpg_expr,
            high_cov_cutoff=high_cov_definition,
            skip_coverage_model=coverage_model is None,
        )

    # Apply plateau models.
    ppo_expr = apply_plateau_models(mu_expr, plateau_models_expr)
    apply_expr = hl.struct(
        mu=mu_expr * possible_variants_expr,
        predicted_proportion_observed=ppo_expr,
        expected_variants=ppo_expr * possible_variants_expr,
    )

    # Get the coverage correction expression if a coverage model is provided.
    if coverage_model is not None:
        cov_corr_expr = coverage_correction_expr(
            coverage_expr,
            coverage_model,
            low_coverage_expr=model_group_expr.high_or_low_coverage == "low",
            log10_coverage=log10_coverage,
            max_coverage_correction=max_coverage_correction,
        )
        apply_expr = apply_expr.annotate(
            mu=apply_expr.mu * cov_corr_expr,
            expected_variants=apply_expr.expected_variants * cov_corr_expr,
            coverage_correction=cov_corr_expr,
        )

    return apply_expr
