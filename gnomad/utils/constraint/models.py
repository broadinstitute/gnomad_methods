"""Functions to build and apply the plateau and coverage models."""

import logging
from typing import Any, Callable, Dict, List, NamedTuple, Optional, Tuple, Union

import hail as hl
import numpy as np
import scipy.optimize
from scipy.special import expit, logit, xlogy  # pylint: disable=no-name-in-module

from gnomad.utils.constraint.constants import COVERAGE_CUTOFF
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


class PlateauModelForm(NamedTuple):
    """
    Form of a plateau model: how to build it and how to apply it.

    ``build_plateau_models`` runs ``agg`` for each model group (and frequency entry).
    For a form that an aggregation can't fit, ``agg`` collects the data and
    ``build_models`` calls ``fit`` on the driver to get each model. Use
    ``get_plateau_model_form`` to get a form with its weighting or grouping changed.

    :ivar model_type: Hail type of one model.
    :ivar agg: Aggregation that builds a model from the mutation rate, observed
        variants, and possible variants expressions and the ``weighted`` flag.
    :ivar apply: Function of a model and a mutation rate expression that returns the
        predicted proportion observed.
    :ivar fit: Function that returns the model, for a form fit on the driver. It gets
        the evaluated value of ``agg`` for one model group and frequency entry, the
        ``weighted`` flag, and a label naming the model group and frequency entry
        (for its messages). Default is None.
    :ivar weighted: Whether to weight each point by its possible variants when
        building the models. Default is False.
    :ivar model_group_fields: Fields of the model group to fit one model per. Default
        is None, which uses all of them. Ignored when ``build_plateau_models`` has no
        model group. Each point is still a context in one full model group, so a
        context in several of the merged groups is several points: for a weighted
        fit that's the same as pooling its counts, but unweighted (as for the
        default lines), each counts as a full point, unlike narrowing
        ``model_group_expr``.
    """

    model_type: hl.HailType
    agg: Callable[..., hl.expr.Expression]
    apply: Callable[
        [hl.expr.Expression, hl.expr.Float64Expression], hl.expr.Float64Expression
    ]
    fit: Optional[Callable[[Any, bool, str], Any]] = None
    weighted: bool = False
    model_group_fields: Optional[Tuple[str, ...]] = None


PlateauModelForms = Union[
    str, PlateauModelForm, List[str], Dict[str, Union[str, PlateauModelForm]]
]
"""
One plateau model form, or several: a list of names in ``PLATEAU_MODEL_FORMS``, or a
dict of forms (or their names) by name.
"""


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
    weighted: Optional[bool] = None,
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
    plateau_model_form: PlateauModelForms = "linear",
) -> Tuple[
    Optional[hl.expr.ArrayNumericExpression],
    Union[hl.expr.DictExpression, hl.expr.StructExpression],
]:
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

    ``plateau_model_form`` sets the form of the plateau models, linear by default (see
    ``PLATEAU_MODEL_FORMS``). A form that an aggregation can't fit, such as
    "exponential", is fit on the driver, so ``build_models`` then evaluates the
    aggregation of ``ht`` when it is called. Several forms can be built in the same
    pass, to compare or apply them side by side, each with its own weighting and
    grouping (see ``get_plateau_model_form``).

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
    :param weighted: Whether to weight each point of the plateau models by its
        'possible_variants'. True or False applies to every form. Default is None,
        which keeps each form's ``weighted``: the lines are unweighted and the
        exponential models are weighted.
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
    :param plateau_model_form: Form of the plateau models, or its name in
        ``PLATEAU_MODEL_FORMS``, or several forms (see ``PlateauModelForms``). Default
        is "linear".
    :return: Tuple of (coverage model, plateau models). The coverage model is an
        ``[intercept, slope]`` ArrayNumericExpression, or None when
        ``skip_coverage_model`` is True; it is the same for every plateau model form.
        The plateau models are a DictExpression of each model group's model, which is
        an array of models, one per frequency entry, when the counts are arrays. A form
        with ``model_group_fields`` is keyed by those fields only. With several forms,
        they are a struct of each form's models by name.
    """
    several_forms = isinstance(plateau_model_form, (list, dict))
    if several_forms and not plateau_model_form:
        raise ValueError("plateau_model_form must have at least one form.")
    if isinstance(plateau_model_form, list):
        plateau_model_form = {name: name for name in plateau_model_form}
    elif not several_forms:
        plateau_model_form = {"plateau": plateau_model_form}
    forms = {
        name: get_plateau_model_form(form, weighted=weighted)
        for name, form in plateau_model_form.items()
    }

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
    agg_expr = {
        "plateau": hl.agg.filter(
            is_high_expr,
            hl.struct(
                **{
                    name: build_plateau_models(
                        ht.mu_snp,
                        ht.observed_variants,
                        ht.possible_variants,
                        model_group_expr=ht.build_model.model_group,
                        plateau_model_form=form,
                    )
                    for name, form in forms.items()
                }
            ),
        )
    }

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
    driver_fits = {name: form for name, form in forms.items() if form.fit is not None}
    if driver_fits:
        # The aggregation collected these forms' data; fit their models on the driver.
        local_models = hl.eval(models)
        counts_are_arrays = isinstance(
            ht.observed_variants, hl.expr.ArrayExpression
        ) or isinstance(ht.possible_variants, hl.expr.ArrayExpression)
        models = hl.literal(local_models, models.dtype)
        models = models.annotate(
            plateau=models.plateau.annotate(
                **{
                    name: _fit_plateau_models(
                        local_models.plateau[name],
                        models.plateau[name].dtype.key_type,
                        form,
                        counts_are_arrays,
                        form_name=name if several_forms else None,
                    )
                    for name, form in driver_fits.items()
                }
            )
        )
    plateau_models = models.plateau if several_forms else models.plateau["plateau"]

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
    weighted: Optional[bool] = None,
    cpg_expr: Optional[hl.expr.BooleanExpression] = None,
    model_group_expr: Optional[hl.expr.StructExpression] = None,
    plateau_model_form: Union[str, PlateauModelForm] = "linear",
) -> Union[hl.expr.DictExpression, hl.expr.ArrayExpression, hl.expr.StructExpression]:
    """
    Build plateau models to calibrate mutation rate against proportion observed.

    Builds each model with the ``agg`` of ``plateau_model_form``. By default that is a
    linear regression of ``observed_variants_expr / possible_variants_expr`` on
    ``mu_snp_expr``. For a form with a ``fit``, the result is the data each fit needs,
    and ``build_models`` fits the models. When either observed or possible
    expressions are arrays (e.g., one model per downsampling), a model is built for
    each element via ``hl.agg.array_agg``.

    When ``model_group_expr`` or ``cpg_expr`` is provided, the result is a
    ``DictExpression`` keyed by the grouping struct, or by its ``model_group_fields``
    of ``plateau_model_form`` when the form sets them. Otherwise the result is the
    model directly, or for a form with a ``fit``, the data ``build_models`` fits.

    :param mu_snp_expr: Mutation rate expression.
    :param observed_variants_expr: Observed variant counts (scalar or array).
    :param possible_variants_expr: Possible variant counts (scalar or array).
    :param weighted: Whether to weight each point by its possible variants
        (``possible_variants_expr``). Default is None, which keeps the ``weighted`` of
        ``plateau_model_form``.
    :param cpg_expr: Boolean expression indicating CpG sites. When provided,
        adds a ``cpg`` field to the grouping struct.
    :param model_group_expr: Struct expression to group by in the aggregation.
    :param plateau_model_form: Form of the plateau models, or its name in
        ``PLATEAU_MODEL_FORMS``. Default is "linear".
    :return: Models, optionally grouped by ``model_group_expr`` (and/or
        ``cpg_expr``).
    """
    obs_is_array = isinstance(observed_variants_expr, hl.expr.ArrayExpression)
    pos_is_array = isinstance(possible_variants_expr, hl.expr.ArrayExpression)
    plateau_model_form = get_plateau_model_form(plateau_model_form, weighted=weighted)

    def _build_model(
        o: hl.expr.NumericExpression,
        p: hl.expr.NumericExpression,
    ) -> hl.expr.Expression:
        """
        Build the plateau model of observed/possible on mutation rate.

        :param o: Observed variant count expression.
        :param p: Possible variant count expression.
        :return: Plateau model, or the data its fit needs.
        """
        return plateau_model_form.agg(mu_snp_expr, o, p, plateau_model_form.weighted)

    if obs_is_array and pos_is_array:
        agg_expr = hl.agg.array_agg(
            lambda x: _build_model(*x),
            hl.zip(observed_variants_expr, possible_variants_expr),
        )
    elif obs_is_array:
        agg_expr = hl.agg.array_agg(
            lambda x: _build_model(x, possible_variants_expr), observed_variants_expr
        )
    elif pos_is_array:
        agg_expr = hl.agg.array_agg(
            lambda x: _build_model(observed_variants_expr, x), possible_variants_expr
        )
    else:
        agg_expr = _build_model(observed_variants_expr, possible_variants_expr)

    if model_group_expr is None and cpg_expr is None:
        return agg_expr

    model_group_expr = model_group_expr or hl.struct()
    if cpg_expr is not None:
        model_group_expr = model_group_expr.annotate(cpg=cpg_expr)
    if plateau_model_form.model_group_fields is not None:
        model_group_expr = model_group_expr.select(
            *plateau_model_form.model_group_fields
        )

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
    Fit the exponential plateau model to observed and possible variant counts.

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
        there), but when anything is observed, some point with possible variants must
        have a positive rate.
    :param possible_variants: Number of possible variants of each point.
    :param observed_variants: Number of observed variants of each point.
    :param weighted: Whether to weight each point by its possible variants. Default is
        True.
    :param starting_points: Starting points as ``(c, c0 / (1 - c), k * mean_mu)``,
        where ``mean_mu`` is the mean of ``mu`` over possible variants. Default is
        ``_EXPONENTIAL_PLATEAU_STARTING_POINTS``.
    :return: Dictionary with the fitted ``c``, ``c0``, and ``k`` (per unit of ``mu``),
        and ``converged``, whether Nelder-Mead stopped before ``maxiter`` or
        ``maxfev`` from the best starting point. It doesn't mean that every start
        reached the same fit: on sparse counts a start can stop at a flat model
        (``c0`` near 0) and still converge, which is why the best of several starts is
        kept.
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
        # On degenerate counts a start can push k so far that k * x overflows, and
        # with k infinite, k * x is undefined at a mu of 0. Such fits are worse than
        # the best one, so leave out numpy's warnings about them.
        with np.errstate(over="ignore", invalid="ignore"):
            c = expit(t[0])
            c0_share = np.sin(t[1]) ** 2
            k = np.exp(t[2])
            # The probability observed, with expm1 so it stays exact when k * x is
            # small, and its complement computed directly.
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


def _fit_exponential_plateau_points(
    points: List[hl.Struct], weighted: bool = True, label: str = "a model group"
) -> Optional[hl.Struct]:
    """
    Fit the exponential plateau model to the points collected for one model.

    With no points, for example when every point of a frequency entry has a missing
    value, the model is missing, as ``hl.agg.linreg`` gives for the lines, and a
    warning names it.

    :param points: Structs of the ``mu``, ``observed``, and ``possible`` variants of
        each point, as the exponential form's ``agg`` collects them.
    :param weighted: Whether to weight each point by its possible variants. Default is
        True.
    :param label: Model group and frequency entry of the model, for the warnings.
        Default is "a model group".
    :return: Struct of ``c``, ``c0``, and ``k``, or None when there are no points.
    """
    if not points:
        logger.warning(
            "The exponential plateau model of %s has no points to fit, so it is"
            " missing.",
            label,
        )
        return None

    fit = _fit_exponential_plateau_model(
        [point.mu for point in points],
        [point.possible for point in points],
        [point.observed for point in points],
        weighted=weighted,
    )
    if not fit["converged"]:
        logger.warning(
            "The exponential plateau model of %s didn't converge; the fit with the"
            " highest likelihood is kept.",
            label,
        )
    return hl.Struct(c=fit["c"], c0=fit["c0"], k=fit["k"])


PLATEAU_MODEL_FORMS = {
    "linear": PlateauModelForm(
        model_type=hl.tarray(hl.tfloat64),
        agg=lambda mu, observed, possible, weighted: hl.agg.linreg(
            observed / possible, [1, mu], weight=possible if weighted else None
        ).beta,
        apply=lambda model, mu: model[0] + model[1] * mu,
    ),
    "exponential": PlateauModelForm(
        model_type=hl.tstruct(c=hl.tfloat64, c0=hl.tfloat64, k=hl.tfloat64),
        # Skip points with a missing value, as hl.agg.linreg does for the lines.
        agg=lambda mu, observed, possible, weighted: hl.agg.filter(
            hl.is_defined(mu) & hl.is_defined(observed) & hl.is_defined(possible),
            hl.agg.collect(hl.struct(mu=mu, observed=observed, possible=possible)),
        ),
        apply=lambda model, mu: 1 - model.c - model.c0 * hl.exp(-model.k * mu),
        fit=_fit_exponential_plateau_points,
        weighted=True,
    ),
}
"""
Plateau model forms by name.

- "linear": ``[intercept, slope]`` of a linear regression of the proportion observed
  on the mutation rate, unweighted.
- "exponential": struct of ``c``, ``c0``, and ``k`` of ``1 - c - c0 * exp(-k * mu)``,
  fit by binomial maximum likelihood (see ``_fit_exponential_plateau_model``). It
  levels off at ``1 - c`` at high mutation rates, where a line keeps rising. It is
  weighted: the likelihood of all the possible variants, so each point counts by its
  possible variants.

``get_plateau_model_form`` gives a form with its weighting or grouping changed.

Models applied without their form, such as saved models, are matched to a form here by
their type, so each form's model type, and an array of it, must differ from every
other form's.

:meta hide-value:
"""


def _get_plateau_model_form(
    plateau_model_form: Optional[Union[str, PlateauModelForm]] = None,
    model_type: Optional[hl.HailType] = None,
) -> PlateauModelForm:
    """
    Return a plateau model form given as a form, by name, or by its models' type.

    :param plateau_model_form: Form, or name of a form in ``PLATEAU_MODEL_FORMS``.
        Default is None, which finds the form in ``PLATEAU_MODEL_FORMS`` by
        ``model_type``.
    :param model_type: Type of a model, or of an array of models. Default is None.
    :return: Plateau model form.
    """
    if isinstance(plateau_model_form, PlateauModelForm):
        return plateau_model_form
    if plateau_model_form is not None:
        if plateau_model_form not in PLATEAU_MODEL_FORMS:
            raise ValueError(
                f"Unknown plateau model form {plateau_model_form!r}, expected one of"
                f" {list(PLATEAU_MODEL_FORMS)}."
            )
        return PLATEAU_MODEL_FORMS[plateau_model_form]

    forms = [
        form
        for form in PLATEAU_MODEL_FORMS.values()
        if model_type in (form.model_type, hl.tarray(form.model_type))
    ]
    if len(forms) != 1:
        raise ValueError(
            f"Can't tell the plateau model form of models of type {model_type}; pass"
            " plateau_model_form."
        )
    return forms[0]


def get_plateau_model_form(
    plateau_model_form: Union[str, PlateauModelForm],
    weighted: Optional[bool] = None,
    model_group_fields: Optional[Union[str, Tuple[str, ...]]] = None,
) -> PlateauModelForm:
    """
    Return a plateau model form, optionally with its weighting or grouping changed.

    For example, ``get_plateau_model_form("linear", weighted=True)`` gives lines
    weighted by their possible variants, and
    ``get_plateau_model_form("exponential", model_group_fields=("genomic_region",))``
    gives one exponential model per genomic region, whatever other fields the model
    group has. Forms with different weighting or grouping can be built in the same
    pass by ``build_models``.

    :param plateau_model_form: Form, or name of a form in ``PLATEAU_MODEL_FORMS``.
    :param weighted: Whether to weight each point of the plateau models by its
        possible variants. Default is None, which keeps the form's ``weighted``.
    :param model_group_fields: Field, or fields, of the model group to fit one model
        per. Default is None, which keeps the form's ``model_group_fields``. To fit one
        model per full model group again, pass all of the model group's fields, in
        its order.
    :return: Plateau model form. The forms in ``PLATEAU_MODEL_FORMS`` aren't changed.
    """
    if plateau_model_form is None:
        raise ValueError("plateau_model_form is required.")
    form = _get_plateau_model_form(plateau_model_form)
    if weighted is not None:
        form = form._replace(weighted=weighted)
    if model_group_fields is not None:
        # A single field name, not the characters of its name.
        if isinstance(model_group_fields, str):
            model_group_fields = (model_group_fields,)
        form = form._replace(model_group_fields=tuple(model_group_fields))
    return form


def _fit_plateau_models(
    data: Dict[hl.Struct, Any],
    key_type: hl.HailType,
    plateau_model_form: PlateauModelForm,
    counts_are_arrays: bool,
    form_name: Optional[str] = None,
) -> hl.expr.DictExpression:
    """
    Fit each model group's plateau model, or one per frequency entry, on the driver.

    :param data: What the form's ``agg`` collected for each model group, or a list of
        it, one per frequency entry, when ``counts_are_arrays``.
    :param key_type: Type of the model groups.
    :param plateau_model_form: Form of the plateau models. Its ``weighted`` is passed
        to its ``fit``.
    :param counts_are_arrays: Whether there is a model per frequency entry.
    :param form_name: Name of the form, to start the label its fit's messages get
        with when several forms are built. Default is None.
    :return: DictExpression of the models by model group.
    """
    fit = plateau_model_form.fit
    weighted = plateau_model_form.weighted
    prefix = "" if form_name is None else f"form {form_name!r}, "
    models = {
        group: (
            [
                fit(entry_data, weighted, f"{prefix}{group}, frequency entry {entry}")
                for entry, entry_data in enumerate(group_data)
            ]
            if counts_are_arrays
            else fit(group_data, weighted, f"{prefix}{group}")
        )
        for group, group_data in data.items()
    }
    model_type = plateau_model_form.model_type
    if counts_are_arrays:
        model_type = hl.tarray(model_type)
    return hl.literal(models, hl.tdict(key_type, model_type))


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
    plateau_models_expr: hl.expr.Expression,
    plateau_model_form: Optional[PlateauModelForms] = None,
) -> Union[hl.ArrayExpression, hl.Float64Expression, hl.StructExpression]:
    """
    Compute the predicted probability observed.

    The predicted probability observed is computed as the mutation rate adjusted by the
    plateau model, with the ``apply`` of the model's ``PlateauModelForm``.

    :param mu_expr: Mutation rate expression.
    :param plateau_models_expr: A single plateau model, such as ``[intercept, slope]``
        for a linear model (of any numeric type), or an array of plateau models.
        Models of several forms are a struct of each form's models by name.
    :param plateau_model_form: Form of the models, or its name in
        ``PLATEAU_MODEL_FORMS``, or several forms (see ``PlateauModelForms``). Default
        is None, which finds the form in ``PLATEAU_MODEL_FORMS`` by the type of
        ``plateau_models_expr``, or by its field names for several forms.
    :return: Float64Expression of the predicted probability observed, or an
        ArrayExpression of them when ``plateau_models_expr`` is an array of models.
        For several forms, a StructExpression of them by name.
    """
    model_type = plateau_models_expr.dtype
    if (
        plateau_model_form is None
        and isinstance(model_type, hl.tstruct)
        and len(model_type) > 0
        and all(name in PLATEAU_MODEL_FORMS for name in model_type)
    ):
        plateau_model_form = list(model_type)
    if isinstance(plateau_model_form, (list, dict)):
        if not plateau_model_form:
            raise ValueError("plateau_model_form must have at least one form.")
        if isinstance(plateau_model_form, list):
            plateau_model_form = {name: name for name in plateau_model_form}
        return hl.struct(
            **{
                name: apply_plateau_models(mu_expr, plateau_models_expr[name], form)
                for name, form in plateau_model_form.items()
            }
        )

    form = (
        None
        if plateau_model_form is None
        else _get_plateau_model_form(plateau_model_form)
    )
    # Apply lines of integers or float32, such as hl.array([0, 1]), as lines of float64,
    # as before the plateau model forms, unless the form passed has a model type of its
    # own.
    if form is None or form.model_type == hl.tarray(hl.tfloat64):
        other_numeric_types = (hl.tint32, hl.tint64, hl.tfloat32)
        element_type = (
            model_type.element_type if isinstance(model_type, hl.tarray) else None
        )
        if element_type in other_numeric_types:
            plateau_models_expr = plateau_models_expr.map(hl.float64)
        elif (
            isinstance(element_type, hl.tarray)
            and element_type.element_type in other_numeric_types
        ):
            plateau_models_expr = plateau_models_expr.map(lambda x: x.map(hl.float64))
        model_type = plateau_models_expr.dtype

    if form is None:
        form = _get_plateau_model_form(model_type=model_type)
    # Hail structs accept model[0] and model[1], so a model of another form could
    # otherwise be applied without an error.
    if model_type not in (form.model_type, hl.tarray(form.model_type)):
        raise ValueError(
            f"The plateau models are of type {model_type}, but the models of the given"
            f" plateau model form are of type {form.model_type}."
        )
    if model_type == hl.tarray(form.model_type):
        return plateau_models_expr.map(lambda model: form.apply(model, mu_expr))

    return form.apply(plateau_models_expr, mu_expr)


def get_plateau_models_for_group(
    plateau_models_expr: Union[hl.expr.DictExpression, hl.expr.StructExpression],
    model_group_expr: hl.expr.StructExpression,
) -> hl.expr.Expression:
    """
    Look up a model group's plateau models, for ``apply_models``.

    Each form's models are keyed by the fields of the model group they were fit per
    (all of them, or the form's ``model_group_fields``), so those fields of
    ``model_group_expr`` are selected before the lookup. A model group with no models
    raises an error rather than giving missing expected counts. A missing model group
    gives missing models, so its row gets missing expected counts, as the note in
    ``apply_models`` says.

    :param plateau_models_expr: Plateau models as ``build_models`` returns them: a
        DictExpression by model group, or a struct of them by form name.
    :param model_group_expr: Model group, with every field the models are keyed by.
    :return: The model group's models, or a struct of each form's by name.
    """
    if isinstance(plateau_models_expr, hl.expr.StructExpression):
        return hl.struct(
            **{
                name: get_plateau_models_for_group(
                    plateau_models_expr[name], model_group_expr
                )
                for name in plateau_models_expr
            }
        )

    key_fields = list(plateau_models_expr.dtype.key_type)
    missing_fields = [f for f in key_fields if f not in model_group_expr]
    if missing_fields:
        raise ValueError(
            f"The plateau models are keyed by {key_fields}, but the model group has no"
            f" {missing_fields}."
        )
    key = model_group_expr.select(*key_fields)
    # Hail's contains is False for a missing key, so without the check a row with no
    # model group would raise rather than get missing models.
    return hl.or_missing(
        hl.is_defined(key),
        hl.case()
        .when(plateau_models_expr.contains(key), plateau_models_expr[key])
        .or_error(hl.format("No plateau model for model group %s", key)),
    )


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


def _multiply(
    expr: hl.expr.Expression, factor: hl.expr.NumericExpression
) -> hl.expr.Expression:
    """
    Multiply a number, an array of them, or a struct of those by name, by ``factor``.

    :param expr: Expression to multiply.
    :param factor: Factor to multiply by.
    :return: Expression of the same type as ``expr``.
    """
    if isinstance(expr, hl.expr.StructExpression):
        return expr.annotate(**{name: _multiply(expr[name], factor) for name in expr})
    return expr * factor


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
    plateau_model_form: Optional[PlateauModelForms] = None,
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
    :param plateau_models_expr: Single plateau model (such as [intercept, slope] for
        a linear model) or an array of plateau models, one model group's models from
        ``build_models`` (see :func:`get_plateau_models_for_group`). Models of several
        forms are a struct of each form's models by name (see
        :func:`apply_plateau_models`).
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
    :param plateau_model_form: Form of the plateau models, passed to
        :func:`apply_plateau_models`. With several forms,
        "predicted_proportion_observed" and "expected_variants" are structs by form
        name. Default is None.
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
    ppo_expr = apply_plateau_models(mu_expr, plateau_models_expr, plateau_model_form)
    apply_expr = hl.struct(
        mu=mu_expr * possible_variants_expr,
        predicted_proportion_observed=ppo_expr,
        expected_variants=_multiply(ppo_expr, possible_variants_expr),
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
            expected_variants=_multiply(apply_expr.expected_variants, cov_corr_expr),
            coverage_correction=cov_corr_expr,
        )

    return apply_expr
