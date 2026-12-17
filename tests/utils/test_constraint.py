"""Tests for the constraint utility module."""

import logging
import math
import warnings
from typing import Any, Dict, List, Optional, Tuple

import hail as hl
import numpy as np
import pytest
import scipy.optimize

import gnomad.utils.constraint.models as constraint_models
from gnomad.utils.constraint import (
    PLATEAU_MODEL_FORMS,
    PlateauModelForm,
    _resolve_row_annotation_expr,
    aggregate_constraint_metrics_expr,
    annotate_bins_by_threshold,
    annotate_exploded_vep_for_constraint_groupings,
    apply_models,
    apply_plateau_models,
    assemble_constraint_context_ht,
    build_constraint_consequence_groups,
    build_models,
    calculate_gerp_cutoffs,
    calculate_raw_z_score,
    calibration_model_group_expr,
    compute_percentile_thresholds,
    count_observed_and_possible_by_group,
    counts_agg_expr,
    coverage_correction_expr,
    get_all_gen_anc_lengths,
    get_constraint_grouping_expr,
    get_plateau_model_form,
    get_plateau_models_for_group,
    oe_confidence_interval,
    rank_and_assign_bins,
    rank_array_element_metrics,
    variant_observed_and_possible_expr,
    variant_observed_expr,
    weighted_sum_agg_expr,
)
from gnomad.utils.constraint.models import (
    _EXPONENTIAL_PLATEAU_STARTING_POINTS,
    _fit_exponential_plateau_model,
)

requires_qgamma = pytest.mark.skipif(
    not hasattr(hl, "qgamma"), reason="hl.qgamma requires Hail >= 0.2.137"
)
"""Skip marker for tests that need ``hl.qgamma``."""


def _context_ht(build: str, loci: List[str]) -> hl.Table:
    """Build a minimal split context Table with heptamer context and VEP annotation."""
    rows = [
        {
            "locus": hl.parse_locus(l, reference_genome=build),
            "alleles": ["C", "T"],
            "context": "AAACGAA",
            "was_split": False,
            "vep": hl.struct(
                most_severe_consequence="missense_variant",
                transcript_consequences=[
                    hl.struct(
                        transcript_id="ENST1",
                        gene_id="ENSG1",
                        consequence_terms=["missense_variant"],
                    )
                ],
            ),
        }
        for l in loci
    ]
    return hl.Table.parallelize(
        rows,
        hl.tstruct(
            locus=hl.tlocus(build),
            alleles=hl.tarray(hl.tstr),
            context=hl.tstr,
            was_split=hl.tbool,
            vep=hl.tstruct(
                most_severe_consequence=hl.tstr,
                transcript_consequences=hl.tarray(
                    hl.tstruct(
                        transcript_id=hl.tstr,
                        gene_id=hl.tstr,
                        consequence_terms=hl.tarray(hl.tstr),
                    )
                ),
            ),
        ),
        key=["locus", "alleles"],
    )


class TestAssembleConstraintContextHt:
    """Test the assemble_constraint_context_ht function."""

    @pytest.mark.parametrize(
        "build, keep, drop",
        [
            (
                "GRCh38",
                ["chr1:100", "chr22:100", "chrX:100", "chrY:100"],
                ["chrM:100", "chr1_KI270706v1_random:100"],
            ),
            ("GRCh37", ["1:100", "22:100", "X:100", "Y:100"], ["MT:100"]),
        ],
    )
    def test_filters_to_primary_contigs(
        self, build: str, keep: List[str], drop: List[str]
    ) -> None:
        """Test that only autosomes and sex contigs are retained."""
        ht = assemble_constraint_context_ht(_context_ht(build, keep + drop))
        assert sorted(str(r.locus) for r in ht.collect()) == sorted(keep)

    def test_annotations(self) -> None:
        """Test context trimming, strand collapse, and mutation type annotations."""
        ht = assemble_constraint_context_ht(_context_ht("GRCh38", ["chr1:100"]))
        row = ht.collect()[0]
        assert row.context == "ACG"
        assert row.ref == "C" and row.alt == "T"
        assert not row.was_flipped
        assert row.cpg and row.mutation_type == "CpG"
        assert row.vep.transcript_consequences[0].most_severe_consequence == (
            "missense_variant"
        )
        assert "consequence_terms" not in row.vep.transcript_consequences[0]


class TestResolveRowAnnotationExpr:
    """Test the _resolve_row_annotation_expr function."""

    @pytest.fixture
    def ht(self) -> hl.Table:
        """Fixture for a Table with a ``freq`` row field."""
        return hl.Table.parallelize([{"freq": 1, "other": 2}])

    def test_returns_expr_when_provided(self, ht: hl.Table) -> None:
        """Test that an explicit ``expr`` takes precedence over the named field."""
        expr = _resolve_row_annotation_expr(ht, "freq", ht.other)
        assert ht.aggregate(hl.agg.collect(expr)) == [2]

    def test_falls_back_to_row_field(self, ht: hl.Table) -> None:
        """Test that the named row field is used when ``expr`` is None."""
        expr = _resolve_row_annotation_expr(ht, "freq")
        assert ht.aggregate(hl.agg.collect(expr)) == [1]

    def test_raises_when_field_missing(self, ht: hl.Table) -> None:
        """Test that a missing field raises an error naming ``expr_param_name``."""
        with pytest.raises(ValueError, match="gerp_expr was not provided"):
            _resolve_row_annotation_expr(ht, "gerp", expr_param_name="gerp_expr")


class TestOeConfidenceInterval:
    """Test the oe_confidence_interval function."""

    @requires_qgamma
    def test_gamma_returns_lower_and_upper(self):
        """Test that gamma method returns a struct with lower < upper."""
        ht = hl.Table.parallelize(
            [{"obs": 10, "exp": 20.0}],
            hl.tstruct(obs=hl.tint64, exp=hl.tfloat64),
        )
        ht = ht.annotate(ci=oe_confidence_interval(ht.obs, ht.exp, method="gamma"))
        result = ht.collect()[0]

        assert result.ci.lower < result.ci.upper

    def test_poisson_returns_lower_and_upper(self):
        """Test that poisson method returns a struct with lower < upper."""
        ht = hl.Table.parallelize(
            [{"obs": 10, "exp": 20.0}],
            hl.tstruct(obs=hl.tint64, exp=hl.tfloat64),
        )
        ht = ht.annotate(ci=oe_confidence_interval(ht.obs, ht.exp, method="poisson"))
        result = ht.collect()[0]

        assert result.ci.lower < result.ci.upper

    def test_poisson_obs_zero_lower_is_zero(self):
        """Test that poisson method returns lower=0 when obs=0."""
        ht = hl.Table.parallelize(
            [{"obs": 0, "exp": 10.0}],
            hl.tstruct(obs=hl.tint64, exp=hl.tfloat64),
        )
        ht = ht.annotate(ci=oe_confidence_interval(ht.obs, ht.exp, method="poisson"))
        result = ht.collect()[0]

        assert result.ci.lower == 0

    @requires_qgamma
    def test_gamma_obs_zero_lower_is_zero(self) -> None:
        """
        Test that the gamma method returns lower=0 when obs=0, as poisson does.

        Without this, 0 observed of 10 expected gave a lower bound of 0.005, so an
        oe of 0 fell below its own confidence interval. The upper bound is the 95th
        percentile of an exponential distribution with rate 10.
        """
        ht = hl.Table.parallelize(
            [{"obs": 0, "exp": 10.0}],
            hl.tstruct(obs=hl.tint64, exp=hl.tfloat64),
        )
        ht = ht.annotate(ci=oe_confidence_interval(ht.obs, ht.exp, method="gamma"))
        result = ht.collect()[0]

        assert result.ci.lower == 0
        assert result.ci.upper == pytest.approx(-math.log(0.05) / 10)

    @requires_qgamma
    def test_gamma_obs_one_lower_is_quantile(self) -> None:
        """
        Test that obs=1 still gets the gamma quantile as its lower bound.

        obs=1 is the smallest count the lower=0 rule must not apply to, so this
        pins where the rule stops. Gamma(2, rate=exp) has the closed-form CDF
        1 - e^(-exp * x) * (1 + exp * x), which is 0.05 at the lower bound.
        """
        ht = hl.Table.parallelize(
            [{"obs": 1, "exp": 10.0}],
            hl.tstruct(obs=hl.tint64, exp=hl.tfloat64),
        )
        ht = ht.annotate(ci=oe_confidence_interval(ht.obs, ht.exp, method="gamma"))
        result = ht.collect()[0]

        rate_x = 10.0 * result.ci.lower
        assert 1 - math.exp(-rate_x) * (1 + rate_x) == pytest.approx(0.05)

    @requires_qgamma
    @pytest.mark.parametrize("exp", [0.0, None])
    def test_gamma_obs_zero_no_expected_is_missing(self, exp: Optional[float]) -> None:
        """Test that gamma bounds stay missing at obs=0 when exp is 0 or missing."""
        ht = hl.Table.parallelize(
            [{"obs": 0, "exp": exp}],
            hl.tstruct(obs=hl.tint64, exp=hl.tfloat64),
        )
        ht = ht.annotate(ci=oe_confidence_interval(ht.obs, ht.exp, method="gamma"))
        result = ht.collect()[0]

        assert result.ci.lower is None
        assert result.ci.upper is None

    def test_invalid_method_raises(self):
        """Test that an invalid method raises ValueError."""
        ht = hl.Table.parallelize(
            [{"obs": 5, "exp": 10.0}],
            hl.tstruct(obs=hl.tint64, exp=hl.tfloat64),
        )
        with pytest.raises(ValueError, match="Unknown CI method"):
            ht.annotate(ci=oe_confidence_interval(ht.obs, ht.exp, method="invalid"))

    def test_gamma_without_qgamma_raises(self, monkeypatch: pytest.MonkeyPatch) -> None:
        """Test that the gamma method raises a clear error on Hail without qgamma."""
        monkeypatch.delattr(hl, "qgamma", raising=False)
        ht = hl.Table.parallelize(
            [{"obs": 5, "exp": 10.0}],
            hl.tstruct(obs=hl.tint64, exp=hl.tfloat64),
        )
        with pytest.raises(RuntimeError, match="method='poisson'"):
            oe_confidence_interval(ht.obs, ht.exp, method="gamma")

    @requires_qgamma
    def test_gamma_and_poisson_give_similar_results(self):
        """Test that gamma and poisson methods give roughly similar CIs."""
        ht = hl.Table.parallelize(
            [{"obs": 15, "exp": 20.0}],
            hl.tstruct(obs=hl.tint64, exp=hl.tfloat64),
        )
        ht = ht.annotate(
            ci_gamma=oe_confidence_interval(ht.obs, ht.exp, method="gamma"),
            ci_poisson=oe_confidence_interval(ht.obs, ht.exp, method="poisson"),
        )
        result = ht.collect()[0]

        # Both should be in a similar ballpark (within 0.2 of each other).
        assert abs(result.ci_gamma.lower - result.ci_poisson.lower) < 0.2
        assert abs(result.ci_gamma.upper - result.ci_poisson.upper) < 0.2


class TestCalculateRawZScore:
    """Test the calculate_raw_z_score function."""

    def test_obs_less_than_exp_positive_z(self):
        """Test that fewer observed than expected gives a positive z-score."""
        ht = hl.Table.parallelize(
            [{"obs": 5, "exp": 20.0}],
            hl.tstruct(obs=hl.tint64, exp=hl.tfloat64),
        )
        ht = ht.annotate(z=calculate_raw_z_score(ht.obs, ht.exp))
        result = ht.collect()[0]

        assert result.z > 0

    def test_obs_greater_than_exp_negative_z(self):
        """Test that more observed than expected gives a negative z-score."""
        ht = hl.Table.parallelize(
            [{"obs": 30, "exp": 10.0}],
            hl.tstruct(obs=hl.tint64, exp=hl.tfloat64),
        )
        ht = ht.annotate(z=calculate_raw_z_score(ht.obs, ht.exp))
        result = ht.collect()[0]

        assert result.z < 0

    def test_obs_equals_exp_zero_z(self):
        """Test that obs == exp gives z-score of 0."""
        ht = hl.Table.parallelize(
            [{"obs": 10, "exp": 10.0}],
            hl.tstruct(obs=hl.tint64, exp=hl.tfloat64),
        )
        ht = ht.annotate(z=calculate_raw_z_score(ht.obs, ht.exp))
        result = ht.collect()[0]

        assert result.z == 0.0


class TestCalculateGerpCutoffs:
    """Test the calculate_gerp_cutoffs function."""

    def test_cutoffs_within_expected_range(self):
        """Test that GERP cutoffs fall within the data range."""
        ht = hl.Table.parallelize(
            [{"gerp": float(i)} for i in range(100)],
            hl.tstruct(gerp=hl.tfloat64),
        )
        lower, upper = calculate_gerp_cutoffs(ht)

        # 5th percentile should be around 5, 95th around 95.
        assert 0 <= lower <= 10
        assert 90 <= upper <= 99

    def test_custom_percentiles(self):
        """Test with custom percentile thresholds."""
        ht = hl.Table.parallelize(
            [{"gerp": float(i)} for i in range(100)],
            hl.tstruct(gerp=hl.tfloat64),
        )
        lower, upper = calculate_gerp_cutoffs(
            ht, lower_percentile=0.25, upper_percentile=0.75
        )

        assert 20 <= lower <= 30
        assert 70 <= upper <= 80

    def test_custom_gerp_expr(self):
        """Test with a custom GERP expression."""
        ht = hl.Table.parallelize(
            [{"my_gerp": float(i)} for i in range(100)],
            hl.tstruct(my_gerp=hl.tfloat64),
        )
        lower, upper = calculate_gerp_cutoffs(ht, gerp_expr=ht.my_gerp)

        assert 0 <= lower <= 10
        assert 90 <= upper <= 99


class TestBuildConstraintConsequenceGroups:
    """Test the build_constraint_consequence_groups function."""

    @pytest.fixture
    def sample_table(self):
        """Fixture to create a table with consequence and modifier fields."""
        return hl.Table.parallelize(
            [
                {"csq": "synonymous_variant", "modifier": "NA"},
                {"csq": "missense_variant", "modifier": "NA"},
                {"csq": "stop_gained", "modifier": "HC"},
                {"csq": "splice_donor_variant", "modifier": "LC"},
                {"csq": "missense_variant", "modifier": "NA"},
            ],
            hl.tstruct(csq=hl.tstr, modifier=hl.tstr),
        )

    def test_meta_contains_expected_keys(self, sample_table):
        """Test that returned meta dicts contain expected keys."""
        _, meta = build_constraint_consequence_groups(
            sample_table.csq, sample_table.modifier
        )

        meta_keys = [set(m.keys()) for m in meta]
        assert {"csq_set"} in meta_keys
        assert {"lof"} in meta_keys

    def test_default_groups_count(self, sample_table):
        """Test that the default number of groups is 5 (syn, mis, classic, hc_lc, hc)."""
        filters, meta = build_constraint_consequence_groups(
            sample_table.csq, sample_table.modifier
        )

        assert len(meta) == 5
        assert len(filters) == 5

    def test_syn_filter_selects_correct_rows(self, sample_table):
        """Test that the synonymous filter selects only synonymous variants."""
        filters, meta = build_constraint_consequence_groups(
            sample_table.csq, sample_table.modifier
        )

        # Find the syn filter.
        syn_idx = next(i for i, m in enumerate(meta) if m.get("csq_set") == "syn")
        ht = sample_table.annotate(is_syn=filters[syn_idx])
        results = ht.collect()

        assert results[0].is_syn is True  # synonymous_variant
        assert results[1].is_syn is False  # missense_variant
        assert results[2].is_syn is False  # stop_gained

    def test_hc_lof_filter_selects_correct_rows(self, sample_table):
        """Test that the HC LoF filter selects only HC modifier rows."""
        filters, meta = build_constraint_consequence_groups(
            sample_table.csq, sample_table.modifier
        )

        hc_idx = next(i for i, m in enumerate(meta) if m.get("lof") == "hc")
        ht = sample_table.annotate(is_hc=filters[hc_idx])
        results = ht.collect()

        assert results[2].is_hc is True  # stop_gained, HC
        assert results[3].is_hc is False  # splice_donor_variant, LC

    def test_meta_values(self, sample_table):
        """Test that meta contains the expected value combinations."""
        _, meta = build_constraint_consequence_groups(
            sample_table.csq, sample_table.modifier
        )

        meta_values = [tuple(sorted(m.items())) for m in meta]
        assert (("csq_set", "syn"),) in meta_values
        assert (("csq_set", "mis"),) in meta_values
        assert (("lof", "classic"),) in meta_values
        assert (("lof", "hc_lc"),) in meta_values
        assert (("lof", "hc"),) in meta_values

    def test_multi_grouping_combination_is_union(self) -> None:
        """Test that a multi-grouping combination selects variants in either group."""
        ht = hl.Table.parallelize(
            [
                {"csq": "stop_gained", "modifier": "HC", "am": False},
                {"csq": "missense_variant", "modifier": "NA", "am": True},
                {"csq": "missense_variant", "modifier": "NA", "am": False},
                {"csq": "synonymous_variant", "modifier": "NA", "am": False},
            ],
            hl.tstruct(csq=hl.tstr, modifier=hl.tstr, am=hl.tbool),
        )
        filters, meta = build_constraint_consequence_groups(
            ht.csq,
            ht.modifier,
            additional_groupings={"am": {"am_high": ht.am}},
            additional_grouping_combinations=[["lof", "am"]],
        )
        idx = meta.index({"lof": "hc", "am": "am_high"})

        # HC LoF or high-AlphaMissense missense, as in a "damaging variants" group.
        assert ht.annotate(f=filters[idx]).f.collect() == [True, True, False, False]


class TestRankAndAssignBins:
    """Test the rank_and_assign_bins function."""

    @pytest.fixture
    def sample_table(self):
        """Fixture to create a keyed table with float values."""
        return hl.Table.parallelize(
            [{"id": i, "val": float(i)} for i in range(10)],
            hl.tstruct(id=hl.tint32, val=hl.tfloat64),
            key="id",
        )

    def test_rank_ordering_ascending(self, sample_table):
        """Test that ranks are assigned in ascending order of value."""
        result = sample_table.annotate(bins=rank_and_assign_bins(sample_table.val))
        rows = result.order_by("id").collect()

        # Values 0..9 should get ranks 0..9.
        for i, r in enumerate(rows):
            assert r.bins.rank == i

    def test_default_bin_fields(self, sample_table):
        """Test that default bin granularities produce expected fields."""
        result = sample_table.annotate(bins=rank_and_assign_bins(sample_table.val))
        row = result.collect()[0]

        assert hasattr(row.bins, "bin_percentile")
        assert hasattr(row.bins, "bin_decile")
        assert hasattr(row.bins, "bin_sextile")

    def test_custom_bin_granularities(self, sample_table):
        """Test with custom bin granularities."""
        result = sample_table.annotate(
            bins=rank_and_assign_bins(
                sample_table.val, bin_granularities={"quintile": 5}
            )
        )
        rows = result.order_by("id").collect()

        # 10 rows, quintile bins: 0,0, 1,1, 2,2, 3,3, 4,4
        bins = [r.bins.bin_quintile for r in rows]
        assert bins == [0, 0, 1, 1, 2, 2, 3, 3, 4, 4]

    def test_decile_bins_range(self, sample_table):
        """Test that decile bins are in the range [0, 9]."""
        result = sample_table.annotate(bins=rank_and_assign_bins(sample_table.val))
        rows = result.collect()
        deciles = [r.bins.bin_decile for r in rows]

        assert min(deciles) == 0
        assert max(deciles) == 9

    def test_single_row(self):
        """Test ranking a single-row table."""
        ht = hl.Table.parallelize(
            [{"id": 1, "val": 5.0}],
            hl.tstruct(id=hl.tint32, val=hl.tfloat64),
            key="id",
        )
        result = ht.annotate(bins=rank_and_assign_bins(ht.val))
        row = result.collect()[0]

        assert row.bins.rank == 0
        assert row.bins.bin_decile == 0
        assert row.bins.bin_percentile == 0

    def test_tied_values(self):
        """Test that tied values all receive the same bin."""
        ht = hl.Table.parallelize(
            [{"id": i, "val": 1.0} for i in range(10)],
            hl.tstruct(id=hl.tint32, val=hl.tfloat64),
            key="id",
        )
        result = ht.annotate(
            bins=rank_and_assign_bins(ht.val, bin_granularities={"half": 2})
        )
        rows = result.collect()
        bins = {r.bins.bin_half for r in rows}

        # All same value — ranks are arbitrary but bins should be contiguous.
        assert bins.issubset({0, 1})

    def test_descending_input_still_ranks_ascending(self):
        """Test that input order does not affect ascending rank assignment."""
        ht = hl.Table.parallelize(
            [{"id": i, "val": float(9 - i)} for i in range(10)],
            hl.tstruct(id=hl.tint32, val=hl.tfloat64),
            key="id",
        )
        result = ht.annotate(bins=rank_and_assign_bins(ht.val))
        rows = result.order_by("id").collect()

        # id=0 has val=9 (largest) -> rank 9; id=9 has val=0 (smallest) -> rank 0.
        assert rows[0].bins.rank == 9
        assert rows[9].bins.rank == 0

    def test_negative_values(self):
        """Test ranking with negative values."""
        ht = hl.Table.parallelize(
            [{"id": i, "val": float(i - 5)} for i in range(10)],
            hl.tstruct(id=hl.tint32, val=hl.tfloat64),
            key="id",
        )
        result = ht.annotate(bins=rank_and_assign_bins(ht.val))
        rows = result.order_by("id").collect()

        # val ranges from -5 to 4; id=0 (val=-5) should get rank 0.
        assert rows[0].bins.rank == 0
        assert rows[9].bins.rank == 9

    def test_missing_values_excluded_from_ranking(self):
        """Test that rows with a missing value do not affect the bins."""
        # 10 rows with a defined value and 10 with a missing value.
        ht = hl.Table.parallelize(
            [{"id": i, "val": float(i) if i < 10 else None} for i in range(20)],
            hl.tstruct(id=hl.tint32, val=hl.tfloat64),
            key="id",
        )
        result = ht.annotate(bins=rank_and_assign_bins(ht.val))
        rows = result.order_by("id").collect()

        defined = [r for r in rows if r.val is not None]
        missing = [r for r in rows if r.val is None]

        # Rows with a missing value are dropped before ranking, so the join
        # leaves their whole rank struct missing.
        assert all(r.bins is None for r in missing)

        # The denominator is the number of defined values (10), not the total
        # row count (20), so every decile is populated. Counting all 20 rows
        # would cap the bins at 4 and leave deciles 5-9 empty.
        assert [r.bins.rank for r in defined] == list(range(10))
        assert [r.bins.bin_decile for r in defined] == list(range(10))


class TestComputePercentileThresholds:
    """Test the compute_percentile_thresholds function."""

    @pytest.fixture
    def sample_table(self):
        """Fixture to create a table with known metric values."""
        return hl.Table.parallelize(
            [{"metric": float(i) / 100.0} for i in range(101)],
            hl.tstruct(metric=hl.tfloat64),
        )

    def test_returns_dict_with_correct_keys(self, sample_table):
        """Test that the returned dict has keys matching requested percentiles."""
        result = compute_percentile_thresholds(
            sample_table, sample_table.metric, percentiles=(10, 50, 90)
        )

        assert set(result.keys()) == {10, 50, 90}

    def test_thresholds_in_ascending_order(self, sample_table):
        """Test that thresholds are in ascending order for ascending percentiles."""
        result = compute_percentile_thresholds(
            sample_table, sample_table.metric, percentiles=(10, 25, 50, 75)
        )

        values = [result[p] for p in (10, 25, 50, 75)]
        assert values == sorted(values)

    def test_thresholds_within_data_range(self, sample_table):
        """Test that thresholds fall within the data range."""
        result = compute_percentile_thresholds(
            sample_table, sample_table.metric, percentiles=(10, 50, 90)
        )

        for v in result.values():
            assert 0.0 <= v <= 1.0

    def test_outlier_filtering(self):
        """Test that outlier rows are excluded from threshold computation."""
        ht = hl.Table.parallelize(
            [{"metric": float(i) / 10.0, "is_outlier": i > 8} for i in range(10)],
            hl.tstruct(metric=hl.tfloat64, is_outlier=hl.tbool),
        )

        result = compute_percentile_thresholds(
            ht, ht.metric, outlier_expr=ht.is_outlier, percentiles=(50,)
        )

        # With outliers excluded (only 0.9 removed), median of [0.0...0.8] is 0.4.
        assert result[50] < 0.5

    def test_transcript_filter(self):
        """Test that transcript_filter_expr restricts which rows are used."""
        ht = hl.Table.parallelize(
            [
                {"metric": 0.1, "include": True},
                {"metric": 0.2, "include": True},
                {"metric": 0.9, "include": False},
                {"metric": 1.0, "include": False},
            ],
            hl.tstruct(metric=hl.tfloat64, include=hl.tbool),
        )

        result = compute_percentile_thresholds(
            ht,
            ht.metric,
            transcript_filter_expr=ht.include,
            percentiles=(50,),
        )

        # Only 0.1 and 0.2 included, so median should be ~0.15.
        assert result[50] < 0.3

    def test_default_percentiles(self):
        """Test that default percentiles (1,5,10,15,25,50,75) are used."""
        ht = hl.Table.parallelize(
            [{"metric": float(i) / 100.0} for i in range(101)],
            hl.tstruct(metric=hl.tfloat64),
        )

        result = compute_percentile_thresholds(ht, ht.metric)
        assert set(result.keys()) == {1, 5, 10, 15, 25, 50, 75}

    def test_missing_metric_excluded(self):
        """Test that rows with missing metric values are excluded."""
        ht = hl.Table.parallelize(
            [
                {"metric": 0.1},
                {"metric": 0.2},
                {"metric": None},
                {"metric": None},
            ],
            hl.tstruct(metric=hl.tfloat64),
        )

        result = compute_percentile_thresholds(ht, ht.metric, percentiles=(50,))

        # Only 0.1 and 0.2 are non-missing, median ~ 0.15.
        assert result[50] < 0.3

    def test_no_filters_includes_all_rows(self):
        """Test that omitting outlier and transcript filters includes all rows."""
        ht = hl.Table.parallelize(
            [{"metric": float(i)} for i in range(10)],
            hl.tstruct(metric=hl.tfloat64),
        )

        result_all = compute_percentile_thresholds(ht, ht.metric, percentiles=(50,))
        result_filtered = compute_percentile_thresholds(
            ht,
            ht.metric,
            outlier_expr=hl.literal(False),
            transcript_filter_expr=hl.literal(True),
            percentiles=(50,),
        )

        # Should be the same when filters are effectively no-ops.
        assert abs(result_all[50] - result_filtered[50]) < 0.01

    def test_combined_outlier_and_transcript_filter(self):
        """Test that outlier and transcript filters are combined correctly."""
        ht = hl.Table.parallelize(
            [
                {"metric": 0.1, "include": True, "is_outlier": False},
                {"metric": 0.5, "include": True, "is_outlier": True},
                {"metric": 0.9, "include": False, "is_outlier": False},
            ],
            hl.tstruct(metric=hl.tfloat64, include=hl.tbool, is_outlier=hl.tbool),
        )

        result = compute_percentile_thresholds(
            ht,
            ht.metric,
            outlier_expr=ht.is_outlier,
            transcript_filter_expr=ht.include,
            percentiles=(50,),
        )

        # Only first row passes both filters, so median is ~0.1.
        assert abs(result[50] - 0.1) < 0.05


class TestRankVsThresholdBinning:
    """Compare rank_and_assign_bins and compute_percentile_thresholds.

    rank_and_assign_bins assigns bins by exact row rank (deterministic for
    distinct values, arbitrary tie-breaking for duplicates).
    compute_percentile_thresholds computes approximate quantile
    thresholds — binning by value comparison puts all tied rows in the same bin.

    These should agree when all values are distinct but can diverge when many
    values are tied.
    """

    def test_distinct_values_bins_agree(self):
        """Test that both methods agree when all values are distinct."""
        n = 100
        ht = hl.Table.parallelize(
            [{"id": i, "val": float(i) / n} for i in range(n)],
            hl.tstruct(id=hl.tint32, val=hl.tfloat64),
            key="id",
        )

        # Rank-based decile bins.
        ranked = ht.annotate(
            bins=rank_and_assign_bins(ht.val, bin_granularities={"decile": 10})
        )
        rank_rows = ranked.order_by("id").collect()
        rank_bins = {r.id: r.bins.bin_decile for r in rank_rows}

        # Threshold-based decile bins (boundaries at 10th, 20th, ..., 90th).
        thresholds = compute_percentile_thresholds(
            ht, ht.val, percentiles=tuple(range(10, 100, 10))
        )
        threshold_list = [thresholds[p] for p in sorted(thresholds)]

        rows = ht.order_by("id").collect()
        for r in rows:
            rank_bin = rank_bins[r.id]
            # Threshold bin: count how many thresholds the value exceeds.
            thresh_bin = sum(1 for t in threshold_list if r.val >= t)
            assert (
                rank_bin == thresh_bin
            ), f"id={r.id}, val={r.val}: rank_bin={rank_bin}, thresh_bin={thresh_bin}"

    def test_tied_values_threshold_bins_consistent(self):
        """Test that threshold-based bins put all tied values in the same bin.

        rank_and_assign_bins may split tied values across bins because it
        assigns unique ranks to each row regardless of ties.
        """
        # 50 rows at val=0.1 and 50 rows at val=0.9.
        ht = hl.Table.parallelize(
            [{"id": i, "val": 0.1 if i < 50 else 0.9} for i in range(100)],
            hl.tstruct(id=hl.tint32, val=hl.tfloat64),
            key="id",
        )

        # Threshold-based: all 0.1 rows must be in the same bin, all 0.9 in another.
        thresholds = compute_percentile_thresholds(ht, ht.val, percentiles=(50,))
        rows = ht.collect()
        low_bins = set()
        high_bins = set()
        for r in rows:
            bin_val = sum(1 for t in thresholds.values() if r.val >= t)
            if r.val < 0.5:
                low_bins.add(bin_val)
            else:
                high_bins.add(bin_val)

        # All 0.1 rows get the same bin, all 0.9 rows get the same bin.
        assert len(low_bins) == 1
        assert len(high_bins) == 1
        assert low_bins != high_bins

    def test_tied_values_rank_bins_may_split(self):
        """Test that rank_and_assign_bins splits tied values across bins.

        With 100 identical values and 10 decile bins, rank-based binning will
        arbitrarily assign ~10 rows per bin even though the values are the same.
        """
        ht = hl.Table.parallelize(
            [{"id": i, "val": 1.0} for i in range(100)],
            hl.tstruct(id=hl.tint32, val=hl.tfloat64),
            key="id",
        )

        ranked = ht.annotate(
            bins=rank_and_assign_bins(ht.val, bin_granularities={"decile": 10})
        )
        rows = ranked.collect()
        deciles = {r.bins.bin_decile for r in rows}

        # All values are identical, but rank bins still spread across deciles.
        assert len(deciles) > 1

    def test_mostly_tied_with_outlier_diverges(self):
        """Test divergence when most values are tied with one outlier.

        Threshold-based: outlier alone in top bin, all tied values in bin 0.
        Rank-based: tied values spread across multiple bins, outlier in top bin.
        """
        ht = hl.Table.parallelize(
            [{"id": i, "val": 0.5 if i < 99 else 10.0} for i in range(100)],
            hl.tstruct(id=hl.tint32, val=hl.tfloat64),
            key="id",
        )

        # Threshold at the 50th percentile.
        thresholds = compute_percentile_thresholds(ht, ht.val, percentiles=(50,))
        # The 50th pct threshold should be ~0.5 (the tied value), so all 0.5
        # rows fall at or above it → threshold bin 1, and the outlier also bin 1.
        # But with rank-based bins, about half the 0.5 rows are in bin 0 and
        # half in bin 1.
        ranked = ht.annotate(
            bins=rank_and_assign_bins(ht.val, bin_granularities={"half": 2})
        )
        rank_rows = ranked.collect()

        # Rank-based: the 0.5-valued rows are split across bin 0 and bin 1.
        tied_rank_bins = {r.bins.bin_half for r in rank_rows if r.val == 0.5}
        assert len(tied_rank_bins) == 2, "Rank-based should split tied values"

        # Threshold-based: all 0.5-valued rows are in the same bin.
        tied_thresh_bins = set()
        for r in rank_rows:
            if r.val == 0.5:
                tied_thresh_bins.add(sum(1 for t in thresholds.values() if r.val >= t))
        assert len(tied_thresh_bins) == 1, "Threshold-based should not split ties"


class TestVariantObservedExpr:
    """Test the variant_observed_expr function."""

    def test_ac_positive_counts_as_one(self):
        """Test that a variant with AC > 0 counts as 1."""
        ht = hl.Table.parallelize(
            [{"freq": hl.Struct(AC=5, AF=0.01)}],
            hl.tstruct(freq=hl.tstruct(AC=hl.tint32, AF=hl.tfloat64)),
        )
        ht = ht.annotate(count=variant_observed_expr(freq_expr=ht.freq))
        result = ht.collect()[0]

        assert result.count == 1

    def test_ac_zero_counts_as_zero(self):
        """Test that a variant with AC == 0 counts as 0."""
        ht = hl.Table.parallelize(
            [{"freq": hl.Struct(AC=0, AF=0.0)}],
            hl.tstruct(freq=hl.tstruct(AC=hl.tint32, AF=hl.tfloat64)),
        )
        ht = ht.annotate(count=variant_observed_expr(freq_expr=ht.freq))
        result = ht.collect()[0]

        assert result.count == 0

    def test_singleton_counts_only_ac_one(self):
        """Test that singleton mode only counts variants with AC == 1."""
        ht = hl.Table.parallelize(
            [
                {"freq": hl.Struct(AC=1, AF=0.001)},
                {"freq": hl.Struct(AC=5, AF=0.01)},
            ],
            hl.tstruct(freq=hl.tstruct(AC=hl.tint32, AF=hl.tfloat64)),
        )
        ht = ht.annotate(count=variant_observed_expr(freq_expr=ht.freq, singleton=True))
        results = ht.collect()

        assert results[0].count == 1
        assert results[1].count == 0

    def test_max_af_filters_by_frequency(self):
        """Test that max_af filters variants by allele frequency."""
        ht = hl.Table.parallelize(
            [
                {"freq": hl.Struct(AC=5, AF=0.001)},
                {"freq": hl.Struct(AC=5, AF=0.1)},
            ],
            hl.tstruct(freq=hl.tstruct(AC=hl.tint32, AF=hl.tfloat64)),
        )
        ht = ht.annotate(count=variant_observed_expr(freq_expr=ht.freq, max_af=0.01))
        results = ht.collect()

        assert results[0].count == 1
        assert results[1].count == 0

    def test_no_freq_counts_as_one(self):
        """Test that when no freq_expr is provided and no filtering, count is 1."""
        ht = hl.Table.parallelize(
            [{"x": 1}],
            hl.tstruct(x=hl.tint32),
        )
        ht = ht.annotate(count=variant_observed_expr(ht=ht))
        result = ht.collect()[0]

        assert result.count == 1

    def test_array_freq_without_filter_uses_first_element(self) -> None:
        """Test that an array ``freq_expr`` is unwrapped even with no filter set."""
        ht = hl.Table.parallelize(
            [{"freq": [hl.Struct(AC=0, AF=0.0), hl.Struct(AC=3, AF=0.01)]}],
            hl.tstruct(freq=hl.tarray(hl.tstruct(AC=hl.tint32, AF=hl.tfloat64))),
        )
        ht = ht.annotate(count=variant_observed_expr(freq_expr=ht.freq))

        assert ht.collect()[0].count == 0

    def test_ht_freq_used_without_filter(self) -> None:
        """Test that ``ht.freq`` is used when no ``freq_expr`` or filter is given."""
        ht = hl.Table.parallelize(
            [{"freq": hl.Struct(AC=0, AF=0.0)}],
            hl.tstruct(freq=hl.tstruct(AC=hl.tint32, AF=hl.tfloat64)),
        )
        ht = ht.annotate(count=variant_observed_expr(ht=ht))

        assert ht.collect()[0].count == 0

    @pytest.mark.parametrize("count_missing, expected", [(True, 1), (False, 0)])
    def test_count_missing(self, count_missing: bool, expected: int) -> None:
        """Test that ``count_missing`` is the count used when ``freq`` is missing."""
        ht = hl.Table.parallelize(
            [{"freq": None}],
            hl.tstruct(freq=hl.tstruct(AC=hl.tint32, AF=hl.tfloat64)),
        )
        ht = ht.annotate(
            count=variant_observed_expr(
                freq_expr=ht.freq, max_af=0.01, count_missing=count_missing
            )
        )

        assert ht.collect()[0].count == expected

    def test_raises_when_no_ht_or_freq(self):
        """Test that ValueError is raised when neither ht nor freq_expr is given."""
        with pytest.raises(ValueError, match="Either ht or freq_expr"):
            variant_observed_expr()

    def test_max_af_zero_filters_all(self):
        """Test that max_af=0.0 filters out all variants (AF cannot be <= 0 with AC > 0)."""
        ht = hl.Table.parallelize(
            [
                {"freq": hl.Struct(AC=1, AF=0.001)},
                {"freq": hl.Struct(AC=5, AF=0.01)},
            ],
            hl.tstruct(freq=hl.tstruct(AC=hl.tint32, AF=hl.tfloat64)),
        )
        ht = ht.annotate(count=variant_observed_expr(freq_expr=ht.freq, max_af=0.0))
        results = ht.collect()

        assert results[0].count == 0
        assert results[1].count == 0

    def test_ht_fallback_to_freq_field(self):
        """Test that passing ht without freq_expr falls back to ht.freq."""
        ht = hl.Table.parallelize(
            [
                {"freq": hl.Struct(AC=1, AF=0.001)},
                {"freq": hl.Struct(AC=0, AF=0.0)},
            ],
            hl.tstruct(freq=hl.tstruct(AC=hl.tint32, AF=hl.tfloat64)),
        )
        ht = ht.annotate(count=variant_observed_expr(ht=ht, max_af=0.01))
        results = ht.collect()

        assert results[0].count == 1
        assert results[1].count == 0


class TestVariantObservedAndPossibleExpr:
    """Test the variant_observed_and_possible_expr function."""

    @pytest.fixture
    def freq_table(self):
        """Create a Table with a frequency array."""
        return hl.Table.parallelize(
            [
                {"freq": [hl.Struct(AC=5, AF=0.001), hl.Struct(AC=3, AF=0.0005)]},
                {"freq": [hl.Struct(AC=0, AF=0.0), hl.Struct(AC=0, AF=0.0)]},
            ],
            hl.tstruct(freq=hl.tarray(hl.tstruct(AC=hl.tint32, AF=hl.tfloat64))),
        )

    def test_observed_is_array(self, freq_table):
        """Test that observed_variants is an array with one entry per freq element."""
        ht = freq_table.annotate(**variant_observed_and_possible_expr(freq_table.freq))
        result = ht.collect()[0]
        assert len(result.observed_variants) == 2

    def test_observed_variant_counted(self, freq_table):
        """Test that a variant with AC > 0 has observed_variants of 1."""
        ht = freq_table.annotate(**variant_observed_and_possible_expr(freq_table.freq))
        result = ht.collect()[0]
        assert result.observed_variants == [1, 1]

    def test_unobserved_variant(self, freq_table):
        """Test that a variant with AC == 0 has observed_variants of 0."""
        ht = freq_table.annotate(**variant_observed_and_possible_expr(freq_table.freq))
        result = ht.collect()[1]
        assert result.observed_variants == [0, 0]

    def test_possible_adj_is_scalar(self, freq_table):
        """Test that possible_variants is a scalar when use_possible_adj is True."""
        ht = freq_table.annotate(
            **variant_observed_and_possible_expr(freq_table.freq, use_possible_adj=True)
        )
        result = ht.collect()[0]
        assert isinstance(result.possible_variants, int)

    def test_possible_adj_counts_observed(self, freq_table):
        """Test that possible_variants is 1 for an observed variant."""
        ht = freq_table.annotate(**variant_observed_and_possible_expr(freq_table.freq))
        result = ht.collect()[0]
        assert result.possible_variants == 1

    def test_possible_adj_counts_unobserved(self, freq_table):
        """Test that possible_variants is 0 for an unobserved variant with defined freq."""
        ht = freq_table.annotate(**variant_observed_and_possible_expr(freq_table.freq))
        result = ht.collect()[1]
        # AC == 0 with defined freq: not possible (count_missing only counts None).
        assert result.possible_variants == 0

    def test_possible_no_adj_is_array(self, freq_table):
        """Test that possible_variants is an array when use_possible_adj is False."""
        ht = freq_table.annotate(
            **variant_observed_and_possible_expr(
                freq_table.freq, use_possible_adj=False
            )
        )
        result = ht.collect()[0]
        assert isinstance(result.possible_variants, list)
        assert len(result.possible_variants) == 2

    def test_possible_counts_missing_freq(self):
        """Test that possible_variants is 1 when frequency is missing."""
        ht = hl.Table.parallelize(
            [{"freq": [None, hl.Struct(AC=3, AF=0.0005)]}],
            hl.tstruct(freq=hl.tarray(hl.tstruct(AC=hl.tint32, AF=hl.tfloat64))),
        )
        ht = ht.annotate(
            **variant_observed_and_possible_expr(ht.freq, use_possible_adj=False)
        )
        result = ht.collect()[0]
        # Missing freq element should still count as possible.
        assert result.possible_variants[0] == 1

    def test_max_af_filters_observed_and_possible(self) -> None:
        """Test that a variant with AF above max_af is neither observed nor possible."""
        ht = hl.Table.parallelize(
            [{"freq": [hl.Struct(AC=5, AF=0.01), hl.Struct(AC=3, AF=0.0005)]}],
            hl.tstruct(freq=hl.tarray(hl.tstruct(AC=hl.tint32, AF=hl.tfloat64))),
        )
        ht = ht.annotate(**variant_observed_and_possible_expr(ht.freq, max_af=0.001))
        result = ht.collect()[0]
        # First element AF=0.01 > max_af, second AF=0.0005 <= max_af.
        assert result.observed_variants == [0, 1]
        # Possible comes from the first (adj) element, which fails max_af.
        assert result.possible_variants == 0

    def test_missing_freq_array(self) -> None:
        """Test that a missing frequency array is possible but not observed."""
        ht = hl.Table.parallelize(
            [{"freq": None}],
            hl.tstruct(freq=hl.tarray(hl.tstruct(AC=hl.tint32, AF=hl.tfloat64))),
        )
        ht = ht.annotate(
            adj=variant_observed_and_possible_expr(ht.freq),
            per_element=variant_observed_and_possible_expr(
                ht.freq, use_possible_adj=False
            ),
        )
        result = ht.collect()[0]
        assert result.adj.observed_variants is None
        assert result.adj.possible_variants == 1
        # Without the array length there is nothing to build per-element counts from.
        assert result.per_element.possible_variants is None


class TestCountsAggExpr:
    """Test the counts_agg_expr function."""

    @pytest.fixture
    def sample_table(self):
        """Fixture to create a table with frequency data."""
        return hl.Table.parallelize(
            [
                {"freq": hl.Struct(AC=1, AF=0.001)},
                {"freq": hl.Struct(AC=5, AF=0.01)},
                {"freq": hl.Struct(AC=0, AF=0.0)},
                {"freq": hl.Struct(AC=3, AF=0.05)},
            ],
            hl.tstruct(freq=hl.tstruct(AC=hl.tint32, AF=hl.tfloat64)),
        )

    def test_variant_count_no_filter(self, sample_table):
        """Test variant count with no filtering (AC > 0)."""
        result = sample_table.aggregate(counts_agg_expr(freq_expr=sample_table.freq))

        # 3 variants have AC > 0.
        assert result.variant_count == 3

    def test_variant_count_with_max_af(self, sample_table):
        """Test variant count with max_af filter."""
        result = sample_table.aggregate(
            counts_agg_expr(freq_expr=sample_table.freq, max_af=0.01)
        )

        # AC=1/AF=0.001 and AC=5/AF=0.01 pass the filter.
        assert result.variant_count == 2

    def test_singleton_count(self, sample_table):
        """Test that singleton count is returned when requested."""
        result = sample_table.aggregate(
            counts_agg_expr(freq_expr=sample_table.freq, count_singletons=True)
        )

        assert result.singleton_count == 1
        assert result.variant_count == 3

    def test_no_singleton_key_by_default(self, sample_table):
        """Test that singleton_count is not present when not requested."""
        result = sample_table.aggregate(counts_agg_expr(freq_expr=sample_table.freq))

        assert not hasattr(result, "singleton_count")

    def test_raises_when_no_ht_or_freq(self):
        """Test that ValueError is raised when neither ht nor freq_expr is given."""
        with pytest.raises(ValueError, match="Either ht or freq_expr"):
            counts_agg_expr(freq_expr=None, ht=None)

    def test_ht_only_no_freq_expr(self, sample_table):
        """Test that passing ht without freq_expr falls back to ht.freq."""
        result = sample_table.aggregate(counts_agg_expr(ht=sample_table))

        # Same as test_variant_count_no_filter: 3 variants have AC > 0.
        assert result.variant_count == 3

    def test_max_af_zero_counts_none(self, sample_table):
        """Test that max_af=0.0 counts no variants."""
        result = sample_table.aggregate(
            counts_agg_expr(freq_expr=sample_table.freq, max_af=0.0)
        )

        assert result.variant_count == 0


class TestWeightedSumAggExpr:
    """Test the weighted_sum_agg_expr function."""

    def test_scalar_scalar(self):
        """Test weighted sum with two scalar expressions."""
        ht = hl.Table.parallelize(
            [{"val": 2.0, "weight": 3.0}, {"val": 4.0, "weight": 5.0}],
            hl.tstruct(val=hl.tfloat64, weight=hl.tfloat64),
        )
        result = ht.aggregate(weighted_sum_agg_expr(ht.val, ht.weight))

        # 2*3 + 4*5 = 26
        assert result == 26.0

    def test_array_array(self):
        """Test weighted sum with two array expressions (pairwise multiply)."""
        ht = hl.Table.parallelize(
            [
                {"val": [1.0, 2.0], "weight": [3.0, 4.0]},
                {"val": [5.0, 6.0], "weight": [7.0, 8.0]},
            ],
            hl.tstruct(val=hl.tarray(hl.tfloat64), weight=hl.tarray(hl.tfloat64)),
        )
        result = ht.aggregate(weighted_sum_agg_expr(ht.val, ht.weight))

        # element 0: 1*3 + 5*7 = 38, element 1: 2*4 + 6*8 = 56
        assert result == [38.0, 56.0]

    def test_scalar_array_mixed(self):
        """Test weighted sum with scalar expr and array weight (broadcast)."""
        ht = hl.Table.parallelize(
            [
                {"val": 2.0, "weight": [1.0, 10.0]},
                {"val": 3.0, "weight": [1.0, 10.0]},
            ],
            hl.tstruct(val=hl.tfloat64, weight=hl.tarray(hl.tfloat64)),
        )
        result = ht.aggregate(weighted_sum_agg_expr(ht.val, ht.weight))

        # element 0: 2*1 + 3*1 = 5, element 1: 2*10 + 3*10 = 50
        assert result == [5.0, 50.0]

    def test_array_scalar_mixed(self):
        """Test weighted sum with array expr and scalar weight (broadcast)."""
        ht = hl.Table.parallelize(
            [
                {"val": [1.0, 2.0], "weight": 3.0},
                {"val": [4.0, 5.0], "weight": 6.0},
            ],
            hl.tstruct(val=hl.tarray(hl.tfloat64), weight=hl.tfloat64),
        )
        result = ht.aggregate(weighted_sum_agg_expr(ht.val, ht.weight))

        # element 0: 1*3 + 4*6 = 27, element 1: 2*3 + 5*6 = 36
        assert result == [27.0, 36.0]

    def test_single_row(self):
        """Test weighted sum with a single row."""
        ht = hl.Table.parallelize(
            [{"val": 5.0, "weight": 2.0}],
            hl.tstruct(val=hl.tfloat64, weight=hl.tfloat64),
        )
        result = ht.aggregate(weighted_sum_agg_expr(ht.val, ht.weight))

        assert result == 10.0


class TestCountObservedAndPossibleByGroup:
    """Test the count_observed_and_possible_by_group function."""

    @pytest.fixture
    def sample_table(self):
        """Fixture to create a table with context, ref, alt, and count fields."""
        return hl.Table.parallelize(
            [
                {
                    "context": "ACG",
                    "ref": "C",
                    "alt": "T",
                    "methylation_level": 0,
                    "obs": [1, 0],
                    "poss": 1,
                },
                {
                    "context": "ACG",
                    "ref": "C",
                    "alt": "T",
                    "methylation_level": 0,
                    "obs": [1, 1],
                    "poss": 1,
                },
                {
                    "context": "TCG",
                    "ref": "C",
                    "alt": "A",
                    "methylation_level": 1,
                    "obs": [0, 0],
                    "poss": 1,
                },
            ],
            hl.tstruct(
                context=hl.tstr,
                ref=hl.tstr,
                alt=hl.tstr,
                methylation_level=hl.tint32,
                obs=hl.tarray(hl.tint32),
                poss=hl.tint32,
            ),
        )

    def test_basic_grouping(self, sample_table):
        """Test that rows are grouped by context, ref, alt, methylation_level."""
        result = count_observed_and_possible_by_group(
            sample_table,
            possible_expr=sample_table.poss,
            observed_expr=sample_table.obs,
        )
        rows = result.collect()

        # Two groups: (ACG, C, T, 0) and (TCG, C, A, 1).
        assert len(rows) == 2

    def test_observed_summed(self, sample_table):
        """Test that observed arrays are summed within groups."""
        result = count_observed_and_possible_by_group(
            sample_table,
            possible_expr=sample_table.poss,
            observed_expr=sample_table.obs,
        )
        rows = {r.context: r for r in result.collect()}

        # ACG group: [1,0] + [1,1] = [2,1]
        assert rows["ACG"].observed_variants == [2, 1]
        # TCG group: [0,0]
        assert rows["TCG"].observed_variants == [0, 0]

    def test_possible_summed(self, sample_table):
        """Test that possible counts are summed within groups."""
        result = count_observed_and_possible_by_group(
            sample_table,
            possible_expr=sample_table.poss,
            observed_expr=sample_table.obs,
        )
        rows = {r.context: r for r in result.collect()}

        assert rows["ACG"].possible_variants == 2
        assert rows["TCG"].possible_variants == 1

    def test_no_additional_grouping(self, sample_table):
        """Test grouping without methylation_level."""
        result = count_observed_and_possible_by_group(
            sample_table,
            possible_expr=sample_table.poss,
            observed_expr=sample_table.obs,
            additional_grouping=(),
        )
        rows = result.collect()

        # Without methylation_level, still two groups because context/ref/alt differ.
        assert len(rows) == 2

    def test_weight_exprs_dict(self, sample_table):
        """Test that weight_exprs produces a weighted sum field."""
        sample_table = sample_table.annotate(mu=0.5)
        result = count_observed_and_possible_by_group(
            sample_table,
            possible_expr=sample_table.poss,
            observed_expr=sample_table.obs,
            weight_exprs={"weighted_poss": sample_table.mu},
        )
        rows = {r.context: r for r in result.collect()}

        # ACG: poss=1*0.5 + poss=1*0.5 = 1.0
        assert abs(rows["ACG"].weighted_poss - 1.0) < 1e-6

    def test_additional_agg_sum_exprs(self, sample_table) -> None:
        """Test that additional_agg_sum_exprs sums scalar and array fields."""
        sample_table = sample_table.annotate(extra=1, extra_arr=[1, 2])
        result = count_observed_and_possible_by_group(
            sample_table,
            possible_expr=sample_table.poss,
            observed_expr=sample_table.obs,
            additional_agg_sum_exprs={
                "extra": sample_table.extra,
                "extra_arr": sample_table.extra_arr,
            },
        )
        rows = {r.context: r for r in result.collect()}

        assert rows["ACG"].extra == 2
        assert rows["TCG"].extra == 1
        assert rows["ACG"].extra_arr == [2, 4]
        assert rows["TCG"].extra_arr == [1, 2]


class TestGetConstraintGroupingExpr:
    """Test the get_constraint_grouping_expr function."""

    @pytest.fixture
    def vep_table(self):
        """Fixture to create a table with VEP annotation struct."""
        return hl.Table.parallelize(
            [
                {
                    "vep": hl.Struct(
                        most_severe_consequence="missense_variant",
                        lof=None,
                        polyphen_prediction="probably_damaging",
                        gene_symbol="BRCA1",
                        gene_id="ENSG00000012048",
                        transcript_id="ENST00000357654",
                        canonical=1,
                        mane_select="NM_007294.4",
                    ),
                },
                {
                    "vep": hl.Struct(
                        most_severe_consequence="stop_gained",
                        lof="HC",
                        polyphen_prediction=None,
                        gene_symbol="TP53",
                        gene_id="ENSG00000141510",
                        transcript_id="ENST00000269305",
                        canonical=0,
                        mane_select=None,
                    ),
                },
            ],
            hl.tstruct(
                vep=hl.tstruct(
                    most_severe_consequence=hl.tstr,
                    lof=hl.tstr,
                    polyphen_prediction=hl.tstr,
                    gene_symbol=hl.tstr,
                    gene_id=hl.tstr,
                    transcript_id=hl.tstr,
                    canonical=hl.tint32,
                    mane_select=hl.tstr,
                ),
            ),
        )

    def test_default_fields(self, vep_table):
        """Test that default groupings include annotation, modifier, gene, gene_id, transcript, canonical."""
        groupings = get_constraint_grouping_expr(vep_table.vep)

        assert set(groupings.keys()) == {
            "annotation",
            "modifier",
            "gene",
            "gene_id",
            "transcript",
            "canonical",
        }

    def test_modifier_uses_lof_over_polyphen(self, vep_table):
        """Test that modifier prefers lof when present, falls back to polyphen."""
        vep_table = vep_table.annotate(**get_constraint_grouping_expr(vep_table.vep))
        rows = vep_table.collect()

        # Row 0: lof is None, polyphen is "probably_damaging"
        assert rows[0].modifier == "probably_damaging"
        # Row 1: lof is "HC"
        assert rows[1].modifier == "HC"

    def test_modifier_falls_back_to_none_string(self):
        """Test that modifier is 'None' when both lof and polyphen are missing."""
        ht = hl.Table.parallelize(
            [
                {
                    "vep": hl.Struct(
                        most_severe_consequence="synonymous_variant",
                        lof=None,
                        polyphen_prediction=None,
                        gene_symbol="GENE1",
                        gene_id="ENSG00000000001",
                        transcript_id="ENST00000000001",
                        canonical=1,
                        mane_select=None,
                    ),
                },
            ],
            hl.tstruct(
                vep=hl.tstruct(
                    most_severe_consequence=hl.tstr,
                    lof=hl.tstr,
                    polyphen_prediction=hl.tstr,
                    gene_symbol=hl.tstr,
                    gene_id=hl.tstr,
                    transcript_id=hl.tstr,
                    canonical=hl.tint32,
                    mane_select=hl.tstr,
                ),
            ),
        )
        ht = ht.annotate(**get_constraint_grouping_expr(ht.vep))
        result = ht.collect()[0]

        assert result.modifier == "None"

    def test_canonical_is_boolean(self, vep_table):
        """Test that canonical is converted to a boolean."""
        vep_table = vep_table.annotate(**get_constraint_grouping_expr(vep_table.vep))
        rows = vep_table.collect()

        assert rows[0].canonical is True  # canonical=1
        assert rows[1].canonical is False  # canonical=0

    def test_include_mane_select(self, vep_table):
        """Test that mane_select is included when requested."""
        groupings = get_constraint_grouping_expr(
            vep_table.vep, include_mane_select_group=True
        )

        assert "mane_select" in groupings

        vep_table = vep_table.annotate(**groupings)
        rows = vep_table.collect()

        assert rows[0].mane_select is True  # has mane_select value
        assert rows[1].mane_select is False  # mane_select is None

    def test_exclude_transcript_and_canonical(self, vep_table):
        """Test that transcript and canonical can be excluded."""
        groupings = get_constraint_grouping_expr(
            vep_table.vep,
            include_transcript_group=False,
            include_canonical_group=False,
        )

        assert "transcript" not in groupings
        assert "canonical" not in groupings
        assert set(groupings.keys()) == {"annotation", "modifier", "gene", "gene_id"}

    def test_coverage_expr_included(self, vep_table):
        """Test that coverage is included when coverage_expr is provided."""
        vep_table = vep_table.annotate(cov=30)
        groupings = get_constraint_grouping_expr(
            vep_table.vep, coverage_expr=vep_table.cov
        )

        assert "coverage" in groupings

    def test_polyphen_missing_from_struct(self):
        """Test that missing polyphen_prediction field is handled gracefully."""
        ht = hl.Table.parallelize(
            [
                {
                    "vep": hl.Struct(
                        most_severe_consequence="stop_gained",
                        lof=None,
                        gene_symbol="GENE1",
                        gene_id="ENSG00000000001",
                        transcript_id="ENST00000000001",
                        canonical=1,
                        mane_select=None,
                    ),
                },
            ],
            hl.tstruct(
                vep=hl.tstruct(
                    most_severe_consequence=hl.tstr,
                    lof=hl.tstr,
                    gene_symbol=hl.tstr,
                    gene_id=hl.tstr,
                    transcript_id=hl.tstr,
                    canonical=hl.tint32,
                    mane_select=hl.tstr,
                ),
            ),
        )
        ht = ht.annotate(**get_constraint_grouping_expr(ht.vep))
        result = ht.collect()[0]

        # lof is None, polyphen is missing from struct → modifier should be "None"
        assert result.modifier == "None"


EXPONENTIAL_MODELS = {
    "autosome_or_par": [(0.0332, 0.9632, 0.346e8), (0.08, 0.9, 0.2e8)],
    "chrx_nonpar": [(0.0767, 0.9233, 0.211e8), (0.1, 0.85, 0.1e8)],
}
"""Exponential plateau model ``(c, c0, k)`` of each region and frequency entry."""

WEIGHTED_LINEAR = get_plateau_model_form("linear", weighted=True)
"""Linear plateau model form weighted by possible variants."""


def _exponential_ht() -> hl.Table:
    """
    Build a build_models input Table whose counts follow ``EXPONENTIAL_MODELS``.

    Each region has 20 high coverage points, the methylation levels of one
    substitution, each with its own mutation rate, and a low coverage point with
    nothing observed, which the plateau models must leave out.
    """
    rows = []
    for region, models in EXPONENTIAL_MODELS.items():
        for level, mu in enumerate(np.geomspace(0.1e-8, 14e-8, 20)):
            observed = [
                round(1e6 * (1 - c - c0 * math.exp(-k * mu))) for c, c0, k in models
            ]
            rows.append((level, float(mu), region, 40, observed))
        rows.append((0, 0.1e-8, region, 10, [0, 0]))

    return hl.Table.parallelize(
        [
            {
                "context": "ACA",
                "ref": "C",
                "alt": "T",
                "methylation_level": level,
                "mu_snp": mu,
                "cpg": False,
                "genomic_region": region,
                "cov": cov,
                "observed_variants": observed,
                "possible_variants": 1_000_000,
            }
            for level, mu, region, cov, observed in rows
        ],
        hl.tstruct(
            context=hl.tstr,
            ref=hl.tstr,
            alt=hl.tstr,
            methylation_level=hl.tint32,
            mu_snp=hl.tfloat64,
            cpg=hl.tbool,
            genomic_region=hl.tstr,
            cov=hl.tint32,
            observed_variants=hl.tarray(hl.tint64),
            possible_variants=hl.tint64,
        ),
    )


class TestBuildModels:
    """Test the build_models function."""

    @staticmethod
    def _models_ht(rows: List[dict]) -> hl.Table:
        """Build a minimal build_models input Table from (region, cov, obs) rows."""
        return hl.Table.parallelize(
            [
                {
                    "context": context,
                    "ref": "C",
                    "alt": "T",
                    "methylation_level": 0,
                    "mu_snp": mu,
                    "cpg": False,
                    "genomic_region": region,
                    "cov": cov,
                    "observed_variants": obs,
                    "possible_variants": 10,
                }
                for region, cov, obs in rows
                for context, mu in [("ACA", 1e-8), ("TCT", 2e-8)]
            ],
            hl.tstruct(
                context=hl.tstr,
                ref=hl.tstr,
                alt=hl.tstr,
                methylation_level=hl.tint32,
                mu_snp=hl.tfloat64,
                cpg=hl.tbool,
                genomic_region=hl.tstr,
                cov=hl.tint32,
                observed_variants=hl.tint64,
                possible_variants=hl.tint64,
            ),
        )

    AUTOSOME_ROWS = [
        ("autosome_or_par", 40, 5),
        ("autosome_or_par", 10, 1),
        ("autosome_or_par", 20, 3),
    ]

    def test_default_grouping_builds_coverage_model(self) -> None:
        """Test that the default grouping, which has no ``genomic_region``, works."""
        ht = self._models_ht(self.AUTOSOME_ROWS)
        coverage_model, plateau_models = build_models(ht, ht.cov)

        assert len(hl.eval(coverage_model)) == 2
        assert hl.eval(plateau_models) is not None

    def test_genomic_region_restricts_coverage_model(self) -> None:
        """Test that non-autosome/PAR sites are excluded when grouped by region."""

        def _coverage_model(rows: List[tuple]) -> List[float]:
            ht = self._models_ht(rows)
            model_group_expr = calibration_model_group_expr(
                ht.cov,
                ht.cpg,
                low_cov_cutoff=0,
                additional_grouping_exprs={"genomic_region": ht.genomic_region},
                cpg_in_high_only=True,
            )
            coverage_model, _ = build_models(
                ht, ht.cov, model_group_expr=model_group_expr
            )
            return hl.eval(coverage_model)

        # chrX rows with very different proportions observed must not change the model.
        chrx_rows = [("chrx_nonpar", 40, 10), ("chrx_nonpar", 15, 9)]
        assert _coverage_model(self.AUTOSOME_ROWS) == pytest.approx(
            _coverage_model(self.AUTOSOME_ROWS + chrx_rows)
        )

    def test_exponential_plateau_models(self) -> None:
        """
        Test the exponential plateau model of each model group and frequency entry.

        The model groups are the regions without ``cpg``, so CpG and non-CpG sites
        share a model, as in gnomad-constraint, and each region and entry has its own
        parameters, so a model fit to the wrong points fails.
        """
        ht = _exponential_ht()
        model_group_expr = hl.struct(
            high_or_low_coverage=hl.if_else(ht.cov >= 30, "high", "low"),
            model_group=hl.struct(genomic_region=ht.genomic_region),
        )
        _, plateau_models = build_models(
            ht,
            ht.cov,
            model_group_expr=model_group_expr,
            skip_coverage_model=True,
            plateau_model_form="exponential",
        )

        assert plateau_models.dtype == hl.tdict(
            hl.tstruct(genomic_region=hl.tstr),
            hl.tarray(hl.tstruct(c=hl.tfloat64, c0=hl.tfloat64, k=hl.tfloat64)),
        )
        models = hl.eval(plateau_models)
        assert {group.genomic_region for group in models} == set(EXPONENTIAL_MODELS)
        for group, group_models in models.items():
            expected = EXPONENTIAL_MODELS[group.genomic_region]
            assert len(group_models) == len(expected)
            for model, (c, c0, k) in zip(group_models, expected):
                assert [model.c, model.c0, model.k] == pytest.approx(
                    [c, c0, k], rel=1e-3
                )

    def test_exponential_plateau_models_with_array_possible(self) -> None:
        """
        Test exponential models when the possible counts are arrays too.

        Each frequency entry has its own possible counts, unequal across points (rising
        for one entry and falling for the other), so a fit given another entry's
        possible counts fails.
        """
        mu = np.geomspace(0.1e-8, 14e-8, 20)
        possible = [
            np.arange(1, 21, dtype=np.int64) * 20_000,
            np.arange(20, 0, -1, dtype=np.int64) * 3_000,
        ]
        rows = []
        expected = {}
        for region, models in EXPONENTIAL_MODELS.items():
            observed = [
                np.round(entry_possible * (1 - c - c0 * np.exp(-k * mu))).astype(
                    np.int64
                )
                for entry_possible, (c, c0, k) in zip(possible, models)
            ]
            expected[region] = [
                _fit_exponential_plateau_model(
                    mu, entry_possible, entry_observed, weighted=True
                )
                for entry_possible, entry_observed in zip(possible, observed)
            ]
            rows.extend(
                {
                    "context": "ACA",
                    "ref": "C",
                    "alt": "T",
                    "methylation_level": level,
                    "mu_snp": float(mu[level]),
                    "cpg": False,
                    "genomic_region": region,
                    "cov": 40,
                    "observed_variants": [int(entry[level]) for entry in observed],
                    "possible_variants": [int(entry[level]) for entry in possible],
                }
                for level in range(len(mu))
            )
        ht = hl.Table.parallelize(
            rows,
            hl.tstruct(
                context=hl.tstr,
                ref=hl.tstr,
                alt=hl.tstr,
                methylation_level=hl.tint32,
                mu_snp=hl.tfloat64,
                cpg=hl.tbool,
                genomic_region=hl.tstr,
                cov=hl.tint32,
                observed_variants=hl.tarray(hl.tint64),
                possible_variants=hl.tarray(hl.tint64),
            ),
        )
        _, plateau_models = build_models(
            ht,
            ht.cov,
            weighted=True,
            model_group_expr=hl.struct(
                high_or_low_coverage="high",
                model_group=hl.struct(genomic_region=ht.genomic_region),
            ),
            skip_coverage_model=True,
            plateau_model_form="exponential",
        )

        for group, group_models in hl.eval(plateau_models).items():
            for model, fit in zip(group_models, expected[group.genomic_region]):
                assert [model.c, model.c0, model.k] == pytest.approx(
                    [fit["c"], fit["c0"], fit["k"]], rel=1e-6
                )

    def test_exponential_skips_missing_points(self) -> None:
        """
        Test that a point with a missing mutation rate is left out of the exponential fit.

        ``hl.agg.linreg`` skips such a point for the lines; the exponential fit would
        otherwise raise on it.
        """
        ht = _exponential_ht()
        missing_ht = hl.Table.parallelize(
            [
                {
                    "context": "ACA",
                    "ref": "C",
                    "alt": "T",
                    "methylation_level": 99,
                    "mu_snp": None,
                    "cpg": False,
                    "genomic_region": "autosome_or_par",
                    "cov": 40,
                    "observed_variants": [5, 5],
                    "possible_variants": 1_000_000,
                }
            ],
            ht.row.dtype,
        )

        def _models(ht: hl.Table) -> Dict[hl.Struct, Any]:
            """Return the exponential plateau models of each region of ``ht``."""
            _, plateau_models = build_models(
                ht,
                ht.cov,
                model_group_expr=hl.struct(
                    high_or_low_coverage=hl.if_else(ht.cov >= 30, "high", "low"),
                    model_group=hl.struct(genomic_region=ht.genomic_region),
                ),
                skip_coverage_model=True,
                plateau_model_form="exponential",
            )
            return hl.eval(plateau_models)

        assert _models(ht.union(missing_ht)) == _models(ht)

    def test_exponential_with_no_points(self, caplog: pytest.LogCaptureFixture) -> None:
        """
        Test that a group with no points to fit gets a missing model, as the lines do.

        Every chrX point has a missing mutation rate, so its models were the model of
        nothing observed (``c = 1``), which gave expected counts of 0. The other
        region's models are still fit.
        """
        ht = _exponential_ht()
        ht = ht.annotate(
            mu_snp=hl.or_missing(ht.genomic_region != "chrx_nonpar", ht.mu_snp)
        )

        def _models(form: str) -> Dict[hl.Struct, Any]:
            """Return the plateau models of ``form`` of each region of ``ht``."""
            _, plateau_models = build_models(
                ht,
                ht.cov,
                model_group_expr=hl.struct(
                    high_or_low_coverage=hl.if_else(ht.cov >= 30, "high", "low"),
                    model_group=hl.struct(genomic_region=ht.genomic_region),
                ),
                skip_coverage_model=True,
                plateau_model_form=form,
            )
            return hl.eval(plateau_models)

        with caplog.at_level(logging.WARNING, logger="constraint_utils"):
            models = _models("exponential")

        chrx = hl.Struct(genomic_region="chrx_nonpar")
        assert models[chrx] == [None, None]
        assert _models("linear")[chrx] == [None, None]
        for model, (c, c0, k) in zip(
            models[hl.Struct(genomic_region="autosome_or_par")],
            EXPONENTIAL_MODELS["autosome_or_par"],
        ):
            assert [model.c, model.c0, model.k] == pytest.approx([c, c0, k], rel=1e-3)
        messages = [m for m in caplog.messages if "no points to fit" in m]
        assert len(messages) == 2
        assert all("chrx_nonpar" in m for m in messages)

        # Applied, the missing models give chrX missing expected variants.
        model_type = hl.tarray(PLATEAU_MODEL_FORMS["exponential"].model_type)
        expected = {
            region: hl.eval(
                apply_models(
                    hl.float64(1e-8),
                    hl.literal(models[hl.Struct(genomic_region=region)], model_type),
                    hl.int64(1000),
                    coverage_expr=hl.int32(40),
                    cpg_expr=hl.bool(False),
                ).expected_variants
            )
            for region in EXPONENTIAL_MODELS
        }
        assert expected["chrx_nonpar"] == [None, None]
        assert None not in expected["autosome_or_par"]

    def test_exponential_with_no_points_and_scalar_counts(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test a group with no points when the counts are scalars, one model per group.

        chrX gets a single missing model, and its warning names the group alone, with
        no frequency entry.
        """
        ht = self._models_ht(self.AUTOSOME_ROWS + [("chrx_nonpar", 40, 7)])
        ht = ht.annotate(
            mu_snp=hl.or_missing(ht.genomic_region != "chrx_nonpar", ht.mu_snp)
        )
        with caplog.at_level(logging.WARNING, logger="constraint_utils"):
            _, plateau_models = build_models(
                ht,
                ht.cov,
                model_group_expr=hl.struct(
                    high_or_low_coverage=hl.if_else(ht.cov >= 30, "high", "low"),
                    model_group=hl.struct(genomic_region=ht.genomic_region),
                ),
                skip_coverage_model=True,
                plateau_model_form="exponential",
            )
            models = hl.eval(plateau_models)

        assert models[hl.Struct(genomic_region="chrx_nonpar")] is None
        assert models[hl.Struct(genomic_region="autosome_or_par")] is not None
        messages = [m for m in caplog.messages if "no points to fit" in m]
        assert len(messages) == 1
        assert "chrx_nonpar" in messages[0]
        assert "frequency entry" not in messages[0]

    def test_exponential_not_converged_warning(
        self, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test that a fit that didn't converge is logged with its group and entry.

        Every fit is made to report that it didn't converge, so each region and
        frequency entry gets one warning that names it, and its model is still kept.
        """
        monkeypatch.setattr(
            constraint_models,
            "_fit_exponential_plateau_model",
            lambda *args, **kwargs: {"c": 0.1, "c0": 0.5, "k": 1.0, "converged": False},
        )
        ht = _exponential_ht()
        with caplog.at_level(logging.WARNING, logger="constraint_utils"):
            _, plateau_models = build_models(
                ht,
                ht.cov,
                model_group_expr=hl.struct(
                    high_or_low_coverage=hl.if_else(ht.cov >= 30, "high", "low"),
                    model_group=hl.struct(genomic_region=ht.genomic_region),
                ),
                skip_coverage_model=True,
                plateau_model_form="exponential",
            )
            models = hl.eval(plateau_models)

        messages = [m for m in caplog.messages if "didn't converge" in m]
        assert len(messages) == 4
        for region in EXPONENTIAL_MODELS:
            for entry in range(2):
                assert any(
                    region in m and f"frequency entry {entry}" in m for m in messages
                )
        assert models[hl.Struct(genomic_region="chrx_nonpar")][1] == hl.Struct(
            c=0.1, c0=0.5, k=1.0
        )

    def test_not_converged_warning_names_the_form(
        self, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test that with several forms, each fit's warning names its form.

        A weighted and an unweighted exponential form are fit in one pass, so the
        model group and frequency entry alone wouldn't say which fit it was.
        """
        monkeypatch.setattr(
            constraint_models,
            "_fit_exponential_plateau_model",
            lambda *args, **kwargs: {"c": 0.1, "c0": 0.5, "k": 1.0, "converged": False},
        )
        ht = _exponential_ht()
        with caplog.at_level(logging.WARNING, logger="constraint_utils"):
            build_models(
                ht,
                ht.cov,
                model_group_expr=hl.struct(
                    high_or_low_coverage=hl.if_else(ht.cov >= 30, "high", "low"),
                    model_group=hl.struct(genomic_region=ht.genomic_region),
                ),
                skip_coverage_model=True,
                plateau_model_form={
                    "weighted": "exponential",
                    "unweighted": get_plateau_model_form("exponential", weighted=False),
                },
            )

        messages = [m for m in caplog.messages if "didn't converge" in m]
        assert len(messages) == 8
        for name in ("weighted", "unweighted"):
            prefix = f"The exponential plateau model of form {name!r}, "
            assert sum(m.startswith(prefix) for m in messages) == 4

    @pytest.mark.parametrize("weighted", [False, True])
    def test_linear_plateau_models(self, weighted: bool) -> None:
        """
        Test the linear plateau model of each model group and frequency entry.

        Each is the least squares line of the proportion observed on the mutation rate
        through the high coverage points, so a model fit to the low coverage point or
        to the wrong entry fails. The points have unequal possible counts, so the
        default unweighted line and the line weighted by possible counts differ.
        """
        ht = _exponential_ht()
        # Scale each point's counts by its methylation level + 1, keeping its
        # proportion observed.
        scale = ht.methylation_level + 1
        ht = ht.annotate(
            observed_variants=ht.observed_variants.map(lambda o: o * scale),
            possible_variants=ht.possible_variants * scale,
        )
        model_group_expr = hl.struct(
            high_or_low_coverage=hl.if_else(ht.cov >= 30, "high", "low"),
            model_group=hl.struct(genomic_region=ht.genomic_region),
        )
        _, plateau_models = build_models(
            ht,
            ht.cov,
            weighted=weighted,
            model_group_expr=model_group_expr,
            skip_coverage_model=True,
        )

        mu = np.geomspace(0.1e-8, 14e-8, 20)
        possible = 1e6 * np.arange(1, 21)
        for group, group_models in hl.eval(plateau_models).items():
            expected = EXPONENTIAL_MODELS[group.genomic_region]
            assert len(group_models) == len(expected)
            for model, (c, c0, k) in zip(group_models, expected):
                proportion = np.round(1e6 * (1 - c - c0 * np.exp(-k * mu))) / 1e6
                slope, intercept = np.polyfit(
                    mu, proportion, 1, w=np.sqrt(possible) if weighted else None
                )
                assert model == pytest.approx([intercept, slope], rel=1e-6)

    def test_exponential_coverage_model_matches_linear(self) -> None:
        """
        Test that the coverage model doesn't depend on the plateau model form.

        With single counts, each exponential plateau model is a struct, not an array.
        """
        ht = self._models_ht(self.AUTOSOME_ROWS)
        coverage_model, _ = build_models(ht, ht.cov)
        exponential_coverage_model, plateau_models = build_models(
            ht, ht.cov, plateau_model_form="exponential"
        )

        assert hl.eval(exponential_coverage_model) == pytest.approx(
            hl.eval(coverage_model)
        )
        assert plateau_models.dtype.value_type == hl.tstruct(
            c=hl.tfloat64, c0=hl.tfloat64, k=hl.tfloat64
        )
        # Both high coverage points have 5 of 10 possible variants observed, so the
        # fit is flat at 0.5 (its parameters aren't identifiable, but its value is).
        (model,) = hl.eval(plateau_models).values()
        for mu in (1e-8, 2e-8):
            assert 1 - model.c - model.c0 * math.exp(-model.k * mu) == pytest.approx(
                0.5, abs=1e-6
            )

    def test_unknown_plateau_model_form(self) -> None:
        """Test that an unknown form raises."""
        ht = self._models_ht(self.AUTOSOME_ROWS)
        with pytest.raises(ValueError, match="Unknown plateau model form"):
            build_models(ht, ht.cov, plateau_model_form="quadratic")

    @pytest.mark.parametrize("plateau_model_form", [[], {}])
    def test_no_plateau_model_forms(self, plateau_model_form: Any) -> None:
        """Test that an empty list or dict of forms raises a clear error, not Hail's."""
        ht = self._models_ht(self.AUTOSOME_ROWS)
        with pytest.raises(ValueError, match="at least one form"):
            build_models(ht, ht.cov, plateau_model_form=plateau_model_form)

    def test_plateau_model_form_of_none(self) -> None:
        """
        Test that a form of None raises a clear error.

        It would otherwise go on to the lookup by model type and say it can't tell the
        form of models of type None.
        """
        ht = self._models_ht(self.AUTOSOME_ROWS)
        with pytest.raises(ValueError, match="plateau_model_form is required"):
            build_models(ht, ht.cov, plateau_model_form=None)
        with pytest.raises(ValueError, match="plateau_model_form is required"):
            get_plateau_model_form(None)

    @staticmethod
    def _noisy_ht() -> Tuple[hl.Table, np.ndarray, np.ndarray, np.ndarray]:
        """
        Build a build_models input Table of noisy counts with unequal possible counts.

        The weighted and unweighted models of these points differ, for both forms.

        :return: The Table, and the mutation rates, possible counts, and observed
            counts of its points.
        """
        rng = np.random.default_rng(0)
        mu = np.geomspace(0.1e-8, 14e-8, 15)
        possible = rng.integers(200, 200_000, len(mu))
        observed = rng.binomial(possible, 1 - 0.03 - 0.95 * np.exp(-0.4e8 * mu))
        ht = hl.Table.parallelize(
            [
                {
                    "context": "ACA",
                    "ref": "C",
                    "alt": "T",
                    "methylation_level": level,
                    "mu_snp": float(m),
                    "cpg": False,
                    "cov": 40,
                    "observed_variants": int(o),
                    "possible_variants": int(p),
                }
                for level, (m, p, o) in enumerate(zip(mu, possible, observed))
            ],
            hl.tstruct(
                context=hl.tstr,
                ref=hl.tstr,
                alt=hl.tstr,
                methylation_level=hl.tint32,
                mu_snp=hl.tfloat64,
                cpg=hl.tbool,
                cov=hl.tint32,
                observed_variants=hl.tint64,
                possible_variants=hl.tint64,
            ),
        )
        return ht, mu, possible, observed

    @pytest.mark.parametrize("weighted", [None, False, True])
    def test_weighted_exponential_plateau_models(
        self, weighted: Optional[bool]
    ) -> None:
        """
        Test that ``weighted`` reaches the exponential fit, which is weighted by default.

        The points have unequal possible counts and noisy observed counts, so the
        weighted and unweighted fits differ, and each must match the fit of the same
        points with the same weighting. None keeps the exponential form's weighting.
        """
        ht, mu, possible, observed = self._noisy_ht()
        _, plateau_models = build_models(
            ht,
            ht.cov,
            weighted=weighted,
            skip_coverage_model=True,
            plateau_model_form="exponential",
        )

        (model,) = hl.eval(plateau_models).values()
        is_weighted = True if weighted is None else weighted
        fit = _fit_exponential_plateau_model(
            mu, possible, observed, weighted=is_weighted
        )
        other = _fit_exponential_plateau_model(
            mu, possible, observed, weighted=not is_weighted
        )
        assert [model.c, model.c0, model.k] == pytest.approx(
            [fit["c"], fit["c0"], fit["k"]], rel=1e-6
        )
        assert model.k != pytest.approx(other["k"], rel=1e-3)

    @pytest.mark.parametrize(
        "weighted, plateau_model_form, linear_weighted, exponential_weighted",
        [
            (None, ["linear", "exponential"], False, True),
            (True, ["linear", "exponential"], True, True),
            (False, ["linear", "exponential"], False, False),
            (
                None,
                {"linear": WEIGHTED_LINEAR, "exponential": "exponential"},
                True,
                True,
            ),
            (
                False,
                {"linear": WEIGHTED_LINEAR, "exponential": "exponential"},
                False,
                False,
            ),
        ],
    )
    def test_weighting_of_several_forms(
        self,
        weighted: Optional[bool],
        plateau_model_form: Any,
        linear_weighted: bool,
        exponential_weighted: bool,
    ) -> None:
        """
        Test the weighting of each form when several are built in one pass.

        ``weighted=None`` keeps each form's own weighting: the lines unweighted, the
        exponential weighted, or a form's weighting changed by
        ``get_plateau_model_form``. True or False applies to every form.
        """
        ht, mu, possible, observed = self._noisy_ht()
        _, plateau_models = build_models(
            ht,
            ht.cov,
            weighted=weighted,
            skip_coverage_model=True,
            plateau_model_form=plateau_model_form,
        )
        models = hl.eval(plateau_models)

        (line,) = models["linear"].values()
        slope, intercept = np.polyfit(
            mu,
            observed / possible,
            1,
            w=np.sqrt(possible) if linear_weighted else None,
        )
        assert line == pytest.approx([intercept, slope], rel=1e-6)
        (exponential,) = models["exponential"].values()
        fit = _fit_exponential_plateau_model(
            mu, possible, observed, weighted=exponential_weighted
        )
        assert [exponential.c, exponential.c0, exponential.k] == pytest.approx(
            [fit["c"], fit["c0"], fit["k"]], rel=1e-6
        )


class TestFitExponentialPlateauModel:
    """Test the _fit_exponential_plateau_model function."""

    # 92 points at the mutation rates of most contexts and 12 at those of methylated
    # CpG transitions, which have fewer possible variants.
    MU = np.concatenate(
        [np.geomspace(0.09e-8, 2e-8, 92), np.linspace(2.5e-8, 14e-8, 12)]
    )
    POSSIBLE = np.concatenate([np.full(92, 200_000.0), np.full(12, 30_000.0)])

    AUTOSOME_MODEL = (0.0332, 0.9632, 0.346e8)
    """An autosome-like model ``(c, c0, k)``, with ``k`` per unit mu."""

    SPARSE = (
        np.array([1.5e-9, 2.3e-9, 7.3e-9, 1.14e-8, 1.34e-8, 2.64e-8, 3.82e-8, 8.34e-8]),
        np.array([1251, 117, 229, 14389, 1114, 78844, 4248, 30198], dtype=np.float64),
        np.array([137, 31, 132, 8625, 814, 78443, 3832, 21932], dtype=np.float64),
    )
    """Sparse counts ``(mu, possible, observed)`` on which some starts stop early."""

    @classmethod
    def _observed(cls, c: float, c0: float, k: float) -> np.ndarray:
        """Return the observed counts the model gives, rounded to integers."""
        return np.round(cls.POSSIBLE * (1 - c - c0 * np.exp(-k * cls.MU)))

    @staticmethod
    def _log_likelihood(
        fit: Dict[str, Any],
        mu: np.ndarray,
        possible: np.ndarray,
        observed: np.ndarray,
    ) -> float:
        """Return the binomial log-likelihood of a fit, without its constant term."""
        p = 1 - fit["c"] - fit["c0"] * np.exp(-fit["k"] * mu)
        return float(
            np.sum(observed * np.log(p) + (possible - observed) * np.log1p(-p))
        )

    def test_several_starting_points(self) -> None:
        """
        Test that the best of the starting points is kept on sparse counts.

        On these counts, the first starting point alone stops at a flat model (``c0``
        near 0) about 4,600 log-likelihood units worse, and still reports convergence,
        so a fit that kept the first start, or any single one, fails.
        """
        fit = _fit_exponential_plateau_model(*self.SPARSE)
        first_start = _fit_exponential_plateau_model(
            *self.SPARSE, starting_points=(_EXPONENTIAL_PLATEAU_STARTING_POINTS[0],)
        )

        assert [fit["c"], fit["c0"], fit["k"]] == pytest.approx(
            [0.0891, 0.9109, 1.672e8], rel=1e-3
        )
        assert first_start["converged"] and first_start["c0"] < 1e-6
        assert self._log_likelihood(fit, *self.SPARSE) > (
            self._log_likelihood(first_start, *self.SPARSE) + 1000
        )

    def test_noisy_counts(self) -> None:
        """
        Test the fit on noisy counts with unequal possible variants.

        It matches a constrained fit of the same likelihood in ``c``, ``c0``, and
        ``k`` directly (SLSQP), and its likelihood is at least as high.
        """
        rng = np.random.default_rng(3)
        c, c0, k = self.AUTOSOME_MODEL
        possible = rng.integers(500, 300_000, len(self.MU)).astype(np.float64)
        observed = rng.binomial(
            possible.astype(np.int64), 1 - c - c0 * np.exp(-k * self.MU)
        ).astype(np.float64)
        fit = _fit_exponential_plateau_model(self.MU, possible, observed)

        mean_mu = np.average(self.MU, weights=possible)

        def _neg_log_likelihood(params: np.ndarray) -> float:
            """Return the negative log-likelihood per possible variant of c, c0, k."""
            params_fit = {"c": params[0], "c0": params[1], "k": params[2] / mean_mu}
            return (
                -self._log_likelihood(params_fit, self.MU, possible, observed)
                / possible.sum()
            )

        other = scipy.optimize.minimize(
            _neg_log_likelihood,
            [0.05, 0.9, 0.3],
            method="SLSQP",
            bounds=[(1e-9, 1), (0, 1), (1e-6, 100)],
            constraints=[{"type": "ineq", "fun": lambda params: 1 - sum(params[:2])}],
            options={"ftol": 1e-15, "maxiter": 1000},
        )

        assert other.success
        assert [fit["c"], fit["c0"], fit["k"]] == pytest.approx(
            [other.x[0], other.x[1], other.x[2] / mean_mu], rel=1e-4
        )
        assert self._log_likelihood(fit, self.MU, possible, observed) >= (
            -other.fun * possible.sum() - 1e-6
        )

    @pytest.mark.parametrize(
        "c, c0, k",
        # The second has a probability of 0.07 at a mu of 0.
        [AUTOSOME_MODEL, (0.03, 0.9, 0.5e8)],
    )
    def test_recovers_parameters(self, c: float, c0: float, k: float) -> None:
        """Test that the fit recovers the parameters that gave the counts."""
        fit = _fit_exponential_plateau_model(
            self.MU, self.POSSIBLE, self._observed(c, c0, k)
        )

        assert fit["converged"]
        assert [fit["c"], fit["c0"], fit["k"]] == pytest.approx([c, c0, k], rel=1e-3)

    def test_reaches_c0_bound(self) -> None:
        """
        Test that the fit reaches ``c0 = 1 - c``, a probability of 0 at a mu of 0.

        The counts come from a model on the bound, which a fit of
        ``c0 = (1 - c) * expit(t)`` could only approach.
        """
        fit = _fit_exponential_plateau_model(
            self.MU, self.POSSIBLE, self._observed(0.0767, 0.9233, 0.211e8)
        )

        assert fit["c"] + fit["c0"] == pytest.approx(1.0, abs=1e-6)
        assert fit["k"] == pytest.approx(0.211e8, rel=1e-3)

    @pytest.mark.parametrize("start", [(0.9, 0.1, 100.0), (0.5, 0.5, 0.001)])
    def test_far_starting_point(self, start: Tuple[float, float, float]) -> None:
        """Test that a starting point far from the fit still reaches it."""
        observed = self._observed(*self.AUTOSOME_MODEL)
        fit = _fit_exponential_plateau_model(
            self.MU, self.POSSIBLE, observed, starting_points=(start,)
        )
        expected = _fit_exponential_plateau_model(self.MU, self.POSSIBLE, observed)

        for param in ["c", "c0", "k"]:
            assert fit[param] == pytest.approx(expected[param], rel=1e-5)

    def test_units_of_mu(self) -> None:
        """Test that the fit doesn't depend on the units of mu, and ``k`` is per unit."""
        observed = self._observed(*self.AUTOSOME_MODEL)
        fit = _fit_exponential_plateau_model(self.MU, self.POSSIBLE, observed)
        fit_per_1e8 = _fit_exponential_plateau_model(
            self.MU * 1e8, self.POSSIBLE, observed
        )

        assert fit_per_1e8["c"] == pytest.approx(fit["c"], rel=1e-6)
        assert fit_per_1e8["c0"] == pytest.approx(fit["c0"], rel=1e-6)
        assert fit_per_1e8["k"] == pytest.approx(fit["k"] * 1e-8, rel=1e-6)

    def test_unweighted(self) -> None:
        """
        Test that the unweighted fit counts every point the same.

        It matches the weighted fit of the same proportions observed with equal
        possible counts, and differs from the weighted fit of the original counts.
        """
        rng = np.random.default_rng(0)
        possible = rng.integers(100, 100_000, len(self.MU)).astype(np.float64)
        c, c0, k = self.AUTOSOME_MODEL
        observed = rng.binomial(
            possible.astype(np.int64), 1 - c - c0 * np.exp(-k * self.MU)
        ).astype(np.float64)

        unweighted = _fit_exponential_plateau_model(
            self.MU, possible, observed, weighted=False
        )
        equal = _fit_exponential_plateau_model(
            self.MU, np.full_like(possible, 1000.0), 1000 * observed / possible
        )
        weighted = _fit_exponential_plateau_model(self.MU, possible, observed)

        for param in ["c", "c0", "k"]:
            assert unweighted[param] == pytest.approx(equal[param], rel=1e-6)
        assert unweighted["k"] != pytest.approx(weighted["k"], rel=1e-3)

    def test_no_observed_variants(self) -> None:
        """Test that no observed variants give a model of 0 at every mu, as a line does."""
        fit = _fit_exponential_plateau_model(
            self.MU, self.POSSIBLE, np.zeros_like(self.MU)
        )

        assert fit == {"c": 1.0, "c0": 0.0, "k": 0.0, "converged": True}

    @classmethod
    def _counts_with_mu_of_zero(cls) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        """Return ``(mu, possible, observed)`` of ``AUTOSOME_MODEL`` and a mu of 0."""
        c, c0, k = cls.AUTOSOME_MODEL
        return (
            np.append(cls.MU, 0.0),
            np.append(cls.POSSIBLE, 200_000.0),
            np.append(cls._observed(c, c0, k), round(200_000 * (1 - c - c0))),
        )

    def test_mutation_rate_of_zero(self) -> None:
        """
        Test that a point with a mu of 0 is fit, where the model is ``1 - c - c0``.

        A group with nothing observed in the mutation rate calculation gets a mu of 0,
        as can happen with the mutation rates of a small region.
        """
        fit = _fit_exponential_plateau_model(*self._counts_with_mu_of_zero())

        assert fit["converged"]
        assert [fit["c"], fit["c0"], fit["k"]] == pytest.approx(
            list(self.AUTOSOME_MODEL), rel=1e-3
        )

    def test_overflow_gives_no_numpy_warnings(self) -> None:
        """
        Test that a fit whose starts push ``k`` past the float range warns nothing.

        Every point is saturated, including the one at a mu of 0, so the default
        starts push ``k`` until ``k * mu`` overflows and is undefined at the mu of 0.
        numpy would print hundreds of overflow and invalid-value warnings about them
        on the driver. The fit still gives a proportion of 1 at every mu.
        """
        mu = [0.0, 1e-8, 2e-8]
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            fit = _fit_exponential_plateau_model(mu, [10, 1000, 1000], [10, 1000, 1000])

        for x in mu:
            assert 1 - fit["c"] - fit["c0"] * math.exp(-fit["k"] * x) == pytest.approx(
                1.0, abs=1e-6
            )

    @pytest.mark.parametrize(
        "mu, possible, observed",
        [
            ([1e-8, 2e-8], [10, 10], [1]),
            ([1e-8, -2e-8], [10, 10], [1, 1]),
            ([0.0, 0.0], [10, 10], [1, 1]),
            ([1e-8, 2e-8], [10, 10], [1, 11]),
        ],
    )
    def test_invalid_input(
        self, mu: List[float], possible: List[int], observed: List[int]
    ) -> None:
        """
        Test that invalid inputs raise.

        They are mismatched lengths, a negative mu, no positive mu, and more observed
        than possible.
        """
        with pytest.raises(ValueError):
            _fit_exponential_plateau_model(mu, possible, observed)


class TestPlateauModelForms:
    """Test building and applying plateau model forms through ``PlateauModelForm``."""

    @staticmethod
    def _build(
        plateau_model_form: Any,
    ) -> Tuple[hl.Table, hl.expr.Expression]:
        """Build the plateau models of each region of ``_exponential_ht``."""
        ht = _exponential_ht()
        model_group_expr = hl.struct(
            high_or_low_coverage=hl.if_else(ht.cov >= 30, "high", "low"),
            model_group=hl.struct(genomic_region=ht.genomic_region),
        )
        _, plateau_models = build_models(
            ht,
            ht.cov,
            model_group_expr=model_group_expr,
            skip_coverage_model=True,
            plateau_model_form=plateau_model_form,
        )
        return ht, plateau_models

    def test_get_plateau_model_form(self) -> None:
        """
        Test that ``get_plateau_model_form`` changes only the form it returns.

        The forms in ``PLATEAU_MODEL_FORMS`` keep their weighting: the lines
        unweighted, and the exponential weighted.
        """
        weighted_linear = get_plateau_model_form("linear", weighted=True)
        unweighted_exponential = get_plateau_model_form(
            PLATEAU_MODEL_FORMS["exponential"], weighted=False
        )

        assert weighted_linear == PLATEAU_MODEL_FORMS["linear"]._replace(weighted=True)
        assert unweighted_exponential == PLATEAU_MODEL_FORMS["exponential"]._replace(
            weighted=False
        )
        assert not PLATEAU_MODEL_FORMS["linear"].weighted
        assert PLATEAU_MODEL_FORMS["exponential"].weighted
        assert (
            get_plateau_model_form("exponential") == PLATEAU_MODEL_FORMS["exponential"]
        )
        assert get_plateau_model_form(weighted_linear) == weighted_linear

        by_region = get_plateau_model_form(
            "exponential", model_group_fields=["genomic_region"]
        )
        assert by_region.model_group_fields == ("genomic_region",)
        assert get_plateau_model_form(
            "exponential", model_group_fields="genomic_region"
        ).model_group_fields == ("genomic_region",)
        assert get_plateau_model_form(by_region, weighted=False) == by_region._replace(
            weighted=False
        )
        assert PLATEAU_MODEL_FORMS["exponential"].model_group_fields is None

    def test_forms_at_different_groupings(self) -> None:
        """
        Test that forms fit at different groupings are built in one pass.

        The lines are fit per CpG status and region, weighted, and the exponential
        models per region, unweighted, and each form's models match building that
        form alone with its own grouping and weighting. The points have unequal
        possible counts and perturbed proportions, so each form's weighted and
        unweighted models differ.
        """
        ht = _exponential_ht()
        scale = ht.methylation_level + 1
        noise = 1 + 0.02 * (ht.methylation_level % 3 - 1)
        ht = ht.annotate(
            cpg=ht.methylation_level >= 10,
            possible_variants=ht.possible_variants * scale,
            observed_variants=ht.observed_variants.map(
                lambda o: hl.int64(hl.floor(o * scale * noise))
            ),
        )
        by_cpg_and_region = hl.struct(cpg=ht.cpg, genomic_region=ht.genomic_region)
        by_region = hl.struct(genomic_region=ht.genomic_region)
        weighted_lines = get_plateau_model_form("linear", weighted=True)
        unweighted_exponential = get_plateau_model_form("exponential", weighted=False)

        def _build(model_group_expr: hl.expr.StructExpression, form: Any) -> Any:
            """Return the plateau models of ``form`` built per ``model_group_expr``."""
            _, plateau_models = build_models(
                ht,
                ht.cov,
                model_group_expr=hl.struct(
                    high_or_low_coverage=hl.if_else(ht.cov >= 30, "high", "low"),
                    model_group=model_group_expr,
                ),
                skip_coverage_model=True,
                plateau_model_form=form,
            )
            return hl.eval(plateau_models)

        models = _build(
            by_cpg_and_region,
            {
                "linear": weighted_lines,
                "exponential": get_plateau_model_form(
                    unweighted_exponential, model_group_fields=("genomic_region",)
                ),
            },
        )

        assert len(models["linear"]) == 4
        assert models["linear"] == _build(by_cpg_and_region, weighted_lines)
        assert set(models["exponential"]) == {
            hl.Struct(genomic_region=region) for region in EXPONENTIAL_MODELS
        }
        assert models["exponential"] == _build(by_region, unweighted_exponential)

        # The other weighting gives other models, so a form that lost its weighting
        # in the pass would fail above.
        group = hl.Struct(cpg=True, genomic_region="autosome_or_par")
        unweighted_line = _build(by_cpg_and_region, "linear")[group][0]
        assert models["linear"][group][0][1] != pytest.approx(
            unweighted_line[1], rel=1e-3
        )
        region = hl.Struct(genomic_region="autosome_or_par")
        weighted_exponential = _build(by_region, "exponential")[region][0]
        assert models["exponential"][region][0].k != pytest.approx(
            weighted_exponential.k, rel=1e-3
        )

    def test_get_plateau_models_for_group(self) -> None:
        """
        Test looking up and applying one site's models of forms at different groupings.

        The lines are keyed by CpG status and region and the exponential models by
        region, so the lookup selects each form's own fields from the full model
        group. A missing model group gets missing models and expected variants, as
        ``apply_models``' note says. A group with no model, or a model group without
        one of the key fields, raises.
        """
        ht = _exponential_ht()
        ht = ht.annotate(cpg=ht.methylation_level >= 10)
        _, plateau_models = build_models(
            ht,
            ht.cov,
            model_group_expr=hl.struct(
                high_or_low_coverage=hl.if_else(ht.cov >= 30, "high", "low"),
                model_group=hl.struct(cpg=ht.cpg, genomic_region=ht.genomic_region),
            ),
            skip_coverage_model=True,
            plateau_model_form={
                "linear": "linear",
                "exponential": get_plateau_model_form(
                    "exponential", model_group_fields=("genomic_region",)
                ),
            },
        )
        models = hl.eval(plateau_models)
        group = hl.Struct(cpg=True, genomic_region="chrx_nonpar")
        site_models_expr = get_plateau_models_for_group(
            plateau_models, hl.literal(group)
        )

        site_models = hl.eval(site_models_expr)
        assert site_models.linear == models["linear"][group]
        assert (
            site_models.exponential == models["exponential"][
                hl.Struct(genomic_region="chrx_nonpar")
            ]
        )
        applied = hl.eval(
            apply_models(
                hl.float64(1e-8),
                site_models_expr,
                hl.int64(1000),
                coverage_expr=hl.int32(40),
                cpg_expr=hl.bool(True),
            )
        )
        for entry, (exponential, (intercept, slope)) in enumerate(
            zip(site_models.exponential, site_models.linear)
        ):
            ppo = 1 - exponential.c - exponential.c0 * math.exp(-exponential.k * 1e-8)
            assert applied.expected_variants.exponential[entry] == pytest.approx(
                1000 * ppo
            )
            assert applied.expected_variants.linear[entry] == pytest.approx(
                1000 * (intercept + slope * 1e-8)
            )

        no_group_models_expr = get_plateau_models_for_group(
            plateau_models,
            hl.missing(hl.tstruct(cpg=hl.tbool, genomic_region=hl.tstr)),
        )
        assert hl.eval(no_group_models_expr) == hl.Struct(linear=None, exponential=None)
        no_group_expected = hl.eval(
            apply_models(
                hl.float64(1e-8),
                no_group_models_expr,
                hl.int64(1000),
                coverage_expr=hl.int32(40),
                cpg_expr=hl.bool(True),
            ).expected_variants
        )
        assert no_group_expected == hl.Struct(linear=None, exponential=None)

        absent = hl.Struct(cpg=True, genomic_region="chry_nonpar")
        with pytest.raises(Exception, match="No plateau model for model group"):
            hl.eval(get_plateau_models_for_group(plateau_models, hl.literal(absent)))
        with pytest.raises(ValueError, match="cpg"):
            get_plateau_models_for_group(
                plateau_models, hl.literal(hl.Struct(genomic_region="chrx_nonpar"))
            )

    def test_model_types_differ(self) -> None:
        """
        Test that no two forms in PLATEAU_MODEL_FORMS share a model type.

        Models applied without their form, such as saved models, are matched to a
        form by their type, so a shared type would make applying them raise.
        """
        model_types = [
            str(model_type)
            for form in PLATEAU_MODEL_FORMS.values()
            for model_type in (form.model_type, hl.tarray(form.model_type))
        ]

        assert len(set(model_types)) == len(model_types)

    def test_custom_form(self) -> None:
        """
        Test that a form not in PLATEAU_MODEL_FORMS can be built and applied.

        The form is a proportion observed of ``c * mu``, with ``c`` the observed
        variants per unit of mutation rate. Applying its models needs the form, since
        their type doesn't name it.
        """
        proportional = PlateauModelForm(
            model_type=hl.tstruct(rate=hl.tfloat64),
            agg=lambda mu, observed, possible, weighted: hl.struct(
                rate=hl.agg.sum(observed) / hl.agg.sum(possible * mu)
            ),
            apply=lambda model, mu: model.rate * mu,
        )
        ht, plateau_models = self._build(proportional)
        models = hl.eval(plateau_models)

        high = ht.filter(ht.cov >= 30).collect()
        for region in EXPONENTIAL_MODELS:
            points = [row for row in high if row.genomic_region == region]
            for entry, model in enumerate(models[hl.Struct(genomic_region=region)]):
                rate = sum(row.observed_variants[entry] for row in points) / sum(
                    row.possible_variants * row.mu_snp for row in points
                )
                assert model.rate == pytest.approx(rate)

        model = plateau_models[hl.Struct(genomic_region="autosome_or_par")]
        applied = apply_plateau_models(hl.float64(1e-8), model, proportional)
        assert hl.eval(applied) == pytest.approx(
            [m.rate * 1e-8 for m in hl.eval(model)]
        )
        with pytest.raises(ValueError, match="plateau_model_form"):
            apply_plateau_models(hl.float64(1e-8), model)

    def test_several_forms(self) -> None:
        """
        Test that several forms are built in one pass and applied side by side.

        Each form's models match building that form alone, and ``apply_models`` gives
        each form's predicted proportion observed and expected variants by name, with
        the coverage correction of a low coverage site applied to each form's
        expected variants.
        """
        forms = ["linear", "exponential"]
        _, plateau_models = self._build(forms)
        models = hl.eval(plateau_models)
        for form in forms:
            _, alone = self._build(form)
            assert models[form] == hl.eval(alone)

        group = hl.Struct(genomic_region="autosome_or_par")
        applied = hl.eval(
            apply_models(
                hl.float64(1e-8),
                hl.struct(**{form: plateau_models[form][group] for form in models}),
                hl.int64(1000),
                coverage_model=(0.5, 0.01),
                coverage_expr=hl.int32(10),
                cpg_expr=hl.bool(False),
                log10_coverage=False,
            )
        )

        # Coverage 10 is low coverage, where the coverage model gives 0.5 + 0.01 * 10.
        assert applied.coverage_correction == pytest.approx(0.6)
        exponential_ppo = [
            1 - model.c - model.c0 * math.exp(-model.k * 1e-8)
            for model in models["exponential"][group]
        ]
        linear_ppo = [
            intercept + slope * 1e-8 for intercept, slope in models["linear"][group]
        ]
        for form, ppo in [("exponential", exponential_ppo), ("linear", linear_ppo)]:
            assert applied.predicted_proportion_observed[form] == pytest.approx(ppo)
            assert applied.expected_variants[form] == pytest.approx(
                [1000 * 0.6 * p for p in ppo]
            )
        assert set(models) == set(forms)


class TestCalibrationModelGroupExpr:
    """Test the calibration_model_group_expr function."""

    @staticmethod
    def _groups(covs: List[int], **kwargs) -> list:
        """Return the calibration model group for each coverage value."""
        ht = hl.Table.parallelize(
            [{"cov": c, "cpg": True} for c in covs],
            hl.tstruct(cov=hl.tint32, cpg=hl.tbool),
        )
        ht = ht.annotate(
            g=calibration_model_group_expr(
                ht.cov, ht.cpg, low_cov_cutoff=0, high_cov_cutoff=30, **kwargs
            )
        )
        return ht.g.collect()

    def test_assigns_high_low_and_missing(self) -> None:
        """Test high/low assignment around the cutoffs; coverage 0 is in neither."""
        groups = self._groups([0, 10, 30])

        assert groups[0] is None
        assert [g.high_or_low_coverage for g in groups[1:]] == ["low", "high"]

    def test_above_upper_cutoff_in_neither_model(self) -> None:
        """Test that sites above ``upper_cov_cutoff`` are in neither model."""
        groups = self._groups([10, 50, 100], upper_cov_cutoff=50)

        assert [g.high_or_low_coverage for g in groups[:2]] == ["low", "high"]
        assert groups[2] is None

    def test_skip_coverage_model_drops_low(self) -> None:
        """Test that low coverage sites get no group when the coverage model is skipped."""
        groups = self._groups([10, 30], skip_coverage_model=True)

        assert groups[0] is None
        assert groups[1].high_or_low_coverage == "high"

    def test_model_group_fields(self) -> None:
        """Test ``cpg_in_high_only`` and that extra groupings nest in ``model_group``."""
        groups = self._groups(
            [10, 30],
            cpg_in_high_only=True,
            additional_grouping_exprs={"genomic_region": hl.literal("chrx_nonpar")},
        )

        assert groups[0].model_group == hl.Struct(
            cpg=None, genomic_region="chrx_nonpar"
        )
        assert groups[1].model_group == hl.Struct(
            cpg=True, genomic_region="chrx_nonpar"
        )


class TestApplyPlateauModels:
    """Test the apply_plateau_models function."""

    def test_single_model(self) -> None:
        """Test that a single [intercept, slope] model returns a scalar."""
        result = hl.eval(apply_plateau_models(hl.float64(0.5), hl.literal([0.1, 2.0])))

        assert result == pytest.approx(1.1)

    def test_array_of_models(self) -> None:
        """Test that an array of models returns one prediction per model."""
        result = hl.eval(
            apply_plateau_models(hl.float64(0.5), hl.literal([[0.1, 2.0], [0.0, 1.0]]))
        )

        assert result == pytest.approx([1.1, 0.5])

    @pytest.mark.parametrize("element_type", [hl.tint32, hl.tint64, hl.tfloat32])
    def test_lines_of_other_numeric_types(self, element_type: hl.HailType) -> None:
        """
        Test that lines of integers or float32 are applied as lines.

        They were applied before there were plateau model forms, and the form
        found by type is for lines of float64.
        """
        single = hl.literal([1, 2], hl.tarray(element_type))
        several = hl.literal([[1, 2], [0, 4]], hl.tarray(hl.tarray(element_type)))
        mu = hl.float64(0.5)

        assert hl.eval(apply_plateau_models(mu, single)) == pytest.approx(2.0)
        assert hl.eval(apply_plateau_models(mu, several, "linear")) == pytest.approx(
            [2.0, 2.0]
        )

    @pytest.mark.parametrize("plateau_model_form", [[], {}])
    def test_no_plateau_model_forms(self, plateau_model_form: Any) -> None:
        """Test that an empty list or dict of forms raises, as in ``build_models``."""
        models = hl.literal(hl.Struct(linear=[0.1, 2.0]))
        with pytest.raises(ValueError, match="at least one form"):
            apply_plateau_models(hl.float64(0.5), models, plateau_model_form)

    def test_custom_form_of_integer_models(self) -> None:
        """
        Test that a form whose models are integer lines applies to its own models.

        Lines of other numeric types are cast to float64 only when the form is found
        by type or is the form of float64 lines, so the cast doesn't change a form's
        own model type.
        """
        integer_lines = PlateauModelForm(
            model_type=hl.tarray(hl.tint32),
            agg=lambda mu, observed, possible, weighted: hl.agg.take(hl.int32(0), 2),
            apply=lambda model, mu: model[0] + model[1] * mu,
        )
        models = hl.literal([3, 1], hl.tarray(hl.tint32))

        result = hl.eval(apply_plateau_models(hl.float64(0.5), models, integer_lines))

        assert result == pytest.approx(3.5)

    def test_single_exponential_model(self) -> None:
        """Test that a struct of c, c0, and k gives 1 - c - c0 * exp(-k * mu)."""
        result = hl.eval(
            apply_plateau_models(
                hl.float64(0.5), hl.literal(hl.Struct(c=0.1, c0=0.8, k=2.0))
            )
        )

        assert result == pytest.approx(0.9 - 0.8 * math.exp(-1.0))

    def test_array_of_exponential_models(self) -> None:
        """Test that an array of exponential models returns one prediction per model."""
        result = hl.eval(
            apply_plateau_models(
                hl.float64(0.5),
                hl.literal(
                    [hl.Struct(c=0.1, c0=0.8, k=2.0), hl.Struct(c=0.0, c0=1.0, k=1.0)]
                ),
            )
        )

        assert result == pytest.approx([0.9 - 0.8 * math.exp(-1.0), 1 - math.exp(-0.5)])

    @pytest.mark.parametrize(
        "plateau_models",
        [hl.Struct(c=0.1, c0=0.8), [hl.Struct(a=1.0)], 0.5],
    )
    def test_invalid_model(self, plateau_models: Any) -> None:
        """Test that a model of neither form raises."""
        with pytest.raises(ValueError):
            apply_plateau_models(hl.float64(0.5), hl.literal(plateau_models))

    @pytest.mark.parametrize(
        "plateau_models, plateau_model_form",
        [
            (hl.Struct(c=0.1, c0=0.8, k=5e7), "linear"),
            ([hl.Struct(c=0.1, c0=0.8, k=5e7)], "linear"),
            ([0.1, 2.0], "exponential"),
            ([1, 2], "exponential"),
        ],
    )
    def test_models_of_another_form(
        self, plateau_models: Any, plateau_model_form: str
    ) -> None:
        """
        Test that models of another form than the one passed raise.

        Hail structs accept ``model[0]`` and ``model[1]``, so exponential models
        applied as lines would otherwise give ``c + c0 * mu``.
        """
        with pytest.raises(ValueError, match="models of the given plateau model form"):
            apply_plateau_models(
                hl.float64(2e-8), hl.literal(plateau_models), plateau_model_form
            )


class TestCoverageCorrectionExpr:
    """Test the coverage_correction_expr function."""

    @pytest.mark.parametrize(
        "cov, is_low, expected",
        [(0, True, 0.0), (10, True, 0.6), (10, False, 1.0)],
    )
    def test_low_coverage_expr(self, cov: int, is_low: bool, expected: float) -> None:
        """Test zero coverage, the model on low coverage sites, and 1 elsewhere."""
        result = hl.eval(
            coverage_correction_expr(
                hl.float64(cov), (0.5, 0.01), low_coverage_expr=hl.bool(is_low)
            )
        )

        assert result == pytest.approx(expected)

    @pytest.mark.parametrize("cov, expected", [(10, 0.7), (40, 1.0)])
    def test_coverage_cutoff_with_log10(self, cov: int, expected: float) -> None:
        """Test ``coverage_cutoff`` with log10-transformed coverage."""
        result = hl.eval(
            coverage_correction_expr(
                hl.float64(cov), (0.5, 0.2), coverage_cutoff=30, log10_coverage=True
            )
        )

        assert result == pytest.approx(expected)

    def test_array_expression_coverage_model(self) -> None:
        """Test a coverage model passed as an array expression, as ``build_models`` returns it."""
        result = hl.eval(
            coverage_correction_expr(
                hl.float64(10),
                hl.literal([0.5, 0.01]),
                low_coverage_expr=hl.bool(True),
            )
        )

        assert result == pytest.approx(0.6)

    @pytest.mark.parametrize(
        "cov, is_low, max_correction, expected",
        [
            (80, True, None, 1.3),
            (80, True, 1.0, 1.0),
            (80, True, 1.2, 1.2),
            (80, True, 2.0, 1.3),
            (10, True, 1.0, 0.6),
            (0, True, 1.0, 0.0),
            # A cap below 1 must not reach high coverage sites, which get 1.
            (95, False, 0.8, 1.0),
        ],
    )
    def test_max_coverage_correction(
        self,
        cov: int,
        is_low: bool,
        max_correction: Optional[float],
        expected: float,
    ) -> None:
        """Test that ``max_coverage_correction`` caps only the low coverage model."""
        result = hl.eval(
            coverage_correction_expr(
                hl.float64(cov),
                (0.5, 0.01),
                low_coverage_expr=hl.bool(is_low),
                max_coverage_correction=max_correction,
            )
        )

        assert result == pytest.approx(expected)

    def test_max_coverage_correction_keeps_missing_model_missing(self) -> None:
        """
        Test that a cap leaves a missing model correction missing.

        ``hl.min`` drops missing values by default, so without
        ``filter_missing=False`` a missing coverage model gave the cap instead.
        """
        result = hl.eval(
            coverage_correction_expr(
                hl.float64(80),
                hl.missing(hl.tarray(hl.tfloat64)),
                low_coverage_expr=hl.bool(True),
                max_coverage_correction=1.0,
            )
        )

        assert result is None

    @pytest.mark.parametrize("both", [True, False])
    def test_requires_exactly_one_low_coverage_definition(self, both: bool) -> None:
        """Test that exactly one of ``low_coverage_expr`` and ``coverage_cutoff`` is required."""
        kwargs = {"low_coverage_expr": hl.bool(True), "coverage_cutoff": 30}
        with pytest.raises(ValueError):
            coverage_correction_expr(
                hl.float64(10), (0.5, 0.01), **(kwargs if both else {})
            )


class TestApplyModels:
    """Test the apply_models function."""

    def test_without_coverage_model(self) -> None:
        """Test that expected variants are the plateau prediction times possible."""
        result = hl.eval(
            apply_models(
                hl.float64(0.5),
                hl.literal([0.1, 2.0]),
                hl.int64(3),
                coverage_expr=hl.int32(10),
                cpg_expr=hl.bool(False),
            )
        )

        assert result.predicted_proportion_observed == pytest.approx(1.1)
        assert result.expected_variants == pytest.approx(3.3)
        assert result.mu == pytest.approx(1.5)
        assert "coverage_correction" not in result

    def test_with_coverage_model(self) -> None:
        """Test that the coverage correction scales ``mu`` and expected variants."""
        result = hl.eval(
            apply_models(
                hl.float64(0.5),
                hl.literal([0.1, 2.0]),
                hl.int64(3),
                coverage_model=(0.5, 0.01),
                coverage_expr=hl.int32(10),
                cpg_expr=hl.bool(False),
                log10_coverage=False,
            )
        )

        assert result.coverage_correction == pytest.approx(0.6)
        assert result.expected_variants == pytest.approx(3.3 * 0.6)
        assert result.mu == pytest.approx(1.5 * 0.6)

    def test_exponential_model_with_coverage_model(self) -> None:
        """Test that an exponential plateau model is applied with the coverage model."""
        result = hl.eval(
            apply_models(
                hl.float64(0.5),
                hl.literal(hl.Struct(c=0.1, c0=0.8, k=2.0)),
                hl.int64(3),
                coverage_model=(0.5, 0.01),
                coverage_expr=hl.int32(10),
                cpg_expr=hl.bool(False),
                log10_coverage=False,
            )
        )

        ppo = 0.9 - 0.8 * math.exp(-1.0)
        assert result.predicted_proportion_observed == pytest.approx(ppo)
        assert result.coverage_correction == pytest.approx(0.6)
        assert result.expected_variants == pytest.approx(ppo * 3 * 0.6)
        assert result.mu == pytest.approx(1.5 * 0.6)

    def test_max_coverage_correction(self) -> None:
        """Test that ``max_coverage_correction`` reaches the coverage correction."""
        result = hl.eval(
            apply_models(
                hl.float64(0.5),
                hl.literal([0.1, 2.0]),
                hl.int64(3),
                coverage_model=(0.5, 0.01),
                coverage_expr=hl.int32(80),
                cpg_expr=hl.bool(False),
                high_cov_definition=90,
                log10_coverage=False,
                max_coverage_correction=1.0,
            )
        )

        # The model gives 1.3 at coverage 80, capped at 1.
        assert result.coverage_correction == pytest.approx(1.0)
        assert result.expected_variants == pytest.approx(3.3)

    def test_missing_model_group_with_coverage_model(self) -> None:
        """Test that a site in neither model gets missing expected variants."""
        # Coverage 200 is above upper_cov_cutoff, so the model group is missing.
        model_group_expr = calibration_model_group_expr(
            hl.int32(200), hl.bool(False), upper_cov_cutoff=100
        )
        result = hl.eval(
            apply_models(
                hl.float64(0.5),
                hl.literal([0.1, 2.0]),
                hl.int64(3),
                coverage_model=(0.5, 0.01),
                coverage_expr=hl.int32(200),
                model_group_expr=model_group_expr,
            )
        )

        assert result.predicted_proportion_observed == pytest.approx(1.1)
        assert result.coverage_correction is None
        assert result.expected_variants is None
        assert result.mu is None


class TestGetAllGenAncLengths:
    """Test the get_all_gen_anc_lengths function."""

    def test_returns_length_and_gen_anc_tuples(self) -> None:
        """Test that the result is a list of (length, gen_anc) tuples."""
        ht = hl.Table.parallelize(
            [{"obs": hl.Struct(afr=[1, 2], nfe=[1, 2, 3])}] * 2,
            hl.tstruct(
                obs=hl.tstruct(afr=hl.tarray(hl.tint32), nfe=hl.tarray(hl.tint32))
            ),
        )

        assert get_all_gen_anc_lengths(ht, ("afr", "nfe"), ht.obs) == [
            (2, "afr"),
            (3, "nfe"),
        ]


class TestAggregateConstraintMetricsExpr:
    """Test the aggregate_constraint_metrics_expr function."""

    def test_sums_scalar_array_and_additional_exprs(self) -> None:
        """Test sum for scalar fields, array sum for arrays, and extra expressions."""
        ht = hl.Table.parallelize(
            [{"obs": 1, "ds": [1, 2]}, {"obs": 4, "ds": [3, 4]}],
            hl.tstruct(obs=hl.tint64, ds=hl.tarray(hl.tint64)),
        )
        result = ht.aggregate(
            aggregate_constraint_metrics_expr(
                ht,
                fields_to_sum=["obs", "ds"],
                additional_exprs_to_sum={"double_obs": ht.obs * 2},
            )
        )

        assert result == hl.Struct(double_obs=10, obs=5, ds=[4, 6])


class TestAnnotateBinsByThreshold:
    """Test the annotate_bins_by_threshold function."""

    def test_bins_count_thresholds_met(self) -> None:
        """Test that the bin is the number of thresholds the value meets or exceeds."""
        # 0.3 sits exactly on a threshold, so it is counted as meeting it.
        ht = hl.Table.parallelize(
            [{"v": v} for v in [0.05, 0.3, 0.5, 0.95, None]],
            hl.tstruct(v=hl.tfloat64),
        )
        ht = annotate_bins_by_threshold(
            ht,
            metric_exprs={"lof": ht.v},
            thresholds={("tertile", "lof"): [0.3, 0.6]},
            granularities=["tertile"],
        )

        assert ht.constraint_bins.tertile.lof.collect() == [0, 1, 1, 2, None]


class TestRankArrayElementMetrics:
    """Test the rank_array_element_metrics function."""

    def test_ranks_each_element_independently(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        """Test per-element ranking, missing ranks for filtered rows, and the key."""
        ht = hl.Table.parallelize(
            [
                {"id": i, "keep": i != 3, "arr": [{"v": float(i)}, {"v": float(-i)}]}
                for i in range(4)
            ],
            hl.tstruct(
                id=hl.tint32, keep=hl.tbool, arr=hl.tarray(hl.tstruct(v=hl.tfloat64))
            ),
            key="id",
        )
        ht = rank_array_element_metrics(
            ht,
            "arr",
            element_value_fn=lambda e: {"v": e.v},
            filter_fn=lambda t: t.keep,
            bin_granularities={"half": 2},
        )
        rows = ht.collect()

        assert list(ht.key) == ["id"]
        # Element 0 ranks ascending by id and element 1 descending; id 3 is filtered.
        assert [r.arr[0].v_rank.rank for r in rows[:3]] == [0, 1, 2]
        assert [r.arr[1].v_rank.rank for r in rows[:3]] == [2, 1, 0]
        assert rows[3].arr[0].v_rank is None
        # One caching warning in total, not one per ranked element and metric.
        warnings = [
            r
            for r in caplog.records
            if r.name == "constraint_utils" and r.levelname == "WARNING"
        ]
        assert len(warnings) == 1

    def test_raises_when_filter_matches_no_rows(self) -> None:
        """Test that an empty subset raises a clear error rather than an IndexError."""
        ht = hl.Table.parallelize(
            [{"id": 0, "arr": [{"v": 1.0}]}],
            hl.tstruct(id=hl.tint32, arr=hl.tarray(hl.tstruct(v=hl.tfloat64))),
            key="id",
        )
        with pytest.raises(ValueError, match="No rows left to rank"):
            rank_array_element_metrics(
                ht,
                "arr",
                element_value_fn=lambda e: {"v": e.v},
                filter_fn=lambda t: False,
            )


class TestAnnotateExplodedVepForConstraintGroupings:
    """Test the annotate_exploded_vep_for_constraint_groupings function."""

    @pytest.fixture
    def ht(self) -> hl.Table:
        """Fixture for a one-variant Table with two VEP transcript consequences."""
        csq_type = hl.tstruct(
            most_severe_consequence=hl.tstr,
            lof=hl.tstr,
            polyphen_prediction=hl.tstr,
            gene_symbol=hl.tstr,
            gene_id=hl.tstr,
            transcript_id=hl.tstr,
            canonical=hl.tint32,
            mane_select=hl.tstr,
        )
        csqs = [
            hl.Struct(
                most_severe_consequence="stop_gained",
                lof="HC",
                polyphen_prediction=None,
                gene_symbol="GENE1",
                gene_id="ENSG1",
                transcript_id=t,
                canonical=c,
                mane_select=None,
            )
            for t, c in [("ENST1", 1), ("ENST2", None)]
        ]
        return hl.Table.parallelize(
            [{"other": 7, "cov": 30, "vep": hl.Struct(transcript_consequences=csqs)}],
            hl.tstruct(
                other=hl.tint32,
                cov=hl.tint32,
                vep=hl.tstruct(transcript_consequences=hl.tarray(csq_type)),
            ),
        )

    def test_replaces_vep_with_grouping_fields(self, ht: hl.Table) -> None:
        """Test one row per transcript, with only grouping fields kept from VEP."""
        result, groupings = annotate_exploded_vep_for_constraint_groupings(
            ht, coverage_expr=ht.cov
        )

        assert set(groupings) == {
            "annotation",
            "modifier",
            "gene",
            "gene_id",
            "coverage",
            "transcript",
            "canonical",
        }
        # The VEP struct and the temporary coverage field are dropped; others kept.
        assert set(result.row) == {"other", "cov", *groupings}
        rows = result.collect()
        assert [(r.transcript, r.canonical) for r in rows] == [
            ("ENST1", True),
            ("ENST2", False),
        ]
        assert {(r.modifier, r.coverage, r.other) for r in rows} == {("HC", 30, 7)}

    def test_requires_a_transcript_level_group(self, ht: hl.Table) -> None:
        """Test that transcript_consequences needs canonical or MANE Select grouping."""
        with pytest.raises(ValueError, match="include_canonical_group"):
            annotate_exploded_vep_for_constraint_groupings(
                ht, include_canonical_group=False, include_mane_select_group=False
            )
