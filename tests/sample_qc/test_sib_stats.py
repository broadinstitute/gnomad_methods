"""Test suite for sibling sharing statistics."""

from typing import Dict, List, Optional, Tuple

import hail as hl
import pytest

from gnomad.sample_qc.relatedness import SIBLINGS, generate_sib_stats_expr


def _sib_ht(pairs: List[Tuple[str, str]]) -> hl.Table:
    """
    Build a relatedness Table of sibling pairs keyed by ``i`` and ``j``.

    :param pairs: Sample ID pairs.
    :return: Relatedness Table.
    """
    return hl.Table.parallelize(
        [
            {"i": hl.Struct(s=i), "j": hl.Struct(s=j), "relationship": SIBLINGS}
            for i, j in pairs
        ],
        hl.tstruct(
            i=hl.tstruct(s=hl.tstr), j=hl.tstruct(s=hl.tstr), relationship=hl.tstr
        ),
        key=["i", "j"],
    )


def _mt(
    samples: List[str],
    gts: Dict[str, int],
    fail_adj: Optional[List[str]] = None,
) -> hl.MatrixTable:
    """
    Build a one-variant autosomal MatrixTable.

    :param samples: Sample IDs (columns).
    :param gts: Alt allele count per carrier; other samples get a missing GT.
    :param fail_adj: Samples whose entry fails adj.
    :return: MatrixTable with ``GT`` and ``adj`` entries.
    """
    mt = hl.utils.range_matrix_table(1, len(samples))
    mt = mt.key_cols_by(s=hl.literal(samples)[mt.col_idx])
    mt = mt.key_rows_by(
        locus=hl.locus("chr1", 1000 + mt.row_idx, reference_genome="GRCh38"),
        alleles=["A", "T"],
    )
    n_alt = hl.literal(gts, hl.tdict(hl.tstr, hl.tint32)).get(mt.s)
    mt = mt.annotate_entries(
        GT=hl.or_missing(
            hl.is_defined(n_alt), hl.call(hl.int(n_alt == 2), hl.int(n_alt >= 1))
        ),
        adj=~hl.literal(set(fail_adj or []), hl.tset(hl.tstr)).contains(mt.s),
    )
    return mt


def _stats(mt: hl.MatrixTable, sib_ht: hl.Table) -> hl.Struct:
    """
    Run ``generate_sib_stats_expr`` with raw and adj strata on the single row.

    :param mt: Input MatrixTable.
    :param sib_ht: Sibling pairs Table.
    :return: Struct of sibling sharing counts.
    """
    ht = mt.select_rows(
        **generate_sib_stats_expr(mt, sib_ht, strata={"raw": True, "adj": mt.adj})
    ).rows()
    return ht.collect()[0]


class TestGenerateSibStatsExpr:
    """Test suite for `generate_sib_stats_expr`."""

    @pytest.mark.parametrize(
        "gts, expected_shared, expected_ac",
        [
            # Both siblings het: one shared allele.
            ({"A": 1, "B": 1}, 1, 2),
            # Het and hom-alt: shared count is the minimum.
            ({"A": 1, "B": 2}, 1, 3),
            # Both hom-alt.
            ({"A": 2, "B": 2}, 2, 4),
            # Only one sibling carries the variant.
            ({"A": 1}, 0, 1),
            # Two pairs each share the variant.
            ({"A": 1, "B": 1, "C": 1, "D": 1}, 2, 4),
        ],
    )
    def test_shared_counts(
        self, gts: Dict[str, int], expected_shared: int, expected_ac: int
    ) -> None:
        """Test shared and sibling AC counts for independent sibling pairs."""
        res = _stats(_mt(["A", "B", "C", "D"], gts), _sib_ht([("A", "B"), ("C", "D")]))
        assert res.n_sib_shared_variants_raw == expected_shared
        assert res.ac_sibs_raw == expected_ac

    def test_adj_stratum(self) -> None:
        """Test that a sibling failing adj removes the pair from adj counts only."""
        res = _stats(
            _mt(["A", "B"], {"A": 1, "B": 1}, fail_adj=["B"]), _sib_ht([("A", "B")])
        )
        assert (res.n_sib_shared_variants_raw, res.ac_sibs_raw) == (1, 2)
        assert (res.n_sib_shared_variants_adj, res.ac_sibs_adj) == (0, 1)

    def test_samples_in_dropped_pairs_not_pooled(self) -> None:
        """
        Test that samples whose pair was dropped are not counted as a pair.

        A and B are in several pairs, so only (A, B) is kept and C and D have no
        pair. Two such unrelated carriers must not count as a shared variant.
        """
        res = _stats(
            _mt(["A", "B", "C", "D"], {"C": 1, "D": 1}),
            _sib_ht([("A", "B"), ("A", "C"), ("B", "D")]),
        )
        assert (res.n_sib_shared_variants_raw, res.ac_sibs_raw) == (0, 0)
        assert (res.n_sib_shared_variants_adj, res.ac_sibs_adj) == (0, 0)

    def test_samples_with_sibling_missing_from_mt_not_pooled(self) -> None:
        """
        Test that samples whose sibling is absent from the MT are not counted as a pair.

        The pairs (A, X) and (B, Y) are dropped because X and Y are not in the MT.
        """
        res = _stats(
            _mt(["A", "B"], {"A": 1, "B": 1}), _sib_ht([("A", "X"), ("B", "Y")])
        )
        assert (res.n_sib_shared_variants_raw, res.ac_sibs_raw) == (0, 0)

    @pytest.mark.parametrize(
        "samples, pairs, gts, fail_adj",
        [
            # Independent pairs.
            (["A", "B", "C", "D"], [("A", "B"), ("C", "D")], {"A": 1, "B": 2}, []),
            # Pairless carriers (A and B in several pairs).
            (
                ["A", "B", "C", "D"],
                [("A", "B"), ("A", "C"), ("B", "D")],
                {"C": 1, "D": 1},
                [],
            ),
            # Pairless carriers alongside a sharing kept pair.
            (
                ["A", "B", "C", "D"],
                [("A", "B"), ("A", "C"), ("B", "D")],
                {"A": 1, "B": 1, "C": 2, "D": 2},
                [],
            ),
            # Siblings missing from the MT.
            (["A", "B"], [("A", "X"), ("B", "Y")], {"A": 1, "B": 1}, []),
            # Three pairless carriers, one failing adj.
            (
                ["A", "B", "C", "D", "E"],
                [("A", "B"), ("A", "C"), ("B", "D"), ("A", "E")],
                {"C": 1, "D": 1, "E": 1},
                ["E"],
            ),
        ],
    )
    def test_invariants(
        self,
        samples: List[str],
        pairs: List[Tuple[str, str]],
        gts: Dict[str, int],
        fail_adj: List[str],
    ) -> None:
        """
        Test the invariants whose violation exposed the pairless-sample bug.

        Each counted pair adds the smaller of its two alt counts to the shared
        count, and both counts are in ``ac_sibs``, so 2 * shared <= ``ac_sibs``.
        Adj entries are a subset of raw, so adj counts never exceed raw.
        """
        res = _stats(_mt(samples, gts, fail_adj), _sib_ht(pairs))
        for s in ["raw", "adj"]:
            assert 2 * res[f"n_sib_shared_variants_{s}"] <= res[f"ac_sibs_{s}"]
        assert res.n_sib_shared_variants_adj <= res.n_sib_shared_variants_raw
        assert res.ac_sibs_adj <= res.ac_sibs_raw

    def test_dropped_pair_samples_do_not_inflate_adj_over_raw(self) -> None:
        """
        Test that adj shared counts never exceed raw when pairless samples carry.

        With three pairless carriers, a pooled group has three raw GTs (not counted)
        but two adj GTs (counted), giving adj > raw.
        """
        res = _stats(
            _mt(["A", "B", "C", "D", "E"], {"C": 1, "D": 1, "E": 1}, fail_adj=["E"]),
            _sib_ht([("A", "B"), ("A", "C"), ("B", "D"), ("A", "E")]),
        )
        assert res.n_sib_shared_variants_adj <= res.n_sib_shared_variants_raw
        assert (res.n_sib_shared_variants_raw, res.n_sib_shared_variants_adj) == (
            0,
            0,
        )
