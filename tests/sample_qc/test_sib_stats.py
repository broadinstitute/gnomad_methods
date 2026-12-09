"""Test suite for sibling sharing statistics."""

from typing import Dict, List, Optional, Tuple

import hail as hl
import pytest

from gnomad.sample_qc.relatedness import SIBLINGS, generate_sib_stats_expr
from gnomad.variant_qc.pipeline import generate_sib_stats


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


def _stats(
    mt: hl.MatrixTable, sib_ht: hl.Table, count_sharing_carriers: bool = False
) -> hl.Struct:
    """
    Run ``generate_sib_stats_expr`` with raw and adj strata on the single row.

    :param mt: Input MatrixTable.
    :param sib_ht: Sibling pairs Table.
    :param count_sharing_carriers: Passed to ``generate_sib_stats_expr``.
    :return: Struct of sibling sharing counts.
    """
    ht = mt.select_rows(
        **generate_sib_stats_expr(
            mt,
            sib_ht,
            strata={"raw": True, "adj": mt.adj},
            count_sharing_carriers=count_sharing_carriers,
        )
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

    def test_adj_stratum_mixed_pairs(self) -> None:
        """Test that one pair failing adj leaves another pair's adj count intact."""
        res = _stats(
            _mt(["A", "B", "C", "D"], {"A": 1, "B": 1, "C": 1, "D": 1}, fail_adj=["D"]),
            _sib_ht([("A", "B"), ("C", "D")]),
        )
        assert (res.n_sib_shared_variants_raw, res.ac_sibs_raw) == (2, 4)
        assert (res.n_sib_shared_variants_adj, res.ac_sibs_adj) == (1, 3)

    @pytest.mark.parametrize(
        "gts, expected_shared, expected_ac",
        [
            # Siblings outside the first-listed pair still share.
            ({"A": 1, "C": 1}, 1, 2),
            ({"B": 1, "C": 1}, 1, 2),
            # All three het: each of the three pairs shares one allele, and each
            # sibling's allele is counted once in ac_sibs.
            ({"A": 1, "B": 1, "C": 1}, 3, 3),
            # A single hom-alt sibling shares with no one.
            ({"A": 2}, 0, 2),
        ],
    )
    def test_three_siblings_counts_all_pairs(
        self, gts: Dict[str, int], expected_shared: int, expected_ac: int
    ) -> None:
        """Test that every pair among three siblings is counted."""
        res = _stats(
            _mt(["A", "B", "C"], gts), _sib_ht([("A", "B"), ("A", "C"), ("B", "C")])
        )
        assert res.n_sib_shared_variants_raw == expected_shared
        assert res.ac_sibs_raw == expected_ac

    @pytest.mark.parametrize(
        "gts, fail_adj, expected_raw, expected_adj",
        [
            # C and D are siblings of A and B, not of each other: nothing shared.
            ({"C": 1, "D": 1}, [], (0, 2), (0, 2)),
            # Pairs AB, AC and BD each share min(alt counts) = 1.
            ({"A": 1, "B": 1, "C": 2, "D": 2}, [], (3, 6), (3, 6)),
            # E fails adj: removed from adj ac_sibs only.
            ({"C": 1, "D": 1, "E": 1}, ["E"], (0, 3), (0, 2)),
        ],
    )
    def test_samples_in_several_pairs(
        self,
        gts: Dict[str, int],
        fail_adj: List[str],
        expected_raw: Tuple[int, int],
        expected_adj: Tuple[int, int],
    ) -> None:
        """Test (shared, ac_sibs) when A and B are each in several sibling pairs."""
        res = _stats(
            _mt(["A", "B", "C", "D", "E"], gts, fail_adj),
            _sib_ht([("A", "B"), ("A", "C"), ("B", "D"), ("A", "E")]),
        )
        assert (res.n_sib_shared_variants_raw, res.ac_sibs_raw) == expected_raw
        assert (res.n_sib_shared_variants_adj, res.ac_sibs_adj) == expected_adj

    def test_samples_with_sibling_missing_from_mt_excluded(self) -> None:
        """
        Test that samples whose sibling is absent from the MT are excluded.

        The pairs (A, X) and (B, Y) are dropped because X and Y are not in the MT.
        """
        res = _stats(
            _mt(["A", "B"], {"A": 1, "B": 1}), _sib_ht([("A", "X"), ("B", "Y")])
        )
        assert (res.n_sib_shared_variants_raw, res.ac_sibs_raw) == (0, 0)

    def test_sample_in_no_pair_excluded(self) -> None:
        """Test that a carrier in no sibling pair adds to neither count."""
        res = _stats(_mt(["A", "B", "F"], {"A": 1, "F": 1}), _sib_ht([("A", "B")]))
        assert (res.n_sib_shared_variants_raw, res.ac_sibs_raw) == (0, 1)

    def test_repeated_pair_counted_once(self) -> None:
        """Test that a pair listed as both (A, B) and (B, A) is counted once."""
        res = _stats(
            _mt(["A", "B"], {"A": 1, "B": 1}), _sib_ht([("A", "B"), ("B", "A")])
        )
        assert (res.n_sib_shared_variants_raw, res.ac_sibs_raw) == (1, 2)

    @pytest.mark.parametrize(
        "samples, pairs, gts, fail_adj, expected_raw, expected_adj",
        [
            # Chain: A-B and B-C share, A-C not listed. All three count.
            (
                ["A", "B", "C"],
                [("A", "B"), ("B", "C")],
                {"A": 1, "B": 1, "C": 1},
                [],
                3,
                3,
            ),
            # Two unrelated pairs each share.
            (
                ["A", "B", "C", "D"],
                [("A", "B"), ("C", "D")],
                {"A": 1, "B": 1, "C": 1, "D": 1},
                [],
                4,
                4,
            ),
            # D's only sibling F is not a carrier: D does not count.
            (
                ["A", "B", "C", "D", "F"],
                [("A", "B"), ("A", "C"), ("D", "F")],
                {"A": 1, "B": 1, "C": 1, "D": 1},
                [],
                3,
                3,
            ),
            # Hom-ref siblings C and D are not carriers.
            (
                ["A", "B", "C", "D"],
                [("A", "B"), ("C", "D")],
                {"A": 1, "B": 1, "C": 0, "D": 0},
                [],
                2,
                2,
            ),
            # Carrier G in no pair does not count.
            (["A", "B", "G"], [("A", "B")], {"A": 1, "B": 1, "G": 1}, [], 2, 2),
            # Hom-alt carrier counts once, so the count is below AC (3).
            (["A", "B"], [("A", "B")], {"A": 2, "B": 1}, [], 2, 2),
            # B fails adj: A and C lose their only carrier sibling in adj.
            (
                ["A", "B", "C"],
                [("A", "B"), ("B", "C")],
                {"A": 1, "B": 1, "C": 1},
                ["B"],
                3,
                0,
            ),
        ],
    )
    def test_sharing_carriers(
        self,
        samples: List[str],
        pairs: List[Tuple[str, str]],
        gts: Dict[str, int],
        fail_adj: List[str],
        expected_raw: int,
        expected_adj: int,
    ) -> None:
        """Test the number of carriers with at least one carrier sibling."""
        res = _stats(
            _mt(samples, gts, fail_adj), _sib_ht(pairs), count_sharing_carriers=True
        )
        assert res.n_sib_sharing_carriers_raw == expected_raw
        assert res.n_sib_sharing_carriers_adj == expected_adj

    def test_sharing_carriers_off_by_default(self) -> None:
        """Test that ``n_sib_sharing_carriers`` is only added when requested."""
        res = _stats(_mt(["A", "B"], {"A": 1, "B": 1}), _sib_ht([("A", "B")]))
        assert "n_sib_sharing_carriers_raw" not in res

    @pytest.mark.parametrize(
        "samples, pairs, gts, fail_adj",
        [
            # AC == 2: two of three siblings, the pair listed last.
            (
                ["A", "B", "C"],
                [("A", "B"), ("A", "C"), ("B", "C")],
                {"B": 1, "C": 1},
                [],
            ),
            # AC == 2: carriers who are siblings of others, not of each other.
            (
                ["A", "B", "C", "D"],
                [("A", "B"), ("A", "C"), ("B", "D")],
                {"C": 1, "D": 1},
                [],
            ),
            # AC == 2: a sibling and an unrelated sample.
            (["A", "B", "F"], [("A", "B")], {"A": 1, "F": 1}, []),
            # AC == 2: one hom-alt sibling with several siblings.
            (["A", "B", "C"], [("A", "B"), ("A", "C"), ("B", "C")], {"A": 2}, []),
            # AC == 2: siblings whose pair is listed twice.
            (["A", "B"], [("A", "B"), ("B", "A")], {"A": 1, "B": 1}, []),
            # AC == 2 in raw only: one sibling of a sharing pair fails adj.
            (["A", "B", "C"], [("A", "B"), ("A", "C")], {"A": 1, "B": 1}, ["B"]),
            # Raw AC == 3, adj AC == 2 (E fails adj): checks adj <= raw and the adj
            # AC == 2 rules.
            (
                ["A", "B", "C", "D", "E"],
                [("A", "B"), ("A", "C"), ("B", "D"), ("A", "E")],
                {"C": 1, "D": 1, "E": 1},
                ["E"],
            ),
        ],
    )
    def test_counts_are_consistent(
        self,
        samples: List[str],
        pairs: List[Tuple[str, str]],
        gts: Dict[str, int],
        fail_adj: List[str],
    ) -> None:
        """
        Test rules the counts always follow, which sibling singleton labels rely on.

        At a site with two alt alleles (AC == 2):

            - At most one sibling pair can share the variant.
            - If a pair shares it, both alleles are in siblings, and both carriers
              count as sharing with a sibling.

        At any site:

            - A single sibling alt allele can never be shared.
            - The number of carriers sharing with a sibling is at most the number of
              sibling alt alleles.
            - Adj counts are never larger than raw counts.
        """
        res = _stats(
            _mt(samples, gts, fail_adj), _sib_ht(pairs), count_sharing_carriers=True
        )
        ac = {
            "raw": sum(gts.values()),
            "adj": sum(n for s, n in gts.items() if s not in fail_adj),
        }
        for s in ["raw", "adj"]:
            shared = res[f"n_sib_shared_variants_{s}"]
            ac_sibs = res[f"ac_sibs_{s}"]
            sharing = res[f"n_sib_sharing_carriers_{s}"]
            if ac[s] == 2:
                assert shared <= 1
                if shared == 1:
                    assert ac_sibs == 2
                assert (shared == 1) == (sharing == 2)
            if ac_sibs <= 1:
                assert shared == 0
            assert sharing <= ac_sibs
        assert res.n_sib_shared_variants_adj <= res.n_sib_shared_variants_raw
        assert res.ac_sibs_adj <= res.ac_sibs_raw


class TestGenerateSibStats:
    """Test suite for the `generate_sib_stats` wrapper."""

    def test_sharing_carriers_per_row(self) -> None:
        """Test that the wrapper passes ``count_sharing_carriers`` and counts each row."""
        mt1 = _mt(["A", "B"], {"A": 1, "B": 1})
        mt2 = _mt(["A", "B"], {"A": 1})
        mt2 = mt2.key_rows_by(
            locus=hl.locus("chr1", 2000, reference_genome="GRCh38"),
            alleles=mt2.alleles,
        )
        ht = generate_sib_stats(
            mt1.union_rows(mt2), _sib_ht([("A", "B")]), count_sharing_carriers=True
        )
        res = [
            (r.n_sib_shared_variants_raw, r.ac_sibs_raw, r.n_sib_sharing_carriers_raw)
            for r in ht.collect()
        ]
        assert res == [(1, 2, 2), (0, 1, 0)]

    def test_sharing_carriers_off_by_default(self) -> None:
        """Test that the wrapper only adds ``n_sib_sharing_carriers`` when requested."""
        ht = generate_sib_stats(
            _mt(["A", "B"], {"A": 1, "B": 1}), _sib_ht([("A", "B")])
        )
        assert "n_sib_sharing_carriers_raw" not in ht.row
        assert "n_sib_sharing_carriers_adj" not in ht.row
