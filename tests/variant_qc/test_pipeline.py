"""Tests for the variant QC pipeline functions in gnomad.variant_qc.pipeline."""

from typing import Any, Dict, List

import hail as hl

from gnomad.variant_qc.pipeline import train_rf_model


class TestTrainRfModel:
    """Test the train_rf_model function."""

    def test_passed_functions(self) -> None:
        """Test that passed train, apply and importance functions replace Spark's."""
        ht = hl.utils.range_table(20)
        ht = ht.annotate(
            locus=hl.locus("chr1", ht.idx + 1, reference_genome="GRCh38"),
            alleles=["A", "C"],
            x=hl.float64(ht.idx),
            tp=ht.idx % 2 == 0,
        )
        ht = ht.key_by("locus", "alleles")
        model = {"name": "stub"}
        train_calls: List[Dict[str, Any]] = []
        apply_calls: List[Any] = []

        def train_fn(
            ht: hl.Table,
            features: List[str],
            label: str,
            num_trees: int,
            max_depth: int,
        ) -> Dict[str, str]:
            train_calls.append(
                {
                    "idx": sorted(ht.idx.collect()),
                    "labels": set(ht[label].collect()),
                    "features": features,
                    "num_trees": num_trees,
                    "max_depth": max_depth,
                }
            )
            return model

        def apply_fn(
            ht: hl.Table,
            rf_model: Any,
            features: List[str],
            label: str,
            prediction_col_name: str = "rf_prediction",
        ) -> hl.Table:
            apply_calls.append((rf_model, features, label))
            # Predicts every test row correctly.
            return ht.annotate(
                **{prediction_col_name: hl.if_else(ht.idx % 2 == 0, "TP", "FP")}
            )

        def importance_fn(rf_model: Any) -> Dict[str, float]:
            assert rf_model is model
            return {"x": 1.0}

        result_ht, result_model = train_rf_model(
            ht,
            rf_features=["x"],
            tp_expr=ht.tp,
            fp_expr=~ht.tp,
            fp_to_tp=0,
            num_trees=3,
            max_depth=2,
            test_expr=ht.idx < 4,
            train_rf_fn=train_fn,
            apply_rf_model_fn=apply_fn,
            get_features_importance_fn=importance_fn,
        )

        assert result_model is model
        assert train_calls == [
            {
                "idx": list(range(4, 20)),
                "labels": {"TP", "FP"},
                "features": ["x"],
                "num_trees": 3,
                "max_depth": 2,
            }
        ]
        assert apply_calls == [(model, ["x"], "rf_label")]
        globals_ = hl.eval(result_ht.globals)
        assert globals_.features_importance == {"x": 1.0}
        assert globals_.features == ["x"]
        counts = {(r.rf_label, r.rf_prediction): r.n for r in globals_.test_results}
        assert counts == {("TP", "TP"): 2, ("FP", "FP"): 2}
