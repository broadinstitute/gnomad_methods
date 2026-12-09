"""Tests for the random forest functions in gnomad.variant_qc.random_forest."""

from typing import Any, Dict, List

import hail as hl

# Imported as a module: a bare ``test_model`` here would be collected by pytest.
import gnomad.variant_qc.random_forest as random_forest


class TestTestModel:
    """Test the test_model function."""

    def test_apply_rf_model_fn(self) -> None:
        """Test that a passed apply_rf_model_fn is used and gives the confusion matrix."""
        ht = hl.utils.range_table(10)
        # Row 9 has no label, so it should never reach the apply function.
        ht = ht.annotate(
            label=hl.or_missing(ht.idx < 9, hl.if_else(ht.idx < 6, "TP", "FP"))
        )
        model = {"name": "stub"}
        calls: List[Dict[str, Any]] = []

        def apply_fn(
            ht: hl.Table,
            rf_model: Any,
            features: List[str],
            label: str,
            prediction_col_name: str = "rf_prediction",
        ) -> hl.Table:
            calls.append(
                {
                    "n": ht.count(),
                    "rf_model": rf_model,
                    "features": features,
                    "label": label,
                }
            )
            # Wrong for rows 4 and 5, which are labelled TP.
            return ht.annotate(
                **{prediction_col_name: hl.if_else(ht.idx < 4, "TP", "FP")}
            )

        results = random_forest.test_model(
            ht,
            model,
            features=["f"],
            label="label",
            prediction_col_name="pred",
            apply_rf_model_fn=apply_fn,
        )

        assert calls == [
            {"n": 9, "rf_model": model, "features": ["f"], "label": "label"}
        ]
        counts = {(r.label, r.pred): r.n for r in results}
        assert counts == {("TP", "TP"): 4, ("TP", "FP"): 2, ("FP", "FP"): 3}
