"""Tests for the random forest functions in gnomad.variant_qc.random_forest."""

from typing import Any, Dict, List

import hail as hl
import py4j.java_gateway
import py4j.protocol
import pytest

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


class TestTrainRf:
    """Test the train_rf function."""

    def test_seed(self, monkeypatch: pytest.MonkeyPatch) -> None:
        """Test that the seed reaches the forest and decides which trees it grows."""
        # Building the Python model after fitting, pyspark 4.1 tries to pickle the
        # forest's trees and expects to catch the Py4JJavaError when that fails.
        # Hail's py4j hook turns that error into a FatalError, so use py4j's own
        # handler for this test.
        monkeypatch.setattr(
            py4j.java_gateway, "get_return_value", py4j.protocol.get_return_value
        )
        ht = hl.utils.range_table(200, n_partitions=2)
        tp = ht.idx % 2 == 0
        # TP and FP overlap on f0 and f1, so no single split separates them.
        ht = ht.annotate(
            f0=hl.float64(ht.idx * 7 % 11 + hl.if_else(tp, 3, 0)),
            f1=hl.float64(ht.idx * 5 % 13 + hl.if_else(tp, 4, 0)),
            f2=hl.float64(ht.idx * 3 % 17),
            f3=hl.float64(ht.idx % 19),
            label=hl.if_else(tp, "TP", "FP"),
        )

        forests = [
            random_forest.train_rf(
                ht,
                ["f0", "f1", "f2", "f3"],
                "label",
                num_trees=5,
                max_depth=3,
                seed=seed,
            ).stages[-2]
            for seed in (0, 0, 1)
        ]

        assert [f.getSeed() for f in forests] == [0, 0, 1]
        # The first line of toDebugString has the model's uid, which differs per fit.
        trees = [f.toDebugString.split("\n", 1)[1] for f in forests]
        assert trees[0] == trees[1]
        assert trees[0] != trees[2]
