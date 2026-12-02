"""Tests for the regional mutation rate utility module."""

import logging
from typing import Dict, List, Optional, Union

import hail as hl
import numpy as np
import pytest
import scipy.optimize
import scipy.stats
import statsmodels.api as sm

from gnomad.utils.constraint import (
    MODELS_HT_SCHEMA,
    fit_regional_mutation_rate_models,
    normalize_regional_mutation_rate_expr,
    prepare_regional_mutation_rate_training_ht,
    regional_mutation_rate_expr,
    regional_mutation_rate_normalization_factors_agg_expr,
)
from gnomad.utils.constraint.regional_mutation_rate import logger

INTERVAL_TYPE = hl.tinterval(hl.tlocus("GRCh38"))
"""Type of the window intervals in the test feature and rate Tables."""

ROW_TYPE = hl.tstruct(
    y=hl.tint32,
    a=hl.tfloat64,
    b=hl.tfloat64,
    c=hl.tfloat64,
    context=hl.tstr,
)
"""Row type of the test training Tables."""


GRADIENT_TOL = {"fit_regularized": 1e-5, "newton": 1e-12}
"""
How close to 0 the gradient of the mean log loss is at an unpenalized fit, by method.

``fit_regularized`` (Gnocchi's call) stops when SLSQP changes the loss by less than
1e-10, at a gradient of about 1e-6; Newton's method gets to rounding.
"""


def _expit(x: np.ndarray) -> np.ndarray:
    """Return the logistic function of ``x``."""
    return 1.0 / (1.0 + np.exp(-x))


def _window(start: int, end: int) -> hl.Interval:
    """Return the chr1 interval ``[start, end)``."""
    return hl.Interval(
        hl.Locus("chr1", start, "GRCh38"), hl.Locus("chr1", end, "GRCh38")
    )


def _training_rows(n: int = 2000, seed: int = 0, context: str = "AAA") -> List[Dict]:
    """
    Return training rows whose labels follow a logistic model of ``a`` and ``b``.

    ``c`` is 0.
    """
    rng = np.random.default_rng(seed)
    a = rng.normal(size=n)
    b = 3 * rng.normal(size=n) + 5
    y = rng.random(n) < _expit(-2 + 0.8 * a - 0.5 * (b - 5) / 3)
    return [
        {
            "y": int(y[i]),
            "a": float(a[i]),
            "b": float(b[i]),
            "c": 0.0,
            "context": context,
        }
        for i in range(n)
    ]


def _lognormal_rows(x: np.ndarray, y: np.ndarray) -> List[Dict]:
    """Return AAA training rows with labels ``y`` and features ``a``, ``b``, ``c``."""
    return [
        {
            "y": int(y[i]),
            "a": float(x[i, 0]),
            "b": float(x[i, 1]),
            "c": float(x[i, 2]),
            "context": "AAA",
        }
        for i in range(len(y))
    ]


def _heavy_tailed_rows() -> List[Dict]:
    """
    Return 200 rows of three lognormal features, labeled by a logistic model of ``a``.

    The features have an sd of 2 on the log scale, so a few standardized values are
    far out. The second full Newton step from the start overshoots on these rows.
    """
    rng = np.random.default_rng(52)
    log_x = rng.normal(size=(200, 3))
    y = rng.random(200) < _expit(np.log(0.1 / 0.9) + 0.5 * log_x[:, 0])
    return _lognormal_rows(np.exp(2.0 * log_x), y)


def _rounding_rows() -> List[Dict]:
    """
    Return 50 rows of three lognormal features, with 2 of them mutated.

    The features have an sd of 2.5 on the log scale, so a few standardized values are
    far out. The log loss of these rows has a minimum, but at it 4 rows' fitted
    probabilities round to 0.
    """
    rng = np.random.default_rng(23)
    x = np.exp(2.5 * rng.normal(size=(50, 3)))
    y = rng.random(50) < 0.05
    return _lognormal_rows(x, y)


def _separated_rows() -> List[Dict]:
    """
    Return training rows where ``c`` is 1 on 5% of the non-mutated rows and 0 elsewhere.

    ``c`` separates the labels in part: the log loss falls without bound as its
    coefficient goes to minus infinity.
    """
    rng = np.random.default_rng(3)
    return [
        {**r, "c": float(r["y"] == 0 and rng.random() < 0.05)} for r in _training_rows()
    ]


def _training_ht(rows: List[Dict]) -> hl.Table:
    """Return a training Table of the rows."""
    return hl.Table.parallelize(rows, ROW_TYPE)


def _prepared(
    rows: List[Dict], features: Union[List[str], Dict[str, List[str]]]
) -> hl.Table:
    """Return the prepared training Table of the rows."""
    return prepare_regional_mutation_rate_training_ht(_training_ht(rows), features)


def _arrays(rows: List[Dict], features: List[str]) -> tuple:
    """Return the labels and the feature matrix of the rows, for numpy checks."""
    return (
        np.array([r["y"] for r in rows], dtype=float),
        np.array([[r[f] for f in features] for r in rows], dtype=float),
    )


def _models(ht: hl.Table) -> Dict[str, hl.Struct]:
    """Return the models of a models Table by context."""
    return {m.context: m for m in ht.collect()}


def _predict(model: hl.Struct, x: np.ndarray) -> np.ndarray:
    """Return a model's predicted probabilities for a feature matrix, with numpy."""
    z = (x - np.array(model.mean)) / np.array(model.sd)
    return _expit(model.intercept + z @ np.array(model.coefs))


def _log_loss(y: np.ndarray, p: np.ndarray) -> float:
    """Return the summed log loss of the labels under the predicted probabilities."""
    return float(-np.sum(y * np.log(p) + (1 - y) * np.log(1 - p)))


def _raise_on_n_rows(monkeypatch: pytest.MonkeyPatch, n_rows: int) -> None:
    """
    Make statsmodels' fits raise LinAlgError on fits of ``n_rows`` rows.

    Both ``fit_regularized`` and ``fit`` (used by ``"newton"``) are patched.
    statsmodels raises it on a singular or non-finite Hessian; the row count picks
    which fit does.
    """
    for name in ["fit_regularized", "fit"]:
        original = getattr(sm.Logit, name)

        def fit(self, *args, _original=original, **kwargs):
            if self.exog.shape[0] == n_rows:
                raise np.linalg.LinAlgError("Singular matrix")
            return _original(self, *args, **kwargs)

        monkeypatch.setattr(sm.Logit, name, fit)


def _warnings(caplog: pytest.LogCaptureFixture) -> list:
    """Return the warning messages the regional mutation rate module logged."""
    return [
        r.getMessage()
        for r in caplog.records
        if r.name == logger.name and r.levelno == logging.WARNING
    ]


class TestPrepareRegionalMutationRateTrainingHt:
    """Test the prepare_regional_mutation_rate_training_ht function."""

    ROWS = [
        {"y": 1, "a": 1.0, "b": 2.0, "c": 0.0, "context": "AAA"},
        {"y": 0, "a": None, "b": 3.0, "c": 0.0, "context": "AAA"},
        {"y": 0, "a": 1.0, "b": 4.0, "c": 0.0, "context": "ACG"},
        {"y": 1, "a": 1.0, "b": 5.0, "c": 0.0, "context": "CCC"},
    ]
    """Rows of three contexts, one with a missing feature."""

    def test_features_per_context(self) -> None:
        """
        Test each row's label, context, and context's features, and the globals.

        Rows with a missing value are kept, and a context without features has no
        ``x``.
        """
        features = {"AAA": ["b", "a"], "ACG": ["b"]}
        ht = _prepared(self.ROWS, features)
        assert list(ht.row) == ["label", "context", "x"]
        assert hl.eval(ht.features) == features
        assert [(r.label, r.context, r.x) for r in ht.collect()] == [
            (1.0, "AAA", [2.0, 1.0]),
            (0.0, "AAA", [3.0, None]),
            (0.0, "ACG", [4.0]),
            (1.0, "CCC", None),
        ]

    def test_one_feature_list(self) -> None:
        """Test that one list of features gives every context the same features."""
        ht = _prepared(self.ROWS, ["b", "a"])
        assert list(ht.row) == ["label", "context", "x"]
        assert hl.eval(ht.features) == ["b", "a"]
        assert [r.x for r in ht.collect()] == [
            [2.0, 1.0],
            [3.0, None],
            [4.0, 1.0],
            [5.0, 1.0],
        ]

    def test_feature_types(self) -> None:
        """
        Test that int and boolean features become float64 and string features raise.

        ``hl.float64`` would parse a string field, so it is rejected up front.
        """
        ht = hl.Table.parallelize(
            [{"y": True, "n": 2, "flag": True, "s": "1.5", "context": "AAA"}],
            hl.tstruct(
                y=hl.tbool, n=hl.tint32, flag=hl.tbool, s=hl.tstr, context=hl.tstr
            ),
        )
        prepared = prepare_regional_mutation_rate_training_ht(ht, ["n", "flag"])
        assert prepared.x.dtype == hl.tarray(hl.tfloat64)
        assert [(r.label, r.x) for r in prepared.collect()] == [(1.0, [2.0, 1.0])]
        with pytest.raises(ValueError, match="these are not: s"):
            prepare_regional_mutation_rate_training_ht(ht, {"AAA": ["n", "s"]})

    def test_fit_needs_a_prepared_table(self) -> None:
        """Test that the fit says how to prepare a Table it can't use."""
        with pytest.raises(ValueError, match="prepare_regional_mutation_rate"):
            fit_regional_mutation_rate_models(_training_ht(_training_rows()))


class TestFitRegionalMutationRateModels:
    """Test the fit_regional_mutation_rate_models function."""

    @staticmethod
    def _gradient(rows: List[Dict], model: hl.Struct) -> np.ndarray:
        """Return the gradient of the mean log loss at a model, with numpy."""
        y, x = _arrays(rows, model.features)
        z = (x - np.array(model.mean)) / np.array(model.sd)
        residual = _predict(model, x) - y
        return np.r_[residual.mean(), z.T @ residual / len(y)]

    @pytest.mark.parametrize("method", ["fit_regularized", "newton"])
    def test_minimizes_the_log_loss(self, method: str) -> None:
        """
        Test that the fit minimizes the mean log loss.

        The gradient of the mean log loss, with the features standardized with the
        stored ``mean`` and ``sd`` (ddof=0), is 0 at the fit, to the precision of the
        method (:data:`GRADIENT_TOL`).
        """
        rows = _training_rows()
        model = _models(
            fit_regional_mutation_rate_models(
                _prepared(rows, {"AAA": ["a", "b"]}), unpenalized_method=method
            )
        )["AAA"]
        assert self._gradient(rows, model) == pytest.approx(
            [0, 0, 0], abs=GRADIENT_TOL[method]
        )
        _, x = _arrays(rows, ["a", "b"])
        assert model.mean == pytest.approx(list(x.mean(axis=0)))
        assert model.sd == pytest.approx(list(x.std(axis=0)))
        assert model.converged
        assert model.ave == pytest.approx(_expit(model.intercept))

    def test_default_is_gnocchis_statsmodels_call(self) -> None:
        """
        Test that the unpenalized fit by default is the statsmodels call Gnocchi made.

        Gnocchi's models, and Ruchit's refits, call
        ``sm.Logit(y, sm.add_constant(z)).fit_regularized(method="l1", alpha=0.0)``
        on the standardized features, rotated by a PCA that keeps every component,
        which doesn't change an unpenalized fit's predictions.
        """
        rows = _training_rows()
        model = _models(
            fit_regional_mutation_rate_models(_prepared(rows, {"AAA": ["a", "b"]}))
        )["AAA"]
        y, x = _arrays(rows, ["a", "b"])
        z = scipy.stats.zscore(x)
        gnocchi = sm.Logit(y, sm.add_constant(z, has_constant="add")).fit_regularized(
            method="l1", alpha=0.0, disp=False
        )
        assert [model.intercept, *model.coefs] == pytest.approx(
            list(gnocchi.params), rel=1e-9
        )

    def test_unknown_unpenalized_method_raises(self) -> None:
        """Test that the fit rejects an unknown method."""
        ht = _prepared(_training_rows(), {"AAA": ["a", "b"]})
        with pytest.raises(ValueError, match="unpenalized_method must be one of"):
            fit_regional_mutation_rate_models(ht, unpenalized_method="bfgs")

    @pytest.mark.parametrize("method", ["fit_regularized", "newton"])
    def test_heavy_tailed_features(self, method: str) -> None:
        """
        Test that the fit reaches the minimum on heavy-tailed rows.

        statsmodels' Newton's method has no step halving. From its start at 0 it
        reaches the minimum on these rows; from the label rate's intercept, where the
        Hail fit started, its first step overshot to a singular Hessian and it raised
        an error. SLSQP, which ``fit_regularized`` uses, searches along each step.
        """
        rows = _heavy_tailed_rows()
        model = _models(
            fit_regional_mutation_rate_models(
                _prepared(rows, {"AAA": ["a", "b", "c"]}), unpenalized_method=method
            )
        )["AAA"]
        assert model.converged
        assert self._gradient(rows, model) == pytest.approx(
            [0, 0, 0, 0], abs=GRADIENT_TOL[method]
        )

    @pytest.mark.parametrize("value", [float("nan"), float("inf")])
    def test_non_finite_features_raise(self, value: float) -> None:
        """
        Test that a NaN or infinite feature value makes the fit raise.

        NaN counts as defined in Hail, so such a row survived the missing-value
        filter and made its context's model NaN.
        """
        rows = _training_rows()
        rows[3]["a"] = value
        ht = _prepared(rows, {"AAA": ["a", "b"]})
        with pytest.raises(ValueError, match="1 training rows have a NaN or infinite"):
            fit_regional_mutation_rate_models(ht)

    @pytest.mark.parametrize("label", [2.0, float("nan")])
    def test_labels_must_be_0_or_1(self, label: float) -> None:
        """
        Test that a label other than 0 or 1, including NaN, makes the fit raise.

        A NaN label counts as defined in Hail, and crashed the fit with an unrelated
        error; a label of 2 was counted as mutated.
        """
        ht = _training_ht(_training_rows())
        ht = prepare_regional_mutation_rate_training_ht(
            ht,
            {"AAA": ["a", "b"]},
            label_expr=hl.if_else(ht.a > 2, label, hl.float64(ht.y)),
        )
        with pytest.raises(ValueError, match="have a label other than 0 or 1"):
            fit_regional_mutation_rate_models(ht)

    @pytest.mark.parametrize("method", ["fit_regularized", "newton"])
    def test_collinear_features(
        self, caplog: pytest.LogCaptureFixture, method: str
    ) -> None:
        """
        Test that collinear features fit with the same predictions, or are flagged.

        ``c`` is a linear function of ``a``, so the Hessian is singular, and which
        outcome a fit gets depends on rounding, so on the row order and the platform's
        linear algebra library. On 300 random orders of these rows on macOS, 10
        ``fit_regularized`` and 16 ``newton`` fits raised LinAlgError, which leaves
        the context without a model, with a warning, and 32 ``newton`` fits didn't
        converge, also with a warning; in the order Hail collects them, ``newton``
        converged on macOS and raised in CI on Linux. A fit that converges predicts
        what the model without ``c`` does, to the precision of the method.
        """
        rows = [{**r, "c": 2 * r["a"] + 1} for r in _training_rows()]
        with caplog.at_level(logging.WARNING):
            collinear = _models(
                fit_regional_mutation_rate_models(
                    _prepared(rows, {"AAA": ["a", "b", "c"]}),
                    unpenalized_method=method,
                )
            )
        if "AAA" not in collinear:
            assert any(
                "raised LinAlgError" in m and "AAA" in m for m in _warnings(caplog)
            )
            return
        model = collinear["AAA"]
        if method == "newton" and not model.converged:
            assert any("AAA did not converge" in m for m in _warnings(caplog))
            return
        without_c = _models(
            fit_regional_mutation_rate_models(
                _prepared(rows, {"AAA": ["a", "b"]}), unpenalized_method=method
            )
        )["AAA"]
        _, x = _arrays(rows, ["a", "b", "c"])
        assert model.converged
        assert list(_predict(model, x)) == pytest.approx(
            list(_predict(without_c, x[:, :2])),
            rel=1e-4 if method == "fit_regularized" else 1e-6,
        )

    @pytest.mark.parametrize(
        "method",
        [
            "fit_regularized",
            pytest.param(
                "newton",
                marks=pytest.mark.xfail(
                    strict=False,
                    reason="statsmodels' Newton adds only an absolute ridge of 1e-10 to"
                    " a nearly singular Hessian, so its steps keep moving along the"
                    " near-null direction.",
                ),
            ),
        ],
    )
    def test_near_duplicate_features_converge(self, method: str) -> None:
        """
        Test that a feature duplicated up to tiny noise still converges.

        ``b`` is ``a`` plus noise with sd 1e-6, so the Hessian is nearly singular.
        SLSQP converges. statsmodels' Newton doesn't (expected to fail), but if a
        statsmodels release fixes that, the test passes without failing the run.
        """
        rng = np.random.default_rng(0)
        a, c = rng.normal(size=5000), rng.normal(size=5000)
        b = a + 1e-6 * rng.normal(size=5000)
        y = rng.random(5000) < _expit(-2 + 0.5 * a - 0.3 * c)
        rows = [
            {
                "y": int(y_i),
                "a": float(a_i),
                "b": float(b_i),
                "c": float(c_i),
                "context": "AAA",
            }
            for y_i, a_i, b_i, c_i in zip(y, a, b, c)
        ]
        model = _models(
            fit_regional_mutation_rate_models(
                _prepared(rows, ["a", "b", "c"]), unpenalized_method=method
            )
        )["AAA"]
        assert model.converged

    @pytest.mark.parametrize("method", ["fit_regularized", "newton"])
    @pytest.mark.parametrize("separation", ["partial", "complete"])
    def test_separated_labels(
        self, caplog: pytest.LogCaptureFixture, method: str, separation: str
    ) -> None:
        """
        Test that a fit whose features separate the labels is flagged and not applied.

        The log loss of these rows has no minimum. statsmodels' Newton steps run out of
        iterations, but SLSQP stops normally, so only the linear program finds the
        separation for ``fit_regularized``; with ``c`` separating the labels in part,
        no fitted probability rounds to 0 or 1 either. The model is marked not
        converged, so its context gets a rate of 1.0 when the rates are applied.
        """
        if separation == "partial":
            separated = _separated_rows()
        else:
            separated = [{**r, "y": int(r["a"] > 0.5)} for r in _training_rows()]
        rows = separated + _training_rows(seed=1, context="ACG")
        with caplog.at_level(logging.WARNING):
            models_ht = fit_regional_mutation_rate_models(
                _prepared(rows, {"AAA": ["a", "b", "c"], "ACG": ["a", "b"]}),
                unpenalized_method=method,
            )
            models = _models(models_ht)
        assert not models["AAA"].converged
        assert models["ACG"].converged
        assert any(
            "AAA did not converge" in m and "separate the labels" in m
            for m in _warnings(caplog)
        )
        windows = hl.Table.parallelize(
            [{"a": 0.0, "b": 5.0, "c": 1.0}],
            hl.tstruct(a=hl.tfloat64, b=hl.tfloat64, c=hl.tfloat64),
        )
        windows = windows.annotate(
            adj_r=regional_mutation_rate_expr(windows.row, models_ht, ["AAA", "ACG"])
        )
        assert windows.collect()[0].adj_r["AAA"] == 1.0

    def test_separation_check_that_fails_is_logged(
        self, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
    ) -> None:
        """Test that a separation check whose linear program fails is only logged."""
        monkeypatch.setattr(
            scipy.optimize,
            "linprog",
            lambda *args, **kwargs: scipy.optimize.OptimizeResult(status=1),
        )
        with caplog.at_level(logging.WARNING):
            model = _models(
                fit_regional_mutation_rate_models(
                    _prepared(_training_rows(), {"AAA": ["a", "b"]})
                )
            )["AAA"]
        assert model.converged
        assert any(
            "AAA: whether its features separate the labels couldn't be checked" in m
            for m in _warnings(caplog)
        )

    @pytest.mark.parametrize("method", ["fit_regularized", "newton"])
    def test_fit_that_raises_has_no_model(
        self,
        monkeypatch: pytest.MonkeyPatch,
        caplog: pytest.LogCaptureFixture,
        method: str,
    ) -> None:
        """
        Test that a context whose fit raises LinAlgError gets no model, with a warning.

        The error stopped every context's fit. As in Ruchit's refits, the context is
        left without a model instead, so it gets a rate of 1.0.
        """
        rows = _training_rows() + _training_rows(n=1500, seed=1, context="ACG")
        _raise_on_n_rows(monkeypatch, 1500)
        with caplog.at_level(logging.WARNING):
            models = _models(
                fit_regional_mutation_rate_models(
                    _prepared(rows, ["a", "b"]), unpenalized_method=method
                )
            )
        assert sorted(models) == ["AAA"]
        assert any(
            "raised LinAlgError" in m and "ACG (Singular matrix)" in m
            for m in _warnings(caplog)
        )

    @pytest.mark.parametrize("method", ["fit_regularized", "newton"])
    def test_rounded_probabilities_are_logged(
        self, caplog: pytest.LogCaptureFixture, method: str
    ) -> None:
        """
        Test that fitted probabilities of 0 or 1 at a real minimum are only logged.

        At these rows' minimum (the gradient is 0), 4 fitted probabilities round to 0.
        That marked the fit not converged, as if its features separated the labels;
        R's glm.fit only warns.
        """
        rows = _rounding_rows()
        with caplog.at_level(logging.WARNING):
            model = _models(
                fit_regional_mutation_rate_models(
                    _prepared(rows, {"AAA": ["a", "b", "c"]}), unpenalized_method=method
                )
            )["AAA"]
        assert model.converged
        assert self._gradient(rows, model) == pytest.approx(
            [0, 0, 0, 0], abs=GRADIENT_TOL[method]
        )
        assert any(
            "AAA: 4 training rows have a fitted probability numerically 0 or 1" in m
            for m in _warnings(caplog)
        )

    def test_counts_and_expressions(self) -> None:
        """Test the label counts, and labels and contexts from other expressions."""
        rows = _training_rows()
        ht = _training_ht(rows).rename({"y": "label", "context": "ctx"})
        model = _models(
            fit_regional_mutation_rate_models(
                prepare_regional_mutation_rate_training_ht(
                    ht, {"AAA": ["a", "b"]}, label_expr=ht.label, context_expr=ht.ctx
                )
            )
        )["AAA"]
        n_mutated = sum(r["y"] for r in rows)
        assert (model.n_mutated, model.n_background) == (
            n_mutated,
            len(rows) - n_mutated,
        )

    @pytest.mark.parametrize("value", [0.0, 0.4123])
    def test_constant_feature_is_left_out(self, value: float) -> None:
        """
        Test that a feature with a single value is left out of the model.

        Standardizing a constant feature divides by an sd of 0, or, for a constant
        like 0.4123 whose computed mean differs from it by rounding, by a tiny sd.
        The kept features' mean, sd, and coefficients stay aligned with them.
        """
        rows = [{**r, "c": value} for r in _training_rows()]
        model = _models(
            fit_regional_mutation_rate_models(_prepared(rows, {"AAA": ["a", "c", "b"]}))
        )["AAA"]
        expected = _models(
            fit_regional_mutation_rate_models(_prepared(rows, {"AAA": ["a", "b"]}))
        )["AAA"]
        assert model.features == ["a", "b"]
        for field in ["mean", "sd", "coefs"]:
            assert model[field] == pytest.approx(expected[field])

    def test_nearly_constant_feature(self) -> None:
        """
        Test that a feature that varies little next to its mean gets its exact sd.

        An sd from the sum of squares, in the same pass as the mean, is NaN for these
        values, which made the fit fail for every context. Half the rows have the
        larger value, since without a penalty a feature that sets one row apart
        separates its label.
        """
        rows = [
            {**r, "c": 0.4123 + 1e-9 * (i % 2)} for i, r in enumerate(_training_rows())
        ]
        model = _models(
            fit_regional_mutation_rate_models(_prepared(rows, {"AAA": ["a", "b", "c"]}))
        )["AAA"]
        _, x = _arrays(rows, ["a", "b", "c"])
        assert model.features == ["a", "b", "c"]
        assert model.sd == pytest.approx(list(x.std(axis=0)), rel=1e-6)
        assert model.converged

    def test_rows_with_missing_values_are_dropped(self) -> None:
        """
        Test that rows missing the label or a model feature aren't counted or used.

        A missing value in a field that isn't a feature doesn't drop the row.
        """
        rows = _training_rows()
        for r in rows[:10]:
            r["a"] = None
        for r in rows[10:15]:
            r["y"] = None
        for r in rows[15:]:
            r["c"] = None
        model = _models(
            fit_regional_mutation_rate_models(_prepared(rows, {"AAA": ["a", "b"]}))
        )["AAA"]
        assert model.n_mutated + model.n_background == len(rows) - 15
        assert model.n_mutated == sum(r["y"] for r in rows[15:])

    def test_rows_missing_the_context_are_dropped(self) -> None:
        """Test that with one feature list, rows missing the context aren't used."""
        rows = _training_rows()
        for r in rows[:100]:
            r["context"] = None
        models = _models(fit_regional_mutation_rate_models(_prepared(rows, ["a", "b"])))
        assert sorted(models) == ["AAA"]
        assert models["AAA"].n_mutated + models["AAA"].n_background == len(rows) - 100

    def test_context_without_complete_rows_is_logged(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test that one feature list logs a context whose rows all miss a feature.

        It has no complete rows, so no model, as with a feature list per context.
        """
        rows = _training_rows() + [
            {**r, "a": None} for r in _training_rows(n=200, seed=1, context="ACG")
        ]
        with caplog.at_level(logging.INFO, logger=logger.name):
            models = _models(
                fit_regional_mutation_rate_models(_prepared(rows, ["a", "b"]))
            )
        assert sorted(models) == ["AAA"]
        assert any("No model for ACG" in r.getMessage() for r in caplog.records)

    @pytest.mark.parametrize(
        "case", ["no_mutated", "no_background", "no_varying_feature"]
    )
    def test_no_model(self, case: str) -> None:
        """Test that there's no model without both labels or a varying feature."""
        rows = _training_rows()
        if case == "no_mutated":
            rows = [r for r in rows if r["y"] == 0]
        elif case == "no_background":
            rows = [r for r in rows if r["y"] == 1]
        else:
            rows = [{**r, "a": 1.0, "b": 2.0} for r in rows]
        ht = fit_regional_mutation_rate_models(_prepared(rows, {"AAA": ["a", "b"]}))
        assert ht.count() == 0

    @pytest.mark.parametrize("method", ["fit_regularized", "newton"])
    def test_not_converged(self, caplog: pytest.LogCaptureFixture, method: str) -> None:
        """Test that a fit stopped at ``max_iter`` is flagged and logged."""
        with caplog.at_level(logging.WARNING):
            model = _models(
                fit_regional_mutation_rate_models(
                    _prepared(_training_rows(), {"AAA": ["a", "b"]}),
                    max_iter=1,
                    unpenalized_method=method,
                )
            )["AAA"]
        assert not model.converged
        assert any("AAA did not converge" in m for m in _warnings(caplog))

    @pytest.mark.parametrize(
        "method, tol", [("fit_regularized", 1e-3), ("newton", 1.0)]
    )
    def test_tol(self, method: str, tol: float) -> None:
        """
        Test that ``tol`` sets when each fit stops.

        With a loose tolerance, SLSQP's accuracy or Newton's largest coefficient
        change, the fit stops early and reports converged, with a gradient of about
        0.01 rather than 0.
        """
        rows = _training_rows()
        model = _models(
            fit_regional_mutation_rate_models(
                _prepared(rows, {"AAA": ["a", "b"]}),
                tol=tol,
                unpenalized_method=method,
            )
        )["AAA"]
        assert model.converged
        assert np.abs(self._gradient(rows, model)).max() > 1e-3

    def test_one_feature_list(self) -> None:
        """
        Test that one list of features fits every context with rows on those features.

        The models equal those from a dict giving each context the same list.
        """
        rows = _training_rows(seed=1) + _training_rows(seed=2, context="ACG")
        shared = _models(fit_regional_mutation_rate_models(_prepared(rows, ["a", "b"])))
        per_context = _models(
            fit_regional_mutation_rate_models(
                _prepared(rows, {"AAA": ["a", "b"], "ACG": ["a", "b"]})
            )
        )
        assert sorted(shared) == sorted(per_context) == ["AAA", "ACG"]
        for context, model in shared.items():
            assert model.features == per_context[context].features
            for field in ["mean", "sd", "coefs", "intercept"]:
                assert model[field] == pytest.approx(per_context[context][field])

    def test_models_per_context(self) -> None:
        """
        Test that contexts fit together each get the model of their own rows.

        The contexts have different numbers and orders of features, so their rows'
        ``x`` differ in length, as for CpG contexts. A feature constant in one
        context is left out of that context's model only, a context with no rows
        gets no model, and rows of a context without features are ignored.
        """
        aaa = _training_rows(seed=1)
        acg = [
            {**r, "c": r["a"] * r["b"]} for r in _training_rows(seed=2, context="ACG")
        ]
        ggg = _training_rows(seed=3, context="GGG")
        features = {"AAA": ["a", "b", "c"], "ACG": ["c", "b"], "CCC": ["a"]}
        models = _models(
            fit_regional_mutation_rate_models(_prepared(aaa + acg + ggg, features))
        )
        assert sorted(models) == ["AAA", "ACG"]
        assert models["AAA"].features == ["a", "b"]
        assert models["ACG"].features == ["c", "b"]
        for context, rows in [("AAA", aaa), ("ACG", acg)]:
            alone = _models(
                fit_regional_mutation_rate_models(
                    _prepared(rows, {context: features[context]})
                )
            )[context]
            for field in ["mean", "sd", "coefs", "intercept"]:
                assert models[context][field] == pytest.approx(alone[field])


def _features_ht(rows: list) -> hl.Table:
    """Return a feature Table keyed by window with float features ``a`` and ``b``."""
    return hl.Table.parallelize(
        [{"interval": _window(s, e), "a": a, "b": b} for s, e, a, b in rows],
        hl.tstruct(interval=INTERVAL_TYPE, a=hl.tfloat64, b=hl.tfloat64),
        key="interval",
    )


def _models_ht() -> hl.Table:
    """
    Return two one-feature models with hand-computable rates.

    The AAA model's rate is ``expit(0.5 + (a - 1)) / 0.6``, and the ACG model's is
    ``expit(-b / 2) / 0.5``.
    """
    common = {"n_mutated": 10, "n_background": 10, "converged": True}
    return hl.Table.parallelize(
        [
            {
                "context": "AAA",
                "features": ["a"],
                "mean": [1.0],
                "sd": [1.0],
                "coefs": [1.0],
                "intercept": 0.5,
                "ave": 0.6,
                **common,
            },
            {
                "context": "ACG",
                "features": ["b"],
                "mean": [0.0],
                "sd": [2.0],
                "coefs": [-1.0],
                "intercept": 0.0,
                "ave": 0.5,
                **common,
            },
        ],
        MODELS_HT_SCHEMA,
        key="context",
    )


def _rates(
    features_ht: hl.Table,
    models_ht: hl.Table,
    contexts: List[str],
    missing_feature_rate: Optional[float] = 1.0,
) -> Dict[int, Optional[Dict[str, float]]]:
    """Return each window's rates by its start, from regional_mutation_rate_expr."""
    ht = features_ht.annotate(
        adj_r=regional_mutation_rate_expr(
            features_ht.row, models_ht, contexts, missing_feature_rate
        )
    )
    assert ht.adj_r.dtype == hl.tdict(hl.tstr, hl.tfloat64)
    return {r.interval.start.position: r.adj_r for r in ht.collect()}


class TestRegionalMutationRateExpr:
    """Test the regional_mutation_rate_expr function."""

    def test_rates(self) -> None:
        """
        Test the rate per window and the 1.0 fill.

        A window missing a context's feature gets 1.0 for that context, contexts
        without a model get 1.0, and a window with no rate for any modeled context
        has no rates.
        """
        rates = _rates(
            _features_ht(
                [(1, 1001, 0.5, 2.0), (1001, 2001, 1.0, None), (2001, 3001, None, None)]
            ),
            _models_ht(),
            ["AAA", "ACG", "CCC"],
        )
        assert rates[1] == pytest.approx(
            {"AAA": _expit(0.0) / 0.6, "ACG": _expit(-1.0) / 0.5, "CCC": 1.0}
        )
        assert rates[1001] == pytest.approx(
            {"AAA": _expit(0.5) / 0.6, "ACG": 1.0, "CCC": 1.0}
        )
        assert rates[2001] is None

    def test_only_requested_contexts(self) -> None:
        """
        Test that models of contexts that weren't asked for are ignored.

        The second window has an AAA rate but no ACG rate, so with only ACG asked
        for it has no rates rather than ACG filled with 1.0.
        """
        rates = _rates(
            _features_ht([(1, 1001, 0.5, 2.0), (1001, 2001, 1.0, None)]),
            _models_ht(),
            ["ACG"],
        )
        assert rates[1] == pytest.approx({"ACG": _expit(-1.0) / 0.5})
        assert rates[1001] is None

    @pytest.mark.parametrize("fill", [0.0, 2.0, None])
    def test_missing_feature_rate(self, fill: Optional[float]) -> None:
        """
        Test that a context missing a model feature gets ``missing_feature_rate``.

        With None, its rate is left missing, while a context without a model still
        gets 1.0. A fill of 0.0 catches a truthiness check on the argument, which
        would leave the rate missing.
        """
        features_ht = _features_ht([(1, 1001, 1.0, None)])
        rates = _rates(features_ht, _models_ht(), ["ACG", "AAA", "CCC"], fill)[1]
        assert rates["ACG"] == fill
        assert rates["AAA"] == pytest.approx(_expit(0.5) / 0.6)
        assert rates["CCC"] == 1.0

    def test_model_values_are_used_in_place(self) -> None:
        """
        Test a model whose mean, sd, coefficient, intercept, and ave all differ.

        Swapping any two of them in applying the model changes the rate, which the
        other models' values, 0 and 1 for several, would not show.
        """
        models_ht = hl.Table.parallelize(
            [
                {
                    "context": "AAA",
                    "features": ["a"],
                    "mean": [2.0],
                    "sd": [3.0],
                    "coefs": [0.7],
                    "intercept": -0.4,
                    "ave": 0.25,
                    "n_mutated": 10,
                    "n_background": 10,
                    "converged": True,
                }
            ],
            MODELS_HT_SCHEMA,
            key="context",
        )
        rates = _rates(
            _features_ht([(1, 1001, 4.0, None), (1001, 2001, -1.0, None)]),
            models_ht,
            ["AAA"],
        )
        assert rates[1]["AAA"] == pytest.approx(_expit(-0.4 + 0.7 * 2 / 3) / 0.25)
        assert rates[1001]["AAA"] == pytest.approx(_expit(-0.4 - 0.7) / 0.25)

    def test_missing_feature_rate_defaults_to_none(self) -> None:
        """
        Test that by default a context missing a model feature has a missing rate.

        A 1.0 filled in before normalizing ended up at 1 / factor; left missing, it
        stays out of the factors and can be filled with 1.0 afterwards.
        """
        features_ht = _features_ht([(1, 1001, 1.0, None)])
        ht = features_ht.annotate(
            adj_r=regional_mutation_rate_expr(
                features_ht.row, _models_ht(), ["AAA", "ACG"]
            )
        )
        rates = ht.collect()[0].adj_r
        assert rates["ACG"] is None
        assert rates["AAA"] == pytest.approx(_expit(0.5) / 0.6)

    def test_contexts(self) -> None:
        """Test that a context listed twice gets one rate, and no contexts no rates."""
        features_ht = _features_ht([(1, 1001, 0.5, 2.0)])
        rates = _rates(features_ht, _models_ht(), ["ACG", "ACG"])
        assert rates == {1: pytest.approx({"ACG": _expit(-1.0) / 0.5})}
        assert _rates(features_ht, _models_ht(), []) == {1: None}

    def test_no_models(self) -> None:
        """Test that with no models every window's rates are missing."""
        rates = _rates(
            _features_ht([(1, 1001, 0.0, 2.0)]), _models_ht().filter(False), ["AAA"]
        )
        assert rates == {1: None}

    @pytest.mark.parametrize("value", [float("nan"), float("inf"), float("-inf")])
    def test_non_finite_features_are_missing(self, value: float) -> None:
        """
        Test that a NaN or infinite feature value counts as a missing feature.

        A NaN rate passed the normalization's filter and made its context's factor,
        and every rate in that context, NaN; an infinite value gave a rate of 1/ave or
        0.
        """
        features_ht = _features_ht([(1, 1001, value, 2.0)])
        assert _rates(features_ht, _models_ht(), ["AAA", "ACG"])[1] == pytest.approx(
            {"AAA": 1.0, "ACG": _expit(-1.0) / 0.5}
        )
        assert _rates(features_ht, _models_ht(), ["AAA", "ACG"], None)[1]["AAA"] is None

    @pytest.mark.parametrize("skip", [False, True, None])
    def test_non_converged_models(
        self, caplog: pytest.LogCaptureFixture, skip: Optional[bool]
    ) -> None:
        """
        Test that a model that didn't converge is skipped, or applied, with a warning.

        It was applied silently. Skipped, by default, its context gets 1.0, as a
        context without a model does. None here means the default.
        """
        models_ht = _models_ht()
        models_ht = models_ht.annotate(converged=models_ht.context != "AAA")
        features_ht = _features_ht([(1, 1001, 0.5, 2.0)])
        kwargs = {} if skip is None else {"skip_non_converged": skip}
        with caplog.at_level(logging.WARNING):
            ht = features_ht.annotate(
                adj_r=regional_mutation_rate_expr(
                    features_ht.row, models_ht, ["AAA", "ACG"], **kwargs
                )
            )
            rates = ht.collect()[0].adj_r
        assert rates == pytest.approx(
            {
                "AAA": _expit(0.0) / 0.6 if skip is False else 1.0,
                "ACG": _expit(-1.0) / 0.5,
            }
        )
        assert any(
            m.startswith("The models of AAA didn't converge") for m in _warnings(caplog)
        )

    def test_every_model_skipped(self, caplog: pytest.LogCaptureFixture) -> None:
        """
        Test that with every model skipped, every window's rates are missing.

        No window is covered by a model. The warning said the skipped contexts get
        1.0 and then that every rate is missing; it now says they are skipped.
        """
        models_ht = _models_ht().annotate(converged=False)
        features_ht = _features_ht([(1, 1001, 0.5, 2.0), (1001, 2001, 1.0, None)])
        with caplog.at_level(logging.WARNING):
            rates = _rates(features_ht, models_ht, ["AAA", "ACG", "CCC"])
        assert rates == {1: None, 1001: None}
        messages = _warnings(caplog)
        assert any(
            m.startswith("The models of AAA, ACG didn't converge; they are skipped")
            for m in messages
        )
        assert "None of the contexts has a model to apply" in messages[-1]

    def test_matches_the_fitted_model(self) -> None:
        """
        Test that the rate is the fitted model's prediction divided by ``ave``.

        The two features have different means and sds, so the test covers the mean
        subtraction, each feature's sd and coefficient, and the feature order, which
        isn't the order of the feature Table's fields. A window at the training means
        has rate 1, and a window missing a feature has no rate.
        """
        models_ht = fit_regional_mutation_rate_models(
            _prepared(_training_rows(), {"AAA": ["b", "a"]})
        )
        model = _models(models_ht)["AAA"]
        means = dict(zip(model.features, model.mean))
        values = [
            (-1.0, 9.0),
            (0.5, 5.0),
            (2.0, 1.0),
            (means["a"], means["b"]),
            (None, 1.0),
        ]
        rates = _rates(
            _features_ht(
                [
                    (1 + 1000 * i, 1001 + 1000 * i, a, b)
                    for i, (a, b) in enumerate(values)
                ]
            ),
            models_ht,
            ["AAA"],
        )
        # The values are (a, b); the model's features are (b, a).
        expected = _predict(model, np.array(values[:4])[:, ::-1]) / model.ave
        assert [rates[1 + 1000 * i]["AAA"] for i in range(4)] == pytest.approx(
            list(expected)
        )
        assert rates[3001]["AAA"] == pytest.approx(1.0)
        assert rates[4001] is None
        assert not np.allclose(expected[:3], 1.0)


def _rate_ht() -> hl.Table:
    """Return two windows with rates for AAA, ACG, and CCC."""
    return hl.Table.parallelize(
        [
            {
                "interval": _window(1, 100),
                "adj_r": {"AAA": 2.0, "ACG": 0.5, "CCC": 3.0},
            },
            {
                "interval": _window(100, 200),
                "adj_r": {"AAA": 1.0, "ACG": 1.0, "CCC": 1.0},
            },
        ],
        hl.tstruct(interval=INTERVAL_TYPE, adj_r=hl.tdict(hl.tstr, hl.tfloat64)),
        key="interval",
    )


def _sites_ht() -> hl.Table:
    """
    Return weighted sites, one outside the windows and some not positively weighted.

    An AAA site in the first window has a negative weight, which counted would
    change AAA's factor. The CCC sites are in the first window, but one has weight 0
    and the other no weight, so CCC has no positively weighted site to normalize on.
    """
    ht = hl.Table.parallelize(
        [
            {"pos": 10, "context": "AAA", "weight": 1.0},
            {"pos": 150, "context": "AAA", "weight": 3.0},
            {"pos": 20, "context": "ACG", "weight": 2.0},
            {"pos": 500, "context": "AAA", "weight": 10.0},
            {"pos": 30, "context": "AAA", "weight": None},
            {"pos": 40, "context": "AAA", "weight": 0.0},
            {"pos": 70, "context": "AAA", "weight": -1.0},
            {"pos": 50, "context": "CCC", "weight": 0.0},
            {"pos": 60, "context": "CCC", "weight": None},
        ],
        hl.tstruct(pos=hl.tint32, context=hl.tstr, weight=hl.tfloat64),
    )
    return ht.key_by(locus=hl.locus("chr1", ht.pos, "GRCh38"))


def _normalization_factors(sites_ht: hl.Table, rate_ht: hl.Table) -> dict:
    """Return the normalization factors of the sites' rates, weighted by ``weight``."""
    return sites_ht.aggregate(
        regional_mutation_rate_normalization_factors_agg_expr(
            sites_ht.context,
            rate_ht[sites_ht.locus].adj_r.get(sites_ht.context),
            sites_ht.weight,
        )
    )


class TestRegionalMutationRateNormalizationFactorsAggExpr:
    """Test the regional_mutation_rate_normalization_factors_agg_expr function."""

    def test_factors(self) -> None:
        """
        Test that a factor is the weighted mean rate of the sites in a window.

        Sites outside every window, or with a missing, 0, or negative weight, are
        left out. A context with no positively weighted site in a window (CCC) gets
        no factor rather than 0 / 0.
        """
        factors = _normalization_factors(_sites_ht(), _rate_ht())
        assert factors == pytest.approx({"AAA": (1 * 2 + 3 * 1) / 4, "ACG": 0.5})

    def test_missing_rates_are_left_out(self) -> None:
        """
        Test that a missing rate in a window is left out of its context's factor.

        ``regional_mutation_rate_expr`` leaves such rates missing when its
        ``missing_feature_rate`` is None.
        """
        rate_ht = _rate_ht()
        rate_ht = rate_ht.annotate(
            adj_r=hl.if_else(
                rate_ht.interval.start.position == 100,
                hl.dict({"AAA": hl.missing(hl.tfloat64), "ACG": 1.0, "CCC": 1.0}),
                rate_ht.adj_r,
            )
        )
        factors = _normalization_factors(_sites_ht(), rate_ht)
        assert factors == pytest.approx({"AAA": 2.0, "ACG": 0.5})

    @pytest.mark.parametrize("value", [float("nan"), float("inf")])
    def test_non_finite_rates_are_left_out(self, value: float) -> None:
        """
        Test that a NaN or infinite rate is left out of its context's factor.

        A NaN rate counts as defined in Hail, so it made the factor, and every
        normalized rate in that context, NaN.
        """
        rate_ht = _rate_ht()
        rate_ht = rate_ht.annotate(
            adj_r=hl.if_else(
                rate_ht.interval.start.position == 100,
                hl.dict({"AAA": value, "ACG": 1.0, "CCC": 1.0}),
                rate_ht.adj_r,
            )
        )
        factors = _normalization_factors(_sites_ht(), rate_ht)
        assert factors == pytest.approx({"AAA": 2.0, "ACG": 0.5})


class TestNormalizeRegionalMutationRateExpr:
    """Test the normalize_regional_mutation_rate_expr function."""

    @pytest.mark.parametrize("as_expr", [False, True])
    def test_normalized_mean_is_one(self, as_expr: bool) -> None:
        """
        Test that normalized rates average 1, and contexts without a factor stay.

        The factors can be a dict or a dict expression.
        """
        sites_ht = _sites_ht()
        rate_ht = _rate_ht()
        factors = _normalization_factors(sites_ht, rate_ht)
        if as_expr:
            factors = hl.literal(factors, hl.tdict(hl.tstr, hl.tfloat64))
        rate_ht = rate_ht.annotate(
            adj_r=normalize_regional_mutation_rate_expr(rate_ht.adj_r, factors)
        )
        rates = {r.interval.start.position: r.adj_r for r in rate_ht.collect()}
        assert (1 * rates[1]["AAA"] + 3 * rates[100]["AAA"]) / 4 == pytest.approx(1.0)
        assert rates[1]["ACG"] == pytest.approx(1.0)
        assert rates[100]["ACG"] == pytest.approx(2.0)
        assert rates[1]["CCC"] == 3.0

    def test_missing_rates_stay_missing(self) -> None:
        """Test that a missing rate stays missing, and a missing dict stays missing."""
        ht = hl.Table.parallelize(
            [{"i": 0, "adj_r": {"AAA": None, "ACG": 1.0}}, {"i": 1, "adj_r": None}],
            hl.tstruct(i=hl.tint32, adj_r=hl.tdict(hl.tstr, hl.tfloat64)),
            key="i",
        )
        ht = ht.annotate(
            adj_r=normalize_regional_mutation_rate_expr(
                ht.adj_r, {"AAA": 2.0, "ACG": 0.5}
            )
        )
        assert [r.adj_r for r in ht.collect()] == [{"AAA": None, "ACG": 2.0}, None]
