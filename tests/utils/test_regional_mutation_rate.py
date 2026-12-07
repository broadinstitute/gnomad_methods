"""Tests for the regional mutation rate utility module."""

import logging
import warnings
from typing import Dict, List, Optional, Union

import hail as hl
import numpy as np
import pytest
import scipy.optimize
import scipy.stats
import statsmodels.api as sm
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import LogisticRegression

import gnomad.utils.constraint.regional_mutation_rate as rrm
from gnomad.utils.constraint import (
    MODELS_HT_SCHEMA,
    choose_regional_mutation_rate_penalty,
    fit_regional_mutation_rate_models,
    normalize_regional_mutation_rate_expr,
    prepare_regional_mutation_rate_training_ht,
    regional_mutation_rate_expr,
    regional_mutation_rate_normalization_factors_agg_expr,
    screen_regional_mutation_rate_features,
    tune_regional_mutation_rate_penalty,
)
from gnomad.utils.constraint.regional_mutation_rate import (
    _separates,
    _wald_test,
    logger,
)

INTERVAL_TYPE = hl.tinterval(hl.tlocus("GRCh38"))
"""Type of the window intervals in the test feature and rate Tables."""

ROW_TYPE = hl.tstruct(
    y=hl.tint32,
    a=hl.tfloat64,
    b=hl.tfloat64,
    c=hl.tfloat64,
    context=hl.tstr,
    fold=hl.tstr,
)
"""Row type of the test training Tables."""

GRADIENT_TOL = 1e-12
"""
How close to 0 the gradient of the penalized mean log loss must be at a fit.

scikit-learn's Newton solver stops when its largest component is at most ``tol``,
so the tests that check the gradient fit with this ``tol``, tighter than the
default of 1e-8: a fit that stops a step early then fails them.
"""


NEWTON_NOT_CONVERGED = "Newton solver did not converge after 3 iterations."
"""scikit-learn's warning that the Newton solver ran out of iterations."""

LINE_SEARCH_FALLBACK = (
    "Line search of Newton solver NewtonCholeskySolver at iteration #3 did not"
    " converge after 21 line search refinement iterations. It will now resort to lbfgs"
    " instead."
)
"""scikit-learn's warning that a failed line search hands the fit to L-BFGS."""

LBFGS_FAILED = "lbfgs failed to converge after 2 iteration(s) (status=1)"
"""scikit-learn's warning that L-BFGS failed (the start of it)."""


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

    ``c`` is 0, and the rows alternate between the folds ``even`` and ``odd``.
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
            "fold": "odd" if i % 2 else "even",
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
            "fold": None,
        }
        for i in range(len(y))
    ]


def _heavy_tailed_rows() -> List[Dict]:
    """
    Return 200 rows of three lognormal features, labeled by a logistic model of ``a``.

    The features have an sd of 2 on the log scale, so a few standardized values are
    far out.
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
    rows: List[Dict],
    features: Union[List[str], Dict[str, List[str]]],
    fold: bool = False,
) -> hl.Table:
    """Return the prepared training Table of the rows, with their fold if asked."""
    ht = _training_ht(rows)
    return prepare_regional_mutation_rate_training_ht(
        ht, features, fold_expr=ht.fold if fold else None
    )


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
        {"y": 1, "a": 1.0, "b": 2.0, "c": 0.0, "context": "AAA", "fold": "odd"},
        {"y": 0, "a": None, "b": 3.0, "c": 0.0, "context": "AAA", "fold": None},
        {"y": 0, "a": 1.0, "b": 4.0, "c": 0.0, "context": "ACG", "fold": "even"},
        {"y": 1, "a": 1.0, "b": 5.0, "c": 0.0, "context": "CCC", "fold": "odd"},
    ]
    """Rows of three contexts, one with a missing feature and one with no fold."""

    def test_features_per_context(self) -> None:
        """
        Test each row's label, context, fold, and context's features, and the globals.

        Rows with a missing value are kept, and a context without features has no
        ``x``.
        """
        features = {"AAA": ["b", "a"], "ACG": ["b"]}
        ht = _prepared(self.ROWS, features, fold=True)
        assert list(ht.row) == ["label", "context", "fold", "x"]
        assert hl.eval(ht.features) == features
        assert [(r.label, r.context, r.fold, r.x) for r in ht.collect()] == [
            (1.0, "AAA", "odd", [2.0, 1.0]),
            (0.0, "AAA", None, [3.0, None]),
            (0.0, "ACG", "even", [4.0]),
            (1.0, "CCC", "odd", None),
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

    def test_fold_must_be_a_string(self) -> None:
        """
        Test that a fold that isn't a string raises.

        A boolean or integer fold used to be kept, and the tuning then failed with an
        unrelated type error after two passes over the Table.
        """
        ht = _training_ht(_training_rows())
        with pytest.raises(ValueError, match="fold_expr must be a string"):
            prepare_regional_mutation_rate_training_ht(
                ht, ["a", "b"], fold_expr=ht.fold == "odd"
            )

    def test_fit_and_tune_need_a_prepared_table(self) -> None:
        """Test that the fit and the tuning say how to prepare a Table they can't use."""
        with pytest.raises(ValueError, match="prepare_regional_mutation_rate"):
            fit_regional_mutation_rate_models(_training_ht(_training_rows()))
        with pytest.raises(ValueError, match="no fold.*with a fold_expr"):
            tune_regional_mutation_rate_penalty(
                _prepared(_training_rows(), {"AAA": ["a", "b"]}), [0.3]
            )


class TestFitRegionalMutationRateModels:
    """Test the fit_regional_mutation_rate_models function."""

    @staticmethod
    def _gradient(
        rows: List[Dict], model: hl.Struct, penalty: float = 0.0
    ) -> np.ndarray:
        """
        Return the gradient of the penalized summed log loss at a model, with numpy.

        It is divided by the number of rows, so it is on the scale of the mean log
        loss that the fits' tolerances apply to.
        """
        y, x = _arrays(rows, model.features)
        z = (x - np.array(model.mean)) / np.array(model.sd)
        residual = _predict(model, x) - y
        coefs = np.array(model.coefs)
        return np.r_[residual.sum(), z.T @ residual + penalty * coefs] / len(y)

    @pytest.mark.parametrize("penalty", [None, 20.0, 600])
    def test_minimizes_the_penalized_log_loss(self, penalty: Optional[float]) -> None:
        """
        Test that the fit minimizes summed log loss + penalty / 2 * sum(coef ** 2).

        The gradient of that objective, with the intercept unpenalized and the
        features standardized with the stored ``mean`` and ``sd`` (ddof=0), is 0 at
        the fit, to the fit's tolerance (:data:`GRADIENT_TOL`), on the scale of the
        mean log loss. With no penalty given, there is none. The models Table records
        the penalty as a float64, also when it is given as an int.
        """
        rows = _training_rows()
        ht = _prepared(rows, {"AAA": ["a", "b"]})
        models_ht = (
            fit_regional_mutation_rate_models(ht, tol=GRADIENT_TOL)
            if penalty is None
            else fit_regional_mutation_rate_models(ht, penalty, tol=GRADIENT_TOL)
        )
        assert models_ht.ridge_penalty.dtype == hl.tfloat64
        assert hl.eval(models_ht.ridge_penalty) == float(penalty or 0.0)
        model = _models(models_ht)["AAA"]
        assert self._gradient(rows, model, penalty or 0.0) == pytest.approx(
            [0, 0, 0], abs=GRADIENT_TOL
        )
        _, x = _arrays(rows, ["a", "b"])
        assert model.mean == pytest.approx(list(x.mean(axis=0)))
        assert model.sd == pytest.approx(list(x.std(axis=0)))
        assert model.converged
        assert model.ave == pytest.approx(_expit(model.intercept))

    def test_maximum_likelihood_fit_near_gnocchis(self) -> None:
        """
        Test that the unpenalized fit is the maximum likelihood fit, near Gnocchi's.

        It matches statsmodels' Newton's method run to a tight tolerance. Gnocchi's
        models, and Ruchit's refits, call
        ``sm.Logit(y, sm.add_constant(z)).fit_regularized(method="l1", alpha=0.0)``
        on the standardized features (rotated by a PCA that keeps every component,
        which doesn't change an unpenalized fit's predictions); SLSQP stops close to
        the same fit.
        """
        rows = _training_rows()
        model = _models(
            fit_regional_mutation_rate_models(_prepared(rows, {"AAA": ["a", "b"]}))
        )["AAA"]
        y, x = _arrays(rows, ["a", "b"])
        z = sm.add_constant(scipy.stats.zscore(x), has_constant="add")
        mle = sm.Logit(y, z).fit(method="newton", tol=1e-12, maxiter=100, disp=False)
        gnocchi = sm.Logit(y, z).fit_regularized(method="l1", alpha=0.0, disp=False)
        assert [model.intercept, *model.coefs] == pytest.approx(
            list(mle.params), rel=1e-7
        )
        assert [model.intercept, *model.coefs] == pytest.approx(
            list(gnocchi.params), rel=1e-4
        )

    def test_heavy_tailed_features(self) -> None:
        """
        Test that the fit reaches the minimum on heavy-tailed rows.

        A few standardized values are far out, which made an earlier fit, started at
        the label rate's intercept, overshoot to a singular Hessian and raise an
        error. The gradient is 0 at the fit.
        """
        rows = _heavy_tailed_rows()
        model = _models(
            fit_regional_mutation_rate_models(
                _prepared(rows, {"AAA": ["a", "b", "c"]}), tol=GRADIENT_TOL
            )
        )["AAA"]
        assert model.converged
        assert self._gradient(rows, model) == pytest.approx(
            [0, 0, 0, 0], abs=GRADIENT_TOL
        )

    def test_heavy_tailed_features_with_a_penalty(self) -> None:
        """
        Test that a penalized fit reaches the minimum on heavy-tailed rows.

        A few standardized values of these lognormal rows are far out, which kept an
        earlier fit with full Newton steps from converging at this penalty. The
        gradient of the penalized objective is 0 at the fit.
        """
        rows = _rounding_rows()
        model = _models(
            fit_regional_mutation_rate_models(
                _prepared(rows, {"AAA": ["a", "b", "c"]}), 0.5, tol=GRADIENT_TOL
            )
        )["AAA"]
        assert model.converged
        assert self._gradient(rows, model, 0.5) == pytest.approx(
            [0, 0, 0, 0], abs=GRADIENT_TOL
        )

    def test_penalized_fit_can_round_probabilities(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test that a penalized fit with fitted probabilities of 0 or 1 is logged too.

        At a penalty of 5e-4 a fitted probability of these rows still rounds to 0 at
        the minimum. A small penalty doesn't keep a fit from extreme rates, so this
        is logged as it is without a penalty, though the fit converges.
        """
        rows = _rounding_rows()
        with caplog.at_level(logging.WARNING):
            model = _models(
                fit_regional_mutation_rate_models(
                    _prepared(rows, {"AAA": ["a", "b", "c"]}), 5e-4, tol=GRADIENT_TOL
                )
            )["AAA"]
        assert model.converged
        assert self._gradient(rows, model, 5e-4) == pytest.approx(
            [0, 0, 0, 0], abs=GRADIENT_TOL
        )
        assert any(
            "AAA: 1 training rows have a fitted probability numerically 0 or 1" in m
            for m in _warnings(caplog)
        )

    @pytest.mark.parametrize("penalty", [1e-8, 600.0])
    def test_penalized_fit_of_separated_rows_is_logged(
        self, caplog: pytest.LogCaptureFixture, penalty: float
    ) -> None:
        """
        Test that a penalized fit whose features separate the labels is logged.

        A penalty gives the loss a minimum, so the fit converges, but at 1e-8 the
        rate of a window with ``c`` 1 is extreme (about 4e-7), and nothing flagged
        it. Separation is now checked at any penalty, and logged with the features
        of the separating direction found and the penalty.
        """
        with caplog.at_level(logging.WARNING):
            model = _models(
                fit_regional_mutation_rate_models(
                    _prepared(_separated_rows(), {"AAA": ["a", "b", "c"]}), penalty
                )
            )["AAA"]
        assert model.converged
        messages = [
            m
            for m in _warnings(caplog)
            if m.startswith("AAA: its features separate the labels")
        ]
        assert len(messages) == 1
        assert "c" in messages[0].split("direction found uses ")[1].split(")")[0].split(
            ", "
        )
        assert f"The ridge penalty ({penalty})" in messages[0]

    def test_penalized_fit_of_separated_rows_not_converged(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test that a penalized fit of separated rows that stops short is logged as both.

        The penalty gives the loss a minimum, but one iteration doesn't reach it.
        """
        with caplog.at_level(logging.WARNING):
            model = _models(
                fit_regional_mutation_rate_models(
                    _prepared(_separated_rows(), {"AAA": ["a", "b", "c"]}),
                    0.3,
                    max_iter=1,
                )
            )["AAA"]
        assert not model.converged
        messages = _warnings(caplog)
        assert any(
            m.startswith("AAA: its features separate the labels") for m in messages
        )
        assert any(
            "AAA did not converge: it ran out of iterations" in m for m in messages
        )

    @pytest.mark.parametrize("penalty", [-1.0, float("nan"), float("inf"), None, True])
    def test_fit_and_tune_reject_bad_penalties(self, penalty: float) -> None:
        """
        Test that the fit and the tuning reject a penalty that can't be used.

        A negative penalty rewards large coefficients, a NaN penalty makes the models
        NaN, and an infinite one leaves no fit. None and a bool aren't penalties.
        Tuning with no penalties raises too.
        """
        ht = _prepared(_training_rows(), {"AAA": ["a", "b"]}, fold=True)
        with pytest.raises(ValueError, match="finite and at least 0"):
            fit_regional_mutation_rate_models(ht, penalty)
        with pytest.raises(ValueError, match="finite and at least 0"):
            tune_regional_mutation_rate_penalty(ht, [0.3, penalty])
        with pytest.raises(ValueError, match="No ridge penalties"):
            tune_regional_mutation_rate_penalty(ht, [])

    @pytest.mark.parametrize("value", [float("nan"), float("inf")])
    def test_non_finite_features_raise(self, value: float) -> None:
        """
        Test that a NaN or infinite feature value makes the fit and the tuning raise.

        NaN counts as defined in Hail, so such a row survived the missing-value
        filter and made its context's model NaN.
        """
        rows = _training_rows()
        rows[3]["a"] = value
        ht = _prepared(rows, {"AAA": ["a", "b"]}, fold=True)
        with pytest.raises(ValueError, match="1 training rows have a NaN or infinite"):
            fit_regional_mutation_rate_models(ht)
        with pytest.raises(ValueError, match="NaN or infinite"):
            tune_regional_mutation_rate_penalty(ht, [0.3])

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

    def test_collinear_features(self, caplog: pytest.LogCaptureFixture) -> None:
        """
        Test that collinear features fit with the same predictions as without them.

        ``c`` is a linear function of ``a``, so the Hessian is singular: the Newton
        step can't be solved, and scikit-learn finishes the fit with L-BFGS, warning
        with SciPy's LinAlgWarning, not a ConvergenceWarning, so the fit converges.
        The fallback is logged, since the collinear features' coefficients aren't
        identifiable. statsmodels, which fit these models before, inverted the
        Hessian after the fit and could raise LinAlgError, leaving the context
        without a model.
        """
        rows = [{**r, "c": 2 * r["a"] + 1} for r in _training_rows()]
        with caplog.at_level(logging.WARNING):
            model = _models(
                fit_regional_mutation_rate_models(
                    _prepared(rows, {"AAA": ["a", "b", "c"]})
                )
            )["AAA"]
        assert any(
            m.startswith("AAA: scikit-learn's Newton solver hit a singular Hessian")
            and "coefficients aren't identifiable" in m
            for m in _warnings(caplog)
        )
        without_c = _models(
            fit_regional_mutation_rate_models(_prepared(rows, {"AAA": ["a", "b"]}))
        )["AAA"]
        _, x = _arrays(rows, ["a", "b", "c"])
        assert model.converged
        assert list(_predict(model, x)) == pytest.approx(
            list(_predict(without_c, x[:, :2])), rel=1e-5
        )

    def test_collinear_fallback_that_runs_out_of_iterations(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test a fallback to L-BFGS that runs out of iterations.

        L-BFGS gets the iterations Newton's method left of ``max_iter``, here too few,
        so the fit is not converged, and the fallback's warning doesn't say its
        predictions are right.
        """
        rows = [{**r, "c": 2 * r["a"] + 1} for r in _training_rows()]
        with caplog.at_level(logging.WARNING):
            model = _models(
                fit_regional_mutation_rate_models(
                    _prepared(rows, {"AAA": ["a", "b", "c"]}), max_iter=3
                )
            )["AAA"]
        messages = _warnings(caplog)
        assert not model.converged
        assert any("AAA did not converge" in m for m in messages)
        fallback = [m for m in messages if m.startswith("AAA: scikit-learn's Newton")]
        assert fallback == [
            "AAA: scikit-learn's Newton solver hit a singular Hessian (collinear"
            " features), so the fit was finished with L-BFGS."
        ]

    def test_near_duplicate_features_converge(self) -> None:
        """
        Test that a feature duplicated up to tiny noise still converges.

        ``b`` is ``a`` plus noise with sd 1e-6, so the Hessian is nearly singular.
        statsmodels' Newton's method, which fit these models before, kept moving
        along the near-null direction and didn't converge. The predictions must match
        those of the same fit with ``b - a`` rescaled, which spans the same features
        without the near-duplicate, since a wrong fit can also be marked converged.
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
                "fold": None,
            }
            for y_i, a_i, b_i, c_i in zip(y, a, b, c)
        ]
        model = _models(
            fit_regional_mutation_rate_models(_prepared(rows, ["a", "b", "c"]))
        )["AAA"]
        assert model.converged
        reference_rows = [{**r, "b": (r["b"] - r["a"]) * 1e6} for r in rows]
        reference = _models(
            fit_regional_mutation_rate_models(
                _prepared(reference_rows, ["a", "b", "c"])
            )
        )["AAA"]
        _, x = _arrays(rows, ["a", "b", "c"])
        _, reference_x = _arrays(reference_rows, ["a", "b", "c"])
        assert reference.converged
        assert list(_predict(model, x)) == pytest.approx(
            list(_predict(reference, reference_x)), rel=1e-5
        )

    @pytest.mark.parametrize("separation", ["partial", "complete"])
    def test_separated_labels(
        self, caplog: pytest.LogCaptureFixture, separation: str
    ) -> None:
        """
        Test that a fit whose features separate the labels is flagged and not applied.

        The log loss of these rows has no minimum, but scikit-learn doesn't report
        either fit as failed: with ``c`` separating the labels in part, its Newton
        solver stops without a warning, and on the completely separated rows it only
        announces a fallback to L-BFGS. So only the linear program finds the
        separation, and the warning says the features separate the labels. The model is marked
        not converged, so its context gets a rate of 1.0 when the rates are applied.
        """
        if separation == "partial":
            separated = _separated_rows()
        else:
            separated = [{**r, "y": int(r["a"] > 0.5)} for r in _training_rows()]
        rows = separated + _training_rows(seed=1, context="ACG")
        with caplog.at_level(logging.WARNING):
            models_ht = fit_regional_mutation_rate_models(
                _prepared(rows, {"AAA": ["a", "b", "c"], "ACG": ["a", "b"]})
            )
            models = _models(models_ht)
        assert not models["AAA"].converged
        assert models["ACG"].converged
        # The warning names the features of the separating direction the linear
        # program found, which include the one that separates the labels (it isn't
        # unique, so it can include others).
        messages = [
            m
            for m in _warnings(caplog)
            if "AAA did not converge" in m and "separate the labels" in m
        ]
        assert len(messages) == 1
        uses = messages[0].split("the separating direction found uses ")[1][:-2]
        assert ("c" if separation == "partial" else "a") in uses.split(", ")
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

    @pytest.mark.parametrize("case", ["separated", "collinear"])
    def test_penalized_fit_has_a_minimum(self, case: str) -> None:
        """
        Test that a penalty fits rows on which an unpenalized fit has no unique minimum.

        The penalty makes the objective strictly convex: the fit of the separated rows
        converges, and collinear features get unique coefficients.
        """
        rows = (
            _separated_rows()
            if case == "separated"
            else [{**r, "c": 2 * r["a"] + 1} for r in _training_rows()]
        )
        model = _models(
            fit_regional_mutation_rate_models(
                _prepared(rows, {"AAA": ["a", "b", "c"]}), 600.0, tol=GRADIENT_TOL
            )
        )["AAA"]
        assert model.converged
        assert self._gradient(rows, model, 600.0) == pytest.approx(
            [0, 0, 0, 0], abs=GRADIENT_TOL
        )

    def test_rounded_probabilities_are_logged(
        self, caplog: pytest.LogCaptureFixture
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
                    _prepared(rows, {"AAA": ["a", "b", "c"]}), tol=GRADIENT_TOL
                )
            )["AAA"]
        assert model.converged
        assert self._gradient(rows, model) == pytest.approx(
            [0, 0, 0, 0], abs=GRADIENT_TOL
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

    def test_feature_differing_by_rounding_is_left_out(self) -> None:
        """
        Test that a feature whose values differ only by rounding is left out.

        ``c`` is 0.3 in most rows and ``0.1 + 0.2`` (0.30000000000000004) in ten
        non-mutated ones. Standardized, it would be an indicator of those ten rows,
        which separates the labels in part and leaves the fit not converged.
        """
        rows = _training_rows()
        background = [i for i, r in enumerate(rows) if r["y"] == 0][:10]
        rows = [
            {**r, "c": 0.1 + 0.2 if i in background else 0.3}
            for i, r in enumerate(rows)
        ]
        model = _models(
            fit_regional_mutation_rate_models(_prepared(rows, {"AAA": ["a", "b", "c"]}))
        )["AAA"]
        expected = _models(
            fit_regional_mutation_rate_models(_prepared(rows, {"AAA": ["a", "b"]}))
        )["AAA"]
        assert model.features == ["a", "b"]
        assert model.converged
        assert model.coefs == pytest.approx(expected.coefs)

    def test_nearly_constant_feature(self) -> None:
        """
        Test that a feature that varies little next to its mean gets its exact sd.

        The sd is computed from the deviations from the mean: from the sum of
        squares instead it would be NaN for these values. Half the rows have the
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

    def test_context_missing_from_the_features_dict_is_logged(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test that a context with rows but no entry in the features dict is logged.

        Its rows have no features, so they are dropped and it gets no model.
        """
        rows = _training_rows() + _training_rows(n=200, seed=1, context="ACG")
        with caplog.at_level(logging.WARNING):
            models = _models(
                fit_regional_mutation_rate_models(_prepared(rows, {"AAA": ["a", "b"]}))
            )
        assert sorted(models) == ["AAA"]
        assert _warnings(caplog) == [
            "No model for ACG: they have training rows but no entry in the features"
            " dict."
        ]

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

    @pytest.mark.parametrize("penalty", [0.0, 0.3])
    def test_not_converged(
        self, caplog: pytest.LogCaptureFixture, penalty: float
    ) -> None:
        """Test that a fit stopped at ``max_iter`` is flagged and logged."""
        with caplog.at_level(logging.WARNING):
            model = _models(
                fit_regional_mutation_rate_models(
                    _prepared(_training_rows(), {"AAA": ["a", "b"]}),
                    penalty,
                    max_iter=1,
                )
            )["AAA"]
        assert not model.converged
        messages = [m for m in _warnings(caplog) if "AAA did not converge" in m]
        assert messages == [
            "The model fit for AAA did not converge: it ran out of iterations"
            " (max_iter), or the L-BFGS fit scikit-learn fell back to failed."
        ]

    def test_penalized_fit_of_correlated_features_converges(self) -> None:
        """
        Test that a penalized fit of strongly correlated features converges.

        Each of 3 features is measured at 4 window sizes, correlated 0.999 from one
        size to the next, as the rr features are from 1 kb to 1 Mb windows. At a
        penalty of 1 scikit-learn's L-BFGS, which fit with a penalty before, took
        about 100 iterations on these rows, more than the 50 it was once limited to,
        which marked the fit not converged.
        """
        rng = np.random.default_rng(0)
        n, k = 3000, 3
        sizes = [rng.normal(size=(n, k))]
        for _ in range(3):
            sizes.append(
                0.999 * sizes[-1] + np.sqrt(1 - 0.999**2) * rng.normal(size=(n, k))
            )
        x = np.concatenate(sizes, axis=1)
        x[:, ::2] = np.exp(x[:, ::2])
        y = rng.random(n) < _expit(-2 + 0.4 * sizes[0][:, 0] - 0.3 * sizes[0][:, 1])
        features = [f"f{j}" for j in range(x.shape[1])]
        rows = [
            {
                "y": int(y[i]),
                "context": "AAA",
                **{f: float(x[i, j]) for j, f in enumerate(features)},
            }
            for i in range(n)
        ]
        ht = hl.Table.parallelize(
            rows,
            hl.tstruct(
                y=hl.tint32, context=hl.tstr, **{f: hl.tfloat64 for f in features}
            ),
        )
        model = _models(
            fit_regional_mutation_rate_models(
                prepare_regional_mutation_rate_training_ht(ht, features),
                1.0,
                tol=GRADIENT_TOL,
            )
        )["AAA"]
        assert model.converged
        assert self._gradient(rows, model, 1.0) == pytest.approx(
            [0] * (len(features) + 1), abs=GRADIENT_TOL
        )

    @pytest.mark.parametrize("penalty", [0.0, 0.3])
    @pytest.mark.parametrize(
        "messages, converged",
        [
            ([NEWTON_NOT_CONVERGED], False),
            ([LINE_SEARCH_FALLBACK], True),
            ([LINE_SEARCH_FALLBACK, LBFGS_FAILED], False),
        ],
    )
    def test_convergence_warnings(
        self,
        monkeypatch: pytest.MonkeyPatch,
        caplog: pytest.LogCaptureFixture,
        messages: List[str],
        converged: bool,
        penalty: float,
    ) -> None:
        """
        Test which of scikit-learn's ConvergenceWarnings mark a fit not converged.

        A warning that the Newton solver ran out of iterations does, and so does one
        that L-BFGS failed. A warning that a failed Newton step makes it "resort to
        lbfgs" only announces the fallback, so it doesn't: whether the fit converged
        is then L-BFGS's result. The fallback is logged.
        """
        original = LogisticRegression.fit

        def fit(self, *args, **kwargs):
            result = original(self, *args, **kwargs)
            for message in messages:
                warnings.warn(message, ConvergenceWarning)
            return result

        monkeypatch.setattr(LogisticRegression, "fit", fit)
        with caplog.at_level(logging.WARNING):
            model = _models(
                fit_regional_mutation_rate_models(
                    _prepared(_training_rows(), {"AAA": ["a", "b"]}), penalty
                )
            )["AAA"]
        assert model.converged == converged
        assert any(
            m.startswith("AAA: scikit-learn's Newton solver hit a failed Newton step")
            for m in _warnings(caplog)
        ) == (LINE_SEARCH_FALLBACK in messages)

    @pytest.mark.parametrize("category", [DeprecationWarning, FutureWarning])
    def test_deprecations_are_raised_again(
        self, monkeypatch: pytest.MonkeyPatch, category: type
    ) -> None:
        """
        Test that a deprecation from the fit is raised again, not hidden.

        The fit's warnings are recorded so only the convergence ones are reported;
        a deprecation of this call must still reach the caller.
        """
        original = LogisticRegression.fit

        def fit(self, *args, **kwargs):
            warnings.warn("this call will change", category)
            return original(self, *args, **kwargs)

        monkeypatch.setattr(LogisticRegression, "fit", fit)
        with pytest.warns(category, match="this call will change"):
            model = _models(
                fit_regional_mutation_rate_models(
                    _prepared(_training_rows(), {"AAA": ["a", "b"]})
                )
            )["AAA"]
        assert model.converged

    def test_tol(self) -> None:
        """
        Test that ``tol`` sets when each fit stops.

        With a loose tolerance on the gradient, the fit stops early and reports
        converged, with a gradient above 1e-3 rather than 0.
        """
        rows = _training_rows()
        model = _models(
            fit_regional_mutation_rate_models(
                _prepared(rows, {"AAA": ["a", "b"]}), tol=0.05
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


class TestScreenRegionalMutationRateFeatures:
    """Test the screen_regional_mutation_rate_features function."""

    @staticmethod
    def _screen(ht: hl.Table) -> Dict[tuple, hl.Struct]:
        """Return the screen of a prepared Table by context and feature."""
        return {
            (r.context, r.feature): r
            for r in screen_regional_mutation_rate_features(ht).collect()
        }

    @staticmethod
    def _check_statsmodels(r: hl.Struct, rows: List[Dict], feature: str) -> None:
        """
        Check a screen row against statsmodels' fit of the label on the feature.

        The fit is the univariate unpenalized logistic fit of the label on
        ``scipy.stats.zscore`` of the feature (ddof=0), by statsmodels' Newton's
        method to a tight tolerance, and its Wald test. Gnocchi's screen called
        ``sm.Logit(y, sm.add_constant(z)).fit_regularized()``, which stops close to
        the same fit. The p-value is compared on the log scale, since the p-values of
        the real features are around 1e-40.
        """
        y, x = _arrays(rows, [feature])
        z = sm.add_constant(scipy.stats.zscore(x), has_constant="add")
        fit = sm.Logit(y, z).fit(method="newton", tol=1e-12, maxiter=100, disp=False)
        assert r.converged
        # A noise feature's coefficient is near 0, where rel alone is very tight.
        assert r.coef == pytest.approx(fit.params[1], rel=1e-6, abs=1e-9)
        assert r.se == pytest.approx(fit.bse[1], rel=1e-6)
        assert r.coef / r.se == pytest.approx(fit.tvalues[1], rel=1e-6)
        assert np.log(r.p_value) == pytest.approx(np.log(fit.pvalues[1]), rel=1e-6)
        assert (r.n, r.n_mutated) == (len(y), int(y.sum()))

    def test_matches_statsmodels(self) -> None:
        """
        Test each feature's coefficient, standard error, and p-value against statsmodels.

        ``c`` is constant, so it has no row.
        """
        rows = _training_rows()
        screen = self._screen(_prepared(rows, {"AAA": ["a", "b", "c"]}))
        assert sorted(screen) == [("AAA", "a"), ("AAA", "b")]
        for feature in ["a", "b"]:
            self._check_statsmodels(screen[("AAA", feature)], rows, feature)

    def test_noise_feature(self) -> None:
        """
        Test a feature with no association with the label against statsmodels.

        Its p-value is far above any selection cutoff.
        """
        rng = np.random.default_rng(5)
        rows = [{**r, "a": float(rng.normal())} for r in _training_rows()]
        r = self._screen(_prepared(rows, {"AAA": ["a"]}))[("AAA", "a")]
        self._check_statsmodels(r, rows, "a")
        assert r.p_value > 0.05

    def test_rows_missing_another_feature_count(self) -> None:
        """
        Test that each feature is fit on the rows where it is defined.

        A row missing ``a`` still counts for ``b``, as each feature was screened on
        its own rows in Gnocchi: ``a`` matches statsmodels' fit on the rows that have
        it, and ``b`` the fit on all the rows.
        """
        rows = _training_rows()
        for r in rows[:100]:
            r["a"] = None
        screen = self._screen(_prepared(rows, {"AAA": ["a", "b"]}))
        self._check_statsmodels(screen[("AAA", "a")], rows[100:], "a")
        self._check_statsmodels(screen[("AAA", "b")], rows, "b")

    def test_rows_missing_the_label_or_context_are_left_out(self) -> None:
        """
        Test that rows with a missing label or context aren't counted or fit.

        The screen drops them in its own filter, since it keeps rows missing a
        feature. With one feature list, a row with a missing context still has its
        features, so only that filter drops it.
        """
        rows = _training_rows()
        extra = [{**r, "y": None} for r in _training_rows(n=200, seed=7)] + [
            {**r, "context": None} for r in _training_rows(n=50, seed=8)
        ]
        screen = self._screen(_prepared(rows + extra, ["a"]))
        self._check_statsmodels(screen[("AAA", "a")], rows, "a")

    def test_separating_feature(self) -> None:
        """
        Test that a feature that separates the labels gets a p-value near 1.

        ``c`` separates the labels in part, so its log loss has no minimum, but the
        Newton solver stops without a warning, with a large standard error, as SLSQP
        did in Gnocchi's screen. The screen doesn't check for separation, so the fit
        converges, and its p-value is far above any selection cutoff. The other
        features' fits are unaffected.
        """
        screen = self._screen(_prepared(_separated_rows(), {"AAA": ["a", "c"]}))
        c = screen[("AAA", "c")]
        assert c.converged
        assert c.p_value > 0.5
        assert screen[("AAA", "a")].p_value < 1e-10

    def test_check_separation(self, caplog: pytest.LogCaptureFixture) -> None:
        """
        Test that with ``check_separation`` a separating feature gets no p-value.

        ``c`` separates the labels in part, so its fit is marked not converged, and
        logged; ``a`` doesn't, so its fit is the same as without the check. The
        Table records the setting.
        """
        ht = _prepared(_separated_rows(), {"AAA": ["a", "c"]})
        with caplog.at_level(logging.WARNING):
            checked_ht = screen_regional_mutation_rate_features(
                ht, check_separation=True
            )
            checked = {(r.context, r.feature): r for r in checked_ht.collect()}
        c = checked[("AAA", "c")]
        assert not c.converged
        assert (c.coef, c.se, c.p_value) == (None, None, None)
        assert checked[("AAA", "a")] == self._screen(ht)[("AAA", "a")]
        assert hl.eval(checked_ht.check_separation)
        assert any(
            "did not converge or their feature separates the labels" in m
            and m.endswith(": AAA|c.")
            for m in _warnings(caplog)
        )

    @pytest.mark.parametrize(
        "case, separated",
        [("complete", True), ("partial", True), ("tie", True), ("none", False)],
    )
    def test_one_feature_separation_check(self, case: str, separated: bool) -> None:
        """
        Test the one-feature separation check against the linear program.

        With one feature, ``_separates`` checks whether every mutated row is on one
        side of every background row, ties allowed. The linear program it uses with
        more features gives the same answer.
        """
        rng = np.random.default_rng(4)
        y = (rng.random(200) < 0.3).astype(float)
        x = rng.normal(size=200)
        if case == "complete":
            x = np.where(y == 1, np.abs(x) + 0.1, -np.abs(x))
        elif case == "partial":
            x = np.where(y == 1, 0.0, np.round(np.abs(x)))
        elif case == "tie":
            x = np.where(y == 1, 1.0 + np.abs(x), np.minimum(np.abs(x), 1.0))
        exog = np.c_[np.ones(len(y)), (x - x.mean()) / x.std()]
        a = np.where(y == 1, 1.0, -1.0)[:, None] * exog
        lp = scipy.optimize.linprog(
            -a.sum(axis=0),
            A_ub=-a,
            b_ub=np.zeros(len(y)),
            bounds=(-1, 1),
            method="highs",
        )
        assert _separates(y, exog) == ([0] if separated else [])
        assert ((a @ lp.x).max() > 1e-6) == separated

    def test_wald_test_that_cant_be_computed(self) -> None:
        """
        Test that a singular or non-finite information matrix gives no p-value.

        A constant feature, and fitted probabilities that round to 0 or 1, make the
        information singular. A NaN p-value would be selected by a cutoff, since
        NaN > cutoff is False.
        """
        z = np.array([-1.0, -1.0, 1.0, 1.0])
        assert _wald_test(np.zeros(4), 0.0, 0.5) == (None, None)
        assert _wald_test(z, 800.0, 0.0) == (None, None)
        with np.errstate(invalid="ignore"):
            assert _wald_test(z, 0.0, np.nan) == (None, None)
        # At p = 0.5 every row adds the identity over 4 to the information.
        assert _wald_test(z, 0.0, 0.0) == pytest.approx((1.0, 1.0))

    def test_max_iter_and_tol(self, caplog: pytest.LogCaptureFixture) -> None:
        """
        Test that ``max_iter`` and ``tol`` reach the fits.

        One iteration from 0 doesn't converge at the default tolerance, so the fit
        has no p-value, and is logged. With a tolerance larger than any gradient, the
        fit converges after its first step, short of the full fit.
        """
        ht = _prepared(_training_rows(), {"AAA": ["a"]})
        with caplog.at_level(logging.WARNING):
            one_step = screen_regional_mutation_rate_features(ht, max_iter=1).collect()
        assert not one_step[0].converged
        assert (one_step[0].coef, one_step[0].se, one_step[0].p_value) == (
            None,
            None,
            None,
        )
        assert any("1 of 1 screen fits" in m for m in _warnings(caplog))
        loose = screen_regional_mutation_rate_features(ht, tol=10.0)
        full = screen_regional_mutation_rate_features(ht)
        loose, full = loose.collect()[0], full.collect()[0]
        assert loose.converged
        assert loose.coef != pytest.approx(full.coef, rel=1e-3)

    def test_pairs_with_no_fit(self, caplog: pytest.LogCaptureFixture) -> None:
        """
        Test that (context, feature) pairs with no fit have no row, and are logged.

        ``a`` is missing in every row, ``c`` is constant, and GGG has no rows. With no
        fit at all, the screen is an empty Table that still records its features.
        """
        rows = [{**r, "a": None} for r in _training_rows()]
        with caplog.at_level(logging.WARNING):
            screen = self._screen(
                _prepared(rows, {"AAA": ["a", "b", "c"], "GGG": ["b"]})
            )
        assert sorted(screen) == [("AAA", "b")]
        assert any(
            "3 of 4 (context, feature) pairs" in m and "AAA|a, AAA|c, GGG|b" in m
            for m in _warnings(caplog)
        )
        empty = screen_regional_mutation_rate_features(
            _prepared(rows, {"AAA": ["a", "c"]})
        )
        assert empty.collect() == []
        assert hl.eval(empty.features) == {"AAA": ["a", "c"]}

    def test_context_without_labels_is_logged(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test that one feature list logs a context none of whose rows has a label.

        Its features have no screen fit, as with a feature list per context, and it
        is recorded in the ``features`` global.
        """
        rows = _training_rows() + [
            {**r, "y": None} for r in _training_rows(n=50, seed=1, context="GGG")
        ]
        with caplog.at_level(logging.WARNING):
            ht = screen_regional_mutation_rate_features(_prepared(rows, ["a", "b"]))
        assert sorted((r.context, r.feature) for r in ht.collect()) == [
            ("AAA", "a"),
            ("AAA", "b"),
        ]
        assert hl.eval(ht.features) == {"AAA": ["a", "b"], "GGG": ["a", "b"]}
        assert any(
            "2 of 4 (context, feature) pairs" in m and "GGG|a, GGG|b" in m
            for m in _warnings(caplog)
        )

    def test_contexts(self) -> None:
        """
        Test that each context is screened on its own features and rows.

        CCC's rows all have label 0, so it has no rows. With one feature list,
        every context the rows have is screened on it. The ``features`` global
        records what was screened, so a selection from a screen of other features
        can be caught.
        """
        rows = (
            _training_rows(context="AAA")
            + _training_rows(seed=1, context="ACG")
            + [{**r, "y": 0, "context": "CCC"} for r in _training_rows(n=50, seed=2)]
        )
        features = {"AAA": ["a"], "ACG": ["b"], "CCC": ["a"]}
        per_context_ht = screen_regional_mutation_rate_features(
            _prepared(rows, features)
        )
        assert hl.eval(per_context_ht.features) == features
        per_context = {(r.context, r.feature): r for r in per_context_ht.collect()}
        assert sorted(per_context) == [("AAA", "a"), ("ACG", "b")]
        self._check_statsmodels(per_context[("AAA", "a")], rows[:2000], "a")
        self._check_statsmodels(per_context[("ACG", "b")], rows[2000:4000], "b")
        one_list_ht = screen_regional_mutation_rate_features(_prepared(rows, ["a"]))
        assert hl.eval(one_list_ht.features) == {
            "AAA": ["a"],
            "ACG": ["a"],
            "CCC": ["a"],
        }
        one_list = {(r.context, r.feature): r for r in one_list_ht.collect()}
        assert sorted(one_list) == [("AAA", "a"), ("ACG", "a")]

    def test_bad_inputs_raise(self) -> None:
        """
        Test that an unprepared Table, repeated features, NaN, and bad labels raise.

        A feature listed twice for a context would have each of its rows fit twice,
        shrinking its standard error by a factor of sqrt(2). A bad row is counted
        once, not once per feature.
        """
        with pytest.raises(ValueError, match="prepare_regional_mutation_rate"):
            screen_regional_mutation_rate_features(_training_ht(_training_rows()))
        with pytest.raises(ValueError, match=r"more than once.*'AAA': \['a'\]"):
            screen_regional_mutation_rate_features(
                _prepared(_training_rows(), {"AAA": ["a", "b", "a"]})
            )
        rows = _training_rows()
        rows[3]["a"] = float("nan")
        rows[3]["b"] = float("inf")
        with pytest.raises(ValueError, match="^1 training rows have a NaN or infinite"):
            screen_regional_mutation_rate_features(_prepared(rows, {"AAA": ["a", "b"]}))
        ht = _training_ht(_training_rows())
        ht = prepare_regional_mutation_rate_training_ht(
            ht,
            {"AAA": ["a", "b"]},
            label_expr=hl.if_else(ht.a > 2, 2.0, hl.float64(ht.y)),
        )
        n_bad = sum(r["a"] > 2 for r in _training_rows())
        with pytest.raises(
            ValueError, match=f"^{n_bad} training rows have a label other than 0 or 1"
        ):
            screen_regional_mutation_rate_features(ht)


class TestTuneRegionalMutationRatePenalty:
    """Test the tune_regional_mutation_rate_penalty function."""

    @staticmethod
    def _expected_loss(
        rows: List[Dict], fold: str, penalty: float, features: List[str]
    ) -> float:
        """
        Return a fold's summed log loss under a model fit on the other rows.

        The fold is scored on the model's own features, without any it left out.
        """
        rows = [r for r in rows if all(r[f] is not None for f in ["y", *features])]
        fit_rows = [r for r in rows if r["fold"] != fold]
        model = _models(
            fit_regional_mutation_rate_models(
                _prepared(fit_rows, {rows[0]["context"]: features}), penalty
            )
        )[rows[0]["context"]]
        y, x = _arrays([r for r in rows if r["fold"] == fold], model.features)
        return _log_loss(y, _predict(model, x))

    @pytest.mark.parametrize("features", [["a", "b"], {"AAA": ["a", "b"]}])
    def test_held_out_log_loss(
        self, features: Union[List[str], Dict[str, List[str]]]
    ) -> None:
        """
        Test that each fold is scored, at each penalty, by a model of the other folds.

        Rows with a missing fold are used for fitting but not scored, and rows
        missing the label or a feature are neither. The features can be one list or
        a dict per context.
        """
        rows = _training_rows(seed=2)
        for r in rows[:200]:
            r["fold"] = None
        for r in rows[200:220]:
            r["a"] = None
        for r in rows[220:230]:
            r["y"] = None
        penalties = [0.3, 30.0]
        tuning = {
            (r.penalty, r.fold): r
            for r in tune_regional_mutation_rate_penalty(
                _prepared(rows, features, fold=True), penalties
            ).collect()
        }
        assert sorted(tuning) == [(p, f) for p in penalties for f in ["even", "odd"]]
        assert sum(r.n_test for r in tuning.values()) == 2 * (len(rows) - 230)
        assert all(r.converged for r in tuning.values())
        for (penalty, fold), r in tuning.items():
            assert r.log_loss == pytest.approx(
                self._expected_loss(rows, fold, penalty, ["a", "b"]), rel=1e-6
            )

    def test_contexts_and_expressions(self) -> None:
        """
        Test that each context is tuned on its own rows, with other expressions.

        A held-out fold with only one label is still scored, and the folds that
        train on its rows are scored on models that include them.
        """
        aaa = _training_rows(seed=2)
        acg = _training_rows(seed=3, context="ACG")
        only_background = [
            {**r, "fold": "only_background"} for r in acg if r["y"] == 0
        ][:100]
        ht = _training_ht(aaa + acg + only_background)
        ht = ht.rename({"y": "label", "context": "ctx", "fold": "split"})
        tuning = {
            (r.context, r.fold): r
            for r in tune_regional_mutation_rate_penalty(
                prepare_regional_mutation_rate_training_ht(
                    ht,
                    {"AAA": ["a", "b"], "ACG": ["a", "b"]},
                    label_expr=ht.label,
                    context_expr=ht.ctx,
                    fold_expr=ht.split,
                ),
                [0.3],
            ).collect()
        }
        assert sorted(tuning) == [
            ("AAA", "even"),
            ("AAA", "odd"),
            ("ACG", "even"),
            ("ACG", "odd"),
            ("ACG", "only_background"),
        ]
        assert tuning[("ACG", "only_background")].n_test == 100
        for (context, fold), r in tuning.items():
            context_rows = aaa if context == "AAA" else acg + only_background
            assert r.log_loss == pytest.approx(
                self._expected_loss(context_rows, fold, 0.3, ["a", "b"]), rel=1e-6
            )

    def test_fits_that_differ_across_folds(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test folds whose fits keep different features, or have no model.

        ACG's ``c`` varies only in odd rows, so the fit scored on odd rows, which is
        fit on even rows, leaves it out, and the one scored on even rows keeps it.
        CCG has no mutation in even rows, so the fit on them has no model and CCG's
        odd rows aren't scored, at any penalty. Penalties given as ints, including
        0, become floats.
        """
        rng = np.random.default_rng(11)
        rows = {
            "AAA": _training_rows(seed=3),
            "ACG": [
                {**r, "c": float(rng.normal()) if r["fold"] == "odd" else 0.0}
                for r in _training_rows(seed=4, context="ACG")
            ],
            "CCG": [
                {**r, "y": 0 if r["fold"] == "even" else r["y"]}
                for r in _training_rows(seed=5, context="CCG")
            ],
        }
        features = ["a", "b", "c"]
        with caplog.at_level(logging.WARNING):
            tuning = {
                (r.penalty, r.context, r.fold): r
                for r in tune_regional_mutation_rate_penalty(
                    _prepared(
                        [r for context_rows in rows.values() for r in context_rows],
                        features,
                        fold=True,
                    ),
                    [0, 1],
                ).collect()
            }
        assert sorted(tuning) == [
            (p, c, f)
            for p in [0.0, 1.0]
            for c, f in [
                ("AAA", "even"),
                ("AAA", "odd"),
                ("ACG", "even"),
                ("ACG", "odd"),
                ("CCG", "even"),
            ]
        ]
        for (penalty, context, fold), r in tuning.items():
            assert r.log_loss == pytest.approx(
                self._expected_loss(rows[context], fold, penalty, features), rel=1e-6
            )
        assert any(
            "no tuning model" in m and m.endswith(": CCG (odd).")
            for m in _warnings(caplog)
        )

    @pytest.mark.parametrize("fold", ["even", None])
    def test_one_fold(
        self, caplog: pytest.LogCaptureFixture, fold: Optional[str]
    ) -> None:
        """
        Test that nothing is scored when every row is in one fold, or in none.

        The warning says why, without blaming the training rows, of which there are
        none; gnomad-constraint's ``--test`` run, with features on chr20 only, hits
        this.
        """
        rows = [{**r, "fold": fold} for r in _training_rows()]
        with caplog.at_level(logging.WARNING):
            ht = tune_regional_mutation_rate_penalty(
                _prepared(rows, {"AAA": ["a", "b"]}, fold=True), [0.01, 1000.0]
            )
        expected = "there is only one fold (even)" if fold else "have no fold"
        assert any(expected in m for m in _warnings(caplog))
        assert not any("one label or no feature varies" in m for m in _warnings(caplog))
        assert ht.count() == 0
        assert list(ht.row) == [
            "penalty",
            "context",
            "fold",
            "n_test",
            "log_loss",
            "converged",
        ]

    def test_non_converged_fits_warn(self, caplog: pytest.LogCaptureFixture) -> None:
        """
        Test that tuning fits that don't converge are counted, and still scored.

        Their rows say they didn't converge.
        """
        with caplog.at_level(logging.WARNING):
            ht = tune_regional_mutation_rate_penalty(
                _prepared(_training_rows(seed=2), {"AAA": ["a", "b"]}, fold=True),
                [0.3],
                max_iter=1,
            )
        assert [r.converged for r in ht.collect()] == [False, False]
        assert any(
            m.startswith("2 of 2 tuning models") and "penalties [0.3]" in m
            for m in _warnings(caplog)
        )

    def test_repeated_penalty_is_tried_once(self) -> None:
        """
        Test that a penalty listed twice gets one row per context and fold.

        Two rows would double its summed loss when the penalty is chosen.
        """
        ht = tune_regional_mutation_rate_penalty(
            _prepared(_training_rows(seed=2), {"AAA": ["a", "b"]}, fold=True),
            [0.3, 0.3],
        )
        assert ht.aggregate(hl.agg.counter(ht.penalty)) == {0.3: 2}

    def test_penalty_grid_types(self) -> None:
        """
        Test that the penalties can be a numpy array or a generator, as well as a list.

        A numpy array has no truth value, ``np.array([0.0])`` is one penalty, not
        none, and a generator mustn't be used up by the checks before the fits.
        """
        ht = _prepared(_training_rows(seed=2), {"AAA": ["a", "b"]}, fold=True)
        grid = np.logspace(0, 2, 3)

        def tried(penalties) -> List[float]:
            tuning = tune_regional_mutation_rate_penalty(ht, penalties)
            return sorted(set(tuning.penalty.collect()))

        assert tried(grid) == tried(p for p in grid) == [1.0, 10.0, 100.0]
        assert tried(np.array([0.0])) == [0.0]

    def test_tol(self) -> None:
        """
        Test that ``tol`` reaches the tuning fits.

        With a gradient tolerance of 10, the Newton solver stops after its first
        step, so the held-out loss differs from the full fit's.
        """
        ht = _prepared(_training_rows(seed=2), {"AAA": ["a", "b"]}, fold=True)
        loss = {
            tol: {
                r.fold: r.log_loss
                for r in tune_regional_mutation_rate_penalty(
                    ht, [30.0], tol=tol
                ).collect()
            }
            for tol in [1e-8, 10.0]
        }
        for fold in ["even", "odd"]:
            assert loss[10.0][fold] != pytest.approx(loss[1e-8][fold], rel=1e-3)

    def test_context_with_no_held_out_rows(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test that a context and fold with no held-out rows is logged and left out.

        ACG has rows in the odd fold only: its even fold has a model, fit on its odd
        rows, but nothing to score it on, and its odd fold has no training rows.
        """
        rows = _training_rows(seed=2) + [
            r for r in _training_rows(seed=3, context="ACG") if r["fold"] == "odd"
        ]
        with caplog.at_level(logging.WARNING):
            ht = tune_regional_mutation_rate_penalty(
                _prepared(rows, ["a", "b"], fold=True), [30.0]
            )
        assert sorted((r.context, r.fold) for r in ht.collect()) == [
            ("AAA", "even"),
            ("AAA", "odd"),
        ]
        assert any(
            "no rows in these folds" in m and m.endswith(": ACG (even).")
            for m in _warnings(caplog)
        )
        assert any(
            "no tuning model" in m and m.endswith(": ACG (odd).")
            for m in _warnings(caplog)
        )

    def test_too_strong_penalty_loses(self) -> None:
        """Test that a penalty that flattens a real effect has a higher held-out loss."""
        ht = tune_regional_mutation_rate_penalty(
            _prepared(_training_rows(seed=2), {"AAA": ["a", "b"]}, fold=True),
            [0.01, 1e6],
        )
        loss = {(r.penalty, r.fold): r.log_loss for r in ht.collect()}
        for fold in ["even", "odd"]:
            assert loss[(0.01, fold)] < loss[(1e6, fold)]

    def test_choose_skips_separated_unpenalized_fits(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test that a penalty whose tuning fits didn't converge isn't chosen.

        On these rows the unpenalized fits have no minimum, since ``c`` separates the
        labels in part, but they have the lower held-out loss. The separation check
        marks those fits not converged, and only those, so 300 is chosen.
        """
        ht = tune_regional_mutation_rate_penalty(
            _prepared(_separated_rows(), {"AAA": ["a", "b", "c"]}, fold=True),
            [0.0, 300.0],
        )
        converged = {(r.penalty, r.fold): r.converged for r in ht.collect()}
        with caplog.at_level(logging.WARNING):
            chosen = choose_regional_mutation_rate_penalty(ht, 1.0)
        assert converged == {
            (0.0, "even"): False,
            (0.0, "odd"): False,
            (300.0, "even"): True,
            (300.0, "odd"): True,
        }
        assert chosen == 300.0
        assert any("they aren't chosen" in m for m in _warnings(caplog))

    def test_separation_is_checked_once_and_logged(
        self, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test that each context and fold is checked for separation once, and logged.

        Separation depends only on the training rows, so it is checked at the
        smallest penalty only. On these rows ``c`` separates the labels in part: the
        fits at a tiny penalty converge, and would be chosen, so the contexts and folds
        are logged with the separating features.
        """
        calls = []
        separates = _separates

        def counting_separates(*args, **kwargs):
            calls.append(1)
            return separates(*args, **kwargs)

        monkeypatch.setattr(rrm, "_separates", counting_separates)
        with caplog.at_level(logging.WARNING):
            ht = tune_regional_mutation_rate_penalty(
                _prepared(_separated_rows(), {"AAA": ["a", "b", "c"]}, fold=True),
                [1e-8, 300.0],
            )
        assert len(calls) == 2
        assert all(r.converged for r in ht.collect())
        messages = [
            m
            for m in _warnings(caplog)
            if "contexts and folds the features separate" in m
        ]
        assert len(messages) == 1
        assert "AAA (even: " in messages[0] and "AAA (odd: " in messages[0]
        assert "c" in messages[0].split("AAA (even: ")[1].split(")")[0].split(", ")

    def test_unchecked_separation_is_logged(
        self, monkeypatch: pytest.MonkeyPatch, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test that an unpenalized tuning fit whose separation check fails is logged.

        It still counts as converged, as in the fit, and is scored.
        """
        monkeypatch.setattr(
            scipy.optimize,
            "linprog",
            lambda *args, **kwargs: scipy.optimize.OptimizeResult(status=1),
        )
        with caplog.at_level(logging.WARNING):
            ht = tune_regional_mutation_rate_penalty(
                _prepared(_training_rows(seed=2), {"AAA": ["a", "b"]}, fold=True),
                [0.0, 30.0],
            )
        assert all(r.converged for r in ht.collect())
        assert any(
            "couldn't be checked for these contexts and folds" in m
            and m.endswith(": AAA (even), AAA (odd).")
            for m in _warnings(caplog)
        )


class TestChooseRegionalMutationRatePenalty:
    """Test the choose_regional_mutation_rate_penalty function."""

    ROWS = [
        (0.1, "AAA", "odd", 1.0),
        (0.1, "AAA", "even", 4.0),
        (0.1, "ACG", "odd", 3.0),
        (0.3, "AAA", "odd", 2.0),
        (0.3, "AAA", "even", 2.0),
        (0.3, "ACG", "odd", 3.5),
        (1.0, "AAA", "odd", 2.5),
        (1.0, "AAA", "even", 1.0),
        (1.0, "ACG", "odd", 4.5),
    ]
    """
    Summed losses of 8.0, 7.5, and 8.0 for penalties 0.1, 0.3, and 1.0.

    The lowest loss in any one context or fold is at another penalty.
    """

    @classmethod
    def _tuning_ht(
        cls,
        penalties: Optional[List[float]] = None,
        rows: Optional[List[tuple]] = None,
    ) -> hl.Table:
        """
        Return a tuning Table with the rows (default ``ROWS``) of the penalties.

        A row's optional fifth value is whether its fit converged, True by default.
        """
        return hl.Table.parallelize(
            [
                {
                    "penalty": row[0],
                    "context": row[1],
                    "fold": row[2],
                    "n_test": 10,
                    "log_loss": row[3],
                    "converged": row[4] if len(row) > 4 else True,
                }
                for row in (cls.ROWS if rows is None else rows)
                if penalties is None or row[0] in penalties
            ],
            hl.tstruct(
                penalty=hl.tfloat64,
                context=hl.tstr,
                fold=hl.tstr,
                n_test=hl.tint32,
                log_loss=hl.tfloat64,
                converged=hl.tbool,
            ),
            key=["penalty", "context", "fold"],
        )

    def test_lowest_summed_loss(self, caplog: pytest.LogCaptureFixture) -> None:
        """Test that the penalty with the lowest loss, over contexts and folds, wins."""
        with caplog.at_level(logging.WARNING):
            assert choose_regional_mutation_rate_penalty(self._tuning_ht(), 1.0) == 0.3
        assert not _warnings(caplog)

    @pytest.mark.parametrize("penalties", [[0.1, 0.3], [0.3, 1.0]])
    def test_end_of_grid_warns(
        self, caplog: pytest.LogCaptureFixture, penalties: List[float]
    ) -> None:
        """Test that a chosen penalty at either end of those tried logs a warning."""
        with caplog.at_level(logging.WARNING):
            assert (
                choose_regional_mutation_rate_penalty(self._tuning_ht(penalties), 1.0)
                == 0.3
            )
        assert any("at the end of those compared" in m for m in _warnings(caplog))

    def test_lower_end_of_0_does_not_warn(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        """Test that a chosen penalty of 0 doesn't warn: nothing lies below it."""
        rows = [(0.0, "AAA", "odd", 1.0), (1.0, "AAA", "odd", 2.0)]
        with caplog.at_level(logging.WARNING):
            assert (
                choose_regional_mutation_rate_penalty(self._tuning_ht(rows=rows), 1.0)
                == 0.0
            )
        assert not _warnings(caplog)

    @pytest.mark.parametrize("case", ["missing_row", "n_test"])
    def test_penalties_scored_on_different_rows_raise(self, case: str) -> None:
        """
        Test that penalties scored on different contexts, folds, or rows raise.

        A penalty missing a row, e.g. after a caller dropped fits that didn't
        converge, had a smaller summed loss and could win.
        """
        if case == "missing_row":
            ht = self._tuning_ht(rows=[r for r in self.ROWS if r[:2] != (0.3, "ACG")])
        else:
            ht = self._tuning_ht()
            ht = ht.annotate(
                n_test=hl.if_else(
                    (ht.penalty == 0.3) & (ht.context == "ACG"),
                    hl.int32(11),
                    ht.n_test,
                )
            )
        with pytest.raises(ValueError, match="weren't all scored on the same"):
            choose_regional_mutation_rate_penalty(ht, 1.0)

    @pytest.mark.parametrize("same_n_test", [True, False])
    def test_repeated_rows_raise(self, same_n_test: bool) -> None:
        """
        Test that a penalty with two rows for a context and fold raises.

        The check compared sets of (context, fold, n_test), so a repeated row, e.g.
        from joining two tuning runs that share a penalty, passed while doubling that
        penalty's summed loss. A repeat with another number of held-out rows is
        caught too.
        """
        ht = self._tuning_ht()
        extra = ht.filter((ht.penalty == 0.3) & (ht.context == "ACG"))
        if not same_n_test:
            extra = extra.annotate(n_test=hl.int32(11))
        with pytest.raises(ValueError, match=r"more than one row.*\[0.3\]"):
            choose_regional_mutation_rate_penalty(ht.union(extra), 1.0)

    def test_missing_loss_raises(self) -> None:
        """Test that a missing log loss raises; hl.agg.sum skipped it, adding 0."""
        ht = self._tuning_ht()
        ht = ht.annotate(
            log_loss=hl.or_missing(
                ~((ht.penalty == 1.0) & (ht.context == "ACG")), ht.log_loss
            )
        )
        with pytest.raises(ValueError, match=r"missing log loss: \[1.0\]"):
            choose_regional_mutation_rate_penalty(ht, 1.0)

    def test_non_finite_loss_raises(self) -> None:
        """Test that a NaN summed loss raises; it used to win as the first penalty."""
        rows = [(p, c, f, float("nan") if p == 0.1 else l) for p, c, f, l in self.ROWS]
        with pytest.raises(ValueError, match="isn't finite at \\[0.1\\]"):
            choose_regional_mutation_rate_penalty(self._tuning_ht(rows=rows), 1.0)

    def test_tie_goes_to_the_smaller_penalty(self) -> None:
        """Test that of penalties with the same summed loss, the smaller is chosen."""
        assert (
            choose_regional_mutation_rate_penalty(self._tuning_ht([0.1, 1.0]), 0.3)
            == 0.1
        )

    def test_one_penalty(self, caplog: pytest.LogCaptureFixture) -> None:
        """Test that a single penalty tried is returned without a warning."""
        with caplog.at_level(logging.WARNING):
            assert (
                choose_regional_mutation_rate_penalty(self._tuning_ht([0.3]), 1.0)
                == 0.3
            )
        assert not _warnings(caplog)

    def test_penalty_with_a_non_converged_fit_is_not_chosen(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        """
        Test that a penalty with a tuning fit that didn't converge isn't chosen.

        0.3 has the lowest summed loss, but one of its fits didn't converge, so the
        smaller of the tied 0.1 and 1.0 is chosen.
        """
        rows = [(*r, not (r[0] == 0.3 and r[1] == "ACG")) for r in self.ROWS]
        with caplog.at_level(logging.WARNING):
            assert (
                choose_regional_mutation_rate_penalty(self._tuning_ht(rows=rows), 1.0)
                == 0.1
            )
        assert any(
            "{0.3: 1}" in m and "they aren't chosen" in m for m in _warnings(caplog)
        )

    def test_every_penalty_with_a_non_converged_fit(
        self, caplog: pytest.LogCaptureFixture
    ) -> None:
        """Test that when every penalty has a fit that didn't converge, all compete."""
        rows = [(*r, r[1] != "ACG") for r in self.ROWS]
        with caplog.at_level(logging.WARNING):
            assert (
                choose_regional_mutation_rate_penalty(self._tuning_ht(rows=rows), 1.0)
                == 0.3
            )
        assert any(
            "every penalty has one, so they are all compared" in m
            for m in _warnings(caplog)
        )

    def test_skipped_penalty_with_a_non_finite_loss(self) -> None:
        """
        Test that a skipped penalty's non-finite loss doesn't raise.

        A fit that didn't converge can predict a held-out row's label with
        probability 0, so its loss is infinite.
        """
        rows = [
            (p, c, f, float("inf") if p == 0.1 else l, p != 0.1)
            for p, c, f, l in self.ROWS
        ]
        assert (
            choose_regional_mutation_rate_penalty(self._tuning_ht(rows=rows), 1.0)
            == 0.3
        )

    def test_empty(self, caplog: pytest.LogCaptureFixture) -> None:
        """
        Test that the default penalty is returned, with a warning, when empty.

        It is returned as a float, also when given as an int, like a chosen penalty.
        """
        with caplog.at_level(logging.WARNING):
            chosen = choose_regional_mutation_rate_penalty(self._tuning_ht([]), 300)
        assert chosen == 300.0 and isinstance(chosen, float)
        assert any("No held-out rows" in m for m in _warnings(caplog))

    @pytest.mark.parametrize("default", [-1.0, float("nan"), None])
    def test_bad_default_raises(self, default: Optional[float]) -> None:
        """Test that a default penalty that can't be used raises, even if unused."""
        for penalties in [[], None]:
            with pytest.raises(ValueError, match="finite and at least 0"):
                choose_regional_mutation_rate_penalty(
                    self._tuning_ht(penalties), default
                )

    def test_end_of_compared_warns(self, caplog: pytest.LogCaptureFixture) -> None:
        """
        Test that the end-of-grid warning is about the penalties compared.

        1.0 has a fit that didn't converge, so 0.3 is at the end of those compared,
        though not of those tried; a skipped penalty can't be chosen, so the best
        one may lie between them.
        """
        rows = [r if r[0] != 1.0 else (*r, False) for r in self.ROWS]
        with caplog.at_level(logging.WARNING):
            assert (
                choose_regional_mutation_rate_penalty(self._tuning_ht(rows=rows), 1.0)
                == 0.3
            )
        assert any(
            "0.3 is at the end of those compared ([0.1, 0.3])" in m
            for m in _warnings(caplog)
        )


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
        would leave the rate missing. A window missing every model's features has no
        rates, whatever the fill.
        """
        features_ht = _features_ht([(1, 1001, 1.0, None), (1001, 2001, None, None)])
        all_rates = _rates(features_ht, _models_ht(), ["ACG", "AAA", "CCC"], fill)
        rates = all_rates[1]
        assert all_rates[1001] is None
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
