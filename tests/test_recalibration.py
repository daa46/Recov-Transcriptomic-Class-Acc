import inspect

import numpy as np
import pytest
from scipy.special import expit
from scipy.stats import norm

from recalibration import TiedFit, fit_bg14, fit_mix


def balanced_accuracy(y, z, threshold):
    predicted = z >= threshold
    return 0.5 * (predicted[y == 1].mean() + (~predicted[y == 0]).mean())


def test_mix_recovers_shifted_threshold():
    rng = np.random.default_rng(0)
    z = np.concatenate([rng.normal(-12, 1.0, 30), rng.normal(-6, 1.0, 30)])  # both classes below 0
    y = np.repeat([0, 1], 30)
    fit = fit_mix(z)
    assert fit.status == "ok" and -10 < fit.threshold < -8
    assert balanced_accuracy(y, z, fit.threshold) > 0.95
    assert balanced_accuracy(y, z, 0.0) == 0.5


def test_mix_keeps_original_threshold_on_one_group():
    z = np.random.default_rng(1).normal(0, 1, 40)
    fit = fit_mix(z)
    assert fit.status == "fallback_frozen" and fit.threshold == 0.0
    np.testing.assert_allclose(fit.probability(z), expit(z))


def test_mix_handles_unequal_class_sizes():
    rng = np.random.default_rng(2)
    z = np.concatenate([rng.normal(-8, 1, 45), rng.normal(-2, 1, 15)])  # 25% cases
    y = np.repeat([0, 1], [45, 15])
    assert balanced_accuracy(y, z, fit_mix(z).threshold) > 0.95


def test_bg14_maximises_the_published_likelihood():
    rng = np.random.default_rng(983)
    z = np.r_[rng.normal(-2, .5, 150), rng.normal(2, .5, 50)]
    fit = fit_bg14(z, 17)
    assert fit.status == "ok" and fit.converged and abs(fit.weight1 - .25) < .02
    direct = np.log((1 - fit.weight1) * norm.pdf(z, fit.mean0, np.sqrt(fit.variance))
                    + fit.weight1 * norm.pdf(z, fit.mean1, np.sqrt(fit.variance))).sum()
    assert abs(direct - fit.log_likelihood) < 1e-8


def test_bg14_is_affine_equivariant_and_takes_no_labels():
    z = np.r_[np.linspace(-4, -2, 9), np.linspace(1, 3, 7)]
    a, b = fit_bg14(z, 12), fit_bg14(3 * z + 10, 12)
    assert a.status == b.status == "ok"
    assert b.threshold == pytest.approx(3 * a.threshold + 10)
    assert b.variance == pytest.approx(9 * a.variance)
    np.testing.assert_allclose(a.probability(z), b.probability(3 * z + 10), atol=1e-10)
    assert list(inspect.signature(fit_bg14).parameters) == ["z", "seed"]


def test_bg14_threshold_is_the_midpoint():
    fit = TiedFit(-2., 4., 2., .7, "ok", True)
    z = np.linspace(-6, 8, 50)
    assert fit.threshold == pytest.approx(1.)
    np.testing.assert_allclose(fit.probability(z), expit(3 * (z - 1)))


@pytest.mark.parametrize("z", [np.ones(8), np.array([0.]), np.array([0., np.nan])])
def test_bg14_keeps_original_threshold_when_not_estimable(z):
    fit = fit_bg14(z, 1)
    assert fit.status == "nonestimable" and fit.threshold == 0
    np.testing.assert_array_equal(fit.probability(np.array([-2., 2.])), expit([-2., 2.]))
