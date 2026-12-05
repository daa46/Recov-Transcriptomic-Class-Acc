"""MIX: an unequal-variance two-component Gaussian mixture fitted to one cohort's scores (logits).

The new threshold is where the two fitted components cross, or their midpoint if they do not cross between
the two means. If the smaller component holds less than max(3/n, 0.05) of the scores, or the components are
separated by less than one pooled standard deviation, MIX keeps the original threshold of zero.
"""
from dataclasses import dataclass

import numpy as np
from scipy.special import expit
from sklearn.mixture import GaussianMixture

SEED = 2026


def _root_between(a: float, b: float, c: float, low: float, high: float) -> float | None:
    if abs(a) < 1e-12:
        if abs(b) < 1e-12:
            return None
        roots = [-c / b]
    else:
        disc = b * b - 4 * a * c
        if disc < 0:
            return None
        roots = [(-b - np.sqrt(disc)) / (2 * a), (-b + np.sqrt(disc)) / (2 * a)]
    inside = [r for r in roots if low <= r <= high]
    return float(inside[0]) if inside else None


def gaussian_crossing(m0: float, v0: float, m1: float, v1: float, log_ratio_weight: float) -> float | None:
    """Point between the two means where the weighted Gaussian densities are equal, if there is one."""
    a = 0.5 / v0 - 0.5 / v1
    b = m1 / v1 - m0 / v0
    c = 0.5 * m0 * m0 / v0 - 0.5 * m1 * m1 / v1 + 0.5 * np.log(v0 / v1) + log_ratio_weight
    return _root_between(a, b, c, min(m0, m1), max(m0, m1))


@dataclass(frozen=True)
class MixtureFit:
    threshold: float
    status: str  # ok | midpoint_no_root | fallback_frozen
    mean_control: float
    mean_case: float
    var_control: float
    var_case: float
    weight_case: float
    separation: float

    def probability(self, z: np.ndarray) -> np.ndarray:
        """Equal-prior component probability N1/(N0+N1); sigmoid(z) when MIX kept the original threshold."""
        z = np.asarray(z, dtype=float)
        if self.status == "fallback_frozen":
            return expit(z)
        log1 = -0.5 * np.log(self.var_case) - 0.5 * (z - self.mean_case) ** 2 / self.var_case
        log0 = -0.5 * np.log(self.var_control) - 0.5 * (z - self.mean_control) ** 2 / self.var_control
        return expit(log1 - log0)


def fit_mix(z: np.ndarray, random_state: int = SEED) -> MixtureFit:
    """Fit MIX to the scores z of one cohort."""
    z = np.asarray(z, dtype=float)
    n = len(z)
    mixture = GaussianMixture(2, covariance_type="full", n_init=10, random_state=random_state, reg_covar=1e-6).fit(z[:, None])
    means = mixture.means_.ravel()
    variances = np.ravel(mixture.covariances_)
    weights = mixture.weights_
    hi, lo = int(np.argmax(means)), int(np.argmin(means))
    separation = float(abs(means[hi] - means[lo]) / np.sqrt(variances.mean()))
    common = dict(mean_control=float(means[lo]), mean_case=float(means[hi]), var_control=float(variances[lo]),
                  var_case=float(variances[hi]), weight_case=float(weights[hi]), separation=separation)
    if weights.min() < max(3.0 / n, 0.05) or separation < 1.0:
        return MixtureFit(threshold=0.0, status="fallback_frozen", **common)
    root = gaussian_crossing(means[lo], variances[lo], means[hi], variances[hi], 0.0)
    if root is None:
        return MixtureFit(threshold=float(0.5 * (means[hi] + means[lo])), status="midpoint_no_root", **common)
    return MixtureFit(threshold=root, status="ok", **common)
