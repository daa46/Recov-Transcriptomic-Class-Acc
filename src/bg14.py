"""BG14: the equal-variance two-component Gaussian mixture of Brummer and Garcia-Romero (2014), equations 1-4,
fitted by maximum likelihood to one cohort's scores (logits). The threshold is the midpoint of the two means;
if the fit cannot be estimated, the original threshold of zero is kept. Implementation settings are ours.
"""
from dataclasses import dataclass
import time
import warnings

import numpy as np
from scipy.special import expit, logsumexp
from sklearn.exceptions import ConvergenceWarning
from sklearn.mixture import GaussianMixture


@dataclass(frozen=True)
class TiedFit:
    mean0: float = np.nan
    mean1: float = np.nan
    variance: float = np.nan
    weight1: float = np.nan
    status: str = "nonestimable"
    converged: bool = False
    iterations: int = 0
    log_likelihood: float = np.nan
    warning_text: str = ""
    fit_seconds: float = np.nan

    @property
    def threshold(self):
        return (self.mean0 + self.mean1) / 2 if self.status == "ok" else 0.

    @property
    def separation(self):
        return (self.mean1-self.mean0) / np.sqrt(self.variance)

    def probability(self, z):
        z = np.asarray(z, dtype=float)
        if self.status != "ok":
            return expit(z)
        return expit((self.mean1-self.mean0)*(z-(self.mean0+self.mean1)/2)/self.variance)


def observed_log_likelihood(z, mean0, mean1, variance, weight1):
    """Observed mixture likelihood, NOT a classification/pseudo-label objective."""
    z = np.asarray(z, dtype=float)
    logs = np.stack([np.log1p(-weight1)-.5*np.log(2*np.pi*variance)-.5*(z-mean0)**2/variance,
                     np.log(weight1)-.5*np.log(2*np.pi*variance)-.5*(z-mean1)**2/variance])
    return float(logsumexp(logs, axis=0).sum())


def fit_bg14(z, seed):
    """Only unlabelled reference scores enter this estimator."""
    z = np.asarray(z, dtype=float)
    started = time.perf_counter()
    if z.ndim != 1 or len(z) < 2 or not np.isfinite(z).all() or np.std(z) == 0:
        return TiedFit(warning_text="invalid_or_constant_reference", fit_seconds=time.perf_counter()-started)
    centre, scale = float(z.mean()), float(z.std())
    try:
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", ConvergenceWarning)
            model = GaussianMixture(2, covariance_type="tied", reg_covar=0.,
                n_init=10, tol=1e-8, max_iter=1000, random_state=seed).fit(((z-centre)/scale)[:, None])
        means = np.sort(model.means_.ravel())*scale+centre
        hi = int(np.argmax(model.means_.ravel()))
        variance = float(model.covariances_.ravel()[0])*scale**2
        weight = float(model.weights_[hi])
        valid = model.converged_ and variance > 0 and 0 < weight < 1 and np.isfinite(means).all()
        return TiedFit(*means, variance, weight, "ok" if valid else "nonestimable",
            bool(model.converged_), int(model.n_iter_),
            observed_log_likelihood(z, *means, variance, weight),
            "; ".join(str(w.message) for w in caught), time.perf_counter()-started)
    except (ValueError, FloatingPointError, np.linalg.LinAlgError) as exc:
        return TiedFit(warning_text=type(exc).__name__+": "+str(exc), fit_seconds=time.perf_counter()-started)
