"""
Unknown variances: estimate them by REML from the trial itself, then predict GCA.

Every optimal-design number in MetaMate (Phi, PEV) assumes the variance
parameters are KNOWN. In a real trial they are estimated from the same small
data set. This module measures what that costs:

    simulate data from a true scenario
      -> fit the mixed model by REML (variances unknown)
      -> BLUP of average GCA with the ESTIMATED variances
      -> compare with the truth: RMSE of contrasts, interval coverage,
         how often REML hits a boundary (e.g. SCA variance = 0)

Two analysis models are available:
  "full"        : sigma2_g, rho_E, sigma2_s and one residual variance per farm
                  (the same structure that generated the data)
  "homogeneous" : sigma2_g, rho_E, sigma2_s and ONE residual variance for all farms
                  (a common simplification, misspecified when farms differ)

Requires SciPy (``pip install scipy``).
"""
from __future__ import annotations

import numpy as np

from . import core as mm


# ---------------------------------------------------------------- model matrices


def _matrices(design, p, F):
    U = len(design)
    rows = np.arange(U)
    Z = np.zeros((U, p * F))
    Z[rows, design[:, 0] * F + design[:, 2]] += 1
    Z[rows, design[:, 1] * F + design[:, 2]] += 1
    dc, idx = np.unique(design[:, :2], axis=0, return_inverse=True)
    Zs = np.zeros((U, len(dc)))
    Zs[rows, idx.ravel()] = 1
    X = mm.env_matrix(design, F)
    return X, Z, Zs


def _V(theta: mm.Scenario, design, Z, Zs, p, F, reps=1):
    G = np.kron(np.eye(p), mm.sigma_E(F, theta.rho_E, theta.sigma2_g))
    r = np.asarray(theta.sigma2_e, float)[design[:, 2]] / reps
    return Z @ G @ Z.T + theta.sigma2_s * Zs @ Zs.T + np.diag(r), G


def blup_gbar(design, p, F, theta: mm.Scenario, y, reps=1):
    """BLUP of the average GCA (length p) given variance parameters theta."""
    X, Z, Zs = _matrices(design, p, F)
    V, G = _V(theta, design, Z, Zs, p, F, reps)
    Vi = np.linalg.inv(V)
    XtVi = X.T @ Vi
    P = Vi - XtVi.T @ np.linalg.pinv(XtVi @ X) @ XtVi
    g = G @ Z.T @ P @ y
    return np.kron(np.eye(p), np.ones((1, F)) / F) @ g


# ---------------------------------------------------------------- REML


def _unpack(x, F, model):
    s2g, rho, s2s = np.exp(x[0]), 0.99 / (1 + np.exp(-x[1])), np.exp(x[2])
    e = np.exp(x[3:]) if model == "full" else np.repeat(np.exp(x[3]), F)
    return mm.Scenario(tuple(e), float(rho), float(s2g), float(s2s))


def reml_loglik(theta, design, p, F, y, reps=1):
    """Restricted log-likelihood (up to a constant)."""
    X, Z, Zs = _matrices(design, p, F)
    V, _ = _V(theta, design, Z, Zs, p, F, reps)
    sign, logdetV = np.linalg.slogdet(V)
    if sign <= 0:
        return -np.inf
    Vi = np.linalg.inv(V)
    XtViX = X.T @ Vi @ X
    sign2, logdetX = np.linalg.slogdet(XtViX)
    XtVi = X.T @ Vi
    P = Vi - XtVi.T @ np.linalg.solve(XtViX, XtVi)
    return -0.5 * (logdetV + logdetX + y @ P @ y)


def fit_reml(design, p, F, y, model="full", reps=1, starts=((0.3,), (0.8,))):
    """Fit variance parameters by REML. Returns (Scenario, info dict).

    Optimised on log / logit scales with L-BFGS-B from a few starting values of rho.
    ``info['boundary']`` lists parameters that ended up at a boundary, which is the
    usual symptom of too little data to estimate them.
    """
    from scipy.optimize import minimize

    vy = float(np.var(y)) or 1.0
    n_e = F if model == "full" else 1
    lo = [np.log(1e-4 * vy), -8.0, np.log(1e-5 * vy)] + [np.log(1e-4 * vy)] * n_e
    hi = [np.log(50 * vy), 8.0, np.log(50 * vy)] + [np.log(50 * vy)] * n_e
    best = None
    for (r0,) in starts:
        x0 = [np.log(vy / 4), np.log(r0 / (0.99 - r0)), np.log(vy / 10)] + [np.log(vy / 2)] * n_e
        f = lambda x: -reml_loglik(_unpack(x, F, model), design, p, F, y, reps)  # noqa: E731
        res = minimize(f, x0, method="L-BFGS-B", bounds=list(zip(lo, hi)))
        if best is None or res.fun < best.fun:
            best = res
    th = _unpack(best.x, F, model)
    boundary = []
    if th.sigma2_s < 1e-3 * vy:
        boundary.append("sigma2_s=0")
    if th.rho_E > 0.98:
        boundary.append("rho=1")
    if th.rho_E < 0.01:
        boundary.append("rho=0")
    if min(th.sigma2_e) < 1e-3 * vy:
        boundary.append("sigma2_e=0")
    if th.sigma2_g < 1e-3 * vy:
        boundary.append("sigma2_g=0")
    return th, dict(converged=bool(best.success), loglik=-best.fun, boundary=boundary)


# ---------------------------------------------------------------- simulation study


def simulate_unknown_variance(design, p, F, truth: mm.Scenario, model="full",
                              n_sim=300, seed=11, reps=1):
    """Simulate trials from ``truth`` and analyse each with REML-estimated variances.

    Returns a dict with:
      rmse_known      RMSE of GCA contrasts with the true variances (the Phi world)
      rmse_reml       RMSE of GCA contrasts with REML-estimated variances
      inflation_%     how much worse REML is than the design criterion promised
      coverage_known  share of 95% contrast intervals that contain the truth (true variances)
      coverage_reml   same, using the plug-in PEV from the estimated variances
      boundary_%      share of fits where at least one variance hit a boundary
      est             array of estimated (sigma2_g, rho_E, sigma2_s, mean sigma2_e)
    """
    rng = np.random.default_rng(seed)
    X, Z, Zs = _matrices(design, p, F)
    V, G = _V(truth, design, Z, Zs, p, F, reps)
    Lg = np.linalg.cholesky(G + 1e-12 * np.eye(len(G)))
    A = np.kron(np.eye(p), np.ones((1, F)) / F)
    Lc = mm.pairwise_contrasts(p)
    r = np.asarray(truth.sigma2_e)[design[:, 2]] / reps
    pev_true = Lc @ mm.pev_gcabar(design, p, F, truth, reps) @ Lc.T
    se_true = np.sqrt(np.diag(pev_true))
    ek, er, ck, cr, nb, est = [], [], [], [], 0, []
    for _ in range(n_sim):
        g = Lg @ rng.standard_normal(p * F)
        s = np.sqrt(truth.sigma2_s) * rng.standard_normal(Zs.shape[1])
        y = X @ rng.normal(10, 1, F) + Z @ g + Zs @ s + rng.standard_normal(len(design)) * np.sqrt(r)
        true_c = Lc @ (A @ g)
        hk = Lc @ blup_gbar(design, p, F, truth, y, reps)
        th, info = fit_reml(design, p, F, y, model, reps)
        hr = Lc @ blup_gbar(design, p, F, th, y, reps)
        se_r = np.sqrt(np.maximum(np.diag(Lc @ mm.pev_gcabar(design, p, F, th, reps) @ Lc.T), 0))
        ek.append(hk - true_c)
        er.append(hr - true_c)
        ck.append(np.abs(hk - true_c) <= 1.96 * se_true)
        cr.append(np.abs(hr - true_c) <= 1.96 * se_r)
        nb += bool(info["boundary"])
        est.append((th.sigma2_g, th.rho_E, th.sigma2_s, float(np.mean(th.sigma2_e))))
    rk, rr = float(np.sqrt(np.mean(np.square(ek)))), float(np.sqrt(np.mean(np.square(er))))
    return {
        "rmse_known": rk,
        "rmse_reml": rr,
        "inflation_%": 100 * (rr - rk) / rk,
        "coverage_known": float(np.mean(ck)),
        "coverage_reml": float(np.mean(cr)),
        "boundary_%": 100 * nb / n_sim,
        "est": np.array(est),
    }
