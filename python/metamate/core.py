"""
MetaMate core: estimand-first, robust information-optimal sparse mating designs.

Everything in this module is plain NumPy so the maths is easy to read.

Vocabulary
----------
parent      : an individual line, indexed 0..p-1
cross       : an unordered pair (i, j), i < j
environment : a farm / site / season, indexed 0..F-1
unit (plot) : one cross evaluated in one environment, with ``reps`` progeny
design      : an integer array of shape (U, 3) with rows (i, j, f)

Model (observation = mean of ``reps`` progeny of cross i x j in env f)
------------------------------------------------------------------------
    y_ijf = mu_f + g_if + g_jf + s_ij + e_ijf

    g   ~ N(0, K_P (x) Sigma_E)        GCA per parent and environment
    s   ~ N(0, sigma2_s I)             SCA (optional, sigma2_s may be 0)
    e   ~ N(0, sigma2_e[f] / reps)     heterogeneous residual

Estimand: average GCA  gbar_i = mean_f g_if,  and its pairwise contrasts
gbar_i - gbar_j.  The design criterion is the average prediction-error
variance (PEV) of those contrasts, an A-type criterion on the estimand.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace
from itertools import combinations, product
from typing import Callable, Iterable, Sequence

import numpy as np

# --------------------------------------------------------------------------
# 1. Basic structures
# --------------------------------------------------------------------------


def candidate_crosses(p: int) -> np.ndarray:
    """All p(p-1)/2 unordered crosses (i, j) with i < j."""
    return np.array(list(combinations(range(p), 2)), dtype=int)


def make_design(crosses: Iterable[Sequence[int]], envs: Iterable[int]) -> np.ndarray:
    """Build a design array (0-based) from a list of crosses and their environments."""
    crosses, envs = list(crosses), list(envs)
    if len(crosses) != len(envs):
        raise ValueError("need one environment per cross")
    rows = [(min(a, b), max(a, b), f) for (a, b), f in zip(crosses, envs)]
    d = np.array(rows, dtype=int).reshape(-1, 3)
    validate_design(d)
    return d


def validate_design(d: np.ndarray, p: int | None = None, F: int | None = None) -> None:
    """Raise a clear error for selfs, negative or out-of-range indices."""
    d = np.asarray(d)
    if d.ndim != 2 or d.shape[1] != 3:
        raise ValueError("a design has 3 columns: parent_i, parent_j, environment")
    if (d < 0).any():
        raise ValueError("indices are 0-based in Python and must be >= 0 "
                         "(use read_plan() for 1-based files)")
    if (d[:, 0] == d[:, 1]).any():
        raise ValueError("selfs (i x i) are not supported by the GCA model yet")
    if p is not None and d[:, :2].max() >= p:
        raise ValueError(f"parent index {d[:, :2].max()} >= p={p}")
    if F is not None and d[:, 2].max() >= F:
        raise ValueError(f"environment index {d[:, 2].max()} >= F={F}")


def read_plan(source) -> np.ndarray:
    """Read a 1-based plan (CSV path or text with columns parent_i,parent_j,environment).

    This is the format the interactive explorer exports and the R package writes.
    """
    import io
    import os

    text = open(source).read() if (isinstance(source, (str, os.PathLike)) and os.path.exists(source)) else str(source)
    rows = [r for r in csv_rows(io.StringIO(text)) if r]
    if rows and not rows[0][0].strip().lstrip("-").isdigit():
        rows = rows[1:]
    d = np.array([[int(x) for x in r[:3]] for r in rows], dtype=int) - 1
    d[:, :2] = np.sort(d[:, :2], axis=1)
    validate_design(d)
    return d


def write_plan(design: np.ndarray, path=None, env_names=None) -> str:
    """Write a plan as 1-based CSV (returns the text; also saves it if ``path`` is given)."""
    lines = ["parent_i,parent_j,environment" + (",environment_name" if env_names else "")]
    for i, j, f in np.asarray(design):
        extra = f",{env_names[f]}" if env_names else ""
        lines.append(f"{i + 1},{j + 1},{f + 1}{extra}")
    text = "\n".join(lines) + "\n"
    if path is not None:
        with open(path, "w") as fh:
            fh.write(text)
    return text


def csv_rows(fh):
    import csv as _csv

    return list(_csv.reader(fh))


def incidence(design: np.ndarray, p: int) -> np.ndarray:
    """Unsigned parent incidence matrix B (U x p): row = cross, 1 for each parent."""
    B = np.zeros((len(design), p))
    B[np.arange(len(design)), design[:, 0]] = 1
    B[np.arange(len(design)), design[:, 1]] = 1
    return B


def env_matrix(design: np.ndarray, F: int) -> np.ndarray:
    """Environment indicator matrix (U x F)."""
    X = np.zeros((len(design), F))
    X[np.arange(len(design)), design[:, 2]] = 1
    return X


def signless_laplacian(design: np.ndarray, p: int) -> np.ndarray:
    """B'B = D + A, the signless Laplacian of the (multi)graph of crosses."""
    B = incidence(design, p)
    return B.T @ B


def laplacian(design: np.ndarray, p: int) -> np.ndarray:
    """Ordinary graph Laplacian D - A (shown for comparison only)."""
    Q = signless_laplacian(design, p)
    D = np.diag(np.diag(Q))
    A = Q - D
    return D - A


def parent_usage(design: np.ndarray, p: int) -> np.ndarray:
    """Number of plots each parent appears in."""
    return incidence(design, p).sum(axis=0)


def distinct_crosses(design: np.ndarray) -> np.ndarray:
    return np.unique(design[:, :2], axis=0)


# --------------------------------------------------------------------------
# 2. Graph facts: connectivity and bipartiteness
# --------------------------------------------------------------------------


def components(design: np.ndarray, p: int) -> list[list[int]]:
    adj = {i: set() for i in range(p)}
    for i, j, _ in design:
        adj[i].add(j)
        adj[j].add(i)
    seen, comps = set(), []
    for s in range(p):
        if s in seen:
            continue
        stack, comp = [s], []
        seen.add(s)
        while stack:
            u = stack.pop()
            comp.append(u)
            for v in adj[u]:
                if v not in seen:
                    seen.add(v)
                    stack.append(v)
        comps.append(sorted(comp))
    return comps


def bipartition(design: np.ndarray, p: int):
    """Return a 2-colouring (array of 0/1) if the cross graph is bipartite, else None."""
    adj = {i: set() for i in range(p)}
    for i, j, _ in design:
        adj[i].add(j)
        adj[j].add(i)
    colour = -np.ones(p, dtype=int)
    for s in range(p):
        if colour[s] >= 0:
            continue
        colour[s] = 0
        stack = [s]
        while stack:
            u = stack.pop()
            for v in adj[u]:
                if colour[v] < 0:
                    colour[v] = 1 - colour[u]
                    stack.append(v)
                elif colour[v] == colour[u]:
                    return None
    return colour


# --------------------------------------------------------------------------
# 3. Estimability (fixed-effect GCA model)
# --------------------------------------------------------------------------


def contrast_basis(p: int) -> np.ndarray:
    """Orthonormal basis Q (p x p-1) of sum-to-zero vectors (Helmert)."""
    H = np.zeros((p, p - 1))
    for k in range(1, p):
        H[:k, k - 1] = 1.0
        H[k, k - 1] = -k
        H[:, k - 1] /= np.linalg.norm(H[:, k - 1])
    return H


def pairwise_contrasts(p: int) -> np.ndarray:
    """L (n_pairs x p): each row is e_i - e_j."""
    pairs = list(combinations(range(p), 2))
    L = np.zeros((len(pairs), p))
    for r, (i, j) in enumerate(pairs):
        L[r, i], L[r, j] = 1, -1
    return L


def absorb(X: np.ndarray, W: np.ndarray) -> np.ndarray:
    """P = W - W X (X'WX)^- X'W : weight matrix after absorbing nuisance X."""
    XtW = X.T @ W
    return W - XtW.T @ np.linalg.pinv(XtW @ X) @ XtW


def info_matrix_fixed(design, p, F, sigma2_e=None, reps=1):
    """M_g = Q'B' [W - WF(F'WF)^- F'W] B Q   (fixed GCA, common over envs)."""
    sigma2_e = np.ones(F) if sigma2_e is None else np.asarray(sigma2_e, float)
    W = np.diag(reps / sigma2_e[design[:, 2]])
    P = absorb(env_matrix(design, F), W)
    B = incidence(design, p)
    Q = contrast_basis(p)
    return Q.T @ B.T @ P @ B @ Q


def bipartite_components(design: np.ndarray, p: int) -> list[list[int]]:
    """Connected components of the cross graph that contain NO odd cycle.

    An isolated (never crossed) parent counts as a bipartite component.
    """
    out = []
    for comp in components(design, p):
        sub = design[np.isin(design[:, 0], comp) & np.isin(design[:, 1], comp)]
        col = bipartition(sub, p)
        if col is not None:
            out.append(comp)
    return out


def estimability(design, p, F, tol=1e-9) -> dict:
    """Check whether every GCA contrast g_i - g_j is estimable.

    Uses the rank of the adjusted information matrix -- NOT graph connectivity.

    Theorem (one environment): all contrasts are estimable  <=>  every connected
    component of the cross graph contains an odd cycle.  Connectivity is neither
    necessary nor sufficient. With several environment means the rank must be
    checked numerically, which is what this function does.
    """
    validate_design(design, p, F)
    M = info_matrix_fixed(design, p, F)
    ev = np.linalg.eigvalsh(M)
    rank = int((ev > tol * max(1.0, ev.max())).sum())
    comps = components(design, p)
    bip = bipartite_components(design, p)
    used = parent_usage(design, p)
    reasons, warnings = [], []
    if (used == 0).any():
        reasons.append(f"parents never crossed: {[int(i) + 1 for i in np.where(used == 0)[0]]}")
    for c in bip:
        if len(c) > 1:
            sub = design[np.isin(design[:, 0], c) & np.isin(design[:, 1], c)]
            col = bipartition(sub, p)
            g0 = [int(i) + 1 for i in c if col[i] == 0]
            g1 = [int(i) + 1 for i in c if col[i] == 1]
            reasons.append(
                f"piece {[int(i) + 1 for i in c]} has no odd cycle: parents {g0} cannot be "
                f"compared with {g1} (adding +c / -c leaves every cross sum unchanged)")
    if rank < p - 1 and not reasons:
        reasons.append("environment means are confounded with parent effects")
    if len(comps) > 1 and rank == p - 1:
        warnings.append(
            "cross graph is disconnected: comparisons between pieces rest entirely on the "
            "additive model (any SCA bias goes straight into them)")
    return dict(
        rank=rank,
        required=p - 1,
        estimable=rank == p - 1,
        lambda_min=float(ev.min()),
        connected=len(comps) == 1,
        n_bipartite_pieces=len(bip),
        reasons=reasons,
        warnings=warnings,
    )


def fixed_apv(design, p, F, sigma2_e=None, reps=1) -> float:
    """Average variance of pairwise GCA contrasts, fixed-effect model (inf if not estimable)."""
    M = info_matrix_fixed(design, p, F, sigma2_e, reps)
    if np.linalg.matrix_rank(M) < p - 1:
        return np.inf
    Q = contrast_basis(p)
    V = Q @ np.linalg.inv(M) @ Q.T
    L = pairwise_contrasts(p)
    return float(np.mean(np.einsum("ij,jk,ik->i", L, V, L)))


# --------------------------------------------------------------------------
# 4. Mixed model prediction-error variance (the main criterion)
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class Scenario:
    """One plausible configuration of the covariance parameters (theta)."""

    sigma2_e: tuple            # residual variance per environment
    rho_E: float = 0.5         # genetic correlation between environments
    sigma2_g: float = 1.0      # GCA variance
    sigma2_s: float = 0.0      # SCA variance
    K: np.ndarray | None = field(default=None, compare=False, repr=False)

    def label(self) -> str:
        e = "/".join(f"{v:g}" for v in self.sigma2_e)
        return f"e={e} rho={self.rho_E:g} s={self.sigma2_s:g}"


def sigma_E(F: int, rho: float, sigma2_g: float) -> np.ndarray:
    return sigma2_g * ((1 - rho) * np.eye(F) + rho * np.ones((F, F)))


def pev_gcabar(design, p, F, theta: Scenario, reps=1) -> np.ndarray:
    """Prediction-error covariance (p x p) of the average GCA  gbar = mean_f g_f.

    Variances in ``theta`` are treated as KNOWN (as in all optimal-design work);
    with REML-estimated variances real uncertainty will be larger.
    """
    validate_design(design, p, F)
    U = len(design)
    K = np.eye(p) if theta.K is None else theta.K
    G = np.kron(K, sigma_E(F, theta.rho_E, theta.sigma2_g))   # parent-major
    Z = np.zeros((U, p * F))
    rows = np.arange(U)
    Z[rows, design[:, 0] * F + design[:, 2]] += 1
    Z[rows, design[:, 1] * F + design[:, 2]] += 1
    s2e = np.asarray(theta.sigma2_e, float)
    W = np.diag(reps / s2e[design[:, 2]])
    P = absorb(env_matrix(design, F), W)

    if theta.sigma2_s > 0:
        dc, idx = np.unique(design[:, :2], axis=0, return_inverse=True)
        Zs = np.zeros((U, len(dc)))
        Zs[rows, idx.ravel()] = 1
        Zall = np.hstack([Z, Zs])
        Ginv = np.zeros((p * F + len(dc),) * 2)
        Ginv[: p * F, : p * F] = np.linalg.inv(G)
        Ginv[p * F :, p * F :] = np.eye(len(dc)) / theta.sigma2_s
    else:
        Zall, Ginv = Z, np.linalg.inv(G)

    C = Zall.T @ P @ Zall + Ginv
    pev = np.linalg.inv(C)[: p * F, : p * F]
    A = np.kron(np.eye(p), np.ones((1, F)) / F)               # g -> gbar
    return A @ pev @ A.T


def contrast_apv(pev: np.ndarray, L: np.ndarray | None = None, weights=None) -> float:
    """Phi = weighted mean of Var(L_k' gbar_hat - L_k' gbar) over contrasts."""
    L = pairwise_contrasts(pev.shape[0]) if L is None else L
    v = np.einsum("ij,jk,ik->i", L, pev, L)
    w = np.ones(len(v)) if weights is None else np.asarray(weights, float)
    return float(np.sum(w * v) / np.sum(w))


def phi(design, p, F, theta, reps=1, L=None, weights=None) -> float:
    return contrast_apv(pev_gcabar(design, p, F, theta, reps), L, weights)


def scenario_grid(
    sigma2_e_ranges: Sequence[tuple],
    rho_E: Sequence[float] = (0.5,),
    sigma2_s: Sequence[float] = (0.0,),
    sigma2_g: float = 1.0,
    K=None,
) -> list[Scenario]:
    """Uncertainty set Theta as the vertices of a box (all combinations)."""
    out = []
    for e in product(*sigma2_e_ranges):
        for r in rho_E:
            for s in sigma2_s:
                out.append(Scenario(tuple(e), r, sigma2_g, s, K))
    return out


def robust_phi(design, p, F, scenarios, reps=1, L=None, weights=None):
    """Worst case of Phi over the uncertainty set, and which scenario attains it."""
    vals = np.array([phi(design, p, F, t, reps, L, weights) for t in scenarios])
    k = int(np.argmax(vals))
    return float(vals[k]), k, vals


class RobustObjective:
    """Minimax objective  max_theta Phi(design, theta)  with exact active-set pruning.

    The worst case over a few "active" scenarios is a lower bound on the worst case
    over all scenarios, so a trial design whose bound is already worse than the
    incumbent can be rejected without evaluating every scenario.
    """

    def __init__(self, p, F, scenarios, reps=1, L=None, weights=None, n_active=3):
        self.p, self.F, self.sc, self.reps = p, F, list(scenarios), reps
        self.L, self.w, self.n_active = L, weights, n_active
        self.active = list(range(min(n_active, len(self.sc))))
        self.n_full = 0

    def _phi(self, d, k):
        return phi(d, self.p, self.F, self.sc[k], self.reps, self.L, self.w)

    def bound(self, d):
        return max(self._phi(d, k) for k in self.active)

    def __call__(self, d):
        self.n_full += 1
        return max(self._phi(d, k) for k in range(len(self.sc)))

    def accept(self, d):
        vals = [self._phi(d, k) for k in range(len(self.sc))]
        self.active = list(np.argsort(vals)[::-1][: self.n_active])


class NominalObjective:
    """Phi under one assumed scenario (the classical, non-robust A-type design)."""

    def __init__(self, p, F, scenario, reps=1, L=None, weights=None):
        self.args = (p, F, scenario, reps, L, weights)

    def __call__(self, d):
        p, F, t, r, L, w = self.args
        return phi(d, p, F, t, r, L, w)


# --------------------------------------------------------------------------
# 5. Constraints and the exchange optimiser
# --------------------------------------------------------------------------


@dataclass
class Constraints:
    n_plots: int                      # total budget of (cross, env) plots
    max_crosses: int | None = None    # crossing capacity (distinct crosses)
    env_capacity: Sequence[int] | None = None   # max plots per environment
    min_use: int = 1                  # each parent in at least this many plots
    max_use: int | None = None        # and at most this many
    forbidden: set = field(default_factory=set)  # crosses that cannot be made
    require_estimable: bool = True
    require_connected: bool = True    # protects between-group comparisons against SCA bias

    def feasible(self, design, p, F) -> bool:
        if len(design) != self.n_plots:
            return False
        if self.max_crosses is not None and len(distinct_crosses(design)) > self.max_crosses:
            return False
        if self.env_capacity is not None:
            cnt = np.bincount(design[:, 2], minlength=F)
            if (cnt > np.asarray(self.env_capacity)).any() or (cnt == 0).any():
                return False
        elif (np.bincount(design[:, 2], minlength=F) == 0).any():
            return False
        use = parent_usage(design, p)
        if (use < self.min_use).any():
            return False
        if self.max_use is not None and (use > self.max_use).any():
            return False
        if self.require_connected and len(components(design, p)) > 1:
            return False
        if self.require_estimable and not estimability(design, p, F)["estimable"]:
            return False
        return True


def all_units(p, F, forbidden=()):
    forb = {tuple(sorted(c)) for c in forbidden}
    return np.array(
        [(i, j, f) for i, j in candidate_crosses(p) for f in range(F) if (i, j) not in forb],
        dtype=int,
    )


def random_feasible(p, F, cons: Constraints, rng, tries=5000):
    """Random feasible design: pick crosses first, then spread them over environments."""
    crosses = np.array([c for c in candidate_crosses(p) if tuple(c) not in cons.forbidden])
    k_max = cons.max_crosses or min(len(crosses), cons.n_plots)
    cap = np.asarray(cons.env_capacity if cons.env_capacity is not None else [cons.n_plots] * F)
    for _ in range(tries):
        k = int(rng.integers(max(1, -(-cons.n_plots // F)), k_max + 1))
        chosen = crosses[rng.choice(len(crosses), k, replace=False)]
        rows, load = [], np.zeros(F, int)
        units = [(c, f) for c in range(k) for f in rng.permutation(F)]
        # first give every chosen cross one plot, then fill up to the budget
        order = units[::F] + [u for i, u in enumerate(units) if i % F]
        used = set()
        for c, f in order:
            if len(rows) == cons.n_plots:
                break
            free = [g for g in rng.permutation(F) if load[g] < cap[g] and (c, g) not in used]
            if not free:
                continue
            g = free[0] if (c, f) in used or load[f] >= cap[f] else f
            used.add((c, g))
            load[g] += 1
            rows.append((*chosen[c], g))
        d = np.array(rows, dtype=int)
        if cons.feasible(d, p, F):
            return d
    raise RuntimeError("Could not find a feasible random start; relax the constraints.")


def exchange_optimise(
    p: int,
    F: int,
    cons: Constraints,
    objective: Callable[[np.ndarray], float],
    n_starts: int = 5,
    max_sweeps: int = 30,
    start=None,
    seed: int = 1,
    verbose: bool = False,
    cross_swaps: bool = True,
):
    """Fedorov-style exchange with two moves, repeated while the objective improves:
    (1) swap one plot for one candidate (cross, environment);
    (2) swap one whole cross for a new cross, keeping its environments.
    A local search: it returns a good design, not a proven global optimum.

    ``objective(design) -> float`` is minimised. Returns (best_design, best_value, trace).
    """
    rng = np.random.default_rng(seed)
    units = all_units(p, F, cons.forbidden)
    crosses_all = np.array([c for c in candidate_crosses(p) if tuple(c) not in cons.forbidden])
    best_d, best_v, trace = None, np.inf, []
    n_given = 0 if start is None else (1 if isinstance(start, np.ndarray) else len(start))
    n_starts = max(n_starts, n_given)
    for s in range(n_starts):
        starts = [] if start is None else ([start] if isinstance(start, np.ndarray) else list(start))
        if s < len(starts):
            d = np.array(starts[s], dtype=int).copy()
        else:
            d = random_feasible(p, F, cons, rng)
        v = objective(d)
        if hasattr(objective, "accept"):
            objective.accept(d)
        hist = [v]
        for sweep in range(max_sweeps):
            improved = False
            for pos in rng.permutation(len(d)):
                cur = {tuple(r) for r in d}
                cand_v, cand_u = v, None
                for u in units[rng.permutation(len(units))]:
                    if tuple(u) in cur:
                        continue
                    trial = d.copy()
                    trial[pos] = u
                    if not cons.feasible(trial, p, F):
                        continue
                    bound = getattr(objective, "bound", None)
                    if bound is not None and bound(trial) >= cand_v - 1e-12:
                        continue  # cannot beat the incumbent: skip full evaluation
                    tv = objective(trial)
                    if tv < cand_v - 1e-12:
                        cand_v, cand_u = tv, u
                if cand_u is not None:
                    d[pos] = cand_u
                    if hasattr(objective, "accept"):
                        objective.accept(d)
                    v = cand_v
                    improved = True
                    hist.append(v)
            # cross-swap move: replace every plot of one cross by a new cross (same farms).
            # Needed because single-plot swaps cannot change WHICH crosses are made
            # once the crossing capacity is full.
            if cross_swaps:
                bound = getattr(objective, "bound", None)
                for c in distinct_crosses(d):
                    have = {tuple(x) for x in distinct_crosses(d)}
                    rows = (d[:, 0] == c[0]) & (d[:, 1] == c[1])
                    if not rows.any():
                        continue
                    cand_v, cand_c = v, None
                    for nc in crosses_all:
                        if tuple(nc) in have:
                            continue
                        trial = d.copy()
                        trial[rows, 0], trial[rows, 1] = nc
                        if not cons.feasible(trial, p, F):
                            continue
                        if bound is not None and bound(trial) >= cand_v - 1e-12:
                            continue
                        tv = objective(trial)
                        if tv < cand_v - 1e-12:
                            cand_v, cand_c = tv, nc
                    if cand_c is not None:
                        d[rows, 0], d[rows, 1] = cand_c
                        if hasattr(objective, "accept"):
                            objective.accept(d)
                        v = cand_v
                        improved = True
                        hist.append(v)
            if verbose:
                print(f"start {s} sweep {sweep}: {v:.5f}")
            if not improved:
                break
        trace.append(hist)
        if v < best_v:
            best_d, best_v = d.copy(), v
    order = np.lexsort((best_d[:, 1], best_d[:, 0], best_d[:, 2]))
    return best_d[order], best_v, trace


# --------------------------------------------------------------------------
# 6. Classical reference designs
# --------------------------------------------------------------------------


def circulant_partial_diallel(p: int, s: int) -> np.ndarray:
    """Simple circulant partial diallel: parent i crossed with i+1, ..., i+s/2
    (plus the opposite parent i+p/2 when s is odd). Each parent is in s crosses.

    Returns an array of crosses (n x 2). Requires p*s even.
    Note: for p=6, s=3 this is K(3,3), which is bipartite -> use estimability()!
    """
    if (p * s) % 2:
        raise ValueError("p*s must be even")
    offsets = list(range(1, s // 2 + 1))
    crosses = {tuple(sorted((i, (i + k) % p))) for i in range(p) for k in offsets}
    if s % 2:
        crosses |= {tuple(sorted((i, (i + p // 2) % p))) for i in range(p)}
    return np.array(sorted(crosses), dtype=int)


def kempthorne_curnow(p: int, s: int) -> np.ndarray:
    """Kempthorne & Curnow (1961) circulant partial diallel.

    Parent i is crossed with i+k, i+k+1, ..., i+k+s-1 (mod p), k = (p+1-s)/2.
    Requires p - s odd.
    """
    if (p + 1 - s) % 2:
        raise ValueError("Kempthorne-Curnow needs p - s odd")
    k = (p + 1 - s) // 2
    crosses = {tuple(sorted((i, (i + k + t) % p))) for i in range(p) for t in range(s)}
    return np.array(sorted(crosses), dtype=int)


def spread_over_envs(crosses: np.ndarray, F: int, per_cross: int) -> np.ndarray:
    """Plant each cross in ``per_cross`` environments, rotating so envs stay balanced."""
    rows = []
    for k, (i, j) in enumerate(crosses):
        for t in range(per_cross):
            rows.append((i, j, (k + t) % F))
    return np.array(rows, dtype=int)


# --------------------------------------------------------------------------
# 7. Monte-Carlo check: simulate, predict with BLUP, measure contrast RMSE
# --------------------------------------------------------------------------


def simulate_rmse(design, p, F, theta: Scenario, reps=1, n_sim=300, seed=7) -> float:
    """Empirical RMSE of predicted pairwise GCA contrasts (known variances)."""
    rng = np.random.default_rng(seed)
    U = len(design)
    K = np.eye(p) if theta.K is None else theta.K
    G = np.kron(K, sigma_E(F, theta.rho_E, theta.sigma2_g))
    Lg = np.linalg.cholesky(G + 1e-12 * np.eye(len(G)))
    rows = np.arange(U)
    Z = np.zeros((U, p * F))
    Z[rows, design[:, 0] * F + design[:, 2]] += 1
    Z[rows, design[:, 1] * F + design[:, 2]] += 1
    dc, idx = np.unique(design[:, :2], axis=0, return_inverse=True)
    Zs = np.zeros((U, len(dc)))
    Zs[rows, idx.ravel()] = 1
    X = env_matrix(design, F)
    s2e = np.asarray(theta.sigma2_e)[design[:, 2]] / reps
    V = Z @ G @ Z.T + theta.sigma2_s * Zs @ Zs.T + np.diag(s2e)
    Vi = np.linalg.inv(V)
    XtVi = X.T @ Vi
    Pv = Vi - XtVi.T @ np.linalg.pinv(XtVi @ X) @ XtVi
    A = np.kron(np.eye(p), np.ones((1, F)) / F)
    Lc = pairwise_contrasts(p)
    err = []
    for _ in range(n_sim):
        g = Lg @ rng.standard_normal(p * F)
        s = np.sqrt(theta.sigma2_s) * rng.standard_normal(len(dc))
        y = X @ rng.normal(10, 1, F) + Z @ g + Zs @ s + rng.standard_normal(U) * np.sqrt(s2e)
        ghat = G @ Z.T @ Pv @ y
        err.append(Lc @ A @ (ghat - g))
    return float(np.sqrt(np.mean(np.square(err))))


def drop_plots(design, frac, rng):
    """Randomly lose a fraction of plots (failed crosses / lost plots)."""
    keep = rng.random(len(design)) >= frac
    if keep.sum() < 2:
        keep[:2] = True
    return design[keep]
