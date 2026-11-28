import numpy as np
import metamate as mm


def ring(p):
    return mm.make_design([(i, (i + 1) % p) for i in range(p)], [0] * p)


def test_even_cycle_not_estimable():
    assert not mm.estimability(ring(8), 8, 1)["estimable"]


def test_odd_cycle_estimable():
    assert mm.estimability(ring(7), 7, 1)["estimable"]


def test_disconnected_but_odd_pieces_estimable():
    d = mm.make_design([(0, 1), (1, 2), (0, 2), (2, 3), (4, 5), (5, 6), (4, 6), (6, 7)], [0] * 8)
    e = mm.estimability(d, 8, 1)
    assert e["estimable"] and not e["connected"] and e["warnings"]


def test_signless_laplacian_identity():
    d = ring(6)
    Q = mm.signless_laplacian(d, 6)
    A = Q - np.diag(np.diag(Q))
    assert np.allclose(np.diag(Q), 2) and np.allclose(A, A.T)


def test_phi_matches_r():
    pd = mm.spread_over_envs(mm.circulant_partial_diallel(8, 3), 3, 2)
    assert abs(mm.phi(pd, 8, 3, mm.Scenario((1, 1, 1), 0.5, 1, 0.5)) - 0.617814) < 1e-5


def test_monotone_in_residual_variance():
    pd = mm.spread_over_envs(mm.circulant_partial_diallel(8, 3), 3, 2)
    a = mm.phi(pd, 8, 3, mm.Scenario((1, 1, 1), 0.5, 1, 0.5))
    b = mm.phi(pd, 8, 3, mm.Scenario((1, 1, 3), 0.5, 1, 0.5))
    assert b >= a


def test_optimiser_improves_and_stays_feasible():
    p, F = 6, 2
    cons = mm.Constraints(n_plots=12, max_crosses=12)
    th = mm.Scenario((1, 3), 0.5, 1, 0.2)
    start = mm.spread_over_envs(mm.circulant_partial_diallel(6, 4), 2, 1)
    assert cons.feasible(start, p, F)
    d, v, _ = mm.exchange_optimise(p, F, cons, mm.NominalObjective(p, F, th), n_starts=2, start=start)
    assert cons.feasible(d, p, F)
    assert v <= mm.phi(start, p, F, th) + 1e-12


def test_simulation_matches_analytic():
    pd = mm.spread_over_envs(mm.circulant_partial_diallel(8, 3), 3, 2)
    th = mm.Scenario((1, 1, 2), 0.5, 1, 0.3)
    a = np.sqrt(mm.phi(pd, 8, 3, th))
    s = mm.simulate_rmse(pd, 8, 3, th, n_sim=1500)
    assert abs(a - s) / a < 0.05


def test_kc_design_estimable():
    for p, s in [(8, 3), (9, 4), (12, 5)]:
        d = mm.spread_over_envs(mm.kempthorne_curnow(p, s), 1, 1)
        assert (mm.parent_usage(d, p) == s).all()
        assert mm.estimability(d, p, 1)["estimable"]


def test_naive_circulant_6_3_is_k33_and_fails():
    """Ring + diameters for p=6 is K(3,3): connected, 3-regular, bipartite."""
    d = mm.spread_over_envs(mm.circulant_partial_diallel(6, 3), 1, 1)
    e = mm.estimability(d, 6, 1)
    assert e["connected"] and not e["estimable"]


def test_plan_roundtrip_and_validation():
    import pytest
    d = mm.spread_over_envs(mm.kempthorne_curnow(8, 3), 3, 2)
    assert (mm.read_plan(mm.write_plan(d)) == d).all()
    with pytest.raises(ValueError):
        mm.make_design([(2, 2)], [0])
    with pytest.raises(ValueError):
        mm.estimability(d, 6, 3)          # parent index out of range


def test_reml_recovers_variances_on_large_design():
    pytest = __import__("pytest")
    pytest.importorskip("scipy")
    from metamate import reml
    p, F = 6, 2
    big = np.array([(i, j, f) for i, j in mm.candidate_crosses(p) for f in range(F)] * 3)
    truth = mm.Scenario((1.0, 3.0), 0.6, 1.0, 0.4)
    rng = np.random.default_rng(3)
    X, Z, Zs = reml._matrices(big, p, F)
    V, _ = reml._V(truth, big, Z, Zs, p, F)
    y = np.linalg.cholesky(V) @ rng.standard_normal(len(big)) + X @ np.array([5.0, 8.0])
    th, info = reml.fit_reml(big, p, F, y, "full")
    assert info["converged"]
    assert reml.reml_loglik(th, big, p, F, y) >= reml.reml_loglik(truth, big, p, F, y) - 1e-6
    assert abs(th.sigma2_e[1] / th.sigma2_e[0] - 3) < 1.5     # noisy farm is detected


def test_blup_with_true_variances_matches_simulate_rmse():
    pytest = __import__("pytest")
    pytest.importorskip("scipy")
    from metamate import reml
    kc = mm.spread_over_envs(mm.kempthorne_curnow(8, 3), 3, 2)
    th = mm.Scenario((1.0, 1.0, 2.0), 0.5, 1.0, 0.3)
    r = reml.simulate_unknown_variance(kc, 8, 3, th, n_sim=25, seed=1)
    assert abs(r["rmse_known"] - np.sqrt(mm.phi(kc, 8, 3, th))) / r["rmse_known"] < 0.15
    assert r["rmse_reml"] >= 0.9 * r["rmse_known"]
