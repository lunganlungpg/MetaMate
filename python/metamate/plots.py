"""
Plotting helpers for MetaMate (matplotlib for static figures, plotly for HTML).

Colour roles follow one rule each:
  * categorical (which design)  -> fixed slots BLUE, ORANGE, AQUA, in that order
  * sequential (how much)       -> one blue ramp, light = little, dark = a lot
  * ink                         -> text is always dark grey, never a series colour
"""
from __future__ import annotations

from pathlib import Path

import numpy as np

from . import core as mm

INK, INK2, GRID, SURF = "#191919", "#666666", "#e6e6e6", "#ffffff"
SERIES = ["#257de0", "#f47230", "#00b894"]          # validated categorical order
SEQ = ["#ffffff", "#cce3fd", "#9dc8f7", "#6aabf1", "#338ced", "#2370cd", "#1757ac", "#0e3d7e"]


def _mpl():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "axes.edgecolor": GRID,
        "axes.labelcolor": INK, "xtick.color": INK2, "ytick.color": INK2,
        "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
        "grid.color": GRID, "grid.linewidth": 0.8, "axes.axisbelow": True,
        "axes.titleweight": "bold", "axes.titlesize": 11, "axes.titlecolor": INK,
        "figure.facecolor": SURF, "axes.facecolor": SURF, "legend.frameon": False,
    })
    cmap = LinearSegmentedColormap.from_list("mm_blue", SEQ)
    return plt, cmap


def _save(fig, stem):
    stem = Path(stem)
    fig.savefig(stem.with_suffix(".png"), dpi=200, bbox_inches="tight")
    fig.savefig(stem.with_suffix(".svg"), bbox_inches="tight")


# ---------------------------------------------------------------- network drawing


def circle_layout(p):
    a = np.pi / 2 - 2 * np.pi * np.arange(p) / p
    return np.c_[np.cos(a), np.sin(a)]


def draw_network(ax, design, p, node_colour=None, title=None, highlight=None):
    """Parents on a circle; line width = number of plots of that cross."""
    xy = circle_layout(p)
    crosses, counts = np.unique(design[:, :2], axis=0, return_counts=True)
    for (i, j), c in zip(crosses, counts):
        hl = highlight is not None and (i, j) in highlight
        ax.plot(*xy[[i, j]].T, color=SERIES[1] if hl else INK2, lw=0.8 + 1.3 * c,
                alpha=0.9 if hl else 0.55, solid_capstyle="round", zorder=1)
    use = mm.parent_usage(design, p)
    cols = node_colour if node_colour is not None else [SERIES[0]] * p
    ax.scatter(*xy.T, s=260 + 25 * use, c=cols, edgecolors=SURF, linewidths=2, zorder=2)
    for k, (x, y) in enumerate(xy):
        ax.text(x, y, f"P{k + 1}", ha="center", va="center", color="white",
                fontsize=8, fontweight="bold", zorder=3)
    ax.set_xlim(-1.35, 1.35)
    ax.set_ylim(-1.35, 1.35)
    ax.set_aspect("equal")
    ax.axis("off")
    if title:
        ax.set_title(title)


# ---------------------------------------------------------------- figures


def fig_concept(stem):
    """Traditional pipeline vs estimand-first pipeline (shapes & arrows)."""
    plt, _ = _mpl()
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

    fig, ax = plt.subplots(figsize=(11, 4.2))
    ax.axis("off")
    ax.set_xlim(0, 11)
    ax.set_ylim(0, 4.4)
    rows = [
        (3.3, "Traditional", ["Choose\nparents", "Generate\ncrosses", "Evaluate\nprogeny", "Estimate\neffects"], "#f2f2f2", INK),
        (1.1, "MetaMate", ["Define genetic\nestimands", "Derive required\ninformation", "Optimise crosses\n(robust)", "Evaluate\nprogeny"], "#cce3fd", "#0e3d7e"),
    ]
    for y, label, steps, fill, ink in rows:
        ax.text(0.05, y, label, fontsize=12, fontweight="bold", color=ink, va="center")
        for k, s in enumerate(steps):
            x = 1.9 + 2.3 * k
            ax.add_patch(FancyBboxPatch((x, y - 0.55), 1.85, 1.1, boxstyle="round,pad=0.02,rounding_size=0.18",
                                        fc=fill, ec=ink if k == 0 and label == "MetaMate" else GRID, lw=1.6))
            ax.text(x + 0.925, y, s, ha="center", va="center", color=ink, fontsize=9.5)
            if k < 3:
                ax.add_patch(FancyArrowPatch((x + 1.9, y), (x + 2.25, y), arrowstyle="-|>",
                                             mutation_scale=14, color=INK2, lw=1.2))
    ax.text(5.5, 2.2, "the starting point is reversed: the design is derived FROM the questions it must answer",
            ha="center", va="center", color=INK2, fontsize=9, style="italic")
    _save(fig, stem)
    plt.close(fig)


def fig_estimability(stem):
    """Connectivity is neither necessary nor sufficient for estimating GCA contrasts."""
    plt, _ = _mpl()
    p, F = 8, 1
    cyc = mm.make_design([(i, (i + 1) % p) for i in range(p)], [0] * p)
    two = mm.make_design([(0, 1), (1, 2), (0, 2), (2, 3), (4, 5), (5, 6), (4, 6), (6, 7)], [0] * p)
    chord = mm.make_design([(i, (i + 1) % p) for i in range(p - 1)] + [(0, 2)], [0] * p)
    panels = [(cyc, "A · connected, but no odd cycle", None),
              (two, "B · disconnected, both pieces odd", {(0, 2), (4, 6)}),
              (chord, "C · connected with an odd cycle", {(0, 2)})]
    fig, axes = plt.subplots(1, 3, figsize=(13, 5))
    for ax, (d, ttl, hl) in zip(axes, panels):
        est = mm.estimability(d, p, F)
        col = mm.bipartition(d, p)
        nodes = [SERIES[0]] * p if col is None else [SERIES[0] if c == 0 else SERIES[1] for c in col]
        draw_network(ax, d, p, node_colour=nodes, title=ttl, highlight=hl)
        ok = "✓ all 28 contrasts estimable" if est["estimable"] else "✗ blue vs orange NOT estimable"
        ax.text(0, -1.32, f"{ok}\nrank {est['rank']} of {est['required']} · "
                f"λmin(M_g) = {max(est['lambda_min'], 0):.3f}",
                ha="center", va="top", color=INK, fontsize=9.5)
    fig.text(0.5, -0.04, "Every design uses 8 crosses. Orange edges close an odd cycle. With GCA sums "
             "(g_i + g_j) an odd cycle pins each parent's level; an even cycle cannot.",
             ha="center", color=INK2, fontsize=9)
    _save(fig, stem)
    plt.close(fig)


def fig_designs(designs, p, F, env_names, stem):
    plt, cmap = _mpl()
    n = len(designs)
    fig, axes = plt.subplots(2, n, figsize=(4.2 * n, 7.6), gridspec_kw=dict(height_ratios=[1.25, 1]))
    vmax = max(np.max(_usage_env(d, p, F)) for d in designs.values())
    for k, (name, d) in enumerate(designs.items()):
        draw_network(axes[0, k], d, p, title=f"{name}\n{len(mm.distinct_crosses(d))} crosses · {len(d)} plots")
        U = _usage_env(d, p, F)
        ax = axes[1, k]
        ax.grid(False)
        im = ax.imshow(U, cmap=cmap, vmin=0, vmax=vmax, aspect="auto")
        for (i, f), v in np.ndenumerate(U):
            ax.text(f, i, int(v), ha="center", va="center", fontsize=8,
                    color="white" if v > vmax * 0.55 else INK)
        ax.set_xticks(range(F), env_names)
        ax.set_yticks(range(p), [f"P{i + 1}" for i in range(p)])
        tot = np.bincount(d[:, 2], minlength=F)
        ax.set_title("plots: " + " · ".join(f"{e} {t}" for e, t in zip(env_names, tot)), fontsize=9,
                     fontweight="normal")
    fig.colorbar(im, ax=axes[1, :], shrink=0.8, label="parent appearances per environment")
    _save(fig, stem)
    plt.close(fig)


def _usage_env(d, p, F):
    U = np.zeros((p, F))
    for i, j, f in d:
        U[i, f] += 1
        U[j, f] += 1
    return U


def fig_scenarios(scenarios, per_scen, stem):
    plt, _ = _mpl()
    fig, ax = plt.subplots(figsize=(11, 5))
    x = np.arange(len(scenarios))
    for k, (name, vals) in enumerate(per_scen.items()):
        ax.plot(x + (k - 1) * 0.18, vals, "o", ms=8, color=SERIES[k], mec=SURF, mew=2, label=name)
        ax.axhline(vals.max(), color=SERIES[k], lw=1.2, ls="--", alpha=0.8)
        ax.text(len(x) - 0.45, vals.max(), f"worst {vals.max():.3f}", color=INK, fontsize=8, va="bottom", ha="right")
    ax.set_xticks(x, [f"{'/'.join(f'{v:g}' for v in s.sigma2_e)}  ρ={s.rho_E:g}" for s in scenarios],
                  fontsize=8, rotation=55, ha="right")
    ax.set_xlabel("scenario: residual variance Farm A/B/C and genetic correlation ρ")
    ax.set_ylabel("Φ  = mean PEV of GCA contrasts\n(lower is better)")
    ax.set_title("Each design under every plausible scenario in Θ (dashed = worst case)", pad=34)
    ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3)
    _save(fig, stem)
    plt.close(fig)


def _contrast_var(pev):
    d = np.diag(pev)
    return d[:, None] + d[None, :] - 2 * pev


def fig_contrast_heatmap(pev_rob, pev_ref, stem, names=("Kempthorne-Curnow PD", "RIMate robust")):
    plt, cmap = _mpl()
    A, B = _contrast_var(pev_ref), _contrast_var(pev_rob)
    p = len(A)
    off = ~np.eye(p, dtype=bool)
    vmax = max(A.max(), B.max())
    vmin = 0.9 * min(A[off].min(), B[off].min())
    fig, axes = plt.subplots(1, 2, figsize=(11, 5))
    for ax, M, ttl in [(axes[0], A, names[0]), (axes[1], B, names[1])]:
        ax.grid(False)
        Mm = np.where(np.eye(p, dtype=bool), np.nan, M)
        im = ax.imshow(Mm, cmap=cmap, vmin=vmin, vmax=vmax)
        for (i, j), v in np.ndenumerate(M):
            if i != j:
                ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=7,
                        color="white" if v > vmin + 0.55 * (vmax - vmin) else INK)
        lab = [f"P{i + 1}" for i in range(p)]
        ax.set_xticks(range(p), lab)
        ax.set_yticks(range(p), lab)
        ax.set_title(f"{ttl}\nVar(ĝᵢ − ĝⱼ) · mean {M[off].mean():.3f}")
    fig.colorbar(im, ax=axes, shrink=0.85, label="prediction-error variance (worst scenario)")
    _save(fig, stem)
    plt.close(fig)


def fig_plot_loss(loss, stem):
    plt, _ = _mpl()
    fig, ax = plt.subplots(figsize=(9, 4.4))
    pos, labels = 0, []
    for f_i, frac in enumerate((0.1, 0.2)):
        for k, (name, d) in enumerate(loss.items()):
            vals, bad = d[frac]
            x = f_i * 4 + k
            bp = ax.boxplot(vals, positions=[x], widths=0.6, patch_artist=True, showfliers=False)
            for b in bp["boxes"]:
                b.set(facecolor=SERIES[k], alpha=0.35, edgecolor=SERIES[k])
            for part in ("medians", "whiskers", "caps"):
                for l in bp[part]:
                    l.set(color=INK2)
            ax.text(x, vals.min() - 0.012, f"{100 * bad:.1f}%", ha="center", va="top",
                    fontsize=8, color=INK2)
        labels.append((f_i * 4 + 1, f"{int(frac * 100)}% of plots lost"))
    ax.set_xticks([l[0] for l in labels], [l[1] for l in labels])
    from matplotlib.patches import Patch
    ax.legend(handles=[Patch(fc=SERIES[k], alpha=0.35, ec=SERIES[k], label=n) for k, n in enumerate(loss)],
              loc="upper left")
    ax.set_ylabel("worst-case Φ after losses")
    ax.set_title("Robustness to failed crosses and lost plots (200 random losses each)")
    ax.text(0.99, 0.02, "% under each box = share of losses that broke estimability",
            transform=ax.transAxes, ha="right", fontsize=8, color=INK2)
    lo = min(v[0].min() for d in loss.values() for v in d.values())
    ax.set_ylim(lo - 0.06, None)
    _save(fig, stem)
    plt.close(fig)


def fig_convergence(traces, stem):
    plt, _ = _mpl()
    fig, ax = plt.subplots(figsize=(7.5, 4))
    best = int(np.argmin([t[-1] for t in traces]))
    for k, t in enumerate(traces):
        ax.plot(t, color=SERIES[0] if k == best else "#bdbdbd", lw=2 if k == best else 1.2,
                zorder=3 if k == best else 1)
    ax.set_xlabel("accepted exchanges")
    ax.set_ylabel("worst-case Φ")
    ax.set_title("Exchange algorithm: every random start (grey), best start (blue)")
    _save(fig, stem)
    plt.close(fig)


def fig_spectrum(designs, p, stem):
    plt, _ = _mpl()
    fig, ax = plt.subplots(figsize=(7.5, 4))
    for k, (name, d) in enumerate(designs.items()):
        F = int(d[:, 2].max()) + 1
        ev = np.sort(np.linalg.eigvalsh(mm.info_matrix_fixed(d, p, F)))
        ax.plot(np.arange(1, p) + (k - 1) * 0.12, ev, "o-", color=SERIES[k], ms=7, mec=SURF, mew=1.5, lw=1.5,
                label=name)
    ax.set_xlabel("eigenvalue index of $M_g$ (fixed-effect GCA information)")
    ax.set_ylabel("eigenvalue")
    ax.set_title("Information spectrum: small eigenvalues = poorly measured contrasts")
    ax.legend()
    _save(fig, stem)
    plt.close(fig)


# ---------------------------------------------------------------- interactive (plotly)


def interactive_report(designs, scenarios, per_scen, rows, p, F, env_names, path):
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    names = list(designs)
    colours = SERIES + ["#6a4ce2"]
    figs = []

    # 1. scenario dot plot
    f1 = go.Figure()
    xl = [f"σ²=({'/'.join(f'{v:g}' for v in s.sigma2_e)}) ρ={s.rho_E:g}" for s in scenarios]
    for k, n in enumerate(names):
        f1.add_trace(go.Scatter(x=xl, y=per_scen[n], mode="markers", name=n,
                                marker=dict(size=10, color=colours[k], line=dict(color="white", width=2)),
                                hovertemplate=f"<b>{n}</b><br>%{{x}}<br>Φ = %{{y:.4f}}<extra></extra>"))
    f1.update_layout(title="Φ under every scenario (hover for values; click legend to hide)",
                     yaxis_title="Φ (lower is better)")
    figs.append(f1)

    # 2. networks
    f2 = make_subplots(rows=1, cols=len(names), subplot_titles=names)
    xy = circle_layout(p)
    for k, n in enumerate(names):
        d = designs[n]
        crosses, counts = np.unique(d[:, :2], axis=0, return_counts=True)
        for (i, j), c in zip(crosses, counts):
            envs = ", ".join(env_names[f] for a, b, f in d if a == i and b == j)
            f2.add_trace(go.Scatter(x=xy[[i, j], 0], y=xy[[i, j], 1], mode="lines",
                                    line=dict(width=1 + 2 * c, color="#888"), showlegend=False,
                                    hovertemplate=f"P{i + 1} × P{j + 1}<br>{envs}<extra></extra>"),
                         row=1, col=k + 1)
        use = mm.parent_usage(d, p)
        f2.add_trace(go.Scatter(x=xy[:, 0], y=xy[:, 1], mode="markers+text", text=[f"P{i + 1}" for i in range(p)],
                                textfont=dict(color="white", size=10), showlegend=False,
                                marker=dict(size=26 + 2 * use, color=SERIES[0], line=dict(color="white", width=2)),
                                customdata=use, hovertemplate="%{text}: %{customdata} plots<extra></extra>"),
                     row=1, col=k + 1)
        f2.update_xaxes(visible=False, row=1, col=k + 1)
        f2.update_yaxes(visible=False, scaleanchor=f"x{k + 1 if k else ''}", row=1, col=k + 1)
    f2.update_layout(title="Crossing networks (hover an edge to see where it is planted)", height=420)
    figs.append(f2)

    # 3. contrast heatmaps
    worst = scenarios[int(np.argmax(per_scen[names[-1]]))]
    f3 = make_subplots(rows=1, cols=len(names), subplot_titles=names, horizontal_spacing=0.04)
    zmax, zmin = 0, np.inf
    mats = []
    for n in names:
        M = _contrast_var(mm.pev_gcabar(designs[n], p, F, worst))
        np.fill_diagonal(M, np.nan)
        mats.append(M)
        zmax = max(zmax, np.nanmax(M))
        zmin = min(zmin, np.nanmin(M))
    lab = [f"P{i + 1}" for i in range(p)]
    for k, M in enumerate(mats):
        f3.add_trace(go.Heatmap(z=M, x=lab, y=lab, zmin=zmin, zmax=zmax, showscale=k == len(mats) - 1,
                                colorscale=[[i / (len(SEQ) - 1), c] for i, c in enumerate(SEQ)],
                                hovertemplate="%{y} vs %{x}: %{z:.3f}<extra></extra>"), row=1, col=k + 1)
        f3.update_yaxes(autorange="reversed", row=1, col=k + 1)
    f3.update_layout(title=f"Var(ĝᵢ − ĝⱼ) in the worst scenario ({worst.label()})", height=400)
    figs.append(f3)

    for f in figs:
        f.update_layout(template="simple_white", font=dict(family="Inter, Arial", color=INK),
                        paper_bgcolor="white", plot_bgcolor="white", legend=dict(orientation="h", y=-0.25))

    head = "".join(f"<th>{h}</th>" for h in ["Design", "Crosses", "Plots per env", "Φ naive", "Φ mean", "Φ worst", "Gain vs KC"])
    body = "".join(
        f"<tr><td>{r['design']}</td><td>{r['crosses']}</td><td>{r['plots_per_env']}</td>"
        f"<td>{r['phi_naive']:.4f}</td><td>{r['phi_mean']:.4f}</td><td><b>{r['phi_worst']:.4f}</b></td>"
        f"<td>{r['gain_vs_KC_%']:.1f}%</td></tr>" for r in rows)
    parts = [f.to_html(full_html=False, include_plotlyjs=True if i == 0 else False) for i, f in enumerate(figs)]
    html = f"""<!doctype html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>MetaMate Results</title>
<style>body{{font-family:Inter,Arial,sans-serif;max-width:1100px;margin:0 auto;padding:16px;color:#191919;background:#fff}}
table{{border-collapse:collapse;width:100%;font-size:14px}}th,td{{padding:6px 8px;border-bottom:1px solid #e6e6e6;text-align:right}}
th:first-child,td:first-child{{text-align:left}}.note{{color:#666;font-size:14px}}a{{color:#1b64be}}</style></head><body>
<h1>MetaMate worked example</h1>
<p class="note">8 parents · 3 farms · 24 plots · ≤ 12 crosses. Farm C residual variance uncertain in [1, 6];
genetic correlation between farms uncertain in [0.1, 0.9]. Φ = mean prediction-error variance of all 28 GCA contrasts.
<a href="index.html">Open the interactive design explorer →</a></p>
<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>
{''.join(parts)}
</body></html>"""
    Path(path).write_text(html)


def fig_unknown_variance(rows, truths, designs, analyses, stem):
    """Known-variance vs REML: contrast RMSE (left) and 95% interval coverage (right)."""
    plt, _ = _mpl()
    fig, axes = plt.subplots(len(truths), 2, figsize=(12, 3.2 * len(truths) + 0.8), squeeze=False)
    y = np.arange(len(designs))[::-1]
    known_col = "#9a9a9a"
    for t_i, tname in enumerate(truths):
        sub = [r for r in rows if r["truth"] == tname]
        get = lambda d, a, k: next(r[k] for r in sub if r["design"] == d and r["analysis"] == a)  # noqa: E731
        for c_i, (k_known, k_reml, xlabel) in enumerate([
                ("rmse_known", "rmse_reml", "RMSE of GCA contrasts (lower is better)"),
                ("coverage_known", "coverage_reml", "coverage of 95% intervals (target 0.95)")]):
            ax = axes[t_i, c_i]
            for a_i, a in enumerate(analyses):
                off = (a_i - 0.5) * 0.22
                kv = np.array([get(d, a, k_known) for d in designs])
                rv = np.array([get(d, a, k_reml) for d in designs])
                if a_i == 0:
                    ax.scatter(kv, y, s=70, color=known_col, edgecolors=SURF, linewidths=1.5, zorder=3,
                               label="variances known (design criterion)")
                for yy, k0, r0 in zip(y + off, kv, rv):
                    ax.plot([k0, r0], [yy, yy], color=SERIES[a_i], lw=1.4, alpha=0.6, zorder=2)
                ax.scatter(rv, y + off, s=70, color=SERIES[a_i], edgecolors=SURF, linewidths=1.5, zorder=4,
                           label=a)
            if c_i == 1:
                ax.axvline(0.95, color=INK2, lw=1, ls="--")
                ax.set_yticks(y, [""] * len(designs))
            else:
                ax.set_yticks(y, designs)
            ax.grid(axis="y", visible=False)
            ax.set_xlabel(xlabel)
            ax.set_title(tname if c_i == 0 else "", loc="left")
    h, l = axes[0, 0].get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=3, bbox_to_anchor=(0.5, 1.02))
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    _save(fig, stem)
    plt.close(fig)
