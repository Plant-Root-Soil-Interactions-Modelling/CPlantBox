"""
Figures of the Morris sensitivity analysis for the paper (PDF with editable text + PNG 300 dpi). Only reads finished results.

    sbatch sa_run.sbatch plot_paper.py      -> results/plots/paper/fig_*.{pdf,png}

Reads design_morris.csv, outputs_morris.csv, pooled_morris.csv and morris_steps_indices.csv (analyze_morris_steps.py: run it
first, and again after evaluate_pooled.py). Figures:
  fig_matrix     which parameter moves which output, and in which direction
  fig_ranking    mu* with 95 % CI and noise threshold for the main outputs
  fig_musigma    mu* against sigma: nonlinear effects / interactions
  fig_time       relative mu* against the time after t*, all hyphae
  fig_response   mean output per level of the most important parameters
  fig_ana_theory alpha of all design points against the mean-field estimate 2 distTH ana / dt, all hyphae
Runners only (needs evaluate_runner.py, as fig_ana_theory):
  fig_time_runner        as fig_time, quantities of the runners
  fig_ana_theory_runner  as fig_ana_theory, alpha of the runner tips per runner length; the estimate contains rho_all / rho_RH,
                         because a runner tip can fuse with any hypha
  fig_rates_threshold    ranking for alpha and beta with the threshold of ENCOUNTER_MIN_TIPS growing runner tips per ring and
                         without it (more design points defined)
plots/paper_all_rings/   fig_matrix, fig_ranking, fig_musigma, fig_response with alpha and beta WITHOUT the threshold; the other
                         outputs are unchanged

mu*_rel is relative to the largest mu* above the noise of the output. n: number of elementary effects behind an index (column
labels of fig_matrix, in brackets in fig_ranking); alpha and beta rest on few, because failed steps drop out.
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

import analyze_morris as am
import analyze_morris_steps as ams
import config

OUT = config.RESULTS_DIR / "plots" / "paper"
INK, INK2, GRID = am.INK, am.INK2, am.GRID
T_END = float(max(config.SNAPSHOT_HOURS))
WIDTH = 7.1                 # [in] two-column width
MIN_EE = 10                 # outputs whose indices rest on fewer elementary effects are listed in the printout

FACTOR_LABEL = {
    "R_v": "tip speed $v$", "R_hlt": "lifetime", "R_lmax": "max. length", "R_ln": "branch spacing $l_n$",
    "R_theta": "branching angle", "R_tropismN": "tropism strength", "R_succ_BAS": "BAS share of laterals", "R_a": "radius",
    "B_v": "tip speed $v$", "B_b": "tip splitting rate", "B_hlt": "lifetime", "B_theta": "branching angle",
    "B_tropismN": "tropism strength", "B_a": "radius", "B_lmax": "max. length",
    "ana": "fusion probability $p_{ana}$", "distTH": "capture distance $dist_{TH}$", "ana_L_scale": "min. path length",
    "v_cv": "CV of tip speed", "cv_scale": "CV of other parameters"}
UM = ("distTH", "R_a", "B_a")       # stored in cm, shown in µm
UNIT = {"distTH": " (µm)", "a": " (µm)", "v": " (cm d$^{-1}$)", "theta": " (°)", "lmax": " (cm)", "ln": " (cm)", "hlt": " (d)",
        "b": " (d$^{-1}$)", "ana_L_scale": " (× derived)"}
GROUPS = ["runner", "bas", "shared"]
SHORT = {"runner": "R: ", "bas": "B: ", "shared": ""}

# output: (label, unit, time [h])
MAIN = {
    "alpha": ("anastomosis rate α", "µm h$^{-1}$", T_END),
    "beta": ("branching rate β", "h$^{-1}$", T_END),
    "bas_share_image": ("BAS share", "–", 60.0),
    "K1": ("saturation density $K_1$", "µm mm$^{-2}$", T_END),
    "K2": ("tip density peak $K_2$", "mm$^{-2}$", T_END),
    "front_velocity": ("front velocity", "mm d$^{-1}$", T_END),
    "L_RH_image": ("runner length $L_{RH}$", "mm", 60.0),
    "root_efficiency_rel": ("root efficiency", "–", 60.0),
    "global_efficiency_rel": ("global efficiency", "–", 60.0),
    "cost_rel": ("cost", "–", 60.0),
}
RANKING = ["alpha", "beta", "bas_share_image", "K1", "front_velocity", "L_RH_image"]
RESPONSE = ["alpha", "beta", "bas_share_image", "L_RH_image"]
TIME = {"total_length": "total length", "active_tips": "growing tips", "anastomoses": "anastomoses",
        "spread_r90": "colony radius $r_{90}$"}
TIME_RUNNER = {"runner_length": "runner length", "runner_tips": "runner tips", "runner_anastomoses": "runner fusions",
               "runner_r90": "runner radius $r_{90}$"}


def group(n):
    return am.GROUP[n]


def name(n):
    return SHORT.get(group(n), "") + FACTOR_LABEL.get(n, n)


def factors(d):
    """Factors without the control, grouped, within a group by their largest relative mu* above noise."""
    d = d[d.role != "control"]
    imp = d.mu_star_rel.where(~d.in_noise.astype(bool), 0).groupby(d.factor).max()
    return [n for g in GROUPS for n in imp.sort_values(ascending=False).index if group(n) == g]


def normalise(ind):
    """mu*_rel relative to the largest mu* ABOVE the noise per output and time. The largest of all can be a factor within noise that
    rests on a few elementary effects (m5: R_succ_BAS for alpha, n = 3) and would shrink all others."""
    ok = ind.mu_star.where(~ind.in_noise.astype(bool) & (ind.role != "control"))
    keys = [ind.time, ind.output]
    ref = ok.groupby(keys).transform("max").fillna(ind.mu_star.groupby(keys).transform("max")).replace(0, np.nan)
    return ind.assign(ref=ref, mu_star_rel=ind.mu_star / ref)


def n_range(d):
    d = d[d.role != "control"]
    lo, hi = d.n_ee.min(), d.n_ee.max()
    return f"n = {lo:.0f}" if lo == hi else f"n = {lo:.0f}–{hi:.0f}"


def at(ind, o):
    t = MAIN[o][2]
    return ind[(ind.output == o) & (ind.time == t) & np.isfinite(ind.mu_star)].set_index("factor")


def save(fig, n):
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{n}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"-> {OUT / n}.pdf/.png", flush=True)


def clean(ax, grid=None):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#b5b3ad")
    ax.tick_params(colors=INK2, length=2)
    if grid:
        ax.grid(axis=grid, color=GRID, lw=0.5)
        ax.set_axisbelow(True)


def letter(ax, i, text=""):
    ax.set_title(f"$\\bf{{{chr(97 + i)}}}$  {text}", loc="left", fontsize=8.5, color=INK)


def group_handles(kind):
    lab = {"runner": "runner (R)", "bas": "BAS (B)", "shared": "both"}
    if kind == "bar":
        return [Patch(color=am.COLORS[g], label=lab[g]) for g in GROUPS]
    return [Line2D([], [], ls="", marker=am.MARKERS[g], color=am.COLORS[g], label=lab[g]) for g in GROUPS]


def heat(ax, M, cmap, lo, hi):
    im = ax.imshow(M, cmap=cmap, vmin=lo, vmax=hi, aspect="auto")
    ax.set_xticks(np.arange(M.shape[1] + 1) - 0.5, minor=True)
    ax.set_yticks(np.arange(M.shape[0] + 1) - 0.5, minor=True)
    ax.grid(which="minor", color="white", lw=1.2)
    ax.tick_params(which="both", length=0, colors=INK)
    for s in ax.spines.values():
        s.set_visible(False)
    return im


def group_lines(ax, order):
    for i in range(1, len(order)):
        if group(order[i]) != group(order[i - 1]):
            ax.axhline(i - 0.5, color=INK2, lw=0.8)


def fig_matrix(ind):
    outs = [o for o in MAIN if len(at(ind, o))]
    order = factors(pd.concat([at(ind, o).reset_index() for o in outs]))
    M = np.full((len(order), len(outs)), np.nan)
    marks = []
    for j, o in enumerate(outs):
        d = at(ind, o)
        for i, n in enumerate(order):
            if n not in d.index:
                marks.append((j, i, "n/a"))
                continue
            r = d.loc[n]
            if r.in_noise:
                marks.append((j, i, "·"))
                continue
            M[i, j] = np.sign(r.mu) * r.mu_star_rel
            if abs(r.mu) < 0.5 * r.mu_star:     # the sign changes over the factor space
                marks.append((j, i, "±"))
    cmap = LinearSegmentedColormap.from_list("div", ["#184f95", "#6da7ec", "#f0efec", "#f3a07c", "#b5401a"])
    fig, ax = plt.subplots(figsize=(WIDTH, 0.2 * len(order) + 1.5))
    im = heat(ax, M, cmap, -1, 1)
    for x, y, s in marks:
        dark = np.isfinite(M[y, x]) and abs(M[y, x]) > 0.7
        ax.text(x, y, s, ha="center", va="center", fontsize=5 if s == "n/a" else 7.5, color="white" if dark else INK2)
    group_lines(ax, order)
    ax.set_xticks(range(len(outs)), [f"{MAIN[o][0]}\n({MAIN[o][2]:g} h, {n_range(at(ind, o))})" for o in outs], rotation=45, ha="right",
                  rotation_mode="anchor", fontsize=7)
    ax.set_yticks(range(len(order)), [name(n) for n in order], fontsize=7.5)
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02, ticks=[-1, -0.5, 0, 0.5, 1])
    cb.set_label("signed μ* / largest μ* above noise\n(negative: output decreases with the parameter)", fontsize=7)
    cb.outline.set_visible(False)
    save(fig, "fig_matrix")


def rank_panel(ax, d, o):
    y = np.arange(len(d))
    ax.barh(y, d.mu_star, height=0.62, color=[matplotlib.colors.to_rgba(am.COLORS[group(n)], 0.3 if d.in_noise[n] else 1)
                                               for n in d.index])
    ax.errorbar(d.mu_star, y, xerr=[d.mu_star - d.mu_star_lo, d.mu_star_hi - d.mu_star], fmt="none", ecolor=INK,
                elinewidth=0.7, capsize=1.5)
    ax.scatter(d.noise_threshold, y, marker="|", s=55, color=INK, lw=1.4, zorder=4)
    ax.set_yticks(y, [name(n).replace(" $p_{ana}$", "").replace(" $dist_{TH}$", "") + f" ({d.n_ee[n]:.0f})" for n in d.index], fontsize=6.5)
    ax.set_xlim(left=0)
    ax.set_xlabel(f"μ* ({MAIN[o][1]})" if MAIN[o][1] != "–" else "μ*", fontsize=7)


def fig_ranking(ind, n_top=8):
    outs = [o for o in RANKING if len(at(ind, o))]
    nr = int(np.ceil(len(outs) / 3))
    fig, axes = plt.subplots(nr, 3, figsize=(WIDTH, 2.15 * nr + 0.3), squeeze=False)
    for i, ax in enumerate(axes.flat):
        if i >= len(outs):
            ax.set_visible(False)
            continue
        o = outs[i]
        d = at(ind, o)
        d = d[d.role != "control"].nlargest(n_top, "mu_star").iloc[::-1]
        rank_panel(ax, d, o)
        letter(ax, i, MAIN[o][0])
        clean(ax, "x")
    fig.tight_layout(rect=(0, 0.05, 1, 1), w_pad=0.8)
    fig.legend(handles=group_handles("bar") + [Line2D([], [], ls="", marker="|", ms=8, mew=1.4, color=INK, label="noise threshold (95 %)"),
                                               Patch(color=INK2, alpha=0.3, label="faint: within noise")],
               loc="lower center", ncol=5, frameon=False, fontsize=7.5)
    save(fig, "fig_ranking")


def place_labels(fig, ax, xs, ys, labels):
    """Labels with a leader line at the nearest position that covers no point, no other label and not the frame,
    and whose line crosses no label."""
    from matplotlib.transforms import Bbox
    rnd = fig.canvas.get_renderer()
    pt = fig.dpi / 72
    P = ax.transData.transform(np.c_[xs, ys])
    blocked = [Bbox.from_bounds(x - 3.5 * pt, y - 3.5 * pt, 7 * pt, 7 * pt) for x, y in P]
    frame = ax.get_window_extent(rnd)
    boxes, lines = [], []           # labels and leader lines (sampled points) placed so far
    cand = sorted(((dx, dy) for dx in range(-110, 111, 5) for dy in range(-90, 91, 5) if abs(dy) >= 5 or abs(dx) >= 5),
                  key=lambda c: np.hypot(c[0], 1.3 * c[1]))
    for text, x, y in labels:
        a = ax.annotate(text, (x, y), xytext=(0, 0), textcoords="offset points", ha="center", va="center", fontsize=6, color=INK,
                        arrowprops=dict(arrowstyle="-", color=INK2, lw=0.5, shrinkA=0, shrinkB=2.5), zorder=5)
        e = matplotlib.text.Text.get_window_extent(a, rnd)      # text only, without the line
        w, h = e.width + 2 * pt, e.height + 1.5 * pt
        cx, cy = ax.transData.transform((x, y))
        for dx, dy in cand:
            box = Bbox.from_bounds(cx + dx * pt - w / 2, cy + dy * pt - h / 2, w, h)
            if box.x0 > frame.x0 and box.x1 < frame.x1 and box.y0 > frame.y0 and box.y1 < frame.y1 \
                    and not any(box.overlaps(q) for q in blocked):
                line = np.c_[np.linspace(cx, cx + dx * pt, 40), np.linspace(cy, cy + dy * pt, 40)]
                if any(q.count_contains(line) for q in boxes) or any(box.count_contains(q) for q in lines):
                    continue
                a.set_position((dx, dy))
                blocked.append(box); boxes.append(box); lines.append(line)
                break
        else:
            a.remove()
            print(f"  fig_musigma, {ax.get_title(loc='left').split('$  ')[-1]}: no room for the label '{text}' (mu* {x:.2f}, sigma {y:.2f})")


def fig_musigma(ind, n_label=4):
    outs = [o for o in RANKING if len(at(ind, o))]
    todo = []
    nr = int(np.ceil(len(outs) / 3))
    fig, axes = plt.subplots(nr, 3, figsize=(WIDTH, 2.3 * nr + 0.3), squeeze=False)
    for i, ax in enumerate(axes.flat):
        if i >= len(outs):
            ax.set_visible(False)
            continue
        o = outs[i]
        d = at(ind, o)
        d = d[d.role != "control"]
        m = d.ref.iloc[0]                           # both axes relative to the largest mu* above noise
        lim = 1.12 * max(1.0, (d.sigma / m).max(), (d.mu_star / m).max())
        for s in (0.5, 1.0):                        # guide lines sigma / mu*
            ax.plot([0, lim], [0, s * lim], color="#b5b3ad", lw=0.7, ls="-" if s == 1 else ":", zorder=1)
        for n, r in d.iterrows():
            ax.scatter(r.mu_star / m, r.sigma / m, s=26, marker=am.MARKERS[group(n)], zorder=3, edgecolor="white", lw=0.6,
                       color=am.COLORS[group(n)], alpha=0.3 if r.in_noise else 1)
        ax.set(xlim=(0, lim), ylim=(0, lim))
        ax.set_xlabel("μ* / max μ*", fontsize=7); ax.set_ylabel("σ / max μ*", fontsize=7)
        letter(ax, i, MAIN[o][0])
        clean(ax)
        todo.append((ax, d.mu_star.values / m, d.sigma.values / m,
                     [(name(n).split(" $")[0], r.mu_star / m, r.sigma / m)
                      for n, r in d[~d.in_noise].nlargest(n_label, "mu_star").iterrows()]))
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    for args in todo:            # after the layout: positions in pixels are final
        place_labels(fig, *args)
    fig.legend(handles=group_handles("pt") + [Line2D([], [], color="#b5b3ad", label="σ = μ*"),
                                              Line2D([], [], color="#b5b3ad", ls=":", label="σ = 0.5 μ*"),
                                              Line2D([], [], ls="", marker="o", color=INK2, alpha=0.3, label="faint: within noise")],
               loc="lower center", ncol=6, frameon=False, fontsize=7)
    save(fig, "fig_musigma")


def runner_indices(design):
    """Morris indices of runner_morris.csv, elementary effects per step as analyze_morris_steps.compute."""
    k = len(am.NAMES)
    X = np.load(config.RESULTS_DIR / "morris_X.npy").reshape(-1, k + 1, k)
    out = pd.read_csv(config.RESULTS_DIR / "runner_morris.csv").merge(design[["run_id", "traj", "step", "rep"]], on="run_id")
    rows = []
    for key, s in out.groupby(am.KEY):
        Y = np.full((int(design.rep.max()) + 1, X.shape[0], k + 1), np.nan)
        Y[s.rep.values, s.traj.values, s.step.values] = s.value.values
        res = ams.indices(*ams.per_run_ee(X, Y), config.BASE_SEED)
        rows.append(pd.DataFrame({**dict(zip(am.KEY, key)), "factor": am.NAMES, "role": [am.ROLE[n] for n in am.NAMES], **res}))
    ind = pd.concat(rows, ignore_index=True)
    ind["in_noise"] = ~(ind.mu_star > ind.noise_threshold)
    ind.to_csv(config.RESULTS_DIR / "runner_morris_indices.csv", index=False)
    return normalise(ind)


def rate_indices(design, min_tips):
    """Indices of alpha and beta from runner_rates_morris.csv (evaluate_runner.py), as the pooled outputs in analyze_morris_steps."""
    k = len(am.NAMES)
    X = np.load(config.RESULTS_DIR / "morris_X.npy").reshape(-1, k + 1, k)
    fi, dx = ams._step_order(X)
    rt = pd.read_csv(config.RESULTS_DIR / "runner_rates_morris.csv")
    rows = []
    for o, s in rt[rt.min_tips == min_tips].groupby("output"):
        Y, SE = np.full(X.shape[:2], np.nan), np.full(X.shape[:2], np.nan)
        Y[s.traj.values, s.step.values] = s.value.values
        SE[s.traj.values, s.step.values] = s.se.values
        se = ams._to_factor_order(np.sqrt(SE[:, 1:] ** 2 + SE[:, :-1] ** 2) / dx, fi)
        res = ams.indices(am._elementary_effects(X, Y), se, config.BASE_SEED)
        rows.append(pd.DataFrame({"time": T_END, "region": "all", "output": o, "factor": am.NAMES,
                                  "role": [am.ROLE[n] for n in am.NAMES], "kind": "pooled", **res}))
    ind = pd.concat(rows, ignore_index=True)
    ind["in_noise"] = ~(ind.mu_star > ind.noise_threshold)
    return normalise(ind)


def fig_rates_threshold(with_thr, without, n_top=8):
    fig, axes = plt.subplots(2, 2, figsize=(WIDTH * 0.85, 4.9), squeeze=False)
    print(f"\nalpha and beta with / without the threshold of {config.ENCOUNTER_MIN_TIPS} growing runner tips per ring and hour:")
    for i, o in enumerate(("alpha", "beta")):
        ds = [at(x, o) for x in (with_thr, without)]
        ds = [d[d.role != "control"] for d in ds]
        for j, d in enumerate(ds):
            rank_panel(axes[i, j], d.nlargest(n_top, "mu_star").iloc[::-1], o)
            letter(axes[i, j], 2 * i + j, MAIN[o][0] + (", all rings" if j else f", ≥ {config.ENCOUNTER_MIN_TIPS} tips per ring"))
            clean(axes[i, j], "x")
        both = pd.DataFrame({"a": ds[0].mu_star, "b": ds[1].mu_star}).dropna()
        print(f"  {o}: EEs per factor (median) {ds[0].n_ee.median():.0f} / {ds[1].n_ee.median():.0f}, "
              f"Spearman of mu* {both.a.rank().corr(both.b.rank()):.2f} over {len(both)} factors")
        for lab, d in zip(("with", "without"), ds):
            t = d[~d.in_noise.astype(bool)].nlargest(6, "mu_star")
            print(f"    above noise, {lab:>7}: " + (", ".join(f"{n} {r.mu_star_rel:.2f} (n={r.n_ee:.0f})" for n, r in t.iterrows()) or "none"))
    fig.tight_layout(rect=(0, 0.06, 1, 1), w_pad=0.8)
    fig.legend(handles=group_handles("bar") + [Line2D([], [], ls="", marker="|", ms=8, mew=1.4, color=INK, label="noise threshold (95 %)"),
                                               Patch(color=INK2, alpha=0.3, label="faint: within noise")],
               loc="lower center", ncol=3, frameon=False, fontsize=7.5)
    save(fig, "fig_rates_threshold")


def fig_time(ind, labels=TIME, fname="fig_time"):
    outs = [o for o in labels if (ind.output == o).any()]
    d = ind[ind.output.isin(outs) & (ind.role != "control")]
    order = factors(d)
    order = [n for n in order if (d[(d.factor == n) & ~d.in_noise].mu_star_rel >= 0.1).any()]   # visible somewhere
    cmap = LinearSegmentedColormap.from_list("seq", am.SEQ)
    fig, axes = plt.subplots(1, len(outs), figsize=(WIDTH, 0.2 * len(order) + 1.0), sharey=True, squeeze=False)
    for i, (ax, o) in enumerate(zip(axes[0], outs)):
        p = d[d.output == o]
        val = p.pivot(index="factor", columns="time", values="mu_star_rel").reindex(order)
        noise = p.pivot(index="factor", columns="time", values="in_noise").reindex(order)
        im = heat(ax, val.where(noise == False).values.astype(float), cmap, 0, 1)   # noqa: E712 (nan = no index)
        for yy, xx in zip(*np.where((noise == True).values)):                       # noqa: E712
            ax.text(xx, yy, "·", ha="center", va="center", fontsize=7, color=INK2)
        ax.set_xticks(range(val.shape[1]), [f"{t:g}" for t in val.columns], fontsize=6.5)
        ax.set_xlabel("time after $t^*$ (h)", fontsize=7)
        ax.set_yticks(range(len(order)), [name(n) for n in order], fontsize=7)
        group_lines(ax, order)
        letter(ax, i, labels[o])
    cb = fig.colorbar(im, ax=list(axes[0]), fraction=0.02, pad=0.015)
    cb.set_label("μ* / max μ*", fontsize=7)
    cb.outline.set_visible(False)
    save(fig, fname)


def design_values(design, out, pooled):
    """One value per design point (traj, step) and main output: pooled, else the mean over the replicates."""
    cols = {}
    for o, (_, _, t) in MAIN.items():
        if o in config.POOLED_OUTPUTS:
            s = pooled[(pooled.output == o) & (pooled.time == t)].set_index(["traj", "step"]).value
        else:
            s = out[(out.output == o) & (out.time == t)].groupby(["traj", "step"]).value.mean()
        if s.notna().sum() > 10:
            cols[o] = s
    pts = design.drop_duplicates(["traj", "step"]).set_index(["traj", "step"])
    return pts.join(pd.DataFrame(cols))


def fig_response(ind, pts, n_fac=4):
    """Mean ± SE over the design points at each level. The other factors vary (about balanced), so this is a main effect; undefined
    points are left out."""
    outs = [o for o in RESPONSE if o in pts and len(at(ind, o))]
    fig, axes = plt.subplots(len(outs), n_fac, figsize=(WIDTH, 1.55 * len(outs) + 0.2), sharey="row", squeeze=False)
    logf = {f.name: f.log for f in am.FACTORS}
    for i, o in enumerate(outs):
        d = at(ind, o)
        top = d[(d.role != "control") & ~d.in_noise].nlargest(n_fac, "mu_star").index
        for ax in axes[i, len(top):]:
            ax.set_visible(False)
        for j, n in enumerate(top):
            ax = axes[i, j]
            level = (pts[f"u_{n}"] * (config.MORRIS_LEVELS - 1)).round()
            g = pts.assign(level=level)[["level", n, o]].dropna().groupby("level").agg(x=(n, "first"), y=(o, "mean"),
                                                                                        sd=(o, "std"), c=(o, "count"))
            x = np.degrees(g.x) if n.endswith("theta") else (g.x * 1e4 if n in UM else g.x)
            ax.errorbar(x, g.y, yerr=g.sd / np.sqrt(g.c), color=am.COLORS[group(n)], marker=am.MARKERS[group(n)], ms=4, lw=1.5,
                        elinewidth=0.9)
            if logf[n]:
                ax.set_xscale("log")
                ax.set_xticks(x, [f"{v:.3g}" if v < 100 else f"{v:.0f}" for v in x])
                ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
            ax.set_xlabel(name(n) + UNIT.get(n[2:] if n[:2] in ("R_", "B_") else n, ""), fontsize=6.5)
            ax.tick_params(labelsize=6.5)
            clean(ax, "y")
        axes[i, 0].set_ylabel(MAIN[o][0] + (f"\n({MAIN[o][1]})" if MAIN[o][1] != "–" else ""), fontsize=7)
        axes[i, 0].set_title(f"$\\bf{{{chr(97 + i)}}}$", loc="left", fontsize=8.5)
        lo, hi = axes[i, 0].get_ylim()
        axes[i, 0].set_ylim(min(lo, 0), hi)
    fig.tight_layout(rect=(0, 0.035, 1, 1), h_pad=0.6)
    fig.legend(handles=group_handles("pt"), loc="lower center", ncol=3, frameon=False, fontsize=7.5)
    save(fig, "fig_response")


def fig_ana_theory(pts, runner=False):
    """Mean-field estimate: a tip fuses per step with ana (1 - exp(-2 distTH rho)) ≈ 2 ana distTH rho, so alpha ≈ 2 ana distTH / dt.
    runner: alpha = fusions of runner tips per RUNNER length density, but they meet all hyphae: estimate * rho_all / rho_RH."""
    fname = "fig_ana_theory" + ("_runner" if runner else "")
    d = pts.assign(alpha=pts.alpha_runner if runner else pts.alpha_total, f=pts.rho_ratio if runner else 1.)
    d = d[["ana", "distTH", "alpha", "f"]].dropna()
    d = d[d.alpha > 0]
    if len(d) < 10:
        print(f"{fname}: too few design points with alpha, skipped")
        return
    dt = 24 / config.STEPS_PER_DAY
    d["theory"] = 2 * d.ana * d.distTH * 1e4 / dt * d.f      # [µm/h]
    d["um"] = (d.distTH * 1e4).round(1)
    levels = sorted(d.um.unique())
    cols = ["#9ec5f4", "#3987e5", "#184f95", "#0b2545"]
    fig, axes = plt.subplots(1, 2, figsize=(WIDTH, 3.0))
    lo, hi = min(d.theory.min(), d.alpha.min()) * 0.7, max(d.theory.max(), d.alpha.max()) * 1.4
    for k, u in enumerate(levels):
        s = d[d.um == u]
        c = cols[min(k, len(cols) - 1)]
        axes[0].scatter(s.theory, s.alpha, s=16, color=c, marker="osD^"[k % 4], edgecolor="white", lw=0.4, label=f"{u:.0f} µm", zorder=3)
        g = (s.alpha / s.theory).groupby(s.ana.round(3)).agg(["median", lambda v: v.quantile(0.25), lambda v: v.quantile(0.75)])
        axes[1].errorbar(g.index, g.iloc[:, 0], yerr=[g.iloc[:, 0] - g.iloc[:, 1], g.iloc[:, 2] - g.iloc[:, 0]], color=c,
                         marker="osD^"[k % 4], ms=4, lw=1.5, elinewidth=0.8)
    axes[0].plot([lo, hi], [lo, hi], color=INK2, lw=0.9)
    axes[0].set(xscale="log", yscale="log", xlim=(lo, hi), ylim=(lo, hi))
    axes[0].set_xlabel("2 $dist_{TH}$ $p_{ana}$ / Δt" + (" · $ρ_{all}$ / $ρ_{RH}$" if runner else "") + "  (µm h$^{-1}$)", fontsize=7.5)
    sym = "$α_{RH}$" if runner else "$α_{all}$"
    axes[0].set_ylabel(f"simulated {sym} (µm h$^{{-1}}$)", fontsize=7.5)
    axes[0].legend(title="$dist_{TH}$", title_fontsize=7, fontsize=7, frameon=False, loc="upper left")
    letter(axes[0], 0, "all design points (line: 1:1)")
    axes[1].axhline(1, color=INK2, lw=0.9)
    axes[1].set_yscale("log")
    lo, hi = axes[1].get_ylim()
    ticks = [v for v in (0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10) if lo <= v <= hi]
    axes[1].set_yticks(ticks, [f"{v:g}" for v in ticks])
    axes[1].yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    axes[1].set_xlabel("fusion probability $p_{ana}$", fontsize=7.5)
    axes[1].set_ylabel(f"simulated {sym} / estimate", fontsize=7.5)
    letter(axes[1], 1, "ratio to the estimate (median, quartiles)")
    for ax in axes:
        clean(ax)
    fig.tight_layout()
    save(fig, fname)
    ratio = d.alpha / d.theory
    if runner:
        print(f"  rho_all / rho_RH: median {d.f.median():.2f} (quartiles {d.f.quantile(0.25):.2f}-{d.f.quantile(0.75):.2f})")
    print("  simulated alpha / estimate, median per distTH: "
          + ", ".join(f"{u:.0f} µm {ratio[d.um == u].median():.2f} (n={int((d.um == u).sum())})" for u in levels))


def main():
    global OUT
    R = config.RESULTS_DIR
    idx, pool = R / "morris_steps_indices.csv", R / "pooled_morris.csv"
    for p in (idx, pool, R / "design_morris.csv", R / "outputs_morris.csv"):
        if not p.exists():
            raise SystemExit(f"{p} missing" + (" -> run analyze_morris_steps.py first" if p == idx else ""))
    if idx.stat().st_mtime < pool.stat().st_mtime:
        raise SystemExit(f"{idx.name} is older than {pool.name}: run analyze_morris_steps.py again")
    OUT.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.size": 7.5, "pdf.fonttype": 42, "ps.fonttype": 42, "axes.labelcolor": INK, "text.color": INK,
                         "xtick.labelsize": 7, "ytick.labelsize": 7})
    am.setup("morris")
    ind = pd.read_csv(idx)
    ind = normalise(ind[ind.region == "all"])
    design = pd.read_csv(R / "design_morris.csv")
    out = pd.read_csv(R / "outputs_morris.csv").merge(design[["run_id", "traj", "step"]], on="run_id")
    pts = design_values(design, out, pd.read_csv(pool))

    print("Output, time, elementary effects per factor (min, median), defined design points:")
    for o in MAIN:
        d = at(ind, o)
        if len(d):
            thin = [n for n in d.index if d.n_ee[n] < MIN_EE]
            print(f"  {o:>22} {MAIN[o][2]:4g} h: {d.n_ee.min():.0f}, {d.n_ee.median():.0f}; {pts[o].notna().sum() if o in pts else 0} of {len(pts)}"
                  + (f"; fewer than {MIN_EE} EEs: {', '.join(thin)}" if thin else ""))
        else:
            print(f"  {o:>22} {MAIN[o][2]:4g} h: no index, left out")
    print("Ranges in this design: " + ", ".join(f"{f.name} {design[f.name].min():.3g}-{design[f.name].max():.3g}" for f in am.FACTORS))
    fig_matrix(ind)
    fig_ranking(ind)
    fig_musigma(ind)
    fig_time(ind)
    fig_response(ind, pts)
    if not (R / "runner_morris.csv").exists() or not (R / "runner_alpha_morris.csv").exists():
        print("runner_morris.csv or runner_alpha_morris.csv missing (evaluate_runner.py): fig_time_runner, fig_ana_theory and "
              "fig_ana_theory_runner skipped")
        return
    fig_time(runner_indices(design), TIME_RUNNER, "fig_time_runner")
    ra = pd.read_csv(R / "runner_alpha_morris.csv").set_index(["traj", "step"])[["alpha_total", "alpha_runner", "rho_ratio"]]
    pts = pts.join(ra)
    fig_ana_theory(pts)
    fig_ana_theory(pts, runner=True)
    # alpha in pooled_morris.csv must be the runner alpha; before 2026-12-09 it used the length density of all hyphae
    dev = (pts.alpha / pts.alpha_runner - 1).abs().median() if "alpha" in pts else 0
    if dev > 0.01:
        print(f"\nWARNING: alpha in {pool.name} differs from the runner alpha (median {dev:.0%}): the file is from before the change to "
              "the runner length density.\nalpha, K1 and front velocity in fig_matrix, fig_ranking, fig_musigma and fig_response are "
              "outdated: run evaluate_pooled.py, analyze_morris_steps.py and plot_paper.py again.")
    if not (R / "runner_rates_morris.csv").exists():
        print("runner_rates_morris.csv missing (evaluate_runner.py): comparison of alpha and beta without threshold skipped")
        return
    free = rate_indices(design, 0)
    fig_rates_threshold(rate_indices(design, config.ENCOUNTER_MIN_TIPS), free)
    OUT = R / "plots" / "paper_all_rings"
    OUT.mkdir(parents=True, exist_ok=True)
    rt = pd.read_csv(R / "runner_rates_morris.csv")
    rt = rt[rt.min_tips == 0].pivot(index=["traj", "step"], columns="output", values="value")
    ind0 = pd.concat([ind[~ind.output.isin(rt.columns)], free], ignore_index=True)
    pts0 = pts.drop(columns=[c for c in rt.columns if c in pts]).join(rt)
    fig_matrix(ind0); fig_ranking(ind0); fig_musigma(ind0); fig_response(ind0, pts0)


if __name__ == "__main__":
    main()
