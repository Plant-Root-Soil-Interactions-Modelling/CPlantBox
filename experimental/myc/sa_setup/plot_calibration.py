"""
Calibration results for the paper, from runs that already exist (no simulation):

    python plot_calibration.py                    # all ridge points with evals.csv
    python plot_calibration.py --profile 0.012    # only these ridge points (distTH in cm)

1. Threshold check (all ridge points with evals.csv): alpha and beta of the runners at the best point of each profile, with the
   threshold of the calibration (rings and hours with >= ENCOUNTER_MIN_TIPS growing runner tips) and without it (all rings), over
   the 60 h calibration runs and, where they exist, the 120 h validation runs (windows 0-60 h and 0-120 h).
   -> calibration/ridge/threshold_check.{txt,csv}
2. Figures of every profile point, from the longest runs at its best point (the 120 h validation runs where
   calibrate.py --profile VALUE --validate 120 was run, else the 60 h calibration runs):
   fig_cal_summary   model / paper for targets and validation outputs, windows 0-60 h and 0-120 h (validate_<h>h.csv; for
                     the calibration runs the same table is computed here and cached in summary_<h>h.csv)
   fig_cal_wave      runner length density and runner tip density per ring over time (mean over the seeds), arrival of the
                     length wave t_n against the ring radius with the front velocity
   fig_cal_rates     alpha(t) and beta(t) of the runners in 6 h bins, pooled over the seeds, with and without threshold
   fig_cal_image     image graph quantities at 20, 40, 60 h against the paper
   -> calibration/ridge/plots/profile_distTH_<v>um/
3. fig_cal_ridge: all ridge points side by side (calibration runs, 0-60 h): calibrated parameters, targets and validation
   outputs against distTH.  -> calibration/ridge/plots/
"""
import argparse
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker

import calibrate as cal
import config
import evaluate as ev
import evaluate_runner as er
import model_hook
import plot_paper as pp

DEFAULT_PROFILE = 0.012
BIN_H = 6
N_BOOT = 500
RUNNER_C, BAS_C = pp.am.COLORS["runner"], pp.am.COLORS["bas"]
INK, INK2 = pp.INK, pp.INK2
TARGET = {t.output: t for t in cal.TARGETS}


# --------------------------------------------------------------------------
# runs of the best point of a profile
# --------------------------------------------------------------------------
def best_point(profile):
    """(row of evals.csv with the lowest cost, xml values) of the profile folder, as calibrate.validate chooses it."""
    cal.set_profile(profile)
    recs = pd.read_csv(cal.CAL_DIR / "evals.csv")
    fcols = [c for c in recs.columns if c.startswith("F_")]
    pts = recs[(recs["kind"] == "point") & recs[fcols].notna().all(axis=1)]
    if not len(pts):
        return None, None
    b = pts.loc[pts["cost"].idxmin()]
    return b, cal.xml_updates([b[p.name] for p in cal.PARAMS])


def run_folders(upd):
    """{hours: [raw.npz of the finished seeds]} of all run folders with these parameter values (calibration and validation)."""
    out = {}
    for d in sorted(cal.RUNS_DIR.iterdir()):
        metas = sorted(d.glob("seed_*/meta.json"))
        if not metas:
            continue
        m = json.loads(metas[0].read_text())
        v = m.get("values", {})
        if set(v) != set(upd) or not all(np.isclose(v[k], upd[k], rtol=1e-6, atol=0) for k in upd):
            continue
        for p in metas:
            m = json.loads(p.read_text())
            if m.get("sim_status") == "ok":
                out.setdefault(int(m["hours"]), []).append(p.parent / m["snapshots"][0])
    return out


# --------------------------------------------------------------------------
# alpha, beta with and without threshold (sums as evaluate_runner.rate_sums)
# --------------------------------------------------------------------------
def rates_boot(sims, rng):
    """{min_tips: (value[alpha, beta], se, share of the runner tip hours used)} pooled over the runs."""
    res = {}
    all_hours = sum(er.rate_sums(s, 0)[3] for s in sims)
    for m in (config.ENCOUNTER_MIN_TIPS, 0):
        S = np.array([er.rate_sums(s, m) for s in sims])
        val = er.ratios(S.sum(0))
        boot = er.ratios(S[rng.integers(0, len(S), (N_BOOT, len(S)))].sum(1))
        se = np.array([np.nanstd(b) for b in boot.T])
        res[m] = (val, se, S[:, 3].sum() / all_hours if all_hours > 0 else np.nan)
    return res


def threshold_check():
    rows = []
    rng = np.random.default_rng(0)
    for v in config.PROFILE_VALUES:
        if not (cal.profile_dir(v) / "evals.csv").exists():
            continue
        b, upd = best_point(v)
        if b is None:
            continue
        for hours, paths in sorted(run_folders(upd).items()):
            raws = [model_hook.load_raw(p) for p in paths]
            for w in sorted({60, hours}):
                if w > hours:
                    continue
                sims = [ev.truncate(r, w) for r in raws]
                for m, (val, se, share) in rates_boot(sims, rng).items():
                    for i, o in enumerate(("alpha", "beta")):
                        t = TARGET[o]
                        rows.append({"distTH_um": v * 1e4, "eval": int(b["eval"]), "run_hours": hours, "window_h": w,
                                     "n_runs": len(sims), "output": o, "min_tips": m, "value": val[i], "se": se[i],
                                     "ratio": val[i] / t.value, "F": t.residual(val[i]), "tip_hours_used": share})
    df = pd.DataFrame(rows)
    if not len(df):
        print("threshold check: no ridge point with evals.csv and finished runs")
        return df
    df.to_csv(cal.RIDGE_DIR / "threshold_check.csv", index=False)
    L = [f"alpha and beta of the runners at the best point of each ridge point: with the threshold of the calibration (>= "
         f"{config.ENCOUNTER_MIN_TIPS} growing runner tips per ring and hour) and without it (all rings).",
         "value ± bootstrap SE (ratio to the target, F: |F| <= 1 within the calibration tolerance); used: share of the runner tip "
         "hours that pass the threshold", ""]
    for (v, h, w), d in df.groupby(["distTH_um", "run_hours", "window_h"]):
        L.append(f"distTH {v:g} µm, {'validation' if h > cal.HOURS else 'calibration'} runs ({h} h, n = {d.n_runs.iloc[0]}), "
                 f"window 0-{w} h:")
        for o in ("alpha", "beta"):
            c = {m: d[(d.output == o) & (d.min_tips == m)].iloc[0] for m in (config.ENCOUNTER_MIN_TIPS, 0)}
            a, z = c[config.ENCOUNTER_MIN_TIPS], c[0]
            L.append(f"  {o:>5}  with: {a.value:.4g} ± {a.se:.2g} ({a.ratio:.2f}, F {a.F:+.2f}, used {a.tip_hours_used:.0%})"
                     f"   all rings: {z.value:.4g} ± {z.se:.2g} ({z.ratio:.2f}, F {z.F:+.2f})   with / all: {a.value / z.value:.2f}")
    txt = "\n".join(L)
    (cal.RIDGE_DIR / "threshold_check.txt").write_text(txt + "\n", encoding="utf-8")
    print(txt + f"\n-> {cal.RIDGE_DIR / 'threshold_check.txt'}, .csv\n", flush=True)
    return df


# --------------------------------------------------------------------------
# figures of one profile point
# --------------------------------------------------------------------------
OUT = None


def save(fig, n):
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{n}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"-> {OUT / n}.pdf/.png", flush=True)


SUMMARY = [  # (output in validate_<h>h.csv, label, target?)
    ("alpha", "anastomosis rate α", True), ("beta", "branching rate β", True), ("bas_share_image@60h", "BAS share (60 h)", True),
    ("K1", "saturation density $K_1$", False), ("K2", "tip density peak $K_2$", False),
    ("front_velocity", "front velocity", False), ("front_tip_speed", "tip speed at the front", False),
    ("L_RH_image@60h", "runner length $L_{RH}$ (60 h)", False), ("root_efficiency_rel@60h", "root efficiency (60 h)", False),
    ("global_efficiency_rel@60h", "global efficiency (60 h)", False), ("cost_rel@60h", "cost (60 h)", False),
    ("branch_angle_rh", "branching angle R", False), ("branch_angle_bas", "branching angle B", False),
    ("persistence_length", "persistence length", False)]


def fig_summary(val, hours):
    rows = [(o, lab, tg) for o, lab, tg in SUMMARY if o in set(val.output)]
    fig, ax = plt.subplots(figsize=(pp.WIDTH * 0.62, 0.21 * len(rows) + 0.7))
    wins = sorted(set(val.window_h[~val.output.str.contains("@")]))
    for i, (o, lab, tg) in enumerate(rows):
        d = val[val.output == o].sort_values("window_h")
        col = RUNNER_C if tg else INK
        if tg:
            t = TARGET[o.split("@")[0]]
            ax.fill_betweenx([i - 0.32, i + 0.32], 1 / (1 + t.tol_eff), 1 + t.tol_eff, color=RUNNER_C, alpha=0.13, lw=0)
        for _, c in d.iterrows():
            if "@" in o:
                st, off = dict(marker="s"), 0.
            elif c.window_h == wins[0] and len(wins) > 1:
                st, off = dict(marker="o", mfc="white"), -0.13
            else:
                st, off = dict(marker="o"), 0.13 if len(wins) > 1 else 0.
            e = c.se / c.paper
            ax.errorbar(c.value / c.paper, i + off, xerr=e if np.isfinite(e) else None, color=col, mec=col, ms=4, lw=0.8,
                        capsize=0, **st)
    ax.axvline(1, color=INK2, lw=0.8)
    ax.set_yticks(range(len(rows)), [lab for _, lab, _ in rows])
    ax.invert_yaxis()
    ax.set_xscale("log")
    ax.set_xticks([0.25, 0.5, 1, 2, 4], ["0.25", "0.5", "1", "2", "4"])
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    lo, hi = ax.get_xlim()
    ax.set_xlim(min(lo, 0.45), max(hi, 2.2))
    ax.set_xlabel("model / experiment")
    pp.clean(ax, "x")
    h = ([plt.Line2D([], [], ls="", marker="o", mfc="white", color=INK, label=f"0–{wins[0]} h")] if len(wins) > 1 else []) + \
        [plt.Line2D([], [], ls="", marker="o", color=INK, label=f"0–{wins[-1]} h"),
         plt.Line2D([], [], ls="", marker="s", color=INK, label="image graph at 60 h"),
         plt.Rectangle((0, 0), 1, 1, color=RUNNER_C, alpha=0.13, label="target ± tolerance")]
    ax.legend(handles=h, frameon=False, fontsize=6.5, loc="upper left", bbox_to_anchor=(1.01, 1))
    ax.set_title(f"distTH {cal.CAL_DIR.name.split('_')[-1][:-2]} µm, {'validation' if hours > cal.HOURS else 'calibration'} runs: "
                 "targets (purple) and validation (black, not fitted)", loc="left", fontsize=8, color=INK)
    save(fig, "fig_cal_summary")


def mean_matrix(raws, key, per_area=False):
    """Mean over the runs of raw[key] (rings × times), on the common time columns."""
    n = min(r[key].shape[1] for r in raws)
    M = [r[key][:, :n] / (np.asarray(r["area"]).reshape(-1, 1) if per_area else 1) for r in raws]
    return np.mean(M, 0), raws[0]["times"][:n] * 24


def fig_wave(raws, hours):
    preps = [ev.prepare(ev.truncate(r, hours), hours) for r in raws]
    good, _, _ = ev.good_rings(pd.concat([p["table"] for p in preps], ignore_index=True))
    rho, t = mean_matrix(raws, ev.RHO_KEY)
    rho = rho * 1000                                     # mm mm^-2 -> µm mm^-2 (as K1, AMFDensities.collectArrivalFits)
    tips, _ = mean_matrix(raws, "active_tips_runner", per_area=True)
    edges = np.concatenate(([0.], raws[0]["location"])) * 10
    mid = (t[1:] + t[:-1]) / 2
    t_edges = np.concatenate(([t[0] - (mid[0] - t[0])], mid, [t[-1] + (t[-1] - mid[-1])]))
    fig, ax = plt.subplots(1, 3, figsize=(pp.WIDTH, 2.3), gridspec_kw={"width_ratios": [1, 1, 0.9]})
    for k, (M, lab, cm) in enumerate([(rho, "runner length density (µm mm$^{-2}$)", "plasma"),
                                      (tips, "runner tip density (mm$^{-2}$)", "plasma")]):
        im = ax[k].pcolormesh(t_edges, edges, M, cmap=cm, shading="flat", rasterized=True)
        cb = fig.colorbar(im, ax=ax[k], pad=0.02, fraction=0.06)
        cb.set_label(lab, fontsize=6.5)
        cb.ax.tick_params(labelsize=6, colors=INK2, length=2)
        ax[k].set(xlabel="time after $t^*$ (h)", ylabel="distance from the crossing point (mm)")
        pp.clean(ax[k])
        pp.letter(ax[k], k, ["runner length", "growing runner tips"][k])
    a = ax[2]
    a.scatter(good.t_n, good.r, s=6, color=RUNNER_C, alpha=0.5, lw=0, label="ring, one seed")
    if len(good) >= config.MIN_RINGS:
        s, i0 = ev.amfd.theilSlope(good.t_n.values, good.r.values)[:2]
        tt = np.linspace(good.t_n.min(), good.t_n.max(), 10)
        a.plot(tt, i0 + s * tt, color=INK, lw=1, label=f"{24 * s:.2f} mm d$^{{-1}}$")
    a.set(xlabel="arrival $t_n$ of the length wave (h)", ylabel="ring radius (mm)", ylim=(0, edges[-1]))
    a.legend(frameon=False, fontsize=6.5, loc="lower right")
    pp.clean(a, "both")
    pp.letter(a, 2, "front")
    fig.tight_layout()
    save(fig, "fig_cal_wave")


def binned_rates(sims, min_tips, rng):
    """alpha(t), beta(t) of the runners pooled over the runs in BIN_H bins: (centre [h], value [2, bins], se [2, bins])."""
    n = min(s["times"].shape[0] for s in sims)
    t = sims[0]["times"][1:n] * 24
    bins = np.arange(0, t.max() + BIN_H, BIN_H)
    k = np.digitize(t, bins[1:-1], right=True)
    per = []
    for s in sims:
        dt = np.diff(s["times"][:n]) * 24
        area = np.asarray(s["area"]).reshape(-1, 1)
        tips = s["active_tips_runner"][:, 1:n]
        ok = tips >= min_tips
        parts = [(s["ana_new_runner"][:, 1:n] / dt / area) * ok, (s[ev.RHO_KEY][:, 1:n] * tips / area) * ok,
                 s["branch_new_runner"][:, 1:n] * ok, tips * dt * ok]
        per.append(np.array([[p.sum(0)[k == b].sum() for b in range(len(bins) - 1)] for p in parts]).T)   # bins × 4
    per = np.array(per)                                                                                       # runs × bins × 4
    val = er.ratios(per.sum(0)).T
    boot = er.ratios(per[rng.integers(0, len(per), (N_BOOT, len(per)))].sum(1))                               # boot × bins × 2
    with np.errstate(invalid="ignore"), warnings.catch_warnings():
        warnings.simplefilter("ignore")       # bins without growing tips above the threshold: nan
        se = np.nanstd(boot, 0).T
    return (bins[:-1] + bins[1:]) / 2, val, se


def fig_rates(raws, hours):
    rng = np.random.default_rng(0)
    sims = [ev.truncate(r, hours) for r in raws]
    fig, ax = plt.subplots(1, 2, figsize=(pp.WIDTH * 0.75, 2.2))
    for m, st in [(config.ENCOUNTER_MIN_TIPS, dict(marker="o", color=RUNNER_C, label=f"≥ {config.ENCOUNTER_MIN_TIPS} tips per ring")),
                  (0, dict(marker="o", mfc="white", color=RUNNER_C, label="all rings"))]:
        c, v, se = binned_rates(sims, m, rng)
        for i in range(2):
            ax[i].errorbar(c + (-0.6 if m else 0.6), v[i], yerr=se[i], ms=3.5, lw=0.8, capsize=0, **st)
    for i, (o, lab) in enumerate([("alpha", "anastomosis rate α (µm h$^{-1}$)"), ("beta", "branching rate β (h$^{-1}$)")]):
        t = TARGET[o]
        ax[i].axhspan(t.value / (1 + t.tol_eff), t.value * (1 + t.tol_eff), color=INK2, alpha=0.12, lw=0)
        ax[i].axhline(t.value, color=INK2, lw=0.8)
        if hours > cal.HOURS:
            ax[i].axvline(cal.HOURS, color=INK2, lw=0.6, ls=":")
        ax[i].set(xlabel="time after $t^*$ (h)", ylabel=lab, ylim=(0, None))
        pp.clean(ax[i], "y")
        pp.letter(ax[i], i)
    ax[0].legend(frameon=False, fontsize=6.5)
    if hours > cal.HOURS:
        ax[1].text(cal.HOURS, ax[1].get_ylim()[1], " end of the\n calibration window", fontsize=6, color=INK2, va="top")
    fig.tight_layout()
    save(fig, "fig_cal_rates")


IMAGE = [("L_RH_image", "runner length $L_{RH}$ (mm)"), ("bas_share_image", "BAS share"),
         ("root_efficiency_rel", "root efficiency"), ("global_efficiency_rel", "global efficiency"), ("cost_rel", "cost")]


def fig_image(raws):
    hs = [h for h in config.VALIDATION_OUTPUTS.get("L_RH_image", {})]
    ref = {**config.VALIDATION_OUTPUTS, "bas_share_image": {60: TARGET["bas_share_image"].value}}
    fig, ax = plt.subplots(1, len(IMAGE), figsize=(pp.WIDTH, 1.9))
    for i, (o, lab) in enumerate(IMAGE):
        v = np.array([[ev.snapshot_outputs(r, h).get(o, np.nan) for h in hs] for r in raws], float)
        n = np.isfinite(v).sum(0)
        with np.errstate(invalid="ignore", divide="ignore"), warnings.catch_warnings():
            warnings.simplefilter("ignore")   # hours without image graph (calibration runs: only 60 h): nan
            m, se = np.nanmean(v, 0), np.nanstd(v, 0, ddof=1) / np.sqrt(np.maximum(n, 1))
        ax[i].errorbar(hs, m, yerr=se, marker="o", ms=3.5, lw=1, color=RUNNER_C, capsize=0, label="model")
        hr = sorted(ref.get(o, {}))
        ax[i].plot(hr, [ref[o][h] for h in hr], ls="", marker="s", ms=4, mfc="white", color=INK, label="experiment")
        ax[i].set(xlabel="time after $t^*$ (h)", ylabel=lab, xticks=hs, ylim=(0, None))
        pp.clean(ax[i], "y")
        pp.letter(ax[i], i)
    ax[0].legend(frameon=False, fontsize=6.5)
    fig.tight_layout()
    save(fig, "fig_cal_image")


def summary_table(raws, hours):
    """validate_<hours>h.csv of the profile folder if it exists (validation runs), else the same table from these runs
    (calibrate.validation_rows, windows 0-60 h and 0-hours), cached in OUT/summary_<hours>h.csv."""
    vcsv = cal.CAL_DIR / f"validate_{hours}h.csv"
    if hours > cal.HOURS and vcsv.exists():
        return pd.read_csv(vcsv)
    cache = OUT / f"summary_{hours}h.csv"
    if cache.exists():
        df = pd.read_csv(cache)
        if "n_runs" in df and int(df.n_runs.iloc[0]) == len(raws):
            return df
    print(f"  wave and image outputs of {len(raws)} runs (bootstrap {cal.N_BOOT}) ...", flush=True)
    df = cal.validation_rows(raws, sorted({cal.HOURS, hours}))
    df["n_runs"] = len(raws)
    df.to_csv(cache, index=False)
    return df


# --------------------------------------------------------------------------
# all ridge points together (calibration runs, window 0-60 h)
# --------------------------------------------------------------------------
RIDGE_PANELS = [  # (output in the summary table, label, target?)
    ("alpha", "α", True), ("beta", "β", True), ("bas_share_image@60h", "BAS share", True),
    ("front_velocity", "front velocity", False), ("K1", "$K_1$", False), ("K2", "$K_2$", False),
    ("L_RH_image@60h", "$L_{RH}$", False), ("global_efficiency_rel@60h", "global eff.", False), ("cost_rel@60h", "cost", False)]


def fig_ridge(ridge):
    """ridge: [(distTH [µm], best row of evals.csv, free parameter names, summary table of the 60 h runs)]."""
    global OUT
    OUT = cal.RIDGE_DIR / "plots"
    x = np.array([r[0] for r in ridge])
    fig, axs = plt.subplots(2, 5, figsize=(pp.WIDTH, 3.5), sharex=True)
    axs = axs.ravel()
    a = axs[0]
    names = ridge[0][2]
    i_ref = int(np.argmin(np.abs(x - DEFAULT_PROFILE * 1e4)))
    styles = [dict(color=INK, marker="o"), dict(color=RUNNER_C, marker="s"), dict(color=BAS_C, marker="^"),
              dict(color=INK2, marker="D")]
    for k, n in enumerate(names):
        y = np.array([r[1][n] for r in ridge], float)
        a.plot(x, y / y[i_ref], ms=3, lw=0.9, label=n, **styles[k % len(styles)])
    if "ana" in names:
        y = np.array([r[1]["ana"] for r in ridge], float) * x
        a.plot(x, y / y[i_ref], color=INK2, ls="--", lw=0.9, label="ana · distTH")
    a.set(yscale="log", ylabel=f"relative to {x[i_ref]:g} µm")
    a.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a.legend(frameon=False, fontsize=5.5, loc="best")
    pp.clean(a, "y")
    pp.letter(a, 0, "calibrated")
    for k, (o, lab, tg) in enumerate(RIDGE_PANELS, start=1):
        a = axs[k]
        c = [r[3][(r[3].output == o) & (r[3].window_h == cal.HOURS)] for r in ridge]
        v = np.array([d.value.iloc[0] / d.paper.iloc[0] if len(d) else np.nan for d in c])
        e = np.array([d.se.iloc[0] / d.paper.iloc[0] if len(d) else np.nan for d in c])
        col = RUNNER_C if tg else INK
        if tg:
            t = TARGET[o.split("@")[0]]
            a.axhspan(1 / (1 + t.tol_eff), 1 + t.tol_eff, color=RUNNER_C, alpha=0.13, lw=0)
        a.axhline(1, color=INK2, lw=0.7)
        a.errorbar(x, v, yerr=np.where(np.isfinite(e), e, 0), color=col, marker="o", ms=3, lw=0.9, capsize=0)
        a.set_ylim(0, max(2.0, np.nanmax(v + np.nan_to_num(e)) * 1.08) if np.isfinite(v).any() else 2.0)
        pp.clean(a, "y")
        pp.letter(a, k, lab)
    for a in axs:
        a.axvline(x[i_ref], color=INK2, lw=0.6, ls=":")
        a.set_xscale("log")
        a.set_xticks(x, [f"{v:g}" for v in x], fontsize=6, rotation=90)
        a.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    for a in axs[5:]:
        a.set_xlabel("distTH (µm)")
    for a in (axs[1], axs[6]):
        a.set_ylabel("model / experiment")
    fig.suptitle("best point per ridge point, calibration runs, 0–60 h (image graph: 60 h): targets (purple, band = tolerance) "
                 "and validation (black, not fitted)", fontsize=7, color=INK, x=0.01, ha="left")
    fig.tight_layout()
    save(fig, "fig_cal_ridge")


def main():
    global OUT
    ap = argparse.ArgumentParser()
    ap.add_argument("--profile", type=float, nargs="*", default=None,
                    help="ridge points (distTH in cm) of the figures; default: all with evals.csv")
    ap.add_argument("--hours", type=int, default=None,
                    help="runs of this length; default: the longest at the best point (120 h validation where it exists)")
    a = ap.parse_args()
    plt.rcParams.update({"font.size": 7.5, "pdf.fonttype": 42, "ps.fonttype": 42, "axes.labelcolor": INK, "text.color": INK,
                         "xtick.labelsize": 7, "ytick.labelsize": 7})
    threshold_check()

    ridge = []
    for v in a.profile or config.PROFILE_VALUES:
        if not (cal.profile_dir(v) / "evals.csv").exists():
            continue
        b, upd = best_point(v)
        if b is None:
            print(f"{cal.CAL_DIR.name}: no evaluated point, skipped", flush=True)
            continue
        runs = run_folders(upd)
        hours = a.hours or (max(runs) if runs else None)
        if not runs.get(hours):
            print(f"{cal.CAL_DIR.name}: no finished runs over {hours} h at the best point, skipped", flush=True)
            continue
        OUT = cal.RIDGE_DIR / "plots" / cal.CAL_DIR.name
        OUT.mkdir(parents=True, exist_ok=True)
        print(f"{cal.CAL_DIR.name}, evaluation {int(b['eval'])}: " + ", ".join(f"{p.name}={b[p.name]:.4g}" for p in cal.PARAMS)
              + f"; {len(runs[hours])} runs over {hours} h", flush=True)
        raws = {h: [model_hook.load_raw(p) for p in ps] for h, ps in runs.items() if h in (hours, cal.HOURS)}
        fig_summary(summary_table(raws[hours], hours), hours)
        fig_wave(raws[hours], hours)
        fig_rates(raws[hours], hours)
        fig_image(raws[hours])
        if cal.HOURS in raws:
            ridge.append((v * 1e4, b, [p.name for p in cal.PARAMS], summary_table(raws[cal.HOURS], cal.HOURS)))
    if len(ridge) > 1:
        fig_ridge(ridge)


if __name__ == "__main__":
    main()
