"""
Scenarios around the calibrated point (best point of the distTH profile PROFILE), forward runs without fitting.

    python scenarios.py --check                    # parameter values, number of runs, what is finished
    python scenarios.py --task 17 --hours 60       # one run (SLURM array, slurm/scenario.sbatch)
    python scenarios.py --evaluate                 # tables and figures from the finished runs
On the cluster: bash slurm/submit_scenarios.sh

Nomenclature: alpha = anastomosis, beta = branching (Oyarte Galvez et al. 2025: the other way round).
Same seeds, model and run folders (calibration/ridge/runs/<key>) as the validation (calibrate.py --profile VALUE --validate 120),
so the validation runs are the base scenario. The parameters of a scenario act from the start, i.e. also before t*.
A finished longer run also serves the shorter window (truncated), it is not simulated again.

--evaluate writes to calibration/ridge/scenarios/:
   scenarios.csv        wave quantities per scenario and window, image graph outputs, value ± SE and number of runs
   timeseries.csv       runner length and growing runner tips inside the rings over time, mean ± SE
   scenarios.txt        status (ok / failed / missing) and the main values
   fig_scenarios_<w>h   for each window with finished runs
"""
import argparse
import hashlib
import json
import math
import os
import warnings
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

import calibrate as cal
import config
import evaluate as ev
import model_hook

PROFILE = 0.012                 # distTH [cm] of the base point
N_SEEDS = cal.N_SEEDS
WINDOWS = [60, 120]             # [h after t*]; K1 and K2 need the long one
IMAGE_HOURS = [20, 40, 60]      # as calibrate.py --validate (part of the run key)
OUT = cal.RIDGE_DIR / "scenarios"
INNER_RINGS = 3                 # rings of the density near the crossing point (defined without a fit)

config.IMAGE_HOURS = list(IMAGE_HOURS)
config.EXTRA_HOURS = []


def base_values():
    """All parameter values of the best point of the profile (same choice as calibrate.validate)."""
    cal.set_profile(PROFILE)
    path = cal.CAL_DIR / "evals.csv"
    if not path.exists():
        raise SystemExit(f"{path} missing: the scenarios start from this calibration")
    e = pd.read_csv(path)
    F = [c for c in e.columns if c.startswith("F_")]
    e = e[(e["kind"] == "point") & e[F].notna().all(axis=1)]
    if not len(e):
        raise SystemExit(f"no evaluated point in {path}")
    b = e.loc[e["cost"].idxmin()]
    return cal.xml_updates([b[p.name] for p in cal.PARAMS])


def scenarios():
    """{name: (label, values)}. Grid: R_ln / f_beta (beta ~ 1 / ln), ana × f_alpha (alpha ~ ana)."""
    b = base_values()
    out = {"base": ("calibrated", b)}
    for fb in (2, 1, 0.5):
        for fa in (0.5, 1, 2):
            if (fa, fb) != (1, 1):
                out[f"grid_beta{fb:g}_alpha{fa:g}"] = (f"β × {fb:g}, α × {fa:g}", {**b, "R_ln": b["R_ln"] / fb, "ana": b["ana"] * fa})
    out["no_anastomosis"] = ("no anastomosis", {**b, "ana": 0.0})
    out["strong_anastomosis"] = ("strong anastomosis", {**b, "distTH": 0.05, "ana": 0.7})
    # runner branching v (1 - s_BAS) / ln = 1 / hlt: every runner tip is replaced about once in its lifetime
    out["weak_branching"] = ("weak branching", {**b, "R_ln": b["R_v"] * (1 - b["R_succ_BAS"]) * b["R_hlt"]})
    out["equal_speed"] = ("equal tip speed", {**b, "v_cv": 0.0})
    return out


def run_dir(values, seed, hours):
    """Folder of one run, key as in calibrate.validate."""
    key = hashlib.md5(json.dumps([sorted((k, round(v, 10)) for k, v in values.items()), int(hours), IMAGE_HOURS,
                                  cal.RAW_VERSION]).encode()).hexdigest()[:10]
    return cal.RUNS_DIR / key / f"seed_{seed}"


def state(values, seed, hours):
    """("ok", raw.npz), ("failed", error) or ("missing", None); a finished longer run counts as well."""
    failed = None
    for h in [w for w in WINDOWS if w >= hours] or [hours]:
        d = run_dir(values, seed, h)
        if (d / "meta.json").exists():
            m = json.loads((d / "meta.json").read_text())
            if m["sim_status"] == "ok":
                return "ok", d / m["snapshots"][0]
            failed = cal.last_line(m.get("error", "?"))
    return ("failed", failed) if failed else ("missing", None)


def tasks():
    """(scenario, seed) per array index, seed by seed: if the array stops early, all scenarios have about as many runs."""
    names = list(scenarios())
    return [(n, cal.SEED0 + i) for i in range(N_SEEDS) for n in names]


def run_task(i, hours):
    name, seed = tasks()[i]
    values = scenarios()[name][1]
    st, info = state(values, seed, hours)
    if st != "missing":
        print(f"{name}, seed {seed}, {hours} h: already {st} ({info})")
        return
    print(f"{name}, seed {seed}, {hours} h -> {run_dir(values, seed, hours)}", flush=True)
    path, err = cal.run_seed((values, seed, run_dir(values, seed, hours), hours))
    print(path or f"FAILED: {err}")


# --------------------------------------------------------------------------
# evaluation
# --------------------------------------------------------------------------
def mean_se(v):
    v = np.asarray(v, dtype=float)
    v = v[np.isfinite(v)]
    return (float(v.mean()) if len(v) else np.nan, float(v.std(ddof=1) / math.sqrt(len(v))) if len(v) > 1 else np.nan)


def evaluate_one(args):
    name, values, window = args
    paths = [p for st, p in (state(values, cal.SEED0 + i, window) for i in range(N_SEEDS)) if st == "ok"]
    if not paths:
        return [], []
    raws = [ev.truncate(model_hook.load_raw(p), window) for p in paths]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        df = cal.validation_rows(raws, [window])
    # image graph (hours <= 60): once, from the short window, where most runs are finished
    if window != WINDOWS[0]:
        df = df[~df["output"].str.contains("@")]
    rows = [{"scenario": name, "window_h": window, "n_runs": len(raws), "output": r.output, "value": r.value, "se": r.se,
             "paper": r.paper} for r in df.itertuples()]
    area = [np.asarray(s["area"]).reshape(-1, 1) for s in raws]
    length = [(s["length_runner"] * a).sum(0) for s, a in zip(raws, area)]             # density [mm mm^-2] -> [mm]
    tips = [s["active_tips_runner"].sum(0) for s in raws]
    extra = {"tip_speed_mean": [ev._speed_mean(s, "diag_tip_speed_all", window) for s in raws],
             "inner_density": [1000 * (s["length_runner"][:INNER_RINGS, -1:] * a[:INNER_RINGS]).sum() / a[:INNER_RINGS].sum()
                               for s, a in zip(raws, area)],
             "runner_length_rings": [x[-1] for x in length], "runner_tips_rings": [x[-1] for x in tips]}
    for k, v in extra.items():
        m, se = mean_se(v)
        rows.append({"scenario": name, "window_h": window, "n_runs": len(raws), "output": k, "value": m, "se": se, "paper": np.nan})
    n = min(len(x) for x in length)
    hours = np.asarray(raws[0]["times"][:n]) * 24
    ts = []
    for j in range(n):
        (ml, sl), (mt, st) = mean_se([x[j] for x in length]), mean_se([x[j] for x in tips])
        ts.append({"scenario": name, "window_h": window, "hour": float(hours[j]), "runner_length_mm": ml, "runner_length_se": sl,
                   "runner_tips": mt, "runner_tips_se": st})
    return rows, ts


def evaluate(procs):
    sc = scenarios()
    OUT.mkdir(parents=True, exist_ok=True)
    with Pool(procs) as pool:
        res = pool.map(evaluate_one, [(n, v, w) for w in WINDOWS for n, (_, v) in sc.items()], chunksize=1)
    rows, ts = [r for a, _ in res for r in a], [r for _, b in res for r in b]
    if not rows:
        raise SystemExit("no finished run yet")
    df, ts = pd.DataFrame(rows), pd.DataFrame(ts)
    df.to_csv(OUT / "scenarios.csv", index=False)
    ts.to_csv(OUT / "timeseries.csv", index=False)

    L = status_lines(sc)
    cols = ["alpha", "beta", "K1", "K2", "front_velocity", "front_tip_speed", "tip_speed_mean", "inner_density", "runner_tips_rings"]
    for w in WINDOWS:
        d = df[df["window_h"].eq(w)]
        if not len(d):
            continue
        L += ["", f"Window 0-{w} h, value ± SE (units: evaluate.WAVE_QUANTITIES; inner_density [µm mm^-2] of the inner {INNER_RINGS} rings "
                  f"and growing runner tips in the rings at {w} h)", f"{'':<24}{'runs':>5}" + "".join(f"{c:>20}" for c in cols)]
        for n in sc:
            x = d[d["scenario"].eq(n)].set_index("output")
            if len(x):
                L.append(f"{n:<24}{int(x['n_runs'].iloc[0]):>5}"
                         + "".join(f"{x.at[c, 'value']:>12.4g} ± {x.at[c, 'se']:<5.2g}" for c in cols))
    (OUT / "scenarios.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))
    for w in WINDOWS:
        if df["window_h"].eq(w).any():
            figure(sc, df[df["window_h"].eq(w)], ts[ts["window_h"].eq(w)], w)
    print(f"-> {OUT}")


def status_lines(sc):
    L = [f"{'scenario':<24}{'R_ln':>8}{'ana':>8}{'distTH':>8}{'v_cv':>7}   " + "   ".join(f"{w} h: ok/failed/missing" for w in WINDOWS)]
    errors, partial = {}, False
    for n, (_, v) in sc.items():
        cells = []
        for w in WINDOWS:
            s = [state(v, cal.SEED0 + i, w) for i in range(N_SEEDS)]
            c = [sum(k == x for k, _ in s) for x in ("ok", "failed", "missing")]
            partial |= c[0] > 0 and c[2] > 0
            cells.append(f"{c[0]:>12}/{c[1]}/{c[2]:<9}")
            for k, e in s:
                if k == "failed":
                    errors[(n, e)] = errors.get((n, e), 0) + 1
        L.append(f"{n:<24}{v['R_ln']:8.4f}{v['ana']:8.4f}{v['distTH']:8.4f}{v['v_cv']:7.3f}   " + "   ".join(cells))
    L += [f"  failed, {n}: {c} x {e}" for (n, e), c in errors.items()]
    if partial:
        L.append("ATTENTION: runs missing. The slow runs (dense colonies) finish last, so the means of incomplete scenarios are biased low.")
    return L


def figure(sc, df, ts, window):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import plot_paper as pp
    plt.rcParams.update({"font.size": 7.5, "pdf.fonttype": 42, "ps.fonttype": 42, "axes.labelcolor": pp.INK, "text.color": pp.INK,
                         "xtick.labelsize": 7, "ytick.labelsize": 7})
    val = lambda n, o, c="value": float(x[c].iloc[0]) if len(x := df[df["scenario"].eq(n) & df["output"].eq(o)]) else np.nan
    fig, axs = plt.subplots(2, 2, figsize=(pp.WIDTH, 4.9))

    # a: saturation density against beta / alpha, grid
    ax = axs[0, 0]
    cmap = matplotlib.colormaps["plasma"]
    grid_col = {2: cmap(0.75), 1: cmap(0.4), 0.5: cmap(0.05)}
    key = "K1" if window >= 120 else "inner_density"      # at 60 h the fitted K1 is far below saturation (validation: 0.14)
    xs = []
    for fb, c in grid_col.items():
        for n in [n for n in sc if n.startswith(f"grid_beta{fb:g}_")] + (["base"] if fb == 1 else []):
            a, b = val(n, "alpha"), val(n, "beta")
            if a > 0 and b > 0 and np.isfinite(val(n, key)):
                xs.append(b / a * 1e6)
                ax.errorbar(xs[-1], val(n, key), yerr=np.nan_to_num(val(n, key, "se")), marker="o", ms=4.5, lw=1, color=c)
        ax.plot([], [], "o", ms=4.5, color=c, label=f"β × {fb:g}")
    if xs:
        lim = np.array([min(xs) / 1.3, max(xs) * 1.3])
        if key == "K1":
            ax.plot(lim, lim, color=pp.INK2, lw=0.8, label="β / α")
        ax.set(xscale="log", yscale="log")
    ax.set(xlabel="β / α (µm mm$^{-2}$)", ylabel="saturation density $K_1$ (µm mm$^{-2}$)" if key == "K1" else f"density at {window} h (µm mm$^{{-2}}$)")
    ax.legend(frameon=False, fontsize=6.5)
    pp.letter(ax, 0, "saturation" if key == "K1" else "inner rings (no saturation yet)")

    # b, c: time courses
    single = ["base", "no_anastomosis", "strong_anastomosis", "weak_branching", "equal_speed"]
    col = dict(zip(single, [pp.INK, cmap(0.05), cmap(0.4), cmap(0.62), cmap(0.82)]))
    for ax, k, lab, i in ((axs[0, 1], "runner_length_mm", "runner length (mm)", 1), (axs[1, 0], "runner_tips", "growing runner tips", 2)):
        se = k.replace("_mm", "") + "_se"
        for n in single:
            t = ts[ts["scenario"].eq(n) & ts["hour"].gt(1.5)]      # the first length column of raw.npz is incomplete
            if len(t):
                ax.plot(t["hour"], t[k], color=col[n], lw=1.4, label=sc[n][0])
                ax.fill_between(t["hour"], t[k] - t[se].fillna(0), t[k] + t[se].fillna(0), color=col[n], alpha=0.15, lw=0)
        ax.set(xlabel="time after $t^*$ (h)", ylabel=lab, yscale="log")
        pp.letter(ax, i, "length inside the rings" if i == 1 else "tips inside the rings")
    axs[0, 1].legend(frameon=False, fontsize=6.5)

    # d: speeds
    ax = axs[1, 1]
    for o, scale, mk, lab, dy in (("front_velocity", 1000 / 24, "o", "front", -0.2), ("front_tip_speed", 1, "s", "tips at the front", 0),
                                  ("tip_speed_mean", 1, "D", "all growing tips", 0.2)):
        ax.errorbar([val(n, o) * scale for n in single], np.arange(len(single)) + dy, fmt=mk, ms=4,
                    xerr=[np.nan_to_num(val(n, o, "se")) * scale for n in single], lw=1, color=pp.INK,
                    mfc={"o": pp.INK, "s": "white", "D": "0.6"}[mk], label=lab)
    ax.set_yticks(range(len(single)), [sc[n][0] for n in single])
    ax.set_ylim(len(single) - 0.5, -0.5)
    ax.set_xlabel("speed (µm h$^{-1}$)")
    ax.legend(frameon=False, fontsize=6.5, loc="upper center", bbox_to_anchor=(0.4, -0.22), ncol=3, columnspacing=1, handletextpad=0.3)
    pp.letter(ax, 3, "speeds")
    for i, a in enumerate(axs.ravel()):
        pp.clean(a, "x" if i == 3 else "y")
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"fig_scenarios_{window}h.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--check", action="store_true")
    g.add_argument("--count", action="store_true", help="number of array tasks per window")
    g.add_argument("--task", type=int, metavar="INDEX")
    g.add_argument("--evaluate", action="store_true")
    ap.add_argument("--hours", type=int, choices=WINDOWS, default=WINDOWS[0])
    ap.add_argument("--procs", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", 1)))
    a = ap.parse_args()
    if a.count:
        print(len(tasks()))
    elif a.check:
        print("\n".join(status_lines(scenarios())))
        print(f"{len(tasks())} array tasks per window; base runs: {run_dir(scenarios()['base'][1], cal.SEED0, 120).parent}")
    elif a.task is not None:
        run_task(a.task, a.hours)
    else:
        evaluate(a.procs)
