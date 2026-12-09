"""
Diagnostics: alpha (anastomosis a = alpha rho n) of the model is ~3x its target, the anastomoses since t* are ~3x below
theirs. Where do the fusions of the model happen, and which definition of a, n and rho gives which alpha?
From the runs of one calibration point (default: the start point, eval 0 of calibration/evals.csv). Only reads raw.npz.

    sbatch sa_run.sbatch diag_alpha.py            # start point of the calibration
    sbatch sa_run.sbatch diag_alpha.py <point>    # another point (column "point" of calibration/evals.csv)

A  anastomoses since t* (rings) at 20/40/60 h: all, made by runner / BAS tips, by tips the experiment would call RH
B  alpha with different definitions of a (fusions of which tips), n (which growing tips) and rho (all or runner length)
C  is a/n proportional to rho (as a = alpha rho n assumes)? Fit with intercept, and alpha per rho quartile
D  where relative to the wave: alpha and share of the fusions over t - t_n (t_n: peak of the runner tips in that ring)
"""
import json
import sys

import numpy as np
import pandas as pd

import config
import evaluate as ev
import model_hook

HOURS = config.HOURS_HYPHAE
MIN_TIPS = config.ENCOUNTER_MIN_TIPS


def load(point):
    sims = []
    for m in sorted((config.CAL_DIR / "runs" / point).glob("seed_*/meta.json")):
        meta = json.loads(m.read_text())
        if meta.get("sim_status") == "ok":
            sims.append(ev.truncate(model_hook.load_raw(m.parent / meta["snapshots"][0]), HOURS))
    return sims


def points(sims, a_key, n_key, rho_key="length_densities"):
    """One row per ring and interval (first column left out, as AMFDensities.anastomosisAlpha)."""
    rows = []
    for s in sims:
        if a_key not in s or n_key not in s or rho_key not in s:
            return None
        dt = np.diff(np.concatenate([[0.], s["times"]]))[1:] * 24
        area = np.asarray(s["area"]).reshape(-1, 1)
        a, n, rho = s[a_key][:, 1:], s[n_key][:, 1:], s[rho_key][:, 1:]
        t = s["times"][1:] * 24
        t_n = s["times"][np.argmax(s["active_tips_runner"], axis=1)] * 24      # per ring [h after t*]
        rows.append(pd.DataFrame({
            "a": (a / dt / area).ravel(), "rn": (rho * n / area).ravel(), "rho": rho.ravel(), "n": n.ravel(),
            "ana": a.ravel(), "ndt": (n * dt).ravel(), "dtn": (t[None, :] - t_n[:, None]).ravel()}))
    return pd.concat(rows, ignore_index=True)


def alpha(d):
    """[µm/h], ratio of sums over the points with at least MIN_TIPS tips (as AMFDensities.anastomosisAlpha)."""
    ok = d.n >= MIN_TIPS
    return 1000 * d.a[ok].sum() / d.rn[ok].sum() if d.rn[ok].sum() > 0 else np.nan


def counts(sims):
    print("\nA  anastomoses since t* in the rings (mean over the runs); targets 75, 240, 445 at 20, 40, 60 h")
    keys = [k for k in ("ana_new", "ana_new_runner", "ana_new_bas", "ana_new_rhimg") if all(k in s for s in sims)]
    rows = []
    for h in config.IMAGE_HOURS + [HOURS]:
        row = {"hour": h}
        for k in keys:
            row[k] = np.mean([s[k][:, :int(np.argmin(np.abs(s["times"] * 24 - h))) + 1].sum() for s in sims])
        rows.append(row)
    tab = pd.DataFrame(rows).set_index("hour")
    if "ana_new_bas" in tab:
        tab["share_bas_tips"] = tab.ana_new_bas / tab.ana_new
    print(tab.round(2).to_string())


def variants(sims):
    print("\nB  alpha [µm/h] with different definitions (target 23; the calibration uses the first line)")
    defs = [("a runner tips / (rho all · n runner)  [calibration]", "ana_new_runner", "active_tips_runner", "length_densities"),
            ("a all / (rho all · n all)", "ana_new", "active_tips", "length_densities"),
            ("a all / (rho all · n runner)", "ana_new", "active_tips_runner", "length_densities"),
            ("a runner tips / (rho runner · n runner)", "ana_new_runner", "active_tips_runner", "length_runner"),
            ("a RH-image tips / (rho all · n RH-image)", "ana_new_rhimg", "active_tips_rhimg", "length_densities")]
    for label, a, n, rho in defs:
        d = points(sims, a, n, rho)
        print(f"  {label:48s} {alpha(d):8.1f}" if d is not None else f"  {label:48s}  (keys missing)")


def linearity(sims):
    d = points(sims, "ana_new_runner", "active_tips_runner")
    d = d[d.n >= MIN_TIPS]
    f = d.ana / d.ndt                                   # fused share of the growing runner tips per hour
    w = np.sqrt(d.ndt)
    (c0, c1), *_ = np.linalg.lstsq(np.column_stack([w, w * d.rho]), w * f, rcond=None)
    share0 = c0 * d.ndt.sum() / d.ana.sum()
    print("\nC  a/n = c0 + c1 rho (runner tips, weighted by tip-hours); a = alpha rho n assumes c0 = 0")
    print(f"  through the origin: alpha = {alpha(d):.1f} µm/h;  with intercept: c1 = {1000 * c1:.1f} µm/h, "
          f"c0 = {c0:.4f} /h  -> {share0:.0%} of the fusions do not scale with rho")
    q = pd.qcut(d.rho, 4)
    by = d.groupby(q, observed=True).apply(lambda g: pd.Series({
        "alpha": 1000 * g.a.sum() / g.rn.sum(), "share_fusions": g.ana.sum() / d.ana.sum(), "points": len(g)}))
    print("  alpha per quartile of rho [mm/mm²]:")
    print(by.round(3).to_string())


def wave(sims):
    d = points(sims, "ana_new_runner", "active_tips_runner")
    d_all = points(sims, "ana_new", "active_tips_runner")
    bins = [-np.inf, -10, 0, 10, 20, 40, 80, np.inf]
    print("\nD  relative to the wave in each ring (t - t_n [h], t_n = peak of the runner tips; all points, no MIN_TIPS)")
    rows = []
    for (lo_hi, g), (_, g_all) in zip(d.groupby(pd.cut(d.dtn, bins), observed=False),
                                     d_all.groupby(pd.cut(d_all.dtn, bins), observed=False)):
        rows.append({"t - t_n": str(lo_hi), "alpha_runner": 1000 * g.a.sum() / g.rn.sum() if g.rn.sum() > 0 else np.nan,
                     "share_fusions_runner": g.ana.sum() / d.ana.sum(), "share_fusions_all": g_all.ana.sum() / d_all.ana.sum(),
                     "mean_rho": g.rho.mean(), "runner_tip_hours": g.ndt.sum()})
    print(pd.DataFrame(rows).set_index("t - t_n").round(3).to_string())


def main(argv):
    evals = pd.read_csv(config.CAL_DIR / "evals.csv")
    point = argv[0] if argv else str(evals.loc[evals["eval"] == 0, "point"].iloc[0])
    sims = load(point)
    print(f"point {point}: {len(sims)} runs, window {HOURS} h after t*, MIN_TIPS {MIN_TIPS}")
    if not sims:
        return
    counts(sims)
    variants(sims)
    linearity(sims)
    wave(sims)


if __name__ == "__main__":
    main(sys.argv[1:])
