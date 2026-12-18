"""
Runner-only quantities of the finished Morris runs, for the runner figures of plot_paper.py. Reads raw.npz, no re-simulation, no fits.

    sbatch sa_run.sbatch evaluate_runner.py      (then plot_paper.py)

  results/runner_morris.csv        per run and time in SNAPSHOT_HOURS: length, growing tips, fusions since t*, radius r90 of the RUNNERS
                                   (the same quantities of all hyphae: evaluate.snapshot_outputs)
  results/runner_alpha_morris.csv  per design point (replicates pooled, window max(SNAPSHOT_HOURS)):
      alpha_total    fusions of all tips    / (rho of all hyphae * all growing tips)
      alpha_runner   fusions of runner tips / (rho of the runners * growing runner tips), = alpha of evaluate.wave_quantities
      rho_ratio      rho of all hyphae / rho of the runners, weighted with the growing runner tips as in alpha_runner
  results/runner_rates_morris.csv  per design point: alpha and beta of the runners with bootstrap SE over the replicates, for
      min_tips = ENCOUNTER_MIN_TIPS (only rings and hours with at least that many growing runner tips, the definition of the
      calibration) and min_tips = 0 (all rings and hours). Both are ratios of sums, so they need no threshold; with it, sparse
      colonies are undefined and drop out of the SA. tip_hours: growing runner tips x hours behind the value.
A runner tip can fuse with any hypha, so a fusion of a runner tip with a BAS counts for the runners.
"""
import json

import numpy as np
import pandas as pd

import config
import evaluate as ev
import model_hook

N_BOOT = 500


def snapshot(raw, hour):
    j = int(np.argmin(np.abs(raw["times"] * 24 - hour)))
    rh = ev.runner_rho(raw)
    return {"runner_length": float((rh["length_densities"][:, j] * raw["area"].ravel()).sum() / 10),    # [cm]
            "runner_tips": float(raw["active_tips_runner"][:, j].sum()),
            "runner_anastomoses": float(raw["ana_new_runner"][:, :j + 1].sum()),
            "runner_r90": ev.spread_radius(rh, j, 0.9)}                                                 # [mm]


def alphas(sims):
    if len(sims) < config.POOL_MIN_RUNS:
        return dict.fromkeys(("alpha_total", "alpha_runner", "rho_ratio"), np.nan)
    f = lambda s: ev.amfd.anastomosisAlpha(s, min_tips=config.ENCOUNTER_MIN_TIPS)
    rho_all, rho_rh = f(sims), f([ev.runner_rho(s) for s in sims])
    return {"alpha_total": rho_all["total"], "alpha_runner": rho_rh["runner"],
            "rho_ratio": rho_rh["runner"] / rho_all["runner"] if rho_all["runner"] > 0 else np.nan}


def rate_sums(sim, min_tips):
    """(fusions, rho n, new runner tips, tip hours) of one run: the sums of AMFDensities.anastomosisAlpha and branchingRate."""
    dt = np.diff(np.concatenate([[0.], sim["times"]]))[1:] * 24
    area = np.asarray(sim["area"]).reshape(-1, 1)
    tips = sim["active_tips_runner"][:, 1:]
    ok = tips >= min_tips
    return np.array([(sim["ana_new_runner"][:, 1:] / dt / area)[ok].sum(), (sim[ev.RHO_KEY][:, 1:] * tips / area)[ok].sum(),
                     sim["branch_new_runner"][:, 1:][ok].sum(), (tips * dt)[ok].sum()])


def ratios(S):
    """S: (..., 4) summed over the runs -> alpha [um/h], beta [1/h], nan without growing runner tips."""
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.stack([1000 * S[..., 0] / S[..., 1], S[..., 2] / S[..., 3]], -1)
    return np.where(np.isfinite(r), r, np.nan)


def rates(sims, rng):
    rows = []
    for m in (config.ENCOUNTER_MIN_TIPS, 0):
        val = se = np.full(2, np.nan)
        hours = 0.
        if len(sims) >= config.POOL_MIN_RUNS:
            S = np.array([rate_sums(sim, m) for sim in sims])
            val, hours = ratios(S.sum(0)), S[:, 3].sum()
            boot = ratios(S[rng.integers(0, len(S), (N_BOOT, len(S)))].sum(1))
            se = np.array([np.nanstd(b) if np.isfinite(b).sum() > 1 else np.nan for b in boot.T])
            if m:       # must be exactly the definition of the calibration
                ref = [ev.amfd.anastomosisAlpha([ev.runner_rho(x) for x in sims], min_tips=m)["runner"],
                       ev.amfd.branchingRate(sims, min_tips=m, suffix="_runner")]
                assert np.allclose(val, ref, equal_nan=True), (val, ref)
        rows += [{"min_tips": m, "output": o, "value": val[i], "se": se[i], "n_runs": len(sims), "tip_hours": hours}
                 for i, o in enumerate(("alpha", "beta"))]
    return rows


def main():
    design = pd.read_csv(config.RESULTS_DIR / "design_morris.csv")
    hour = max(config.SNAPSHOT_HOURS)
    rows, points, rate_rows = [], [], []
    rng = np.random.default_rng(config.BASE_SEED)
    groups = design.groupby(["traj", "step"])
    for i, ((t, s), d) in enumerate(groups):
        sims = []
        for rid in d.run_id:
            meta_path = config.RUNS_DIR / rid / "meta.json"
            if not meta_path.exists():
                continue
            meta = json.loads(meta_path.read_text())
            if meta.get("sim_status") != "ok":
                continue
            raw = model_hook.load_raw(config.RUNS_DIR / rid / meta["snapshots"][0])
            if ev.RHO_KEY not in raw:
                raise SystemExit(f"{rid}: raw.npz without {ev.RHO_KEY}")
            sims.append(ev.truncate(raw, hour))
            rows += [{"run_id": rid, "time": h, "region": "all", "output": o, "value": v}
                     for h in config.SNAPSHOT_HOURS for o, v in snapshot(raw, h).items()]
        points.append({"traj": int(t), "step": int(s), "n_runs": len(sims), **alphas(sims)})
        rate_rows += [{"traj": int(t), "step": int(s), **r} for r in rates(sims, rng)]
        if (i + 1) % 50 == 0:
            print(f"{i + 1} of {groups.ngroups} design points", flush=True)
    if not rows:
        raise SystemExit(f"no finished runs in {config.RUNS_DIR}")
    points = pd.DataFrame(points)
    pd.DataFrame(rows).to_csv(config.RESULTS_DIR / "runner_morris.csv", index=False)
    points.to_csv(config.RESULTS_DIR / "runner_alpha_morris.csv", index=False)
    rt = pd.DataFrame(rate_rows)
    rt.to_csv(config.RESULTS_DIR / "runner_rates_morris.csv", index=False)
    print("Defined design points of alpha and beta:")
    print(rt.groupby(["output", "min_tips"]).agg(defined=("value", "count"), zero=("value", lambda v: (v == 0).sum()),
                                                  median=("value", "median"), max=("value", "max")).round(3).to_string())
    print(f"-> {config.RESULTS_DIR}/runner_morris.csv, runner_rates_morris.csv, runner_alpha_morris.csv ({points.n_runs.sum()} runs, "
          f"alpha_runner defined at {points.alpha_runner.notna().sum()} of {len(points)} design points)")


if __name__ == "__main__":
    main()
