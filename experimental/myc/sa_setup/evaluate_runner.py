"""
Runner-only quantities of the finished Morris runs, for the runner figures of plot_paper.py. Reads raw.npz, no re-simulation, no fits.

    sbatch sa_run.sbatch evaluate_runner.py      (then plot_paper.py)

  results/runner_morris.csv        per run and time in SNAPSHOT_HOURS: length, growing tips, fusions since t*, radius r90 of the RUNNERS
                                   (the same quantities of all hyphae: evaluate.snapshot_outputs)
  results/runner_alpha_morris.csv  per design point (replicates pooled, window max(SNAPSHOT_HOURS)):
      alpha_total    fusions of all tips    / (rho of all hyphae * all growing tips)
      alpha_runner   fusions of runner tips / (rho of the runners * growing runner tips), = alpha of evaluate.wave_quantities
      rho_ratio      rho of all hyphae / rho of the runners, weighted with the growing runner tips as in alpha_runner
A runner tip can fuse with any hypha, so a fusion of a runner tip with a BAS counts for the runners.
"""
import json

import numpy as np
import pandas as pd

import config
import evaluate as ev
import model_hook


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


def main():
    design = pd.read_csv(config.RESULTS_DIR / "design_morris.csv")
    hour = max(config.SNAPSHOT_HOURS)
    rows, points = [], []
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
        if (i + 1) % 50 == 0:
            print(f"{i + 1} of {groups.ngroups} design points", flush=True)
    if not rows:
        raise SystemExit(f"no finished runs in {config.RUNS_DIR}")
    points = pd.DataFrame(points)
    pd.DataFrame(rows).to_csv(config.RESULTS_DIR / "runner_morris.csv", index=False)
    points.to_csv(config.RESULTS_DIR / "runner_alpha_morris.csv", index=False)
    print(f"-> {config.RESULTS_DIR}/runner_morris.csv, runner_alpha_morris.csv ({points.n_runs.sum()} runs, "
          f"alpha_runner defined at {points.alpha_runner.notna().sum()} of {len(points)} design points)")


if __name__ == "__main__":
    main()
