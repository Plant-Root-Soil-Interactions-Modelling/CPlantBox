"""
Root / global efficiency: definition as the code of Oyarte Galvez et al. 2025 ("nearest", default since RAW_VERSION 8) vs. the
former one ("all_pairs"), at IMAGE_HOURS after t*, for dx 0.01 and 0.005 with the seeds of the Phase 0 dx runs. Check whether the
new definition removes the dx difference of Ê_r at 20 h (Phase 0 gate 2026-11: 0.21 at dx 0.01 vs. 0.49 at dx 0.005).

    python root_eff_compare.py TASK [--out DIR]     # one (seed, dx) per task: TASK = seed index * len(DX) + dx index
    python root_eff_compare.py --summary [--out DIR]

On the cluster: sbatch slurm/root_eff_compare.sbatch (array over all tasks, then the summary as a dependent job).
Output: DIR (default ~/root_eff_check)/res_<seed>_dx<dx>.csv, summary.csv; nothing in runs/ or results/.
"""
import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd

import config
import model_hook
import xml_tools

DX = [0.01, 0.005]
N_SEEDS = config.PHASE0_DX_SEEDS
METHODS = ["nearest", "all_pairs"]
KEYS = ["E_rel", "E_r", "E_r_MST", "E_r_DT", "E_g_rel", "C_rel", "T_connected", "n_components", "n_T", "n_R"]


def run_task(task, out):
    seed = config.BASE_SEED + task // len(DX)
    dx = DX[task % len(DX)]
    model_hook.import_amf()
    import AMFNetwork as amfn
    import AMFSimulationSetup as amfs
    xml = xml_tools.write_xml(xml_tools.nominal_values(), out / f"nom_{seed}_dx{dx:g}.xml", dx=dx)
    dish = amfs.defaultPetridish(nRings=config.N_RINGS, hyphae_layer=config.HYPHAE_LAYER, verbose=False)
    b = dish["barrier_thickness"]
    hours = max(config.IMAGE_HOURS)
    t0 = time.time()
    m, t_star, _ = amfs.makeSimulation(seed, str(xml.parent) + "/", xml.stem, dish["height"], dish["petri_dish"],
                                       dish["small_hyphae_dish"], dish["half_dish"], 1. / config.STEPS_PER_DAY,
                                       config.ROOT_DAYS * config.STEPS_PER_DAY, hours, "cmp",
                                       max_wait_days=config.MAX_WAIT_DAYS, min_growing_tips=config.MIN_GROWING_TIPS,
                                       stall_fraction=config.STALL_FRACTION, turn_off_root_growth=True)
    print(f"seed {seed} dx {dx}: t* {t_star}, simulation {(time.time() - t0) / 60:.1f} min", flush=True)
    rows = []
    if t_star is None:
        rows.append({"seed": seed, "dx": dx, "status": "no t*"})
    else:
        for h in config.IMAGE_HOURS:
            for meth in METHODS:
                t1 = time.time()
                e = amfn.relativeRootEfficiency(m, dish["small_hyphae_dish"], b, dim=2, t_max=t_star + h / 24.,
                                                global_eff=True, max_sources=config.GLOBAL_EFF_MAX_SOURCES, seed=seed,
                                                method=meth)
                rows.append({"seed": seed, "dx": dx, "status": "ok", "hour": h, "method": meth,
                             **{k: e.get(k, np.nan) for k in KEYS}, "seconds": time.time() - t1})
                print(f"  {h:3d} h {meth:9s} E_rel {e['E_rel']:+.3f}  E_g_rel {e['E_g_rel']:+.3f}  "
                      f"T_connected {e['T_connected']:.2f}  components {e['n_components']:.0f}", flush=True)
    pd.DataFrame(rows).to_csv(out / f"res_{seed}_dx{dx:g}.csv", index=False)


def summary(out):
    files = sorted(out.glob("res_*.csv"))
    if not files:
        print(f"no results in {out}")
        return
    df = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
    print(f"{len(files)} of {N_SEEDS * len(DX)} tasks; without t*: {int((df.status != 'ok').sum())}")
    df = df[df.status == "ok"]
    df.to_csv(out / "summary.csv", index=False)
    for key in ("E_rel", "E_g_rel"):
        print(f"\n{key}: mean (sd) over the seeds")
        tab = df.groupby(["method", "hour", "dx"])[key].agg(["mean", "std", "count"]).unstack("dx")
        print(tab.round(3).to_string())
        print(f"\n{key}: paired difference dx {DX[0]:g} - dx {DX[1]:g} (mean, 95% CI half width, n)")
        p = df.pivot_table(index=["method", "hour", "seed"], columns="dx", values=key).dropna()
        d = (p[DX[0]] - p[DX[1]]).groupby(level=["method", "hour"])
        res = pd.DataFrame({"mean": d.mean(), "ci95": 1.96 * d.std() / np.sqrt(d.count()), "n": d.count()})
        print(res.round(3).to_string())
    print("\nT_connected / n_components (mean):")
    print(df[df.method == "nearest"].groupby(["hour", "dx"])[["T_connected", "n_components"]].mean().round(2).to_string())
    print(f"\n-> {out / 'summary.csv'}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    ap.add_argument("task", nargs="?", type=int)
    ap.add_argument("--summary", action="store_true")
    ap.add_argument("--out", default=str(Path.home() / "root_eff_check"))
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    if args.summary:
        summary(out)
    elif args.task is not None:
        run_task(args.task, out)
    else:
        ap.error("give a task number or --summary")
