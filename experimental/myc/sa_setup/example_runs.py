"""
Example runs at the calibrated point, with the geometry of the colony, for the figures of the paper.

    python example_runs.py --profile 0.012 --seeds 3 --procs 3   # simulate (parallel, under SLURM with several cores)
    python example_runs.py --profile 0.012 --plot                # pictures from the finished runs (cheap)

Same parameter values and seeds as the validation runs of that profile point (calibrate.py --profile VALUE --validate 120):
best point of evals.csv, seeds SEED0, SEED0 + 1, ... So the example colonies are the first validation colonies; the image graph
is left out here (config.ROOT_EFFICIENCY = False, faster), everything else is the same model. Per run: params.xml, raw.npz,
geometry.npz (all segments of the final plant with creation time), meta.json in calibration/ridge/examples/profile_<v>um/seed_<s>/.

--plot writes to calibration/ridge/plots/profile_<v>um/:
   fig_example_colony   fungal side of each seed (rows) at TIMES after t* (columns): runners, BAS, roots
   fig_example_zoom     section of ZOOM_MM × ZOOM_MM mm behind the front at ZOOM_HOUR h
"""
import argparse
import json
import time
import traceback
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Arc, Circle

import calibrate as cal
import config
import model_hook
from xml_tools import write_xml

TIMES = [0, 20, 60, 120]        # [h after t*]
ZOOM_HOUR, ZOOM_MM = 60, 6.0
LW = {"runner": 0.35, "bas": 0.2, "root": 0.5}


def out_dir(profile):
    return cal.RIDGE_DIR / "examples" / cal.profile_dir(profile).name


def run_one(args):
    upd, seed, rdir, hours = args
    meta_path = rdir / "meta.json"
    if meta_path.exists() and json.loads(meta_path.read_text()).get("sim_status") == "ok":
        return f"seed {seed}: exists"
    rdir.mkdir(parents=True, exist_ok=True)
    config.ROOT_EFFICIENCY = False
    xml = write_xml(upd, rdir / "params.xml", factors=config.PARAMETERS)
    meta = {"seed": seed, "hours": hours, "values": upd}
    t0 = time.time()
    try:
        snaps = model_hook.simulate(xml, seed, rdir, hours=hours, save_geometry=True)
        meta.update(sim_status="ok", snapshots=[p.name for p in snaps])
    except Exception:
        meta.update(sim_status="failed", error=traceback.format_exc())
    meta["sim_seconds"] = round(time.time() - t0, 1)
    meta_path.write_text(json.dumps(meta, indent=1))
    return f"seed {seed}: {meta['sim_status']} ({meta['sim_seconds'] / 3600:.1f} h)"


def simulate(profile, seeds, hours, procs):
    cal.set_profile(profile)
    import plot_calibration as pc
    b, upd = pc.best_point(profile)
    if b is None:
        raise SystemExit(f"no evaluated point in {cal.CAL_DIR / 'evals.csv'}")
    d = out_dir(profile)
    print(f"{cal.CAL_DIR.name}, evaluation {int(b['eval'])}: " + ", ".join(f"{p.name}={b[p.name]:.4g}" for p in cal.PARAMS)
          + f"; {seeds} seeds over {hours} h -> {d}", flush=True)
    jobs = [(upd, cal.SEED0 + i, d / f"seed_{cal.SEED0 + i}", hours) for i in range(seeds)]
    with Pool(min(procs, seeds)) as pool:
        for msg in pool.imap_unordered(run_one, jobs):
            print(msg, flush=True)


# --------------------------------------------------------------------------
# pictures
# --------------------------------------------------------------------------
def load(rdir):
    with np.load(rdir / "geometry.npz") as g:
        return {k: g[k] for k in g.files}


def segments(g, hour, x_min=None):
    """{kind: (n, 2, 2) segment coordinates [mm]} of the segments created until t* + hour, optionally only x >= x_min [cm]."""
    t = float(g["time_star"]) + hour / 24.
    a, b = g["nodes"][g["segs"][:, 0], :2], g["nodes"][g["segs"][:, 1], :2]
    keep = g["ct"] <= t + 1e-9
    if x_min is not None:
        keep &= np.maximum(a[:, 0], b[:, 0]) >= x_min
    out = {}
    for kind, sel in (("root", g["organType"] == 2), ("runner", (g["organType"] == 5) & (g["subType"] == config.RUNNER)),
                      ("bas", (g["organType"] == 5) & (g["subType"] == config.BAS))):
        s = keep & sel
        out[kind] = np.stack([a[s], b[s]], 1) * 10
    return out


def draw(ax, g, hour, colors, lw_scale=1.):
    x0 = -float(g["barrier_thickness"]) / 2 * 10
    for kind in ("root", "bas", "runner"):
        ax.add_collection(LineCollection(segments(g, hour)[kind], colors=colors[kind], linewidths=LW[kind] * lw_scale,
                                         capstyle="round", rasterized=True))
    R = float(g["dish_radius"]) * 10
    ax.add_patch(Arc((0, 0), 2 * R, 2 * R, theta1=-90, theta2=90, color="0.6", lw=0.6))
    ax.axvline(x0, color="0.6", lw=0.6)
    ax.add_patch(Arc((x0, float(g["ring_center_y"]) * 10), 2 * float(g["ring_radius"]) * 10, 2 * float(g["ring_radius"]) * 10,
                     theta1=-90, theta2=90, color="0.6", lw=0.5, ls=(0, (2, 2))))
    return x0, R


def plot(profile):
    import plot_paper as pp
    import plot_calibration as pc
    plt.rcParams.update({"font.size": 7.5, "pdf.fonttype": 42, "ps.fonttype": 42, "axes.labelcolor": pp.INK,
                         "text.color": pp.INK, "xtick.labelsize": 7, "ytick.labelsize": 7})
    cal.set_profile(profile)
    runs = [r for r in sorted(out_dir(profile).glob("seed_*")) if (r / "geometry.npz").exists()]
    if not runs:
        raise SystemExit(f"no finished example run in {out_dir(profile)}: run without --plot first")
    pc.OUT = cal.RIDGE_DIR / "plots" / cal.CAL_DIR.name
    pc.OUT.mkdir(parents=True, exist_ok=True)
    colors = {"runner": pp.am.COLORS["runner"], "bas": pp.am.COLORS["bas"], "root": "#9a9890"}
    geos = [load(r) for r in runs]
    hours = min(float(json.loads((r / "meta.json").read_text())["hours"]) for r in runs)
    times = [h for h in TIMES if h <= hours]

    w = pp.WIDTH / len(times)
    fig, ax = plt.subplots(len(geos), len(times), figsize=(pp.WIDTH, w * 1.9 * len(geos) + 0.4), squeeze=False)
    for i, g in enumerate(geos):
        for j, h in enumerate(times):
            a = ax[i, j]
            x0, R = draw(a, g, h, colors)
            a.set(xlim=(x0 - 1, R + 0.5), ylim=(-R - 0.5, R + 0.5), aspect="equal", xticks=[], yticks=[])
            for s in a.spines.values():
                s.set_visible(False)
            if i == 0:
                a.set_title(f"$t^*$ + {h:g} h" if h else "$t^*$", fontsize=8, color=pp.INK)
            if j == 0:
                a.text(-0.04, 0.5, f"seed {int(json.loads((runs[i] / 'meta.json').read_text())['seed'])}", rotation=90,
                       transform=a.transAxes, ha="right", va="center", fontsize=7, color=pp.INK2)
        a = ax[i, -1]
        a.plot([R - 10.5, R - 0.5], [-R - 0.2] * 2, color=pp.INK, lw=1)
        a.text(R - 5.5, -R + 0.6, "10 mm", ha="center", fontsize=6.5, color=pp.INK)
    h = [plt.Line2D([], [], color=colors[k], lw=1.5, label=l) for k, l in (("runner", "runner hyphae"), ("bas", "BAS"),
                                                                             ("root", "roots"))]
    h.append(plt.Line2D([], [], color="0.6", lw=0.6, ls=(0, (2, 2)), label="outer ring (32 mm)"))
    fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, fontsize=7, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.04, 1, 1))
    pc.save(fig, "fig_example_colony")

    # zoom behind the front: centre on the line from the crossing point, at half the distance of the farthest runner tip
    g = geos[0]
    seg = segments(g, ZOOM_HOUR, x_min=-float(g["barrier_thickness"]) / 2)
    yc = float(g["ring_center_y"]) * 10
    x0 = -float(g["barrier_thickness"]) / 2 * 10
    pts = seg["runner"].reshape(-1, 2)
    reach = np.percentile(np.hypot(pts[:, 0] - x0, pts[:, 1] - yc), 90) if len(pts) else 10.
    cx, cy = x0 + reach / 2, yc
    fig, ax = plt.subplots(1, 2, figsize=(pp.WIDTH * 0.7, pp.WIDTH * 0.36))
    draw(ax[0], g, ZOOM_HOUR, colors)
    R = float(g["dish_radius"]) * 10
    ax[0].set(xlim=(x0 - 1, R + 0.5), ylim=(-R - 0.5, R + 0.5))
    ax[0].add_patch(plt.Rectangle((cx - ZOOM_MM / 2, cy - ZOOM_MM / 2), ZOOM_MM, ZOOM_MM, fill=False, color=pp.INK, lw=0.8))
    draw(ax[1], g, ZOOM_HOUR, colors, lw_scale=3)
    ax[1].set(xlim=(cx - ZOOM_MM / 2, cx + ZOOM_MM / 2), ylim=(cy - ZOOM_MM / 2, cy + ZOOM_MM / 2))
    ax[1].plot([cx + ZOOM_MM / 2 - 1.2, cx + ZOOM_MM / 2 - 0.2], [cy - ZOOM_MM / 2 + 0.3] * 2, color=pp.INK, lw=1)
    ax[1].text(cx + ZOOM_MM / 2 - 0.7, cy - ZOOM_MM / 2 + 0.45, "1 mm", ha="center", fontsize=6.5, color=pp.INK)
    for i, a in enumerate(ax):
        a.set(aspect="equal", xticks=[], yticks=[])
        for s in a.spines.values():
            s.set_visible(False)
        pp.letter(a, i, f"$t^*$ + {ZOOM_HOUR} h" if i == 0 else f"{ZOOM_MM:g} × {ZOOM_MM:g} mm")
    fig.legend(handles=h[:3], loc="lower center", ncol=3, frameon=False, fontsize=7, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    pc.save(fig, "fig_example_zoom")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--profile", type=float, default=0.012, help="ridge point (distTH in cm)")
    ap.add_argument("--seeds", type=int, default=3)
    ap.add_argument("--hours", type=int, default=config.HOURS_HYPHAE)
    ap.add_argument("--procs", type=int, default=3)
    ap.add_argument("--plot", action="store_true", help="only the pictures from finished runs")
    a = ap.parse_args()
    if a.plot:
        plot(a.profile)
    else:
        simulate(a.profile, a.seeds, a.hours, a.procs)
