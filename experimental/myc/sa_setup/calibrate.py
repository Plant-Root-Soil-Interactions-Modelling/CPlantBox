"""
Calibration of the hyphal parameters to target values as a root-finding problem, Petri dish setup as in the SA.

    python calibrate.py --check            # print parameters, targets, start point, cost
    python calibrate.py                    # calibration (under SLURM: sbatch calibrate.sbatch)
    python calibrate.py --seeds 8 --max-nfev 10
    python calibrate.py --profile 0.012    # ridge point: distTH fixed at 120 µm, R_ln, ana, B_lmax calibrated
    python calibrate.py --profile 0.012 --validate 120   # forward runs over 120 h at the best point of that profile
    python calibrate.py --profile-summary  # collect the ridge points -> calibration/ridge/ridge.{csv,txt,png}

Since 2026-12: four free parameters, one target each (R_ln -> beta, ana and distTH -> alpha, B_lmax -> bas_share_image),
no priors. ana and distTH are not separable with these data; the ridge of equally good pairs is profiled over
config.PROFILE_VALUES. Outputs in calibration/ridge/ (the earlier calibration in calibration/ is not touched).

We look for the parameter vector x with F(x) = 0, where

    F_i(x) = log(y_i(x) / y*_i) / log(1 + tol_i)

y_i: output i, pooled over N_SEEDS seeds, y*_i: target value, tol_i: accepted relative deviation.
|F_i| <= 1 means "within tolerance". The parameters are searched in the normalised space u in [0,1]
(log-uniform as in design.to_physical), so that steps are comparable between parameters.

Solver: scipy.optimize.least_squares (Trust Region Reflective, box bounds [0,1]). With at least as many
targets as parameters, the minimum of |F|^2 is the root; scipy.optimize.root does not support bounds.
With fewer targets than parameters the solution is not unique: the script then stops
(--allow-underdetermined forces the run). The Jacobian comes from forward differences with a large
step DIFF_STEP (the signal must be clearly above the seed noise); all difference points
are distributed over the cores together. The search stops early as soon as all |F_i| <= 1.

Noise: all evaluations use the same seeds (common random numbers), so differences
between parameter points are less noisy. The standard error of each output comes from a bootstrap
over the seeds: if |y - y*| is below ~2 SE, the deviation is within the noise.

Output in calibration/: evals.csv (every evaluation), jacobian.csv (sensitivities dF_i/du_j, columns
close to 0 = parameter not determined by the targets), best_params.xml (best point). Restartable: finished
runs (runs/<point>/seed_<s>/meta.json) are not simulated again, the solver replays deterministically.
"""
import argparse
import hashlib
import json
import math
import os
import signal
import time
import traceback
import warnings
from collections import Counter
from dataclasses import dataclass
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

import config
import evaluate as ev
import model_hook
from xml_tools import factor_nominal, write_xml

amfd = ev.amfd


# --------------------------------------------------------------------------
# Parameters: the shared list config.PARAMETERS (same ranges as the SA, B13). Free are those with calibrate=True,
# chosen BY HAND after the Morris screening (analyze_morris.py writes a suggestion); the others stay at the nominal value.
# --------------------------------------------------------------------------
PARAMS = [p for p in config.PARAMETERS if p.calibrate]
FIXED_PARAMS = [p for p in config.PARAMETERS if not p.calibrate]
# Priors (since 2026-12 off): with one target per free parameter the targets alone determine them. A prior would decide
# where on the ana-distTH ridge the solution lies; instead the ridge is profiled (--profile). True: literature priors
# (Factor.prior, centre = midpoint, σ = range / 4) and weak priors (centre = nominal, σ = WEAK_PRIOR_SIGMA × search range)
USE_PRIORS = False
WEAK_PRIOR_SIGMA = 0.5


# --------------------------------------------------------------------------
# Targets
# --------------------------------------------------------------------------
@dataclass
class Target:
    output: str                 # see OUTPUTS
    value: float
    tol_rel: float              # accepted relative deviation
    hour: float | None = None   # snapshot outputs only: time [h after t*]
    log: bool = True            # F = log(y/y*)/log(1+tol); False: F = (y - y*)/(tol y*), for outputs that can be <= 0
    # where the value and the tolerance come from. The tolerance should be the experimental uncertainty of the target
    # (e.g. spread between plates or 2 SEM, relative): then |F| <= 1 means "within the experimental uncertainty" and the
    # parameter uncertainty in report.txt (C18) refers to it. "assumption" = set by hand (C16)
    source: str = "assumption"
    # tolerance widened by this factor in the residual (F / widen): for the time courses √(number of time points), since
    # the time points of one replicate are correlated and together should weigh about as much as one target
    widen: float = 1.0
    # "lower": the value is a lower bound (F = 0 above it), e.g. the persistence length of the paper
    bound: str | None = None
    # number of replicates (plates) behind the value: 1 = a single colony (Fig. 2 of the paper: its bands are spatial bootstraps
    # within one colony, not the spread between plates); None = unknown
    replicates: int | None = None
    # spread between plates (relative), for targets from a single colony, which the experiment does not give: estimated from
    # the model, CV of the output between the seeds at the nominal point (phase0_noise.csv), set by hand after Phase 0.
    # Effective tolerance sqrt(tol_rel² + between_cv²)
    between_cv: float = 0.0

    @property
    def tol_eff(self):
        return float(np.hypot(self.tol_rel, self.between_cv))

    def residual(self, y):
        if self.bound == "lower" and y == np.inf:
            return 0.
        if not np.isfinite(y) or (self.log and y <= 0):
            return np.nan
        if self.bound == "lower" and y >= self.value:
            return 0.
        tol = self.tol_eff
        F = np.log(y / self.value) / np.log(1 + tol) if self.log else (y - self.value) / (tol * self.value)
        return F / self.widen

    @property
    def tol_text(self):
        return f"{self.tol_rel:.0%}" + (f" ⊕ CV {self.between_cv:.0%}" if self.between_cv else "") + \
            (f" ×{self.widen:.2f}" if self.widen != 1 else "") + (" (lower bound)" if self.bound == "lower" else "") + \
            (" [1 colony]" if self.replicates == 1 else "")

    @property
    def label(self):
        return self.output if self.hour is None else f"{self.output}@{self.hour:g}h"


# Available outputs. Wave quantities over the window 0..HOURS, pooled over all seeds, same definitions as in the SA
# (evaluate.WAVE_QUANTITIES). Nomenclature: alpha = anastomosis, beta = branching (Oyarte Galvez et al. 2025: the other way round)
WAVE_OUTPUTS = ev.WAVE_QUANTITIES
# Snapshot outputs (mean over seeds) at time Target.hour: config.SNAPSHOT_OUTPUTS
# total_length [cm], active_tips, bas_share, anastomoses (since t*), front_position [mm], spread_r90 [mm],
# max_tip_density [mm^-2]; at config.IMAGE_HOURS also the image graph quantities (evaluate.IMAGE_QUANTITIES)

# A unique solution needs at least as many targets as parameters, and every parameter must clearly affect at least one
# target: R_ln -> beta, ana and distTH -> alpha (together, see --profile), B_lmax -> bas_share_image.
TS = math.sqrt(len(config.IMAGE_HOURS))   # widening of the tolerances of the time courses (correlated time points)
TARGETS = [
    # a(t) and b(t) against t − t_n (Fig. 3b, scaled onto n and ρn): the bands of a are about ±40–50 % per time point,
    # of b about ±30–40 %; the constant is fitted over all points, so somewhat narrower. Fig. 3 shows ONE replicate:
    # replicates=1, between_cv (spread between plates, from the seeds in Phase 0) is added after Phase 0
    Target("alpha", 23.0, 0.30, replicates=1, between_cv=0.0,
           source="Fig. 3b: anastomosis a = α ρ n, ≈ 23 µm/h (their beta); band of a(t) ≈ ±40–50 % per time point (one replicate)"),
    Target("beta", 0.04, 0.30, replicates=1, between_cv=0.0,
           source="Fig. 3b: branching b = β n, ≈ 4 %/h (their alpha); band of b(t) ≈ ±30–40 % per time point (one replicate)"),
    # values read off the figures of Oyarte Galvez et al. 2025 (approximate, check against the data): Fig. 2 and the figure
    # with L_RH, L_BAS, ρ_BAS, anastomoses and Ê_g, Ê_r, Ĉ over t − t* (12 replicates, mean ± s.d.)
    # Fig. 2 shows ONE colony; its bands are spatial bootstraps within a ring (10,000 rectangles) or fit intervals, not the
    # spread between plates. replicates=1; between_cv (spread between plates, from the model's seeds at the nominal point,
    # phase0_noise.csv) is set by hand after Phase 0 — until then 0, i.e. these targets are too strict
    # NOT targets (validation at the best point, config.VALIDATION_WAVE / VALIDATION_OUTPUTS):
    # - K1 (≈ 1400 µm mm⁻², Fig. 2c), K2 (0.1–0.2 mm⁻², Fig. 2b), front_tip_speed (≈ 300 µm/h, Fig. 2d): in the
    #   travelling-wave model of the paper they follow from alpha, beta and v (K1 ≈ beta / alpha)
    # - since the reduction 2026-12 (one target per free parameter): front_velocity (v and v_cv fixed at the measured
    #   values), branch angles (theta fixed at the measured 73° / 80°), persistence length (R_tropismN fixed),
    #   L_RH_image and root_efficiency_rel (no free parameter of their own)
    # ---- image graph at 60 h after t* only (CAL_IMAGE_HOURS; until 2026-12 the time courses at 20, 40, 60 h, each widened
    # by √3), mean of 12 replicates, tolerance from the s.d. band ----
    # BAS share as classified in the experiment (edge < 400 µm, or < 1000 µm ending in a tip, or width < 7 µm and
    # width × length < 9000 µm²); L_BAS (≈ 370 mm at 60 h) follows from L_RH and ρ_BAS and is only an output
    Target("bas_share_image", 0.40, 0.13, hour=60, replicates=12, source="ρ_BAS ≈ 0.40 at 60 h, s.d. ≈ 0.05"),
    # not targets: the total anastomosis count of the paper (faces of the planar image graph, Euler, not fusion events),
    # L_BAS (redundant), anastomosis density ρ_A (not defined in the paper)
]

# between_cv of the targets from a single colony, written by phase0_gate.py after Phase 0 (robust CV between the seeds of
# the noise runs, 1.4826 MAD / |median|). Only targets with replicates=1 whose between_cv is still 0 get the value: a value
# set by hand in TARGETS wins
BETWEEN_CV_FILE = config.RESULTS_DIR / "between_cv.json"


def apply_between_cv(path=None):
    path = Path(path or BETWEEN_CV_FILE)
    if not path.exists():
        return {}
    cvs = json.loads(path.read_text())
    used = {}
    for t in TARGETS:
        v = cvs.get(t.output)
        if t.replicates == 1 and t.between_cv == 0 and v is not None and np.isfinite(v):
            t.between_cv = float(v)
            used[t.label] = t.between_cv
    return used


BETWEEN_CV_USED = apply_between_cv()

# Simulation time after t* [h] = window of the wave quantities (alpha, beta, validation K1, K2, ...) and the ONLY time of the
# image graph (targets and validation at 60 h, the last time point of the paper's time courses). Since 2026-12 60 h instead of
# config.HOURS_HYPHAE = 120 h (the SA keeps 120 h): runtime ~1/4 (it grows about with the square of the time). The image graph
# is computed only at CAL_IMAGE_HOURS (set in __main__, config.IMAGE_HOURS of the SA stays [20, 40, 60])
HOURS = 60
CAL_IMAGE_HOURS = [60]
N_SEEDS = 16                  # seeds per parameter point
SEED0 = config.BASE_SEED + 300_000
DIFF_STEP = 0.15              # difference step in the normalised space
MAX_NFEV = 30                 # max. solver iterations (least_squares: max_nfev, without differences)
MIN_OK = 0.5                  # share of seeds that must reach t*, otherwise the point counts as invalid
NAN_PENALTY = 10.             # F_i for undefined outputs (fit failed), so that the solver keeps going
# True: stop at the first point with all |F| <= 1 (cheap). False (--full): go on to the minimum of |F|² + |z|², so that
# the result does not depend on where the search entered the tolerance region and the ±1σ in report.txt refer to the minimum
STOP_AT_TOLERANCE = True
# True: every new point is simulated together with its difference points (one round of (n+1) × seeds runs instead of two
# rounds, the point alone leaves most cores idle). A rejected trial step wastes its difference runs, the wall time per
# iteration is about halved. Results are the same (deterministic, cached)
SPECULATIVE_JACOBIAN = True
N_BOOT = 200
# Outputs of this setup (reduced parameters, 2026-12) in calibration/ridge/, the earlier calibration in calibration/ stays.
# The runs are shared by all profile points (runs/<key>, key from ALL parameter values written to the XML)
RIDGE_DIR = config.CAL_DIR / "ridge"
RUNS_DIR = RIDGE_DIR / "runs"
CAL_DIR = RIDGE_DIR / "free"      # --profile: RIDGE_DIR / profile_dir(value)
# Version of the raw data (raw.npz) in the key of the runs: increase when model_hook stores new quantities that the
# targets need; old runs are then not reused. 2: branch_new_runner, 3: bas_image_share (BAS share of the image graph),
# 4: t* from the runner length only (as L_RH = 10^2 mm in Oyarte Galvez et al. 2025), 5: image graph at IMAGE_HOURS, tip speeds,
# 6: rings around the barrier crossing point up to RING_RADIUS, 7: hyphal layer 0.02 cm (HYPHAE_LAYER is not in the key,
# the runs with 0.1 cm must not be reused), 8: root / global efficiency as the code of Oyarte Galvez et al. 2025 (nearest root
# node per tip, nodes and pairs without a path left out; AMFNetwork.relativeRootEfficiency method "nearest"),
# 9: tips classified as the experiment (2.5 mm displacement, *_rhimg; comparison outputs *_image),
# 10: Euler faces of the planar skeleton at t* and IMAGE_HOURS (validation anastomoses_euler)
RAW_VERSION = 10


# --------------------------------------------------------------------------
# Parameter space
# --------------------------------------------------------------------------
def spec_nominal(p):
    return factor_nominal(p)


def fixed_value(p):
    """Value of a fixed parameter in the calibration: Factor.cal_value (e.g. a measured angle), else the nominal value."""
    return float(p.cal_value) if p.cal_value is not None else spec_nominal(p)


def profile_dir(value):
    """Folder of one ridge point: distTH in µm."""
    return RIDGE_DIR / f"profile_{config.PROFILE_PARAM}_{value * 1e4:g}um"


def set_profile(value):
    """--profile: the profile parameter is fixed at `value`, the others stay free; outputs in profile_dir(value)."""
    global PARAMS, FIXED_PARAMS, CAL_DIR
    p = next(f for f in config.PARAMETERS if f.name == config.PROFILE_PARAM)
    if not p.low <= value <= p.high:
        raise SystemExit(f"--profile {value}: outside the range of {p.name} [{p.low:g}, {p.high:g}]")
    p.calibrate, p.cal_value = False, float(value)
    PARAMS = [f for f in config.PARAMETERS if f.calibrate]
    FIXED_PARAMS = [f for f in config.PARAMETERS if not f.calibrate]
    CAL_DIR = profile_dir(value)


def prior_spec(p):
    """(centre, σ, kind) on the scale of the parameter (log or linear), or None."""
    if not USE_PRIORS:
        return None
    g = np.log if p.log else (lambda v: v)
    if p.prior is not None:
        lo, hi = p.prior
        return (g(lo) + g(hi)) / 2, (g(hi) - g(lo)) / 4, "literature"
    if WEAK_PRIOR_SIGMA:
        return g(spec_nominal(p)), WEAK_PRIOR_SIGMA * (g(p.high) - g(p.low)), "weak"
    return None


def prior_residuals(u):
    """Additional residuals (g(x) - centre) / σ per parameter with a prior: |z| = 1 means one standard deviation."""
    z = []
    for p, xj in zip(PARAMS, to_phys(u)):
        s = prior_spec(p)
        if s:
            z.append(((np.log(xj) if p.log else xj) - s[0]) / s[1])
    return np.array(z)


def prior_jacobian():
    """dz/du is constant: g(x) is linear in u."""
    rows = []
    for j, p in enumerate(PARAMS):
        s = prior_spec(p)
        if s:
            row = np.zeros(len(PARAMS))
            row[j] = (np.log(p.high / p.low) if p.log else p.high - p.low) / s[1]
            rows.append(row)
    return np.array(rows).reshape(-1, len(PARAMS))


def to_phys(u):
    return [float(np.exp(np.log(p.low) + uj * np.log(p.high / p.low)) if p.log else p.low + uj * (p.high - p.low))
            for p, uj in zip(PARAMS, u)]


def to_unit(x):
    return np.array([np.log(xj / p.low) / np.log(p.high / p.low) if p.log else (xj - p.low) / (p.high - p.low)
                     for p, xj in zip(PARAMS, x)])


def xml_updates(x):
    """Physical parameter values -> {parameter name: value} for xml_tools.write_xml. The fixed parameters are written too
    (fixed_value), as in the SA designs: so anaMinDist (ana_L_scale) follows the actual distTH and theta."""
    return {**{p.name: fixed_value(p) for p in FIXED_PARAMS}, **{p.name: float(xj) for p, xj in zip(PARAMS, x)}}


def write_params(x, path):
    return write_xml(xml_updates(x), path, factors=config.PARAMETERS)


# --------------------------------------------------------------------------
# Simulation and outputs
# --------------------------------------------------------------------------
def last_line(tb):
    lines = [l for l in str(tb).strip().splitlines() if l.strip()]
    return lines[-1].strip()[:300] if lines else "?"


def run_seed(args):
    """One run (in the worker process). Returns (path to raw.npz or None, error message or None)."""
    out = lambda meta: ((str(rdir / meta["snapshots"][0]), None) if meta["sim_status"] == "ok"
                        else (None, last_line(meta.get("error", "?"))))
    updates, seed, rdir, hours = args
    meta_path = rdir / "meta.json"
    if meta_path.exists():
        return out(json.loads(meta_path.read_text()))
    xml_path = write_xml(updates, rdir / "params.xml", factors=config.PARAMETERS)
    meta = {"seed": seed, "hours": hours, "values": updates}
    t0 = time.time()
    try:
        snaps = model_hook.simulate(xml_path, seed, rdir, hours=hours)
        meta.update(sim_status="ok", snapshots=[p.name for p in snaps])
    except Exception:
        meta.update(sim_status="failed", error=traceback.format_exc())
    meta["sim_seconds"] = round(time.time() - t0, 1)
    meta_path.write_text(json.dumps(meta, indent=1))
    return out(meta)


def prepare(sim):
    """Expensive evaluations once per run (fits, snapshots), the bootstrap reuses them.
    The wave fits use the density of the runner tips: in the experiment (Oyarte Galvez et al. 2025, Methods) only
    growing tips count (moved > 40 pixels), BAS tips hardly; Fig. 2/3 show the density of the growing RH tips."""
    hours = sorted({t.hour for t in TARGETS if t.hour is not None} | set(VALIDATION_HOURS))
    return dict(ev.prepare(sim, HOURS), snap={h: ev.snapshot_outputs(sim, h) for h in hours})


VALIDATION_HOURS = sorted({h for v in config.VALIDATION_OUTPUTS.values() for h in v if h in CAL_IMAGE_HOURS})


def validation_outputs(preps):
    """Not fitted: config.VALIDATION_WAVE (pooled as the wave targets) and config.VALIDATION_OUTPUTS (mean over the seeds
    at each hour): {"<output>" or "<output>@<h>h": value}."""
    if not preps:
        return {**dict.fromkeys(config.VALIDATION_WAVE, np.nan),
                **{f"{o}@{h:g}h": np.nan for o, hv in config.VALIDATION_OUTPUTS.items() for h in hv if h in VALIDATION_HOURS}}
    wave = ev.wave_quantities(preps)
    return {**{o: float(wave.get(o, np.nan)) for o in config.VALIDATION_WAVE},
            **{f"{o}@{h:g}h": float(np.nanmean([p["snap"][h].get(o, np.nan) for p in preps]))
               for o, hv in config.VALIDATION_OUTPUTS.items() for h in hv if h in VALIDATION_HOURS}}


def pooled_outputs(preps):
    wave = ev.wave_quantities(preps)   # same definitions as the SA (evaluate.WAVE_QUANTITIES)
    out = {}
    for t in TARGETS:
        if t.hour is None:
            out[t.label] = float(wave[t.output])
        else:
            out[t.label] = float(np.nanmean([p["snap"][t.hour].get(t.output, np.nan) for p in preps]))
    return out


def _outside_at(sim, hour):
    """Share of the growing runner tips beyond RING_RADIUS at `hour` after t* (model_hook.tip_speed_diagnostics), nan without."""
    if "diag_frac_tips_outside_rings" not in sim:
        return np.nan
    h = np.asarray(sim["diag_speed_hours"])
    return float(np.asarray(sim["diag_frac_tips_outside_rings"], dtype=float)[int(np.argmin(np.abs(h - hour)))])


class Converged(Exception):
    pass


class Residual:
    """F(u) and Jacobian for least_squares. All runs of one call (one point or all
    difference points) go to the pool together."""

    def __init__(self, pool, n_seeds, hours):
        self.pool, self.seeds, self.hours = pool, [SEED0 + i for i in range(n_seeds)], hours
        self.records, self.cache, self.point_keys = [], {}, set()
        self.best = None    # (|F|, u, F)
        self.errors, self.eff_errors = Counter(), Counter()   # error messages of the runs and of the root efficiency
        self.n_runs, self.J, self.status, self.t_start = 0, None, "running", time.time()

    def key(self, u):
        upd = sorted((k, round(v, 10)) for k, v in xml_updates(to_phys(u)).items())
        return hashlib.md5(json.dumps([upd, self.hours, list(config.IMAGE_HOURS), RAW_VERSION]).encode()).hexdigest()[:10]

    def evaluate(self, us, kind):
        """F for several points; already computed ones from the cache. kind: one label or one per point."""
        kinds = dict(zip((self.key(u) for u in us), [kind] * len(us) if isinstance(kind, str) else kind))
        todo = list({self.key(u): u for u in us if self.key(u) not in self.cache}.values())
        jobs, owner = [], []
        for i, u in enumerate(todo):
            upd = xml_updates(to_phys(u))
            pdir = RUNS_DIR / self.key(u)
            jobs += [(upd, s, pdir / f"seed_{s}", self.hours) for s in self.seeds]
            owner += [i] * len(self.seeds)
        t0 = time.time()
        results = self.pool.map(run_seed, jobs, chunksize=1)
        minutes = round((time.time() - t0) / 60, 1)
        self.n_runs += len(results)
        self.errors.update(e for _, e in results if e)
        for i, u in enumerate(todo):
            mine = [p for (p, _), o in zip(results, owner) if o == i and p]
            self.cache[self.key(u)] = self.score(u, mine, kinds[self.key(u)], minutes)
        return [self.cache[self.key(u)] for u in us]

    @staticmethod
    def diff_points(u):
        """Step per parameter (backward at the upper bound) and the difference points."""
        h = np.where(u + DIFF_STEP <= 1, DIFF_STEP, -DIFF_STEP)
        return h, [u + h[j] * np.eye(len(u))[j] for j in range(len(u))]

    def score(self, u, paths, kind, minutes):
        labels = [t.label for t in TARGETS]
        preps = [prepare(ev.truncate(model_hook.load_raw(Path(p)), self.hours)) for p in paths]
        self.eff_errors.update(last_line(p["sim"]["root_eff_error"]) for p in preps if "root_eff_error" in p["sim"])
        ok = len(preps) >= MIN_OK * len(self.seeds)
        y = pooled_outputs(preps) if ok else dict.fromkeys(labels, np.nan)
        rng = np.random.default_rng(int(self.key(u), 16) % 2 ** 32)
        boot = [pooled_outputs([preps[i] for i in rng.integers(0, len(preps), len(preps))])
                for _ in range(N_BOOT if ok else 0)]
        se = {n: float(np.nanstd([b[n] for b in boot])) if boot else np.nan for n in labels}
        F = np.array([t.residual(y[t.label]) for t in TARGETS])

        x = to_phys(u)
        z = prior_residuals(u)
        cost = float(np.sum(F ** 2) + np.sum(z ** 2))   # what least_squares minimises (× 2)
        rec = {"eval": len(self.records), "kind": kind, "point": self.key(u), "n_ok": len(preps), "minutes": minutes,
               **{p.name: xj for p, xj in zip(PARAMS, x)}, **{f"u_{p.name}": uj for p, uj in zip(PARAMS, u)},
               **y, **{f"se_{n}": se[n] for n in labels}, **{f"F_{n}": Fi for n, Fi in zip(labels, F)},
               **{f"val_{k}": v for k, v in validation_outputs(preps).items()},
               "norm_F": float(np.linalg.norm(F)), "norm_prior": float(np.linalg.norm(z)), "cost": cost,
               # ring diagnostics for the warnings in report.txt (crossings until t*, share of tips beyond RING_RADIUS)
               "crossings_median": float(np.nanmedian([float(p["sim"].get("n_crossings_tstar", np.nan)) for p in preps]))
               if preps else np.nan,
               "outside_rings_median": float(np.nanmedian([_outside_at(p["sim"], self.hours) for p in preps])) if preps else np.nan}
        self.records.append(rec)
        pd.DataFrame(self.records).to_csv(CAL_DIR / "evals.csv", index=False)
        report(rec)
        if np.all(np.isfinite(F)) and (self.best is None or cost < self.best[0]):
            self.best = (cost, np.array(u), F)
        write_report(self)
        return F

    def targets(self, u):
        """Residuals of the targets (undefined -> NAN_PENALTY); convergence when all targets are within tolerance."""
        if SPECULATIVE_JACOBIAN:   # the difference points in the same round (cached for jac)
            _, pts = self.diff_points(u)
            F = self.evaluate([u] + pts, ["point"] + ["diff"] * len(pts))[0]
        else:
            F = self.evaluate([u], "point")[0]
        self.point_keys.add(self.key(u))
        if not np.all(np.isfinite(F)):
            if len(self.point_keys) == 1:   # the start point
                raise SystemExit("Not all outputs are defined at the start point (fits failed or too many runs "
                                 "without t*). Try more seeds (--seeds) or a longer simulation (--hours).")
            return np.where(np.isfinite(F), F, NAN_PENALTY)
        if STOP_AT_TOLERANCE and np.all(np.abs(F) <= 1):
            self.best = (0., np.array(u), F)   # the result is this point, even if another one had a lower cost
            raise Converged
        return F

    def __call__(self, u):
        """Targets and priors together: this is the residual vector for least_squares."""
        return np.concatenate([self.targets(u), prior_residuals(u)])

    def jac(self, u):
        """Targets: forward differences, all points in parallel, backward at the upper bound. Priors: analytic."""
        F0 = self.targets(u)
        h, pts = self.diff_points(u)
        Fs = self.evaluate(pts, "diff")
        J = np.column_stack([(np.where(np.isfinite(Fj), Fj, F0) - F0) / h[j] for j, Fj in enumerate(Fs)])
        save_jacobian(J)
        self.J = J
        write_report(self)
        return np.vstack([J, prior_jacobian()])


def report(rec):
    pars = ", ".join(f"{p.name}={rec[p.name]:.3g}" for p in PARAMS)
    print(f"\n[{rec['eval']} {rec['kind']}] {pars}  ({rec['n_ok']}/{N_SEEDS} seeds ok)")
    for t in TARGETS:
        n = t.label
        flag = "ok" if abs(rec[f"F_{n}"]) <= 1 else ("within noise" if abs(rec[n] - t.value) <= 2 * rec[f"se_{n}"] else "")
        print(f"   {n:>18}: {rec[n]:10.4g} ± {rec[f'se_{n}']:.2g}  (target {t.value:g} ± {t.tol_text})  "
              f"F = {rec[f'F_{n}']:+.2f}  {flag}")
    print(f"   |F| = {rec['norm_F']:.3f}, |Prior| = {rec['norm_prior']:.3f}", flush=True)


HINTS = {
    "K1": "too few saturated rings with good fits -> longer simulation (--hours 150) or more seeds",
    "K2": "too few rings with a complete tip peak -> longer simulation (--hours 150) or more seeds",
    "wave_width": "as K2", "front_velocity": "as K2",
    "root_efficiency_rel": "root efficiency not computed -> see root efficiency errors",
    "alpha": "too few rings with >= ENCOUNTER_MIN_TIPS tips", "beta": "as alpha (or raw.npz without branch_new_runner)",
    "bas_share_image": "image graph not computed -> bas_image_error in raw.npz (needs config.ROOT_EFFICIENCY and networkx)",
    "L_RH_image": "as bas_share_image",
    "front_tip_speed": "no growing runner tips on the fungal side, or raw.npz without diag_front_tip_speed (speed_error)",
    "branch_angle_rh": "no branches on the fungal side or geometry_error in raw.npz", "branch_angle_bas": "as branch_angle_rh",
    "persistence_length": "no runners longer than PERSISTENCE_MIN_LENGTH on the fungal side or geometry_error",
}


def _fixed_text():
    """Fixed parameters with their values; angles in degrees, cal_value marked with *."""
    def fmt(p):
        v = fixed_value(p)
        s = f"{math.degrees(v):.4g}°" if p.param == "theta" else f"{v:.4g}"
        return f"{p.name}={s}" + ("*" if p.cal_value is not None else "")
    return (", ".join(fmt(p) for p in FIXED_PARAMS) or "none") + "  (* = cal_value, not the nominal value)"


def write_report(r, status=None):
    """calibration/report.txt: state, best point and error analysis, rewritten after every evaluation."""
    if status:
        r.status = status
    labels = [t.label for t in TARGETS]
    recs = pd.DataFrame(r.records)
    L = [f"Calibration, as of {time.strftime('%Y-%m-%d %H:%M')}, runtime {(time.time() - r.t_start) / 3600:.1f} h",
         f"Status: {r.status}"]
    if BETWEEN_CV_USED:
        L.append(f"between_cv from {BETWEEN_CV_FILE.name} (Phase 0 gate): "
                 + ", ".join(f"{k} {v:.3f}" for k, v in BETWEEN_CV_USED.items()))
    if r.status == "running":
        L.append("  (If the job has ended and this still says 'running', it was killed: time limit or node failure. "
                 "Just resubmit, finished runs are reused.)")
    n_pts = int((recs["kind"] == "point").sum()) if len(recs) else 0
    n_prior = sum(1 for p in PARAMS if prior_spec(p))
    n_lit = sum(1 for p in PARAMS if p.prior is not None) if USE_PRIORS else 0
    L += [f"{len(PARAMS)} parameters, {len(TARGETS)} targets, {n_prior} priors ({n_lit} literature)"
          f"{' (UNDERDETERMINED)' if len(TARGETS) + n_prior < len(PARAMS) else ''}, {len(r.seeds)} seeds, {r.hours} h after t*",
          f"Evaluations {len(recs)} ({n_pts} iteration points, {len(recs) - n_pts} difference points), runs {r.n_runs}",
          "Fixed (cal_value, else nominal): " + _fixed_text(), ""]

    if r.best is not None:
        _, u, F = r.best
        b = recs.loc[(recs[[f"u_{p.name}" for p in PARAMS]] - u).abs().max(axis=1).idxmin()]
        L.append(f"Best point (evaluation {b['eval']}, |F| targets = {b['norm_F']:.2f}, |z| priors = {b['norm_prior']:.2f}):")
        z = iter(prior_residuals(u))
        for p, uj in zip(PARAMS, u):
            edge = "  <- AT BOUND" if uj <= 1e-6 or uj >= 1 - 1e-6 else ""
            s = prior_spec(p)
            pz = f"prior {s[2]:<10} z = {next(z):+5.2f}" if s else "no prior"
            L.append(f"  {p.name:>11} = {b[p.name]:<10.4g} [{p.low:.4g}, {p.high:.4g}], nominal {spec_nominal(p):<8.4g} {pz}{edge}")
        L.append("Targets at the best point:")
        for t, Fi in zip(TARGETS, F):
            y, se = b[t.label], b[f"se_{t.label}"]
            flag = "ok" if abs(Fi) <= 1 else ("within noise" if abs(y - t.value) <= 2 * se else "off")
            L.append(f"  {t.label:>20}: {y:10.4g} ± {se:<8.2g} target {t.value:g} ± {t.tol_text}   F ={Fi:+6.2f}  {flag}")
        L.append("Validation at the best point (NOT fitted; model vs. the paper):")
        for o, ref in config.VALIDATION_WAVE.items():
            y = b.get(f"val_{o}", np.nan)
            L.append(f"  {o:>24}: {y:.4g} (paper {ref:g}, ratio {y / ref:.2f})")
        for o, hv in config.VALIDATION_OUTPUTS.items():
            vals = [f"{h:g} h: {b.get(f'val_{o}@{h:g}h', np.nan):.3g} ({ref:g})" for h, ref in hv.items()
                    if h in VALIDATION_HOURS]
            L.append(f"  {o:>24}: " + ", ".join(vals))
        L.append("History of iteration points (cost |F|² + |z|²): " + ", ".join(f"{v:.1f}" for v in recs.loc[recs.kind == "point", "cost"]))
        L.append(f"-> best_params.xml" if (CAL_DIR / "best_params.xml").exists() else "")
    else:
        L.append("No point with all outputs defined yet.")

    L += ["", "CHECKS"]
    n_fail = sum(r.errors.values())
    L.append(f"Failed runs: {n_fail} of {r.n_runs}" + (" -> most frequent errors:" if n_fail else ""))
    L += [f"  {c:4d} x {msg}" for msg, c in r.errors.most_common(5)]
    if len(recs):
        low = recs[recs.n_ok < MIN_OK * len(r.seeds)]
        if len(low):
            L.append(f"  {len(low)} evaluations with fewer than {MIN_OK:.0%} successful seeds (count as invalid)")
        for t in TARGETS:
            nan = int(recs[t.label].isna().sum())
            if nan:
                L.append(f"Undefined: {t.label} in {nan} of {len(recs)} evaluations ({HINTS.get(t.output, '')})")
        for t in TARGETS:
            se = recs[f"se_{t.label}"].median()
            if np.isfinite(se) and 2 * se > t.tol_rel * abs(t.value):
                L.append(f"Noise: {t.label} SE {se:.3g} > half the tolerance -> more seeds or a larger tolerance")
    if r.best is not None:
        zs = iter(prior_residuals(r.best[1]))
        for p in PARAMS:
            s = prior_spec(p)
            zj = next(zs) if s else 0.
            if s and s[2] == "literature" and abs(zj) > 2:
                L.append(f"Conflict with literature: {p.name} is {zj:+.1f} σ from its prior ({p.source}) -> the targets "
                         f"require a different value; check target, model structure or prior")
    if len(recs) and r.best is not None:   # rings at the best point (medians over its seeds)
        from analyze_phase0 import ring_warnings
        b = recs.loc[(recs[[f"u_{p.name}" for p in PARAMS]] - r.best[1]).abs().max(axis=1).idxmin()]
        L += ring_warnings([b.get("crossings_median", np.nan)], [b.get("outside_rings_median", np.nan)], " (best point)")
    if r.eff_errors:
        L.append(f"Root efficiency errors in {sum(r.eff_errors.values())} runs:")
        L += [f"  {c:4d} x {msg}" for msg, c in r.eff_errors.most_common(3)]
    if r.J is not None:
        J = r.J
        col = np.abs(J).max(axis=0)
        dead = [p.name for p, c in zip(PARAMS, col) if c < 0.3]
        if dead:
            L.append("No clear influence on the targets (max |dF/du| < 0.3), determined only by their prior: " + ", ".join(dead))
        for t, row in zip(TARGETS, J):
            top = np.argsort(-np.abs(row))[:3]
            weak = "  <- NO parameter has a clear effect" if np.abs(row).max() < 0.3 else ""
            L.append(f"  {t.label:>20} is driven by " + ", ".join(f"{PARAMS[k].name} ({row[k]:+.2f})" for k in top) + weak)
        sv = np.linalg.svd(J, compute_uv=False)
        L.append(f"Target Jacobian: rank {int((sv > 0.05 * sv[0]).sum())} of {min(J.shape)} "
                 f"(singular values {', '.join(f'{s:.2g}' for s in sv)}); the priors supply the rest")
        L += identifiability(J, r.best[1] if r.best is not None else None)
    if not any(l.startswith(("Failed", "Undef", "Noise", "Root", "No clear", "Conflict", "ATTENTION")) and not l.startswith("Failed runs: 0")
               for l in L[L.index("CHECKS"):]):
        L.append("No issues found.")
    (CAL_DIR / "report.txt").write_text("\n".join(L) + "\n", encoding="utf-8")


def identifiability(J, u_best):
    """C17/C18, from the last target Jacobian J (dF/du) and the priors (linearised, Gauss-Newton):
    - data share per parameter: information from the targets / (targets + prior) = (JᵀJ)_jj / ((JᵀJ)_jj + (PᵀP)_jj).
      Near 1: determined by the targets, near 0: only by its prior (the "calibrated" value is the prior).
    - ±1σ range at the best point from the covariance (JᵀJ + PᵀP)⁻¹ in the normalised space, converted to physical values.
      F is scaled with the tolerances: σ is the parameter change that moves the targets by about one tolerance, i.e. a
      parameter uncertainty in the sense of the experimental uncertainty only if the tolerances are that (C16).
    J comes from the last Jacobian point, which can differ from the best point (linearisation)."""
    P = prior_jacobian()
    JtJ, PtP = J.T @ J, P.T @ P
    data = np.diag(JtJ) / np.maximum(np.diag(JtJ) + np.diag(PtP), 1e-12)
    try:
        sd_u = np.sqrt(np.clip(np.diag(np.linalg.inv(JtJ + PtP)), 0, None))
    except np.linalg.LinAlgError:
        sd_u = np.full(len(PARAMS), np.nan)
    L = ["Identifiability (linearised, last Jacobian): data share = targets / (targets + prior), ±1σ at the best point:"]
    u = u_best if u_best is not None else np.full(len(PARAMS), np.nan)
    for j, p in enumerate(PARAMS):
        lo, hi = (to_phys(np.clip(u - sd_u * e, 0, 1))[j] for e in (1, -1)) if np.isfinite(u[j]) else (np.nan, np.nan)
        hi, lo = max(lo, hi), min(lo, hi)
        flag = "  <- determined by the prior" if data[j] < 0.5 else ""
        L.append(f"  {p.name:>11}: data share {data[j]:.2f}, ±1σ [{lo:.4g}, {hi:.4g}] (σ_u = {sd_u[j]:.2f}){flag}")
    return L


def save_jacobian(J):
    pd.DataFrame(J, index=[t.label for t in TARGETS], columns=[p.name for p in PARAMS]).to_csv(
        CAL_DIR / "jacobian.csv", float_format="%.4g")


# --------------------------------------------------------------------------
# Solving
# --------------------------------------------------------------------------
START = {}   # --start name=value: start point instead of the nominal value (e.g. from a first evaluation)


def calibrate(residual):
    u0 = np.clip(to_unit([START.get(p.name, spec_nominal(p)) for p in PARAMS]), 0.02, 0.98)
    try:
        res = least_squares(residual, u0, jac=residual.jac, bounds=(0., 1.), method="trf",
                            x_scale=1.0, max_nfev=MAX_NFEV, verbose=1)
        F_end = res.fun[:len(TARGETS)]
        status = (f"finished: minimum of targets and priors found, {int(np.sum(np.abs(F_end) <= 1))} of {len(TARGETS)} "
                  f"targets within tolerance (least_squares: {res.message})")
        print(f"\nleast_squares: {res.message}")
        print("Not all targets within tolerance: noise too large, target at the bound of the search range or not "
              "reachable with these parameters -> see report.txt, jacobian.csv and evals.csv.")
    except Converged:
        status = "CONVERGED: all targets within tolerance"
        print("\nConverged: all targets within tolerance.")

    if residual.best is None:
        raise SystemExit("No point with all outputs defined, see CHECKS.")
    _, u, F = residual.best
    x = to_phys(u)
    write_params(x, CAL_DIR / "best_params.xml")
    print("\nBest point:", ", ".join(f"{p.name} = {xj:.4g}" for p, xj in zip(PARAMS, x)))
    print("  F =", ", ".join(f"{t.label} {Fi:+.2f}" for t, Fi in zip(TARGETS, F)))
    at_edge = [p.name for p, uj in zip(PARAMS, u) if uj <= 1e-6 or uj >= 1 - 1e-6]
    if at_edge:
        print("  At the bound of the search range:", ", ".join(at_edge), "-> widen the range?")
    print(f"  -> {CAL_DIR / 'best_params.xml'}")
    write_report(residual, status)
    return x


def profile_summary():
    """Ridge of ana and distTH: the best point (minimum cost) of every profile folder, with targets and validation.
    The data determine only the combination: the ridge is the result, not a single (ana, distTH) pair. Writes
    RIDGE_DIR/ridge.csv, ridge.txt and ridge.png."""
    rows = []
    for d in sorted(RIDGE_DIR.glob(f"profile_{config.PROFILE_PARAM}_*")):
        meta, ev_path = d / "profile.json", d / "evals.csv"
        if not (meta.exists() and ev_path.exists()):
            continue
        recs = pd.read_csv(ev_path)
        fcols = [c for c in recs.columns if c.startswith("F_")]
        pts = recs[(recs["kind"] == "point") & recs[fcols].notna().all(axis=1)]
        if not len(pts):
            continue
        b = pts.loc[pts["cost"].idxmin()]
        rep = d / "report.txt"
        status = next((l[8:] for l in rep.read_text(encoding="utf-8").splitlines() if l.startswith("Status: ")), "?") \
            if rep.exists() else "?"
        free = [p for p in config.PARAMETERS if p.calibrate and p.name != config.PROFILE_PARAM]
        rows.append({config.PROFILE_PARAM: json.loads(meta.read_text())["value"], "eval": int(b["eval"]),
                     "n_evals": len(recs), "cost": b["cost"],
                     "at_bound": ",".join(p.name for p in free if f"u_{p.name}" in b and not 1e-6 < b[f"u_{p.name}"] < 1 - 1e-6),
                     "finished": not status.startswith(("running", "ABORTED")),
                     **{p.name: b[p.name] for p in free if p.name in b},
                     **{c: b[c] for c in recs.columns if c.startswith(("F_", "val_")) or c in {t.label for t in TARGETS}}})
    if not rows:
        raise SystemExit(f"No finished profile points in {RIDGE_DIR} (profile_*/profile.json and evals.csv).")
    df = pd.DataFrame(rows).sort_values(config.PROFILE_PARAM)
    df.to_csv(RIDGE_DIR / "ridge.csv", index=False)

    pn = config.PROFILE_PARAM
    free = [p.name for p in config.PARAMETERS if p.calibrate and p.name != pn and p.name in df]
    val = [c for c in df.columns if c.startswith("val_")]
    L = [f"Ridge of ana and {pn} (calibrate.py --profile), {time.strftime('%Y-%m-%d %H:%M')}",
         f"{pn} fixed per point, {', '.join(free)} calibrated to the minimum of |F|². The targets determine only the",
         "combination of ana and distTH: compare cost and validation along the ridge, not one point.", "",
         f"{pn + ' [µm]':>12} " + " ".join(f"{n:>9}" for n in free) + f" {'cost':>7}  at bound   status"]
    for _, r in df.iterrows():
        L.append(f"{r[pn] * 1e4:12.0f} " + " ".join(f"{r[n]:9.4g}" for n in free)
                 + f" {r['cost']:7.2f}  {r['at_bound'] or '-':<9}  {'finished' if r['finished'] else 'NOT finished'}")
    L += ["", "Targets (F) along the ridge:"]
    for c in [c for c in df.columns if c.startswith("F_")]:
        L.append(f"  {c[2:]:>22}: " + "  ".join(f"{v:+6.2f}" for v in df[c]))
    L += ["", "Validation (model / paper) along the ridge:"]
    refs = {**config.VALIDATION_WAVE,
            **{f"{o}@{h:g}h": ref for o, hv in config.VALIDATION_OUTPUTS.items() for h, ref in hv.items()}}
    for c in val:
        ref = refs.get(c[4:], np.nan)
        L.append(f"  {c[4:]:>28} (paper {ref:g}): " + "  ".join(f"{v / ref:6.2f}" for v in df[c]))
    (RIDGE_DIR / "ridge.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    x = df[pn].to_numpy() * 1e4
    fig, ax = plt.subplots(1, 3, figsize=(16, 4.8))
    for n in free:
        ax[0].plot(x, df[n] / df[n].iloc[0], marker="o", label=f"{n} / {n} at {x[0]:g} µm")
    ax[0].set(xscale="log", yscale="log", xlabel=f"{pn} (µm)", ylabel="relative to the first point",
              title="a) calibrated parameters along the ridge")
    ax[1].plot(x, df["cost"], color="k", marker="o", lw=2, label="cost |F|²")
    for c in [c for c in df.columns if c.startswith("F_")]:
        ax[1].plot(x, df[c] ** 2, marker=".", lw=1, label=f"F² {c[2:]}")
    ax[1].axhline(1, color="0.6", ls=":", lw=1)
    ax[1].set(xscale="log", xlabel=f"{pn} (µm)", ylabel="F²", title="b) fit along the ridge")
    for c in val:
        ref = refs.get(c[4:], np.nan)
        ax[2].plot(x, df[c] / ref, marker="o", lw=1, label=c[4:])
    ax[2].axhline(1, color="0.6", ls=":", lw=1)
    ax[2].set(xscale="log", xlabel=f"{pn} (µm)", ylabel="model / paper", title="c) validation along the ridge (not fitted)")
    for a_ in ax:
        a_.legend(fontsize=6.5)
        a_.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(RIDGE_DIR / "ridge.png", dpi=200)
    print(f"-> {RIDGE_DIR / 'ridge.csv'}, ridge.txt, ridge.png")


def validate(pool, hours):
    """--profile VALUE --validate HOURS: forward runs at the best point of the profile folder (same choice as
    profile_summary: iteration point with the lowest cost), no fitting. Every run is evaluated over the windows 0..60 h and
    0..HOURS, so the same simulations show whether K1, K2 and the front velocity only suffer from the short window.
    Writes validate_<HOURS>h.{txt,csv} in the profile folder, evals.csv and report.txt stay as they are."""
    recs = pd.read_csv(CAL_DIR / "evals.csv")
    fcols = [c for c in recs.columns if c.startswith("F_")]
    pts = recs[(recs["kind"] == "point") & recs[fcols].notna().all(axis=1)]
    if not len(pts):
        raise SystemExit(f"No evaluated point in {CAL_DIR / 'evals.csv'}")
    b = pts.loc[pts["cost"].idxmin()]
    upd = xml_updates([b[p.name] for p in PARAMS])
    key = hashlib.md5(json.dumps([sorted((k, round(v, 10)) for k, v in upd.items()), hours, list(config.IMAGE_HOURS),
                                  RAW_VERSION]).encode()).hexdigest()[:10]
    print(f"Validation of evaluation {int(b['eval'])} (cost {b['cost']:.2f}), {N_SEEDS} seeds, {hours} h after t*, runs in {RUNS_DIR / key}: "
          + ", ".join(f"{p.name}={b[p.name]:.4g}" for p in PARAMS), flush=True)
    results = pool.map(run_seed, [(upd, SEED0 + i, RUNS_DIR / key / f"seed_{SEED0 + i}", hours) for i in range(N_SEEDS)],
                       chunksize=1)
    raws = [model_hook.load_raw(Path(p)) for p, _ in results if p]
    errors = Counter(e for _, e in results if e)
    if len(raws) < MIN_OK * N_SEEDS:
        raise SystemExit(f"Only {len(raws)} of {N_SEEDS} runs ok: {errors.most_common(3)}")

    refs = {**{t.output: t.value for t in TARGETS if t.hour is None}, **config.VALIDATION_WAVE}
    n_rings = ["n_wave_rings", "n_K1_rings", "n_tip_rings"]
    windows = sorted({CAL_IMAGE_HOURS[-1], hours})
    df = validation_rows(raws, windows)
    df.to_csv(CAL_DIR / f"validate_{hours}h.csv", index=False)

    cell = lambda o, w: df[(df.output == o) & (df.window_h == w)].iloc[0]
    L = [f"Validation at {', '.join(f'{p.name}={b[p.name]:.4g}' for p in PARAMS)} (evaluation {int(b['eval'])}), "
         f"{len(raws)} of {N_SEEDS} runs ok, {hours} h after t*, {time.strftime('%Y-%m-%d %H:%M')}",
         "Fixed (cal_value, else nominal): " + _fixed_text(), "",
         "Same runs, evaluated over two windows: value ± SE (ratio to the paper)",
         f"{'':>20} {'paper':>8} " + " ".join(f"{f'0-{w} h':>28}" for w in windows)]
    for o, ref in refs.items():
        cs = [cell(o, w) for w in windows]
        L.append(f"{o:>20} {ref:8.4g} " + " ".join(f"{f'{c.value:.4g} ± {c.se:.2g} ({c.value / ref:.2f})':>28}" for c in cs))
    for o in n_rings:
        L.append(f"{o:>20} {'':>8} " + " ".join(f"{cell(o, w).value:28.0f}" for w in windows))
    L += ["(alpha, beta: targets of the calibration, fitted over 0-60 h. Angles and persistence length come from the end of the",
          " run and are the same in both columns. n_*: rings behind front_velocity, K1 and K2, all runs together)", "",
          "Image graph (mean over the runs ± SE):"]
    for _, c in df[df.output.str.contains("@")].iterrows():
        L.append(f"  {c.output:>26}: {c.value:.4g} ± {c.se:.2g}  (paper {c.paper:g}, ratio {c.value / c.paper:.2f})")
    if errors:
        L += ["", "Failed runs:"] + [f"  {n} x {e}" for e, n in errors.most_common(5)]
    (CAL_DIR / f"validate_{hours}h.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L) + f"\n-> {CAL_DIR / f'validate_{hours}h.txt'}")


def validation_rows(raws, windows):
    """Targets without hour and config.VALIDATION_WAVE over every window 0..w (pooled over the runs, bootstrap SE over the
    runs), image graph outputs at their hours (mean ± SE over the runs). Columns window_h, output, value, paper, se, defined."""
    refs = {**{t.output: t.value for t in TARGETS if t.hour is None}, **config.VALIDATION_WAVE}
    n_rings = ["n_wave_rings", "n_K1_rings", "n_tip_rings"]
    rng = np.random.default_rng(0)
    draws = [rng.integers(0, len(raws), len(raws)) for _ in range(N_BOOT)]
    rows = []
    for w in windows:
        preps = [ev.prepare(ev.truncate(raw, w), w) for raw in raws]
        y = ev.wave_quantities(preps)
        boot = [ev.wave_quantities([preps[i] for i in d]) for d in draws]
        for o in list(refs) + n_rings:
            v = np.array([q[o] for q in boot], dtype=float)
            # share of bootstrap samples in which the quantity is defined: low = the fit hangs on few rings
            rows.append({"window_h": w, "output": o, "value": float(y[o]), "paper": refs.get(o, np.nan),
                         "se": float(np.nanstd(v)) if np.isfinite(v).any() else np.nan, "defined": float(np.isfinite(v).mean())})
    image = {**{o: dict(hv) for o, hv in config.VALIDATION_OUTPUTS.items()}}
    for t in TARGETS:
        if t.hour is not None:
            image.setdefault(t.output, {})[t.hour] = t.value
    for o, hv in image.items():
        for h, ref in sorted(hv.items()):
            v = np.array([ev.snapshot_outputs(raw, h).get(o, np.nan) for raw in raws], dtype=float)
            n = int(np.isfinite(v).sum())
            rows.append({"window_h": h, "output": f"{o}@{h:g}h", "value": float(np.nanmean(v)) if n else np.nan, "paper": ref,
                         "se": float(np.nanstd(v, ddof=1) / math.sqrt(n)) if n > 1 else np.nan, "defined": n / len(raws)})
    return pd.DataFrame(rows)


def check(procs):
    print(f"{len(PARAMS)} parameters, {len(TARGETS)} targets, {N_SEEDS} seeds, {HOURS} h after t*, template {config.TEMPLATE_XML.name}")
    print("Fixed (cal_value, else nominal): " + _fixed_text())
    print(f"Priors: {'on' if USE_PRIORS else 'off (USE_PRIORS = False)'}; outputs in {CAL_DIR}, runs in {RUNS_DIR}")
    for p in PARAMS:
        nom = spec_nominal(p)
        u0 = to_unit([spec_nominal(q) for q in PARAMS])[PARAMS.index(p)]
        sts = "+".join(config.SUBTYPE_NAMES[s] for s in p.subtypes)
        s = prior_spec(p)
        if s is None:
            pr = "no prior"
        else:
            c, w = (np.exp(s[0]), f"×/÷ {np.exp(s[1]):.3g}") if p.log else (s[0], f"± {s[1]:.3g}")
            pr = f"prior {s[2]}: {c:.4g} {w}" + (f" ({p.source})" if p.source else "")
        print(f"  {p.name:>11} ({sts:>10} {'='.join((p.param,) + p.also)}): [{p.low:.4g}, {p.high:.4g}]"
              f"{' log' if p.log else ''}, nominal {nom:.4g} (u = {u0:.2f}) | {pr}")
    for t in TARGETS:
        print(f"  target {t.label:>18} = {t.value:g} ± {t.tol_text}  ({t.source})")
    print(f"between_cv from {BETWEEN_CV_FILE}: " + (", ".join(f"{k} {v:.3f}" for k, v in BETWEEN_CV_USED.items())
                                                    if BETWEEN_CV_USED else "none (file missing or all set by hand)"))
    rounds = math.ceil(len(PARAMS) * N_SEEDS / procs)
    n_runs = (len(PARAMS) + 1) * N_SEEDS
    print(f"Per iteration: 1 point + {len(PARAMS)} difference points = {n_runs} runs, with {procs} cores "
          + (f"{math.ceil(n_runs / procs)} round(s) (point and differences together, SPECULATIVE_JACOBIAN)"
             if SPECULATIVE_JACOBIAN else f"1 + {rounds} rounds"))
    n_prior = sum(1 for p in PARAMS if prior_spec(p))
    print(f"Equations: {len(TARGETS)} targets + {n_prior} priors for {len(PARAMS)} parameters")
    if len(TARGETS) + n_prior < len(PARAMS):
        print(f"\nUNDERDETERMINED: the solution is not unique. Add targets or priors "
              f"(WEAK_PRIOR_SIGMA) or use --allow-underdetermined.")
        return False
    return True


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    ap.add_argument("--allow-underdetermined", action="store_true")
    ap.add_argument("--seeds", type=int, default=N_SEEDS)
    ap.add_argument("--hours", type=float, default=HOURS)
    ap.add_argument("--max-nfev", type=int, default=MAX_NFEV)
    ap.add_argument("--procs", type=int, default=int(os.environ.get("SLURM_CPUS_PER_TASK", os.cpu_count())))
    ap.add_argument("--full", action="store_true", help="do not stop at the first point within tolerance, go on to the minimum")
    ap.add_argument("--profile", type=float, metavar="VALUE",
                    help=f"ridge point: fix {config.PROFILE_PARAM} at VALUE [cm] and calibrate the others to their minimum "
                         f"(implies --full); grid: config.PROFILE_VALUES")
    ap.add_argument("--start", nargs="+", default=[], metavar="NAME=VALUE",
                    help="start point of free parameters (physical values), e.g. --start ana=0.15 R_ln=0.14")
    ap.add_argument("--profile-summary", action="store_true",
                    help="collect the ridge points (calibration/ridge/profile_*): ridge.csv, ridge.png, ridge.txt")
    ap.add_argument("--validate", type=int, metavar="HOURS",
                    help="with --profile: no fitting, forward runs over HOURS at the best point of that profile folder")
    a = ap.parse_args()
    if a.validate is not None:
        if a.profile is None or a.validate < max(CAL_IMAGE_HOURS):
            raise SystemExit(f"--validate HOURS needs --profile VALUE and HOURS >= {max(CAL_IMAGE_HOURS)}")
        set_profile(a.profile)
        if not (CAL_DIR / "evals.csv").exists():
            raise SystemExit(f"No evals.csv in {CAL_DIR}: calibrate this profile point first")
        N_SEEDS = a.seeds
        config.IMAGE_HOURS = sorted({h for hv in config.VALIDATION_OUTPUTS.values() for h in hv} | set(CAL_IMAGE_HOURS))
        config.EXTRA_HOURS = []
        with Pool(a.procs) as pool:
            validate(pool, a.validate)
        raise SystemExit(0)
    if a.profile_summary:
        profile_summary()
        raise SystemExit(0)
    N_SEEDS, HOURS, MAX_NFEV = a.seeds, int(a.hours), a.max_nfev
    if HOURS < max(CAL_IMAGE_HOURS):
        raise SystemExit(f"--hours {HOURS}: the targets need the image graph at {max(CAL_IMAGE_HOURS)} h")
    config.IMAGE_HOURS = list(CAL_IMAGE_HOURS)   # image graph only there (model_hook in the forked workers)
    config.EXTRA_HOURS = []
    STOP_AT_TOLERANCE = not (a.full or a.profile is not None)
    if a.profile is not None:
        set_profile(a.profile)
    for s in a.start:
        name, _, val = s.partition("=")
        p = next((q for q in PARAMS if q.name == name), None)
        if p is None or not val:
            raise SystemExit(f"--start {s}: give NAME=VALUE for a free parameter ({', '.join(q.name for q in PARAMS)})")
        if not p.low <= float(val) <= p.high:
            raise SystemExit(f"--start {s}: outside the range [{p.low:g}, {p.high:g}]")
        START[name] = float(val)
    determined = check(a.procs)
    if not a.check:
        if not determined and not a.allow_underdetermined:
            raise SystemExit(1)
        CAL_DIR.mkdir(parents=True, exist_ok=True)
        if a.profile is not None:
            (CAL_DIR / "profile.json").write_text(json.dumps({"param": config.PROFILE_PARAM, "value": a.profile}))
        with Pool(a.procs) as pool:
            r = Residual(pool, N_SEEDS, HOURS)
            def on_term(*_):   # SLURM sends SIGTERM at the time limit
                raise SystemExit("SIGTERM received, probably the job's time limit. Resubmit, finished runs are reused.")
            signal.signal(signal.SIGTERM, on_term)
            try:
                calibrate(r)
            except BaseException as e:
                msg = str(e) if isinstance(e, SystemExit) else traceback.format_exc()
                write_report(r, f"ABORTED: {msg}")
                raise
