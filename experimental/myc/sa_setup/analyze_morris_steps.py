"""
Phase 1, second evaluation of the Morris design: elementary effects PER STEP instead of complete trajectories.

    python analyze_morris_steps.py            # hyphal factors (design_morris.csv)
    python analyze_morris_steps.py inoculum   # root/inoculum factors
    python analyze_morris_steps.py --no-plots # text output and CSVs only
      -> results/<tag>_steps_indices.csv                 mu*, CI, mu, sigma, noise threshold and n_ee per (time, region, output, factor)
      -> results/<tag>_steps_calibration_suggestion.csv  suggestion as analyze_morris.py, with the number of EEs
      -> results/plots/steps_<prefix>morris_ranking_t<T>.png, ..._musigma_t<T>.png, ..._overview.png

analyze_morris.py only uses trajectories whose k+1 points are all defined (SALib). With failed runs at single points few
or no trajectories stay complete. Here every step of a trajectory whose two points are defined gives an elementary effect
(EE) of the factor changed in that step; mu* = mean |EE|, mu = mean EE, sigma = std EE over these EEs per factor, 95% CI
of mu* by bootstrap over the EEs (normal approximation as SALib). analyze_morris.py is not changed, both can be compared.

Per run outputs: the EE of a step is the mean over the replicates in which both points are defined (shared seed per
replicate), its standard error from the spread of the replicates (factor median for steps with a single replicate).
Pooled outputs (pooled_<tag>.csv): one value per design point, SE of the EE from the bootstrap SE of the two points.
Noise threshold as in analyze_morris.noise_threshold, over the EEs actually used.

Caveat: runs fail mostly in corners of the factor space (no t*, timeout). Steps there drop out, so mu* describes the
part of the space where the model gives a result. n_ee says on how many EEs each index rests.
"""
import sys
import time
import warnings

import numpy as np
import pandas as pd

import analyze_morris as am
import config
from design import morris_problem

MIN_EE = 3        # fewer EEs of a factor: no index (nan)
THIN_EE = 10      # fewer: marked "thin" in the printout
BOOT = 1000       # bootstrap resamples for the CI of mu*


def _step_order(X):
    """Factor changed in each step and |Δ| (normalised). X: (r, k+1, k) -> fi, dx: (r, k) in step order."""
    dX = np.diff(X, axis=1)
    fi = np.abs(dX).argmax(-1)
    dx = np.abs(np.take_along_axis(dX, fi[..., None], -1)[..., 0])
    return fi, dx


def _to_factor_order(a, fi):
    out = np.empty_like(a)
    np.put_along_axis(out, np.broadcast_to(fi, a.shape), a, -1)
    return out


def indices(EE, se, seed):
    """EE, se: (r, k) in factor order, nan where the step is undefined. Morris indices per factor over the defined EEs."""
    k = EE.shape[1]
    res = {m: np.full(k, np.nan) for m in ("mu_star", "mu", "sigma", "mu_star_lo", "mu_star_hi")}
    ok = np.isfinite(EE)
    res["n_ee"] = ok.sum(0).astype(float)
    rng = np.random.default_rng(seed)
    for j in range(k):
        e = EE[ok[:, j], j]
        if len(e) < MIN_EE:
            continue
        res["mu_star"][j] = np.abs(e).mean()
        res["mu"][j] = e.mean()
        res["sigma"][j] = e.std(ddof=1)
        boot = np.abs(rng.choice(e, (BOOT, len(e)))).mean(1)
        conf = 1.96 * boot.std(ddof=1)
        res["mu_star_lo"][j] = max(res["mu_star"][j] - conf, 0.)
        res["mu_star_hi"][j] = res["mu_star"][j] + conf
    s = np.where(ok, se, np.nan)
    s[:, res["n_ee"] < MIN_EE] = np.nan
    res["noise_level"], res["noise_threshold"] = am.noise_threshold(s)
    return res


def per_run_ee(X, Y):
    """Y: (R, r, k+1). EE per step = mean over the replicates with both points defined; SE from their spread."""
    EE_rep = am._elementary_effects(X, Y)                       # (R, r, k), nan if a point is missing
    n_rep = np.isfinite(EE_rep).sum(0)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        EE = np.nanmean(EE_rep, 0)
        sd = np.where(n_rep >= 2, np.nanstd(EE_rep, 0, ddof=1), np.nan)
        sd_fac = np.nanmedian(sd, 0)                            # for steps with a single replicate
    sd = np.where(np.isfinite(sd), sd, sd_fac[None, :])
    se = sd / np.sqrt(np.maximum(n_rep, 1))
    return EE, se


def compute():
    design = pd.read_csv(config.RESULTS_DIR / f"design_{am.TAG}.csv")
    problem = morris_problem(am.FACTORS)
    k = problem["num_vars"]
    X = np.load(config.RESULTS_DIR / f"{am.TAG}_X.npy").reshape(-1, k + 1, k)
    r, kp1, _ = X.shape
    fi, dx = _step_order(X)
    out = pd.read_csv(config.RESULTS_DIR / f"outputs_{am.TAG}.csv").merge(
        design[["run_id", "traj", "step", "rep"]], on="run_id")
    out = out[out.output.isin(am.PER_RUN)]
    R = int(design["rep"].max()) + 1
    rows = []

    def add(key, res, kind):
        for j, n in enumerate(am.NAMES):
            rows.append(dict(zip(am.KEY, key), factor=n, role=am.ROLE[n], kind=kind,
                             **{m: float(res[m][j]) for m in res}))

    for key, s in out.groupby(am.KEY):
        Y = np.full((R, r, kp1), np.nan)
        Y[s.rep.values, s.traj.values, s.step.values] = s.value.values
        EE, se = per_run_ee(X, Y)
        add(key, indices(EE, se, config.BASE_SEED), "per run")

    path = config.RESULTS_DIR / f"pooled_{am.TAG}.csv"
    if path.exists():
        for key, s in pd.read_csv(path).groupby(am.KEY):
            Y, SE = np.full((r, kp1), np.nan), np.full((r, kp1), np.nan)
            Y[s.traj.values, s.step.values] = s.value.values
            SE[s.traj.values, s.step.values] = s.se.values
            EE = am._elementary_effects(X, Y)                   # (r, k), nan if a point is undefined
            se = _to_factor_order(np.sqrt(SE[:, 1:] ** 2 + SE[:, :-1] ** 2) / dx, fi)
            add(key, indices(EE, se, config.BASE_SEED), "pooled")
    else:
        print(f"No {path.name} (python evaluate_pooled.py results/design_{am.TAG}.csv): pooled calibration targets skipped.")

    ind = pd.DataFrame(rows)
    mx = ind.groupby(am.KEY)["mu_star"].transform("max").replace(0, np.nan)
    ind["mu_star_rel"] = ind["mu_star"] / mx
    ind["in_noise"] = ~(ind["mu_star"] > ind["noise_threshold"])
    scale = dict(zip(am.NAMES, am.prior_scale(am.FACTORS)))
    ind["mu_star_prior"] = ind["mu_star"] * ind["factor"].map(scale)
    ind["mu_star_prior_rel"] = ind["mu_star_prior"] / mx
    ind.to_csv(config.RESULTS_DIR / f"{am.TAG}_steps_indices.csv", index=False)
    return ind


def coverage(sub):
    """Number of EEs per factor for each calibration target (calibrate.TARGETS at its time)."""
    if sub.empty:
        return
    tab = sub.groupby("target").n_ee.agg(["min", "median", "max"]).astype(int)
    print(f"\nElementary effects per factor (calibration targets; complete trajectory: {am.TRAJECTORIES} per factor):")
    print(tab.to_string())


def calibration_suggestion(sub):
    """As analyze_morris.calibration_suggestion (all of calibrate.TARGETS), plus the number of EEs behind each target."""
    if sub.empty:
        return
    rows = []
    for p in config.PARAMETERS:
        s = sub[sub.factor == p.name]
        if s.empty:
            continue
        clear = s[(~s.in_noise) & (s.mu_star_rel >= am.SUGGEST_REL)]
        prior_matters = p.prior is None or bool((clear.mu_star_prior_rel >= am.SUGGEST_REL).any())
        suggestion = "free" if len(clear) and prior_matters else \
            ("fix (prior narrow: its uncertainty hardly matters)" if len(clear) else "fix at nominal")
        rows.append({"parameter": p.name, "calibrate_in_config": p.calibrate, "suggestion": suggestion,
                     "max_mu_star_rel": round(float(s.mu_star_rel.max()), 3),
                     "max_mu_star_prior_rel": round(float(s.mu_star_prior_rel.max()), 3) if p.prior else np.nan,
                     "min_n_ee": int(s.n_ee.min()),
                     "targets": ", ".join(f"{o} ({v:.2f}, n={int(n)}{', thin' if n < THIN_EE else ''})"
                                          for o, v, n in clear.sort_values("mu_star_rel", ascending=False)
                                          [["target", "mu_star_rel", "n_ee"]].itertuples(index=False))})
    tab = pd.DataFrame(rows)
    tab.to_csv(config.RESULTS_DIR / f"{am.TAG}_steps_calibration_suggestion.csv", index=False)
    print(f"\nSuggestion for the calibration, EEs per step (μ* above the noise threshold and ≥ {am.SUGGEST_REL:.0%} of the "
          f"largest μ* for a target of calibrate.TARGETS at its time;\nwith a literature prior also the μ* scaled to the "
          f"prior width ≥ "
          f"{am.SUGGEST_REL:.0%}); n = EEs behind the index, thin: n < {THIN_EE}."
          "\nONLY a suggestion: set calibrate=True/False by hand in config.PARAMETERS.")
    with pd.option_context("display.width", 240, "display.max_colwidth", 120):
        print(tab.to_string(index=False))
    am.anastomosis_group(sub)


def plots(ind, t0):
    """Ranking and μ*-σ plots per time, overview. After the text output, so that it is there even if a plot hangs."""
    (config.RESULTS_DIR / "plots").mkdir(parents=True, exist_ok=True)
    am.PREFIX = "steps_" + am.PREFIX          # own plot names, the plots of analyze_morris.py stay
    for t in sorted(ind.time.unique()):
        print(f"plots t = {t:g} h ({time.time() - t0:.0f} s)", flush=True)
        am.plot_ranking(ind, t); am.plot_musigma(ind, t)
    print(f"overview plot ({time.time() - t0:.0f} s)", flush=True)
    am.plot_overview(ind)
    print(f"plots done ({time.time() - t0:.0f} s)", flush=True)


def main(with_plots=True):
    t0 = time.time()
    print(f"reading {config.RESULTS_DIR} and computing the indices ...", flush=True)
    ind = compute()
    print(f"indices computed ({time.time() - t0:.0f} s)", flush=True)
    big = ind[~np.isfinite(ind.mu_star) & ind.n_ee.ge(MIN_EE) | (ind.mu_star.abs() > 1e12)]
    if len(big):   # would make the axes of the plots unusable
        print("Warning: infinite or huge μ* for " + ", ".join(sorted({f"{o}@{t:g}h" for o, t in zip(big.output, big.time)})))
    targets = am.target_subset(ind) if am.TAG != "inoculum" else ind.iloc[:0]
    coverage(targets)
    sub = ind[ind.region == "all"]
    top = sub[~sub.in_noise].groupby("factor").mu_star_rel.max().sort_values(ascending=False)
    print("\nFactors above the noise level in at least one output and time,"
          "\nvalue = largest relative μ* over outputs and times:")
    print(top.round(2).to_string())
    rest = sorted(set(am.NAMES) - set(top.index))
    print(f"\nAbove the noise level in no output: {', '.join(rest) or '-'}")
    ctrl = sub[sub.role == "control"]
    if len(ctrl) and ctrl.mu_star.max() > 0:
        print("\nWarning: the control factor has μ* > 0 -> does the b_prob switch work as expected?")
    if am.TAG != "inoculum":
        calibration_suggestion(targets)
    if with_plots:
        print("", flush=True)
        plots(ind, t0)


if __name__ == "__main__":
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    am.setup(args[0] if args else "morris")
    main(with_plots="--no-plots" not in sys.argv)
