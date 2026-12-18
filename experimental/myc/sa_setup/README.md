# Sensitivity analysis of the hyphal model — Phase 0 + Morris

Framework for a noise test, `dx` convergence and Morris screening on SLURM, for the
Petri dish setup of `petridishsimauto.py` (Oyarte Galvez et al. 2025) with
`tomatoparameters/TwoHyphaePlusBAS.xml` as the nominal model. Fully tested end to end with a toy model
(`dummy_model.py`).

## What you need to adapt

| File | What |
|---|---|
| `config.py` | **factor ranges** (`distTH` still a ±25 % placeholder), possibly `HOURS_HYPHAE`, `SNAPSHOT_HOURS` |
| `slurm/*.sbatch` | activate `~/cpbenv` (additionally needs SALib, scikit-learn, networkx), partition `cpu256`; possibly time/memory |

`model_hook.py` calls `AMFSimulationSetup.makeSimulation` with the parameter file of the run
and stores the quantities per ring and hour as `petridishsimauto.py` does (`raw.npz`).
Changes to the nominal model belong in `TwoHyphaePlusBAS.xml`, not here.

## Everything at once (`slurm/submit_all.sh`)

```bash
cd ~ && bash CPlantBox/experimental/myc/sa_setup/slurm/submit_all.sh --mail <address>   # everything
bash CPlantBox/experimental/myc/sa_setup/slurm/submit_all.sh --no-morris --no-calibration  # Phase 0 + gate report only
bash CPlantBox/experimental/myc/sa_setup/slurm/submit_all.sh --help             # all options
```

The order is set with SLURM dependencies:
1. Smoke test (3 runs), then the smoke gate (`smoke_test.py --report --gate`). If the nominal run is not clean, SLURM
   cancels everything that follows.
2. Phase 0 and the long test (150 h) in parallel.
3. Once both are collected, the **Phase 0 gate** (`slurm/gate.sbatch` -> `phase0_gate.py` -> `results/gate_report.txt`).
   - GO: it starts Morris and the calibration. The calibration uses all parameters with `calibrate=True` and
     `between_cv` from Phase 0 (`results/between_cv.json`, read by `calibrate.py`).
   - STOP: nothing more.
   - In both cases an e-mail to `--mail` / `SA_MAIL` with the report.
   - STOP only when something is badly wrong (thresholds `GATE_*` in `phase0_gate.py`, table in
     `ANLEITUNG_CLUSTER.md`, section 1a).

The designs are each created by a small job (`stage.sbatch`), which then submits the runs (needs `sbatch` from within
jobs). Nothing has to be copied, the sbatch files come directly from the repo.

**Outputs are outside the repository**, in `~/sa_output/` (`config.OUT_DIR`, environment variable `SA_OUT`):
`runs/` (one folder per run), `results/` (designs, output tables, analyses, `plots/`), `calibration/` (evals, report,
runs, `best_params.xml`). All paths `results/...`, `runs/...`, `calibration/...` in this README are relative to it,
including the design paths given on the command line (`results/design_morris.csv` = `~/sa_output/results/design_morris.csv`).
For tests of the chain, `SA_OUT` (or single folders: `SA_RESULTS_DIR`, `SA_RUNS_DIR`, `SA_CAL_DIR`) redirects them.

## Workflow (individual steps)

Like the Petri dish runs, the jobs are submitted from the **home directory**, and
**every Python script runs as a job** (not on the login node). Once:

```bash
cd ~
cp CPlantBox/experimental/myc/sa_setup/slurm/*.sbatch CPlantBox/experimental/myc/sa_setup/slurm/submit_smoke.sh .
cp CPlantBox/experimental/myc/sa_setup/slurm/submit.sh submit_sa.sh
source cpbenv/bin/activate && pip install SALib scikit-learn networkx
mkdir -p slurmOut slurmErr
```

Everything from `~`. Individual Python steps with `sbatch sa_run.sbatch <script> [arguments]`,
their output is in `slurmOut/sa_run-<job>.out`:

```bash
cd ~
sbatch sa_run.sbatch check_config.py         # ranges, nominal values, number of runs, CPU hours

# ---- smoke test: 3 real runs (nominal, all factors low, all high), then a report ----
bash submit_smoke.sh                         # or: bash submit_smoke.sh --quick (12 h after t*)
# report: slurmOut/sa_run-<job>.out -> all OK? runtime and memory -> sim.sbatch

# ---- Phase 0: noise, dx (0.01/0.005), dt, layer, anaMinDist, CRN, sample of the factor space (210 runs) ----
sbatch sa_run.sbatch design.py phase0        # wait until the job has finished
bash submit_sa.sh results/design_phase0.csv  # design path relative to ~/sa_output (SA_OUT)
# collection and analyze_phase0.py run automatically at the end: slurmOut/sa_collect-<job>.out

# ---- test: nominal point over 150 h (LONG_HOURS), roots turned off at t* and roots growing on (10 seeds each) ----
# are the wave fits defined often enough, when do new hyphae stop coming without root growth, from when on do the outputs differ?
sbatch sa_run.sbatch design.py long          # wait until the job has finished
SIMTIME=16:00:00 bash submit_sa.sh results/design_long.csv   # roots on is probably slower: possibly more time
# result: slurmOut/sa_collect-<job>.out (analyze_long.py), windows 60, 90 and 120 h, results/long_roots_compare.csv,
# long_influx.csv and plots/long_influx.png (supply of hyphae per hour). Long runs from before the supply diagnostics
# (raw.npz without diag_*) are reported; delete runs/p0_long_*/ and resubmit to include them

# ---- Phase 1: Morris (r × (k+1) × R runs) ----
sbatch sa_run.sbatch design.py morris        # wait until the job has finished
bash submit_sa.sh results/design_morris.csv
# analyze_morris.py runs automatically at the end, plots in ~/sa_output/results/plots/

# ---- inoculum Morris: root phase, root architecture, placement (r × 6 × R runs, hyphal parameters nominal) ----
sbatch sa_run.sbatch design.py inoculum      # wait until the job has finished
bash submit_sa.sh results/design_inoculum.csv
# analyze_morris.py inoculum runs automatically: results/inoculum_indices.csv, plots/inoculum_*.png and, once the
# hyphal Morris exists, inoculum_vs_hyphae.csv (max μ* root/inoculum / max μ* hyphae per output)
```

**Inoculum Morris** (`config.INOCULUM_FACTORS`): the root phase (`ROOT_DAYS`), the root architecture (tomato as a
stand-in for the root organ culture of *D. carota*, no data on its geometry; factors on `r` and `ln` of all roots) and
the placement of the roots (`seed_pos_x`) have no source. Plus the hyphal emergence density (Schnepf et al.) for comparison.
Question: does the normalisation to t* remove their effect? They may change `wait_days` and the supply of hyphae
(`influx_tstar`, `influx_window`, `influx_decay` from the crossings per hour), but should hardly change the outputs after t*.
Runs with roots turned off at t*, as SA and calibration.

**Ring resolution** (`analyze_rings.py`, no re-simulation): merges every 3 neighbouring rings (15 -> 5, again equal
area) and compares all ring-dependent outputs, per run (SA) and pooled (calibration targets):
`sbatch sa_run.sbatch analyze_rings.py` (Phase 0 noise runs) or `sbatch sa_run.sbatch analyze_rings.py results/design_long.csv long 120`
-> `results/rings_compare_<design>.csv`.

To repeat a step by hand, e.g. after changes to the analysis:
`sbatch sa_run.sbatch analyze_morris.py`.

**Second Morris evaluation, elementary effects per step:** `sbatch sa_run.sbatch analyze_morris_steps.py`.
`analyze_morris.py` (SALib) only uses trajectories whose k+1 points all have a result; with failed runs at single points
few or none stay complete (m5: none for alpha/beta). This script uses every step whose two points are defined, writes
`results/morris_steps_indices.csv` (with `n_ee`, the number of EEs behind each index),
`morris_steps_calibration_suggestion.csv` and `plots/steps_morris_*.png`; the files of `analyze_morris.py` stay. Without
missing points both give the same μ* and σ. Steps in the failure corners drop out: μ* then describes the part of the
factor space where the model gives a result.

**Figures for the paper:** `sbatch sa_run.sbatch plot_paper.py` (after `analyze_morris_steps.py`, only reads finished results)
writes `results/plots/paper/fig_*.pdf` and `.png` (300 dpi): `fig_matrix` (signed μ* of every parameter for ten outputs; `·` within
noise, `±` the direction changes over the factor space, `n/a` fewer than 3 EEs), `fig_ranking`, `fig_musigma`, `fig_time`
(relative μ* over the time after t*, all hyphae) and `fig_response` (mean output per level). After `sbatch sa_run.sbatch
evaluate_runner.py` (runner quantities from raw.npz, no simulation) also `fig_time_runner` (runners only), `fig_ana_theory`
(simulated alpha against the mean-field estimate 2 distTH ana / Δt, all hyphae) and `fig_ana_theory_runner` (runner tips per runner
length; the estimate times ρ_all/ρ_RH, because runner tips can fuse with any hypha), and `fig_rates_threshold`: ranking for alpha and beta with and without
the threshold of `ENCOUNTER_MIN_TIPS` growing runner tips per ring (without it sparse colonies count, so more design points are
defined). `results/plots/paper_all_rings/` has the main figures with alpha and beta without the threshold; the calibration keeps
it. The printout lists the number of EEs per output and the
parameter ranges of the design that was run (they can differ from `config.py`).

If CPlantBox lives elsewhere, set `SA_DIR=/path/to/sa_setup` before `sbatch` or `bash submit_sa.sh`.
After changes to the sbatch files in the repo, renew the copies in the home directory.

Testing locally without a cluster and without the real model:

```bash
export SA_DUMMY=1
python3 design.py phase0
python3 run_one.py results/design_phase0.csv 0-4
python3 evaluate.py results/design_phase0.csv 0-4
```

**Aborted runs** (timeout, node failure): just call `submit_sa.sh` again,
finished runs are skipped. `results/status_*.csv` shows what is missing. Runs without t*
after `MAX_WAIT_DAYS` count as failed (error message in `runs/<id>/meta.json`).

**New outputs / other times:** change `evaluate.py` or `config.SNAPSHOT_HOURS`, then
`cd ~ && bash submit_sa.sh <design> --eval-only`. No re-simulation needed, `raw.npz` contains
all quantities per ring and hour. Network quantities (`AMFNetwork.py`) need the
geometry: set `SAVE_VTP = True` for that.

## Parameters (one list for SA and calibration)

`config.PARAMETERS` defines every parameter once: range (= Morris range = calibration search range), prior, source and
`calibrate` (free in the calibration or fixed at the nominal value). The SA varies all of them plus `config.SA_ONLY`.

| Group | Parameters | Range |
|---|---|---|
| Runner (subType 1) | `R_v`, `R_hlt`, `R_lmax`, `R_ln` (lb = ln), `R_theta`, `R_tropismN`, `R_succ_BAS`, `R_a` | v 0.432–0.72 cm/d, hlt 4–10 d, lmax 2–5 cm (m4: 1.5–5), ln 0.05–0.6 cm (log), θ 50–80°, tropismN 1–8, BAS share of the laterals 0.5–0.95, radius 10–100 µm (log) |
| BAS (subType 2) | `B_v`, `B_b`, `B_hlt`, `B_theta`, `B_tropismN`, `B_a`, `B_lmax` | v as runner, b 0.3–2 /d (log), hlt 3–12 d, θ 50–80°, tropismN 0.5–4, radius 0.5–50 µm (log), lmax 0.01–0.1 cm (log) |
| shared | `ana`, `distTH`, `ana_L_scale` | 0.05–1 (m4/m5: 0.3–1), 0.003–0.05 cm (log), anaMinDist factor 1.5–6 on the derived value (log, nominal 3) |
| SA only | `v_cv`, `cv_scale`, `R_b_ctrl` | CV of v 0.15–0.40, all other dev × 0.5–2 (log), control (b of the runners, no effect with b_prob = 0) |
| geometry (SA only, `config.SA_GEOMETRY`) | `hyphae_layer` | thickness of the hyphal layer on the fungal side 0.005–0.1 cm (log, nominal 0.02 = `HYPHAE_LAYER`), passed to the simulation (`target="sim"`) |

22 factors: 20 trajectories × 23 points × 5 replicates = 2300 runs. Fixed: la, lb of the BAS, tropismT, tropismS, dx, b_prob.

**Layer thickness:** the cellophane is quasi 2D. Layer test (nominal model, t* + 48 h, 3–7 seeds): from 0.02 cm down
anastomoses per tip, branching and network size no longer change systematically; at 0.1 cm (the former nominal) 0.6 ×
the anastomoses per tip and 1.5 × the network. The barrier opening stays as it is (2 mm deep): in thin layers more tips
get stuck in it below the layer (x < b/2, outside the rings, not in the ring outputs; counted in `raw.npz` as
`diag_opening_tips`, `diag_opening_tips_below_layer`).

**First Morris round:** its 13 factors are kept as `config.FACTORS_V1`. Designs without the column `factor_set` (first
round) are run and evaluated with them, so its runs stay usable (e.g. `--eval-only` for the pooled targets). New designs
store `factor_set = v3` (v2: without `hyphae_layer`) and have new run_ids (`p0v5_*`, `m4_*`, `inoc5_*`). The second
Morris round (`m5_*`, `factor_set = v4`) keeps the layer fixed at `HYPHAE_LAYER` = 0.02 cm as the calibration: in `m4` the
layer partly ran at 50 µm (below half the segment length) and 1 mm (outside the quasi-2D cellophane). The nominal
model changed (anaMinDist 3 × derived; 120 h after t*; layer 0.02 cm).

**Order (B14):** Phase 0 (noise, dx, dt, layer, anaMinDist) and the long test -> fix the numerics; Morris (and the
inoculum Morris) -> `analyze_morris.py` writes `morris_calibration_suggestion.csv` (parameters with μ* above noise for
a calibration target; the targets are taken from `calibrate.TARGETS`, each at its time, so the suggestion sees the same
targets as the calibration; until 2026-12 it missed the branch angles, `persistence_length` and `front_tip_speed`). **Only a suggestion:** set `calibrate=True/False` in `config.PARAMETERS` by hand, then calibrate.
The fixed parameters are listed in `calibration/report.txt`.

## Rings

As in Oyarte Galvez et al. 2025 the radial densities are computed against the distance r from the **barrier crossing
point of each run** (median of the hyphal crossings of the barrier until t*, `AMFSimulationSetup.crossingPoint`), in
`N_RINGS` = 15 rings of equal area up to `RING_RADIUS` = 3.2 cm (fits the ring positions r ≈ 11–31 mm of Fig. 2c; derived,
not stated). Areas are computed numerically (`ringsAround`): off centre the dish edge can cut the outer rings.
`RING_CENTER = "dish"` restores the rings around the centre of the dish. `analyze_phase0.py` reports where the crossing
point lies.

**Targets from a single colony:** Fig. 2 shows one colony, its bands are spatial bootstraps within a ring (10,000
rectangles), not the spread between plates. These targets (`replicates=1`: `alpha`, `beta`, `front_velocity`)
get `between_cv`, the CV between the seeds at the nominal point that `analyze_phase0.py` prints, entered by hand after
Phase 0: effective tolerance √(tol² + between_cv²).

## Outputs

| Kind | Outputs | Time |
|---|---|---|
| quantities, per run | `total_length` [cm], `active_tips`, `bas_share`, `anastomoses` (since t*), `front_position` (tip-weighted radius, mm), `spread_r90`, `max_tip_density` | 10, 20, 30, 40, 60, 90, 120 h after t* (`SNAPSHOT_HOURS`) |
| wave, per run | `front_speed` [mm/d], `encounter_C` | 0–120 h, stored at 120 h |
| wave, pooled per design point | `alpha` [µm/h], `beta` [h⁻¹], `front_velocity` [mm/d] (targets), `K1` [µm mm⁻²], `K2` [mm⁻²] (validation), `wave_width` [h] | 0–120 h, stored at 120 h |
| image graph, per run | `root_efficiency_rel`, `bas_share_image`, `L_RH_image`, `L_BAS_image` [mm], `bas_share_subtype_image`, `ana_per_length_rh`, `ana_per_length_total` | 20, 40, 60 h after t* (`IMAGE_HOURS`) |

The image graph quantities are computed in `model_hook` from the final plant with the segments created until 20, 40 and
60 h after t* (planar graph as the image analysis, `AMFNetwork.getPlanarNetwork(t_max=...)`). The calibration uses their
time courses as targets at these times, read off the figures of Oyarte Galvez et al. 2025. The total anastomosis count
(Fig. 4) is no target (since 2026-12); `model_hook` stores the Euler faces of the planar skeleton quietly in `raw.npz`
(`euler_*`) for a later comparison.

**One definition for SA and calibration** (`evaluate.WAVE_QUANTITIES`, `evaluate.wave_quantities`): as Figs. 2 and 3 of
the paper, the wave quantities use the runners only: tips are the growing runner tips, ρ is the runner length density
(`evaluate.RHO_KEY`, until 2026-12 all hyphae) in K1, `front_velocity` (arrival t_n, sigmoid fit) and alpha.
**Calibrate the rates, validate the wave:** targets are `alpha`, `beta` and `front_velocity`; K1, K2 and
`front_tip_speed` follow from them in the travelling-wave model (K1 ≈ beta / alpha) and are validation only
(`config.VALIDATION_WAVE`, in `calibration/report.txt`).
**Nomenclature:** `alpha` = anastomosis (a = α ρ n, target ≈ 23 µm/h), `beta` = branching (new runner tips per growing
runner tip and hour, target ≈ 4 %/h). Oyarte Galvez et al. (2025) use the letters the other way round.

The wave fits come from `AMFDensities` with the quality criteria of `petridishstats.py` (R², saturation, at least
3 rings). Per run they fail too often for Morris, so the calibration targets are **pooled per design point** over its
replicates, as the calibration pools over its seeds (`evaluate_pooled.py` -> `results/pooled_<design>.csv`, runs
automatically in `collect.sbatch`; noise level from a bootstrap over the replicates). `bas_share` is a target too
(snapshot at 120 h, per run).

**Simulated time (`HOURS_HYPHAE` = 120 h after t*):** the Phase 0 long test showed that K1 and K2 only reach the
experimental values at about 120 h (nominal K1 763 -> 1422 µm mm⁻², K2 0.071 -> 0.151 mm⁻² between 60 and 120 h), so the
wave fits run over 0–120 h. The image graph targets stay at 20/40/60 h (time course of the figures). The long test runs
`LONG_HOURS` = 150 h (image graph additionally at 150 h; 150 instead of 180 h because the runtime grows about with the
square of the simulated time). Run ids changed to `p0v5_*`, `m4_*` and `inoc5_*` (anaMinDist 3 × derived, layer 0.02 cm); Phase 0 has to
be rerun with 120 h, the runtime per run is about 1.6 h (nominal median of the long test). Per run the wave quantities are still in `outputs.csv` as diagnostics, with the number of rings
behind the fits (`n_wave_rings`, `n_K1_rings`, `n_tip_rings`) and `wait_days`.

## Design decisions

- **The `value`s are varied.** With `DEV_MODE = "relative"`, `dev` is scaled
  proportionally (constant CV). Exception `v_cv`: sets dev of v to CV × v, for both subtypes.
- **Shared factors** (`distTH`, `ana`, `v_cv`) are written to runner and BAS.
- **b_prob as structure, not as a factor.** b is only read during tip splitting
  (`Hyphae.cpp`), so `R_b_ctrl` is a **control factor**: it must give μ* = 0.
- **No abort on a stalling front** (`MIN_GROWING_TIPS = None`): in the SA a
  slow front is a result, not an error. Runs are only aborted without t*.
- **`dx` only in Phase 0** (convergence test), never in the sensitivity analysis.
- **Shared seeds along a trajectory** (common random numbers): elementary
  effects are differences, equal seeds remove a large part of the noise.
- **Noise level from the replicates:** every replicate is its own consistent
  trajectory. The spread of the EEs between replicates gives, per factor, the μ*
  that pure seed noise would produce. Factors with μ* ≤ 2 × this level count as
  "within noise" (column `in_noise`, black tick in the ranking plot).
- **μ* in normalised units:** output change per traversal of the factor range,
  comparable between factors. `mu_star_rel` additionally normalises per output.
- **Morris via SALib** (`pip install SALib`): design with `SALib.sample.morris`
  (trajectory selection by maximum spread, `local_optimization`), analysis with
  `SALib.analyze.morris` on the replicate mean. Factors are sampled on `[0,1]`
  and converted in `design.to_physical` (also log-uniform). Only the noise level
  is computed here, because SALib does not return the individual EEs.
- **Failed runs:** a replicate of a trajectory only counts if all k+1
  points exist; a trajectory counts if at least one replicate is complete.

## What Phase 0 decides

- `phase0_noise.csv`: CV per output. With a high CV (> ~0.3), rather increase `MORRIS_REPLICATES`.
  Column `frac_zero` shows sparsely populated outputs.
- `phase0_dx.csv`: if the nominal `dx` deviates significantly (> 2 %) from the finest, `dx`
  is too coarse. Check especially for anastomoses (distTH = dx) and BAS (lmax ≈ 3 × dx).
  A small dx costs a lot of runtime: increase `--time` in `sim.sbatch` for it.
- `phase0_dt.csv`: the same for the time step (1 h, 0.5 h, 0.25 h; `config.PHASE0_DT_STEPS_PER_DAY`). **dt = 1 h is
  fixed as part of the model** (image interval of the experiment); the calibrated parameters hold for dt = 1 h.
  Isolated tests (8 seeds, identical state at dt = 1 h, then 2 d at 1 / 0.5 / 0.25 h): branching per tip and the root
  phase do not depend on dt; with anaMinDist = 1 × derived young laterals fuse with their own parent/child near the
  branching point (38 % of the anastomoses at 1 h, 91 % at 0.25 h, rate per tip ×8) -> nominal `ana_L_scale` = 3,
  from which the anastomosis rate per tip agrees at all dt. Remaining: the network after 2 d is ~15 % smaller at
  0.25 h without anastomosis (tip growth per time −6 %) and ~25 % with it. `phase0_dt.csv` documents this at the
  nominal point. Small dt costs runtime roughly ∝ steps: increase `--time` in `sim.sbatch`.
- `phase0_layer.csv`: thickness of the hyphal layer on the fungal side (0.1 / 0.05 / 0.02 cm,
  `config.PHASE0_LAYER_VALUES`) vs. the thinnest, closest to the quasi-2D cellophane. Check `alpha`, `anastomoses`,
  `encounter_C`; aborts in thin layers show up in `phase0_status.csv`.
- `phase0_anaL.csv`: minimal path length along the mycelium for anastomosis (`anaMinDist`) as a factor on the derived
  value distTH / sin θ + 2 dx (≈ 0.032 cm). Nominal 3 (≈ 0.095 cm, explicit in the template; `-1` would derive ×1),
  compared with ×1 (fusions with the own parent), 1.5 and 6 (ends of the factor range `ana_L_scale`).
- `frozen_share` (all designs, from the diagnostics): share of the tips on the fungal side that are frozen because an
  ancestor reached its lifetime `hlt` (`Hyphae::simulate` simulates the children of a hypha only while it is alive).
  Grows with the waiting time until t*.
- `phase0_crn.csv`: common random numbers. `PHASE0_CRN_PARAM` moved by the calibration step (0.15 normalised), once with
  the seeds of the noise runs, once with independent seeds: sd of the difference same / independent seeds. Clearly < 1:
  shared seeds remove noise in the calibration differences and the Morris steps; ~1: the runs decorrelate, more seeds needed.
- `phase0_bas_share.csv`: BAS share by sub type vs. as the experiment classifies the image graph (C15).
- `phase0_status.csv`: how many of the 20 random points in the factor space reach t*, and how
  long they run. Many aborts: ranges too wide, otherwise whole trajectories go missing in Morris.
- Runtime and memory: adjust `--time`/`--mem` in the sbatch files.

## Results

- `results/morris_indices.csv`: μ*, CI, μ, σ, noise level per `time × region × output × factor`
- `results/plots/morris_ranking_t*.png`: μ* with bootstrap CI (SALib: μ* ± half-width) per output
- `results/plots/morris_musigma_t*.png`: μ* vs. σ (σ ≳ μ*: nonlinear/interactions)
- `results/plots/morris_overview.png`: relative sensitivity of all outputs and times

`beispiel_dummy/` contains plots from a test run with the toy model.
They only show the format, their content means nothing.

## Calibration (`calibrate.py`)

**Current setup (2026-12, reduced): four free parameters, one target each, no priors** (`USE_PRIORS = False`):
R_ln -> `beta`, B_lmax -> `bas_share_image` at 60 h, ana and distTH -> `alpha`. **Only 60 h after t\*** (`calibrate.HOURS`,
`CAL_IMAGE_HOURS`): simulation, window of the wave quantities and image graph (targets and validation at 60 h only),
~1/4 of the runtime of 120 h. The SA (Morris) keeps `config.HOURS_HYPHAE` = 120 h and `IMAGE_HOURS` = 20/40/60 h; the
calibration sets them only when it runs itself. Without distTH fixed (no `--profile`) 3 targets meet 4 parameters: the
check stops as underdetermined, which is the ridge. Fixed: R_v = B_v = 0.576 cm/d
(measured 240 µm/h), R_theta 73° and B_theta 80° (measured, `Factor.cal_value`; the SA keeps the nominal 60°),
R_succ_BAS 0.75, R_hlt 8 d, R_tropismN 4, B_b 0.96 /d and the other fixed ones at their nominal values. All fixed values are
written into the XML (as in the SA designs), so anaMinDist (`ana_L_scale` × derived) follows the actual distTH and theta.
Validation only (`config.VALIDATION_WAVE`, `VALIDATION_OUTPUTS`): K1, K2, front_tip_speed, front_velocity, branch angles,
persistence length, L_RH_image, root and global efficiency, cost.
**ana and distTH** act on alpha almost only as a product (α ≈ ana × encounter rate at distTH), the data do not separate them.
No prior decides between them: the **ridge** is profiled. `--profile <distTH>` fixes distTH and calibrates R_ln, ana,
B_lmax to the minimum (implies `--full`); `--profile-summary` collects all points into `calibration/ridge/ridge.{csv,txt,png}`
(calibrated values, cost, F per target and validation along the ridge). Outputs in `calibration/ridge/` (runs shared in
`ridge/runs/`), the earlier calibration in `calibration/` is not touched.

```bash
cd ~
for v in 0.003 0.006 0.012 0.025 0.05; do      # config.PROFILE_VALUES, 30–500 µm
    sbatch --cpus-per-task=64 calibrate.sbatch --profile $v
done
sbatch sa_run.sbatch calibrate.py --profile-summary   # after (or during) the runs
```

**Validation over a longer window:** `calibrate.sbatch --profile 0.012 --validate 120` runs 16 seeds over 120 h at the best
point of that profile folder (no fitting) and evaluates the same runs over 0–60 h and 0–120 h: are K1, K2 and
front_velocity off, or is 60 h too short for their fits? Output `validate_120h.{txt,csv}` in the profile folder.

The text below describes the general method and the earlier 11-parameter setup with priors.

Root finding `F(x) = 0` with `F_i = log(y_i / y*_i) / log(1 + tol_i)`. A target counts as
reached when |F_i| ≤ 1. Solved with `scipy.optimize.least_squares` (TRF, box bounds)
in the normalised parameter space. The Jacobian comes from large forward differences (≈ 0.15),
all difference points run at the same time. The search stops as soon as all targets are within tolerance.

Parameters: those of `config.PARAMETERS` with `calibrate=True` (all 18 by default, set by hand after the Morris
screening; the others stay at the nominal value). Separate for runner/BAS (v, hlt, theta, ln, lmax, tropismN, radius a,
BAS share of the runner successors, b and lmax of the BAS: a BAS segment splits only while it grows, so `b · lmax / v`
sets the size of the BAS), shared: ana, distTH, `ana_L_scale`. lb of the runners is coupled to ln, la stays fixed.
Targets and tolerances are read off the figures of Oyarte Galvez et al. 2025 (`Target.source`; approximate). t* is, as
in the paper, the time at which the runner length behind the barrier reaches 10 cm (`crossing_subtype = 1` in
`makeSimulation`). Time courses at 20/40/60 h after t* (runner length and BAS share as the image analysis classifies
them, root efficiency) are targets, L_BAS only an output; the total anastomosis count is no target. The anastomosis density ρ_A is not defined in the
paper: computed in two variants (`ana_per_length_rh`, `ana_per_length_total`) for comparison only, no target.
Fig. 2 and Fig. 3 show one replicate each: front_velocity, alpha and beta have `replicates=1`
and get `between_cv` from Phase 0.
Current targets: `alpha` (anastomosis) 23 µm/h, BAS share 0.38 (`bas_share_image`: classified as in
the experiment from the edges of the planar image graph, edge < 400 µm, or < 1000 µm ending in a tip, or width < 7 µm
and width × length < 9000 µm², `AMFNetwork.basShareImage`), `beta`
(branching) 4 %/h (new runner tips per growing runner tip and hour, `branch_new_runner` in `raw.npz`),
wave speed 280 µm/h (all Oyarte Galvez et al. 2025) and relative root efficiency
≈ 0.5: (E_r − E_r,MST)/(E_r,DT − E_r,MST) between tips/BAS attachment sites and root nodes (≤ 5 mm
from the barrier), at the end of the simulation (`AMFNetwork.relativeRootEfficiency`, can be switched off via
`config.ROOT_EFFICIENCY`). As in the analysis code of Oyarte Galvez et al. 2025: per tip only the nearest root node
(shortest path in the network), E = mean(straight line / path); DT to the same root node, MST to its own nearest one;
tips without a path to any root node are left out (otherwise a network of separate colonies, early after t*, falls
below the MST). Ê_g likewise over the pairs with a path in the network. Diagnostics `root_eff_T_connected`,
`root_eff_n_components`; the former all-pairs definition: `method="all_pairs"`.
Growing tips are classified twice, as the lengths: by sub type (runner / BAS, used by the wave targets) and as the
experiment does it (Methods: RH tip if its final position is more than 2.5 mm from its initial position, else BAS;
`config.RH_TIP_DISPLACEMENT`, `AMFDensities.imageTipClassifier`, final position = end of the simulation). The second gives
`active_tips_rhimg`, `ana_new_rhimg`, `branch_new_rhimg` in `raw.npz` and the comparison outputs `alpha_image`,
`beta_image`, `K2_image`, `wave_width_image`, `rh_image_per_runner_tip`, `tip_share_bas_image` (no SA outputs, no targets).
Short runner laterals that fuse or stop early and tips born shortly before the end count as BAS there. As in the experiment, a planar graph seen from above is evaluated
(`AMFNetwork.getPlanarNetwork`): all hyphal segments on the fungal side projected onto the x-y plane, every
crossing of two segments becomes a node (degree 4 in the image skeleton).
Because 7 targets do not determine 18 parameters uniquely, every parameter has a **prior**, an
additional residual z = (x − centre)/σ (log for log parameters). Literature priors (`Factor.prior`, range
= ±2σ) exist for R_v, B_v, R_hlt, R_ln, R_theta, B_theta, B_hlt, B_a (BAS diameter 2–10 µm, Bago 1998) and R_a
(radius 50 µm, Schnepf 2017, prior 25–100 µm; lower bound of the search range 10 µm, Bago 1998), and an assumed one for
`ana_L_scale` (1.5–6, nominal 3 × the derived anaMinDist). All others have a weak
prior around the nominal value (σ = `WEAK_PRIOR_SIGMA` × search range). Parameters that no target acts on
thus stay at the nominal value. The report flags literature priors from which the solution deviates by more than 2σ.
All evaluations use the same seeds (CRN), the outputs are pooled over the seeds, the
standard error comes from a bootstrap. Parameters, search ranges and priors are in `config.PARAMETERS`, targets and
tolerances at the top of `calibrate.py` (`TARGETS`, with `source`: most tolerances are still assumptions, they should be
the experimental uncertainty of the target).

`report.txt` also lists per parameter the **data share** (information from the targets / (targets + prior): near 0 means
the "calibrated" value is its prior) and a **±1σ range** at the best point (linearised, from the last Jacobian; σ is the
change that moves the targets by about one tolerance). By default the search stops at the first point with all targets
within tolerance; `--full` goes on to the minimum of the cost.

```bash
cd ~ && cp CPlantBox/experimental/myc/sa_setup/slurm/calibrate.sbatch .
sbatch sa_run.sbatch calibrate.py --check    # ranges, start point, number of evaluations
sbatch calibrate.sbatch                      # 128 cores, 16 seeds per evaluation
```

Results in `calibration/`: **`report.txt`** (rewritten after every evaluation, also after an abort:
status, best point, targets, failed runs with error messages, undefined outputs, noise,
parameters without influence, Jacobian rank), `evals.csv` (every evaluation with values, SE, F),
`jacobian.csv` (sensitivities dF/du, rewritten after every Jacobian),
`best_params.xml`. Restartable: submit the same command again.
Local test: `SA_DUMMY=1 python3 calibrate.py --seeds 8`.

## Literature

- Morris (1991), *Technometrics* 33:161–174
- Campolongo, Cariboni, Saltelli (2007), *Environ. Model. Softw.* 22:1509–1518 (μ*, trajectory selection)
- Oyarte Galvez et al. (2025): experimental setup, tip speed 240 µm/h
