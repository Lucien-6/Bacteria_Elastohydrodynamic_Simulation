# Validation

Reviewer checks, literature comparisons, performance benchmarks, the pilus-thermal ensembles, and the drivers that regenerate every figure, table and movie of the BacEHD paper. CPC Program Summary metadata is in [`PROGRAM_SUMMARY.md`](PROGRAM_SUMMARY.md).

From MATLAB, with the repository root as the current folder:

```matlab
addpath('validation')
run_cpc_tests('SkipExternal', true)   % 22 built-in checks (~42 s); adds the saved 10 s trajectory row when that pair is present
run_cpc_tests                         % 22 built-in + 4 literature benchmarks (~7 min)
cpc_ito_drift                         % antithetic check of the Tier-1 Ito drift, Eq. (11) (~4 min)
cpc_tier2_drift                       % antithetic check of the Tier-2 joint Ito drift
cpc_performance_benchmark             % operator and end-to-end timing (~8 min)
cpc_parallel_and_flowfield_benchmark  % parfor and GPU flow-field timing (~41 min)
cpc_reciprocity_audit                 % mixed-regularisation audit, Table S2 (~10 s)
cpc_root_gap_sensitivity              % root-gap sensitivity, Fig. S10 (~5 min)
```

`run_cpc_tests` adds `src/`, `validation/reference/`, `validation/thermal/`, `chlamydomonas/`, and the bundled S2 Sampling Toolbox to the path.

## Layout

| Path | Role |
| --- | --- |
| `run_cpc_tests.m` | Short pass/fail suite written up as the CPC test run. Reports go to `output/cpc_package/`. |
| `run_cpc_external_checks.m` | Johnson slender-body helix, clamped-cantilever relaxation, nonlinear uniform-flow elastica, and 3-D twirling-to-whirling buckling. |
| `cpc_reciprocity_audit.m` | Mixed-regularisation reciprocity, dissipation, and cross-block symmetrisation audit across all four microbial cell models (Table S2). |
| `cpc_performance_benchmark.m`, `cpc_parallel_and_flowfield_benchmark.m` | Section 5 timings (Fig. 7, Table S5). Tables go to `output/cpc_checks/`. |
| `cpc_ito_drift.m` | Antithetic, sampling-free check of the Tier-1 Itô drift, Eq. (11): offset rigid sphere and a capsule with one pilus. |
| `cpc_tier2_drift.m` | Antithetic check of the Tier-2 joint Itô drift under held-load compensation (Sec. 2.4, Note S1.4). |
| `cpc_walker_comparison.m` | Same-problem comparison (uniform-flow elastica) with the code of Walker et al. (2020), Sec. 5.2 & Table S6; needs a clone of https://gitlab.com/bjwalker/3d-filaments (commit `0ba2b5d`) in `external/3d-filaments`. |
| `cpc_body_filament_reference.m`, `cpc_hu_chlamy.m`, `cpc_gutierrez_chlamy.m` | Coupled body--flagellum free-swimming reference benchmarks (Fig. 5, Note S3.5). |
| `cpc_root_gap_sensitivity.m` | Root-gap factor and body-mesh decoupling sensitivity sweep (Fig. S10, Note S3.5). |
| `cpc_lagged_jacobian_fallback.m`, `cpc_tier2_jacobian_check.m`, `cpc_tier2_trajectory_check.m` | Lagged-Jacobian fallback check (22nd check in `run_cpc_tests.m`), bent-frame true-RHS Jacobian residual check, and optional same-seed 10 s Tier-2 trajectory regression check. |
| `reference/` | Loads used only by the helix and cantilever checks: project RSS (`rss_line_load`, `rss_body_line_load`), Johnson slender-body theory (`slender_body_load`), and Gray–Hancock resistive-force theory (`rft_helix_load`); `walker2020/` holds the uniform-stream `background_flow.m` used with the code of Walker et al. |
| `thermal/` | Pilus-thermal acceptance ensembles behind Fig. 6 (`pba_*`) and `pba_hold_ablation` (modal mobility with and without the hold of the non-thermal modes, Note S1.4). Not part of the 42 s reviewer suite. |
| `paper/` | Publication case suite and production drivers behind the remaining figures and tables (see below), including `paper_brownian_short_lag` (short-lag diffusivity of the Fig. S6 ensembles) and `paper_ecoli_resolution` (segment-density check of the E. coli swimmer, Note S3.4). |

## Reproducing the paper

[`reproduce_paper.m`](../reproduce_paper.m) in the repository root runs every driver in dependency order. Long stages are resumable; repeat the same call after an interruption.

```matlab
reproduce_paper('DryRun', true)          % plan, outputs already present, requirements
reproduce_paper('Stages', 'reviewer')    % tests, external, performance, reciprocity (~24 min)
reproduce_paper                          % everything (see the times below)
reproduce_paper('SkipFDT', true)         % leave out the tier-3 thermal FDT ensembles (~4 d)
```

| Stage | Paper items | Drivers | Time* |
| --- | --- | --- | --- |
| `tests` | Table S4 (22 built-in checks), Note S4, Itô drift of Sec. 2.4 | `run_cpc_tests`, `cpc_ito_drift`, `cpc_tier2_drift` | 10 min |
| `external` | Figs. 3–4, S5; Table S4 (external rows) | `run_cpc_external_checks` | 6 min |
| `coupled_refs` | Fig. 5, Note S3.5 (Higdon/Hu/Gutierrez refs) | `cpc_body_filament_reference`, `cpc_hu_chlamy`, `cpc_gutierrez_chlamy` | < 1 min |
| `root_gap` | Fig. S10, Note S3.5 (root-gap sensitivity) | `cpc_root_gap_sensitivity` | 5 min |
| `comparison` | Sec. 5.2, Table S6 | `cpc_walker_comparison` (code of Walker et al. in `external/3d-filaments`) | 17 min |
| `performance` | Fig. 7(a–b); Table S5 | `cpc_performance_benchmark` | 8 min |
| `reciprocity` | Table S2, Note S2.2 | `cpc_reciprocity_audit` | 0.2 min |
| `suite` | Fig. 8(a–c), Figs. S1–S4, S6–S7; Table 2 (SED rows) | `paper/paper_run_stages` → `paper_collect` → `paper_brownian_short_lag`, `paper_fdt_linear`, `paper_fdt_shape_average` | 0.8 h + 3.6 d |
| `thermal` | Fig. 6; hold ablation of Note S1.4 | `thermal/pba_run_all`, `pba_analyse`, `pba_hold_ablation` | 2.0 h |
| `cyano` | Fig. 8(d); Table 2 (Brownian rows); Movie S2 data | `paper/paper_run_compare_thermal`, `paper_cyano_thermal_comparison` | 4.3 h |
| `cyano_ensemble` | Sec. 6.1, Note S3.3 long-run equipartition (12 × 10 s) | `paper/paper_cyano_thermal_ensemble` | 32 h |
| `ecoli` | Fig. 9; Table 2; Movies S3–S4 data; resolution check of Note S3.4 | `paper/paper_run_ecoli`, `paper_ecoli_resolution` | 35 min |
| `parallel` | Fig. 7(c–d); Table S5 (parfor and GPU rows) | `cpc_parallel_and_flowfield_benchmark` | 41 min |
| `chlamy` | Fig. 10, Figs. S8–S9; Table 2; Movie S5 | `chlamy_run_preset('HELIX3D_2S')`, `run_planar_phase_sweep`, `paper/paper_chlamy_inverse`, `paper_chlamy_oop` | 1.8 h |
| `plotdata` | data of Figs. 9, 10, S9 & Sec. 6.1/6.2 | `paper/paper_export_app_plotdata` | 0.2 min |
| `figures` | all figure PDFs | `post_processing/plot_nature_figures.py`, `plot_cpc_external_checks.py`, `plot_cpc_paper_figures.py`, `plot_chlamy_reference_overview.py`, `plot_root_gap_sensitivity.py` | < 5 min |
| `movies` | Movies S2–S4 | `render_animation_from_results`, `render_flowfield_from_results` | 20 min |

\*Wall-clock times on the 24-core Windows 11 workstation of the paper (MATLAB R2026a, NVIDIA RTX 5080); the case suite uses its default 19 workers, the thermal ensembles 24 and the out-of-plane screen 8. The 3.6 d of `suite` are the tier-3 ensembles `VAL-ein-th-*` (600 runs, 1620 core-hours) behind the filament rows of Fig. S7; tiers 1–2 take 15 core-hours. The movie times are estimates; all others are measured. Supplementary Table S7 maps every item of the paper to its driver.

Requirements beyond base MATLAB: Parallel Computing Toolbox (stages `suite`, `thermal`, `parallel`, and the out-of-plane screen of `chlamy`); Python 3 with the packages of [`requirements.txt`](../requirements.txt) (`figures`); an FP64 CUDA GPU is optional. The measured *Chlamydomonas* gait (cell `1p00A`, Qin et al. 2015; Gutierrez et al. 2025) is not redistributed: download the Dryad archive [doi:10.5061/dryad.sbcc2frj6](https://doi.org/10.5061/dryad.sbcc2frj6) and put `Newtonian 1p00 A_Viscosity1.00.mat` (and Gutierrez `Simulation_Source` / `Simulation_Data` for Fig. 5d) where [`paper/paper_dryad_gait_file.m`](paper/paper_dryad_gait_file.m) expects them (needed for Figs. 5d, 10a, and S8). The Hu et al. (2026) waveform archive (`Dataset__Waveform1.mat`, `Fig3__Fig3a.csv`) is needed in `chlamydomonas/Refers/hu2026_jfm/` for Fig. 5c. Stage `comparison` (Table S6) runs the code of Walker et al. (2020), which is not redistributed either: `git clone https://gitlab.com/bjwalker/3d-filaments.git external/3d-filaments` and `git -C external/3d-filaments checkout 0ba2b5d`.

### Publication case suite (`paper/`)

| File | Role |
| --- | --- |
| `paper_params.m` | Single source of every parameter of the suite. |
| `paper_cases_define.m` | Authoritative case list (154 cases; Brownian seeds are tied to the case index, so new cases are appended). |
| `paper_run_stages.m` | Runs the suite stage by stage (`static`, `tier1_det`, `tier1_brown`, `tier2`, `tier3_fdt`; optional `extras`, `demo`, `brn`, `exp`, `smoke`) and collects after every stage. |
| `paper_run.m`, `paper_run_job.m` | Resumable parallel executor (done/failed markers in `output/paper/_done`, `_failed`) and the single-job worker. |
| `paper_make_cfg.m`, `paper_metrics.m`, `paper_est_minutes.m`, `paper_prepare_geometry.m`, `paper_check_sphere_N.m` | Case configuration, observables, cost model, and body point-set caches. |
| `paper_collect.m`, `paper_brownian_short_lag.m`, `paper_fdt_linear.m`, `paper_fdt_shape_average.m` | Tables of `output/paper/results/`, short-lag Brownian diffusivity (Fig. S6), and the linear coupled & shape-averaged FDT references (Fig. S7). |
| `paper_static_checks.m` | Static first-principles checks S1–S4 (`output/paper/static/`). |
| `paper_run_compare_thermal.m`, `paper_cyano_thermal_comparison.m`, `paper_cyano_thermal_ensemble.m` | Four-pilus Tier-2 / Tier-1 / deterministic settling (Fig. 8d, Table 2, Movie S2) and 12 × 10 s equipartition ensemble (Sec. 6.1, Note S3.3). |
| `paper_run_ecoli.m`, `paper_ecoli_resolution.m` | *E. coli* production run (Fig. 9, Table 2, Movies S3–S4) and flagellar segment-density check (Note S3.4). |
| `paper_chlamy_inverse.m`, `paper_chlamy_oop.m`, `paper_dryad_gait_file.m` | Inverse active moment of the measured gait (Fig. S8) and the out-of-plane spin screen (Fig. S9). |
| `paper_export_app_plotdata.m` | Plot record of Figs. 9, 10, S9 and Sec. 6.1/6.2 contrasts (`app_ecoli_chlamy_plotdata.mat`, `ecoli_flow_decay.mat`, `cyano_rft_shielding.csv` in `output/cpc_checks/`). |
| `paper_prepare_case.m` | Reuse of completed production runs; superseded folders are renamed, never deleted. |

Stage `tier1_det` and `tier2` contain exactly the cases of the paper. Three groups of defined diagnostics are not used in the paper and run only with stage `extras`: `VAL-bg-uniform-*` (the paper's uniform-flow invariance check is in `run_cpc_tests`), the `FIG-*` animation cases, and `VAL-ein-pili*` (body-only fluctuation–dissipation of cells with filaments). Tier 3 also defines the exploratory `BRN-*` and `DEMO-*` cases (stages `brn`, `demo`). Brownian cells with filaments under body-only noise are a rigid-filament approximation; use `brownian.pili_thermal` for thermalised pili (Section 2.4 of the paper).

### Pilus-thermal ensembles (`thermal/`)

```matlab
addpath('validation/thermal')
pba_static                          % operator and linear-theory checks
pba_run_all                         % D1/D1c/C1/D4/D4c/C4 Monte Carlo ensembles (N_body = 100, no gravity)
pba_analyse                         % compare saved runs with the linear model -> output/test_pb/pba_analysis.mat
pba_figure                          % MATLAB preview of Fig. 6 (the paper version: plot_nature_figures.py)
```

The case definitions come from `paper/paper_cases_define.m`. `pba_recover_rep` rebuilds one `rep###.mat` from a finished run directory. Realisations are written under `output/test_pb/`.

---

Author: Lucien (lucien-6@qq.com)
Created: 2026-11-29
Updated: 2026-12-25
