function [results, output_dir] = paper_run_compare_thermal(thermal_case, t_obs, opts)
%PAPER_RUN_COMPARE_THERMAL  One case of the paired four-pilus thermal comparison
%
%  Description:
%    Production run behind Fig. 11(d), the Tier-2 row of Table 5 and
%    Supplementary Movie S2.  Both cases share the body seed.  The full case
%    gives each pilus its own seed; the modal draw is the projection of that
%    per-pilus curvature noise, so the joint covariance stays the validated
%    one.
%
%    Geometry: example capsule, four straight 3 um pili at sites 2, 4, 8 and
%    10 (left junction +y, left junction -y, right junction -z, right
%    junction +z), clamped, passive.  Standard sinking densities.
%    Output step dt = 0.002 s, Brownian interval dt_B = 0.002 s, eight BLAS
%    threads.  For these pili the adiabatic window of the joint scheme
%    (n_o = 2) is narrow: the slowest held bending mode relaxes in 2.3 ms and
%    the fastest thermal mode in 9.0 ms, so dt_B = 2 ms is the value that
%    satisfies both run-time checks of run_simulation.
%
%      'full'  body + pilus thermal modes   -> output/FourPili-Thermal-Full
%      'body'  body-only thermal force      -> output/FourPili-Thermal-Body
%    T_obs < 3 s appends '-smoke' to the case name.
%
%    opts (optional struct) sets .body_seed (default 20261112; the pilus
%    seeds are body_seed + 1..4), .case_name (default as above),
%    .blas_threads (default 8), and .silent (default false) for the
%    independent realisations of paper_cyano_thermal_ensemble.
%
%  Syntax:
%    paper_run_compare_thermal                 % 'full', T_obs = 10 s
%    paper_run_compare_thermal('body', 10)
%    paper_run_compare_thermal('full', 10, struct('body_seed', s, 'case_name', name))
%    [results, output_dir] = paper_run_compare_thermal(...)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-11-13 (as output/compare_thermal_4pili/run_compare_thermal.m)
%  Updated: 2026-12-04 — v10.3.0: function form under validation/paper/.
%  Updated: 2026-12-04 — dt_B = 2 ms (was 1 ms, below half the slowest held
%           relaxation time, which run_simulation flagged).
%  Updated: 2026-12-05 — optional seed and case name for ensemble members.
%  Updated: 2026-12-21 — set dt = 2 ms to match dt_B = 2 ms (animation_skip = 5).

if nargin < 1 || isempty(thermal_case)
    thermal_case = 'full';
end
if nargin < 2 || isempty(t_obs)
    t_obs = 10;
end
if nargin < 3 || isempty(opts)
    opts = struct();
end
thermal_case = lower(char(thermal_case));

blas_threads = 8;
if isfield(opts, 'blas_threads') && ~isempty(opts.blas_threads)
    blas_threads = opts.blas_threads;
end
silent_flag = false;
if isfield(opts, 'silent') && ~isempty(opts.silent)
    silent_flag = logical(opts.silent);
end

n_threads_prev = maxNumCompThreads(blas_threads);
restore_threads = onCleanup(@() maxNumCompThreads(n_threads_prev));
n_threads = maxNumCompThreads;
if ~silent_flag
    fprintf('[COMPARE] case=%s  T_obs=%.4g s  maxNumCompThreads=%d\n', ...
        thermal_case, t_obs, n_threads);
end

proj = fileparts(fileparts(fileparts(mfilename('fullpath'))));
old_dir = cd(proj);
restore_dir = onCleanup(@() cd(old_dir));
addpath(proj);
addpath(genpath(fullfile(proj, 'src')));

body_seed = 20261112;
if isfield(opts, 'body_seed') && ~isempty(opts.body_seed)
    body_seed = opts.body_seed;
end
pili_seeds = body_seed + (1:4);

sites = [2 4 8 10];
pili_config = struct([]);
for k = 1:4
    pili_config(k).type = 'linear';
    pili_config(k).length_um = 3;
    pili_config(k).deflection_z = 0;
    pili_config(k).deflection_x = 0;
    pili_config(k).site = sites(k);
    pili_config(k).intrinsic_curvature = 'frozen';
    pili_config(k).active_moment = struct('type', 'off');
    pili_config(k).root_coupling = 'clamped';
    pili_config(k).motor_torque = struct('type', 'off');
end
[Pili_Matrix, pili_ext] = parse_pili_config(pili_config);

cfg = struct();
cfg.geometry_mode = 'parametric';
if strcmp(thermal_case, 'full')
    cfg.case_name = 'FourPili-Thermal-Full';
    cfg.enable_pili_brown = true;
    cfg.brown_pili_rng_seeds = pili_seeds;
elseif strcmp(thermal_case, 'body')
    cfg.case_name = 'FourPili-Thermal-Body';
    cfg.enable_pili_brown = false;
else
    error('paper_run_compare_thermal:BadCase', ...
        'thermal_case must be ''full'' or ''body'', got %s.', thermal_case);
end
if isfield(opts, 'case_name') && ~isempty(opts.case_name)
    cfg.case_name = char(opts.case_name);
end
if t_obs < 3 - 1e-12
    cfg.case_name = sprintf('%s-smoke', cfg.case_name);
end

cfg.minor_axis = 0.4e-6;
cfg.major_axis = 1.25e-6;
cfg.N_body = 300;
cfg.alpha_0 = 0;
cfg.Pili_Matrix = Pili_Matrix;
cfg.pili_ext = pili_ext;
cfg.seg_per_um = 10;
cfg.E = 3.279e8;
cfg.r_pili = 3e-9;
cfg.sigma_p = 0.2;
cfg.hydro_radius_factor = sqrt(2);
cfg.mu = 1e-3;
cfg.rho_bac = 1180;
cfg.rho_fluid = 998.232;
cfg.T_obs = t_obs;
cfg.AbsTol = 1e-4;
cfg.RelTol = 1e-4;
cfg.delta = pi / 20;
cfg.tlim = 7200;
cfg.dt = 2e-3;
cfg.enable_brown = true;
cfg.Temper = 293.15;
cfg.dt_B = 2e-3;
cfg.brown_rng_seed = body_seed;
cfg.pili_brown_orders = 2;
cfg.preview_initial = false;
cfg.generate_animation = false;
cfg.animation_fps = 30;
cfg.animation_skip = 5;
cfg.auto_confirm = true;
cfg.compute_flowfield = false;
cfg.silent = silent_flag;
cfg.flowfield_grid_spacing = 0.05;
cfg.flowfield_grid_range = 10.0;
cfg.flowfield_quiver_skip = 5;
cfg.flowfield_chunk_size = 2000;
cfg.background_flow = struct('type', 'off');

if ~silent_flag
    fprintf('[COMPARE] output case_name=%s  sites=%s  body_seed=%d  pili_seeds=%s\n', ...
        cfg.case_name, mat2str(sites), body_seed, mat2str(pili_seeds));
end
t_wall = tic;
[results, ~, output_dir] = run_simulation(cfg);
if ~silent_flag
    fprintf('[COMPARE] finished in %.1f s -> %s\n', toc(t_wall), output_dir);
    if isstruct(results) && isfield(results, 't')
        fprintf('[COMPARE] saved samples %d, t_end=%.4g s\n', numel(results.t), results.t(end));
    end
end
end
