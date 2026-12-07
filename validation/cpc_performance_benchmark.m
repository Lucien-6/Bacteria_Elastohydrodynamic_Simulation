function summary = cpc_performance_benchmark(varargin)
%CPC_PERFORMANCE_BENCHMARK  Operator & end-to-end acceleration benchmark for BacEHD
%
%  Description:
%    Measures the wall-clock speedup and numerical equivalence of BacEHD
%    v10.0.0 solver accelerations relative to the legacy dense LU / default
%    finite-difference Jacobian baseline:
%      Part A (Operator & Jacobian scaling across N_body and M_pili):
%        - Dense LU RHS (body_precomp disabled) vs body-frame Block Schur RHS
%        - Full forward-difference Jacobian of the dense RHS (n_ode + 1
%          evaluations) vs 3-colour frozen-hydrodynamics Jacobian
%          (ode_coupled_jacobian)
%        - Exact numerical equivalence: max |dZ_schur - dZ_dense| / max(|dZ_dense|)
%        Every operator is called ten times per case before timing and then
%        timed seven times; the median and the interquartile range (Tukey
%        hinges) are reported.
%      Part B (End-to-end integration speedup & trajectory equivalence):
%        - Deterministic settling (N_body=300, 1 pilus, 0.5 s):
%          dense+FD vs Block Schur + frozen_hydro Jacobian
%        - Brownian motion (N_body=300, 1 pilus, 0.2 s, dt_B=0.05 s):
%          dense+FD (no reuse) vs Block Schur + frozen_hydro + LaggedJacobian
%        Each integration is repeated seven times (median and interquartile
%        range); the ode15s step, RHS and Jacobian counts are reported.
%      The CPU, physical core count, BLAS thread count (maxNumCompThreads)
%      and installed memory are recorded with the results.
%
%  Syntax:
%    summary = cpc_performance_benchmark()
%    summary = cpc_performance_benchmark('OutDir', outdir)
%
%  Outputs:
%    summary - struct with .operators, .e2e and .environment (tables),
%              .passed, .matlab_version, .computer, .elapsed_s.
%              Tables are written to:
%                <OutDir>/performance_benchmark_operators.csv
%                <OutDir>/performance_benchmark_e2e.csv
%                <OutDir>/performance_benchmark_environment.csv
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-11-24
%  Updated: 2026-12-04 — the finite-difference Jacobian baseline is measured in
%           full instead of extrapolated from ten columns; seven timed repeats
%           with median and interquartile range; ode15s counts; hardware and
%           BLAS thread record.

ip = inputParser;
addParameter(ip, 'OutDir', '');
parse(ip, varargin{:});

t_all = tic;
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'MATLAB Add-On', ...
    'Suite of functions to perform uniform sampling of a sphere'));

if isempty(ip.Results.OutDir)
    outdir = fullfile(root, 'output', 'cpc_checks');
else
    outdir = ip.Results.OutDir;
end
if ~isfolder(outdir)
    mkdir(outdir);
end

nolog = @(varargin) [];
n_rep = 7;

env = table(string(version), string(computer), cpu_name(), feature('numcores'), ...
    maxNumCompThreads, ram_gib(), ...
    'VariableNames', {'matlab_version', 'computer', 'cpu', 'physical_cores', ...
    'blas_threads', 'ram_gib'});

fprintf('================================================================\n');
fprintf('  BacEHD v%s — Performance & Equivalence Benchmark\n', project_version());
fprintf('  Platform: MATLAB %s on %s\n', version, computer);
fprintf('  CPU: %s | %d physical cores | %d BLAS threads | %.0f GiB RAM\n', ...
    env.cpu, env.physical_cores, env.blas_threads, env.ram_gib);
fprintf('================================================================\n');

%% ---- Part A: Operator & Jacobian Scaling ----
configs_a = {
    'bare_N120',   120, [];
    'bare_N300',   300, [];
    'pili1_N300',  300, 2;
    'pili4_N300',  300, [2, 4, 8, 10];
    'pili4_N600',  600, [2, 4, 8, 10];
};

n_cfg = size(configs_a, 1);
op_rows = cell(n_cfg, 1);

% The first calls of a code path run several times slower than later ones,
% so every operator of every case is called n_warm times before any timing.
n_warm = 10;
cases = cell(n_cfg, 1);
for i = 1:n_cfg
    [p_schur, Z0] = build_case_params(configs_a{i, 2}, configs_a{i, 3}, nolog);
    p_dense = p_schur;
    p_dense.body_precomp = [];
    for r = 1:n_warm
        ode_coupled_rhs(0, Z0, p_dense);
        ode_coupled_rhs(0, Z0, p_schur);
        ode_coupled_jacobian(0, Z0, p_schur);
    end
    cases{i} = {p_schur, p_dense, Z0};
end

for i = 1:n_cfg
    label = configs_a{i, 1};
    [p_schur, p_dense, Z0] = cases{i}{:};

    % Exact algebraic equivalence of the two RHS paths
    dZ_dense = ode_coupled_rhs(0, Z0, p_dense);
    dZ_schur = ode_coupled_rhs(0, Z0, p_schur);
    rel_diff = max(abs(dZ_schur - dZ_dense)) / max(max(abs(dZ_dense)), eps);

    [rhs_dense_ms, rhs_dense_iqr_ms] = time_stats(@() ode_coupled_rhs(0, Z0, p_dense), n_rep);
    [rhs_schur_ms, rhs_schur_iqr_ms] = time_stats(@() ode_coupled_rhs(0, Z0, p_schur), n_rep);
    rhs_speedup = rhs_dense_ms / rhs_schur_ms;

    % Jacobian benchmark: full forward-difference Jacobian of the dense RHS
    % (the legacy ode15s default) vs the 3-colour frozen-hydro Jacobian.
    n_ode = numel(Z0);
    [jac_fast_ms, jac_fast_iqr_ms] = time_stats(@() ode_coupled_jacobian(0, Z0, p_schur), n_rep);
    [jac_fd_ms, jac_fd_iqr_ms] = time_stats(@() fd_jacobian(Z0, p_dense), n_rep);
    jac_speedup = jac_fd_ms / jac_fast_ms;

    n_seg_tot = sum(p_schur.N_segments);
    op_rows{i} = table(string(label), p_schur.N_body, p_schur.M_pili, n_seg_tot, n_ode, ...
        rhs_dense_ms, rhs_dense_iqr_ms, rhs_schur_ms, rhs_schur_iqr_ms, rhs_speedup, rel_diff, ...
        jac_fd_ms, jac_fd_iqr_ms, jac_fast_ms, jac_fast_iqr_ms, jac_speedup, n_rep, ...
        'VariableNames', {'case_id', 'N_body_actual', 'M_pili', 'N_seg_total', 'n_ode', ...
        'rhs_dense_ms', 'rhs_dense_iqr_ms', 'rhs_schur_ms', 'rhs_schur_iqr_ms', ...
        'rhs_speedup', 'rhs_rel_diff', 'jac_fd_ms', 'jac_fd_iqr_ms', ...
        'jac_fast_ms', 'jac_fast_iqr_ms', 'jac_speedup', 'n_rep'});

    fprintf(['  %-11s (Nb=%3d, M=%d, DOF=%3d) | RHS: %6.2f -> %5.3f ms (%6.2fx, rel=%.1e) | ', ...
             'Jac: %8.1f -> %5.2f ms (%6.1fx)\n'], ...
        label, p_schur.N_body, p_schur.M_pili, n_ode, ...
        rhs_dense_ms, rhs_schur_ms, rhs_speedup, rel_diff, ...
        jac_fd_ms, jac_fast_ms, jac_speedup);
end
T_ops = vertcat(op_rows{:});

%% ---- Part B: End-to-End Integration Speedup & Trajectory Equivalence ----
fprintf('\n  --- End-to-end integration speedup & trajectory equivalence ---\n');
e2e_rows = cell(2, 1);

% B1: Deterministic settling (N_body=300, 1 pilus at site 2, T_obs=0.5 s)
[p_fast, Z0] = build_case_params(300, 2, nolog);
p_leg = p_fast;
p_leg.body_precomp = [];
T_det_star = 0.5 / p_fast.scales.T_0;
opts_base = odeset('AbsTol', 1e-4, 'RelTol', 1e-4, 'Stats', 'off');
opts_fast = odeset(opts_base, 'Jacobian', @(t, Z) ode_coupled_jacobian(t, Z, p_fast));

w_leg = zeros(n_rep, 1);
w_fast = zeros(n_rep, 1);
for r = 1:n_rep
    t0 = tic;
    sol_leg = ode15s(@(t, Z) ode_coupled_rhs(t, Z, p_leg), [0, T_det_star], Z0, opts_base);
    w_leg(r) = toc(t0);
    t0 = tic;
    sol_fast = ode15s(@(t, Z) ode_coupled_rhs(t, Z, p_fast), [0, T_det_star], Z0, opts_fast);
    w_fast(r) = toc(t0);
end
pos_diff_det = norm(sol_fast.y(1:3, end) - sol_leg.y(1:3, end)) / ...
    max(norm(sol_leg.y(1:3, end) - Z0(1:3)), eps);
e2e_rows{1} = e2e_row("det_pili1_0p5s", p_fast, 0.5, w_leg, w_fast, pos_diff_det, ...
    sol_leg.stats, sol_fast.stats, NaN, NaN);

% B2: Brownian motion (N_body=300, 1 pilus at site 2, T_obs=0.2 s, dt_B=0.05 s)
dt_B_s = 0.05;
n_steps_b = 4;
for r = 1:n_rep
    t0 = tic;
    [Z_l, st_leg] = brownian_legacy(p_leg, Z0, dt_B_s, n_steps_b, opts_base);
    w_leg(r) = toc(t0);
    t0 = tic;
    [Z_f, st_fast, jst] = brownian_fast(p_fast, Z0, dt_B_s, n_steps_b, opts_base);
    w_fast(r) = toc(t0);
end
pos_diff_b = norm(Z_f(1:3) - Z_l(1:3)) / max(norm(Z_l(1:3) - Z0(1:3)), eps);
e2e_rows{2} = e2e_row("brown_pili1_0p2s", p_fast, n_steps_b * dt_B_s, w_leg, w_fast, pos_diff_b, ...
    st_leg, st_fast, jst.n_fresh, jst.n_lagged);

T_e2e = vertcat(e2e_rows{:});
for k = 1:height(T_e2e)
    fprintf(['  %-17s| legacy %.2f s (IQR %.2f) -> v10 %.3f s (IQR %.3f) (%.2fx) | ', ...
        'steps %d -> %d, RHS %d -> %d, Jacobians %d -> %d | end pos rel diff = %.2e\n'], ...
        T_e2e.case_id(k), T_e2e.wall_legacy_s(k), T_e2e.wall_legacy_iqr_s(k), ...
        T_e2e.wall_v10_s(k), T_e2e.wall_v10_iqr_s(k), T_e2e.speedup(k), ...
        T_e2e.legacy_steps(k), T_e2e.fast_steps(k), T_e2e.legacy_rhs_calls(k), ...
        T_e2e.fast_rhs_calls(k), T_e2e.legacy_jacobians(k), T_e2e.fast_jacobians(k), ...
        T_e2e.end_pos_rel_diff(k));
end

op_csv  = fullfile(outdir, 'performance_benchmark_operators.csv');
e2e_csv = fullfile(outdir, 'performance_benchmark_e2e.csv');
env_csv = fullfile(outdir, 'performance_benchmark_environment.csv');
writetable(T_ops, op_csv);
writetable(T_e2e, e2e_csv);
writetable(env, env_csv);

passed = all(T_ops.rhs_rel_diff < 1e-8) && all(T_e2e.end_pos_rel_diff < 1e-3);
elapsed_s = toc(t_all);

summary = struct( ...
    'operators',      T_ops, ...
    'e2e',            T_e2e, ...
    'environment',    env, ...
    'passed',         passed, ...
    'matlab_version', version, ...
    'computer',       computer, ...
    'elapsed_s',      elapsed_s);

fprintf('----------------------------------------------------------------\n');
fprintf('Benchmark %s in %.2f s.\n  Tables: %s\n          %s\n          %s\n', ...
    pass_word(passed), elapsed_s, op_csv, e2e_csv, env_csv);
end


function [params, Z0] = build_case_params(n_body, sites, nolog)
if isempty(sites)
    Pili_Matrix = zeros(8, 0);
    n_seg = zeros(1, 0);
    rc = {};
    mt = {};
else
    M = numel(sites);
    pili_cfg = repmat(struct('type', 'linear', 'length_um', 3, 'site', 1), 1, M);
    for k = 1:M
        pili_cfg(k).site = sites(k);
    end
    [Pili_Matrix, ext] = parse_pili_config(pili_cfg);
    n_seg = repmat(30, 1, M);
    rc = {ext.root_coupling};
    mt = {ext.motor_torque};
end
params = init_coupled_params( ...
    'geometry_mode',       'parametric', ...
    'minor_axis',          0.4e-6, ...
    'major_axis',          1.25e-6, ...
    'N_body',              n_body, ...
    'alpha_0',             pi / 3, ...
    'E',                   3.279e8, ...
    'r_pili',              3e-9, ...
    'sigma',               0.2, ...
    'mu',                  1e-3, ...
    'rho_bac',             1180, ...
    'rho_fluid',           998.232, ...
    'Temper',              293.15, ...
    'hydro_radius_factor', sqrt(2), ...
    'seg_per_um',          10, ...
    'N_segments',          n_seg, ...
    'Pili_Matrix',         Pili_Matrix, ...
    'root_coupling',       rc, ...
    'motor_torque',        mt, ...
    'logf',                nolog, ...
    'logf_file',           nolog);
Z0 = init_coupled_state(params, nolog);
[Z0, params] = adaptive_basis_check(Z0, params);
end


function [Z, st] = brownian_legacy(p, Z, dt_B_s, n_steps, opts)
%BROWNIAN_LEGACY  Dense RHS and the default finite-difference Jacobian in every interval.
rs = RandStream('mt19937ar', 'Seed', 12345);
dt_star = dt_B_s / p.scales.T_0;
st = [];
for s = 1:n_steps
    p.brown_force_dimless = sample_brownian_body_force(Z, p, dt_B_s, rs);
    sol = ode15s(@(t, Y) ode_coupled_rhs(t, Y, p), [0, dt_star], Z, opts);
    st = add_stats(st, sol.stats);
    Z = sol.y(:, end);
    Z(4:7) = Z(4:7) / norm(Z(4:7));
    Z = enforce_clamped_geometry(Z, p);
end
end


function [Z, st, jst] = brownian_fast(p, Z, dt_B_s, n_steps, opts)
%BROWNIAN_FAST  Block Schur RHS, 3-colour Jacobian and LaggedJacobian reuse.
rs = RandStream('mt19937ar', 'Seed', 12345);
dt_star = dt_B_s / p.scales.T_0;
jc = LaggedJacobian(50);
st = [];
for s = 1:n_steps
    p.brown_force_dimless = sample_brownian_body_force(Z, p, dt_B_s, rs);
    rhs_f = @(t, Y) ode_coupled_rhs(t, Y, p);
    jac_f = @(t, Y) ode_coupled_jacobian(t, Y, p);
    jc.tick();
    jc.beginSegment(rhs_f, jac_f);
    sol = ode15s(rhs_f, [0, dt_star], Z, odeset(opts, 'Jacobian', @(t, Y) jc.evaluate(t, Y)));
    st = add_stats(st, sol.stats);
    Z = sol.y(:, end);
    Z(4:7) = Z(4:7) / norm(Z(4:7));
    Z = enforce_clamped_geometry(Z, p);
end
jst = jc.stats();
end


function st = add_stats(st, s)
%ADD_STATS  Sum ode15s statistics over Brownian intervals.
if isempty(st)
    st = s;
    return;
end
for f = fieldnames(s).'
    st.(f{1}) = st.(f{1}) + s.(f{1});
end
end


function row = e2e_row(case_id, p, T_obs, w_leg, w_fast, pos_diff, st_leg, st_fast, n_fresh, n_lagged)
[leg_s, leg_iqr] = median_iqr(w_leg);
[fast_s, fast_iqr] = median_iqr(w_fast);
row = table(case_id, p.N_body, p.M_pili, T_obs, leg_s, leg_iqr, fast_s, fast_iqr, ...
    leg_s / fast_s, pos_diff, st_leg.nsteps, st_leg.nfevals, st_leg.npds, ...
    st_fast.nsteps, st_fast.nfevals, st_fast.npds, n_fresh, n_lagged, numel(w_leg), ...
    'VariableNames', {'case_id', 'N_body_actual', 'M_pili', 'T_obs_s', ...
    'wall_legacy_s', 'wall_legacy_iqr_s', 'wall_v10_s', 'wall_v10_iqr_s', ...
    'speedup', 'end_pos_rel_diff', 'legacy_steps', 'legacy_rhs_calls', 'legacy_jacobians', ...
    'fast_steps', 'fast_rhs_calls', 'fast_jacobians', 'fast_jacobians_fresh', ...
    'fast_jacobians_lagged', 'n_rep'});
end


function [med_ms, iqr_ms] = time_stats(fun, n_rep)
%TIME_STATS  Median and interquartile range in ms of n_rep calls of fun.
t_rep = zeros(n_rep, 1);
for r = 1:n_rep
    t0 = tic;
    fun();
    t_rep(r) = toc(t0);
end
[med, iq] = median_iqr(t_rep);
med_ms = 1e3 * med;
iqr_ms = 1e3 * iq;
end


function [med, iq] = median_iqr(x)
%MEDIAN_IQR  Median and interquartile range from Tukey hinges (base MATLAB only).
x = sort(x(:));
n = numel(x);
med = median(x);
iq = median(x(ceil(n / 2) + 1:end)) - median(x(1:floor(n / 2)));
end


function J = fd_jacobian(Z0, params)
%FD_JACOBIAN  Forward-difference Jacobian of the RHS from n + 1 evaluations.
f0 = ode_coupled_rhs(0, Z0, params);
n = numel(Z0);
J = zeros(numel(f0), n);
for j = 1:n
    Zj = Z0;
    h = 1e-7 * max(abs(Z0(j)), 1);
    Zj(j) = Zj(j) + h;
    J(:, j) = (ode_coupled_rhs(0, Zj, params) - f0) / h;
end
end


function name = cpu_name()
%CPU_NAME  Processor model, or "" where the platform does not report it.
if ispc
    [status, out] = system('powershell -NoProfile -Command "(Get-CimInstance Win32_Processor).Name"');
elseif ismac
    [status, out] = system('sysctl -n machdep.cpu.brand_string');
else
    [status, out] = system('grep -m1 "model name" /proc/cpuinfo | cut -d: -f2');
end
name = "";
if status == 0
    name = string(strtrim(strtok(out, newline)));
end
end


function gib = ram_gib()
%RAM_GIB  Installed memory in GiB, or NaN where the platform does not report it.
gib = NaN;
if ispc
    [~, sys] = memory;
    gib = sys.PhysicalMemory.Total / 2^30;
elseif isfile('/proc/meminfo')
    tok = regexp(fileread('/proc/meminfo'), 'MemTotal:\s+(\d+)\s+kB', 'tokens', 'once');
    if ~isempty(tok)
        gib = str2double(tok{1}) / 2^20;
    end
end
end


function word = pass_word(flag)
if flag
    word = 'PASSED';
else
    word = 'FAILED';
end
end
