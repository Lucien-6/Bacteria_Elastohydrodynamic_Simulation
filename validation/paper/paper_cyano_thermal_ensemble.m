function summary = paper_cyano_thermal_ensemble(varargin)
%PAPER_CYANO_THERMAL_ENSEMBLE  Independent long runs of the Fig. 11(d) Tier-2 case: modal equipartition
%
%  Description:
%    The Tier-2 run behind Fig. 11(d) (paper_run_compare_thermal('full', 10))
%    is a single 10 s realisation.  Its thermal modes relax in up to 0.62 s,
%    so the time average of one run cannot resolve a deviation of a few per
%    cent from equipartition.  This driver integrates independent
%    realisations of the same case (body seed 20261112 + 10 s and pilus seeds
%    body seed + 1..4 for s in Seeds) into output/FourPili-Thermal-Ens-<ss>,
%    resumable through paper_prepare_case, and averages the energy of the
%    thermal modes (a_j^2 / 2 in kT) over Brownian interval endpoints
%    (t = k * dt_B >= TEquil) in every run, by bending order.  Sub-interval
%    outputs (e.g. dt = dt_B / 2 midpoints under a held force) are excluded
%    from the primary statistic because a constant-force OU process dips in
%    variance by ~lambda * dt_B / 2 at mid-interval; their means and the
%    mixed all-sample means are retained as diagnostic columns.  The
%    standard error is that of the run means, which are independent.  A group
%    counts as equipartitioned when its ensemble mean lies within two
%    standard errors of n_group / 2.
%
%  Syntax:
%    summary = paper_cyano_thermal_ensemble()                          % seeds 1..6
%    paper_cyano_thermal_ensemble('Seeds', 1:12)                       % one after another
%    paper_cyano_thermal_ensemble('Seeds', [1 2], 'Analyse', false)    % run a subset
%    summary = paper_cyano_thermal_ensemble('Run', false)              % analyse only
%
%  Name-value options:
%    Seeds   - realisation indices s (default 1:6)
%    TObs    - simulated time per run [s] (default 10)
%    TEquil  - start of the time average [s] (default 2)
%    Run     - integrate runs that are missing (default true)
%    Analyse - compute the statistics (default true)
%    Force   - recompute finished runs (default false)
%    Workers - number of parallel parfor workers (default 1 = serial)
%
%  Output:
%    summary - struct with .runs (one row per run: endpoint mean energy of
%              the order-1, order-2 and all thermal modes in kT, plus
%              all-sample and midpoint diagnostics) and .stats (per group:
%              endpoint ensemble mean, standard error, equipartition value,
%              deviation in standard errors and relative deviation, within_2se,
%              plus discrete ZOH target and mixed/midpoint means).
%              Written to output/cpc_checks/cyano_thermal_ensemble_runs.csv
%              and output/cpc_checks/cyano_thermal_ensemble.csv.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-05

ip = inputParser;
addParameter(ip, 'Seeds', 1:6);
addParameter(ip, 'TObs', 10);
addParameter(ip, 'TEquil', 2);
addParameter(ip, 'Run', true);
addParameter(ip, 'Analyse', true);
addParameter(ip, 'Force', false);
addParameter(ip, 'Workers', 1);
parse(ip, varargin{:});
o = ip.Results;

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root);
addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'validation', 'paper'));

seeds = o.Seeds(:).';
names = arrayfun(@(s) sprintf('FourPili-Thermal-Ens-%02d', s), seeds, 'UniformOutput', false);
body_seed = @(s) 20261112 + 10 * s;

if o.Run
    must_run = false(1, numel(seeds));
    for i = 1:numel(seeds)
        must_run(i) = paper_prepare_case(fullfile(root, 'output', names{i}), o.Force);
    end
    pending = find(must_run);
    if o.Workers > 1 && numel(pending) > 1
        n_w = min(round(o.Workers), numel(pending));
        pool = gcp('nocreate');
        if ~isempty(pool) && (~isa(pool, 'parallel.ProcessPool') || pool.NumWorkers ~= n_w)
            delete(pool);
            pool = [];
        end
        if isempty(pool)
            parpool('Processes', n_w);
        end
        t_obs = o.TObs;
        run_seeds = arrayfun(body_seed, seeds(pending));
        run_names = names(pending);
        parfor idx_p = 1:numel(pending)
            paper_run_compare_thermal('full', t_obs, ...
                struct('body_seed', run_seeds(idx_p), 'case_name', run_names{idx_p}, ...
                       'blas_threads', 1, 'silent', true));
        end
    else
        for idx_p = 1:numel(pending)
            i = pending(idx_p);
            paper_run_compare_thermal('full', o.TObs, ...
                struct('body_seed', body_seed(seeds(i)), 'case_name', names{i}));
        end
    end
end
summary = struct('runs', [], 'stats', []);
if ~o.Analyse
    return;
end

rows = cell(numel(seeds), 1);
for i = 1:numel(seeds)
    mat = fullfile(root, 'output', names{i}, 'simulation_results.mat');
    if ~isfile(mat)
        error('paper_cyano_thermal_ensemble:MissingRun', 'Missing %s; run it first.', mat);
    end
    S = load(mat, 'results', 'params');
    st = mode_energy_by_order(S, o.TEquil);
    if i == 1
        n1 = st.n1;
        n2 = st.n2;
        zoh_vec = [st.zoh1, st.zoh2, st.zoh1 + st.zoh2];
        dt_B_ref = st.dt_B;
        n_end_ref = st.n_end;
        n_mid_ref = st.n_mid;
    end
    rows{i} = table(seeds(i), body_seed(seeds(i)), ...
        st.E1_end, st.E2_end, st.E1_end + st.E2_end, ...
        st.E1_all, st.E2_all, st.E1_all + st.E2_all, ...
        st.E1_mid, st.E2_mid, st.E1_mid + st.E2_mid, ...
        st.n_end, st.n_mid, st.dt_B, ...
        'VariableNames', {'seed_index', 'body_seed', ...
        'order1_kT', 'order2_kT', 'all_kT', ...
        'order1_all_kT', 'order2_all_kT', 'all_all_kT', ...
        'order1_mid_kT', 'order2_mid_kT', 'all_mid_kT', ...
        'n_end', 'n_mid', 'dt_B_s'});
end
T_runs = vertcat(rows{:});

vals = [T_runs.order1_kT, T_runs.order2_kT, T_runs.all_kT];
vals_all = [T_runs.order1_all_kT, T_runs.order2_all_kT, T_runs.all_all_kT];
vals_mid = [T_runs.order1_mid_kT, T_runs.order2_mid_kT, T_runs.all_mid_kT];
equip = 0.5 * [n1, n2, n1 + n2];
m = mean(vals, 1);
se = std(vals, 0, 1) / sqrt(size(vals, 1));
dev = (m - equip) ./ se;
dev_zoh = (m - zoh_vec) ./ se;
m_all = mean(vals_all, 1);
m_mid = mean(vals_mid, 1);
n_grp = 3;
T_stats = table(["order1"; "order2"; "all"], m(:), se(:), equip(:), dev(:), ...
    m(:) ./ equip(:) - 1, abs(dev(:)) <= 2, ...
    zoh_vec(:), dev_zoh(:), m_all(:), m_mid(:), ...
    repmat(dt_B_ref, n_grp, 1), repmat(n_end_ref, n_grp, 1), repmat(n_mid_ref, n_grp, 1), ...
    'VariableNames', {'group', 'mean_kT', 'se_kT', 'equipartition_kT', ...
    'deviation_se', 'rel_deviation', 'within_2se', ...
    'zoh_kT', 'deviation_zoh_se', 'all_samples_mean_kT', 'midpoints_mean_kT', ...
    'dt_B_s', 'n_end', 'n_mid'});

out_dir = fullfile(root, 'output', 'cpc_checks');
if ~isfolder(out_dir)
    mkdir(out_dir);
end
writetable(T_runs, fullfile(out_dir, 'cyano_thermal_ensemble_runs.csv'));
writetable(T_stats, fullfile(out_dir, 'cyano_thermal_ensemble.csv'));
disp(T_runs);
disp(T_stats);
summary = struct('runs', T_runs, 'stats', T_stats);
end


function st = mode_energy_by_order(S, t_equil)
%MODE_ENERGY_BY_ORDER  Endpoint-aligned mean energy [kT] of order-1 and order-2 thermal modes
res = S.results;
p = S.params;
fs = res.flow_state;
t = res.t(:);
late_all = find(t >= t_equil - 1e-9);

dt_B = NaN;
if isfield(res, 'brownian_step_sizes_s') && ~isempty(res.brownian_step_sizes_s)
    steps = res.brownian_step_sizes_s(:);
    steps = steps(isfinite(steps) & steps > 0);
    if ~isempty(steps)
        dt_B = median(steps);
    end
end
if (~isfinite(dt_B) || dt_B <= 0) && isfield(p, 'dim') && isfield(p.dim, 'dt_B')
    dt_B = p.dim.dt_B;
end

if isfinite(dt_B) && dt_B > 0
    on_end = abs(t(late_all) / dt_B - round(t(late_all) / dt_B)) <= 1e-6;
    if ~any(on_end)
        warning('paper_cyano_thermal_ensemble:NoEndpointSamples', ...
            'No output samples align with dt_B = %.4g s; using all samples >= %.4g s.', ...
            dt_B, t_equil);
        on_end = true(size(late_all));
    end
else
    warning('paper_cyano_thermal_ensemble:UnknownDtB', ...
        'Could not determine dt_B; using all samples >= %.4g s.', t_equil);
    on_end = true(size(late_all));
end

o1 = p.brown_pili.order == 1;
o2 = p.brown_pili.order == 2;
e = zeros(p.brown_pili.n_modes, numel(late_all));
for j = 1:numel(late_all)
    i = late_all(j);
    for k = 1:numel(p.rot)
        p.rot{k} = fs.rot{k}(:, :, i);
    end
    [~, e(:, j)] = pili_mode_amplitudes(fs.Z(:, i), p);
end
e1_series = sum(e(o1, :), 1);
e2_series = sum(e(o2, :), 1);

if isfinite(dt_B) && dt_B > 0 && isfield(p.brown_pili, 'tau_s')
    x = dt_B ./ p.brown_pili.tau_s(:);
    zoh = (2 ./ x) .* tanh(0.5 * x);
    zoh1 = 0.5 * sum(zoh(o1));
    zoh2 = 0.5 * sum(zoh(o2));
else
    zoh1 = NaN;
    zoh2 = NaN;
end

mid_mask = ~on_end;
st = struct( ...
    'E1_end', mean(e1_series(on_end)), 'E2_end', mean(e2_series(on_end)), ...
    'E1_all', mean(e1_series),         'E2_all', mean(e2_series), ...
    'E1_mid', NaN,                     'E2_mid', NaN, ...
    'zoh1', zoh1, 'zoh2', zoh2, ...
    'n1', nnz(o1), 'n2', nnz(o2), ...
    'dt_B', dt_B, 'n_end', nnz(on_end), 'n_mid', nnz(mid_mask));
if any(mid_mask)
    st.E1_mid = mean(e1_series(mid_mask));
    st.E2_mid = mean(e2_series(mid_mask));
end
end
