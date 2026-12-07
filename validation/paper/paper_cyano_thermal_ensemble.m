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
%    thermal modes (a_j^2 / 2 in kT) over t >= TEquil in every run, by bending
%    order.  The standard error is that of the run means, which are
%    independent.  A group counts as equipartitioned when its ensemble mean
%    lies within two standard errors of n_group / 2.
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
%
%  Output:
%    summary - struct with .runs (one row per run: mean energy of the order-1,
%              order-2 and all thermal modes in kT) and .stats (per group:
%              ensemble mean, standard error, equipartition value, deviation
%              in standard errors and relative deviation, within_2se).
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
    for i = 1:numel(seeds)
        if paper_prepare_case(fullfile(root, 'output', names{i}), o.Force)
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
    [E1, E2, n1, n2] = mode_energy_by_order(S, o.TEquil);
    rows{i} = table(seeds(i), body_seed(seeds(i)), E1, E2, E1 + E2, ...
        'VariableNames', {'seed_index', 'body_seed', 'order1_kT', 'order2_kT', 'all_kT'});
end
T_runs = vertcat(rows{:});

vals = [T_runs.order1_kT, T_runs.order2_kT, T_runs.all_kT];
equip = 0.5 * [n1, n2, n1 + n2];
m = mean(vals, 1);
se = std(vals, 0, 1) / sqrt(size(vals, 1));
dev = (m - equip) ./ se;
T_stats = table(["order1"; "order2"; "all"], m(:), se(:), equip(:), dev(:), m(:) ./ equip(:) - 1, ...
    abs(dev(:)) <= 2, 'VariableNames', {'group', 'mean_kT', 'se_kT', 'equipartition_kT', ...
    'deviation_se', 'rel_deviation', 'within_2se'});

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


function [E1, E2, n1, n2] = mode_energy_by_order(S, t_equil)
%MODE_ENERGY_BY_ORDER  Time-averaged energy [kT] of the order-1 and order-2 thermal modes
res = S.results;
p = S.params;
fs = res.flow_state;
late = find(res.t >= t_equil - 1e-9);
o1 = p.brown_pili.order == 1;
o2 = p.brown_pili.order == 2;
e = zeros(p.brown_pili.n_modes, numel(late));
for j = 1:numel(late)
    i = late(j);
    for k = 1:numel(p.rot)
        p.rot{k} = fs.rot{k}(:, :, i);
    end
    [~, e(:, j)] = pili_mode_amplitudes(fs.Z(:, i), p);
end
E1 = mean(sum(e(o1, :), 1));
E2 = mean(sum(e(o2, :), 1));
n1 = nnz(o1);
n2 = nnz(o2);
end
