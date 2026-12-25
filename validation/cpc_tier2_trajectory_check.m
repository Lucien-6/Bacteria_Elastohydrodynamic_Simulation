function info = cpc_tier2_trajectory_check(new_mat, ref_mat)
%CPC_TIER2_TRAJECTORY_CHECK  Same-seed 10 s trajectory against the archived run
%
%  Description:
%    Compares the P0-1 four-pilus run with the archived FourPili-Thermal-Full
%    trajectory.  RelTol = 1e-4, and the two integrators take different steps,
%    so the acceptance limits sit above the measured drift and below a
%    genuine change of path: 1e-3 on the dimensionless centre of mass, the
%    quaternion, and the relative modal amplitude, at six checkpoints.
%
%  Syntax:
%    info = cpc_tier2_trajectory_check()
%    info = cpc_tier2_trajectory_check(new_mat, ref_mat)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-18

arguments
    new_mat (1,1) string = ""
    ref_mat (1,1) string = ""
end

root = fileparts(fileparts(mfilename('fullpath')));
if strlength(new_mat) == 0
    new_mat = fullfile(root, 'output', 'p01_timing_10s', 'simulation_results.mat');
end
if strlength(ref_mat) == 0
    ref_mat = fullfile(root, 'output', 'FourPili-Thermal-Full', 'simulation_results.mat');
end
if ~isfile(new_mat) || ~isfile(ref_mat)
    error('cpc_tier2_trajectory_check:MissingPair', ...
        'Need both %s and %s.', new_mat, ref_mat);
end

new_s = load(new_mat, 'results');
ref_s = load(ref_mat, 'results');
new_res = new_s.results;
ref = ref_s.results;

limits = struct('dX', 1e-3, 'dq', 1e-3, 'da', 1e-3, 'chord', 1e-3, 'chord_time', 1e-2);
times = [0.2, 0.46, 1, 2.6, 5, 10];
n_t = numel(times);
dX = zeros(1, n_t);
dq = zeros(1, n_t);
da = zeros(1, n_t);
for i = 1:n_t
    [dX(i), dq(i), da(i)] = state_diff(new_res, ref, times(i));
end
[ch_new, t_new] = min_chord(new_res);
[ch_ref, t_ref] = min_chord(ref);

info = struct('times_s', times, 'dX_cm', dX, 'dq', dq, 'da_rel', da, ...
    'chord_new', ch_new, 'chord_ref', ch_ref, ...
    't_chord_new', t_new, 't_chord_ref', t_ref, 'limits', limits, ...
    'passed', max(dX) <= limits.dX && max(dq) <= limits.dq && max(da) <= limits.da ...
        && abs(ch_new - ch_ref) <= limits.chord && abs(t_new - t_ref) <= limits.chord_time);
if ~info.passed
    error('cpc_tier2_trajectory_check:Drift', ...
        'Same-seed drift exceeds the 1e-3 acceptance limits.');
end
end


function [dx, dq, da] = state_diff(new_res, ref, tq)
[~, i_new] = min(abs(new_res.t - tq));
[~, i_ref] = min(abs(ref.t - tq));
dx = norm(new_res.X_cm(:, i_new) - ref.X_cm(:, i_ref));
dq = min(norm(new_res.q(:, i_new) - ref.q(:, i_ref)), ...
         norm(new_res.q(:, i_new) + ref.q(:, i_ref)));
da = norm(new_res.pili_modes.a(:, i_new) - ref.pili_modes.a(:, i_ref)) / ...
    max(norm(ref.pili_modes.a(:, i_ref)), 1);
end


function [ch_min, t_best] = min_chord(results)
L_um = 3;
ch_min = inf;
t_best = results.t(1);
for i = 1:numel(results.t)
    for k = 1:numel(results.X_pili_um)
        X = results.X_pili_um{k}(:, :, i);
        ch = norm(X(end, :) - X(1, :)) / L_um;
        if ch < ch_min
            ch_min = ch;
            t_best = results.t(i);
        end
    end
end
end
