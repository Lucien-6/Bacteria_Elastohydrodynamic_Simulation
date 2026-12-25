function info = cpc_tier2_jacobian_check(ref_mat)
%CPC_TIER2_JACOBIAN_CHECK  True-RHS Jacobian on the deepest bent four-pilus frame
%
%  Description:
%    Finite-differences ode_coupled_rhs at the archived frame of minimum
%    chord length and compares it with ode_coupled_jacobian.  The fast
%    Jacobian freezes the hydrodynamic operators A and Q, so this residual
%    is the size of that approximation on a deeply bent shape.  It limits
%    Newton convergence, not the converged step.  The acceptance limit is
%    1e-4 on the filament-angle block.  The archived frame at 0.468 s
%    differs by 2.6e-6, so a missing load derivative still fails this check.
%
%  Syntax:
%    info = cpc_tier2_jacobian_check()
%    info = cpc_tier2_jacobian_check(ref_mat)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-18

arguments
    ref_mat (1,1) string = ""
end

root = fileparts(fileparts(mfilename('fullpath')));
if strlength(ref_mat) == 0
    ref_mat = fullfile(root, 'output', 'FourPili-Thermal-Full', 'simulation_results.mat');
end
S = load(ref_mat, 'results', 'params');
results = S.results;
params = S.params;
params.logf = @(varargin) [];
params.logf_file = @(varargin) [];

[i_best, ~] = min_chord_index(results);
fs = results.flow_state;
for k = 1:params.M_pili
    params.rot{k} = fs.rot{k}(:, :, i_best);
end
Z = fs.Z(:, i_best);
n_nodes = sum(params.N_segments) + params.M_pili;
params.brown_pili_force = reshape(fs.brown_pili_force(:, i_best), 3, n_nodes);
params.brown_pili_tau = fs.brown_pili_tau(:, i_best);
params.brown_force_dimless = fs.brown_force(:, i_best);

J_fast = ode_coupled_jacobian(0, Z, params);
f0 = ode_coupled_rhs(0, Z, params);
n_state = numel(Z);
J_true = zeros(n_state);
h_fd = 1e-7;
n_col = n_state - 7;
for col = 8:n_state
    Zp = Z;
    dy = h_fd * max(abs(Zp(col)), 1);
    Zp(col) = Zp(col) + dy;
    J_true(:, col) = (ode_coupled_rhs(0, Zp, params) - f0) / dy;
    if mod(col - 7, 40) == 0
        fprintf('  true-RHS columns %d / %d\n', col - 7, n_col);
    end
end
block = 8:n_state;
rel = norm(J_fast(block, block) - J_true(block, block), 'fro') / ...
    max(norm(J_true(block, block), 'fro'), 1);
info = struct('frame_index', i_best, 't_s', results.t(i_best), ...
    'rel_angle_block', rel, 'limit', 1e-4, 'passed', rel <= 1e-4);
if ~info.passed
    error('cpc_tier2_jacobian_check:Residual', ...
        'Bent-frame true-RHS Jacobian residual %.3e exceeds 1e-4.', rel);
end
end


function [i_best, ch_min] = min_chord_index(results)
L_um = 3;
ch_min = inf;
i_best = 1;
for i = 1:numel(results.t)
    for k = 1:numel(results.X_pili_um)
        X = results.X_pili_um{k}(:, :, i);
        ch = norm(X(end, :) - X(1, :)) / L_um;
        if ch < ch_min
            ch_min = ch;
            i_best = i;
        end
    end
end
end
