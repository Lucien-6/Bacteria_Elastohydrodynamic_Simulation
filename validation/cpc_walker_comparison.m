function summary = cpc_walker_comparison(varargin)
%CPC_WALKER_COMPARISON  Same-problem comparison with the 3-D filament code of Walker et al. (2020)
%
%  Description:
%    Runs the clamped uniform-flow elastica of cpc_elastica_uniform_flow with
%    the open-source MATLAB code of Walker, Ishimoto and Gaffney, Phys. Rev.
%    Fluids 5, 123103 (2020), https://gitlab.com/bjwalker/3d-filaments
%    (commit 0ba2b5d, MIT License; the plain .m right-hand side, not the Mac
%    MEX file), on the same machine and with the same protocol: r/L = 2e-3,
%    N = 40 (eta <= 50) and 60 (eta >= 100), continuation in eta with a
%    straight start whenever N changes, RelTol 1e-6, AbsTol 1e-7, and a stop
%    when every angle rate falls below 1e-5 rad per cantilever time or at
%    max(10 tau_bend, 2 L/U).  That code uses local resistive-force theory with
%    the perpendicular drag 4 pi mu / (log(2L/r) - 1/2) of the local-SBT BVP,
%    has no cell body, and clamps the first segment.  Each eta is capped at
%    CapS seconds of wall time.  A refinement at eta = 0.2 (N = 40, 80, 160)
%    separates the discretisation error from the model difference.  The
%    BacEHD values are read from output/cpc_checks/elastica_uniform_flow_sweep.csv,
%    so cpc_elastica_uniform_flow must run first, ideally in the same session.
%
%    Get the external code with
%        git clone https://gitlab.com/bjwalker/3d-filaments.git external/3d-filaments
%        git -C external/3d-filaments checkout 0ba2b5d
%
%  Syntax:
%    summary = cpc_walker_comparison()
%    summary = cpc_walker_comparison('WalkerDir', path, 'CapS', 120, 'OutDir', outdir)
%
%  Output:
%    summary - struct with .table (one row per eta) and .refinement; written
%              to <OutDir>/walker_comparison.csv and walker_refinement.csv.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04

root = fileparts(fileparts(mfilename('fullpath')));
ip = inputParser;
addParameter(ip, 'WalkerDir', fullfile(root, 'external', '3d-filaments'));
addParameter(ip, 'CapS', 120);
addParameter(ip, 'NRep', 3);
addParameter(ip, 'OutDir', fullfile(root, 'output', 'cpc_checks'));
parse(ip, varargin{:});

walker_dir = ip.Results.WalkerDir;
n_rep = ip.Results.NRep;
if ~isfile(fullfile(walker_dir, 'dz_free_space.m'))
    error('cpc_walker_comparison:MissingCode', ['The code of Walker et al. was not found in %s.\n', ...
        'Get it with: git clone https://gitlab.com/bjwalker/3d-filaments.git external/3d-filaments'], ...
        walker_dir);
end

% Same-session timed repeats of BacEHD (SweepOnly) and Walker et al.
bacehd_walls = [];
B = [];
for ir = 1:n_rep
    fprintf('--- Same-session BacEHD sweep repeat %d/%d ---\n', ir, n_rep);
    sb = cpc_elastica_uniform_flow('OutDir', ip.Results.OutDir, 'SweepOnly', true);
    B = sb.sweep;
    if isempty(bacehd_walls)
        bacehd_walls = zeros(height(B), n_rep);
    end
    bacehd_walls(:, ir) = B.wall_s;
end

override_dir = fullfile(root, 'validation', 'reference', 'walker2020');
addpath(walker_dir);
addpath(override_dir);
restore_path = onCleanup(@() rmpath(override_dir, walker_dir));

walker_walls = zeros(height(B), n_rep);
W = [];
for ir = 1:n_rep
    fprintf('--- Same-session Walker et al. sweep repeat %d/%d ---\n', ir, n_rep);
    W = walker_sweep(B.eta_cyl, B.N_seg, 2e-3, ip.Results.CapS);
    walker_walls(:, ir) = W.wall_s;
end

T = table(B.eta_cyl, B.N_seg, B.bvp_x_tip, ...
    W.x_tip, W.x_tip ./ B.bvp_x_tip - 1, median(walker_walls, 2), W.steady, W.jacobians, ...
    B.x_tip, B.x_tip ./ B.bvp_x_tip - 1, median(bacehd_walls, 2), repmat(n_rep, height(B), 1), ...
    'VariableNames', {'eta_cyl', 'N_seg', 'bvp_x_tip', 'walker_x_tip', 'walker_dev', ...
    'walker_wall_s', 'walker_steady', 'walker_jacobians', 'bacehd_x_tip', 'bacehd_dev', ...
    'bacehd_wall_s', 'n_rep'});

R = walker_sweep(0.2, 40, 2e-3, inf);
for N = [80, 160]
    R = [R; walker_sweep(0.2, N, 2e-3, inf)]; %#ok<AGROW>
end
R.dev_vs_bvp = R.x_tip / B.bvp_x_tip(abs(B.eta_cyl - 0.2) < 1e-12) - 1;

if ~isfolder(ip.Results.OutDir)
    mkdir(ip.Results.OutDir);
end
writetable(T, fullfile(ip.Results.OutDir, 'walker_comparison.csv'));
writetable(R, fullfile(ip.Results.OutDir, 'walker_refinement.csv'));
summary = struct('table', T, 'refinement', R);
clear restore_path
end


function T = walker_sweep(eta_list, N_list, epsilon, cap_s)
global WALKER_UNIFORM_U %#ok<GVMIS> read by validation/reference/walker2020/background_flow.m
A_n = 0.5 / (log(2 / epsilon) - 0.5);     % perpendicular drag / (8 pi mu)
EH = 1000;
tau_b = A_n * EH / 1.875104^4;            % cantilever time in the units of that code
rows = zeros(numel(eta_list), 9);
Z = [];
N_prev = 0;
for k = 1:numel(eta_list)
    eta = eta_list(k);
    N = N_list(k);
    WALKER_UNIFORM_U = eta / (EH * A_n);
    if isempty(Z) || N ~= N_prev
        Z = [0; 0; 0; (pi / 2) * ones(N, 1); (pi / 2) * ones(N, 1); zeros(N, 1)];
    end
    T_max = max(10 * tau_b, 2 / WALKER_UNIFORM_U);
    rhs = @(t, z) dz_free_space(t, z, EH, N, epsilon, eye(3), true);
    t0 = tic;
    opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-7, ...
        'Events', @(t, z) steady_event(t, z, rhs, N, 1e-5 / tau_b), ...
        'OutputFcn', @(t, y, flag) cap_output(flag, t0, cap_s));
    sol = ode15s(rhs, [0, T_max], Z, opts);
    wall_s = toc(t0);
    Z = sol.y(:, end);
    [x, y, ~] = spatial_coords(Z);
    steady = ~isempty(sol.ie) || sol.x(end) >= T_max * (1 - 1e-9);
    rows(k, :) = [eta, N, x(end), y(end), wall_s, steady, sol.stats.nsteps, ...
        sol.stats.nfevals, sol.stats.npds];
    fprintf('  Walker et al.: eta %6.1f N %3d | tip (%.5f, %.5f) | %7.2f s | completed %d | %d Jacobians\n', ...
        eta, N, x(end), y(end), wall_s, steady, sol.stats.npds);
    N_prev = N;
end
T = array2table(rows, 'VariableNames', {'eta_cyl', 'N_seg', 'x_tip', 'y_tip', 'wall_s', ...
    'steady', 'steps', 'rhs_calls', 'jacobians'});
end


function [value, isterminal, direction] = steady_event(t, z, rhs, N, tol)
dz = rhs(t, z);
value = max(abs(dz(4:3 + 2 * N))) - tol;
isterminal = 1;
direction = -1;
end


function stop = cap_output(flag, t0, cap_s)
stop = isempty(flag) && toc(t0) > cap_s;
end
