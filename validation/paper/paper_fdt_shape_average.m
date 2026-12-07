function T = paper_fdt_shape_average(varargin)
%PAPER_FDT_SHAPE_AVERAGE  Long-lag FDT ratios against the equilibrium shape-averaged rigid mobility
%
%  Description:
%    The linear coupled FDT prediction of paper_fdt_linear approaches
%    2 kB T tr(mu_rigid) tau at long lags, with mu_rigid the rigid-shape body
%    mobility of the STRAIGHT filaments.  Thermal bending changes the shape
%    and therefore the rigid-shape mobility.  This function averages
%    tr(mu_rigid) over the saved equilibrium configurations of a thermalised
%    ensemble (every run, sample times Times) and replaces the long-time
%    slope of the linear prediction by the shape-averaged one:
%
%        Var_shape(tau) = Var_lin(tau) + (rho - 1) * 2 kB T tr(mu_rigid,0) tau,
%        rho = < tr mu_rigid > / tr mu_rigid,0,
%
%    separately for the translational and rotational blocks.  The ratios
%    R_shape = R_lin * Var_lin / Var_shape are meaningful at lags well beyond
%    the slow bending time, where the linear term dominates.  mu_rigid is the
%    Schur complement of the bending block of the coupled operator (as in
%    pba_linear_model), evaluated with the dense solver.
%
%  Syntax:
%    T = paper_fdt_shape_average()
%    T = paper_fdt_shape_average('OutRoot', 'paper', 'Id', 'VAL-ein-th-pili4', 'Times', [2 3 4 5 6])
%
%  Output:
%    T - table of the validation_fdt.csv rows of Id with R_T_shape, R_R_shape
%        and the trace ratios rho_T, rho_R (with standard errors over runs);
%        written to output/<OutRoot>/results/fdt_shape_average.csv.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04

ip = inputParser;
addParameter(ip, 'OutRoot', 'paper');
addParameter(ip, 'Id', 'VAL-ein-th-pili4');
addParameter(ip, 'Times', [2, 3, 4, 5, 6]);
parse(ip, varargin{:});

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(genpath(fullfile(root, 'src')));
out_root = fullfile(root, 'output', ip.Results.OutRoot);
case_dir = fullfile(out_root, 'VAL', ip.Results.Id);
reps = dir(fullfile(case_dir, 'rep*'));
if isempty(reps)
    error('paper_fdt_shape_average:NoRuns', 'No runs found in %s.', case_dir);
end
nolog = @(varargin) [];

S = load(fullfile(case_dir, reps(1).name, 'simulation_results.mat'), 'params');
p0 = S.params;
p0.logf = nolog;
p0.logf_file = nolog;
p0.body_precomp = [];
Z0 = init_coupled_state(p0, nolog);
[Z0, p0r] = adaptive_basis_check(Z0, p0);
mu0 = rigid_mobility(Z0, p0r);

times = ip.Results.Times;
tr_T = nan(numel(reps), numel(times));
tr_R = nan(numel(reps), numel(times));
for r = 1:numel(reps)
    R = load(fullfile(case_dir, reps(r).name, 'simulation_results.mat'), 'results');
    fs = R.results.flow_state;
    for j = 1:numel(times)
        i = find(abs(R.results.t - times(j)) < 1e-9, 1);
        p = p0;
        for k = 1:numel(p.rot)
            p.rot{k} = fs.rot{k}(:, :, i);
        end
        mu = rigid_mobility(fs.Z(:, i), p);
        tr_T(r, j) = trace(mu(1:3, 1:3));
        tr_R(r, j) = trace(mu(4:6, 4:6));
    end
end
rho_T_run = mean(tr_T, 2) / trace(mu0(1:3, 1:3));
rho_R_run = mean(tr_R, 2) / trace(mu0(4:6, 4:6));
rho_T = mean(rho_T_run);
rho_R = mean(rho_R_run);
rho_T_se = std(rho_T_run) / sqrt(numel(reps));
rho_R_se = std(rho_R_run) / sqrt(numel(reps));

kT = 1.380649e-23 * p0.dim.Temper / (p0.scales.F_0 * p0.scales.L_0);
slope_T_um2_s = 2 * kT * trace(mu0(1:3, 1:3)) * p0.scales.L_0^2 / p0.scales.T_0 * 1e12;
slope_R_rad2_s = 2 * kT * trace(mu0(4:6, 4:6)) / p0.scales.T_0;

F = readtable(fullfile(out_root, 'results', 'validation_fdt.csv'), 'TextType', 'string');
T = F(F.id == string(ip.Results.Id), {'id', 'n_runs', 'tau_s', 'var_T_lin_um2', 'var_R_lin_rad2', ...
    'R_T_lin', 'R_T_lin_se', 'R_R_lin', 'R_R_lin_se', 'R_R_lin_valid_window'});
T.R_T_shape = T.R_T_lin .* T.var_T_lin_um2 ./ (T.var_T_lin_um2 + (rho_T - 1) * slope_T_um2_s * T.tau_s);
T.R_R_shape = T.R_R_lin .* T.var_R_lin_rad2 ./ (T.var_R_lin_rad2 + (rho_R - 1) * slope_R_rad2_s * T.tau_s);
T.rho_T = repmat(rho_T, height(T), 1);
T.rho_T_se = repmat(rho_T_se, height(T), 1);
T.rho_R = repmat(rho_R, height(T), 1);
T.rho_R_se = repmat(rho_R_se, height(T), 1);
writetable(T, fullfile(out_root, 'results', 'fdt_shape_average.csv'));

long = T.tau_s >= 2 - 1e-9 & T.tau_s <= 3.5 + 1e-9;
fprintf(['%s: rho_T = %.4f +/- %.4f, rho_R = %.4f +/- %.4f (%d runs x %d times); ', ...
    'tau 2-3.5 s: R_T %.3f-%.3f -> %.3f-%.3f, R_R %.3f-%.3f -> %.3f-%.3f\n'], ...
    ip.Results.Id, rho_T, rho_T_se, rho_R, rho_R_se, numel(reps), numel(times), ...
    min(T.R_T_lin(long)), max(T.R_T_lin(long)), min(T.R_T_shape(long)), max(T.R_T_shape(long)), ...
    min(T.R_R_lin(long)), max(T.R_R_lin(long)), min(T.R_R_shape(long)), max(T.R_R_shape(long)));
end


function mu = rigid_mobility(Z, p)
%RIGID_MOBILITY  Rigid-shape 6x6 body mobility: Schur complement of the bending block.
[~, layout] = pili_bending_coords(Z, p);
lin_sys = build_coupled_lin_sys(Z, p);
n_state = size(lin_sys, 1);
nx = layout.nx;
Rx = zeros(n_state, nx);
Rx(sub2ind(size(Rx), layout.rows, 1:nx)) = -1 ./ layout.wE;
Rb = zeros(n_state, 6);
Rb(1:6, 1:6) = -eye(6);
zz = lin_sys \ [Rx, Rb];
zx = zz(:, 1:nx);
zb = zz(:, nx + 1:end);
Mx = pili_bending_rates(Z, p, layout, zx);
Xb = pili_bending_rates(Z, p, layout, zb);
mu = zb(1:6, :) - zx(1:6, :) * (Mx \ Xb);
mu = 0.5 * (mu + mu');
end
