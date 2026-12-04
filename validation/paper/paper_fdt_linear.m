function T = paper_fdt_linear(varargin)
%PAPER_FDT_LINEAR  Add the linear coupled FDT reference to validation_fdt.csv
%
%  Description:
%    paper_collect writes output/<out_root>/results/validation_fdt.csv with the
%    fluctuation-dissipation ratios R_T and R_R of the VAL-ein-* ensembles.  For
%    the cases with thermalised pilus bending modes (VAL-ein-th-*) those ratios
%    are taken against the long-time rigid-shape limit kT * mu_rigid.  This
%    routine appends the lag-dependent stationary variance of the linearised
%    coupled model (pba_linear_model, pba_linear_cov; Supplementary Fig. S5):
%
%      var_T_lin_um2, var_R_lin_rad2   traces of the translational and
%                                      rotational blocks of C_body(tau)
%      R_T_lin, R_R_lin (and _se)      measured variance over that prediction
%      R_R_lin_valid_window            var_R_lin <= 1.2 (small-angle window)
%
%    Rigid cells keep R_*_lin = R_*, because their linear prediction is
%    6 D_0 tau.  The model of every VAL-ein-th case is rebuilt from the
%    parameters saved with its first repeat.  The table is read, extended and
%    written back in place, so a second call returns the same table.
%
%  Syntax:
%    T = paper_fdt_linear
%    T = paper_fdt_linear('OutRoot', 'paper')
%
%  Output:
%    T - the extended table (also written to validation_fdt.csv)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04

ip = inputParser;
addParameter(ip, 'OutRoot', 'paper');
parse(ip, varargin{:});
out_root = ip.Results.OutRoot;

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root);
addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'validation', 'paper'));
addpath(fullfile(root, 'validation', 'thermal'));
P = paper_params();

csv_file = fullfile(root, 'output', out_root, 'results', 'validation_fdt.csv');
if ~isfile(csv_file)
    error('paper_fdt_linear:NoTable', 'Missing %s; run paper_collect first.', csv_file);
end
T = readtable(csv_file, 'TextType', 'string');

varT_lin = 6 .* T.D_T0_um2_s .* T.tau_s;
varR_lin = 6 .* T.D_R0_rad2_s .* T.tau_s;
R_T_lin = T.R_T;
R_T_lin_se = T.R_T_se;
R_R_lin = T.R_R;
R_R_lin_se = T.R_R_se;
valid_lin = T.R_R_valid_window;

kB = 1.380649e-23;
dtB = P.val.ein_th_dt_B;
tags = unique(T.id(startsWith(T.id, "VAL-ein-th-")), 'stable');
for it = 1:numel(tags)
    tag = tags(it);
    mask = (T.id == tag);
    mat_file = fullfile(root, 'output', out_root, 'VAL', char(tag), 'rep001', 'simulation_results.mat');
    S = load(mat_file, 'params');
    params = S.params;
    Z0 = init_coupled_state(params);
    [Z0, params] = adaptive_basis_check(Z0, params);
    lm = pba_linear_model(params, Z0, 2);
    kT = kB * P.fluid.Temper / lm.FL;
    taus = T.tau_s(mask);
    n_steps = round(max(taus) / dtB);
    cov = pba_linear_cov(lm, kT, dtB, n_steps, 'coupled', 'stationary');
    D_T_rig = trace(lm.mu_rigid(1:3, 1:3)) * kT * (lm.L_0 * 1e6)^2 / lm.T_0 / 3;
    D_R_rig = trace(lm.mu_rigid(4:6, 4:6)) * kT / lm.T_0 / 3;
    idx_rows = find(mask);
    for ii = 1:numel(idx_rows)
        r = idx_rows(ii);
        tau = T.tau_s(r);
        k = round(tau / dtB) + 1;
        C = cov.C_body(:, :, k);
        vT = trace(C(1:3, 1:3)) * (lm.L_0 * 1e6)^2;
        vR = trace(C(4:6, 4:6));
        varT_lin(r) = vT;
        varR_lin(r) = vR;
        facT = vT / (6 * D_T_rig * tau);
        facR = vR / (6 * D_R_rig * tau);
        R_T_lin(r) = T.R_T(r) / facT;
        R_T_lin_se(r) = T.R_T_se(r) / facT;
        R_R_lin(r) = T.R_R(r) / facR;
        R_R_lin_se(r) = T.R_R_se(r) / facR;
        valid_lin(r) = double(vR <= 1.2);
    end
    sub_v = valid_lin(mask) == 1;
    fprintf(['%s: R_T_lin [%.3f, %.3f] | valid tau_max = %.2f s, R_R_lin [%.3f, %.3f] | ', ...
        'var_R_lin(tau_max) = %.3f\n'], tag, min(R_T_lin(mask)), max(R_T_lin(mask)), ...
        max(taus(sub_v)), min(R_R_lin(mask & valid_lin == 1)), ...
        max(R_R_lin(mask & valid_lin == 1)), varR_lin(idx_rows(end)));
end

T.var_T_lin_um2 = varT_lin;
T.var_R_lin_rad2 = varR_lin;
T.R_T_lin = R_T_lin;
T.R_T_lin_se = R_T_lin_se;
T.R_R_lin = R_R_lin;
T.R_R_lin_se = R_R_lin_se;
T.R_R_lin_valid_window = valid_lin;
writetable(T, csv_file);
fprintf('paper_fdt_linear: linear FDT reference written to %s\n', csv_file);
end
