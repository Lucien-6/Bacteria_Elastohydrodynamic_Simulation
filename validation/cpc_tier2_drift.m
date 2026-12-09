function summary = cpc_tier2_drift(varargin)
%CPC_TIER2_DRIFT  Antithetic check of the implicit Ito drift of the Tier-2 joint scheme
%
%  Description:
%    The joint scheme (brownian.pili_thermal) holds the thermal generalised
%    forces constant over one interval.  The noise part is
%    M_joint^{-1} L eta sqrt(dt_B) / dt_B.  The held-load correction adds
%    [0_6; -kT c] to the generalised thermal force, cancelling the spurious
%    adiabatic drift kT M_joint [0_6; c] in both modal and body coordinates.
%    The modal part is realised as body-frame centreline loads.  To leading
%    order within the adiabatic window the mean body displacement is then
%    kB T div(M_joint) dt_B, the divergence running over all thermal
%    coordinates y = (X, theta, a_1..a_n).  Its translational part is
%        kB T [ eps_ijn M_TR(n, j) + sum_l d M(i, 6+l) / d a_l ],
%    a rotational term (Eq. (12) applied to the joint mobility) plus a modal
%    term; d/d a_l is a central difference along the kinematic direction of
%    mode l (info.W of compute_effective_coupled_brownian).
%
%    The mean is computed without sampling error as in cpc_ito_drift: one
%    interval from the same state with eta = 0 and eta = +/-e_k,
%    k = 1..6+n.  The realised drift is split into its component along the
%    prediction (rel_err_par, signed) and the remainder (rel_err_perp), both
%    relative to the magnitude of the prediction.  The scheme has an O(dt_B)
%    weak error, so no pass band is set; the check reports the dt_B
%    dependence.
%
%    The prediction is also evaluated for n_o = 1..max(PredOrders) thermal
%    orders, with the contribution of every mode; at the straight rest state
%    it depends on how many modes are thermalised.
%
%    Case: the 'pilus' cell of cpc_ito_drift (capsule, N = 300, one 3 um
%    pilus at site 2, default E, gravity off, at rest), realised drift with
%    n_o = 2 thermal bending orders (n = 4 modes).
%
%  Syntax:
%    summary = cpc_tier2_drift()
%    summary = cpc_tier2_drift('DtB', dt_values_s, 'PredOrders', orders, 'OutDir', outdir)
%
%  Output:
%    summary - struct with .table (one row per dt_B, n_o = 2) and .orders
%              (one row per n_o and mode: order, relaxation time, drift
%              contribution and the total prediction for that n_o).  Written
%              to <OutDir>/ito_drift_tier2.csv and ito_drift_tier2_orders.csv
%              unless OutDir is empty ('' by request; default
%              output/cpc_checks).
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04

ip = inputParser;
addParameter(ip, 'DtB', [1e-4, 2.5e-4, 5e-4, 1e-3, 2e-3, 3e-3, 5e-3]);
addParameter(ip, 'PredOrders', 1:3);
addParameter(ip, 'OutDir', []);
parse(ip, varargin{:});

root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'MATLAB Add-On', ...
    'Suite of functions to perform uniform sampling of a sphere'));
outdir = ip.Results.OutDir;
if isnumeric(outdir) && isempty(outdir)
    outdir = fullfile(root, 'output', 'cpc_checks');
end

[p0, Z0] = build_pilus_case();

%% Prediction kT div(M_joint) for each number of thermal orders
order_rows = {};
for n_o = ip.Results.PredOrders(:).'
    q = p0;
    q.brown_pili = init_pili_brownian_modes(Z0, q, n_o);
    [d_rot, d_modes] = ito_drift_joint(Z0, q);
    d_tot = d_rot + sum(d_modes, 2);
    bp = q.brown_pili;
    for l = 1:bp.n_modes
        order_rows{end + 1} = table(n_o, l, bp.order(l), bp.tau_s(l), 1e6 * d_modes(:, l).', ...
            1e6 * norm(d_rot), 1e6 * norm(sum(d_modes, 2)), 1e6 * norm(d_tot), ...
            'VariableNames', {'n_o', 'mode', 'order', 'tau_s', 'drift_mode_vec_um_s', ...
            'drift_rot_um_s', 'drift_modal_um_s', 'drift_pred_um_s'}); %#ok<AGROW>
    end
    fprintf('  n_o = %d (n = %d): prediction %.5f um/s (rotational %.5f, modal %.5f)\n', ...
        n_o, bp.n_modes, 1e6 * norm(d_tot), 1e6 * norm(d_rot), 1e6 * norm(sum(d_modes, 2)));
end
T_orders = vertcat(order_rows{:});

%% Realised drift with n_o = 2
p = p0;
p.brown_pili = init_pili_brownian_modes(Z0, p, 2);
n = p.brown_pili.n_modes;
tau_fast = p.scales.T_0 / max(p.brown_pili.rate);
tau_det = p.scales.T_0 / p.brown_pili.next_rate;
[drift_rot, drift_modes] = ito_drift_joint(Z0, p);
drift_modal = sum(drift_modes, 2);
drift_pred = drift_rot + drift_modal;
e_par = drift_pred / norm(drift_pred);
fprintf('  n_o = 2: tau_det = %.4g s, fastest thermal tau = %.4g s\n', tau_det, tau_fast);

opts = odeset('AbsTol', 1e-11, 'RelTol', 1e-11);
n_y = 6 + n;
dts = ip.Results.DtB(:).';
rows = cell(numel(dts), 1);
for i = 1:numel(dts)
    dt_B = dts(i);
    d0 = interval_shift(Z0, p, dt_B, zeros(n_y, 1), opts);
    mean_shift = d0;
    for k = 1:n_y
        e = zeros(n_y, 1);
        e(k) = 1;
        mean_shift = mean_shift + 0.5 * (interval_shift(Z0, p, dt_B, e, opts) + ...
            interval_shift(Z0, p, dt_B, -e, opts)) - d0;
    end
    drift_sim = mean_shift / dt_B;
    s_par = e_par.' * drift_sim;
    rel_err = norm(drift_sim - drift_pred) / norm(drift_pred);
    rel_par = s_par / norm(drift_pred) - 1;
    rel_perp = norm(drift_sim - s_par * e_par) / norm(drift_pred);
    rows{i} = table(dt_B, dt_B / tau_det, dt_B / tau_fast, 1e6 * norm(drift_pred), ...
        1e6 * norm(drift_rot), 1e6 * norm(drift_modal), 1e6 * norm(drift_sim), ...
        1e6 * drift_pred.', 1e6 * drift_sim.', rel_err, rel_par, rel_perp, ...
        'VariableNames', {'dt_B_s', 'x_hold', 'x_fast', 'drift_pred_um_s', ...
        'drift_pred_rot_um_s', 'drift_pred_modal_um_s', 'drift_sim_um_s', ...
        'drift_pred_vec_um_s', 'drift_sim_vec_um_s', 'rel_err', 'rel_err_par', 'rel_err_perp'});
    fprintf(['  dt_B = %.2e s (x_hold %.2f, x_fast %.3f) | realised %.5f um/s | ', ...
        'along %+.2e, transverse %.2e\n'], dt_B, dt_B / tau_det, dt_B / tau_fast, ...
        1e6 * norm(drift_sim), rel_par, rel_perp);
end
T = vertcat(rows{:});

summary = struct('table', T, 'orders', T_orders);
if ~isempty(outdir)
    if ~isfolder(outdir)
        mkdir(outdir);
    end
    writetable(T, fullfile(outdir, 'ito_drift_tier2.csv'));
    writetable(T_orders, fullfile(outdir, 'ito_drift_tier2_orders.csv'));
end
end


function [p, Z0] = build_pilus_case()
nolog = @(varargin) [];
[Pili_Matrix, ext] = parse_pili_config(struct('type', 'linear', 'length_um', 3, 'site', 2));
p = init_coupled_params('geometry_mode', 'parametric', 'minor_axis', 0.4e-6, ...
    'major_axis', 1.25e-6, 'N_body', 300, 'alpha_0', pi / 3, 'E', 3.279e8, 'r_pili', 3e-9, ...
    'sigma', 0.2, 'hydro_radius_factor', sqrt(2), 'seg_per_um', 10, 'N_segments', 30, ...
    'Pili_Matrix', Pili_Matrix, 'root_coupling', {ext.root_coupling}, ...
    'motor_torque', {ext.motor_torque}, 'mu', 1e-3, 'rho_bac', 998.232, ...
    'rho_fluid', 998.232, 'Temper', 293.15, 'logf', nolog, 'logf_file', nolog);
Z0 = init_coupled_state(p, nolog);
[Z0, p] = adaptive_basis_check(Z0, p);
end


function [d_rot, d_modes] = ito_drift_joint(Z0, p)
%ITO_DRIFT_JOINT  Translational kT div(M_joint) [m/s]: rotational term and one column per mode.
kT = 1.380649e-23 * p.dim.Temper / (p.scales.F_0 * p.scales.L_0);
U_0 = p.scales.L_0 / p.scales.T_0;
n = p.brown_pili.n_modes;
[M, info] = compute_effective_coupled_brownian(Z0, p);
M_tr = M(1:3, 4:6);
d_rot = kT * U_0 * [M_tr(3, 2) - M_tr(2, 3); M_tr(1, 3) - M_tr(3, 1); M_tr(2, 1) - M_tr(1, 2)];
d_modes = zeros(3, n);
for l = 1:n
    w = info.W(7:end, 6 + l);
    h = min(2e-3, 1e-2 / max(abs(w)));
    col = zeros(3, 2);
    for s = 1:2
        Z_s = Z0;
        Z_s(8:end) = Z_s(8:end) + (3 - 2 * s) * h * w;
        M_s = compute_effective_coupled_brownian(Z_s, p);
        col(:, s) = M_s(1:3, 6 + l);
    end
    d_modes(:, l) = kT * U_0 * (col(:, 1) - col(:, 2)) / (2 * h);
end
end


function dX = interval_shift(Z0, p, dt_B_s, eta, opts)
%INTERVAL_SHIFT  Body displacement [m] over one Tier-2 Brownian interval.
[p.brown_force_dimless, ~, p.brown_pili_force, ~, p.brown_pili_tau] = ...
    sample_brownian_coupled_force(Z0, p, dt_B_s, [], eta);
o = odeset(opts, 'Jacobian', @(t, Y) ode_coupled_jacobian(t, Y, p));
sol = ode15s(@(t, Y) ode_coupled_rhs(t, Y, p), [0, dt_B_s / p.scales.T_0], Z0, o);
dX = (sol.y(1:3, end) - Z0(1:3)) * p.scales.L_0;
end
