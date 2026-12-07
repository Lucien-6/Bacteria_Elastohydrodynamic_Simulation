function summary = cpc_ito_drift(varargin)
%CPC_ITO_DRIFT  Antithetic check of the implicit Ito drift of the Tier-1 force realisation
%
%  Description:
%    The body-only Brownian scheme holds the generalised force
%    f = M_eff^{-1} L_eff eta sqrt(dt_B) / dt_B constant over one interval.
%    Eq. (12) of the paper states that the mean body displacement is then
%    kB T div(M_eff) dt_B to leading order, with translational part
%    kB T eps_ijn M_TR(n, j).  The mean is computed without sampling error:
%    one interval is integrated from the same state with eta = 0 and with
%    eta = +/-e_k (k = 1..6).  Half the sum of each antithetic pair cancels
%    every odd order in eta, and the sum over the six axes reproduces the
%    Gaussian mean of the quadratic term, so the estimate equals the mean
%    displacement up to O(dt_B^2).
%
%    Cases (gravity off, initial state at rest):
%      offset_sphere  rigid sphere (a = 1 um, N = 300) whose reference point
%                     lies d = 0.5 um from its centre; Eq. (12) gives 2 D_r d
%                     with D_r of the discretised sphere, not the Stokes value
%      pilus_stiff    capsule (N = 300) with one 3 um pilus at site 2, E x 1e4
%      pilus          the same cell at the default E = 3.279e8 Pa
%
%    For the pilus cases Eq. (12) is also evaluated with the rigid-shape
%    mobility M_rigid (pilus frozen in its straight rest shape,
%    pba_linear_model), and the ratio of the rotational traces of M_rigid
%    and M_eff is reported.  M_eff is the instantaneous mobility that the
%    scheme samples; within an interval the bending modes faster than dt_B
%    relax and stiffen the response towards M_rigid.
%
%  Syntax:
%    summary = cpc_ito_drift()
%    summary = cpc_ito_drift('DtB', dt_values_s, 'Cases', names, 'OutDir', outdir)
%
%  Output:
%    summary - struct with .table (one row per case and dt_B) and .passed
%              (offset_sphere within 1e-3 of Eq. (12) at every dt_B).  The
%              table is written to <OutDir>/ito_drift.csv unless OutDir is
%              empty ('' by request; default output/cpc_checks).
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04
%  Updated: 2026-12-04 — Eq. (12) with the rigid-shape mobility for the pilus cases.

ip = inputParser;
addParameter(ip, 'DtB', [0.05, 0.02, 0.01, 0.005]);
addParameter(ip, 'Cases', {'offset_sphere', 'pilus_stiff', 'pilus'});
addParameter(ip, 'OutDir', []);
parse(ip, varargin{:});

root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'MATLAB Add-On', ...
    'Suite of functions to perform uniform sampling of a sphere'));
addpath(fullfile(root, 'validation', 'thermal'));
outdir = ip.Results.OutDir;
if isnumeric(outdir) && isempty(outdir)
    outdir = fullfile(root, 'output', 'cpc_checks');
end

opts = odeset('AbsTol', 1e-11, 'RelTol', 1e-11);
rows = {};
for c = 1:numel(ip.Results.Cases)
    name = ip.Results.Cases{c};
    [p, Z0, cleanup] = build_case(name); %#ok<ASGLU> keeps the temporary point file alive
    [~, ~, M_dim] = compute_effective_body_brownian(Z0, p);
    M_tr = M_dim(1:3, 4:6);
    drift_pred = 1.380649e-23 * p.dim.Temper * ...
        [M_tr(3, 2) - M_tr(2, 3); M_tr(1, 3) - M_tr(3, 1); M_tr(2, 1) - M_tr(1, 2)];
    drift_rigid = nan(3, 1);
    rr_ratio = NaN;
    if p.M_pili > 0
        lm = pba_linear_model(p, Z0, 2);
        kT_U0 = 1.380649e-23 * p.dim.Temper / (p.scales.F_0 * p.scales.L_0) * ...
            p.scales.L_0 / p.scales.T_0;
        axial = @(B) [B(3, 2) - B(2, 3); B(1, 3) - B(3, 1); B(2, 1) - B(1, 2)];
        if norm(kT_U0 * axial(lm.mu_body(1:3, 4:6)) - drift_pred) > 1e-6 * norm(drift_pred)
            warning('cpc_ito_drift:MobilityMismatch', ...
                'M_eff of pba_linear_model differs from compute_effective_body_brownian.');
        end
        drift_rigid = kT_U0 * axial(lm.mu_rigid(1:3, 4:6));
        rr_ratio = trace(lm.mu_rigid(4:6, 4:6)) / trace(lm.mu_body(4:6, 4:6));
        fprintf('  %-13s Eq. (12) with M_rigid %.5f um/s | tr M_rigid,RR / tr M_eff,RR = %.3f\n', ...
            name, 1e6 * norm(drift_rigid), rr_ratio);
    end
    for dt_B = ip.Results.DtB(:).'
        d0 = interval_shift(Z0, p, dt_B, zeros(6, 1), opts);
        mean_shift = d0;
        for k = 1:6
            e = zeros(6, 1);
            e(k) = 1;
            mean_shift = mean_shift + 0.5 * (interval_shift(Z0, p, dt_B, e, opts) + ...
                interval_shift(Z0, p, dt_B, -e, opts)) - d0;
        end
        drift_sim = mean_shift / dt_B;
        rel_err = norm(drift_sim - drift_pred) / norm(drift_pred);
        rows{end + 1} = table(string(name), dt_B, 1e6 * norm(drift_pred), 1e6 * norm(drift_sim), ...
            1e6 * drift_pred.', 1e6 * drift_sim.', rel_err, 1e6 * norm(drift_rigid), rr_ratio, ...
            'VariableNames', {'case_id', 'dt_B_s', 'drift_eq12_um_s', 'drift_sim_um_s', ...
            'drift_eq12_vec_um_s', 'drift_sim_vec_um_s', 'rel_err', ...
            'drift_eq12_rigid_um_s', 'rr_rigid_over_eff'}); %#ok<AGROW>
        fprintf('  %-13s dt_B = %.3f s | Eq. (12) %.5f um/s | realised %.5f um/s | rel err %.2e\n', ...
            name, dt_B, 1e6 * norm(drift_pred), 1e6 * norm(drift_sim), rel_err);
    end
    clear cleanup
end
T = vertcat(rows{:});
sphere_rows = T.case_id == "offset_sphere";
passed = ~any(sphere_rows) || all(T.rel_err(sphere_rows) <= 1e-3);
summary = struct('table', T, 'passed', passed);
if ~isempty(outdir)
    if ~isfolder(outdir)
        mkdir(outdir);
    end
    writetable(T, fullfile(outdir, 'ito_drift.csv'));
end
end


function [p, Z0, cleanup] = build_case(name)
nolog = @(varargin) [];
common = {'mu', 1e-3, 'rho_bac', 998.232, 'rho_fluid', 998.232, 'Temper', 293.15, ...
    'logf', nolog, 'logf_file', nolog};
cleanup = [];
switch name
    case 'offset_sphere'
        a = 1e-6;
        n = 300;
        k = (0:n - 1).' + 0.5;
        phi = acos(1 - 2 * k / n);
        th = pi * (1 + sqrt(5)) * k;
        pts_file = [tempname, '.csv'];
        writematrix(a * [sin(phi) .* cos(th), sin(phi) .* sin(th), cos(phi)] + [0.5e-6, 0, 0], pts_file);
        cleanup = onCleanup(@() delete(pts_file));
        p = init_coupled_params('geometry_mode', 'custom', 'alpha_0', 0, ...
            'custom_geometry', struct('body_points_file', pts_file, 'L_0_override', a), ...
            'N_segments', zeros(1, 0), 'Pili_Matrix', zeros(8, 0), ...
            'root_coupling', {}, 'motor_torque', {}, common{:});
    case {'pilus_stiff', 'pilus'}
        E = 3.279e8;
        if strcmp(name, 'pilus_stiff')
            E = 1e4 * E;
        end
        [Pili_Matrix, ext] = parse_pili_config(struct('type', 'linear', 'length_um', 3, 'site', 2));
        p = init_coupled_params('geometry_mode', 'parametric', 'minor_axis', 0.4e-6, ...
            'major_axis', 1.25e-6, 'N_body', 300, 'alpha_0', pi / 3, 'E', E, 'r_pili', 3e-9, ...
            'sigma', 0.2, 'hydro_radius_factor', sqrt(2), 'seg_per_um', 10, 'N_segments', 30, ...
            'Pili_Matrix', Pili_Matrix, 'root_coupling', {ext.root_coupling}, ...
            'motor_torque', {ext.motor_torque}, common{:});
    otherwise
        error('cpc_ito_drift:UnknownCase', 'Unknown case "%s".', name);
end
Z0 = init_coupled_state(p, nolog);
[Z0, p] = adaptive_basis_check(Z0, p);
end


function dX = interval_shift(Z0, p, dt_B_s, eta, opts)
%INTERVAL_SHIFT  Body displacement [m] over one force-realised Brownian interval.
p.brown_force_dimless = sample_brownian_body_force(Z0, p, dt_B_s, [], eta);
o = opts;
if p.M_pili > 0
    o = odeset(opts, 'Jacobian', @(t, Y) ode_coupled_jacobian(t, Y, p));
end
sol = ode15s(@(t, Y) ode_coupled_rhs(t, Y, p), [0, dt_B_s / p.scales.T_0], Z0, o);
dX = (sol.y(1:3, end) - Z0(1:3)) * p.scales.L_0;
end
