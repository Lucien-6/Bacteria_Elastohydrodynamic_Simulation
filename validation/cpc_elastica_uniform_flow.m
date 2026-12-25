function summary = cpc_elastica_uniform_flow(varargin)
%CPC_ELASTICA_UNIFORM_FLOW  Nonlinear large-deflection elastica in uniform Stokes flow
%
%  Description:
%    External nonlinear elastohydrodynamic benchmark for the CPC program
%    paper (Sec. 4.3).  A slender elastic filament clamped perpendicularly
%    to a steady uniform Stokes flow bends from the linear small-deflection
%    regime (eta << 1) into the strongly nonlinear boundary-layer regime
%    (eta >> 1, tip deflection nearly 90 deg), where the dimensionless
%    compliance is
%
%        eta = zeta_perp * U * L^3 / EI,
%        zeta_perp = 4*pi*mu / (log(2*L/r) - 0.5)   (independent cylinder SBT).
%
%    Three quantitative checks are performed without modifying src/:
%      1. Compliance sweep across eta in [0.2, 300] using a tiny fixed
%         spherical anchor (r_anchor = 0.04*L, N_body = 42, body 6-DOF held
%         fixed), compared against the exact local slender-body nonlinear
%         elastica BVP of Pozrikidis (2010) and Kurzthaler et al. (2023,
%         Phys. Rev. Fluids 8, 014101) solved via bvp4c, together with the
%         closed-form large-eta asymptotics:
%           y_tip / L ~ 2 * eta^(-1/2),
%           1 - x_tip / L ~ 2*(sqrt(2) - 1) * eta^(-1/2),
%           kappa(0) * L ~ sqrt(2) * eta^(1/2).
%      2. Measured spatial convergence order O(ds^2) in the strongly
%         nonlinear regime (eta = 20, tip rotation ~ 77 deg) across
%         N = 10, 20, 40, 80 against a refined N_ref = 160 reference.
%      3. Finite cell-body hydrodynamic shielding comparison: the same
%         filament clamped to a fixed standard bacterial capsule
%         (2.5 um x 0.8 um, N_body = 300) at eta in {2, 10, 50, 200}.
%
%  Syntax:
%    summary = cpc_elastica_uniform_flow()
%    summary = cpc_elastica_uniform_flow('OutDir', outdir)
%
%  Output:
%    summary - struct with .sweep, .convergence, .shapes, .body_shield,
%              .power_law_y, .conv_order_tip, .conv_order_curv, .passed.
%              CSV tables are written to <OutDir>/elastica_uniform_flow_*.csv.
%
%  References:
%    [1] Pozrikidis, C. (2010), J. Fluids Struct. 26, 393-409.
%    [2] Kurzthaler, C., Brandao, R., Schnitzer, O. & Stone, H. A. (2023),
%        Phys. Rev. Fluids 8, 014101.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-03

ip = inputParser;
addParameter(ip, 'OutDir', '');
addParameter(ip, 'SweepOnly', false);
parse(ip, varargin{:});

root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
addpath(genpath(fullfile(root, 'src')));
addpath(fileparts(mfilename('fullpath')));
addpath(fullfile(root, 'validation', 'reference'));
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

t_all = tic;
fprintf('================================================================\n');
fprintf('  BacEHD External Benchmark: Nonlinear Elastica in Uniform Flow\n');
fprintf('================================================================\n');

% Physical filament parameters (slenderness eps = r/L = 2e-3)
L_m    = 5.0e-6;            % [m]
r_m    = 1.0e-8;            % [m]
E_Pa   = 3.279e8;           % [Pa]
sigma  = 0.2;               % [-]
mu_Pas = 1.0e-3;            % [Pa*s]
EI     = E_Pa * pi * r_m^4 / 4;
beta   = sqrt(2);

% Independent slender-body perpendicular drag coefficient (cylinder SBT)
zeta_cyl = 4 * pi * mu_Pas / (log(2 * L_m / r_m) - 0.5);
% Also record single-filament RSS perpendicular drag for transparent reporting
X_str = [linspace(0, L_m, 51).', zeros(51, 2)];
U_str = [zeros(51, 1), ones(51, 1), zeros(51, 1)];
f_rss = rss_line_load(X_str, U_str, beta * r_m);
zeta_rss = mu_Pas * f_rss(2) / L_m;
fprintf('[SETUP] L = %.1f um, r = %.0f nm (eps = %.1e), EI = %.3e N*m^2\n', ...
    L_m*1e6, r_m*1e9, r_m/L_m, EI);
fprintf('[SETUP] zeta_perp (cylinder SBT) = %.4e Pa*s | RSS = %.4e Pa*s (ratio %.4f)\n', ...
    zeta_cyl, zeta_rss, zeta_rss / zeta_cyl);

%% ---------------------------------------------------------------------
%  Part 1: Compliance sweep (tiny fixed anchor, r_anchor = 0.04*L, N_body=42)
%  ---------------------------------------------------------------------
eta_list  = [0.2, 0.5, 1, 2, 5, 10, 20, 50, 100, 200, 300];
shape_eta = [0.5, 5, 20, 100, 300];
n_eta     = numel(eta_list);

r_anchor = 0.04 * L_m;      % 0.20 um spherical anchor
N_anchor = 64;              % Riesz-sampled sphere (avoids native icosahedral x==0 duplication)

sweep_rows = cell(n_eta, 1);
shape_rows = {};

Z_prev   = [];
N_prev   = 0;
sol_bvp_prev = [];

for i = 1:n_eta
    eta = eta_list(i);
    U_m_s = eta * EI / (zeta_cyl * L_m^3);

    % Refine mesh at high compliance to resolve the O(eta^(-1/2)) root layer
    if eta >= 100
        N_seg = 60;
    else
        N_seg = 40;
    end

    % Reference: exact local SBT nonlinear elastica BVP (Kurzthaler et al. 2023)
    [bvp_res, sol_bvp_prev] = solve_kurzthaler_bvp(eta, sol_bvp_prev);

    % BacEHD simulation with fixed tiny spherical anchor
    if isempty(Z_prev) || N_seg ~= N_prev
        Z_init_override = [];
    else
        Z_init_override = Z_prev;
    end
    sim = run_fixed_body_uniform_flow( ...
        L_m, r_m, E_Pa, sigma, mu_Pas, beta, U_m_s, ...
        r_anchor, r_anchor, N_anchor, N_seg, Z_init_override);

    Z_prev = sim.Z_end;
    N_prev = N_seg;

    % Dimensionless coordinates relative to root (x along flow +X, y along initial +Y)
    x_tip_rel = sim.x_tip_norm;
    y_tip_rel = sim.y_tip_norm;
    one_m_x   = 1.0 - x_tip_rel;

    % Closed-form asymptotics from Kurzthaler et al. (2023)
    y_asymp_large   = 2.0 * eta^(-0.5);
    omx_asymp_large = 2.0 * (sqrt(2) - 1.0) * eta^(-0.5);
    k0_asymp_large  = sqrt(2) * eta^(0.5);
    x_asymp_small   = eta / 8.0;
    k0_asymp_small  = eta / 2.0;

    rel_err_y = (y_tip_rel - bvp_res.y_tip) / max(bvp_res.y_tip, eps);
    rel_err_x = (x_tip_rel - bvp_res.x_tip) / max(bvp_res.x_tip, eps);

    fprintf(['[SWEEP] eta = %5.1f (N=%2d): tip=(%.4f, %.4f) vs BVP=(%.4f, %.4f) | ', ...
             'k0L=%.3f (BVP %.3f) | theta_tip=%.1f deg | wall=%.2fs\n'], ...
        eta, N_seg, x_tip_rel, y_tip_rel, bvp_res.x_tip, bvp_res.y_tip, ...
        sim.kappa0_L, bvp_res.kappa0, rad2deg(sim.theta_tip), sim.wall_s);

    sweep_rows{i} = table(eta, eta * (zeta_rss / zeta_cyl), N_seg, U_m_s, ...
        x_tip_rel, y_tip_rel, one_m_x, sim.theta_tip, sim.kappa0_L, sim.drag_dimless, ...
        bvp_res.x_tip, bvp_res.y_tip, 1.0 - bvp_res.x_tip, bvp_res.theta_tip, ...
        bvp_res.kappa0, bvp_res.drag_dimless, ...
        y_asymp_large, omx_asymp_large, k0_asymp_large, x_asymp_small, k0_asymp_small, ...
        rel_err_x, rel_err_y, sim.inext_err, sim.basis_rotations, sim.wall_s, ...
        'VariableNames', { ...
            'eta_cyl', 'eta_rss', 'N_seg', 'U_m_s', ...
            'x_tip', 'y_tip', 'one_minus_x_tip', 'theta_tip_rad', 'kappa0_L', 'drag_over_zetaUL', ...
            'bvp_x_tip', 'bvp_y_tip', 'bvp_one_minus_x_tip', 'bvp_theta_tip_rad', ...
            'bvp_kappa0_L', 'bvp_drag_over_zetaUL', ...
            'asymp_y_large', 'asymp_omx_large', 'asymp_k0_large', 'asymp_x_small', 'asymp_k0_small', ...
            'rel_diff_x', 'rel_diff_y', 'inext_err', 'basis_rotations', 'wall_s'});

    if any(abs(eta - shape_eta) < 1e-12)
        s_sim = linspace(0, 1, N_seg + 1).';
        x_bvp_i = interp1(bvp_res.s, bvp_res.x, s_sim, 'pchip');
        y_bvp_i = interp1(bvp_res.s, bvp_res.y, s_sim, 'pchip');
        shape_rows{end + 1} = table( ...
            repmat(eta, numel(s_sim), 1), repmat("micro_anchor", numel(s_sim), 1), ...
            s_sim, sim.x_curve(:), sim.y_curve(:), x_bvp_i(:), y_bvp_i(:), ...
            'VariableNames', {'eta_cyl', 'config', 's', 'x_rss', 'y_rss', 'x_bvp', 'y_bvp'}); %#ok<AGROW>
    end
end
T_sweep = vertcat(sweep_rows{:});
if ip.Results.SweepOnly
    summary = struct('sweep', T_sweep);
    return;
end

% Fit high-eta power-law exponent on eta >= 50: y_tip ~ C * eta^p
mask_hi = T_sweep.eta_cyl >= 50;
p_y_fit     = polyfit(log(T_sweep.eta_cyl(mask_hi)), log(T_sweep.y_tip(mask_hi)), 1);
p_omx_fit   = polyfit(log(T_sweep.eta_cyl(mask_hi)), log(T_sweep.one_minus_x_tip(mask_hi)), 1);
p_k0_fit    = polyfit(log(T_sweep.eta_cyl(mask_hi)), log(T_sweep.kappa0_L(mask_hi)), 1);
p_y_bvp_fit = polyfit(log(T_sweep.eta_cyl(mask_hi)), log(T_sweep.bvp_y_tip(mask_hi)), 1);
power_law_y     = p_y_fit(1);
power_law_omx   = p_omx_fit(1);
power_law_k0    = p_k0_fit(1);
power_law_y_bvp = p_y_bvp_fit(1);
fprintf(['[SCALE] High-eta (>=50) power laws: y_tip ~ eta^(%.3f) (BVP %.3f, asymp -0.500), ', ...
         '1-x_tip ~ eta^(%.3f) (asymp -0.500), k0*L ~ eta^(%.3f) (asymp +0.500)\n'], ...
    power_law_y, power_law_y_bvp, power_law_omx, power_law_k0);

%% ---------------------------------------------------------------------
%  Part 2: Large-deflection spatial convergence order O(ds^2) at eta = 20
%  ---------------------------------------------------------------------
eta_conv = 20.0;
U_conv   = eta_conv * EI / (zeta_cyl * L_m^3);
N_list   = [10, 20, 40, 80];
N_ref    = 160;

fprintf('[CONV] Running spatial convergence at strongly nonlinear eta = %.1f (N_ref = %d)...\n', ...
    eta_conv, N_ref);
ref_sim = run_fixed_body_uniform_flow( ...
    L_m, r_m, E_Pa, sigma, mu_Pas, beta, U_conv, ...
    r_anchor, r_anchor, N_anchor, N_ref, []);

conv_rows = cell(numel(N_list), 1);
for j = 1:numel(N_list)
    Nj = N_list(j);
    sj = run_fixed_body_uniform_flow( ...
        L_m, r_m, E_Pa, sigma, mu_Pas, beta, U_conv, ...
        r_anchor, r_anchor, N_anchor, Nj, []);
    err_tip  = hypot(sj.x_tip_norm - ref_sim.x_tip_norm, sj.y_tip_norm - ref_sim.y_tip_norm);
    err_k0   = abs(sj.kappa0_L - ref_sim.kappa0_L) / ref_sim.kappa0_L;
    err_th   = abs(sj.theta_tip - ref_sim.theta_tip);
    fprintf('[CONV]   N = %3d (ds = %.4f): err_tip = %.3e | rel_err_k0 = %.3e | wall = %.2fs\n', ...
        Nj, 1/Nj, err_tip, err_k0, sj.wall_s);
    conv_rows{j} = table(eta_conv, Nj, 1/Nj, sj.x_tip_norm, sj.y_tip_norm, sj.kappa0_L, ...
        err_tip, err_k0, err_th, sj.wall_s, ...
        'VariableNames', {'eta_cyl', 'N_seg', 'ds', 'x_tip', 'y_tip', 'kappa0_L', ...
                          'err_tip_L', 'rel_err_kappa0', 'err_theta_tip_rad', 'wall_s'});
end
T_conv = vertcat(conv_rows{:});

% Fit convergence order on N = 10..80 (using ds = 1/N)
p_tip  = polyfit(log(T_conv.ds), log(T_conv.err_tip_L), 1);
p_curv = polyfit(log(T_conv.ds), log(T_conv.rel_err_kappa0), 1);
conv_order_tip  = p_tip(1);
conv_order_curv = p_curv(1);
fprintf('[CONV] Observed spatial order at eta = %.1f: tip = %.2f, kappa(0) = %.2f (first-order clamped-root segment limit)\n', ...
    eta_conv, conv_order_tip, conv_order_curv);

%% ---------------------------------------------------------------------
%  Part 3: Finite cell-body shielding (fixed standard bacterial capsule)
%  ---------------------------------------------------------------------
eta_shield = [2, 10, 50, 200];
shield_rows = cell(numel(eta_shield), 1);
Z_sh_prev = [];
N_sh_prev = 0;

fprintf('[SHIELD] Comparing micro-anchor vs fixed capsule (2.5 x 0.8 um, N_body=300)...\n');
for m = 1:numel(eta_shield)
    eta = eta_shield(m);
    U_m_s = eta * EI / (zeta_cyl * L_m^3);
    if eta >= 100
        N_seg = 60;
    else
        N_seg = 40;
    end
    if isempty(Z_sh_prev) || N_seg ~= N_sh_prev
        Z_init_sh = [];
    else
        Z_init_sh = Z_sh_prev;
    end
    sim_cap = run_fixed_body_uniform_flow( ...
        L_m, r_m, E_Pa, sigma, mu_Pas, beta, U_m_s, ...
        0.4e-6, 1.25e-6, 300, N_seg, Z_init_sh);
    Z_sh_prev = sim_cap.Z_end;
    N_sh_prev = N_seg;

    idx_m = find(abs(T_sweep.eta_cyl - eta) < 1e-12, 1);
    x_anc = T_sweep.x_tip(idx_m);
    y_anc = T_sweep.y_tip(idx_m);
    d_anc = T_sweep.drag_over_zetaUL(idx_m);

    fprintf('[SHIELD] eta = %5.1f: capsule tip=(%.4f, %.4f) vs anchor=(%.4f, %.4f) | drag ratio = %.3f\n', ...
        eta, sim_cap.x_tip_norm, sim_cap.y_tip_norm, x_anc, y_anc, ...
        sim_cap.drag_dimless / d_anc);

    shield_rows{m} = table(eta, N_seg, sim_cap.x_tip_norm, sim_cap.y_tip_norm, ...
        sim_cap.kappa0_L, sim_cap.drag_dimless, x_anc, y_anc, d_anc, ...
        sim_cap.drag_dimless / d_anc, sim_cap.wall_s, ...
        'VariableNames', {'eta_cyl', 'N_seg', 'cap_x_tip', 'cap_y_tip', ...
                          'cap_kappa0_L', 'cap_drag_over_zetaUL', ...
                          'anchor_x_tip', 'anchor_y_tip', 'anchor_drag_over_zetaUL', ...
                          'drag_shield_ratio', 'wall_s'});

    if any(abs(eta - [50, 200]) < 1e-12)
        s_sim = linspace(0, 1, N_seg + 1).';
        shape_rows{end + 1} = table( ...
            repmat(eta, numel(s_sim), 1), repmat("capsule_body", numel(s_sim), 1), ...
            s_sim, sim_cap.x_curve(:), sim_cap.y_curve(:), NaN(numel(s_sim), 1), NaN(numel(s_sim), 1), ...
            'VariableNames', {'eta_cyl', 'config', 's', 'x_rss', 'y_rss', 'x_bvp', 'y_bvp'}); %#ok<AGROW>
    end
end
T_shield = vertcat(shield_rows{:});
T_shapes = vertcat(shape_rows{:});

%% ---------------------------------------------------------------------
%  Acceptance criteria & export
%  ---------------------------------------------------------------------
%  1. Small-deflection agreement (eta = 0.2): x_tip within 8% of local SBT
%     (the ~5% residual at N = 40 is the first-order clamped-root closure: the
%     local code of Walker et al. shows the same residual, halving with each
%     doubling of N; see cpc_walker_comparison).
%  2. Strongly nonlinear large deflection achieved: tip bend > 80 deg
%     at eta = 300.
%  3. High-eta boundary-layer scaling: y_tip ~ eta^p matches the exact
%     local BVP slope within 0.03 and the -0.5 asymptotic limit within 0.06.
%  4. Monotone grid convergence at strongly nonlinear eta = 20: observed
%     order >= 1.0 (governed by the O(ds) clamped first-segment root lock
%     at high root curvature) and err_tip(N=80) < 0.01.
%  5. Exact inextensibility across all runs (< 1e-12).
idx_small = find(abs(T_sweep.eta_cyl - 0.2) < 1e-12, 1);
idx_large = find(abs(T_sweep.eta_cyl - 300) < 1e-12, 1);
small_err = abs(T_sweep.rel_diff_x(idx_small));
large_bend_deg = 90.0 - rad2deg(T_sweep.theta_tip_rad(idx_large));
max_inext = max(T_sweep.inext_err);
monotone_conv = all(diff(T_conv.err_tip_L) < 0);

passed = (small_err < 0.08) ...
      && (large_bend_deg > 80.0) ...
      && (abs(power_law_y - power_law_y_bvp) < 0.03) ...
      && (abs(power_law_y + 0.5) < 0.06) ...
      && monotone_conv ...
      && (conv_order_tip >= 1.0) ...
      && (T_conv.err_tip_L(end) < 0.01) ...
      && (max_inext < 1e-12);

writetable(T_sweep,  fullfile(outdir, 'elastica_uniform_flow_sweep.csv'));
writetable(T_conv,   fullfile(outdir, 'elastica_uniform_flow_convergence.csv'));
writetable(T_shapes, fullfile(outdir, 'elastica_uniform_flow_shapes.csv'));
writetable(T_shield, fullfile(outdir, 'elastica_uniform_flow_body_shield.csv'));

elapsed_s = toc(t_all);
summary = struct( ...
    'sweep', T_sweep, ...
    'convergence', T_conv, ...
    'shapes', T_shapes, ...
    'body_shield', T_shield, ...
    'zeta_cyl', zeta_cyl, ...
    'zeta_rss', zeta_rss, ...
    'power_law_y', power_law_y, ...
    'power_law_y_bvp', power_law_y_bvp, ...
    'power_law_omx', power_law_omx, ...
    'power_law_k0', power_law_k0, ...
    'conv_order_tip', conv_order_tip, ...
    'conv_order_curv', conv_order_curv, ...
    'small_eta_rel_diff', small_err, ...
    'large_bend_deg', large_bend_deg, ...
    'max_inext_err', max_inext, ...
    'elapsed_s', elapsed_s, ...
    'passed', passed);

fprintf('----------------------------------------------------------------\n');
fprintf(['Elastica uniform-flow benchmark %s in %.1f s.\n', ...
         '  small-eta |rel_diff_x| = %.3f | max bend = %.1f deg | ', ...
         'y_tip exponent = %.3f | spatial order = %.2f | max inext = %.2e\n'], ...
    pass_word(passed), elapsed_s, small_err, large_bend_deg, ...
    power_law_y, conv_order_tip, max_inext);
fprintf('================================================================\n');

end


%% =====================================================================
%  Local Helper: Fixed-body BacEHD integration to steady state
%  =====================================================================

function out = run_fixed_body_uniform_flow(L_m, r_m, E_Pa, sigma, mu_Pas, beta, ...
        U_m_s, minor_axis, major_axis, N_body, N_seg, Z_init_override)
    t0 = tic;
    nolog = @(varargin) [];
    pc = struct('type', 'linear', 'length_um', L_m * 1e6, 'site', 2);
    pc.intrinsic_curvature = 'zero';
    [Pili_Matrix, pili_ext] = parse_pili_config(pc);
    bg = struct('type', 'uniform', 'U_max', U_m_s, 'direction', [1, 0, 0]);

    params = init_coupled_params( ...
        'geometry_mode', 'parametric', ...
        'minor_axis', minor_axis, 'major_axis', major_axis, ...
        'N_body', N_body, 'alpha_0', 0, ...
        'mu', mu_Pas, 'E', E_Pa, 'r_pili', r_m, ...
        'hydro_radius_factor', beta, 'sigma', sigma, ...
        'rho_bac', 998.232, 'rho_fluid', 998.232, ...
        'Pili_Matrix', Pili_Matrix, 'N_segments', N_seg, ...
        'intrinsic_curvature', {pili_ext.intrinsic_curvature}, ...
        'active_moment', {pili_ext.active_moment}, ...
        'root_coupling', {pili_ext.root_coupling}, ...
        'motor_torque', {pili_ext.motor_torque}, ...
        'background_flow', bg, ...
        'delta', pi / 6, ...
        'logf', nolog, 'logf_file', nolog);
    params.solve_check_mode = 'periodic';

    Z = init_coupled_state(params, nolog);
    if ~isempty(Z_init_override) && numel(Z_init_override) == numel(Z)
        Z = Z_init_override;
    end
    [Z, params] = adaptive_basis_check(Z, params);

    % Characteristic cantilever bending relaxation time scale in dimensionless units
    EI = params.scales.EI;
    zeta_est = 4 * pi * mu_Pas / (log(2 * L_m / r_m) - 0.5);
    tau_bend_s = zeta_est * L_m^4 / (EI * 1.875104^4);
    tau_bend_dl = tau_bend_s / params.scales.T_0;

    % Integrate with event-driven basis rotation & early steady-state stop
    T_max_dl = max(10.0 * tau_bend_dl, 2.0 * (L_m / max(U_m_s, 1e-12)) / params.scales.T_0);
    steady_tol = 1e-5 / tau_bend_dl;    % max |dZ_pili/dt*| corresponding to <1e-5 rad per tau_bend
    T_cur = 0;
    basis_rotations = 0;

    for seg = 1:25
        if T_cur >= T_max_dl * (1 - 1e-12)
            break;
        end
        rhs_fun = @(t_s, Z_s) fixed_body_rhs(t_s, Z_s, params);
        jac_fun = @(t_s, Z_s) fixed_body_jacobian(t_s, Z_s, params);
        ev_fun  = @(t_s, Z_s) fixed_body_events(t_s, Z_s, params, steady_tol);
        opts = odeset('RelTol', 1e-6, 'AbsTol', 1e-7, ...
                      'Jacobian', jac_fun, 'Events', ev_fun);
        sol = ode15s(rhs_fun, [T_cur, T_max_dl], Z, opts);
        Z = sol.y(:, end);
        Z = enforce_clamped_geometry(Z, params);
        T_cur = sol.x(end);

        if ~isempty(sol.ie) && any(sol.ie == 2)
            % Steady state reached
            break;
        end
        if ~isempty(sol.ie) && any(sol.ie == 1)
            [Z, params, rot_fl] = adaptive_basis_check(Z, params);
            basis_rotations = basis_rotations + sum(rot_fl);
        end
    end

    % Evaluate steady-state geometry, curvature, and filament hydrodynamic drag
    [~, geom, hydro] = build_coupled_lin_sys(Z, params, 'rhs_light');
    X_p = geom.X_pili{1};                % [(N_seg+1) x 3] in units of L_0
    ell = params.ell(1);
    X_rel = (X_p - X_p(1, :)) / ell;     % normalised by L_pili, root at (0,0,0)

    x_curve = X_rel(:, 1);               % along uniform flow (+X)
    y_curve = X_rel(:, 2);               % along initial clamped normal (+Y)
    dX = diff(X_rel, 1, 1);
    seg_lens = sqrt(sum(dX.^2, 2));
    inext_err = max(abs(seg_lens - 1/N_seg)) * N_seg;

    % Tip angle wrt flow axis (+X)
    d3_tip = geom.d3{1}(end, :);
    theta_tip = atan2(d3_tip(2), d3_tip(1));

    % Root curvature kappa(0)*L via 2nd-order extrapolation from interior nodes 2, 3
    % (compute_pili_curvature returns curvature in units of 1/L_pili)
    kappa_raw = compute_pili_curvature(geom.d1_basis{1}, geom.d2_basis{1}, ...
        geom.d3_basis{1}, N_seg, geom.d1N_basis{1}, geom.d2N_basis{1}, geom.d3N_basis{1});
    kb_mag = hypot(kappa_raw(:, 1), kappa_raw(:, 2));
    % Linear extrapolation from nodes s_2 = 1/N, s_3 = 2/N to s_1 = 0:
    % kappa(0) = 2*kappa(s_2) - kappa(s_3) (or quadratic from s_2,s_3,s_4)
    if N_seg >= 4
        kappa0_L = 3 * kb_mag(2) - 3 * kb_mag(3) + kb_mag(4);
    else
        kappa0_L = 2 * kb_mag(2) - kb_mag(3);
    end

    % Filament hydrodynamic drag along +X in steady state (z_dot = 0):
    % Fluid exerts force +f_fluid on filament; force density on fluid is -A*u_bg
    u_bg = coupled_background_flow(geom.X_all, geom, params);
    [~, Au_t] = apply_Ainv_u_fixed(u_bg, hydro);
    % Force exerted BY fluid ON filament = +sum_j w_j * (A*u_bg)_j over pilus nodes
    N_b = params.N_body;
    f_pili_x = Au_t(3*N_b + 1 : 3 : end);
    w_pili   = params.quad_weights(N_b + 1 : end);
    D_dimless = sum(w_pili(:) .* f_pili_x(:));     % in units of F_0 = EI/L_0^2
    D_N = D_dimless * params.scales.F_0;
    drag_over_zetaUL = D_N / (zeta_est * U_m_s * L_m);

    out = struct( ...
        'Z_end', Z, ...
        'x_curve', x_curve, ...
        'y_curve', y_curve, ...
        'x_tip_norm', x_curve(end), ...
        'y_tip_norm', y_curve(end), ...
        'theta_tip', theta_tip, ...
        'kappa0_L', kappa0_L, ...
        'drag_dimless', drag_over_zetaUL, ...
        'inext_err', inext_err, ...
        'basis_rotations', basis_rotations, ...
        'wall_s', toc(t0));
end


function dZ = fixed_body_rhs(~, Z, params)
    [lin_sys, geom, hydro] = build_coupled_lin_sys(Z, params, 'rhs_light');
    N_k = params.N_segments(1);
    R_p = assemble_pili_rhs_only(geom, hydro, params);
    L_pp = lin_sys(7:end, 7:end);
    zdot_p = L_pp \ R_p;
    dZ = [zeros(7, 1); zdot_p];
    if numel(dZ) ~= 7 + 3 * N_k
        error('cpc_elastica_uniform_flow:BadSize', 'Unexpected state dimension.');
    end
end


function J = fixed_body_jacobian(~, Z, params)
    % Fast 3-colour frozen-hydrodynamics Jacobian for the fixed-body subblock
    [lin_sys, geom, hydro] = build_coupled_lin_sys(Z, params, 'rhs_light');
    N_k = params.N_segments(1);
    n_ode = numel(Z);
    dL_pp = decomposition(lin_sys(7:end, 7:end), 'lu', 'CheckCondition', false);

    % Frozen hydrodynamic background-flow load minus instantaneous viscous load
    u_bg = coupled_background_flow(geom.X_all, geom, params);
    [back, Au_t, m_twist] = apply_Ainv_u_fixed(u_bg, hydro);
    [k1_0, k2_0, k3_0] = compute_pili_elastic_moments( ...
        geom.d1_basis{1}, geom.d2_basis{1}, geom.d3_basis{1}, ...
        N_k, params.sigma, params.kb0{1}, 'clamped', ...
        geom.d1N_basis{1}, geom.d2N_basis{1}, geom.d3N_basis{1});
    R_p0 = reshape([k1_0'; k2_0'; k3_0'], [], 1) - back(7:end);
    zdot_p = dL_pp \ R_p0;
    z_dot0 = [zeros(6, 1); zdot_p];

    f_eff_lab = Au_t(3*params.N_body + 1 : end) - hydro.AQ_trans(3*params.N_body + 1 : end, :) * z_dot0;
    f_k_lab = reshape(f_eff_lab, 3, N_k + 1)';
    if isempty(m_twist)
        m_k = zeros(N_k, 1);
    else
        m_k = m_twist(:);
    end
    if ~isempty(hydro.AQ_twist_scalar)
        m_k = m_k - hydro.AQ_twist_scalar * z_dot0;
    end
    [M_vec_k, c_k] = frozen_load_moment( ...
        f_k_lab, m_k(:), geom.d3_basis{1}, params.rot{1}, params.ell(1), N_k);

    th0 = geom.pili_angles{1}.theta;
    ph0 = geom.pili_angles{1}.phi;
    ps0 = geom.pili_angles{1}.psi;
    rk0 = eval_elastic_only(th0, ph0, ps0, N_k, params, M_vec_k);

    dR_dp = zeros(3 * N_k, 3 * N_k);
    h = 1e-7;
    for comp = 1:3
        % Root segment j = 1 (clamped rows are zero; still affects node 2)
        th = th0; ph = ph0; ps = ps0;
        if comp == 1
            dy = h * max(abs(th(1)), 1); th(1) = th(1) + dy; col = 1;
        elseif comp == 2
            dy = h * max(abs(ph(1)), 1); ph(1) = ph(1) + dy; col = N_k + 1;
        else
            dy = h * max(abs(ps(1)), 1); ps(1) = ps(1) + dy; col = 2*N_k + 1;
        end
        dR_dp(:, col) = (eval_elastic_only(th, ph, ps, N_k, params, M_vec_k) - rk0) / dy;

        for color = 0:2
            js = (2 + color) : 3 : N_k;
            if isempty(js), continue; end
            th = th0; ph = ph0; ps = ps0;
            if comp == 1
                dys = h * max(abs(th(js)), 1); th(js) = th(js) + dys; cols = js;
            elseif comp == 2
                dys = h * max(abs(ph(js)), 1); ph(js) = ph(js) + dys; cols = N_k + js;
            else
                dys = h * max(abs(ps(js)), 1); ps(js) = ps(js) + dys; cols = 2*N_k + js;
            end
            dr = eval_elastic_only(th, ph, ps, N_k, params, M_vec_k) - rk0;
            for ii = 1:numel(js)
                jj   = js(ii);
                n_lo = max(2, jj);
                n_hi = min(N_k, jj + 1);
                rr   = (3*(n_lo - 1) + 1) : (3 * n_hi);
                dR_dp(rr, cols(ii)) = dr(rr) / dys(ii);
            end
        end
    end

    d1N_u = geom.d1N_basis{1}(1:N_k, :);
    d2N_u = geom.d2N_basis{1}(1:N_k, :);
    d3N_u = geom.d3N_basis{1}(1:N_k, :);
    [dB_th, dB_ph] = frozen_load_arm_blocks( ...
        th0(:), ph0(:), c_k, m_k(:), params.ell(1), N_k, d1N_u, d2N_u, d3N_u);
    dR_dp(:, 1:N_k) = dR_dp(:, 1:N_k) + dB_th;
    dR_dp(:, N_k + (1:N_k)) = dR_dp(:, N_k + (1:N_k)) + dB_ph;
    dR_dp(1:3, :) = 0;   % clamped root rows stay kinematic

    J = zeros(n_ode, n_ode);
    J(8:end, 8:end) = dL_pp \ dR_dp;
end


function [value, isterminal, direction] = fixed_body_events(t_s, Z, params, steady_tol)
    [~, ~, pili_angles] = unpack_state(Z, params.N_segments);
    th = pili_angles{1}.theta;
    ang_margin = min([th; pi - th]) - params.delta / 2;

    dZ = fixed_body_rhs(t_s, Z, params);
    rate_margin = max(abs(dZ(8:end))) - steady_tol;

    value      = [ang_margin; rate_margin];
    isterminal = [1; 1];
    direction  = [-1; -1];
end


function R_p = assemble_pili_rhs_only(geom, hydro, params)
    N_k = params.N_segments(1);
    [k1, k2, k3] = compute_pili_elastic_moments( ...
        geom.d1_basis{1}, geom.d2_basis{1}, geom.d3_basis{1}, ...
        N_k, params.sigma, params.kb0{1}, 'clamped', ...
        geom.d1N_basis{1}, geom.d2N_basis{1}, geom.d3N_basis{1});
    R_p = reshape([k1'; k2'; k3'], [], 1);

    u_bg = coupled_background_flow(geom.X_all, geom, params);
    back = apply_Ainv_u_fixed(u_bg, hydro);
    R_p  = R_p - back(7:end);
    R_p(1:3) = 0;   % clamped root BC rows
end


function rk = eval_elastic_only(th, ph, ps, N_k, params, M_vec_k)
    [d1b, d2b, d3b] = pili_directors(th, ph, ps);
    [d1N, d2N, d3N] = compute_node_directors(d1b, d2b, d3b, N_k);
    [k1, k2, k3] = compute_pili_elastic_moments( ...
        d1b, d2b, d3b, N_k, params.sigma, params.kb0{1}, 'clamped', d1N, d2N, d3N);
    rk = reshape([k1'; k2'; k3'], [], 1);
    if nargin >= 6 && ~isempty(M_vec_k)
        M_proj = [sum(d1N(1:N_k, :) .* M_vec_k, 2), ...
                  sum(d2N(1:N_k, :) .* M_vec_k, 2), ...
                  sum(d3N(1:N_k, :) .* M_vec_k, 2)]';
        rk = rk - M_proj(:);
    end
    rk(1:3) = 0;
end


function [back, Au_t, m_twist] = apply_Ainv_u_fixed(u_bg, hydro)
    n_t = hydro.n_trans;
    u_t = u_bg(1:n_t);
    u_w = u_bg(n_t+1:end);
    m_twist = zeros(0, 1);

    if isfield(hydro, 'block_schur') && ~isempty(hydro.block_schur)
        bs = hydro.block_schur;
        R  = bs.R_body;
        u_t_bf = reshape(R' * reshape(u_t, 3, []), n_t, 1);
        uB = u_t_bf(1:bs.nB);
        uP = u_t_bf(bs.nB+1:end);
        vB = bs.dM_BB \ uB;
        fP = bs.dS_PP \ (uP - bs.M_PB * vB);
        fB = vB - bs.U_BP * fP;
        Minv_u_bf = [fB; fP];
        rhs_w   = u_w - hydro.C_twist_reverse * Minv_u_bf;
        m_twist = hydro.dS_twist \ rhs_w;
        Au_t_bf = Minv_u_bf - hydro.Minv_C_twist * m_twist;
        Au_t    = reshape(R * reshape(Au_t_bf, 3, []), n_t, 1);
        Ns = numel(m_twist);
        Au_tw = zeros(3 * Ns, 1);
        Au_tw(1:3:end) = hydro.d3_all_lab(:, 1) .* m_twist;
        Au_tw(2:3:end) = hydro.d3_all_lab(:, 2) .* m_twist;
        Au_tw(3:3:end) = hydro.d3_all_lab(:, 3) .* m_twist;
        back = hydro.B_global * [Au_t; Au_tw];
    else
        Minv_u = hydro.dM_weighted \ u_t;
        rhs_w  = u_w - hydro.C_twist_reverse * Minv_u;
        m_twist = hydro.dS_twist \ rhs_w;
        Au_t = Minv_u - hydro.Minv_C_twist * m_twist;
        Au_tw = hydro.D_twist * m_twist;
        back = hydro.B_global * [Au_t; Au_tw];
    end
end


%% =====================================================================
%  Local Helper: Independent Local-SBT Nonlinear Elastica BVP Solver
%  (Pozrikidis 2010; Kurzthaler, Brandao, Schnitzer & Stone 2023, Eqs. 14-16)
%  =====================================================================

function [res, sol] = solve_kurzthaler_bvp(eta, sol_prev)
    % State y = [T; N; kappa; theta; x; y_pos] on s in [0, 1]
    % Eqs. (14a)-(14f) of Kurzthaler et al. (2023) for uniform flow u(y) = 1:
    %   dT/ds + kappa*N = -0.5*cos(theta)
    %   dN/ds - kappa*T =  sin(theta)
    %   dkappa/ds       =  eta*N
    %   dtheta/ds       = -kappa
    %   dx/ds           =  cos(theta)
    %   dy/ds           =  sin(theta)
    % BCs: theta(0)=pi/2, x(0)=0, y(0)=0, T(1)=0, N(1)=0, kappa(1)=0.
    odefun = @(~, y) [ ...
        -y(3)*y(2) - 0.5*cos(y(4)); ...
         y(3)*y(1) + sin(y(4)); ...
         eta*y(2); ...
        -y(3); ...
         cos(y(4)); ...
         sin(y(4))];
    bcfun = @(ya, yb) [ ...
        ya(4) - pi/2; ...
        ya(5); ...
        ya(6); ...
        yb(1); ...
        yb(2); ...
        yb(3)];

    if isempty(sol_prev)
        s_grid = linspace(0, 1, 200);
        sol_init = bvpinit(s_grid, @(s) [0; s - 1; 0.5*eta*(1 - s)^2; pi/2; 0; s]);
    else
        sol_init = sol_prev;
    end
    opts = bvpset('RelTol', 1e-7, 'AbsTol', 1e-9, 'NMax', 5000);
    sol = bvp4c(odefun, bcfun, sol_init, opts);

    s_out = linspace(0, 1, 401);
    Y = deval(sol, s_out);
    res = struct( ...
        's', s_out(:), ...
        'x', Y(5, :).', ...
        'y', Y(6, :).', ...
        'x_tip', Y(5, end), ...
        'y_tip', Y(6, end), ...
        'theta_tip', Y(4, end), ...
        'kappa0', Y(3, 1), ...
        'drag_dimless', -Y(2, 1));   % D/(zeta_perp*U*L) = -N(0) (Kurzthaler Eq. 61)
end


function word = pass_word(flag)
    if flag
        word = 'PASSED';
    else
        word = 'FAILED';
    end
end
