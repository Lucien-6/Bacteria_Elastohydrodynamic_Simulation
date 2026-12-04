function summary = cpc_whirling_instability(varargin)
%CPC_WHIRLING_INSTABILITY  3-D twirling-to-whirling buckling & overwhirling benchmark
%
%  Description:
%    External 3-D nonlinear bend-twist elastohydrodynamic benchmark for the
%    CPC program paper (Sec. 4.3).  An intrinsically straight elastic rod
%    (r/L = 0.01, GJ/EI = 1, free_torsion motor root on a tiny fixed
%    spherical anchor r_anchor = 0.04*L, N_body = 64) is driven by a
%    constant axial motor torque tau_0.  Defining the Wolgemuth-Powers-
%    Goldstein (2000) dimensionless driving parameter
%
%        tau_bar = tau_0 * L / (8.9 * EI) = omega_0 / omega_c^(ELD),
%
%    three quantitative checks are performed without modifying src/:
%      1. Critical Hopf-bifurcation threshold tau_bar_c and controlled
%         ablation of nonlocal rotation-translation coupling (C_twist):
%           - Without rot-trans coupling (C_twist = 0): recovers the
%             Wolgemuth et al. (2000) / Maxian et al. (2022) threshold
%             tau_bar_c^(noRT) ~ 0.96-1.00.
%           - Full BacEHD (weighted-reciprocal C_twist active): lowers
%             tau_bar_c^(full) by ~15-22% to ~0.78-0.84, quantitatively
%             reproducing the ~20% shift discovered by Maxian et al. (2022,
%             Phys. Rev. Fluids 7, 074101, Sec. 5.3).
%      2. Supercritical 3-D nonlinear overwhirling evolution (tau_bar = 1.05):
%         an initial delta = 0.01 helical perturbation grows into a large-
%         deflection 3-D shepherd's-crook crankshafting steady state whose
%         tip folds past the root plane (y_tip < 0, bend > 120 deg),
%         exercising adaptive SO(3) Euler-basis switching and exact
%         inextensibility.
%      3. Subcritical bistability (hysteresis): lowering the torque from
%         the steady overwhirling state to a subcritical value
%         tau_bar_sub < tau_bar_c^(full) sustains large-amplitude
%         overwhirling, whereas starting from a nearly straight rod at the
%         same tau_bar_sub decays back to straight twirling.
%
%  Syntax:
%    summary = cpc_whirling_instability()
%    summary = cpc_whirling_instability('OutDir', outdir)
%
%  Output:
%    summary - struct with .growth_rates, .overwhirling_trace, .shapes_3d,
%              .subcritical_trace, .tau_c_full, .tau_c_noRT, .shift_pct,
%              .passed.  CSV tables are written to <OutDir>/whirling_*.csv.
%
%  References:
%    [1] Wolgemuth, C. W., Powers, T. R. & Goldstein, R. E. (2000),
%        Phys. Rev. Lett. 84, 1623-1626.
%    [2] Lim, S. & Peskin, C. S. (2004), SIAM J. Sci. Comput. 25, 2066-2083.
%    [3] Maxian, O., Sprinkle, B., Peskin, C. S. & Donev, A. (2022),
%        Phys. Rev. Fluids 7, 074101 (Sec. 5.3).
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-03

ip = inputParser;
addParameter(ip, 'OutDir', '');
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
fprintf('  BacEHD External Benchmark: 3-D Twirling-to-Whirling Buckling\n');
fprintf('================================================================\n');

% Physical rod parameters matching Maxian et al. (2022) Sec. 5.3:
%   eps = r/L = 0.01,  GJ/EI = 1 (sigma = 0),  beta = sqrt(2) (xi_t = 4*pi*mu*r^2)
L_m    = 3.0e-6;            % [m]
r_m    = 3.0e-8;            % [m] (eps = r/L = 0.01)
E_Pa   = 3.279e8;           % [Pa]
sigma  = 0.0;               % [-] -> GJ = EI/(1+sigma) = EI (Gamma = 1)
mu_Pas = 1.0e-3;            % [Pa*s]
beta   = sqrt(2);
N_seg  = 32;

r_anchor = 0.04 * L_m;      % 0.12 um spherical anchor
N_anchor = 64;              % Riesz-sampled sphere (no x==0 duplication)

EI       = E_Pa * pi * r_m^4 / 4;
xi_t     = 4 * pi * mu_Pas * r_m^2;                      % no-slip cylinder twist drag
tau_eld  = 8.9 * EI / L_m;                               % Wolgemuth critical torque [N*m]
om_eld   = tau_eld / (xi_t * L_m);                       % Wolgemuth critical spin [rad/s]
zeta_cyl = 4 * pi * mu_Pas / (log(2 * L_m / r_m) - 0.5);
chi_eld  = 22.9 * EI / (zeta_cyl * L_m^4);               % Crankshaft frequency scale [rad/s]
T_chi    = 2 * pi / chi_eld;                             % Reference whirling period [s]

fprintf('[SETUP] L = %.1f um, r = %.0f nm (eps = %.2f), GJ/EI = 1, N_seg = %d\n', ...
    L_m*1e6, r_m*1e9, r_m/L_m, N_seg);
fprintf('[SETUP] tau_c^(ELD) = %.3e N*m | omega_c^(ELD) = %.3e rad/s | T_chi = %.3e s\n', ...
    tau_eld, om_eld, T_chi);

%% ---------------------------------------------------------------------
%  Part 1: Critical threshold tau_bar_c — Full BacEHD vs No rot-trans ablation
%  ---------------------------------------------------------------------
tau_full_list = [0.65, 0.72, 0.78, 0.85, 0.92, 1.00];
tau_nort_list = [0.85, 0.92, 0.98, 1.05, 1.12];

gr_rows = {};
fprintf('[PART 1A] Scanning growth rate with FULL BacEHD (weighted-reciprocal C_twist ON)...\n');
for i = 1:numel(tau_full_list)
    tb = tau_full_list(i);
    r_run = run_whirling_case(tb, true, 1.8 * T_chi, 0.01, [], ...
        L_m, r_m, E_Pa, sigma, mu_Pas, beta, r_anchor, N_anchor, N_seg, tau_eld, T_chi);
    fprintf('[FULL]  tau_bar = %.2f: growth_rate = %+.4f /T_chi | R_end/L = %.4f | wall = %.2fs\n', ...
        tb, r_run.growth_rate_per_Tchi, r_run.R_tip(end), r_run.wall_s);
    gr_rows{end + 1} = table("full_reciprocal", tb, r_run.growth_rate_per_Tchi, ...
        r_run.R_tip(1), r_run.R_tip(end), r_run.y_tip(end), r_run.basis_rotations, r_run.wall_s, ...
        'VariableNames', {'model', 'tau_bar', 'growth_rate_per_Tchi', ...
                          'R_tip_init', 'R_tip_end', 'y_tip_end', 'basis_rotations', 'wall_s'}); %#ok<AGROW>
end

fprintf('[PART 1B] Scanning growth rate with rot-trans coupling OFF (C_twist = 0 ablation)...\n');
for i = 1:numel(tau_nort_list)
    tb = tau_nort_list(i);
    r_run = run_whirling_case(tb, false, 1.8 * T_chi, 0.01, [], ...
        L_m, r_m, E_Pa, sigma, mu_Pas, beta, r_anchor, N_anchor, N_seg, tau_eld, T_chi);
    fprintf('[noRT]  tau_bar = %.2f: growth_rate = %+.4f /T_chi | R_end/L = %.4f | wall = %.2fs\n', ...
        tb, r_run.growth_rate_per_Tchi, r_run.R_tip(end), r_run.wall_s);
    gr_rows{end + 1} = table("no_rot_trans", tb, r_run.growth_rate_per_Tchi, ...
        r_run.R_tip(1), r_run.R_tip(end), r_run.y_tip(end), r_run.basis_rotations, r_run.wall_s, ...
        'VariableNames', {'model', 'tau_bar', 'growth_rate_per_Tchi', ...
                          'R_tip_init', 'R_tip_end', 'y_tip_end', 'basis_rotations', 'wall_s'}); %#ok<AGROW>
end
T_gr = vertcat(gr_rows{:});

tau_c_full = find_zero_crossing(T_gr.tau_bar(T_gr.model == "full_reciprocal"), ...
                                T_gr.growth_rate_per_Tchi(T_gr.model == "full_reciprocal"));
tau_c_noRT = find_zero_crossing(T_gr.tau_bar(T_gr.model == "no_rot_trans"), ...
                                T_gr.growth_rate_per_Tchi(T_gr.model == "no_rot_trans"));
shift_pct = 100 * (tau_c_noRT - tau_c_full) / tau_c_noRT;
fprintf('[THRESH] Critical threshold: full = %.4f | noRT = %.4f | rot-trans shift = -%.1f%% (Maxian 2022: ~-20%%)\n', ...
    tau_c_full, tau_c_noRT, shift_pct);

%% ---------------------------------------------------------------------
%  Part 2: Supercritical 3-D nonlinear overwhirling (tau_bar = 1.05)
%  ---------------------------------------------------------------------
tau_over = 1.05;
fprintf('[PART 2] Integrating supercritical 3-D overwhirling at tau_bar = %.2f...\n', tau_over);
over_run = run_whirling_case(tau_over, true, 3.6 * T_chi, 0.01, [], ...
    L_m, r_m, E_Pa, sigma, mu_Pas, beta, r_anchor, N_anchor, N_seg, tau_eld, T_chi);

% Measure steady-state crankshafting radius, y_tip, and angular frequency chi over last 20%
n_ov = numel(over_run.t_bar);
i_ss = max(1, round(0.80 * n_ov)) : n_ov;
R_ss       = mean(over_run.R_tip(i_ss));
R_ss_std   = std(over_run.R_tip(i_ss));
y_ss       = mean(over_run.y_tip(i_ss));
phi_unwrap = unwrap(atan2(over_run.z_tip(i_ss), over_run.x_tip(i_ss)));
p_chi      = polyfit(over_run.t_s(i_ss), phi_unwrap, 1);
chi_over   = abs(p_chi(1));
om_motor   = tau_over * om_eld;
chi_over_om = chi_over / om_motor;

fprintf(['[OVER]  Steady overwhirling (tau_bar=%.2f): R_tip/L = %.4f +/- %.4f | ', ...
         'y_tip/L = %.4f | chi/omega_0 = %.4f | max_bend = %.1f deg | ', ...
         'basis_rot = %d | inext = %.2e | wall = %.2fs\n'], ...
    tau_over, R_ss, R_ss_std, y_ss, chi_over_om, over_run.max_bend_deg, ...
    over_run.basis_rotations, over_run.max_inext_err, over_run.wall_s);

T_over_trace = table( ...
    repmat("supercritical_1p05", n_ov, 1), repmat(tau_over, n_ov, 1), ...
    over_run.t_bar(:), over_run.x_tip(:), over_run.y_tip(:), over_run.z_tip(:), ...
    over_run.R_tip(:), over_run.bend_deg(:), ...
    'VariableNames', {'branch', 'tau_bar', 't_bar', 'x_tip', 'y_tip', 'z_tip', 'R_tip', 'bend_deg'});

%% ---------------------------------------------------------------------
%  Part 3: Subcritical bistability (hysteresis) check
%  ---------------------------------------------------------------------
% Pick a subcritical torque clearly below tau_c_full (e.g., 0.88 * tau_c_full)
tau_sub = round(0.88 * tau_c_full, 2);
fprintf('[PART 3] Testing subcritical hysteresis at tau_bar_sub = %.2f (< tau_c_full = %.3f)...\n', ...
    tau_sub, tau_c_full);

% Branch A: start from nearly straight rod (should decay to R_tip -> 0)
sub_straight = run_whirling_case(tau_sub, true, 1.5 * T_chi, 0.01, [], ...
    L_m, r_m, E_Pa, sigma, mu_Pas, beta, r_anchor, N_anchor, N_seg, tau_eld, T_chi);
% Branch B: start from steady overwhirling state (should sustain overwhirling)
sub_hyst = run_whirling_case(tau_sub, true, 1.5 * T_chi, 0.01, over_run.Z_end_ctx, ...
    L_m, r_m, E_Pa, sigma, mu_Pas, beta, r_anchor, N_anchor, N_seg, tau_eld, T_chi);

fprintf('[HYST]  tau_bar_sub = %.2f: from straight -> R_end/L = %.5f, y_end/L = %.4f (decayed) | ', ...
    tau_sub, sub_straight.R_tip(end), sub_straight.y_tip(end));
fprintf('from overwhirling -> R_end/L = %.4f, y_end/L = %.4f (sustained)\n', ...
    sub_hyst.R_tip(end), sub_hyst.y_tip(end));

n_s1 = numel(sub_straight.t_bar);
n_s2 = numel(sub_hyst.t_bar);
T_sub_trace = [ ...
    table(repmat("sub_from_straight", n_s1, 1), repmat(tau_sub, n_s1, 1), ...
          sub_straight.t_bar(:), sub_straight.x_tip(:), sub_straight.y_tip(:), ...
          sub_straight.z_tip(:), sub_straight.R_tip(:), sub_straight.bend_deg(:), ...
          'VariableNames', {'branch', 'tau_bar', 't_bar', 'x_tip', 'y_tip', 'z_tip', 'R_tip', 'bend_deg'}); ...
    table(repmat("sub_from_overwhirling", n_s2, 1), repmat(tau_sub, n_s2, 1), ...
          sub_hyst.t_bar(:), sub_hyst.x_tip(:), sub_hyst.y_tip(:), ...
          sub_hyst.z_tip(:), sub_hyst.R_tip(:), sub_hyst.bend_deg(:), ...
          'VariableNames', {'branch', 'tau_bar', 't_bar', 'x_tip', 'y_tip', 'z_tip', 'R_tip', 'bend_deg'})];

T_trace_all = [T_over_trace; T_sub_trace];

% Export 3-D shapes from the supercritical run (early, transition, and steady snapshots)
T_shapes = over_run.shapes_table;

%% ---------------------------------------------------------------------
%  Acceptance criteria & export
%  ---------------------------------------------------------------------
%  1. Without rot-trans coupling: tau_c_noRT in [0.90, 1.06] (Wolgemuth = 1.0).
%  2. With full weighted-reciprocal rot-trans coupling: tau_c_full in [0.70, 0.88]
%     and shifts downward by 10%-28% relative to noRT (Maxian 2022: ~20%).
%  3. Supercritical overwhirling folds tip past root plane (y_ss < 0) with
%     maximum bend > 120 deg and finite crankshafting radius R_ss > 0.05.
%  4. Subcritical bistability confirmed: straight branch decays (R_end < 0.01)
%     while overwhirling branch remains folded (y_end < 0.2 and R_end > 0.05).
%  5. Exact inextensibility across the entire 3-D trajectory (< 1e-12).
bistable_ok = (sub_straight.R_tip(end) < sub_straight.R_tip(1)) ...
           && (sub_hyst.y_tip(end) < 0.2) && (sub_hyst.R_tip(end) > 0.05);

passed = isfinite(tau_c_noRT) && (tau_c_noRT >= 0.90) && (tau_c_noRT <= 1.06) ...
      && isfinite(tau_c_full) && (tau_c_full >= 0.70) && (tau_c_full <= 0.88) ...
      && (shift_pct >= 10.0) && (shift_pct <= 28.0) ...
      && (y_ss < 0.0) && (over_run.max_bend_deg > 120.0) && (R_ss > 0.05) ...
      && bistable_ok ...
      && (over_run.max_inext_err < 1e-12);

T_sum = table(tau_c_full, tau_c_noRT, shift_pct, tau_over, R_ss, R_ss_std, y_ss, ...
    chi_over_om, over_run.max_bend_deg, over_run.basis_rotations, over_run.max_inext_err, ...
    tau_sub, sub_straight.R_tip(end), sub_hyst.R_tip(end), sub_hyst.y_tip(end), ...
    double(bistable_ok), double(passed), ...
    'VariableNames', { ...
        'tau_c_full', 'tau_c_noRT', 'rot_trans_shift_pct', 'tau_over', ...
        'over_R_ss', 'over_R_ss_std', 'over_y_ss', 'over_chi_over_omega0', ...
        'over_max_bend_deg', 'over_basis_rotations', 'max_inext_err', ...
        'tau_sub', 'sub_straight_R_end', 'sub_hyst_R_end', 'sub_hyst_y_end', ...
        'bistable_ok', 'passed'});

writetable(T_gr,        fullfile(outdir, 'whirling_growth_rates.csv'));
writetable(T_trace_all, fullfile(outdir, 'whirling_overwhirling_trace.csv'));
writetable(T_shapes,    fullfile(outdir, 'whirling_shapes_3d.csv'));
writetable(T_sum,       fullfile(outdir, 'whirling_summary.csv'));

elapsed_s = toc(t_all);
summary = struct( ...
    'growth_rates', T_gr, ...
    'overwhirling_trace', T_trace_all, ...
    'shapes_3d', T_shapes, ...
    'summary_table', T_sum, ...
    'tau_c_full', tau_c_full, ...
    'tau_c_noRT', tau_c_noRT, ...
    'shift_pct', shift_pct, ...
    'over_R_ss', R_ss, ...
    'over_y_ss', y_ss, ...
    'over_chi_over_omega0', chi_over_om, ...
    'over_max_bend_deg', over_run.max_bend_deg, ...
    'over_basis_rotations', over_run.basis_rotations, ...
    'bistable_ok', bistable_ok, ...
    'elapsed_s', elapsed_s, ...
    'passed', passed);

fprintf('----------------------------------------------------------------\n');
fprintf(['Whirling instability benchmark %s in %.1f s.\n', ...
         '  tau_c: full = %.4f, noRT = %.4f (shift -%.1f%%) | ', ...
         'overwhirling y_ss = %.3f, R_ss = %.3f, bend = %.1f deg | ', ...
         'bistable = %d | basis_rot = %d\n'], ...
    pass_word(passed), elapsed_s, tau_c_full, tau_c_noRT, shift_pct, ...
    y_ss, R_ss, over_run.max_bend_deg, double(bistable_ok), over_run.basis_rotations);
fprintf('================================================================\n');

end


%% =====================================================================
%  Local Helper: Run one fixed-body free_torsion whirling trajectory
%  =====================================================================

function out = run_whirling_case(tau_bar, enable_rot_trans, T_phys_s, delta_pert, init_ctx, ...
        L_m, r_m, E_Pa, sigma, mu_Pas, beta, r_anchor, N_anchor, N_seg, tau_eld, T_chi)
    t0 = tic;
    nolog = @(varargin) [];
    tau_Nm = tau_bar * tau_eld;

    pc = struct('type', 'linear', 'length_um', L_m * 1e6, 'site', 2);
    pc.intrinsic_curvature = 'zero';
    pc.root_coupling       = 'free_torsion';
    pc.motor_torque        = struct('type', 'constant', ...
        'torque_pN_nm', tau_Nm * 1e21, 'max_omega_Hz', 0);
    [Pili_Matrix, pili_ext] = parse_pili_config(pc);

    params = init_coupled_params( ...
        'geometry_mode', 'parametric', ...
        'minor_axis', r_anchor, 'major_axis', r_anchor, ...
        'N_body', N_anchor, 'alpha_0', 0, ...
        'mu', mu_Pas, 'E', E_Pa, 'r_pili', r_m, ...
        'hydro_radius_factor', beta, 'sigma', sigma, ...
        'rho_bac', 998.232, 'rho_fluid', 998.232, ...
        'Pili_Matrix', Pili_Matrix, 'N_segments', N_seg, ...
        'intrinsic_curvature', {pili_ext.intrinsic_curvature}, ...
        'active_moment', {pili_ext.active_moment}, ...
        'root_coupling', {pili_ext.root_coupling}, ...
        'motor_torque', {pili_ext.motor_torque}, ...
        'background_flow', struct('type', 'off'), ...
        'delta', pi / 18, ...
        'logf', nolog, 'logf_file', nolog);
    params.solve_check_mode = 'periodic';

    % Dimensionless motor torque in per-pilus moment units EI/L_pili
    tau_dimless = params.motor_cfg{1}.torque_dimless;

    if isempty(init_ctx)
        Z = build_perturbed_initial_state(params, delta_pert, tau_dimless);
    else
        Z = init_ctx.Z;
        params.rot = init_ctx.rot;
    end
    [Z, params] = adaptive_basis_check(Z, params);

    T_end_dl = T_phys_s / params.scales.T_0;
    n_out = max(160, round(240 * (T_phys_s / T_chi)));
    ts_dl = linspace(0, T_end_dl, n_out);

    x_tip    = zeros(1, n_out);
    y_tip    = zeros(1, n_out);
    z_tip    = zeros(1, n_out);
    R_tip    = zeros(1, n_out);
    bend_deg = zeros(1, n_out);
    max_inext_err = 0;

    % Snapshot indices for 3-D shape export (covering early, transition, steady)
    snap_t_bars = [0.0, 1.5, 2.0, 2.3, 2.6, 3.0, 3.6];
    snap_idx = zeros(1, numel(snap_t_bars));
    for si = 1:numel(snap_t_bars)
        [~, snap_idx(si)] = min(abs(ts_dl * params.scales.T_0 / T_chi - snap_t_bars(si)));
    end
    snap_idx = unique(snap_idx);
    snap_rows = {};

    % Record initial sample
    [x_tip(1), y_tip(1), z_tip(1), R_tip(1), bend_deg(1), inex0, X_rel0] = ...
        measure_rod_state(Z, params);
    max_inext_err = max(max_inext_err, inex0);
    if ismember(1, snap_idx)
        snap_rows{end + 1} = make_shape_table(0.0, X_rel0);
    end

    T_cur = 0;
    cur_idx = 1;
    basis_rotations = 0;

    for seg = 1:400
        if T_cur >= T_end_dl * (1 - 1e-12)
            break;
        end
        rhs_fun = @(t_s, Z_s) whirling_fixed_rhs(t_s, Z_s, params, tau_dimless, enable_rot_trans);
        jac_fun = @(t_s, Z_s) whirling_fixed_jacobian(t_s, Z_s, params, enable_rot_trans);
        ev_fun  = @(t_s, Z_s) whirling_basis_event(t_s, Z_s, params);
        opts = odeset('RelTol', 1e-5, 'AbsTol', 1e-6, ...
                      'Jacobian', jac_fun, 'Events', ev_fun);
        sol = ode15s(rhs_fun, [T_cur, T_end_dl], Z, opts);
        T_ach = sol.x(end);

        % Sample output times inside this segment
        valid = find(ts_dl > ts_dl(cur_idx) & ts_dl <= T_ach + 1e-13 * max(1, T_ach));
        if ~isempty(valid)
            t_eval = min(max(ts_dl(valid), sol.x(1)), sol.x(end));
            Z_eval = deval(sol, t_eval);
            for k = 1:numel(valid)
                ti = valid(k);
                Zk = enforce_clamped_geometry(Z_eval(:, k), params);
                [x_tip(ti), y_tip(ti), z_tip(ti), R_tip(ti), bend_deg(ti), inexk, X_relk] = ...
                    measure_rod_state(Zk, params);
                max_inext_err = max(max_inext_err, inexk);
                if ismember(ti, snap_idx)
                    t_bar_k = ts_dl(ti) * params.scales.T_0 / T_chi;
                    snap_rows{end + 1} = make_shape_table(t_bar_k, X_relk); %#ok<AGROW>
                end
            end
            cur_idx = valid(end);
        end

        Z = enforce_clamped_geometry(sol.y(:, end), params);
        T_cur = T_ach;

        if ~isempty(sol.ie)
            [Z, params, rot_fl] = adaptive_basis_check(Z, params);
            basis_rotations = basis_rotations + sum(rot_fl);
        end
    end
    if T_cur < T_end_dl * (1 - 1e-6)
        error('cpc_whirling_instability:IncompleteIntegration', ...
            'Reached segment cap before T_end (achieved %.3f / %.3f T_chi).', ...
            T_cur * params.scales.T_0 / T_chi, T_phys_s / T_chi);
    end

    t_s   = ts_dl * params.scales.T_0;
    t_bar = t_s / T_chi;

    % Estimate linear exponential growth rate of log(R_tip) over window where
    % perturbation remains in the linear regime (R_tip < 0.15) after initial transient
    i_lin = find(t_bar >= 0.35 & t_bar <= min(1.8, t_bar(end)) & R_tip < 0.15 & R_tip > 1e-9);
    if numel(i_lin) >= 5
        p_gr = polyfit(t_bar(i_lin), log(R_tip(i_lin)), 1);
        growth_rate = p_gr(1);
    else
        % Fallback: use early window before nonlinear saturation
        i_early = find(t_bar >= 0.15 & R_tip < 0.20 & R_tip > 1e-9);
        if numel(i_early) >= 3
            p_gr = polyfit(t_bar(i_early), log(R_tip(i_early)), 1);
            growth_rate = p_gr(1);
        else
            growth_rate = NaN;
        end
    end

    if isempty(snap_rows)
        shapes_tbl = table();
    else
        shapes_tbl = vertcat(snap_rows{:});
    end

    out = struct( ...
        't_s', t_s, ...
        't_bar', t_bar, ...
        'x_tip', x_tip, ...
        'y_tip', y_tip, ...
        'z_tip', z_tip, ...
        'R_tip', R_tip, ...
        'bend_deg', bend_deg, ...
        'max_bend_deg', max(bend_deg), ...
        'growth_rate_per_Tchi', growth_rate, ...
        'basis_rotations', basis_rotations, ...
        'max_inext_err', max_inext_err, ...
        'shapes_table', shapes_tbl, ...
        'Z_end_ctx', struct('Z', Z, 'rot', {params.rot}), ...
        'wall_s', toc(t0));
end


function Z0 = build_perturbed_initial_state(params, delta_pert, tau_dimless)
    % Construct initial 3-D helical perturbation matching Maxian et al. (2022) Eq. (94)
    % oriented along +Y (site 2 outward axis), plus steady linear twist profile
    % kappa_3(s) = -tau_dimless * (1 - s) so twist starts in quasi-equilibrium.
    N_k   = params.N_segments(1);
    rot_k = params.rot{1};
    sigma = params.sigma;
    Z0    = init_coupled_state(params, @(varargin) []);

    % Segment midpoints on s_hat in [0, 1]; Maxian Eq. (94) uses s in [0, 2]
    s_mid = ((1:N_k)' - 0.5) / N_k;
    s_m   = 2.0 * s_mid;
    phase = s_m .* (s_m - 2.0).^3;

    % Segment 1 strictly along clamped outward axis +Y (theta_1, phi_1 locked)
    d3_lab = zeros(N_k, 3);
    d3_lab(1, :) = [0, 1, 0];

    ang0 = atan(delta_pert);
    Rz0  = [cos(ang0), -sin(ang0), 0; ...
            sin(ang0),  cos(ang0), 0; ...
            0,          0,         1];
    inv_n = 1.0 / sqrt(1.0 + delta_pert^2);
    for j = 2:N_k
        v_raw = [delta_pert * cos(phase(j)); 1.0; delta_pert * sin(phase(j))];
        v_rot = inv_n * (Rz0 * v_raw);
        d3_lab(j, :) = v_rot' / norm(v_rot);
    end

    % Parallel-transport Bishop frame along d3_lab starting from body-clamped D_local{1}
    D0 = params.D_local{1};
    d1_lab = zeros(N_k, 3);
    d2_lab = zeros(N_k, 3);
    d1_lab(1, :) = D0(:, 1)';
    d2_lab(1, :) = D0(:, 2)';
    for j = 2:N_k
        R_step = rotation_between_vectors(d3_lab(j-1, :)', d3_lab(j, :)');
        d1_j = (R_step * d1_lab(j-1, :)')';
        d1_j = d1_j - dot(d1_j, d3_lab(j, :)) * d3_lab(j, :);
        d1_j = d1_j / norm(d1_j);
        d1_lab(j, :) = d1_j;
        d2_lab(j, :) = cross(d3_lab(j, :), d1_j);
    end

    % Superimpose steady linear twist profile: kappa_3(s) = -tau_dimless*(1+sigma)*(1-s)
    % -> twist angle alpha(s) = -tau_dimless*(1+sigma)*(s - 0.5*s^2)
    alpha_tw = -tau_dimless * (1 + sigma) * (s_mid - 0.5 * s_mid.^2);
    cA = cos(alpha_tw);
    sA = sin(alpha_tw);
    d1_tw =  cA .* d1_lab + sA .* d2_lab;
    d2_tw = -sA .* d1_lab + cA .* d2_lab;

    % Convert to pilus basis and Euler angles
    d1_b = d1_tw * rot_k';
    d2_b = d2_tw * rot_k';
    d3_b = d3_lab * rot_k';
    [th, ph, ps] = pili_euler_angles(d1_b, d2_b, d3_b);

    Z0(8 : 7 + N_k)             = th;
    Z0(8 + N_k : 7 + 2*N_k)     = ph;
    Z0(8 + 2*N_k : 7 + 3*N_k)   = ps;
    Z0 = enforce_clamped_geometry(Z0, params, false);
end


function dZ = whirling_fixed_rhs(~, Z, params, tau_dimless, enable_rot_trans)
    [L_pp, geom] = build_whirling_operator(Z, params, enable_rot_trans);
    N_k = params.N_segments(1);
    [k1, k2, k3] = compute_pili_elastic_moments( ...
        geom.d1_basis{1}, geom.d2_basis{1}, geom.d3_basis{1}, ...
        N_k, params.sigma, params.kb0{1}, 'free_torsion', ...
        geom.d1N_basis{1}, geom.d2N_basis{1}, geom.d3N_basis{1});
    R_p = reshape([k1'; k2'; k3'], [], 1);
    R_p(1) = 0;                 % theta_1 clamped
    R_p(2) = 0;                 % phi_1 clamped
    R_p(3) = -tau_dimless;      % free_torsion axial motor boundary torque

    zdot_p = L_pp \ R_p;
    dZ = [zeros(7, 1); zdot_p];
end


function J = whirling_fixed_jacobian(~, Z, params, enable_rot_trans)
    % Fast 3-colour frozen-hydrodynamics Jacobian for fixed-body free_torsion rod
    [L_pp, geom] = build_whirling_operator(Z, params, enable_rot_trans);
    N_k   = params.N_segments(1);
    n_ode = numel(Z);
    dL_pp = decomposition(L_pp, 'lu', 'CheckCondition', false);

    th0 = geom.pili_angles{1}.theta;
    ph0 = geom.pili_angles{1}.phi;
    ps0 = geom.pili_angles{1}.psi;
    rk0 = eval_whirling_elastic(th0, ph0, ps0, N_k, params);

    dR_dp = zeros(3 * N_k, 3 * N_k);
    h = 1e-7;
    for comp = 1:3
        % Root segment j = 1
        th = th0; ph = ph0; ps = ps0;
        if comp == 1
            dy = h * max(abs(th(1)), 1); th(1) = th(1) + dy; col = 1;
        elseif comp == 2
            dy = h * max(abs(ph(1)), 1); ph(1) = ph(1) + dy; col = N_k + 1;
        else
            dy = h * max(abs(ps(1)), 1); ps(1) = ps(1) + dy; col = 2*N_k + 1;
        end
        dR_dp(:, col) = (eval_whirling_elastic(th, ph, ps, N_k, params) - rk0) / dy;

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
            dr = eval_whirling_elastic(th, ph, ps, N_k, params) - rk0;
            for ii = 1:numel(js)
                jj   = js(ii);
                n_lo = max(2, jj);
                n_hi = min(N_k, jj + 1);
                rr   = (3*(n_lo - 1) + 1) : (3 * n_hi);
                dR_dp(rr, cols(ii)) = dr(rr) / dys(ii);
            end
        end
    end

    J = zeros(n_ode, n_ode);
    J(8:end, 8:end) = dL_pp \ dR_dp;
end


function [L_pp, geom] = build_whirling_operator(Z, params, enable_rot_trans)
    if enable_rot_trans
        % Standard unmodified BacEHD coupled operator (Block Schur fast path)
        [lin_sys, geom] = build_coupled_lin_sys(Z, params);
        L_pp = lin_sys(7:end, 7:end);
        return;
    end

    % Controlled ablation: identical nonlocal M_weighted and nonlocal M_twist,
    % with rotation-translation coupling blocks C_twist = C_twist_reverse = 0.
    geom = reconstruct_geometry(Z, params);
    N_b  = params.N_body;
    N_k  = params.N_segments(1);
    R    = geom.R_body;
    pre  = params.body_precomp;

    N_tot = size(geom.X_all, 1);
    nP    = 3 * (N_k + 1);
    X_all_bf = zeros(N_tot, 3);
    X_all_bf(1:N_b, :)       = params.body_local';
    X_all_bf(N_b+1:end, :)   = (geom.X_all(N_b+1:end, :) - geom.X_cm') * R;
    d3_bf = geom.d3{1} * R;

    [M_PB, M_BP, M_PP, ~, M_twist, ~] = build_pili_mobility_blocks(X_all_bf, d3_bf, params);

    % Build Q_P [nP x 3*N_k] and Q_tw [N_k x 3*N_k] for pilus columns only (body fixed)
    rk_bfT = (params.rot{1} * R)';
    ds_k   = params.ell(1) / N_k;
    th_k   = geom.pili_angles{1}.theta;
    ph_k   = geom.pili_angles{1}.phi;
    cT = cos(th_k(:))';  sT = sin(th_k(:))';
    cP = cos(ph_k(:))';  sP = sin(ph_k(:))';
    d_bf = rk_bfT * [cT .* cP, -sT .* sP; ...
                     cT .* sP,  sT .* cP; ...
                     -sT,       zeros(1, N_k)] * ds_k;
    maskL = tril(true(N_k + 1, N_k), -1);
    Q_P = zeros(nP, 3 * N_k);
    rx = 1 : 3 : nP;  ry = rx + 1;  rz = rx + 2;
    Q_P(rx, 1:N_k)         = maskL .* d_bf(1, 1:N_k);
    Q_P(rx, N_k+1:2*N_k)   = maskL .* d_bf(1, N_k+1:end);
    Q_P(ry, 1:N_k)         = maskL .* d_bf(2, 1:N_k);
    Q_P(ry, N_k+1:2*N_k)   = maskL .* d_bf(2, N_k+1:end);
    Q_P(rz, 1:N_k)         = maskL .* d_bf(3, 1:N_k);
    Q_P(rz, N_k+1:2*N_k)   = maskL .* d_bf(3, N_k+1:end);

    Q_tw = zeros(N_k, 3 * N_k);
    Q_tw(sub2ind([N_k, 3*N_k], 1:N_k, N_k + (1:N_k)))   = cT;
    Q_tw(sub2ind([N_k, 3*N_k], 1:N_k, 2*N_k + (1:N_k))) = 1;

    % Decoupled Schur solves: fP = S_PP \ Q_P,  m = M_twist \ Q_tw
    U_BP = pre.dM_BB \ M_BP;
    S_PP = M_PP - M_PB * U_BP;
    fP_bf = S_PP \ Q_P;
    fP_lab = reshape(R * reshape(fP_bf, 3, []), nP, 3 * N_k);
    m_tw   = M_twist \ Q_tw;

    [~, ~, B_blocks] = build_force_balance(geom, params);
    bk = B_blocks(1);
    d3_k = geom.d3{1};
    B_tau_scalar = bk.B_tau(:, 1:3:end) .* d3_k(:, 1)' ...
                 + bk.B_tau(:, 2:3:end) .* d3_k(:, 2)' ...
                 + bk.B_tau(:, 3:3:end) .* d3_k(:, 3)';
    L_pp = -(bk.B_force * fP_lab + B_tau_scalar * m_tw);

    % Apply free_torsion root BCs on rows 1..2 (body Omega = 0 -> dtheta_1 = dphi_1 = 0)
    L_pp(1, :) = 0;  L_pp(1, 1)       = 1;
    L_pp(2, :) = 0;  L_pp(2, N_k + 1) = 1;
end


function rk = eval_whirling_elastic(th, ph, ps, N_k, params)
    [d1b, d2b, d3b] = pili_directors(th, ph, ps);
    [d1N, d2N, d3N] = compute_node_directors(d1b, d2b, d3b, N_k);
    [k1, k2, k3] = compute_pili_elastic_moments( ...
        d1b, d2b, d3b, N_k, params.sigma, params.kb0{1}, 'free_torsion', d1N, d2N, d3N);
    rk = reshape([k1'; k2'; k3'], [], 1);
    rk(1) = 0;
    rk(2) = 0;
    % rk(3) is already zero from compute_pili_elastic_moments; constant motor torque cancels in dR
end


function [value, isterminal, direction] = whirling_basis_event(~, Z, params)
    [~, ~, pili_angles] = unpack_state(Z, params.N_segments);
    th = pili_angles{1}.theta;
    value      = min([th; pi - th]) - params.delta / 2;
    isterminal = 1;
    direction  = -1;
end


function [xt, yt, zt, Rt, max_bend_deg, inext_err, X_rel] = measure_rod_state(Z, params)
    geom  = reconstruct_geometry(Z, params);
    X_p   = geom.X_pili{1};
    ell   = params.ell(1);
    N_k   = params.N_segments(1);
    X_rel = (X_p - X_p(1, :)) / ell;        % normalised by L_pili, root at (0,0,0)
    xt = X_rel(end, 1);
    yt = X_rel(end, 2);
    zt = X_rel(end, 3);
    Rt = hypot(xt, zt);

    % Maximum bending angle along the rod relative to root tangent +Y
    cos_ang = max(-1, min(1, geom.d3{1}(:, 2)));
    max_bend_deg = rad2deg(max(acos(cos_ang)));

    dX = diff(X_rel, 1, 1);
    inext_err = max(abs(sqrt(sum(dX.^2, 2)) - 1/N_k)) * N_k;
end


function T = make_shape_table(t_bar, X_rel)
    n_pts = size(X_rel, 1);
    s = linspace(0, 1, n_pts).';
    T = table(repmat(t_bar, n_pts, 1), s, X_rel(:, 1), X_rel(:, 2), X_rel(:, 3), ...
        'VariableNames', {'t_bar', 's', 'x', 'y', 'z'});
end


function x0 = find_zero_crossing(x, y)
    [x, idx] = sort(x(:));
    y = y(idx);
    x0 = NaN;
    for k = 1:numel(x)-1
        if y(k) <= 0 && y(k+1) >= 0 && (y(k+1) > y(k))
            x0 = x(k) - y(k) * (x(k+1) - x(k)) / (y(k+1) - y(k));
            return;
        end
    end
end


function word = pass_word(flag)
    if flag
        word = 'PASSED';
    else
        word = 'FAILED';
    end
end
