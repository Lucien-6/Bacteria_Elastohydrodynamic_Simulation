function summary = cpc_reciprocity_audit(varargin)
%CPC_RECIPROCITY_AUDIT  Quantitative audit of mixed-epsilon non-reciprocity
%
%  Description:
%    Evaluates hydrodynamic reciprocity, positive-definite dissipation, and
%    sensitivity to body-filament cross-block symmetrisation across all four
%    representative microbial cell models in the BacEHD CPC manuscript:
%      1. Cyanobacterial capsule + 1 pilus               (eps_B/eps_P ~ 11)
%      2. Cyanobacterial capsule + 4 asymmetric pili     (eps_B/eps_P ~ 11)
%      3. E. coli capsule + 1 helical motor flagellum    (eps_B/eps_P ~ 3.7)
%      4. Chlamydomonas spheroid + 2 thick flagella      (eps_B/eps_P ~ 1.6)
%
%    For each cell, this script computes without modifying src/:
%      - Regularisation lengths eps_body, eps_pili, and ratio eps_body/eps_pili.
%      - Full translational weighted asymmetry:
%            rel_asym(W*M_tt) = ||W*M_tt - (W*M_tt)'||_F / ||W*M_tt||_F.
%      - Body-filament cross-block weighted asymmetry:
%            ||W_B*M_BP - (W_P*M_PB)'||_F / max(||W_B*M_BP||_F, ||W_P*M_PB||_F).
%      - Twist-coupling weighted reciprocity residual (C_forward/C_reverse
%        and M_twist) and minimum symmetric dissipation eigenvalue via
%        check_weighted_mobility_health.
%      - 6x6 effective body mobility asymmetry rel_asym(M_eff).
%      - Perturbation of M_eff and of the actuated body velocity (V, Omega)
%        when the mixed-epsilon body-filament cross blocks (M_BP, M_PB) are
%        replaced by their exact W-self-adjoint average while keeping M_BB
%        and M_PP unchanged (isolating the eps_body != eps_pili effect).
%
%  Syntax:
%    summary = cpc_reciprocity_audit()
%    summary = cpc_reciprocity_audit('OutDir', outdir)
%    summary = cpc_reciprocity_audit('Part', 'chlamy_cycle')
%
%  Part 'chlamy_cycle' keeps the four-case snapshot audit unchanged and
%  instead integrates the Chlamydomonas gait for two beats.  The
%  cross-block comparison is repeated at the initial instant and at twelve
%  phases of the second beat.  The beat-averaged forward speed and spin use
%  that second beat.
%
%  Output:
%    summary - struct with .table, .passed, .elapsed_s.
%              CSV table is written to <OutDir>/reciprocity_audit.csv.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-03

ip = inputParser;
addParameter(ip, 'OutDir', '');
addParameter(ip, 'Part', 'snapshot', @(s) ismember(lower(char(s)), {'snapshot', 'chlamy_cycle'}));
parse(ip, varargin{:});

root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'chlamydomonas'));
addpath(fullfile(root, 'chlamydomonas', 'core'));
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

if strcmpi(ip.Results.Part, 'chlamy_cycle')
    summary = run_chlamy_reciprocity_cycle(root, outdir);
    return;
end

t_all = tic;
nolog = @(varargin) [];
fprintf('================================================================\n');
fprintf('  BacEHD Mixed-Regularisation Reciprocity & Sensitivity Audit\n');
fprintf('================================================================\n');

rows = cell(4, 1);

% Case 1: Cyanobacterial capsule + 1 pilus (site 2, L = 3 um, r = 3 nm, alpha_0 = pi/3)
pc1 = struct('type', 'linear', 'length_um', 3, 'site', 2);
[PM1, pe1] = parse_pili_config(pc1);
p1 = init_coupled_params( ...
    'geometry_mode', 'parametric', 'minor_axis', 0.4e-6, 'major_axis', 1.25e-6, ...
    'N_body', 300, 'alpha_0', pi/3, 'mu', 1e-3, 'E', 3.279e8, 'r_pili', 3e-9, ...
    'hydro_radius_factor', sqrt(2), 'sigma', 0.2, ...
    'rho_bac', 1180, 'rho_fluid', 998.232, ...
    'Pili_Matrix', PM1, 'N_segments', 30, ...
    'intrinsic_curvature', {pe1.intrinsic_curvature}, ...
    'active_moment', {pe1.active_moment}, ...
    'root_coupling', {pe1.root_coupling}, ...
    'motor_torque', {pe1.motor_torque}, ...
    'logf', nolog, 'logf_file', nolog);
Z1 = init_coupled_state(p1, nolog);
[Z1, p1] = adaptive_basis_check(Z1, p1);
rows{1} = audit_one_case('cyano_1pilus', 'gravity', Z1, p1, 0.0);

% Case 2: Cyanobacterial capsule + 4 asymmetric pili (sites 2, 4, 8, 10)
sites4 = [2, 4, 8, 10];
pc4 = repmat(struct('type', 'linear', 'length_um', 3, 'site', 2), 1, 4);
for k = 1:4, pc4(k).site = sites4(k); end
[PM4, pe4] = parse_pili_config(pc4);
p4 = init_coupled_params( ...
    'geometry_mode', 'parametric', 'minor_axis', 0.4e-6, 'major_axis', 1.25e-6, ...
    'N_body', 300, 'alpha_0', pi/3, 'mu', 1e-3, 'E', 3.279e8, 'r_pili', 3e-9, ...
    'hydro_radius_factor', sqrt(2), 'sigma', 0.2, ...
    'rho_bac', 1180, 'rho_fluid', 998.232, ...
    'Pili_Matrix', PM4, 'N_segments', [30, 30, 30, 30], ...
    'intrinsic_curvature', {pe4.intrinsic_curvature}, ...
    'active_moment', {pe4.active_moment}, ...
    'root_coupling', {pe4.root_coupling}, ...
    'motor_torque', {pe4.motor_torque}, ...
    'logf', nolog, 'logf_file', nolog);
Z4 = init_coupled_state(p4, nolog);
[Z4, p4] = adaptive_basis_check(Z4, p4);
rows{2} = audit_one_case('cyano_4pili', 'gravity', Z4, p4, 0.0);

% Case 3: E. coli single helical flagellum with 1300 pN*nm rotary motor
% Advance 0.015 s (~2.5 rotor turns) so elastic twist equilibrates into steady propulsion
w_prev = warning('off', 'all');
c_warn = onCleanup(@() warning(w_prev));
[pE, ZE] = chlamy_build_params(fullfile(root, 'configs', 'config_ecoli_single_flagellum.json'), nolog);
[ZE, pE] = adaptive_basis_check(ZE, pE);
t_spin_dl = 0.015 / pE.scales.T_0;
solE = ode15s(@(t, z) ode_coupled_rhs(t, z, pE), [0, t_spin_dl], ZE, ...
    odeset('RelTol', 1e-4, 'AbsTol', 1e-4, 'Jacobian', @(t, z) ode_coupled_jacobian(t, z, pE)));
ZE_ss = solE.y(:, end);
ZE_ss(4:7) = ZE_ss(4:7) / norm(ZE_ss(4:7));
ZE_ss = enforce_clamped_geometry(ZE_ss, pE);
[ZE_ss, pE] = adaptive_basis_check(ZE_ss, pE);
rows{3} = audit_one_case('ecoli_motor', 'motor', ZE_ss, pE, t_spin_dl);

% Case 4: Chlamydomonas biflagellate with measured-gait active moment at t = 0
[pC, ZC] = chlamy_build_params(fullfile(root, 'configs', 'config_chlamy_biflagellate_gz.json'), nolog);
S_fit = load(fullfile(root, 'chlamydomonas', 'data', 'fit_1p00A.mat'), 'fit');
tab3d = chlamy_make_perp_envelope(S_fit.fit, struct( ...
    'r_perp', 0.25, 'r_perp2', 0.05, 's_w', 0.20, ...
    'delta_perp', pi/2, 'delta_perp2', pi/2));
for kf = 1:2
    pC.am_cfg{kf} = struct('type', 'custom', ...
        'fun', chlamy_table_moment_fun(tab3d, kf, struct( ...
            'amp', 1.0 - 0.05*(kf-1), 'amp_perp', 3 - 2*kf)));
end
[ZC, pC] = adaptive_basis_check(ZC, pC);
rows{4} = audit_one_case('chlamy_biflag', 'active_moment', ZC, pC, 0.0);
clear c_warn;

T = vertcat(rows{:});

% Pass checks:
%   - Exact twist reciprocity (< 1e-12) and strict positive dissipation (> 0)
%   - Macroscopic effective-mobility asymmetry rel_asym(M_eff) < 1e-3 (Tier-1 gate)
%   - Cross-block symmetrisation perturbation on M_eff < 2e-3
passed = all(T.twist_recip_resid < 1e-12) ...
      && all(T.min_diss_eig > 0) ...
      && all(T.rel_asym_Meff < 1e-3) ...
      && all(T.cross_sym_rel_diff_Meff < 2e-3);

writetable(T, fullfile(outdir, 'reciprocity_audit.csv'));
elapsed_s = toc(t_all);

summary = struct('table', T, 'passed', passed, 'elapsed_s', elapsed_s);
fprintf('----------------------------------------------------------------\n');
fprintf('Reciprocity audit %s in %.2f s.  Table: %s\n', ...
    pass_word(passed), elapsed_s, fullfile(outdir, 'reciprocity_audit.csv'));
fprintf('================================================================\n');

end


function row = audit_one_case(case_id, actuation, Z, params, t_eval)
    % Assemble full dense grand mobility operator (unmodified src/)
    [L_raw, geom, hydro] = build_coupled_lin_sys(Z, params, 'full');
    n_state = size(L_raw, 1);

    % 1. Effective 6x6 body mobility asymmetry
    R6 = zeros(n_state, 6);
    R6(1:6, 1:6) = -eye(6);
    M6_raw = L_raw \ R6;
    M6_raw = M6_raw(1:6, :);
    rel_asym_Meff = norm(M6_raw - M6_raw', 'fro') / max(norm(M6_raw, 'fro'), eps);

    % 2. Translational & cross-block weighted asymmetry
    W  = hydro.W_trans_diag(:);
    WM = W .* hydro.M_weighted;
    rel_asym_WMtt = norm(WM - WM', 'fro') / max(norm(WM, 'fro'), eps);

    nB = 3 * params.N_body;
    BP = WM(1:nB, nB+1:end);
    PB = WM(nB+1:end, 1:nB);
    rel_asym_cross = norm(BP - PB', 'fro') / max([norm(BP, 'fro'), norm(PB, 'fro'), eps]);

    % 3. Exact twist-coupling reciprocity & minimum symmetric dissipation eigenvalue
    health = check_weighted_mobility_health( ...
        hydro.M_weighted, hydro.C_twist, hydro.C_twist_reverse, ...
        hydro.M_twist, hydro.W_trans_diag, hydro.W_twist_diag, case_id);

    % 4. Cross-block-only W-self-adjoint symmetrisation (isolates eps_body != eps_pili)
    L_cross = assemble_cross_sym_lin_sys(L_raw, params, hydro);
    M6_cross = L_cross \ R6;
    M6_cross = M6_cross(1:6, :);
    rel_diff_Meff = norm(M6_cross - M6_raw, 'fro') / max(norm(M6_raw, 'fro'), eps);

    [V_raw, Om_raw]     = eval_instantaneous_motion(L_raw,   geom, params, actuation, t_eval);
    [V_cross, Om_cross] = eval_instantaneous_motion(L_cross, geom, params, actuation, t_eval);

    rel_diff_V = norm(V_cross - V_raw) / max(norm(V_raw), eps);
    if norm(Om_raw) > 1e-12
        rel_diff_Om = norm(Om_cross - Om_raw) / norm(Om_raw);
    else
        rel_diff_Om = NaN;
    end

    eps_B = params.eps_body;
    eps_P = params.epsilon;
    eps_ratio = eps_B / eps_P;

    fprintf(['[AUDIT] %-13s | epsB/epsP=%4.1f | asym(W*Mtt)=%.2e | cross=%.2e | ', ...
             'asym(Meff)=%.2e | dMeff=%.2e | twist_rec=%.2e | min_eig=%.2e | ', ...
             'dV/V=%.2e | dOm/Om=%.2e\n'], ...
        case_id, eps_ratio, rel_asym_WMtt, rel_asym_cross, rel_asym_Meff, ...
        rel_diff_Meff, health.weighted_reciprocity_residual, ...
        health.min_dissipation_eigenvalue, rel_diff_V, rel_diff_Om);

    row = table(string(case_id), string(actuation), params.N_body, params.M_pili, ...
        sum(params.N_segments), eps_B, eps_P, eps_ratio, ...
        rel_asym_WMtt, rel_asym_cross, rel_asym_Meff, rel_diff_Meff, ...
        health.weighted_reciprocity_residual, health.min_dissipation_eigenvalue, ...
        health.dissipation_scale, rel_diff_V, rel_diff_Om, ...
        'VariableNames', { ...
            'case_id', 'actuation', 'N_body', 'M_pili', 'N_seg_total', ...
            'eps_body', 'eps_pili', 'eps_ratio', ...
            'rel_asym_WMtt', 'rel_asym_cross', 'rel_asym_Meff', 'cross_sym_rel_diff_Meff', ...
            'twist_recip_resid', 'min_diss_eig', 'diss_scale', ...
            'cross_sym_rel_diff_V', 'cross_sym_rel_diff_Omega'});
end


function L_cross = assemble_cross_sym_lin_sys(L_raw, params, hydro)
    % Replace only the mixed-epsilon body-filament cross blocks (BP, PB)
    % with their exact W-self-adjoint average while keeping M_BB and M_PP
    % untouched.  Recover Q_t and Q_w directly from the exact AQ factors.
    n_state = size(L_raw, 1);
    nB      = 3 * params.N_body;
    W       = hydro.W_trans_diag(:);

    Q_t = hydro.M_weighted * hydro.AQ_trans + hydro.C_twist * hydro.AQ_twist_scalar;
    Q_w = hydro.C_twist_reverse * hydro.AQ_trans + hydro.M_twist * hydro.AQ_twist_scalar;

    WM = W .* hydro.M_weighted;
    C_sym = 0.5 * (WM(1:nB, nB+1:end) + WM(nB+1:end, 1:nB)');
    WM(1:nB, nB+1:end) = C_sym;
    WM(nB+1:end, 1:nB) = C_sym';
    M_tt_cross = WM ./ W;

    dM = decomposition(M_tt_cross, 'lu', 'CheckCondition', false);
    Sol = dM \ [Q_t, hydro.C_twist];
    Minv_Qt = Sol(:, 1:n_state);
    Minv_Ct = Sol(:, n_state+1:end);
    S_tw = hydro.M_twist - hydro.C_twist_reverse * Minv_Ct;
    AQ_w = S_tw \ (Q_w - hydro.C_twist_reverse * Minv_Qt);
    AQ_t = Minv_Qt - Minv_Ct * AQ_w;

    L_cross = -hydro.B_global * [AQ_t; hydro.D_twist * AQ_w];

    % Copy exact root BC rows from L_raw
    row_off = 6;
    for k = 1:params.M_pili
        N_k = params.N_segments(k);
        L_cross(row_off + (1:2), :) = L_raw(row_off + (1:2), :);
        if strcmp(params.root_coupling{k}, 'clamped')
            L_cross(row_off + 3, :) = L_raw(row_off + 3, :);
        end
        row_off = row_off + 3 * N_k;
    end
end


function [V_dim, Om_dim] = eval_instantaneous_motion(L_mat, geom, params, actuation, t_eval)
    N_segs = params.N_segments;
    M_pili = params.M_pili;
    n_state = size(L_mat, 1);
    R = zeros(n_state, 1);
    R(1:3) = -params.Eg * params.g_hat(:);

    row_off = 6;
    for k = 1:M_pili
        N_k = N_segs(k);
        rc_k = params.root_coupling{k};
        [k1, k2, k3] = compute_pili_elastic_moments( ...
            geom.d1_basis{k}, geom.d2_basis{k}, geom.d3_basis{k}, ...
            N_k, params.sigma, params.kb0{k}, rc_k, ...
            geom.d1N_basis{k}, geom.d2N_basis{k}, geom.d3N_basis{k});
        idx_k = row_off + (1:3*N_k)';
        R(idx_k) = reshape([k1'; k2'; k3'], [], 1);
        if strcmp(actuation, 'active_moment') && ~strcmp(params.am_cfg{k}.type, 'off')
            M_act = coupled_active_moment(t_eval, k, N_k, ...
                geom.d1_basis{k}, geom.d2_basis{k}, geom.d3_basis{k}, ...
                geom.d1N_basis{k}, geom.d2N_basis{k}, geom.d3N_basis{k}, ...
                params.am_cfg{k}, rc_k);
            R(idx_k) = R(idx_k) - M_act(:);
        end
        R(row_off + 1) = 0;
        R(row_off + 2) = 0;
        if strcmp(rc_k, 'clamped')
            R(row_off + 3) = 0;
        end
        row_off = row_off + 3*N_k;
    end

    if strcmp(actuation, 'motor')
        row_off = 6; col_st = 6;
        n_mot = 0;
        m_rows = []; m_obs = []; m_tau = []; m_om = [];
        for k = 1:M_pili
            N_k = N_segs(k);
            if strcmp(params.root_coupling{k}, 'free_torsion') && ...
                    ~strcmp(params.motor_cfg{k}.type, 'off')
                mc = params.motor_cfg{k};
                th1 = geom.pili_angles{k}.theta(1);
                d3_1 = params.rot{k}' * geom.d3_basis{k}(1, :)';
                obs = zeros(n_state, 1);
                obs(4:6) = -d3_1;
                obs(col_st + N_k + 1) = cos(th1);
                obs(col_st + 2*N_k + 1) = 1;
                n_mot = n_mot + 1;
                m_rows(n_mot, 1) = row_off + 3; %#ok<AGROW>
                m_obs(:, n_mot)  = obs;         %#ok<AGROW>
                m_tau(n_mot, 1)  = mc.torque_dimless; %#ok<AGROW>
                m_om(n_mot, 1)   = mc.max_omega_dimless; %#ok<AGROW>
            end
            row_off = row_off + 3*N_k;
            col_st  = col_st  + 3*N_k;
        end
        E_m = zeros(n_state, n_mot);
        for i = 1:n_mot, E_m(m_rows(i), i) = -1; end
        sol_aug = L_mat \ [R, E_m];
        zb = sol_aug(:, 1);
        Sm = sol_aug(:, 2:end);
        tau_eff = solve_motor_self_consistent(m_obs'*zb, m_obs'*Sm, m_tau, m_om, []);
        zdot = zb + Sm * tau_eff;
    else
        zdot = L_mat \ R;
    end

    V_dim  = zdot(1:3) * params.scales.U_0;
    Om_dim = zdot(4:6) / params.scales.T_0;
end


function word = pass_word(flag)
    if flag, word = 'PASSED'; else, word = 'FAILED'; end
end


function summary = run_chlamy_reciprocity_cycle(root, outdir)
% Two beats of the same Chlamydomonas setup as the t = 0 audit.  The second
% beat is the comparison window.
nolog = @(varargin) [];
fprintf('================================================================\n');
fprintf('  Chlamydomonas reciprocity over one beat\n');
fprintf('================================================================\n');
[pC, ZC, f_Hz] = build_chlamy_audit_case(root, nolog);
T_beat = 1 / f_Hz;
T_beat_dl = T_beat / pC.scales.T_0;
n_phase = 12;
t_phase = T_beat_dl * (1 + (0:n_phase-1) / n_phase);

[rest, Vrest, Vrest_x, Omrest, Omrest_x] = phase_motion(ZC, pC, 0.0);
rest_row = phase_row("rest", 0, 0, rest, Vrest, Vrest_x, Omrest, Omrest_x);

fprintf('[CYCLE] integrating two beats (T_beat = %.4f s)\n', T_beat);
sol = ode15s(@(t, z) ode_coupled_rhs(t, z, pC), [0, t_phase], ZC, ...
    odeset('RelTol', 1e-4, 'AbsTol', 1e-4, ...
    'Jacobian', @(t, z) ode_coupled_jacobian(t, z, pC)));

rows = cell(n_phase + 1, 1);
rows{1} = rest_row;
u_raw = zeros(n_phase, 1);
u_cross = zeros(n_phase, 1);
s_raw = zeros(n_phase, 1);
s_cross = zeros(n_phase, 1);
for j = 1:n_phase
    Zj = sol.y(:, j + 1);
    Zj(4:7) = Zj(4:7) / norm(Zj(4:7));
    [ph, Vraw, Vcross, Omraw, Omcross] = phase_motion(Zj, pC, t_phase(j));
    rows{j + 1} = phase_row("beat2", j, t_phase(j) * pC.scales.T_0 / T_beat - 1, ...
        ph, Vraw, Vcross, Omraw, Omcross);
    R = quat_to_rotmat(Zj(4:7));
    ex = R(:, 1);
    u_raw(j) = ex' * Vraw;
    u_cross(j) = ex' * Vcross;
    s_raw(j) = ex' * Omraw;
    s_cross(j) = ex' * Omcross;
end
T = vertcat(rows{:});
U_raw = mean(u_raw);
U_cross = mean(u_cross);
S_raw = mean(s_raw);
S_cross = mean(s_cross);
if abs(S_raw) > 1e-3
    dSpin_rel = (S_cross - S_raw) / S_raw;
else
    dSpin_rel = NaN;
end
beat = T(T.window == "beat2", :);
summary = struct('table', T, ...
    't0_dV', rest.rel_diff_V, ...
    'beat_dV_mean', mean(beat.rel_diff_V), ...
    'beat_dV_min', min(beat.rel_diff_V), ...
    'beat_dV_max', max(beat.rel_diff_V), ...
    'U_raw_um_s', U_raw * 1e6, 'U_cross_um_s', U_cross * 1e6, ...
    'dU_over_U', (U_cross - U_raw) / U_raw, ...
    'spin_raw_Hz', S_raw / (2 * pi), 'spin_cross_Hz', S_cross / (2 * pi), ...
    'dSpin_over_spin', dSpin_rel);
writetable(T, fullfile(outdir, 'chlamy_reciprocity_cycle.csv'));
fprintf(['[CYCLE] t=0 |dV|/|V| = %.3f%%\n', ...
    '[CYCLE] beat 2 |dV|/|V|: mean %.3f%%, min %.3f%%, max %.3f%%\n', ...
    '[CYCLE] beat-mean U_fwd %.2f -> %.2f um/s (%.3f%%)\n', ...
    '[CYCLE] beat-mean spin %.4f -> %.4f Hz (%.3f%%)\n'], ...
    100 * summary.t0_dV, ...
    100 * summary.beat_dV_mean, 100 * summary.beat_dV_min, 100 * summary.beat_dV_max, ...
    summary.U_raw_um_s, summary.U_cross_um_s, 100 * summary.dU_over_U, ...
    summary.spin_raw_Hz, summary.spin_cross_Hz, 100 * summary.dSpin_over_spin);
fprintf('[CYCLE] table: %s\n', fullfile(outdir, 'chlamy_reciprocity_cycle.csv'));
end


function [params, Z, f_Hz] = build_chlamy_audit_case(root, nolog)
[params, Z] = chlamy_build_params(fullfile(root, 'configs', 'config_chlamy_biflagellate_gz.json'), nolog);
S_fit = load(fullfile(root, 'chlamydomonas', 'data', 'fit_1p00A.mat'), 'fit');
f_Hz = S_fit.fit.f_Hz;
tab3d = chlamy_make_perp_envelope(S_fit.fit, struct( ...
    'r_perp', 0.25, 'r_perp2', 0.05, 's_w', 0.20, ...
    'delta_perp', pi/2, 'delta_perp2', pi/2));
for kf = 1:2
    params.am_cfg{kf} = struct('type', 'custom', ...
        'fun', chlamy_table_moment_fun(tab3d, kf, struct( ...
            'amp', 1.0 - 0.05 * (kf - 1), 'amp_perp', 3 - 2 * kf)));
end
[Z, params] = adaptive_basis_check(Z, params);
end


function [ph, Vraw, Vcross, Omraw, Omcross] = phase_motion(Z, params, t_dl)
[L_raw, geom, hydro] = build_coupled_lin_sys(Z, params, 'full');
L_cross = assemble_cross_sym_lin_sys(L_raw, params, hydro);
[Vraw, zraw] = solve_motion(L_raw, geom, params, t_dl);
[Vcross, zcross] = solve_motion(L_cross, geom, params, t_dl);
Omraw = lab_omega(zraw, params.scales.T_0);
Omcross = lab_omega(zcross, params.scales.T_0);
ph = struct('rel_diff_V', norm(Vcross - Vraw) / max(norm(Vraw), eps), ...
    'speed_um_s', norm(Vraw) * 1e6);
end


function [V_dim, zdot] = solve_motion(L_mat, geom, params, t_eval)
N_segs = params.N_segments;
M_pili = params.M_pili;
n_state = size(L_mat, 1);
R = zeros(n_state, 1);
R(1:3) = -params.Eg * params.g_hat(:);
row_off = 6;
for k = 1:M_pili
    N_k = N_segs(k);
    rc_k = params.root_coupling{k};
    [k1, k2, k3] = compute_pili_elastic_moments( ...
        geom.d1_basis{k}, geom.d2_basis{k}, geom.d3_basis{k}, ...
        N_k, params.sigma, params.kb0{k}, rc_k, ...
        geom.d1N_basis{k}, geom.d2N_basis{k}, geom.d3N_basis{k});
    idx_k = row_off + (1:3 * N_k)';
    R(idx_k) = reshape([k1'; k2'; k3'], [], 1);
    if ~strcmp(params.am_cfg{k}.type, 'off')
        M_act = coupled_active_moment(t_eval, k, N_k, ...
            geom.d1_basis{k}, geom.d2_basis{k}, geom.d3_basis{k}, ...
            geom.d1N_basis{k}, geom.d2N_basis{k}, geom.d3N_basis{k}, ...
            params.am_cfg{k}, rc_k);
        R(idx_k) = R(idx_k) - M_act(:);
    end
    R(row_off + 1) = 0;
    R(row_off + 2) = 0;
    if strcmp(rc_k, 'clamped')
        R(row_off + 3) = 0;
    end
    row_off = row_off + 3 * N_k;
end
zdot = L_mat \ R;
V_dim = zdot(1:3) * params.scales.U_0;
end


function Om = lab_omega(zdot, T_0)
% L\R returns lab-frame angular velocity in zdot(4:6), not a quaternion rate.
Om = zdot(4:6) / T_0;
end


function row = phase_row(window, index, phase, ph, Vraw, Vcross, Omraw, Omcross)
if nargin < 7
    Vcross = Vraw;
    Omraw = [0; 0; 0];
    Omcross = Omraw;
end
row = table(string(window), index, phase, ph.rel_diff_V, ph.speed_um_s, ...
    norm(Vraw) * 1e6, norm(Vcross - Vraw) * 1e6, norm(Omraw), norm(Omcross - Omraw), ...
    'VariableNames', {'window', 'index', 'phase', 'rel_diff_V', 'speed_um_s', ...
    'speed_raw_um_s', 'dV_um_s', 'omega_raw', 'dOmega'});
end
