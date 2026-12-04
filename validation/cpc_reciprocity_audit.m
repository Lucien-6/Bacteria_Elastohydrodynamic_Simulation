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
%
%  Output:
%    summary - struct with .table, .passed, .elapsed_s.
%              CSV table is written to <OutDir>/reciprocity_audit.csv.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-03

ip = inputParser;
addParameter(ip, 'OutDir', '');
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
