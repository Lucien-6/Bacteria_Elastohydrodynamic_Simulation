function pba_static(case_ids, varargin)
%PBA_STATIC  Acceptance A/B: operator checks and linear theory of the pilus thermal scheme
%
%  A1  joint mobility: symmetry, conditioning, body block, modal diagonal
%  A2  thermal load: pattern residual, zero net force/torque, RHS hook vs mobility
%  A3  static response to a constant modal force: a_ss = g, relaxation rates
%  A4  invariance under an Euler-basis change
%  B   linear theory: stationary mode energies and body diffusion for the
%      coupled scheme and for the body-only scheme
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-11-11

if nargin < 1 || isempty(case_ids), case_ids = {'VAL-ein-pili1', 'VAL-ein-pili4'}; end
if ischar(case_ids), case_ids = {case_ids}; end
here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
addpath(here);
out_dir = fullfile(root, 'output', 'test_pb');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
kB = 1.380649e-23;
dt_B = 0.002;
S = struct();

for c = 1:numel(case_ids)
    cid = case_ids{c};
    [params, Z0] = pb_setup(cid, varargin{:});
    fprintf('\n================ %s (body points %d, pili %d x %d segments) ================\n', ...
        cid, params.N_body, params.M_pili, params.N_segments(1));
    bp = init_pili_brownian_modes(Z0, params, 2);
    params.brown_pili = bp;
    n = bp.n_modes;
    kT = kB * params.dim.Temper / (params.scales.F_0 * params.scales.L_0);
    T_0 = params.scales.T_0;
    r = struct('case_id', cid, 'n_modes', n, 'tau_s', bp.tau_s, 'gap_ratio', bp.gap_ratio);

    %% A1 joint mobility
    [Mj, info] = compute_effective_coupled_brownian(Z0, params);
    [~, ~, ~, Mb] = compute_effective_body_brownian(Z0, params);
    r.A1_asym       = info.rel_asym;
    r.A1_rcond      = info.rcond;
    r.A1_min_eig    = min(eig(Mj));
    r.A1_body_block = norm(Mj(1:6, 1:6) - Mb, 'fro') / norm(Mb, 'fro');
    r.A1_diag_ratio = [min(diag(Mj(7:end, 7:end)) ./ bp.rate), max(diag(Mj(7:end, 7:end)) ./ bp.rate)];
    r.A1_body_diag  = (diag(Mj(1:6, 1:6)) ./ diag(Mb))';
    fprintf('A1 joint mobility: asymmetry %.2e | rcond %.2e | min eig %.3e | modal diag / rate in [%.5f, %.5f]\n', ...
        r.A1_asym, r.A1_rcond, r.A1_min_eig, r.A1_diag_ratio);
    fprintf('A1 body block (non-thermal modes held) / body-only mobility (all modes free), diagonal: %s | rel. difference %.2e\n', ...
        mat2str(r.A1_body_diag, 4), r.A1_body_block);

    %% A2 thermal load and RHS hook
    r.A2_pattern_resid = info.pattern_resid;
    rs = RandStream('mt19937ar', 'Seed', 7);
    Fv = randn(rs, 6 + n, 1);
    p = params;
    p.brown_force_dimless = Fv(1:6);
    p.brown_pili_force    = reshape(info.P_load * Fv, 3, []);
    [lin_sys, geom, hydro] = build_coupled_lin_sys(Z0, params);  %#ok<ASGLU>
    Gv = pili_thermal_rhs(p.brown_pili_force, geom.R_body, hydro.B_global, params);
    f_lab = geom.R_body * p.brown_pili_force;
    cols = 3 * params.N_body + (1:numel(f_lab));
    G_raw = hydro.B_global(:, cols) * f_lab(:);
    r.A2_net_before = norm(G_raw(1:6));  r.A2_net_after = norm(Gv(1:6));
    y_ode = thermal_rates(Z0, p, params);
    y_mob = Mj * Fv;
    r.A2_hook = [norm(y_ode(1:6) - y_mob(1:6)) / norm(y_mob(1:6)), ...
                 norm(y_ode(7:end) - y_mob(7:end)) / norm(y_mob(7:end))];
    fprintf('A2 thermal load: pattern residual %.2e | resultant on body rows %.2e -> %.1e | RHS hook vs M_joint*F: body %.2e, modes %.2e\n', ...
        r.A2_pattern_resid, r.A2_net_before, r.A2_net_after, r.A2_hook);

    %% A3 static response and relaxation
    g = zeros(n, 1);
    g(1) = 0.02; g(min(3, n)) = -0.03; g(n) = 0.01; g(max(1, n - 1)) = 0.015;
    p = params;  p.brown_pili_force = reshape(info.P_load(:, 7:end) * g, 3, []);
    T_end = 14 / min(bp.rate);
    opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
    t0 = tic;
    sol = ode15s(@(t, Z) ode_coupled_rhs(t, Z, p), [0 T_end], Z0, opts);
    a_ss = pili_mode_amplitudes(sol.y(:, end), params);
    r.A3_static = max(abs(a_ss - g)) / max(abs(g));
    % relaxation rate of every forced mode from a(t) = g (1 - exp(-rate t))
    jj = find(g ~= 0);
    r.A3_rate = zeros(numel(jj), 1);
    for q = 1:numel(jj)
        j = jj(q);
        t_half = log(2) / bp.rate(j);
        a_t = pili_mode_amplitudes(deval(sol, t_half), params);
        r.A3_rate(q) = -log(1 - a_t(j) / g(j)) / t_half / bp.rate(j);
    end
    [~, ~, e_el] = pili_mode_amplitudes(sol.y(:, end), params);
    fprintf('A3 static response (%.0f s wall): max|a_ss - g|/max|g| = %.2e | measured/eigen relaxation rate %s | twist/bend energy %.1e\n', ...
        toc(t0), r.A3_static, mat2str(r.A3_rate', 5), e_el(2) / e_el(1));

    %% A4 Euler-basis invariance (deformed state, thermal load on)
    Zs = sol.y(:, end);
    Zs(4:7) = Zs(4:7) / norm(Zs(4:7));
    ps = params;  ps.delta = 0.51 * pi;                 % forces a basis change of every pilus
    [Zb, pb, flags] = adaptive_basis_check(Zs, ps);
    pb.delta = params.delta;
    [M1, i1] = compute_effective_coupled_brownian(Zs, params);
    [M2, i2] = compute_effective_coupled_brownian(Zb, pb);
    a1 = pili_mode_amplitudes(Zs, params);  a2 = pili_mode_amplitudes(Zb, pb);
    p1 = params;  p1.brown_force_dimless = Fv(1:6);  p1.brown_pili_force = reshape(i1.P_load * Fv, 3, []);
    p2 = pb;      p2.brown_force_dimless = Fv(1:6);  p2.brown_pili_force = reshape(i2.P_load * Fv, 3, []);
    y1 = thermal_rates(Zs, p1, params);  y2 = thermal_rates(Zb, p2, pb);
    r.A4_n_rotated = sum(flags);
    r.A4 = [max(abs(a1 - a2)) / max(abs(a1)), norm(M1 - M2, 'fro') / norm(M1, 'fro'), ...
            norm(i1.P_load - i2.P_load, 'fro') / norm(i1.P_load, 'fro'), norm(y1 - y2) / norm(y1)];
    fprintf('A4 basis change of %d pili: amplitudes %.1e | joint mobility %.1e | load pattern %.1e | rates under load %.1e\n', ...
        r.A4_n_rotated, r.A4);

    %% B linear theory
    lm = pba_linear_model(params, Z0, 2);
    n_steps = round(6 / dt_B);
    oc = pba_linear_cov(lm, kT, dt_B, n_steps, 'coupled', 'stationary');
    ob = pba_linear_cov(lm, kT, dt_B, n_steps, 'body', 'stationary');
    r.B_var_coupled = oc.var_a_stat / kT;   r.B_var_white = oc.var_a_white / kT;
    r.B_var_body    = ob.var_a_stat / kT;
    r.B_E = [oc.E_stat, ob.E_stat];
    fprintf('B  stationary <a^2>/kT, coupled scheme, dt_B = %.3g s : order 1 %.4f..%.4f | order 2 %.4f..%.4f  (dt_B -> 0: %.4f..%.4f)\n', ...
        dt_B, min(r.B_var_coupled(bp.order == 1)), max(r.B_var_coupled(bp.order == 1)), ...
        min(r.B_var_coupled(bp.order == 2)), max(r.B_var_coupled(bp.order == 2)), ...
        min(r.B_var_white), max(r.B_var_white));
    fprintf('B  stationary <a^2>/kT, body-only scheme              : order 1 %.4f..%.4f | order 2 %.4f..%.4f\n', ...
        min(r.B_var_body(bp.order == 1)), max(r.B_var_body(bp.order == 1)), ...
        min(r.B_var_body(bp.order == 2)), max(r.B_var_body(bp.order == 2)));
    fprintf('B  total elastic energy [kT]: coupled %.3f (thermal modes %d x 1/2 = %.1f) | body-only %.3f\n', ...
        r.B_E(1), n, n / 2, r.B_E(2));
    % body diffusion: short time (first interval) and long time (slope 4..6 s)
    L2 = (params.scales.L_0 * 1e6)^2;             % um^2 per L_0^2
    i_a = round(4 / dt_B) + 1;  i_b = n_steps + 1;
    Dfun = @(o) struct( ...
        'short', diag(o.C_body(:, :, 2)) / (2 * dt_B), ...
        'long',  diag(o.C_body(:, :, i_b) - o.C_body(:, :, i_a)) / (2 * (o.t_s(i_b) - o.t_s(i_a))));
    Dc = Dfun(oc);  Db = Dfun(ob);
    sc = [L2; L2; L2; 1; 1; 1];
    D_flex  = kT * diag(lm.mu_body) / T_0 .* sc;
    D_rigid = kT * diag(lm.mu_rigid) / T_0 .* sc;
    r.B_D = table(D_flex, D_rigid, Dc.short .* sc, Dc.long .* sc, Db.short .* sc, Db.long .* sc, ...
        'VariableNames', {'kT_mu_flexible', 'kT_mu_rigid', 'coupled_short', 'coupled_long', 'body_short', 'body_long'}, ...
        'RowNames', {'Dt_x', 'Dt_y', 'Dt_z', 'Dr_x', 'Dr_y', 'Dr_z'});
    fprintf('B  body diffusion coefficients (um^2/s, rad^2/s), lab axes at the rest state:\n');
    disp(r.B_D);
    r.lm_rate = lm.rate / T_0;
    S.(matlab.lang.makeValidName(cid)) = r;
end
save(fullfile(out_dir, 'pba_static.mat'), 'S');
end

function y = thermal_rates(Z, p, params_meas)
%  [V; Omega; a_dot] of the full right-hand side
dZ = ode_coupled_rhs(0, Z, p);
q  = Z(4:7);  dq = dZ(4:7);
om = 2 * quat_multiply(dq, [q(1); -q(2:4)]);
h  = 1e-6 / max(abs(dZ(8:end)));
Zp = Z;  Zp(8:end) = Zp(8:end) + h * dZ(8:end);
Zm = Z;  Zm(8:end) = Zm(8:end) - h * dZ(8:end);
pm = p;  pm.brown_pili = params_meas.brown_pili;
ad = (pili_mode_amplitudes(Zp, pm) - pili_mode_amplitudes(Zm, pm)) / (2 * h);
y  = [dZ(1:3); om(2:4); ad];
end
