function [ec, ch, dec] = paper_export_app_plotdata()
%PAPER_EXPORT_APP_PLOTDATA  Plot record of Figs. 9 and 10, Supplementary Fig. S9, and Sec. 6.1/6.2 contrasts
%
%  Description:
%    Writes three reproducible records in output/cpc_checks/ that
%    post_processing/plot_cpc_paper_figures.py and Section 6 rely on:
%
%      app_ecoli_chlamy_plotdata.mat
%        ec  E. coli swimmer (output/Ecoli-Single-Polar-Flagellum): trajectory,
%            body and relative rotor rates, and the final-frame XZ flow window
%            (0.05 um grid, X in [-16, 8] um and Z in [-7, 7] um about the
%            centre of mass, streamlines up to four domain diagonals long)
%        ch  Chlamydomonas superhelix (output/Chlamy-3D-Helix-2s): trajectory,
%            eight body-frame flagellar snapshots over one beat after t = 0.5 s,
%            tip orbits and the swim_analysis summary
%
%      ecoli_flow_decay.mat
%        Phase-averaged (~3 rotations) E. coli force-dipole strength A, dipole
%        centre x_dip, three-ray far-to-near velocity decay |u(r)|, and
%        same-geometry local Lighthill (1976) RFT and non-local uncoupled rigid
%        Johnson (1980) SBT comparison metrics for Fig. 9(a,b,d).
%
%      cyano_rft_shielding.csv  (written when sed_arrangement_length.csv exists)
%        Additive bare-capsule MRS + Cox (1970) slender-cylinder RFT comparison
%        against coupled BacEHD sedimentation speeds for Section 6.1.
%
%    Both E. coli and Chlamydomonas runs must exist (paper_run_ecoli;
%    chlamy_run_preset('HELIX3D_2S')).
%
%  Syntax:
%    paper_export_app_plotdata
%    [ec, ch, dec] = paper_export_app_plotdata
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
old_dir = cd(root);
restore_dir = onCleanup(@() cd(old_dir));
addpath(root);
addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'validation', 'reference'));
addpath(fullfile(root, 'chlamydomonas'));
addpath(fullfile(root, 'chlamydomonas', 'core'));

ecoli_mat = fullfile(root, 'output', 'Ecoli-Single-Polar-Flagellum', 'simulation_results.mat');
chlamy_dir = fullfile(root, 'output', 'Chlamy-3D-Helix-2s');
if ~isfile(ecoli_mat)
    error('paper_export_app_plotdata:MissingEcoli', 'Missing %s; run paper_run_ecoli first.', ecoli_mat);
end
if ~isfile(fullfile(chlamy_dir, 'simulation_results.mat')) || ~isfile(fullfile(chlamy_dir, 'swim_analysis.mat'))
    error('paper_export_app_plotdata:MissingChlamy', ...
        'Missing results in %s; run chlamy_run_preset(''HELIX3D_2S'') first.', chlamy_dir);
end

warn_state = warning;
warning('off', 'MATLAB:decomposition:LoadNotSupported');
warning('off', 'MATLAB:dispatcher:UnresolvedFunctionHandle');
S = load(ecoli_mat, 'results', 'params');
C = load(fullfile(chlamy_dir, 'simulation_results.mat'), 'results', 'params');
A = load(fullfile(chlamy_dir, 'swim_analysis.mat'), 's');
warning(warn_state);

ec = ecoli_record(S.results, S.params);
ch = chlamy_record(C.results, C.params, A.s);

out_dir = fullfile(root, 'output', 'cpc_checks');
if ~isfolder(out_dir)
    mkdir(out_dir);
end
save(fullfile(out_dir, 'app_ecoli_chlamy_plotdata.mat'), 'ec', 'ch', '-v7');
fprintf('Saved %s\n', fullfile(out_dir, 'app_ecoli_chlamy_plotdata.mat'));

dec = ecoli_flow_decay_record(S.results, S.params, ec, root);
save(fullfile(out_dir, 'ecoli_flow_decay.mat'), '-struct', 'dec', '-v7');
fprintf('Saved %s\n', fullfile(out_dir, 'ecoli_flow_decay.mat'));

cyano_rft_shielding_record(root, out_dir);
end


function ec = ecoli_record(re, p_saved)
%ECOLI_RECORD  Trajectory, rotor rates and final-frame XZ flow window of the swimmer
pe = p_saved;
pe.body_precomp = build_body_precomp(pe.body_local, pe.eps_body);
te = re.t(:);
Ze = re.flow_state.Z;
nte = numel(te);
om_b = zeros(nte - 1, 1);
chi = zeros(nte, 1);
for i = 1:nte
    spec = flowfield_state_data(re, pe, i, 'history');
    g = reconstruct_geometry(spec.Z, spec.params);
    F = [g.d1{1}(1, :)', g.d2{1}(1, :)', g.d3{1}(1, :)'];
    Rref = quat_to_rotmat(g.q) * pe.D_local{1};
    Q = Rref' * F;
    chi(i) = atan2(Q(2, 1), Q(1, 1));
    if i < nte
        q1 = Ze(4:7, i);
        q2 = Ze(4:7, i + 1);
        dq = quat_multiply([q1(1); -q1(2:4)], q2);
        if dq(1) < 0
            dq = -dq;
        end
        ang = 2 * atan2(norm(dq(2:4)), dq(1));
        ax = dq(2:4) / max(norm(dq(2:4)), 1e-15);
        om_b(i) = (ang / (te(i + 1) - te(i))) * ax(1) / (2 * pi);
    end
end
chi = unwrap(chi);
om_rel = gradient(chi, te) / (2 * pi);

steady = te >= 0.2;
U_fwd = mean(re.V_cm_um(1, steady));
om_rel_mean = mean(om_rel(steady));
t_mid = 0.5 * (te(1:end-1) + te(2:end));
om_b_mean = mean(abs(om_b(t_mid >= 0.2)));
tau_eff = 1300 * (1 - om_rel_mean / 300);
fprintf('U_fwd %.6f um/s | X_end %.6f um\n', U_fwd, re.X_cm_um(1, end));
fprintf('omega_rel %.4f Hz | |Omega_b|/2pi %.4f Hz | lab spin %.4f Hz | tau_eff %.2f pN nm\n', ...
    om_rel_mean, om_b_mean, om_rel_mean - om_b_mean, tau_eff);

spec = flowfield_state_data(re, p_saved, nte, 'final');
hydro = flowfield_from_saved_state(spec.Z, spec.params, spec.t_dimless, @fprintf);
flow_opts = struct();
flow_opts.grid_spacing_um = 0.05;
flow_opts.fixed_below_um = [16; 0.05; 7];
flow_opts.fixed_above_um = [8; 0.05; 7];
flow_opts.chunk_size = 4000;
planes = flowfield_grid_velocity(hydro, spec.params, flow_opts, @fprintf, false);
cm = planes.X_cm_um(:);
xz = planes.xz;
span_h = xz.h_vec(end) - xz.h_vec(1);
span_v = xz.v_vec(end) - xz.v_vec(1);
length_um = 4 * hypot(span_h, span_v);
curves = flowfield_plane_streamlines(xz.h_vec, xz.v_vec, xz.Ux, xz.Uz, xz.mask, ...
    [cm(1); cm(3)], 0.55, length_um, 'XZ', true);
gf = hydro.geom;

ec = struct();
ec.t = te;
ec.X_um = re.X_cm_um';
ec.om_body_Hz = om_b;
ec.om_rel_Hz = om_rel;
ec.xz_h = xz.h_vec(:);
ec.xz_v = xz.v_vec(:);
ec.xz_Umag = xz.Umag;
ec.xz_mask = xz.mask;
ec.xz_cap_h = xz.cap_h(:);
ec.xz_cap_v = xz.cap_v(:);
ec.xz_sx = curves.x(:);
ec.xz_sy = curves.y(:);
ec.xz_av = curves.vertices;
ec.xz_af = curves.faces;
ec.body_um = gf.X_all(1:pe.N_body, :) * hydro.L_to_um;
ec.flag_um = gf.X_all(pe.N_body + 1:end, :) * hydro.L_to_um;
ec.Xcm_fin_um = hydro.X_cm * hydro.L_to_um;
fprintf('XZ window nx=%d nz=%d streamlines=%d length=%.2f um\n', ...
    numel(ec.xz_h), numel(ec.xz_v), curves.n_lines, length_um);
end


function ch = chlamy_record(rc, pc, sw)
%CHLAMY_RECORD  Trajectory, body-frame flagellar snapshots and swim summary of the superhelix
pc.body_precomp = build_body_precomp(pc.body_local, pc.eps_body);
tc = rc.t(:);
i0 = find(tc >= 0.5, 1);
nsnap = 8;
idx_sn = round(linspace(i0, i0 + 17, nsnap));
n1 = pc.N_segments(1) + 1;
n2 = pc.N_segments(2) + 1;
f1_sn = zeros(n1, 3, nsnap);
f2_sn = zeros(n2, 3, nsnap);
L2u = pc.scales.L_0 * 1e6;
for j = 1:nsnap
    spec = flowfield_state_data(rc, pc, idx_sn(j), 'history');
    gj = reconstruct_geometry(spec.Z, spec.params);
    Rb = quat_to_rotmat(gj.q);
    cm = gj.X_cm(:)';
    f1_sn(:, :, j) = (gj.X_all(pc.N_body + (1:n1), :) - cm) * Rb * L2u;
    f2_sn(:, :, j) = (gj.X_all(pc.N_body + n1 + (1:n2), :) - cm) * Rb * L2u;
end

ch = struct();
ch.t = tc;
ch.X_um = rc.X_cm_um';
ch.f1_sn = f1_sn;
ch.f2_sn = f2_sn;
ch.tip1 = sw.tip_orbit{1};
ch.tip2 = sw.tip_orbit{2};
ch.U_fwd_um_s = sw.U_fwd_um_s;
ch.spin_Hz = sw.spin_Hz;
ch.total_spin_turns = sw.total_spin_turns;
ch.pitch_um = sw.helix.pitch_um;
ch.radius_um = sw.helix.radius_um;
ch.tip_z_pp_um = sw.tip_z_pp_um;
ch.f_body_min = sw.f_body_min;
ch.d_flag_min_um = sw.d_flag_min_um;
end


function dec = ecoli_flow_decay_record(re, p_saved, ec, root)
%ECOLI_FLOW_DECAY_RECORD  Phase-averaged dipole decay and RFT/SBT benchmarks for Fig. 9(a,b,d)
pe = p_saved;
pe.body_precomp = build_body_precomp(pe.body_local, pe.eps_body);

te = re.t(:);
nte = numel(te);
L0_e = pe.scales.L_0;
F0_e = pe.scales.F_0;
mu_e = pe.dim.mu;

steady = te >= 0.2;
U_fwd_um = mean(re.V_cm_um(1, steady));
U_fwd_m = U_fwd_um * 1e-6;
om_rel_Hz = mean(ec.om_rel_Hz(steady));
t_mid = 0.5 * (te(1:end-1) + te(2:end));
om_b_Hz = mean(abs(ec.om_body_Hz(t_mid >= 0.2)));
tau0 = 1300e-21;
w_max = 300 * 2 * pi;
tau_eff_Nm = tau0 * (1 - om_rel_Hz / 300);
P_in_W = tau_eff_Nm * (2 * pi * om_rel_Hz);

% Phase-average forces, dipole strength, and three-ray decay over the last 18 frames (~3 rotations)
idx_cyc = (nte - 17):nte;
n_cyc = numel(idx_cyc);
F_body_x_pN = zeros(n_cyc, 1);
F_bal_rel = zeros(n_cyc, 1);
A_dip_um3_s = zeros(n_cyc, 1);
l_eff_um = zeros(n_cyc, 1);

spec_fin = flowfield_state_data(re, pe, nte, 'history');
hydro_fin = flowfield_from_saved_state(spec_fin.Z, spec_fin.params, spec_fin.t_dimless, @(varargin) []);
X_cm_fin = hydro_fin.X_cm(:)';
Xb_fin = (hydro_fin.body_data.X - X_cm_fin) * L0_e;
Fb_fin = hydro_fin.body_data.fx(:) * F0_e;
x_bc_m = sum(Xb_fin(:, 1) .* Fb_fin) / sum(Fb_fin);
y0_fin = (hydro_fin.seg_data.y0 - X_cm_fin) * L0_e;
y1_fin = (hydro_fin.seg_data.y1 - X_cm_fin) * L0_e;
L_fin = hydro_fin.seg_data.L(:) * L0_e;
Fseg_x_fin = 0.5 * L_fin .* (hydro_fin.seg_data.f0(:, 1) + hydro_fin.seg_data.f1(:, 1)) * (F0_e / L0_e);
x_fc_m = sum(0.5 * (y0_fin(:, 1) + y1_fin(:, 1)) .* Fseg_x_fin) / sum(Fseg_x_fin);
x_dip_rel_m = 0.5 * (x_bc_m + x_fc_m);

% Elastic radial widening check (initial vs final)
spec_0 = flowfield_state_data(re, pe, 1, 'history');
g0 = reconstruct_geometry(spec_0.Z, spec_0.params);
gf = hydro_fin.geom;
Rb0 = quat_to_rotmat(g0.q);
Rbf = quat_to_rotmat(gf.q);
fl0_loc = (g0.X_all(pe.N_body + 1:end, :) - g0.X_cm(:)') * Rb0 * L0_e * 1e6;
flf_loc = (gf.X_all(pe.N_body + 1:end, :) - gf.X_cm(:)') * Rbf * L0_e * 1e6;
rmax0 = max(hypot(fl0_loc(:, 2), fl0_loc(:, 3)));
rmaxf = max(hypot(flf_loc(:, 2), flf_loc(:, 3)));
flag_rmax_pct = (rmaxf - rmax0) / rmax0 * 100;

r_um = logspace(log10(1.5), log10(80.0), 100)';
nr = numel(r_um);
u_plusX = zeros(nr, n_cyc);
u_minusX = zeros(nr, n_cyc);
u_eq_mag = zeros(nr, n_cyc);
um_to_L = 1 / (L0_e * 1e6);

for ic = 1:n_cyc
    spec = flowfield_state_data(re, pe, idx_cyc(ic), 'history');
    hydro = flowfield_from_saved_state(spec.Z, spec.params, spec.t_dimless, @(varargin) []);
    X_cm_dl = hydro.X_cm(:)';
    Xb_rel = (hydro.body_data.X - X_cm_dl) * L0_e;
    Fb_phys = [hydro.body_data.fx(:), hydro.body_data.fy(:), hydro.body_data.fz(:)] * F0_e;
    y0_rel = (hydro.seg_data.y0 - X_cm_dl) * L0_e;
    y1_rel = (hydro.seg_data.y1 - X_cm_dl) * L0_e;
    L_seg = hydro.seg_data.L(:) * L0_e;
    Fseg_phys = 0.5 * L_seg .* (hydro.seg_data.f0 + hydro.seg_data.f1) * (F0_e / L0_e);

    F_body_tot = sum(Fb_phys, 1);
    F_flag_tot = sum(Fseg_phys, 1);
    F_body_x_pN(ic) = F_body_tot(1) * 1e12;
    F_bal_rel(ic) = norm(F_body_tot + F_flag_tot) / norm(F_body_tot);

    M_ten = Xb_rel' * Fb_phys;
    f0_p = hydro.seg_data.f0 * (F0_e / L0_e);
    f1_p = hydro.seg_data.f1 * (F0_e / L0_e);
    M_ten = M_ten + (y0_rel .* L_seg)' * (f0_p / 3 + f1_p / 6) ...
                  + (y1_rel .* L_seg)' * (f0_p / 6 + f1_p / 3);
    S_ten = 0.5 * (M_ten + M_ten');
    P_ax_Nm = 0.5 * (2 * S_ten(1, 1) - S_ten(2, 2) - S_ten(3, 3));
    A_dip_um3_s(ic) = (P_ax_Nm / (8 * pi * mu_e)) * 1e18;
    l_eff_um(ic) = (P_ax_Nm * 1e18) / abs(F_body_x_pN(ic));

    X_dip_dl = X_cm_dl + [x_dip_rel_m / L0_e, 0, 0];
    u_px = eval_vel_direct(X_dip_dl + [ r_um, zeros(nr, 1), zeros(nr, 1)] * um_to_L, hydro);
    u_mx = eval_vel_direct(X_dip_dl + [-r_um, zeros(nr, 1), zeros(nr, 1)] * um_to_L, hydro);
    u_pz = eval_vel_direct(X_dip_dl + [zeros(nr, 1), zeros(nr, 1),  r_um] * um_to_L, hydro);
    u_mz = eval_vel_direct(X_dip_dl + [zeros(nr, 1), zeros(nr, 1), -r_um] * um_to_L, hydro);
    u_py = eval_vel_direct(X_dip_dl + [zeros(nr, 1),  r_um, zeros(nr, 1)] * um_to_L, hydro);
    u_my = eval_vel_direct(X_dip_dl + [zeros(nr, 1), -r_um, zeros(nr, 1)] * um_to_L, hydro);

    u_plusX(:, ic) = sqrt(sum(u_px.^2, 2));
    u_minusX(:, ic) = sqrt(sum(u_mx.^2, 2));
    u_eq_mag(:, ic) = 0.25 * (sqrt(sum(u_pz.^2, 2)) + sqrt(sum(u_mz.^2, 2)) + ...
                              sqrt(sum(u_py.^2, 2)) + sqrt(sum(u_my.^2, 2)));
end

R_bare_e = abs(pe.body_precomp.lin_sys_bare_loc);
A_body = 8 * pi * mu_e * L0_e * R_bare_e(1, 1);
D_body = 8 * pi * mu_e * L0_e^3 * R_bare_e(4, 4);
F_body_mean_pN = abs(mean(F_body_x_pN));
F_bare_drag_pN = A_body * U_fwd_m * 1e12;
eta_bare = (A_body * U_fwd_m^2) / P_in_W * 100;
eta_act = (F_body_mean_pN * 1e-12 * U_fwd_m) / P_in_W * 100;

% Same-geometry reduced-order models: Lighthill (1976) local RFT & Johnson (1980) non-local SBT
flg_tbl = readmatrix(fullfile(root, 'geometry', 'ecoli_flagellum_helix.csv'));
if max(abs(flg_tbl(:))) > 1e-3
    pts_f = flg_tbl(:, 1:3) * 1e-6;
else
    pts_f = flg_tbl(:, 1:3);
end
ds_vec = diff(pts_f, 1, 1);
ds_len = sqrt(sum(ds_vec.^2, 2));
t_hat = ds_vec ./ ds_len;
mid_f = 0.5 * (pts_f(1:end-1, :) + pts_f(2:end, :));
r_flg = 10e-9;
lam_h = 2.22e-6;

% 1) Lighthill (1976) local RFT
c_par_lh = 2 * pi * mu_e / log(0.18 * lam_h / r_flg);
c_perp_lh = 4 * pi * mu_e / (log(0.18 * lam_h / r_flg) + 0.5);
A_lh = 0; B_lh = 0; D_lh = 0;
for s = 1:numel(ds_len)
    tt = t_hat(s, :)';
    Cmat = c_par_lh * (tt * tt') + c_perp_lh * (eye(3) - tt * tt');
    f_U = Cmat * [1; 0; 0] * ds_len(s);
    f_W = Cmat * [0; -mid_f(s, 3); mid_f(s, 2)] * ds_len(s);
    A_lh = A_lh + f_U(1);
    B_lh = B_lh + f_W(1);
    D_lh = D_lh + (mid_f(s, 2) * f_W(3) - mid_f(s, 3) * f_W(2));
end
lh_vals = solve_uncoupled_swimmer(A_body, D_body, A_lh, B_lh, D_lh, tau0, w_max);

% 2) Johnson (1980) non-local SBT (uncoupled, rigid)
U_v = repmat([1, 0, 0], size(pts_f, 1), 1);
W_v = [zeros(size(pts_f, 1), 1), -pts_f(:, 3), pts_f(:, 2)];
[fU, ~] = slender_body_load(pts_f, U_v, r_flg);
[fW, tW] = slender_body_load(pts_f, W_v, r_flg);
sbt_vals = solve_uncoupled_swimmer(A_body, D_body, mu_e * fU(1), mu_e * fW(1), mu_e * tW(1), tau0, w_max);

dec = struct();
dec.r_um = r_um;
dec.x_dip_rel_um = x_dip_rel_m * 1e6;
dec.x_bc_um = x_bc_m * 1e6;
dec.x_fc_um = x_fc_m * 1e6;
dec.u_plusX_um_s = mean(u_plusX, 2);
dec.u_minusX_um_s = mean(u_minusX, 2);
dec.u_eq_um_s = mean(u_eq_mag, 2);
dec.A_dip_um3_s = mean(A_dip_um3_s);
dec.A_dip_std = std(A_dip_um3_s);
dec.F_body_pN = F_body_mean_pN;
dec.F_bare_drag_pN = F_bare_drag_pN;
dec.F_bal_rel_max = max(F_bal_rel);
dec.l_eff_um = mean(l_eff_um);
dec.eta_bare_pct = eta_bare;
dec.eta_act_pct = eta_act;
dec.U_fwd_um_s = U_fwd_um;
dec.f_rel_Hz = om_rel_Hz;
dec.f_body_Hz = om_b_Hz;
dec.tau_eff_pN_nm = tau_eff_Nm * 1e21;
dec.flag_rmax_change_pct = flag_rmax_pct;
dec.A_body_Ns_m = A_body;
dec.D_body_Nms_rad = D_body;
% Metric order: [eta_swim_pct, U_fwd_um_s, F_pN, f_body_Hz, f_rel_Hz]
dec.lh_vals = lh_vals;
dec.sbt_vals = sbt_vals;

fprintf('E. coli dipole: A = %.2f um^3/s, x_dip = %+.2f um, F_body = %.3f pN, force-bal <= %.2e\n', ...
    dec.A_dip_um3_s, dec.x_dip_rel_um, dec.F_body_pN, dec.F_bal_rel_max);
fprintf('  Lighthill RFT: eta=%.2f%%, U=%.2f um/s, F=%.3f pN, f_b=%.2f Hz, f_rel=%.2f Hz\n', lh_vals);
fprintf('  Johnson SBT  : eta=%.2f%%, U=%.2f um/s, F=%.3f pN, f_b=%.2f Hz, f_rel=%.2f Hz\n', sbt_vals);
end


function vals = solve_uncoupled_swimmer(A_b, D_b, A_f, B_f, D_f, tau0, w_max)
%SOLVE_UNCOUPLED_SWIMMER  Steady force/torque-free propulsion on the linear motor curve
D_eff = D_f - B_f^2 / (A_b + A_f);
om_f = tau0 / (D_eff + (tau0 / w_max) * (1 + D_eff / D_b));
om_b = (D_eff / D_b) * om_f;
om_rel = om_f + om_b;
U = abs(B_f) / (A_b + A_f) * om_f;
tau = D_eff * om_f;
F = A_b * U;
eta_pct = (F * U) / (tau * om_rel) * 100;
vals = [eta_pct, U * 1e6, F * 1e12, om_b / (2 * pi), om_rel / (2 * pi)];
end


function cyano_rft_shielding_record(root, out_dir)
%CYANO_RFT_SHIELDING_RECORD  Additive bare-capsule + Cox (1970) RFT contrast for Section 6.1
arr_csv = fullfile(root, 'output', 'paper', 'results', 'sed_arrangement_length.csv');
if ~isfile(arr_csv)
    fprintf('Skipping cyano_rft_shielding.csv (missing %s).\n', arr_csv);
    return;
end
arr_tbl = readtable(arr_csv);
a_cap = 1.25e-6;
b_cap = 0.40e-6;
r_pil = 3.0e-9;
mu = 1.0e-3;
rho_b = 1180.0;
rho_f = 998.232;
g_acc = 9.80665;

V_cap = (4 / 3) * pi * b_cap^3 + pi * b_cap^2 * (2 * (a_cap - b_cap));
F_grav = (rho_b - rho_f) * V_cap * g_acc;
row_none = arr_tbl(strcmp(arr_tbl.arrangement, 'none'), :);
V_bare = row_none.V_sink_um_s(1);

[Cap_str, ~] = capsule_body_building(300, b_cap, a_cap);
L_0 = a_cap;
body_dl = [Cap_str.rxB(:), Cap_str.ryB(:), Cap_str.rzB(:)] / L_0;
D_pair = pdist2(body_dl, body_dl);
D_pair(D_pair == 0) = inf;
h_mean = mean(min(D_pair, [], 2));
bp = build_body_precomp(body_dl.', h_mean / 2.6667);
R_bare_dl = abs(bp.lin_sys_bare_loc);
gam_b_par = 8 * pi * mu * L_0 * R_bare_dl(1, 1);
gam_b_perp = 8 * pi * mu * L_0 * R_bare_dl(3, 3);

arr_defs = { ...
    'mono',  {[-1, 0, 0]}; ...
    'amphi', {[-1, 0, 0], [1, 0, 0]}; ...
    'lat2',  {[0, 1, 0], [0, -1, 0]}; ...
    'lat4',  {[0, 1, 0], [0, 0, -1], [0, -1, 0], [0, 0, 1]}; ...
    'hemi4', {[0, 1, 0], [0, -1, 0], [0, 0, -1], [0, 0, 1]}};

rows = cell(0, 6);
for i = 1:size(arr_defs, 1)
    nm = arr_defs{i, 1};
    dirs = arr_defs{i, 2};
    sub = arr_tbl(strcmp(arr_tbl.arrangement, nm), :);
    for j = 1:height(sub)
        L_um = sub.length_um(j);
        L_m = L_um * 1e-6;
        V_sim = sub.V_sink_um_s(j);
        ratio_sim = sub.V_over_no_filament(j);
        alpha = sub.tilt_end_rad(j);
        c_par = 2 * pi * mu * L_m / (log(2 * L_m / r_pil) - 1.5);
        c_perp = 4 * pi * mu * L_m / (log(2 * L_m / r_pil) - 0.5);
        e_g = [sin(alpha), 0, cos(alpha)];
        R_tot = diag([gam_b_par, gam_b_perp, gam_b_perp]);
        for k = 1:numel(dirs)
            t_vec = dirs{k}(:);
            R_tot = R_tot + c_par * (t_vec * t_vec') + c_perp * (eye(3) - t_vec * t_vec');
        end
        V_rft_um = (e_g * (R_tot \ e_g')) * F_grav * 1e6;
        ratio_rft = V_rft_um / V_bare;
        rel_diff_pct = (ratio_rft - ratio_sim) / ratio_sim * 100;
        rows(end + 1, :) = {nm, L_um, V_sim, V_rft_um, ratio_sim, rel_diff_pct}; %#ok<AGROW>
    end
end
T = cell2table(rows, 'VariableNames', ...
    {'arrangement', 'length_um', 'V_bacehd_um_s', 'V_rft_um_s', 'V_over_bare', 'rft_rel_diff_pct'});
csv_path = fullfile(out_dir, 'cyano_rft_shielding.csv');
writetable(T, csv_path);
fprintf('Saved %s (%d rows)\n', csv_path, height(T));
end


function u_um = eval_vel_direct(X_eval, hydro)
%EVAL_VEL_DIRECT  Exact CPU RSM+RSS+Rotlet velocity evaluation matching flowfield_grid_velocity.m
cm_row = hydro.X_cm(:).';
X_ev_rel = X_eval - cm_row;
X_b_rel = hydro.body_data.X - cm_row;
bf_mat = [hydro.body_data.fx(:), hydro.body_data.fy(:), hydro.body_data.fz(:)];
e2_b = hydro.body_data.e2;

x1 = X_ev_rel(:, 1); x2 = X_ev_rel(:, 2); x3 = X_ev_rel(:, 3);
rx = x1 - X_b_rel(:, 1).';
ry = x2 - X_b_rel(:, 2).';
rz = x3 - X_b_rel(:, 3).';
r2 = rx.^2 + ry.^2 + rz.^2;
inv_R = 1 ./ sqrt(r2 + e2_b);
H2 = inv_R.^3;
H1 = (r2 + 2 * e2_b) .* H2;
H2_rd = H2 .* (rx .* bf_mat(:, 1).' + ry .* bf_mat(:, 2).' + rz .* bf_mat(:, 3).');
u_c = H1 * bf_mat + X_ev_rel .* sum(H2_rd, 2) - H2_rd * X_b_rel;

sd = hydro.seg_data;
if sd.active
    e2_p = sd.e2;
    L_r = sd.L.'; L2_r = sd.L2.';
    inv_L2 = 1 ./ L2_r; inv3L2 = inv_L2 / 3;
    v_mat = sd.v;
    v1_r = v_mat(:, 1).'; v2_r = v_mat(:, 2).'; v3_r = v_mat(:, 3).';
    y0_rel = sd.y0 - cm_row;
    f0_mat = sd.f0; f1_mat = sd.f1;
    x01 = x1 - y0_rel(:, 1).'; x02 = x2 - y0_rel(:, 2).'; x03 = x3 - y0_rel(:, 3).';
    r0_sq = x01.^2 + x02.^2 + x03.^2;
    x11 = x01 + v1_r; x12 = x02 + v2_r; x13 = x03 + v3_r;
    r1_sq = x11.^2 + x12.^2 + x13.^2;
    R0 = sqrt(r0_sq + e2_p); R1 = sqrt(r1_sq + e2_p);
    inv_R0 = 1 ./ R0; inv_R1 = 1 ./ R1;
    d0 = x01 .* v1_r + x02 .* v2_r + x03 .* v3_r;
    cx = x02 .* v3_r - x03 .* v2_r;
    cy = x03 .* v1_r - x01 .* v3_r;
    cz = x01 .* v2_r - x02 .* v1_r;
    d_sq = cx.^2 + cy.^2 + cz.^2 + e2_p .* L2_r;
    d0_L2 = d0 .* inv_L2;
    [T0m1, T0m3, T0m5, ~] = segment_T0_integrals(R0, R1, d0, L_r, L2_r, d_sq);
    T1m1 = (R1 - R0) .* inv_L2 - d0_L2 .* T0m1;
    T1m3 = (inv_R0 - inv_R1) .* inv_L2 - d0_L2 .* T0m3;
    neg_inv_R1_L2 = -inv_R1 .* inv_L2;
    T2m3 = neg_inv_R1_L2 + T0m1 .* inv_L2 - d0_L2 .* T1m3;
    T3m3 = neg_inv_R1_L2 + 2 * T1m1 .* inv_L2 - d0_L2 .* T2m3;
    ci2 = L_r .* (T1m1 + e2_p * T1m3); c12 = L_r .* T1m3; c22 = L_r .* T2m3; c32 = L_r .* T3m3;
    ci1 = L_r .* (T0m1 + e2_p * T0m3) - ci2; c11 = L_r .* T0m3 - c12; c21 = c12 - c22; c31 = c22 - c32;
    f0x = f0_mat(:, 1).'; f0y = f0_mat(:, 2).'; f0z = f0_mat(:, 3).';
    f1x = f1_mat(:, 1).'; f1y = f1_mat(:, 2).'; f1z = f1_mat(:, 3).';
    v_dot_f0 = v1_r .* f0x + v2_r .* f0y + v3_r .* f0z;
    v_dot_f1 = v1_r .* f1x + v2_r .* f1y + v3_r .* f1z;
    x0_f0 = x01 .* f0x + x02 .* f0y + x03 .* f0z;
    x0_f1 = x01 .* f1x + x02 .* f1y + x03 .* f1z;
    a_x0 = (c11 .* x0_f0 + c21 .* v_dot_f0) + (c12 .* x0_f1 + c22 .* v_dot_f1);
    a_v = (c21 .* x0_f0 + c31 .* v_dot_f0) + (c22 .* x0_f1 + c32 .* v_dot_f1);
    u_c = u_c + ci1 * f0_mat + ci2 * f1_mat + X_ev_rel .* sum(a_x0, 2) - a_x0 * y0_rel + a_v * v_mat;
    if sd.has_rotlet
        tx = sd.tau_x(:); ty = sd.tau_y(:); tz = sd.tau_z(:);
        tau_mat = [tx, ty, tz];
        t_cross_y0 = [y0_rel(:, 3) .* ty - y0_rel(:, 2) .* tz, ...
                      y0_rel(:, 1) .* tz - y0_rel(:, 3) .* tx, ...
                      y0_rel(:, 2) .* tx - y0_rel(:, 1) .* ty];
        t_cross_v = [v_mat(:, 3) .* ty - v_mat(:, 2) .* tz, ...
                     v_mat(:, 1) .* tz - v_mat(:, 3) .* tx, ...
                     v_mat(:, 2) .* tx - v_mat(:, 1) .* ty];
        T1m5 = (inv_R0.^3 - inv_R1.^3) .* inv3L2 - d0_L2 .* T0m5;
        Lca = L_r .* (2 * T0m3 + 3 * e2_p * T0m5);
        Lcb = L_r .* (2 * T1m3 + 3 * e2_p * T1m5);
        T_ca = Lca * tau_mat;
        u_rot_x = [x3 .* T_ca(:, 2) - x2 .* T_ca(:, 3), ...
                   x1 .* T_ca(:, 3) - x3 .* T_ca(:, 1), ...
                   x2 .* T_ca(:, 1) - x1 .* T_ca(:, 2)];
        u_c = u_c + 0.5 * (u_rot_x - Lca * t_cross_y0 + Lcb * t_cross_v);
    end
end
u_um = u_c * hydro.um_s_factor;
end
