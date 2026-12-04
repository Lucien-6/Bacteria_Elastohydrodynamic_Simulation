function [ec, ch] = paper_export_app_plotdata()
%PAPER_EXPORT_APP_PLOTDATA  Plot record of Figs. 12 and 13 and Supplementary Fig. S7
%
%  Description:
%    Writes output/cpc_checks/app_ecoli_chlamy_plotdata.mat with two structs
%    that post_processing/plot_cpc_paper_figures.py reads:
%
%      ec  E. coli swimmer (output/Ecoli-Single-Polar-Flagellum): trajectory,
%          body and relative rotor rates, and the final-frame XZ flow window
%          (0.05 um grid, X in [-16, 8] um and Z in [-7, 7] um about the
%          centre of mass, streamlines up to four domain diagonals long)
%      ch  Chlamydomonas superhelix (output/Chlamy-3D-Helix-2s): trajectory,
%          eight body-frame flagellar snapshots over one beat after t = 0.5 s,
%          tip orbits and the swim_analysis summary
%
%    Both runs must exist (paper_run_ecoli; chlamy_run_preset('HELIX3D_2S')).
%
%  Syntax:
%    paper_export_app_plotdata
%    [ec, ch] = paper_export_app_plotdata
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
old_dir = cd(root);
restore_dir = onCleanup(@() cd(old_dir));
addpath(root);
addpath(genpath(fullfile(root, 'src')));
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
