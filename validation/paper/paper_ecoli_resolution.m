function T = paper_ecoli_resolution(varargin)
%PAPER_ECOLI_RESOLUTION  Segment-density check of the E. coli swimmer (Section 6.3)
%
%  Description:
%    Runs configs/config_ecoli_single_flagellum.json headless for
%    T_obs = 0.4 s at several flagellar segment densities and reports the
%    forward speed U_fwd and the rotor frequency f_rel relative to the body,
%    both averaged over t >= 0.2 s as in paper_export_app_plotdata.  The
%    production run uses 5 segments/um (about 13 segments per helical turn).
%    Each run is stored in output/paper/ecoli_resolution/seg<NN>/ and reused
%    unless 'Force' is true; the table goes to
%    output/paper/results/ecoli_resolution.csv with the differences to the
%    finest density.
%
%  Syntax:
%    T = paper_ecoli_resolution
%    T = paper_ecoli_resolution('SegPerUm', [5 10 20], 'TObs', 0.4, 'Force', false)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04

ip = inputParser;
addParameter(ip, 'SegPerUm', [5 10 20]);
addParameter(ip, 'TObs', 0.4);
addParameter(ip, 'Force', false);
parse(ip, varargin{:});

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
old_dir = cd(root);
restore_dir = onCleanup(@() cd(old_dir));
addpath(root);
addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'validation', 'paper'));

rows = {};
for s = ip.Results.SegPerUm(:).'
    case_name = sprintf('paper/ecoli_resolution/seg%02d', s);
    run_dir = fullfile(root, 'output', case_name);
    mat_file = fullfile(run_dir, 'simulation_results.mat');
    wall_s = NaN;
    if ip.Results.Force || ~is_complete(mat_file)
        if isfolder(run_dir), rmdir(run_dir, 's'); end
        cfg = load_sim_config(fullfile(root, 'configs', 'config_ecoli_single_flagellum.json'));
        cfg.case_name          = case_name;
        cfg.seg_per_um         = s;
        cfg.T_obs              = ip.Results.TObs;
        cfg.preview_initial    = false;
        cfg.generate_animation = false;
        cfg.compute_flowfield  = false;
        cfg.auto_confirm       = true;
        cfg.silent             = true;
        t0 = tic;
        run_simulation(cfg);
        wall_s = toc(t0);
    end
    S = load(mat_file, 'results', 'params');
    [U_fwd, f_rel, f_body] = swimmer_rates(S.results, S.params);
    n_seg = S.params.N_segments(1);
    fprintf('  %2d segments/um (N_seg = %d): U_fwd = %.4f um/s | f_rel = %.3f Hz | |Omega_b|/2pi = %.3f Hz\n', ...
        s, n_seg, U_fwd, f_rel, f_body);
    rows{end + 1} = table(s, n_seg, n_seg / helical_turns(S.params), 7 + 3 * n_seg, U_fwd, f_rel, f_body, wall_s, ...
        'VariableNames', {'seg_per_um', 'N_seg', 'seg_per_turn', 'n_ode', 'U_fwd_um_s', 'f_rel_Hz', ...
        'f_body_Hz', 'wall_s'}); %#ok<AGROW>
end
T = vertcat(rows{:});
[~, i_fine] = max(T.seg_per_um);
T.U_rel_to_finest = T.U_fwd_um_s / T.U_fwd_um_s(i_fine) - 1;
T.f_rel_rel_to_finest = T.f_rel_Hz / T.f_rel_Hz(i_fine) - 1;
od = fullfile(root, 'output', 'paper', 'results');
if ~isfolder(od), mkdir(od); end
writetable(T, fullfile(od, 'ecoli_resolution.csv'));
disp(T);
end


function ok = is_complete(mat_file)
ok = false;
if isfile(mat_file)
    S = load(mat_file, 'results');
    ok = isfield(S, 'results') && isfield(S.results, 'completed') && S.results.completed;
end
end


function [U_fwd, f_rel, f_body] = swimmer_rates(re, p_saved)
%SWIMMER_RATES  Steady forward speed and rotor / body rotation rates over t >= 0.2 s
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
om_rel = gradient(unwrap(chi), te) / (2 * pi);
steady = te >= 0.2;
U_fwd = mean(re.V_cm_um(1, steady));
f_rel = mean(om_rel(steady));
t_mid = 0.5 * (te(1:end - 1) + te(2:end));
f_body = mean(abs(om_b(t_mid >= 0.2)));
end


function n = helical_turns(p)
%HELICAL_TURNS  Contour length of the flagellum in helical turns (pitch 2.22 um, diameter 0.41 um)
L_um = p.ell(1) * p.scales.L_0 * 1e6;
turn_um = hypot(2.22, pi * 0.41);
n = L_um / turn_um;
end
