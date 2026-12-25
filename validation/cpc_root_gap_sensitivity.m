function summary = cpc_root_gap_sensitivity(varargin)
%CPC_ROOT_GAP_SENSITIVITY  Separate the root gap from the body mesh
%
%  Description:
%    The default gap is
%        dis = root_gap_factor * (eps_body + eps_pili) * L_0,
%    with default factor 0.5.  eps_body shrinks when N_body grows, so the
%    adaptive gap shrinks with the mesh.  This audit measures that mix on
%    the publication capsule (60 deg, 10 segments/um):
%
%      * one 3 um filament, site 2, N_body in {200, 300, 400, 600, 800, 1000},
%        once with the adaptive gap at factor 0.5 and once with the physical
%        gap frozen at the N_body = 300 value
%      * the same filament and the four-filament sites 2, 4, 8, 10, at
%        N_body = 300, for root_gap_factor = 0.1:0.2:0.9
%
%    Speeds are the steady resistance solve under gravity, not a long
%    sedimentation.  Part 'chlamy' integrates the 3-beat HELIX3D gait at
%    each factor and records U_fwd and spin after one discarded beat.
%    Those runs use the current first-order clamped root.
%
%  Syntax:
%    summary = cpc_root_gap_sensitivity()
%    summary = cpc_root_gap_sensitivity('Part', 'resistance')
%    summary = cpc_root_gap_sensitivity('Part', 'chlamy')
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-18
%  Updated: 2026-12-19 — current gap formula; factor sweep 0.1:0.2:0.9.

ip = inputParser;
addParameter(ip, 'Part', 'all', @(s) ismember(lower(char(s)), {'all', 'resistance', 'chlamy'}));
addParameter(ip, 'OutDir', '');
parse(ip, varargin{:});

proj = fileparts(fileparts(mfilename('fullpath')));
addpath(proj);
addpath(genpath(fullfile(proj, 'src')));
addpath(fullfile(proj, 'chlamydomonas'));
addpath(fullfile(proj, 'chlamydomonas', 'core'));
outdir = ip.Results.OutDir;
if isempty(outdir)
    outdir = fullfile(proj, 'output', 'root_gap');
end
if ~isfolder(outdir)
    mkdir(outdir);
end

part = lower(char(ip.Results.Part));
summary = struct();
if any(strcmp(part, {'all', 'resistance'}))
    summary.resistance = run_resistance(outdir);
end
if any(strcmp(part, {'all', 'chlamy'}))
    summary.chlamy = run_chlamy(proj, outdir);
end
end


function T = run_resistance(outdir)
N_list = [200 300 400 600 800 1000];
factors = 0.1:0.2:0.9;
factor_default = 0.5;
rows = {};

p_default = filament_params(300, factor_default, 2);
p_plain = filament_params(300, [], 2);
if abs(p_plain.dim.dis - p_default.dim.dis) > 0
    error('cpc_root_gap_sensitivity:DefaultGap', ...
        'Omitting root_gap_factor changed the default gap.');
end
dis_freeze = p_default.dim.dis;
fprintf('[GAP] frozen dis = %.2f nm (N_body = 300, factor %.1f)\n', ...
    dis_freeze * 1e9, factor_default);

for N = N_list
    rows{end + 1} = one_row('one', 'adaptive', N, factor_default); %#ok<AGROW>
    rows{end + 1} = one_row('one', 'frozen', N, frozen_factor(N, dis_freeze, 2)); %#ok<AGROW>
end
for f = factors
    rows{end + 1} = one_row('one', 'factor', 300, f); %#ok<AGROW>
    rows{end + 1} = one_row('hemi4', 'factor', 300, f); %#ok<AGROW>
end
T = vertcat(rows{:});
ref = T(T.arrangement == "one" & T.series == "frozen" & T.N_body == 1000, :);
T.V_over_frozen_fine = T.V_sink_um_s / ref.V_sink_um_s;
writetable(T, fullfile(outdir, 'root_gap_resistance.csv'));
print_resistance(T, factor_default);
end


function factor = frozen_factor(N, dis_freeze, sites)
%FROZEN_FACTOR  Factor that keeps the physical gap equal to dis_freeze.
p = filament_params(N, 0.5, sites);
scale = (p.eps_body + p.epsilon) * p.scales.L_0;
factor = dis_freeze / scale;
end


function row = one_row(arrangement, series, N, factor)
t0 = tic;
p = filament_params(N, factor, sites_of(arrangement));
[Z, p] = initial_state(p);
lin_sys = build_coupled_lin_sys(Z, p);
rhs = zeros(size(lin_sys, 1), 1);
rhs(1:3) = -p.Eg * p.g_hat(:);
zd = lin_sys \ rhs;
V = zd(1:3) * p.scales.U_0;
wall_s = toc(t0);
row = table(string(arrangement), string(series), N, factor, ...
    p.dim.dis * 1e9, p.eps_body * p.scales.L_0 * 1e9, ...
    p.epsilon * p.scales.L_0 * 1e9, -V(3) * 1e6, rcond(lin_sys), wall_s, ...
    'VariableNames', {'arrangement', 'series', 'N_body', 'root_gap_factor', ...
    'dis_nm', 'eps_body_nm', 'eps_pili_nm', 'V_sink_um_s', 'rcond', 'wall_s'});
fprintf('[GAP] %-5s %-9s N=%4d f=%.3f dis=%6.1f nm  V=%8.4f um/s  rcond=%.2e  (%.1f s)\n', ...
    arrangement, series, N, factor, row.dis_nm, row.V_sink_um_s, row.rcond, wall_s);
end


function print_resistance(T, factor_default)
one_ad = T(T.arrangement == "one" & T.series == "adaptive", :);
one_fr = T(T.arrangement == "one" & T.series == "frozen", :);
dV = one_ad.V_sink_um_s - one_fr.V_sink_um_s;
fprintf('[GAP] one-filament adaptive minus frozen, max |dV| = %.4f um/s (%.3f%%)\n', ...
    max(abs(dV)), 100 * max(abs(dV ./ one_fr.V_sink_um_s)));
for arr = ["one", "hemi4"]
    sub = T(T.arrangement == arr & T.series == "factor", :);
    base = sub(abs(sub.root_gap_factor - factor_default) < 1e-12, :);
    rel = sub.V_sink_um_s / base.V_sink_um_s - 1;
    fprintf('[GAP] %s factor sweep vs %.1f: max |dV/V| = %.3f%%\n', ...
        arr, factor_default, 100 * max(abs(rel)));
end
end


function sites = sites_of(arrangement)
if strcmp(arrangement, 'one')
    sites = 2;
else
    sites = [2 4 8 10];
end
end


function p = filament_params(N, factor, sites)
args = filament_args(N, factor, sites);
p = init_coupled_params(args{:});
end


function args = filament_args(N, factor, sites)
pili = struct('type', {}, 'length_um', {}, 'site', {});
for q = 1:numel(sites)
    pili(q).type = 'linear';
    pili(q).length_um = 3;
    pili(q).site = sites(q);
end
[matrix, ext] = parse_pili_config(pili);
args = {'N_body', N, 'minor_axis', 0.4e-6, 'major_axis', 1.25e-6, ...
    'alpha_0', pi / 3, 'mu', 1e-3, 'E', 3.279e8, 'r_pili', 3e-9, ...
    'hydro_radius_factor', sqrt(2), ...
    'sigma', 0.2, 'rho_bac', 1180, 'rho_fluid', 998.232, ...
    'seg_per_um', 10, 'Pili_Matrix', matrix, ...
    'root_coupling', {ext.root_coupling}, ...
    'motor_torque', {ext.motor_torque}, ...
    'active_moment', {ext.active_moment}, ...
    'intrinsic_curvature', {ext.intrinsic_curvature}, ...
    'logf', @(varargin) []};
if ~isempty(factor)
    args = [args, {'root_gap_factor', factor}];
end
end


function [Z, p] = initial_state(p)
nolog = @(varargin) [];
Z = init_coupled_state(p, nolog);
[Z, p] = adaptive_basis_check(Z, p);
end


function T = run_chlamy(proj, outdir)
S_fit = load(fullfile(proj, 'chlamydomonas', 'data', 'fit_1p00A.mat'), 'fit');
tab_base = S_fit.fit;
tab_3d = chlamy_make_perp_envelope(tab_base, struct( ...
    'r_perp', 0.25, 'r_perp2', 0.05, 's_w', 0.20, ...
    'delta_perp', pi / 2, 'delta_perp2', pi / 2, 'quiet', true));
factors = 0.1:0.2:0.9;
factor_default = 0.5;
cfg_file = fullfile(proj, 'configs', 'config_chlamy_biflagellate_gz.json');
rows = cell(numel(factors), 1);
for j = 1:numel(factors)
    f = factors(j);
    tag = sprintf('f%03d', round(100 * f));
    case_name = ['root-gap-chlamy-' tag];
    saved = fullfile(proj, 'output', case_name, 'simulation_results.mat');
    fprintf('[GAP] Chlamy HELIX3D factor %.2f, 3 beats\n', f);
    t0 = tic;
    reuse = false;
    if isfile(saved)
        loaded = load(saved, 'results', 'params');
        if isfield(loaded.params, 'root_gap_factor') && ...
                abs(loaded.params.root_gap_factor - f) < 1e-12
            res = loaded.results;
            params = loaded.params;
            reuse = true;
            fprintf('[GAP]   reusing %s\n', saved);
        end
    end
    if ~reuse
        ov = struct('case_name', case_name, ...
            'moment_table', tab_3d, 'tilt_deg', [17, 17], 'perp_sign', [1, -1], ...
            'drive_amp', [1, 0.95], 'drive_amp_perp', [1, 1], ...
            'T_obs', 3 / tab_base.f_Hz, 'rel_tol', 1e-4, 'abs_tol', 1e-4, ...
            'root_gap_factor', f, 'silent', true);
        [res, params, ~] = chlamy_run_case(cfg_file, ov);
    end
    an = chlamy_swim_analysis(res, struct('f_Hz', tab_base.f_Hz, 'n_skip', 1));
    wall_s = ode_wall_seconds(fullfile(proj, 'output', case_name, 'simulation.log'));
    if ~isfinite(wall_s)
        wall_s = toc(t0);
    end
    rows{j} = table(f, params.dim.dis * 1e9, an.U_fwd_um_s, an.spin_Hz, wall_s, ...
        'VariableNames', {'root_gap_factor', 'dis_nm', 'U_fwd_um_s', 'spin_Hz', 'wall_s'});
    fprintf('[GAP]   dis=%.1f nm  U_fwd=%.3f um/s  spin=%.4f Hz  (%.1f s)\n', ...
        rows{j}.dis_nm, rows{j}.U_fwd_um_s, rows{j}.spin_Hz, wall_s);
end
T = vertcat(rows{:});
base = T(abs(T.root_gap_factor - factor_default) < 1e-12, :);
T.U_rel = T.U_fwd_um_s / base.U_fwd_um_s - 1;
T.spin_rel = T.spin_Hz / base.spin_Hz - 1;
writetable(T, fullfile(outdir, 'root_gap_chlamy.csv'));
fprintf('[GAP] Chlamy vs factor %.1f: max |dU/U| = %.3f%%, max |d spin/spin| = %.3f%%\n', ...
    factor_default, 100 * max(abs(T.U_rel)), 100 * max(abs(T.spin_rel)));
end


function wall_s = ode_wall_seconds(log_path)
%ODE_WALL_SECONDS  Parse the ODE wall time from a simulation log
wall_s = NaN;
if ~isfile(log_path)
    return;
end
txt = fileread(log_path);
tok = regexp(txt, '\[ODE\] Total wall time\s*:\s*([^\r\n]+)', 'tokens');
if isempty(tok)
    return;
end
raw = strtrim(tok{end}{1});
wall_s = 0;
min_tok = regexp(raw, '(\d+(?:\.\d+)?)\s*min', 'tokens', 'once');
sec_tok = regexp(raw, '(\d+(?:\.\d+)?)\s*s', 'tokens', 'once');
if ~isempty(min_tok)
    wall_s = wall_s + str2double(min_tok{1}) * 60;
end
if ~isempty(sec_tok)
    wall_s = wall_s + str2double(sec_tok{1});
end
if isempty(min_tok) && isempty(sec_tok)
    wall_s = NaN;
end
end
