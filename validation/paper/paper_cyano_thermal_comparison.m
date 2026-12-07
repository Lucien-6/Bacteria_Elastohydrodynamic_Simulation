function T = paper_cyano_thermal_comparison(varargin)
%PAPER_CYANO_THERMAL_COMPARISON  Data of Fig. 11(d): deterministic, Tier-1 and Tier-2 settling
%
%  Description:
%    Builds output/cpc_checks/cyano_thermal_sed_comparison.csv from three runs
%    of the capsule with four asymmetric 3 um pili (sites 2, 4, 8, 10) that
%    settle from alpha_0 = 0 at 293.15 K:
%
%      deterministic  output/paper/SED/SED-orient-hemi4-a00 (paper suite),
%                     samples with t <= 10 s
%      tier1_body     output/FourPili-Thermal-Body-10s: body-only Brownian
%                     forcing, dt = dt_B = 50 ms (integrated here, ~9 min)
%      tier2_full     output/FourPili-Thermal-Full: paper_run_compare_thermal
%                     ('full'), dt = 1 ms, dt_B = 2 ms, every 50th sample
%
%    Columns: mode, t_s, Z_um, tilt_deg, chord_mean, chord_min, where the
%    chord is the end-to-end distance of a pilus over its contour length,
%    averaged over and minimised over the four pili.
%
%    output/cpc_checks/cyano_tier1_dtB_sensitivity.csv compares the Tier-1
%    chord statistics at dt_B = 50 ms with a second body-only run at
%    dt_B = 10 ms (output/FourPili-Thermal-Body-10s-dtB10ms, same output step
%    of 50 ms and body seed; integrated here on first use).
%
%    output/cpc_checks/cyano_thermal_energy_summary.csv holds the statistics
%    of the Tier-2 run quoted in Section 6.1 and Fig. 11(d), from every saved
%    sample: the energy of the thermal modes (sum of a_j^2 / 2 in kT, mean
%    over t >= TEquil with the standard error of 1 s block means, longer than
%    the slowest thermal relaxation time; equipartition n / 2), the total bending energy of the
%    pili (same window), the largest twist energy, and the chord mean and
%    minimum at the 50 ms sampling of the figure and at full resolution.
%
%  Syntax:
%    T = paper_cyano_thermal_comparison
%    T = paper_cyano_thermal_comparison('Force', true)   % re-run the Tier-1 case
%    T = paper_cyano_thermal_comparison('TEquil', 2)     % start of the energy average [s]
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04
%  Updated: 2026-12-04 — Tier-2 run at dt_B = 2 ms; energy and chord summary.
%  Updated: 2026-12-05 — Tier-1 chord statistics at dt_B = 10 ms.

ip = inputParser;
addParameter(ip, 'Force', false);
addParameter(ip, 'TEquil', 2.0);
parse(ip, varargin{:});

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
old_dir = cd(root);
restore_dir = onCleanup(@() cd(old_dir));
addpath(root);
addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'validation', 'paper'));

det_mat  = fullfile(root, 'output', 'paper', 'SED', 'SED-orient-hemi4-a00', 'simulation_results.mat');
full_mat = fullfile(root, 'output', 'FourPili-Thermal-Full', 'simulation_results.mat');
body_dir = fullfile(root, 'output', 'FourPili-Thermal-Body-10s');
if ~isfile(det_mat)
    error('paper_cyano_thermal_comparison:MissingDeterministic', ...
        'Missing %s; run the paper suite (paper_run_stages, stage tier1_det) first.', det_mat);
end
if ~isfile(full_mat)
    error('paper_cyano_thermal_comparison:MissingTier2', ...
        'Missing %s; run paper_run_compare_thermal(''full'', 10) first.', full_mat);
end

if paper_prepare_case(body_dir, ip.Results.Force)
    t0 = tic;
    [res_b, p_b, out_b] = run_simulation(tier1_config());
    fprintf('Tier-1 10 s completed in %.1f s -> %s\n', toc(t0), out_b);
else
    Sb = load(fullfile(body_dir, 'simulation_results.mat'), 'results', 'params');
    res_b = Sb.results;
    p_b = Sb.params;
end

S_det  = load(det_mat, 'results', 'params');
S_full = load(full_mat, 'results', 'params');
get_chords = @(r, p) arrayfun(@(k) squeeze(sqrt(sum((r.X_pili_um{k}(end, :, :) ...
    - r.X_pili_um{k}(1, :, :)).^2, 2)))' ./ (p.ell(k) * p.scales.L_0 * 1e6), 1:4, ...
    'UniformOutput', false);

idx_f = 1:50:numel(S_full.results.t);
cf = cell2mat(get_chords(S_full.results, S_full.params)');
cf = cf(:, idx_f);
cb = cell2mat(get_chords(res_b, p_b)');
mask_d = S_det.results.t <= 10.0 + 1e-9;
cd_all = cell2mat(get_chords(S_det.results, S_det.params)');
cd_all = cd_all(:, mask_d);

vars = {'mode', 't_s', 'Z_um', 'tilt_deg', 'chord_mean', 'chord_min'};
T_full = table(repmat("tier2_full", numel(idx_f), 1), S_full.results.t(idx_f)', ...
    S_full.results.X_cm_um(3, idx_f)', rad2deg(S_full.results.tilt_angle(idx_f))', ...
    mean(cf, 1)', min(cf, [], 1)', 'VariableNames', vars);
T_body = table(repmat("tier1_body", numel(res_b.t), 1), res_b.t', ...
    res_b.X_cm_um(3, :)', rad2deg(res_b.tilt_angle)', ...
    mean(cb, 1)', min(cb, [], 1)', 'VariableNames', vars);
T_det = table(repmat("deterministic", sum(mask_d), 1), S_det.results.t(mask_d)', ...
    S_det.results.X_cm_um(3, mask_d)', rad2deg(S_det.results.tilt_angle(mask_d))', ...
    mean(cd_all, 1)', min(cd_all, [], 1)', 'VariableNames', vars);
T = [T_det; T_body; T_full];

out_dir = fullfile(root, 'output', 'cpc_checks');
if ~isfolder(out_dir)
    mkdir(out_dir);
end
writetable(T, fullfile(out_dir, 'cyano_thermal_sed_comparison.csv'));
fprintf('DET  : chord_mean=%.5f, chord_min=%.5f, Z_end=%.3f um, tilt_std=%.2f deg\n', ...
    mean(cd_all(:)), min(cd_all(:)), T_det.Z_um(end), std(T_det.tilt_deg));
fprintf('TIER1: chord_mean=%.5f, chord_min=%.5f, Z_end=%.3f um, tilt_std=%.2f deg\n', ...
    mean(cb(:)), min(cb(:)), T_body.Z_um(end), std(T_body.tilt_deg));
fprintf('TIER2: chord_mean=%.5f, chord_min=%.5f, Z_end=%.3f um, tilt_std=%.2f deg\n', ...
    mean(cf(:)), min(cf(:)), T_full.Z_um(end), std(T_full.tilt_deg));

body10_dir = fullfile(root, 'output', 'FourPili-Thermal-Body-10s-dtB10ms');
if paper_prepare_case(body10_dir, ip.Results.Force)
    t0 = tic;
    [res_b10, p_b10, out_b10] = run_simulation(tier1_config(0.01, 'FourPili-Thermal-Body-10s-dtB10ms'));
    fprintf('Tier-1 10 s at dt_B = 10 ms completed in %.1f s -> %s\n', toc(t0), out_b10);
else
    S10 = load(fullfile(body10_dir, 'simulation_results.mat'), 'results', 'params');
    res_b10 = S10.results;
    p_b10 = S10.params;
end
cb10 = cell2mat(get_chords(res_b10, p_b10)');
T_sens = table([0.05; 0.01], [res_b.t(2) - res_b.t(1); res_b10.t(2) - res_b10.t(1)], ...
    [mean(cb(:)); mean(cb10(:))], [min(cb(:)); min(cb10(:))], ...
    'VariableNames', {'dt_B_s', 'sample_dt_s', 'chord_mean', 'chord_min'});
writetable(T_sens, fullfile(out_dir, 'cyano_tier1_dtB_sensitivity.csv'));
fprintf('TIER1 dt_B = 10 ms: chord_mean=%.5f, chord_min=%.5f\n', mean(cb10(:)), min(cb10(:)));

E = tier2_energy_summary(S_full, ip.Results.TEquil);
cf_all = cell2mat(get_chords(S_full.results, S_full.params)');
E.chord_mean = mean(cf(:));
E.chord_min_sampled = min(cf(:));
E.chord_min_full = min(cf_all(:));
E.sample_dt_s = S_full.results.t(idx_f(2)) - S_full.results.t(idx_f(1));
writetable(struct2table(E), fullfile(out_dir, 'cyano_thermal_energy_summary.csv'));
fprintf(['TIER2: %d thermal modes hold %.3f +/- %.3f kT (equipartition %.1f kT, t >= %.1f s); ', ...
    'bending %.3f kT; max twist %.2e kT; chord min %.4f (%.3f s sampling), %.4f (full)\n'], ...
    E.n_modes, E.mode_energy_mean_kT, E.mode_energy_se_kT, E.mode_energy_equipartition_kT, E.t_equil_s, ...
    E.bending_energy_mean_kT, E.twist_energy_max_kT, E.chord_min_sampled, E.sample_dt_s, ...
    E.chord_min_full);
end


function E = tier2_energy_summary(S, t_equil)
%TIER2_ENERGY_SUMMARY  Thermal-mode, bending and twist energy of the saved Tier-2 samples
res = S.results;
p = S.params;
fs = res.flow_state;
NT = numel(res.t);
e_modes = zeros(1, NT);
e_elastic = zeros(2, NT);
for i = 1:NT
    for k = 1:numel(p.rot)
        p.rot{k} = fs.rot{k}(:, :, i);
    end
    [~, e_j, e_elastic(:, i)] = pili_mode_amplitudes(fs.Z(:, i), p);
    e_modes(i) = sum(e_j);
end
late = res.t >= t_equil - 1e-9;
t_block = 1.0;
blk = floor((res.t(late) - t_equil) / t_block + 1e-9);
blk_means = accumarray(blk(:) + 1, e_modes(late).', [], @mean);
blk_means = blk_means(accumarray(blk(:) + 1, 1) >= 0.99 * t_block / (res.t(2) - res.t(1)));
E = struct('n_modes', p.brown_pili.n_modes, 't_equil_s', t_equil, ...
    'mode_energy_mean_kT', mean(e_modes(late)), ...
    'mode_energy_se_kT', std(blk_means) / sqrt(numel(blk_means)), ...
    'n_blocks', numel(blk_means), 't_block_s', t_block, ...
    'mode_energy_equipartition_kT', 0.5 * p.brown_pili.n_modes, ...
    'bending_energy_mean_kT', mean(e_elastic(1, late)), ...
    'twist_energy_max_kT', max(e_elastic(2, :)), 'dt_s', res.t(2) - res.t(1));
end


function cfg = tier1_config(dt_B, case_name)
%TIER1_CONFIG  Body-only Brownian settling of the four-pilus cell (10 s, output step 50 ms)
if nargin < 1 || isempty(dt_B)
    dt_B = 0.05;
end
if nargin < 2 || isempty(case_name)
    case_name = 'FourPili-Thermal-Body-10s';
end
sites = [2 4 8 10];
pili_config = struct([]);
for k = 1:4
    pili_config(k).type = 'linear';
    pili_config(k).length_um = 3;
    pili_config(k).deflection_z = 0;
    pili_config(k).deflection_x = 0;
    pili_config(k).site = sites(k);
    pili_config(k).intrinsic_curvature = 'frozen';
    pili_config(k).active_moment = struct('type', 'off');
    pili_config(k).root_coupling = 'clamped';
    pili_config(k).motor_torque = struct('type', 'off');
end
[PM, pe] = parse_pili_config(pili_config);
cfg = struct('case_name', case_name, 'geometry_mode', 'parametric', ...
    'minor_axis', 0.4e-6, 'major_axis', 1.25e-6, 'N_body', 300, 'alpha_0', 0, ...
    'Pili_Matrix', PM, 'pili_ext', pe, 'seg_per_um', 10, ...
    'E', 3.279e8, 'r_pili', 3e-9, 'sigma_p', 0.2, 'hydro_radius_factor', sqrt(2), ...
    'mu', 1e-3, 'rho_bac', 1180, 'rho_fluid', 998.232, ...
    'T_obs', 10.0, 'AbsTol', 1e-4, 'RelTol', 1e-4, 'delta', pi/20, 'tlim', 3600, ...
    'dt', 0.05, 'enable_brown', true, 'Temper', 293.15, 'dt_B', dt_B, ...
    'brown_rng_seed', 20261112, 'enable_pili_brown', false, ...
    'preview_initial', false, 'generate_animation', false, 'animation_fps', 30, ...
    'animation_skip', 1, 'auto_confirm', true, 'compute_flowfield', false, ...
    'flowfield_grid_spacing', 0.05, 'flowfield_grid_range', 10.0, ...
    'flowfield_quiver_skip', 5, 'flowfield_chunk_size', 2000, ...
    'background_flow', struct('type', 'off'), 'silent', true);
end
