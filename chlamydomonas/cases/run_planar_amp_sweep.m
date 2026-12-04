function summary = run_planar_amp_sweep()
%RUN_PLANAR_AMP_SWEEP  Planar amplitude ratio versus forward speed
%
%  Description:
%    Sweeps the amplitude ratio of the coplanar measured-gait breaststroke.
%    Both flagella stay in the z = 0 plane.  The phase difference is zero
%    and both frequency ratios are 1.  The +Y flagellum keeps the measured
%    oscillating amplitude, and the -Y flagellum is reduced:
%
%        alpha_1 = 1,
%        ratio   = alpha_1 / alpha_2,
%        alpha_2 = 1 / ratio.
%
%    alpha scales only the oscillating moment; the static moment c0 is
%    unchanged.  The nine samples are
%
%        ratio = 1, 1.5, 2, 2.5, 3, 3.5, 4, 4.5, 5.
%
%    ratio = 1 reuses output/Chlamy-Planar-Phase/dphi-00 when that run is
%    the equal-amplitude, zero-phase, five-beat planar case.  A finished
%    case whose saved amplitudes match is reloaded.  Each new case
%    integrates 5 beats.  The reported forward speed is the body-frame +X
%    mean over the last 3 beats, divided by the ratio = 1 value.
%
%  Syntax:
%    summary = run_planar_amp_sweep()
%
%  Output:
%    summary - Table written to
%              output/Chlamy-Planar-AmpRatio/amp_ratio_summary.csv
%              and amp_ratio_summary.mat
%              Nine rows, ratio = 1:0.5:5.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-11-27

this_dir   = fileparts(mfilename('fullpath'));
chlamy_dir = fileparts(this_dir);
proj_root  = fileparts(chlamy_dir);
addpath(proj_root);
addpath(genpath(fullfile(proj_root, 'src')));
addpath(chlamy_dir);
addpath(fullfile(chlamy_dir, 'core'));

orig_dir = pwd;
cleanup_cd = onCleanup(@() cd(orig_dir));
cd(proj_root);

ratio_list    = 1:0.5:5;
n_beats_run   = 5;
n_skip        = 2;
n_per_beat    = 20;
rel_transient = 0.05;
f_body_min_ok = 1.0;
d_flag_min_ok = 0.25;
u0_floor      = 1.0;

cfg_file = 'configs/config_chlamy_biflagellate_gz.json';
assert_planar_config(cfg_file);

data_file = fullfile(chlamy_dir, 'data', 'fit_1p00A.mat');
S_fit = load(data_file, 'fit');
fit = S_fit.fit;
if isfield(fit, 'coef_perp')
    error('run_planar_amp_sweep:OutOfPlane', ...
        'fit_1p00A.mat contains an out-of-plane moment. Refusing to sweep.');
end
f_Hz = fit.f_Hz;
T_obs = n_beats_run / f_Hz;
dt = 1 / (f_Hz * n_per_beat);
if abs(T_obs / dt - n_beats_run * n_per_beat) > 1e-8
    error('run_planar_amp_sweep:TimeGrid', ...
        'T_obs/dt = %.6f is not an integer number of samples.', T_obs / dt);
end

sweep_dir = fullfile(proj_root, 'output', 'Chlamy-Planar-AmpRatio');
if ~exist(sweep_dir, 'dir')
    mkdir(sweep_dir);
end
equal_dir = fullfile(proj_root, 'output', 'Chlamy-Planar-Phase', 'dphi-00');

fprintf(['[AMP] f = %.2f Hz | 5 beats | dt = %.6f ms | ', ...
    'ratio = 1:0.5:5 | alpha_1 = 1, alpha_2 = 1/ratio\n'], f_Hz, 1e3 * dt);

summary = table();
u0 = NaN;
n_case = numel(ratio_list);
for i_case = 1:n_case
    amp_ratio = ratio_list(i_case);
    alpha = [1, 1 / amp_ratio];
    if abs(alpha(1) - 1) > 1e-12 || alpha(2) <= 0 || alpha(2) > 1 + 1e-12
        error('run_planar_amp_sweep:Amplitude', ...
            'Amplitudes [%.4f %.4f] are outside the reduced-flagellum sweep.', ...
            alpha(1), alpha(2));
    end
    tag = sprintf('ratio-%03d', round(amp_ratio * 100));
    case_rel = fullfile('Chlamy-Planar-AmpRatio', tag);
    case_dir = fullfile(proj_root, 'output', case_rel);
    fprintf('[AMP] %d/%d  ratio = %.2f  alpha = [%.3f %.3f]\n', ...
        i_case, n_case, amp_ratio, alpha(1), alpha(2));

    try
        [results, out_dir] = load_or_run_case( ...
            cfg_file, fit, case_rel, case_dir, alpha, T_obs, dt, equal_dir);
        if ~isfield(results, 'completed') || ~results.completed
            error('run_planar_amp_sweep:Incomplete', ...
                'Case %s did not finish.', case_rel);
        end
        if abs(results.t(end) - T_obs) > 1.5 * dt
            error('run_planar_amp_sweep:Duration', ...
                'Case %s ended at t = %.6f s, expected %.6f s.', ...
                case_rel, results.t(end), T_obs);
        end

        swim = chlamy_swim_analysis(results, struct('f_Hz', f_Hz, 'n_skip', n_skip));
        if swim.n_beats ~= (n_beats_run - n_skip)
            error('run_planar_amp_sweep:Window', ...
                'Case %s averaged %d beats; expected %d.', ...
                case_rel, swim.n_beats, n_beats_run - n_skip);
        end
        beat_speed = zeros(1, 3);
        for beat_index = 3:5
            one = analyse_one_beat(results, f_Hz, beat_index);
            beat_speed(beat_index - 2) = one.U_fwd_um_s;
        end

        u_fwd = swim.U_fwd_um_s;
        if abs(amp_ratio - 1) < 1e-12
            u0 = u_fwd;
            if abs(u0) < u0_floor
                error('run_planar_amp_sweep:Normalize', ...
                    ['Equal-amplitude forward speed is %.3f um/s. ', ...
                     'Refusing to normalise by a near-zero reference.'], u0);
            end
        end
        beat_rel = adjacent_rel_diff(beat_speed, u_fwd);
        transient_flag = double(beat_rel > rel_transient);
        clearance_flag = double( ...
            ~(swim.f_body_min > f_body_min_ok) || ~(swim.d_flag_min_um > d_flag_min_ok));

        if ~exist(case_dir, 'dir')
            mkdir(case_dir);
        end
        save(fullfile(case_dir, 'swim_analysis.mat'), ...
            'swim', 'beat_speed', 'amp_ratio', 'alpha', 'f_Hz');
        row = summary_row(amp_ratio, alpha, u_fwd, u_fwd / u0, beat_speed, ...
            beat_rel, swim, transient_flag, clearance_flag, case_rel, out_dir, 1);
        fprintf(['[AMP] U_fwd = %.2f um/s | U/U0 = %.4f | ', ...
            'beats 3-5 = [%.2f %.2f %.2f] | transient = %d | clearance = %d\n'], ...
            u_fwd, u_fwd / u0, beat_speed(1), beat_speed(2), beat_speed(3), ...
            transient_flag, clearance_flag);
    catch ME
        fprintf(2, '[AMP] FAILED ratio = %.2f: %s\n', amp_ratio, ME.message);
        row = summary_row(amp_ratio, alpha, NaN, NaN, NaN(1, 3), NaN, ...
            empty_swim(), NaN, NaN, case_rel, case_dir, 0);
    end
    if isempty(summary)
        summary = row;
    else
        summary = [summary; row]; %#ok<AGROW>
    end
    write_summary(summary, sweep_dir);
end

fprintf('[AMP] Summary: %s\n', fullfile(sweep_dir, 'amp_ratio_summary.csv'));
end


function assert_planar_config(cfg_file)
%ASSERT_PLANAR_CONFIG  Refuse a config that is no longer the planar baseline
cfg = load_sim_config(cfg_file);
if cfg.enable_brown || cfg.enable_pili_brown
    error('run_planar_amp_sweep:Config', ...
        'Brownian motion is enabled in %s.', cfg_file);
end
if abs(cfg.rho_bac - cfg.rho_fluid) > 1e-6
    error('run_planar_amp_sweep:Config', ...
        'rho_bac and rho_fluid differ; this sweep has no net gravity.');
end
if ~strcmpi(cfg.background_flow.type, 'off')
    error('run_planar_amp_sweep:Config', ...
        'Background flow type is ''%s''.', cfg.background_flow.type);
end
end


function [results, out_dir] = load_or_run_case(cfg_file, fit, case_rel, case_dir, ...
        alpha, T_obs, dt, equal_dir)
%LOAD_OR_RUN_CASE  Reload a finished case, reuse the equal-amplitude run, or integrate
mat_file = fullfile(case_dir, 'simulation_results.mat');
if isfile(mat_file) && saved_case_matches(mat_file, alpha, T_obs, dt)
    loaded = load(mat_file, 'results');
    results = loaded.results;
    out_dir = case_dir;
    fprintf('[AMP] Reusing %s\n', mat_file);
    return
end
if abs(alpha(1) - 1) < 1e-12 && abs(alpha(2) - 1) < 1e-12
    equal_file = fullfile(equal_dir, 'simulation_results.mat');
    if isfile(equal_file) && saved_case_matches(equal_file, alpha, T_obs, dt)
        loaded = load(equal_file, 'results');
        results = loaded.results;
        out_dir = equal_dir;
        fprintf('[AMP] Reusing equal-amplitude run %s\n', equal_file);
        return
    end
end

ov = struct();
ov.case_name        = case_rel;
ov.moment_table     = fit;
ov.tilt_deg         = [0, 0];
ov.drive_amp        = alpha;
ov.drive_phase      = [0, 0];
ov.drive_freq_ratio = [1, 1];
ov.T_obs            = T_obs;
ov.dt               = dt;
ov.rel_tol          = 1e-4;
ov.abs_tol          = 1e-4;
ov.seg_per_um       = 6;
ov.animation        = false;
ov.preview          = false;
ov.silent           = true;
[results, ~, out_dir] = chlamy_run_case(cfg_file, ov);
end


function ok = saved_case_matches(mat_file, alpha, T_obs, dt)
%SAVED_CASE_MATCHES  True when a saved run has this amplitude, phase and duration
loaded = load(mat_file, 'results', 'params');
ok = false;
if ~isfield(loaded, 'results') || ~isfield(loaded.results, 'completed') ...
        || ~loaded.results.completed ...
        || abs(loaded.results.t(end) - T_obs) > 1.5 * dt
    return
end
if ~isfield(loaded, 'params') || ~isfield(loaded.params, 'am_cfg')
    return
end
for j = 1:2
    info = functions(loaded.params.am_cfg{j}.fun);
    par = info.workspace{1}.par;
    if abs(par.phase) > 1e-10 || abs(par.freq_ratio - 1) > 1e-10 ...
            || abs(par.amp - alpha(j)) > 1e-10 ...
            || (isfield(par, 'cq_perp') && ~isempty(par.cq_perp))
        return
    end
end
ok = true;
end


function swim = analyse_one_beat(results, f_Hz, beat_index)
%ANALYSE_ONE_BEAT  Body-frame mean over one absolute beat period
slim = trim_results_until(results, beat_index / f_Hz);
swim = chlamy_swim_analysis(slim, struct( ...
    'f_Hz', f_Hz, 'n_skip', beat_index - 1));
if swim.n_beats ~= 1
    error('run_planar_amp_sweep:BeatWindow', ...
        'Beat %d window contains %d beat(s).', beat_index, swim.n_beats);
end
end


function slim = trim_results_until(results, t_end)
%TRIM_RESULTS_UNTIL  Keep samples at or before t_end for a one-beat window
keep = results.t(:).' <= (t_end + 1e-9);
if ~any(keep)
    error('run_planar_amp_sweep:Trim', ...
        'No samples at or before t = %.6e s.', t_end);
end
slim = struct();
slim.t = results.t(keep);
slim.q = results.q(:, keep);
slim.X_cm_um = results.X_cm_um(:, keep);
slim.X_pili_um = cell(size(results.X_pili_um));
for i_flag = 1:numel(results.X_pili_um)
    slim.X_pili_um{i_flag} = results.X_pili_um{i_flag}(:, :, keep);
end
end


function rel = adjacent_rel_diff(beat_speed, u_mean)
%ADJACENT_REL_DIFF  Largest neighbour gap divided by the 3-beat mean
scale = max(abs(u_mean), 1e-6);
rel = max(abs(diff(beat_speed(:)))) / scale;
end


function swim = empty_swim()
%EMPTY_SWIM  Placeholder kinematics for a case the solver rejected
swim = struct('V_body_um_s', NaN(3, 1), 'Omega_body_rad_s', NaN(3, 1), ...
    'spin_Hz', NaN, 'f_body_min', NaN, 'd_flag_min_um', NaN, ...
    'tip_z_pp_um', NaN, 'n_beats', NaN);
end


function row = summary_row(amp_ratio, alpha, u_fwd, u_norm, beat_speed, ...
        beat_rel, swim, transient_flag, clearance_flag, case_rel, out_dir, ...
        solver_ok)
%SUMMARY_ROW  One amplitude ratio as a one-row table
names = { ...
    'amp_ratio', 'alpha_1', 'alpha_2', ...
    'U_fwd_um_s', 'U_norm', ...
    'U_beat3_um_s', 'U_beat4_um_s', 'U_beat5_um_s', 'beat_rel_diff', ...
    'V_body_y_um_s', 'V_body_z_um_s', 'yaw_Hz', 'spin_Hz', ...
    'f_body_min', 'd_flag_min_um', 'tip_z_pp_max_um', ...
    'transient_flag', 'clearance_flag', 'n_beats', 'solver_ok', ...
    'case_name', 'output_dir'};
row = table( ...
    amp_ratio, alpha(1), alpha(2), ...
    u_fwd, u_norm, ...
    beat_speed(1), beat_speed(2), beat_speed(3), beat_rel, ...
    swim.V_body_um_s(2), swim.V_body_um_s(3), ...
    swim.Omega_body_rad_s(3) / (2 * pi), swim.spin_Hz, ...
    swim.f_body_min, swim.d_flag_min_um, max(swim.tip_z_pp_um), ...
    transient_flag, clearance_flag, swim.n_beats, solver_ok, ...
    string(case_rel), string(out_dir), ...
    'VariableNames', names);
end


function write_summary(summary, sweep_dir)
%WRITE_SUMMARY  Rewrite the csv and mat after every finished case
csv_path = fullfile(sweep_dir, 'amp_ratio_summary.csv');
mat_path = fullfile(sweep_dir, 'amp_ratio_summary.mat');
writetable(summary, csv_path, 'Delimiter', ',');
save(mat_path, 'summary');
end
