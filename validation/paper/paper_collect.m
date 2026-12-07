function R = paper_collect(varargin)
%PAPER_COLLECT  Gather the finished suite into paper-ready tables
%
%  Description:
%    Reads the markers written by paper_run_job (output/<out_root>/_done) and
%    writes CSV tables to output/<out_root>/results/:
%
%      runs_all.csv              one row per finished job (nominal and actual N_body)
%      convergence_<sweep>.csv   every sweep: observable and difference to the reference value
%      stokes_sphere.csv         sphere sedimentation vs Stokes (VAL-sph-sed, CONV-Nbody-sphere)
%      brownian_ensembles.csv    D_T, D_R and mean sinking speed (-dZ/T) with bootstrap / standard
%                                errors vs the model prediction (and Stokes-Einstein for the sphere)
%      brownian_short_lag.csv    D_T of the same ensembles at the output step (paper_brownian_short_lag)
%      capsule_orientation.csv   VAL-cap-orient: V(alpha), drift(alpha) vs the exact axisymmetric
%                                Stokes relation built from the 0 and 90 degree runs
%      sed_arrangement_length.csv  sedimentation speed / orientation vs arrangement x length
%      sed_orientation.csv       SED-orient (plus the 60 degree runs of SED-arr-*-L03)
%      sed_flexibility.csv       SED-flex vs bending stiffness (reference: default E)
%      sed_shear.csv             SED-shear vs shear rate, with the follow-the-fluid drift estimate
%
%  Diffusion estimators (Brownian ensembles)
%      D_T : origin-averaged mean-square displacement of the body centre,
%            MSD(tau) = 6 D_T tau, least squares through the origin on
%            0.1 T <= tau <= 0.5 T (mean displacement removed when gravity acts)
%      D_R : decay of the long-axis correlation <e(t+tau).e(t)> = exp(-2 D_perp tau),
%            fitted on the window 0 < tau <= 0.5 T where the correlation exceeds 0.3
%      Standard errors: bootstrap over the independent repeats (200 resamples).
%    Predictions come from the effective mobility of the model itself
%    (D_T = tr D_TT / 3 at the initial state; D_perp for the long axis) and, for the
%    sphere, from Stokes-Einstein.  They are stored in the marker of repeat 1 of
%    pilus-free Brownian cases (cells with filaments have no valid prediction).
%
%  validation_fdt.csv is then extended by paper_fdt_linear with the linear coupled
%  FDT reference of the thermalised-filament ensembles (Supplementary Fig. S5),
%  and paper_fdt_shape_average writes fdt_shape_average.csv, the long-lag
%  ratios of the four-filament ensemble against the shape-averaged mobility.
%
%  Syntax:
%    R = paper_collect
%    R = paper_collect('OutRoot', 'paper')
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-10-12
%  Updated: 2026-12-04 — v10.3.0: moved to validation/paper/; calls paper_fdt_linear.
%  Updated: 2026-12-04 — calls paper_fdt_shape_average and paper_brownian_short_lag.

ip = inputParser; addParameter(ip, 'OutRoot', 'paper'); parse(ip, varargin{:});
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(root); addpath(root); addpath(fullfile(root, 'validation', 'paper')); addpath(genpath(fullfile(root, 'src')));
P = paper_params();
dd = fullfile(root, 'output', ip.Results.OutRoot, '_done');
od = fullfile(root, 'output', ip.Results.OutRoot, 'results');
if ~isfolder(od), mkdir(od); end
files = dir(fullfile(dd, '*.mat'));
if isempty(files), error('paper_collect:NoResults', 'No finished jobs in %s', dd); end

%% ---- load markers
n = numel(files);
Ms = cell(n, 1); Tr = cell(n, 1); Sp = cell(n, 1);
for i = 1:n
    S = load(fullfile(dd, files(i).name));
    Ms{i} = S.M; Tr{i} = S.trace; Sp{i} = S.spec;
end

%% ---- runs_all.csv
rows = cell(n, 1);
for i = 1:n
    s = Sp{i}; M = Ms{i};
    rows{i} = {s.id, s.group, s.tier, M.rep, s.arrangement, s.length_um, s.N_body, field_or_nan(M, 'N_body_actual'), s.seg_per_um, ...
        s.alpha_0, s.E, s.brown, M.V_sink_um_s, M.dZ_um, M.dX_um, M.dY_um, M.tilt_end_rad, first_or_nan(M.chord_end), ...
        first_or_nan(M.chord_min), M.completed, M.wall_s};
end
runs = cell2table(vertcat(rows{:}), 'VariableNames', {'id', 'group', 'tier', 'rep', 'arrangement', 'length_um', 'N_body_nominal', ...
    'N_body_actual', 'seg_per_um', 'alpha_0_rad', 'E_Pa', 'brownian', 'V_sink_um_s', 'dZ_um', 'dX_um', 'dY_um', 'tilt_end_rad', ...
    'chord_end_first', 'chord_min_first', 'completed', 'wall_s'});
runs = sortrows(runs, {'id', 'rep'});
writetable(runs, fullfile(od, 'runs_all.csv'));
R.runs = runs;

%% ---- index lookup of a spec by id
idx_of = @(id) find(strcmp(cellfun(@(s) s.id, Sp, 'UniformOutput', false), id), 1);

%% ---- sweeps
sweeps = unique(cellfun(@(s) s.sweep, Sp(cellfun(@(s) strcmp(s.group, 'CONV') && ~s.brown, Sp)), 'UniformOutput', false));
for q = 1:numel(sweeps)
    sw = sweeps{q};
    ii = find(cellfun(@(s) strcmp(s.sweep, sw) && strcmp(s.group, 'CONV') && ~s.brown, Sp));
    vals = cellfun(@(s) s.sweep_value, Sp(ii));
    ref = ii(cellfun(@(s) s.is_ref, Sp(ii)));
    if numel(ref) > 1
        % A finer member can be appended while an older marker still carries
        % is_ref.  The largest sweep value is the current reference.
        ref_vals = cellfun(@(s) s.sweep_value, Sp(ref));
        [~, iref] = max(ref_vals);
        ref = ref(iref);
    end
    [vals, ord] = sort(vals); ii = ii(ord);
    V = arrayfun(@(k) Ms{k}.V_sink_um_s, ii); tl = arrayfun(@(k) Ms{k}.tilt_end_rad, ii);
    dx = arrayfun(@(k) Ms{k}.dX_um, ii); dz = arrayfun(@(k) Ms{k}.dZ_um, ii);
    wl = arrayfun(@(k) Ms{k}.wall_s, ii);
    if isempty(ref), rV = nan(size(V)); rt = rV; rx = rV; else
        r0 = ref(1); rV = V / Ms{r0}.V_sink_um_s - 1; rt = tl - Ms{r0}.tilt_end_rad; rx = (dx - Ms{r0}.dX_um) ./ abs(Ms{r0}.dZ_um);
    end
    T = table(vals(:), V(:), rV(:), tl(:), rt(:), dx(:), dz(:), rx(:), wl(:), 'VariableNames', ...
        {'sweep_value', 'V_sink_um_s', 'V_rel_to_ref', 'tilt_end_rad', 'tilt_diff_to_ref_rad', 'dX_um', 'dZ_um', 'dX_diff_over_dZ', 'wall_s'});
    writetable(T, fullfile(od, ['convergence_' sw '.csv']));
    R.convergence.(matlab.lang.makeValidName(sw)) = T;
end

%% ---- sphere vs Stokes
a = P.body.sphere_radius; Vst = 2 * (P.fluid.rho_bac - P.fluid.rho_fluid) * 9.81 * a^2 / (9 * P.fluid.mu) * 1e6;   % um/s
ii = find(cellfun(@(s) strcmp(s.body, 'sphere') && ~s.brown && ~s.no_gravity && isempty(s.eps_over_h), Sp));
if ~isempty(ii)
    Vv = arrayfun(@(k) Ms{k}.V_sink_um_s, ii(:));
    T = table(cellfun(@(s) s.id, Sp(ii(:)), 'UniformOutput', false), cellfun(@(s) s.N_body, Sp(ii(:))), Vv, Vv / Vst, ...
        'VariableNames', {'id', 'N_body', 'V_sink_um_s', 'V_over_Stokes'});
    T = sortrows(T, 'N_body');    writetable(T, fullfile(od, 'stokes_sphere.csv')); R.stokes = T;
end

%% ---- Brownian ensembles
bids = unique(cellfun(@(s) s.id, Sp(cellfun(@(s) s.brown, Sp)), 'UniformOutput', false));
brows = {};
for q = 1:numel(bids)
    if startsWith(bids{q}, 'VAL-ein-'), continue; end            % short ensembles: see validation_fdt.csv
    ii = find(cellfun(@(s) strcmp(s.id, bids{q}), Sp));
    if numel(ii) < 2, continue; end
    s = Sp{ii(1)};
    Xc = cellfun(@(q) q.X_um, Tr(ii), 'UniformOutput', false);   X = cat(3, Xc{:});      % 3 x NT x n
    Ac = cellfun(@(q) q.axis, Tr(ii), 'UniformOutput', false);   Ax = cat(3, Ac{:});
    t = Tr{ii(1)}.t; dt = t(2) - t(1); Tobs = t(end);
    st = ensemble_stats(X, Ax, dt, Tobs, s.no_gravity);
    Vs = arrayfun(@(k) Ms{k}.V_sink_um_s, ii);
    % Mean sinking speed from the net displacement, -dZ/T: unbiased and far less noisy than the
    % regression slope of the last quarter of a Brownian track (V_sink_um_s above is kept for
    % reference).  Its standard error is the spread of dZ over the independent repeats.
    Vd = -arrayfun(@(k) Ms{k}.dZ_um, ii) / Tobs;
    predDT = NaN; predDR = NaN; predV = NaN;
    m1 = ii(arrayfun(@(k) Ms{k}.rep == 1, ii));
    if ~isempty(m1) && isfield(Ms{m1(1)}, 'pred') && isempty(s.pili)     % cells with filaments: no valid long-time prediction
        predDT = Ms{m1(1)}.pred.DT_iso_um2_s; predDR = Ms{m1(1)}.pred.D_perp_rad2_s;
        if isfield(Ms{m1(1)}.pred, 'V_iso_um_s'), predV = Ms{m1(1)}.pred.V_iso_um_s; end
    end
    if strcmp(s.body, 'sphere')
        predDT = kBT_over(P) / (6 * pi * P.fluid.mu * a) * 1e12; predDR = kBT_over(P) / (8 * pi * P.fluid.mu * a^3);
    end
    brows(end+1, :) = {bids{q}, numel(ii), Tobs, st.DT, st.DT_se, predDT, st.DR, st.DR_se, predDR, ...
        mean(Vs), std(Vs) / sqrt(numel(Vs)), mean(Vd), std(Vd) / sqrt(numel(Vd)), predV, ...
        mean(arrayfun(@(k) Ms{k}.wall_s, ii))}; %#ok<AGROW>
end
if ~isempty(brows)
    T = cell2table(brows, 'VariableNames', {'id', 'n_repeats', 'T_obs_s', 'D_T_um2_s', 'D_T_se', 'D_T_pred', ...
        'D_perp_rad2_s', 'D_perp_se', 'D_perp_pred', 'V_sink_regression_um_s', 'V_sink_regression_se', ...
        'V_sink_dZ_um_s', 'V_sink_dZ_se', 'V_sink_pred_um_s', 'mean_wall_s'});
    T.D_T_ratio = T.D_T_um2_s ./ T.D_T_pred;  T.D_perp_ratio = T.D_perp_rad2_s ./ T.D_perp_pred;
    T.V_sink_ratio = T.V_sink_dZ_um_s ./ T.V_sink_pred_um_s;
    T.V_sink_ratio(~(T.V_sink_pred_um_s > 0)) = NaN;          % no gravity: no sinking prediction
    writetable(T, fullfile(od, 'brownian_ensembles.csv')); R.brownian = T;
    R.brownian_short_lag = paper_brownian_short_lag('OutRoot', ip.Results.OutRoot);
end

%% ---- arrangement x length
ii = find(cellfun(@(s) strcmp(s.group, 'SED') && ~s.brown && startsWith(s.id, 'SED-arr-'), Sp));
if ~isempty(ii)
    i0 = idx_of('SED-arr-none');
    V0 = NaN; if ~isempty(i0), V0 = Ms{i0}.V_sink_um_s; end
    ik = ii(:);
    Vv = arrayfun(@(k) Ms{k}.V_sink_um_s, ik);
    T = table(cellfun(@(s) s.arrangement, Sp(ik), 'UniformOutput', false), cellfun(@(s) s.length_um, Sp(ik)), Vv, Vv / V0, ...
        arrayfun(@(k) Ms{k}.tilt_end_rad, ik), arrayfun(@(k) Ms{k}.dX_um, ik), arrayfun(@(k) first_or_nan(Ms{k}.chord_min), ik), ...
        'VariableNames', {'arrangement', 'length_um', 'V_sink_um_s', 'V_over_no_filament', 'tilt_end_rad', 'dX_um', 'chord_min_first'});    T = sortrows(T, {'arrangement', 'length_um'});
    writetable(T, fullfile(od, 'sed_arrangement_length.csv')); R.sed_arrangement = T;
end

%% ---- capsule orientation: consistency with the linear (Stokes) mobility of an axisymmetric body
%  For a rigid axisymmetric body the sedimentation velocity is U = F (M_par e e + M_perp (I - e e)) g,
%  hence, with alpha the tilt of the long axis from the horizontal (e_z = sin alpha) and no rotation:
%      V_sink(alpha) = V_0 cos^2(alpha) + V_90 sin^2(alpha),
%      |U_horizontal| = |V_90 - V_0| sin(alpha) cos(alpha),    tilt(t) = alpha_0 (constant).
%  V_0 and V_90 are the horizontal and vertical runs; all intermediate tilts (15 deg steps) are predictions, not fits.
deg_all = unique([0 30 60 90 P.val.orient_deg_extra]);              % ascending: first = V_0, last = V_90
ids = arrayfun(@(d) sprintf('VAL-cap-orient-a%02d', d), deg_all, 'UniformOutput', false);
io = cellfun(idx_of, ids, 'UniformOutput', false);
if all(~cellfun(@isempty, io))
    io = cell2mat(io(:))';
    alpha = cellfun(@(s) s.alpha_0, Sp(io)); alpha = alpha(:);
    Vo = arrayfun(@(k) Ms{k}.V_sink_um_s, io); Vo = Vo(:);
    Tsp = cellfun(@(s) s.T_obs, Sp(io)); Tsp = Tsp(:);
    Vp = Vo(1) * cos(alpha).^2 + Vo(end) * sin(alpha).^2;
    dXr = abs(arrayfun(@(k) Ms{k}.dX_um, io)); dXr = dXr(:) ./ Tsp;
    dYr = abs(arrayfun(@(k) Ms{k}.dY_um, io)); dYr = dYr(:) ./ Tsp;
    dXp = abs(Vo(end) - Vo(1)) * abs(sin(alpha) .* cos(alpha));
    dtilt = arrayfun(@(k) Ms{k}.tilt_end_rad, io); dtilt = dtilt(:) - alpha;
    T = table(rad2deg(alpha), Vo, Vp, Vo ./ Vp - 1, dXr, dXp, dYr, dtilt, ...
        'VariableNames', {'alpha_deg', 'V_sink_um_s', 'V_pred_um_s', 'V_rel_dev', 'drift_x_um_s', 'drift_x_pred_um_s', ...
        'drift_y_um_s', 'tilt_change_rad'});
    writetable(T, fullfile(od, 'capsule_orientation.csv')); R.capsule_orientation = T;
end

%% ---- SED-orient: initial orientation x arrangement (60 deg comes from SED-arr-<arr>-L03)
rows = {};
for nm = {'mono', 'hemi4'}
    for a = [0 30 60 90]
        if a == 60, id = sprintf('SED-arr-%s-L03', nm{1}); else, id = sprintf('SED-orient-%s-a%02d', nm{1}, a); end
        k = idx_of(id);
        if isempty(k), continue; end
        rows(end+1, :) = {nm{1}, a, Ms{k}.V_sink_um_s, Ms{k}.tilt_end_rad, Ms{k}.tilt_end_rad - deg2rad(a), ...
            Ms{k}.dX_um, Ms{k}.dY_um, Ms{k}.dZ_um, first_or_nan(Ms{k}.chord_min)}; %#ok<AGROW>
    end
end
if ~isempty(rows)
    T = cell2table(rows, 'VariableNames', {'arrangement', 'alpha_deg', 'V_sink_um_s', 'tilt_end_rad', 'tilt_change_rad', ...
        'dX_um', 'dY_um', 'dZ_um', 'chord_min_first'});
    writetable(T, fullfile(od, 'sed_orientation.csv')); R.sed_orientation = T;
end

%% ---- SED-flex: bending stiffness (reference: default E of SED-arr-<arr>-L05)
rows = {};
for nm = {'hemi4', 'lat2'}
    k0 = idx_of(sprintf('SED-arr-%s-L05', nm{1}));
    V0 = NaN; if ~isempty(k0), V0 = Ms{k0}.V_sink_um_s; end
    kk = [k0, find(cellfun(@(s) startsWith(s.id, sprintf('SED-flex-%s-', nm{1})), Sp))'];
    for k = kk
        s = Sp{k};
        rows(end+1, :) = {nm{1}, s.E, Ms{k}.V_sink_um_s, Ms{k}.V_sink_um_s / V0, Ms{k}.tilt_end_rad, Ms{k}.dX_um, ...
            first_or_nan(Ms{k}.chord_min), first_or_nan(Ms{k}.chord_end)}; %#ok<AGROW>
    end
end
if ~isempty(rows)
    T = cell2table(rows, 'VariableNames', {'arrangement', 'E_Pa', 'V_sink_um_s', 'V_over_default_E', 'tilt_end_rad', ...
        'dX_um', 'chord_min_first', 'chord_end_first'});
    T = sortrows(T, {'arrangement', 'E_Pa'});
    writetable(T, fullfile(od, 'sed_flexibility.csv')); R.sed_flexibility = T;
end

%% ---- SED-shear: linear shear (layer below the start point, u = gamma * depth)
%  Sanity prediction for a body that follows the fluid horizontally while sinking at a constant speed:
%  x(T) = gamma * integral of depth dt = gamma * |dZ| * T / 2.  The cell starts at the layer edge and
%  does not follow the fluid exactly, so the ratio is a diagnostic, not a validation target.
rows = {};
ii = find(cellfun(@(s) startsWith(s.id, 'SED-shear-'), Sp));
for k = ii(:)'
    s = Sp{k}; M = Ms{k};
    xpred = s.sweep_value * abs(M.dZ_um) * s.T_obs / 2;
    rows(end+1, :) = {s.arrangement, s.sweep_value, M.V_sink_um_s, M.dX_um, M.dY_um, M.dZ_um, xpred, M.dX_um / xpred, ...
        M.tilt_end_rad, first_or_nan(M.chord_min)}; %#ok<AGROW>
end
if ~isempty(rows)
    T = cell2table(rows, 'VariableNames', {'arrangement', 'shear_rate_1_s', 'V_sink_um_s', 'dX_um', 'dY_um', 'dZ_um', ...
        'dX_follow_fluid_um', 'dX_over_follow_fluid', 'tilt_end_rad', 'chord_min_first'});
    T = sortrows(T, {'arrangement', 'shear_rate_1_s'});
    writetable(T, fullfile(od, 'sed_shear.csv')); R.sed_shear = T;
end

%% ---- VAL-motor: steady rotor speed of a motor-driven straight filament
%  Torque balance of the filament about its axis with the linear torque-speed law
%      tau_eff = tau (1 - omega_rel/omega_max),   tau_eff = xi_t L omega_rel,   xi_t = 2 pi mu (beta r)^2
%  (axial drag per length of the regularised-rotlet-segment line, equal to the no-slip-cylinder value
%  4 pi mu r^2 for beta = sqrt(2)) gives  omega_rel = tau / (xi_t L + tau/omega_max).  The reaction
%  torque on the body changes omega_rel by the ratio of the filament to the body axial drag, about
%  1e-4 here, and is neglected.  Acceptance: |omega_rel/omega_pred - 1| <= 5e-4 (tol_motor).
tol_motor = 5e-4;
rows = {};
for k = find(cellfun(@(s) startsWith(s.id, 'VAL-motor-'), Sp))'
    s = Sp{k}; M = Ms{k};
    if isempty(M.rotor), continue; end
    beta = s.beta; if isempty(beta), beta = sqrt(2); end
    mp = s.pili(1).motor_torque;
    tau = mp.torque_pN_nm * 1e-21;  wmax = 2 * pi * mp.max_omega_Hz;
    xiL = 2 * pi * P.fluid.mu * (beta * P.pilus.r_pili)^2 * (M.rotor.contour_um * 1e-6);
    wp = tau / (xiL + tau / wmax);
    rows(end+1, :) = {s.id, s.seg_per_um, beta, M.rotor.contour_um, M.rotor.omega_rel_rad_s / (2*pi), wp / (2*pi), ...
        M.rotor.omega_rel_rad_s / wp - 1, M.rotor.fit_residual_rad, abs(M.rotor.omega_rel_rad_s / wp - 1) <= tol_motor}; %#ok<AGROW>
end
if ~isempty(rows)
    T = cell2table(rows, 'VariableNames', {'id', 'seg_per_um', 'beta', 'contour_um', 'omega_rel_Hz', 'omega_pred_Hz', ...
        'rel_dev', 'chi_fit_residual_rad', 'within_tol'});
    T = sortrows(T, {'beta', 'seg_per_um'});
    writetable(T, fullfile(od, 'validation_motor.csv')); R.validation_motor = T;
end

%% ---- VAL-bg-uniform: Galilean invariance in a uniform flow
%  A neutrally buoyant, force- and torque-free cell is carried with the fluid: displacement U T along the
%  flow, none across it, no rotation of the long axis, no filament deformation (chord ratio stays 1).
%  Acceptance (tol_flow): the three displacement ratios and the chord deficit <= 1e-6, axis rotation <= 1e-3 deg.
tol_flow = 1e-6;  tol_rot_deg = 1e-3;
rows = {};
for k = find(cellfun(@(s) startsWith(s.id, 'VAL-bg-uniform-'), Sp))'
    s = Sp{k}; M = Ms{k};
    UT = s.bg.U_max * 1e6 * s.T_obs;                                % [um]
    ax0 = [cos(s.alpha_0); 0; sin(s.alpha_0)];                      % initial long axis (body x)
    rot = acosd(max(-1, min(1, dot(M.axis_end(:), ax0))));          % angle between initial and final axis [deg]
    rows(end+1, :) = {s.id, UT, M.dX_um / UT - 1, abs(M.dY_um) / UT, abs(M.dZ_um) / UT, rot, ...
        1 - min([M.chord_min(:); 1]), false}; %#ok<AGROW>
    rows{end, 8} = abs(rows{end, 3}) <= tol_flow && rows{end, 4} <= tol_flow && rows{end, 5} <= tol_flow && ...
        rows{end, 6} <= tol_rot_deg && rows{end, 7} <= tol_flow;
end
if ~isempty(rows)
    T = cell2table(rows, 'VariableNames', {'id', 'U_T_um', 'dX_over_UT_minus_1', 'abs_dY_over_UT', 'abs_dZ_over_UT', ...
        'axis_rotation_deg', 'filament_chord_deficit', 'within_tol'});
    writetable(T, fullfile(od, 'validation_uniform_flow.csv')); R.validation_uniform_flow = T;
end

%% ---- VAL-ein: fluctuation-dissipation of the force-realised Brownian scheme
%  Body-only ensembles, one increment from the initial state.  With D_T = tr(D_TT)/3 and
%  D_R = tr(D_RR)/3 of the effective mobility at that state (the mobility the thermal force
%  is built from),
%      Var|X(tau) - X(0)| = 6 D_T tau,      Var|Theta(tau)| = 6 D_R tau,
%  (variance about the ensemble mean, summed over the three components; Theta is the rotation vector of
%  R(tau) R(0)^T, which saturates once 6 D_R tau approaches 1, so R_R is only meaningful where
%  6 D_R0 tau <= 1.2).  The 1-sigma sampling error of each ratio is sqrt(2/(3 (N-1))).
%
%  VAL-ein-th (bending orders 1-2 thermalised) uses the same three-component variance, but each
%  sample is an increment X(t+tau)-X(t) with t >= t_eq, after those modes have equilibrated, and
%  the denominator is kT * mu_rigid.  The sampling error is the standard error across runs of
%  that time-averaged mean square.
rows = {};
for id = unique(cellfun(@(s) s.id, Sp(cellfun(@(s) startsWith(s.id, 'VAL-ein-'), Sp)), 'UniformOutput', false))'
    ii = find(cellfun(@(s) strcmp(s.id, id{1}), Sp));
    m1 = ii(arrayfun(@(k) Ms{k}.rep == 1, ii));
    nE = numel(ii);
    if nE < 3 || isempty(m1) || ~isfield(Ms{m1(1)}, 'pred'), continue; end
    pr = Ms{m1(1)}.pred;
    Xc = cellfun(@(q) q.X_um, Tr(ii), 'UniformOutput', false);  X = cat(3, Xc{:});      % 3 x NT x n  [um]
    Qc = cellfun(@(q) q.q, Tr(ii), 'UniformOutput', false);     Qq = cat(3, Qc{:});    % 4 x NT x n
    tt = Tr{ii(1)}.t;
    thermal = isfield(pr, 'reference') && strcmp(pr.reference, 'rigid');
    if ~thermal
        dX = X - X(:, 1, :);
        seF = sqrt(2 / (3 * (nE - 1)));
        for it = 2:numel(tt)
            tau = tt(it);
            vT = sum(var(squeeze(dX(:, it, :)), 0, 2));
            th = zeros(3, nE);
            for m = 1:nE
                Rr = quat_to_rotmat(Qq(:, it, m)) * quat_to_rotmat(Qq(:, 1, m))';
                th(:, m) = rotvec(Rr);
            end
            vR = sum(var(th, 0, 2));
            [RT, RTse, RRr, RRse, okR] = einstein_ratio(vT, vT * seF, vR, vR * seF, pr, tau);
            rows(end+1, :) = {id{1}, nE, tau, RT, RTse, abs(RT - 1) <= 3 * RTse, RRr, RRse, okR, ...
                okR && abs(RRr - 1) <= 3 * RRse, pr.DT_iso_um2_s, pr.DR_trace_rad2_s, 'flexible'}; %#ok<AGROW>
        end
    else
        i0 = find(tt >= pr.t_eq_s, 1, 'first');
        if isempty(i0) || i0 >= numel(tt), continue; end
        for L = 1:(numel(tt) - i0)
            tau = tt(i0 + L) - tt(i0);
            orig = i0:(numel(tt) - L);
            dXlag = X(:, orig + L, :) - X(:, orig, :);
            [vT, seT] = component_msd(dXlag);
            th = zeros(3, numel(orig), nE);
            for m = 1:nE
                for j = 1:numel(orig)
                    i1 = orig(j);
                    Rr = quat_to_rotmat(Qq(:, i1 + L, m)) * quat_to_rotmat(Qq(:, i1, m))';
                    th(:, j, m) = rotvec(Rr);
                end
            end
            [vR, seR] = component_msd(th);
            [RT, RTse, RRr, RRse, okR] = einstein_ratio(vT, seT, vR, seR, pr, tau);
            rows(end+1, :) = {id{1}, nE, tau, RT, RTse, abs(RT - 1) <= 3 * RTse, RRr, RRse, okR, ...
                okR && abs(RRr - 1) <= 3 * RRse, pr.DT_iso_um2_s, pr.DR_trace_rad2_s, 'rigid'}; %#ok<AGROW>
        end
    end
end
if ~isempty(rows)
    T = cell2table(rows, 'VariableNames', {'id', 'n_runs', 'tau_s', 'R_T', 'R_T_se', 'R_T_within_3se', 'R_R', 'R_R_se', ...
        'R_R_valid_window', 'R_R_within_3se', 'D_T0_um2_s', 'D_R0_rad2_s', 'reference'});
    writetable(T, fullfile(od, 'validation_fdt.csv')); R.validation_fdt = T;
    if any(startsWith(T.id, 'VAL-ein-th-'))
        R.validation_fdt = paper_fdt_linear('OutRoot', ip.Results.OutRoot);
        if any(R.validation_fdt.id == "VAL-ein-th-pili4")
            R.fdt_shape_average = paper_fdt_shape_average('OutRoot', ip.Results.OutRoot);
        end
    end
end

%% ---- run manifest (reproducibility record)
mf = struct();
mf.created            = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
mf.project_version    = project_version();
mf.matlab_version     = version;
mf.computer           = computer;
mf.host               = getenv('COMPUTERNAME');
mf.git_commit         = git_head(root);
mf.out_root           = ip.Results.OutRoot;
mf.n_finished_jobs    = n;
mf.n_cases            = numel(unique(cellfun(@(s) s.id, Sp, 'UniformOutput', false)));
mf.n_incomplete_jobs  = sum(~cellfun(@(M) logical(M.completed), Ms));
mf.brownian_seed_rule = 'seed = P.run.seed_base + 1000 * case_index + repeat';
mf.parameters         = P;
fid = fopen(fullfile(od, 'manifest.json'), 'w', 'n', 'UTF-8');
fwrite(fid, jsonencode(mf, 'PrettyPrint', true), 'char');
fclose(fid);

save(fullfile(od, 'paper_results.mat'), 'R');
fprintf('paper_collect: %d jobs -> %s\n', n, od);
end

function [v, se] = component_msd(blocks)
%COMPONENT_MSD  Sum of the three component variances, and its standard error across runs.
%  blocks is 3 x n_origins x n_runs.  The mean subtracted is the mean over origins and runs.
mu = mean(blocks, [2 3]);
d = blocks - mu;
per = squeeze(mean(sum(d .^ 2, 1), 2));
v = mean(per);
se = std(per) / sqrt(numel(per));
end

function [RT, RTse, RR, RRse, okR] = einstein_ratio(vT, seT, vR, seR, pr, tau)
denT = 6 * pr.DT_iso_um2_s * tau;
denR = 6 * pr.DR_trace_rad2_s * tau;
RT = vT / denT;
RTse = seT / denT;
RR = vR / denR;
RRse = seR / denR;
okR = denR <= 1.2;
end

function w = rotvec(R)
%ROTVEC  Rotation vector (angle in [0, pi]) of a rotation matrix.
c = max(-1, min(1, (trace(R) - 1) / 2));
th = acos(c);
v = [R(3, 2) - R(2, 3); R(1, 3) - R(3, 1); R(2, 1) - R(1, 2)] / 2;      % sin(th) * axis
if th < 1e-8
    w = v;
else
    w = th * v / sin(th);
end
end

function h = git_head(root)
%GIT_HEAD  Commit hash of the project (empty if git is unavailable).
h = '';
try
    old = cd(root);
    c = onCleanup(@() cd(old));
    [st, out] = system('git rev-parse HEAD');
    if st == 0, h = strtrim(out); end
catch
end
end

function v = first_or_nan(x)
if isempty(x), v = NaN; else, v = x(1); end
end

function v = field_or_nan(S, f)
if isfield(S, f), v = S.(f); else, v = NaN; end
end

function k = kBT_over(P)
k = 1.380649e-23 * P.fluid.Temper;
end

function st = ensemble_stats(X, Ax, dt, Tobs, no_gravity)
[~, NT, n] = size(X);
K = floor((NT - 1) / 2);
tau = (1:K) * dt;
msd = zeros(n, K); cor = zeros(n, K);
drift = zeros(3, K);
if ~no_gravity
    for k = 1:K, d = X(:, 1+k:end, :) - X(:, 1:end-k, :); drift(:, k) = mean(d, [2 3]); end
end
for k = 1:K
    d = X(:, 1+k:end, :) - X(:, 1:end-k, :) - drift(:, k);
    msd(:, k) = squeeze(mean(sum(d.^2, 1), 2));
    cor(:, k) = squeeze(mean(sum(Ax(:, 1+k:end, :) .* Ax(:, 1:end-k, :), 1), 2));
end
win = tau >= 0.1 * Tobs & tau <= 0.5 * Tobs;
fitD = @(m) (tau(win) * mean(m(:, win), 1)') / (tau(win) * tau(win)') / 6;
fitR = @(c) fit_axis(tau, mean(c, 1), Tobs);
st.DT = fitD(msd);
st.DR = fitR(cor);
B = 200; bt = zeros(B, 1); br = zeros(B, 1);
for b = 1:B
    j = randi(n, n, 1);
    bt(b) = fitD(msd(j, :)); br(b) = fitR(cor(j, :));
end
st.DT_se = std(bt); st.DR_se = std(br);
end

function D = fit_axis(tau, c, Tobs)
ok = tau <= 0.5 * Tobs & c > 0.3;
if nnz(ok) < 3, D = NaN; return; end
D = -(tau(ok) * log(c(ok))') / (tau(ok) * tau(ok)') / 2;
end
