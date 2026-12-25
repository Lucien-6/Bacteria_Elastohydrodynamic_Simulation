function validate_simulation_params(cfg, logf_h)
%VALIDATE_SIMULATION_PARAMS  Pre-flight parameter sanity checks
%
%  Description:
%    Performs comprehensive validation of user-configurable simulation
%    parameters before the (potentially long) initialisation and ODE
%    integration.  Raises errors for critical violations and warnings
%    for suboptimal values.  All errors are aggregated and reported
%    together so the user can fix them in one pass.
%
%    All field accesses are guarded by isfield(), so the function accepts
%    the full cfg struct from run_simulation / load_sim_config / batch
%    sweeps without requiring a pre-curated subset.  Missing optional
%    fields are silently skipped.
%
%  Syntax:
%    validate_simulation_params(cfg)
%    validate_simulation_params(cfg, logf_h)
%
%  Input:
%    cfg    - struct with fields matching user-configurable parameters:
%      T_obs, dt, minor_axis, major_axis, N_body, seg_per_um,
%      Pili_Matrix, pili_ext, E, r_pili, mu, rho_bac, rho_fluid,
%      AbsTol, RelTol, tlim, enable_brown, dt_B, Temper,
%      animation_fps, sigma_p, delta, alpha_0,
%      geometry_mode, custom_geometry, initial_orientation,
%      background_flow, root_gap_factor.  Absolute gap `dis` is rejected;
%      the gap is root_gap_factor * (eps_body + eps_pili).
%    logf_h - (Optional) Logger function handle for dual-channel output.
%             If omitted or empty, falls back to warning-only.
%
%  Output:
%    (none)
%
%  Throws:
%    Throws validate_params:InvalidParams after aggregating all detected
%    critical violations into one message.
%
%  Side Effects:
%    Calls logf_h and emits validate_params:SuboptimalValue once for each
%    nonfatal warning.  When validation fails, the aggregate error is sent
%    to logf_h before the exception is thrown.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-03-17
%  History: 2026-06-17 — v7.9.0 parameter-validation deep refactor:
%                         A1/A2 — alpha_0/delta checks moved here from
%                         init_coupled_params; full-cfg acceptance (isfield-guarded);
%                         P1 — pili_ext count consistency; P2 — delta range;
%                         P4 — N_body upper bound; P5 — background-flow orthogonality;
%                         P7 — unified string/struct acceptance for
%                         intrinsic_curvature/active_moment/motor_torque;
%                         P9 — AbsTol/RelTol wording; Bugbot-fixed alpha_0
%                         custom-mode regression (empty initial_orientation).
%  Updated: 2026-07-13
%  Updated: 2026-09-04 — Pili_Matrix shape-parameter checks for types 2-5
%           (validate_pili_shape_params); v8.4.0 stall diagnostic uses the
%           RSS torsional drag 2*pi*mu*eps^2*L and free-bearing wording.
%  Updated: 2026-11-04 — v8.7.2: comment and message-text corrections only; no behavioural change.
%  Updated: 2026-11-12 — v9.0.0: enable_pili_brown / pili_brown_orders checks
%           (reject free_torsion; warn for curvature override / active moment /
%           background flow / no pili / orders > 2).
%  Updated: 2026-12-04 — N_body > 2000 warning quotes the memory of the dense
%           body mobility block and its Cholesky factor; message text only.
%  Updated: 2026-12-04 — warning for body-only Brownian noise on cells with
%           appendages (no change to accepted configurations).

if nargin < 2 || isempty(logf_h)
    logf_h = @(varargin) [];   % no-op fallback
end

% The message lists grow by a few entries inside loops over the pili; their
% final length is not known in advance, so preallocation does not apply.
%#ok<*AGROW>
errs  = {};
warns = {};
if isfield(cfg, 'root_gap_factor') && ~isempty(cfg.root_gap_factor)
    gf = cfg.root_gap_factor;
    if ~(isnumeric(gf) && isscalar(gf) && isfinite(gf) && gf >= 0)
        errs{end+1} = 'root_gap_factor must be a finite scalar >= 0.';
    end
end
has_dis = isfield(cfg, 'dis') ...
    || (isfield(cfg, 'custom_geometry') && isstruct(cfg.custom_geometry) && isfield(cfg.custom_geometry, 'dis')) ...
    || (isfield(cfg, 'body') && isstruct(cfg.body) && isfield(cfg.body, 'dis'));
if has_dis
    errs{end+1} = ['dis (absolute root-body gap) is not a user setting. ', ...
        'Set root_gap_factor instead; the gap is root_gap_factor * (eps_body + eps_pili).'];
end

%% ---- Geometry mode dispatch ----
geometry_mode = 'parametric';
if isfield(cfg, 'geometry_mode') && ~isempty(cfg.geometry_mode)
    if ischar(cfg.geometry_mode) || (isstring(cfg.geometry_mode) && isscalar(cfg.geometry_mode))
        geometry_mode = char(cfg.geometry_mode);
    else
        errs{end+1} = sprintf('geometry_mode must be ''parametric'' or ''custom'', got %s.', ...
            class(cfg.geometry_mode));
        geometry_mode = '';
    end
end
if ~isempty(geometry_mode) && ~any(strcmp(geometry_mode, {'parametric', 'custom'}))
    errs{end+1} = sprintf('geometry_mode must be ''parametric'' or ''custom'', got ''%s''.', ...
        geometry_mode);
end

if strcmp(geometry_mode, 'custom')
    %% ---- Custom geometry validation ----
    if ~isfield(cfg, 'custom_geometry') || isempty(cfg.custom_geometry)
        errs{end+1} = 'geometry_mode is ''custom'' but custom_geometry is not provided.';
    else
        [errs, warns] = validate_custom_geometry(cfg.custom_geometry, errs, warns);
    end

    % Enforce no-mixing: parametric-specific fields must NOT be set
    if isfield(cfg, 'minor_axis') && isnumeric(cfg.minor_axis) && ~isnan(cfg.minor_axis) && cfg.minor_axis > 0
        errs{end+1} = ['geometry_mode is ''custom'' but minor_axis is set. ', ...
                        'Parametric body parameters must not be used in custom mode.'];
    end
    if isfield(cfg, 'major_axis') && isnumeric(cfg.major_axis) && ~isnan(cfg.major_axis) && cfg.major_axis > 0
        errs{end+1} = ['geometry_mode is ''custom'' but major_axis is set. ', ...
                        'Parametric body parameters must not be used in custom mode.'];
    end
    if isfield(cfg, 'N_body') && isnumeric(cfg.N_body) && ~isnan(cfg.N_body) && cfg.N_body > 0
        errs{end+1} = ['geometry_mode is ''custom'' but N_body is set. ', ...
                        'Parametric body parameters must not be used in custom mode.'];
    end
    % v7.1: stricter check — any non-empty Pili_Matrix with actual columns is rejected
    if isfield(cfg, 'Pili_Matrix') && ~isempty(cfg.Pili_Matrix) && size(cfg.Pili_Matrix, 2) > 0
        errs{end+1} = ['geometry_mode is ''custom'' but Pili_Matrix is non-empty. ', ...
                        'Parametric pili parameters must not be used in custom mode.'];
    end

elseif strcmp(geometry_mode, 'parametric')
    %% ---- Parametric mode validation (existing checks) ----

    % initial_orientation is custom-mode-only
    if isfield(cfg, 'initial_orientation') && ~isempty(cfg.initial_orientation)
        errs{end+1} = ['initial_orientation is only supported in ', ...
                       'geometry_mode = ''custom''. In parametric mode, ', ...
                       'use alpha_0 instead.'];
    end

    % Enforce no-mixing: custom_geometry must NOT be set in parametric mode
    if isfield(cfg, 'custom_geometry') && ~isempty(cfg.custom_geometry)
        errs{end+1} = ['geometry_mode is ''parametric'' but custom_geometry is set. ', ...
                        'Custom geometry parameters must not be used in parametric mode.'];
    end

    % Body geometry (guarded field access; reject NaN/Inf/non-scalar)
    minor_valid = false;
    if isfield(cfg, 'minor_axis') && ~isempty(cfg.minor_axis)
        if ~isnumeric(cfg.minor_axis) || ~isscalar(cfg.minor_axis) || ...
                ~isfinite(cfg.minor_axis) || cfg.minor_axis <= 0
            errs{end+1} = 'minor_axis must be a finite scalar > 0.';
        else
            minor_valid = true;
        end
    end
    if isfield(cfg, 'major_axis') && ~isempty(cfg.major_axis)
        if ~isnumeric(cfg.major_axis) || ~isscalar(cfg.major_axis) || ...
                ~isfinite(cfg.major_axis) || cfg.major_axis <= 0
            errs{end+1} = 'major_axis must be a finite scalar > 0.';
        elseif minor_valid && cfg.major_axis < cfg.minor_axis
            errs{end+1} = sprintf('major_axis (%.2e) must be >= minor_axis (%.2e).', ...
                cfg.major_axis, cfg.minor_axis);
        end
    end
    if isfield(cfg, 'N_body') && ~isempty(cfg.N_body)
        if ~isnumeric(cfg.N_body) || ~isscalar(cfg.N_body) || ...
                ~isfinite(cfg.N_body) || cfg.N_body < 10
            errs{end+1} = sprintf('N_body must be a finite scalar >= 10 (got %s).', ...
                mat2str(cfg.N_body));
        elseif cfg.N_body > 2000
            % P4: the dense 3N x 3N body mobility block and its Cholesky factor
            % (build_body_precomp) hold 2 * 8 * (3N)^2 bytes
            warns{end+1} = sprintf(['N_body = %d > 2000: the dense body mobility block ', ...
                'and its Cholesky factor need ~%.0f MB.'], ...
                cfg.N_body, 2 * 8 * (3 * cfg.N_body)^2 / 1e6);
        end
    end

    % Pili matrix (only if non-empty)
    PM = [];
    if isfield(cfg, 'Pili_Matrix')
        PM = cfg.Pili_Matrix;
    end
    if ~isempty(PM)
        if size(PM, 1) ~= 8
            errs{end+1} = sprintf('Pili_Matrix must have exactly 8 rows, got %d.', size(PM, 1));
        else
            for kk = 1:size(PM, 2)
                if ~isfinite(PM(2, kk)) || PM(2, kk) <= 0
                    errs{end+1} = sprintf('Pili %d: length (row 2) must be finite and > 0, got %g.', ...
                        kk, PM(2, kk));
                end
                if ~all(isfinite(PM(3:4, kk)))
                    errs{end+1} = sprintf('Pili %d: deflection angles (rows 3-4) must be finite.', kk);
                end
                if ~isfinite(PM(8, kk)) || PM(8, kk) < 1 || PM(8, kk) > 14 || floor(PM(8, kk)) ~= PM(8, kk)
                    errs{end+1} = sprintf('Pili %d: attachment site (row 8) must be integer 1-14, got %g.', ...
                        kk, PM(8, kk));
                end
                if ~isfinite(PM(1, kk)) || PM(1, kk) < 1 || PM(1, kk) > 5 || floor(PM(1, kk)) ~= PM(1, kk)
                    errs{end+1} = sprintf('Pili %d: type (row 1) must be integer 1-5, got %g.', ...
                        kk, PM(1, kk));
                else
                    % Shape parameters (rows 5-7) required by types 2-5.
                    % parse_pili_config fills missing entries with NaN, which
                    % previously surfaced only as an opaque concatenation
                    % error deep inside pili_type_building.
                    errs = validate_pili_shape_params(PM(:, kk), kk, errs);
                end
            end
        end
    end

    % Pili duplicate attachment sites
    if ~isempty(PM) && size(PM, 1) >= 8 && size(PM, 2) > 1
        sites = PM(8, :);
        [u_sites, ~, ic] = unique(sites);
        counts = accumarray(ic, 1);
        if any(counts > 1)
            dup_sites = u_sites(counts > 1);
            warns{end+1} = sprintf('Duplicate pili attachment sites detected: %s.', ...
                mat2str(dup_sites));
        end
    end

    % Per-pili: intrinsic curvature and active moment
    M_pili = size(PM, 2);
    if isfield(cfg, 'pili_ext') && M_pili > 0
        % P1: explicit count consistency — silent fallback in init_coupled_params
        % would otherwise mask user config errors.
        if numel(cfg.pili_ext) ~= M_pili
            errs{end+1} = sprintf(['pili_ext count (%d) != Pili_Matrix column count (%d). ', ...
                'Each pilus must have a matching pili_ext entry (use parse_pili_config ', ...
                'or provide exactly %d entries).'], numel(cfg.pili_ext), M_pili, M_pili);
        else
            % Build aux struct for the motor-speed diagnostic (parametric mode):
            % pili lengths sit in row 2 of Pili_Matrix in microns.
            aux.pili_lengths_m = PM(2, 1:M_pili) * 1e-6;       % [1 x M_pili] in m
            aux.r_pili         = cfg.r_pili;
            aux.hydro_radius_factor = sqrt(2);
            if isfield(cfg, 'hydro_radius_factor') && isnumeric(cfg.hydro_radius_factor) ...
                    && isscalar(cfg.hydro_radius_factor) && isfinite(cfg.hydro_radius_factor) ...
                    && cfg.hydro_radius_factor > 0
                aux.hydro_radius_factor = cfg.hydro_radius_factor;
            end
            aux.mu             = cfg.mu;
            [errs, warns] = validate_pili_ext(cfg.pili_ext, M_pili, errs, warns, aux);
        end
    end

    if M_pili == 0 && isfield(cfg, 'pili_ext') && ~isempty(cfg.pili_ext)
        warns{end+1} = 'pili_ext is non-empty but no pili are defined (Pili_Matrix is empty).';
    end
end

%% ---- Per-pili extended field validation for custom mode ----
if strcmp(geometry_mode, 'custom') ...
        && isfield(cfg, 'pili_ext') && ~isempty(cfg.pili_ext) ...
        && isfield(cfg, 'custom_geometry') && isstruct(cfg.custom_geometry) ...
        && isfield(cfg.custom_geometry, 'pili') && ~isempty(cfg.custom_geometry.pili)
    M_pili_custom_expected = numel(cfg.custom_geometry.pili);
    % P1: count consistency for custom mode
    if numel(cfg.pili_ext) ~= M_pili_custom_expected
        errs{end+1} = sprintf(['pili_ext count (%d) != custom_geometry.pili count (%d). ', ...
            'Each custom pilus must have a matching pili_ext entry.'], ...
            numel(cfg.pili_ext), M_pili_custom_expected);
    else
        % Custom mode: pili lengths require reading user files; skip the
        % motor-speed diagnostic in the validator.  run_simulation still
        % logs each pilus length and segment count after initialisation.
        aux_custom = struct();    % empty -> no motor-speed check inside validator
        [errs, warns] = validate_pili_ext(cfg.pili_ext, M_pili_custom_expected, errs, warns, aux_custom);
    end
end

%% ---- Common validations (both modes) ----

% Simulation time
t_obs_valid = false;
if isfield(cfg, 'T_obs') && ~isempty(cfg.T_obs)
    if ~isnumeric(cfg.T_obs) || ~isscalar(cfg.T_obs) || ~isfinite(cfg.T_obs) || cfg.T_obs <= 0
        errs{end+1} = 'T_obs must be a finite scalar > 0.';
    else
        t_obs_valid = true;
    end
end
if isfield(cfg, 'dt') && ~isempty(cfg.dt)
    if ~isnumeric(cfg.dt) || ~isscalar(cfg.dt) || ~isfinite(cfg.dt) || cfg.dt <= 0
        errs{end+1} = 'dt (output time step) must be a finite scalar > 0.';
    elseif t_obs_valid && cfg.dt > cfg.T_obs
        errs{end+1} = sprintf('dt = %g > T_obs = %g: output step exceeds total time.', ...
            cfg.dt, cfg.T_obs);
    end
end

% Material
if isfield(cfg, 'E') && ~isempty(cfg.E)
    if ~isnumeric(cfg.E) || ~isscalar(cfg.E) || ~isfinite(cfg.E) || cfg.E <= 0
        errs{end+1} = 'Young''s modulus E must be a finite scalar > 0.';
    end
end
if isfield(cfg, 'r_pili') && ~isempty(cfg.r_pili)
    if ~isnumeric(cfg.r_pili) || ~isscalar(cfg.r_pili) || ~isfinite(cfg.r_pili) || cfg.r_pili <= 0
        errs{end+1} = 'Pili radius r_pili must be a finite scalar > 0.';
    end
end
if isfield(cfg, 'hydro_radius_factor') && ~isempty(cfg.hydro_radius_factor)
    hrf = cfg.hydro_radius_factor;
    if ~(isnumeric(hrf) && isscalar(hrf) && isfinite(hrf) && hrf > 0)
        errs{end+1} = 'hydro_radius_factor (eps_pili / r_pili) must be a positive finite scalar.';
    elseif hrf < 1 || hrf > 3
        warns{end+1} = sprintf(['hydro_radius_factor = %g is outside [1, 3]; the physically ', ...
            'motivated values are sqrt(2) = 1.414 (exact cylinder twist drag, default) and ', ...
            'sqrt(e) = 1.649 (exact translation vs slender-body theory).'], hrf);
    end
end
if isfield(cfg, 'sigma_p') && ~isempty(cfg.sigma_p)
    if ~isnumeric(cfg.sigma_p) || ~isscalar(cfg.sigma_p) || ~isfinite(cfg.sigma_p) || ...
            cfg.sigma_p < 0 || cfg.sigma_p >= 0.5
        errs{end+1} = sprintf('Poisson ratio sigma_p = %s outside valid finite range [0, 0.5).', ...
            mat2str(cfg.sigma_p));
    end
end

% Fluid
if isfield(cfg, 'mu') && ~isempty(cfg.mu)
    if ~isnumeric(cfg.mu) || ~isscalar(cfg.mu) || ~isfinite(cfg.mu) || cfg.mu <= 0
        errs{end+1} = 'Dynamic viscosity mu must be a finite scalar > 0.';
    end
end

% Numerics
if isfield(cfg, 'tlim') && ~isempty(cfg.tlim)
    if ~isnumeric(cfg.tlim) || ~isscalar(cfg.tlim) || ~isfinite(cfg.tlim) || cfg.tlim <= 0
        errs{end+1} = 'ODE timeout tlim must be a finite scalar > 0.';
    end
end
if isfield(cfg, 'animation_fps') && ~isempty(cfg.animation_fps)
    if ~isnumeric(cfg.animation_fps) || ~isscalar(cfg.animation_fps) || ...
            ~isfinite(cfg.animation_fps) || cfg.animation_fps <= 0
        errs{end+1} = 'animation_fps must be a finite scalar > 0.';
    end
end

% P2: delta (Euler-angle singularity threshold) — reject NaN/Inf/<=0; warn > pi/4
if isfield(cfg, 'delta') && ~isempty(cfg.delta)
    if ~isnumeric(cfg.delta) || ~isscalar(cfg.delta) || ~isfinite(cfg.delta) || cfg.delta <= 0
        errs{end+1} = sprintf('delta = %s must be a finite scalar > 0 (Euler-angle singularity margin).', ...
            mat2str(cfg.delta));
    elseif cfg.delta > pi/4 + 1e-12
        warns{end+1} = sprintf(['delta = %g > pi/4 (%.4f): singularity event may trigger ', ...
            'prematurely, shrinking the ODE integration step. Recommended: pi/20 ~ pi/6 ', ...
            '(up to pi/4 for soft large-deflection runs).'], ...
            cfg.delta, pi/4);
    elseif cfg.delta < pi/10 - 1e-12 ...
            && isfield(cfg, 'seg_per_um') && isnumeric(cfg.seg_per_um) ...
            && ~isempty(cfg.seg_per_um) && cfg.seg_per_um >= 20
        warns{end+1} = sprintf(['delta = %g < pi/10 with fine mesh (seg_per_um = %g >= 20): ', ...
            'polar-angle approach may shrink ode15s steps. Consider delta = pi/6 (delta_frac = 6).'], ...
            cfg.delta, cfg.seg_per_um);
    end
end

% P6 / A1: alpha_0 range — moved here from init_coupled_params so all
% parameter errors are reported in one pass.
%   - parametric mode: alpha_0 is always consumed to build q_0_init.
%   - custom mode + empty initial_orientation: alpha_0 is consumed as a
%     fallback (init_coupled_params, "Legacy alpha_0 path"), so the range
%     must hold.
%   - custom mode + non-empty initial_orientation: alpha_0 is ignored
%     (a warning is emitted by init_coupled_params), so no range check
%     is needed here.
alpha0_used = false;
if strcmp(geometry_mode, 'parametric')
    alpha0_used = true;
elseif strcmp(geometry_mode, 'custom') ...
        && (~isfield(cfg, 'initial_orientation') || isempty(cfg.initial_orientation))
    alpha0_used = true;
end
if alpha0_used && isfield(cfg, 'alpha_0') && ~isempty(cfg.alpha_0)
    if ~isnumeric(cfg.alpha_0) || ~isscalar(cfg.alpha_0) || ~isfinite(cfg.alpha_0) || ...
            cfg.alpha_0 < -pi/2 || cfg.alpha_0 > pi/2
        errs{end+1} = sprintf('alpha_0 = %s rad must be a finite scalar in [-pi/2, pi/2].', ...
            mat2str(cfg.alpha_0));
    end
end

% Brownian
if isfield(cfg, 'enable_brown') && logical(cfg.enable_brown)
    if isfield(cfg, 'dt_B') && ~isempty(cfg.dt_B)
        if ~isnumeric(cfg.dt_B) || ~isscalar(cfg.dt_B) || ~isfinite(cfg.dt_B) || cfg.dt_B <= 0
            errs{end+1} = 'Brownian time step dt_B must be a finite scalar > 0 when enable_brown = true.';
        end
    end
    if ~isfield(cfg, 'Temper') || ~isnumeric(cfg.Temper) || ~isscalar(cfg.Temper) || ...
            ~isfinite(cfg.Temper) || cfg.Temper <= 0
        errs{end+1} = 'Temper must be a finite positive temperature [K] when enable_brown = true.';
    end
end

%% ---- Warnings (both modes) ----

if strcmp(geometry_mode, 'parametric') && isfield(cfg, 'N_body') ...
        && isnumeric(cfg.N_body) && ~isnan(cfg.N_body) ...
        && cfg.N_body >= 10 && cfg.N_body < 100
    warns{end+1} = sprintf('N_body = %d < 100: hydrodynamic accuracy may be poor.', cfg.N_body);
end

if isfield(cfg, 'seg_per_um') && isnumeric(cfg.seg_per_um) ...
        && ~isempty(cfg.seg_per_um) && cfg.seg_per_um < 5
    warns{end+1} = sprintf('seg_per_um = %d < 5: RSS accuracy may be severely degraded.', ...
        cfg.seg_per_um);
end

if isfield(cfg, 'rho_bac') && isnumeric(cfg.rho_bac) && ~isempty(cfg.rho_bac) ...
        && isfield(cfg, 'rho_fluid') && isnumeric(cfg.rho_fluid) && ~isempty(cfg.rho_fluid) ...
        && cfg.rho_bac <= cfg.rho_fluid
    warns{end+1} = sprintf('rho_bac (%.1f) <= rho_fluid (%.3f): bacterium will not sink.', ...
        cfg.rho_bac, cfg.rho_fluid);
end

% P9: improved wording — make it clear that 1e-6 ~ 1e-3 is the recommended
% range, so the default 1e-4 is not mistaken for "out of range".
if isfield(cfg, 'AbsTol') && isnumeric(cfg.AbsTol) && ~isempty(cfg.AbsTol)
    if cfg.AbsTol <= 0 || cfg.AbsTol > 1
        warns{end+1} = sprintf(['AbsTol = %g outside valid range (0, 1]. ', ...
            'Recommended: 1e-6 ~ 1e-3 for double-precision ODE accuracy.'], cfg.AbsTol);
    end
end
if isfield(cfg, 'RelTol') && isnumeric(cfg.RelTol) && ~isempty(cfg.RelTol)
    if cfg.RelTol <= 0 || cfg.RelTol > 1
        warns{end+1} = sprintf(['RelTol = %g outside valid range (0, 1]. ', ...
            'Recommended: 1e-6 ~ 1e-3 for double-precision ODE accuracy.'], cfg.RelTol);
    end
end

if isfield(cfg, 'enable_brown') && logical(cfg.enable_brown) ...
        && isfield(cfg, 'dt_B') && isnumeric(cfg.dt_B) && ~isempty(cfg.dt_B) ...
        && isfield(cfg, 'dt') && isnumeric(cfg.dt) && ~isempty(cfg.dt) ...
        && cfg.dt_B > 0 && cfg.dt_B > cfg.dt
    warns{end+1} = sprintf(['dt_B = %g > dt = %g: Brownian step exceeds output step; ', ...
        'sub-interval samples fall inside held-force intervals and can bias naive ', ...
        'equipartition averages low.'], cfg.dt_B, cfg.dt);
end

% dt_B vs. Stokes-Einstein (only in parametric mode where major_axis is known)
if isfield(cfg, 'enable_brown') && logical(cfg.enable_brown) ...
        && isfield(cfg, 'dt_B') && isnumeric(cfg.dt_B) && ~isempty(cfg.dt_B) && cfg.dt_B > 0 ...
        && isfield(cfg, 'Temper') && isnumeric(cfg.Temper) && ~isempty(cfg.Temper) ...
            && isfinite(cfg.Temper) && cfg.Temper > 0 ...
        && isfield(cfg, 'mu') && isnumeric(cfg.mu) && ~isempty(cfg.mu) && cfg.mu > 0 ...
        && isfield(cfg, 'major_axis') && isnumeric(cfg.major_axis) && ~isnan(cfg.major_axis) && cfg.major_axis > 0 ...
        && isfield(cfg, 'minor_axis') && isnumeric(cfg.minor_axis) && ~isnan(cfg.minor_axis) && cfg.minor_axis > 0
    kB    = 1.380649e-23;
    a_eff = max(cfg.major_axis, cfg.minor_axis);
    D_T   = kB * cfg.Temper / (6 * pi * cfg.mu * a_eff);
    D_R   = kB * cfg.Temper / (8 * pi * cfg.mu * a_eff^3);
    tau_trans = a_eff^2 / D_T;
    tau_rot   = 1 / (2 * D_R);   % first-order orientational correlation time
    tau_min   = min(tau_trans, tau_rot);
    if isfinite(tau_min) && tau_min > 0 && cfg.dt_B > 0.1 * tau_min
        warns{end+1} = sprintf(['dt_B = %.3g s exceeds 10%% of estimated ', ...
            'min(tau_trans, tau_rot) ~ %.3g s (Stokes-Einstein with a = %.2g m). ', ...
            'Consider dt_B <= %.3g s for accurate Brownian statistics.'], ...
            cfg.dt_B, tau_min, a_eff, 0.1 * tau_min);
    end
end

% Background flow
if isfield(cfg, 'background_flow') && isstruct(cfg.background_flow)
    bg = cfg.background_flow;
    valid_bg = {'off', 'uniform', 'shear_z'};
    bg_type = 'off';
    if isfield(bg, 'type') && ~isempty(bg.type)
        bg_type = char(bg.type);
    end
    if ~any(strcmp(bg_type, valid_bg))
        errs{end+1} = sprintf('background_flow.type must be one of {off, uniform, shear_z}, got ''%s''.', bg_type);
    end
    if ~strcmp(bg_type, 'off')
        if ~isfield(bg, 'U_max') || ~isnumeric(bg.U_max) || ~isscalar(bg.U_max) || ...
                ~isfinite(bg.U_max) || bg.U_max <= 0
            errs{end+1} = 'background_flow.U_max must be a finite scalar > 0 when flow is enabled.';
        end
        direction_valid = isfield(bg, 'direction') && isnumeric(bg.direction) ...
            && isreal(bg.direction) && numel(bg.direction) == 3 ...
            && all(isfinite(bg.direction(:))) && norm(bg.direction(:)) > 1e-30;
        if ~strcmp(bg_type, 'off') && ~direction_valid
            errs{end+1} = ['background_flow.direction must be a finite, real, ', ...
                'non-zero 3-element vector when flow is enabled.'];
        end
        if strcmp(bg_type, 'shear_z')
            if ~isfield(bg, 'shear_height_m') || ~isnumeric(bg.shear_height_m) || ...
                    ~isscalar(bg.shear_height_m) || ~isfinite(bg.shear_height_m) || bg.shear_height_m <= 0
                errs{end+1} = 'background_flow.shear_height_m must be a finite scalar > 0 for shear_z flow.';
            end
            shear_axis_valid = isfield(bg, 'shear_axis') && isnumeric(bg.shear_axis) ...
                && isreal(bg.shear_axis) && numel(bg.shear_axis) == 3 ...
                && all(isfinite(bg.shear_axis(:))) && norm(bg.shear_axis(:)) > 1e-30;
            if ~shear_axis_valid
                errs{end+1} = ['background_flow.shear_axis must be a finite, real, ', ...
                    'non-zero 3-element vector for shear_z flow.'];
            elseif direction_valid
                d_hat = bg.direction(:) / norm(bg.direction(:));
                s_hat = bg.shear_axis(:) / norm(bg.shear_axis(:));
                cos_ang = dot(d_hat, s_hat);
                if abs(cos_ang) > 1e-12
                    errs{end+1} = sprintf(['background_flow.direction and shear_axis must ', ...
                        'be orthogonal for incompressible shear_z flow; ', ...
                        'abs(dot(d_hat,s_hat)) = %.3e > 1e-12.'], abs(cos_ang));
                end
            end
        end
    end
    if ~strcmp(bg_type, 'off') && isfield(cfg, 'enable_brown') && logical(cfg.enable_brown)
        warns{end+1} = ['Background flow + Brownian: flow is deterministic; ' ...
            'diffusion tensor computed without flow contribution.'];
    end
end

% Pilus thermal fluctuations (v9.0.0)
if isfield(cfg, 'enable_pili_brown') && ~isempty(cfg.enable_pili_brown) ...
        && logical(cfg.enable_pili_brown)
    if ~(isfield(cfg, 'enable_brown') && logical(cfg.enable_brown))
        errs{end+1} = ['enable_pili_brown = true requires enable_brown = true ', ...
            '(body Brownian must be on for the joint sampler).'];
    end
    orders = 2;
    if isfield(cfg, 'pili_brown_orders') && ~isempty(cfg.pili_brown_orders)
        orders = cfg.pili_brown_orders;
    end
    if isfield(cfg, 'pili_brown_tau_cut_s') && ~isempty(cfg.pili_brown_tau_cut_s)
        tc_val = cfg.pili_brown_tau_cut_s;
        if ~(isnumeric(tc_val) && isscalar(tc_val) && isfinite(tc_val) && tc_val > 0)
            errs{end+1} = 'pili_brown_tau_cut_s must be a positive finite scalar [s].';
        end
    end
    if ~(isnumeric(orders) && isscalar(orders) && isfinite(orders) ...
            && orders >= 1 && orders == floor(orders))
        errs{end+1} = 'pili_brown_orders must be a positive integer.';
    elseif orders > 2 && ~(isfield(cfg, 'pili_brown_tau_cut_s') && ~isempty(cfg.pili_brown_tau_cut_s))
        warns{end+1} = sprintf(['pili_brown_orders = %g > 2: only the first two ', ...
            'bending orders have been verified; a shorter Brownian interval is needed.'], orders);
    end
    n_pili = 0;
    if strcmp(geometry_mode, 'custom')
        if isfield(cfg, 'custom_geometry') && isstruct(cfg.custom_geometry) ...
                && isfield(cfg.custom_geometry, 'pili')
            n_pili = numel(cfg.custom_geometry.pili);
        end
    elseif isfield(cfg, 'Pili_Matrix') && ~isempty(cfg.Pili_Matrix)
        n_pili = size(cfg.Pili_Matrix, 2);
    end
    if n_pili == 0
        warns{end+1} = ['enable_pili_brown = true but the cell has no pili; ', ...
            'the body-only Brownian scheme will be used.'];
    end
    if isfield(cfg, 'background_flow') && isstruct(cfg.background_flow)
        bg_t = 'off';
        if isfield(cfg.background_flow, 'type') && ~isempty(cfg.background_flow.type)
            bg_t = char(cfg.background_flow.type);
        end
        if ~strcmp(bg_t, 'off')
            warns{end+1} = ['enable_pili_brown = true with a background flow: the thermal modes are ', ...
                'those of the quiescent stress-free state.'];
        end
    end
    % The scheme is built and validated for passive, naturally straight,
    % clamped filaments.  A free-torsion root adds a spin coordinate that is
    % neither thermalised nor held; the joint mobility then loses symmetry
    % and definiteness as soon as the filament bends, so it is rejected.
    pe_all = collect_pili_ext(cfg);
    n_free = 0;  n_shape = 0;  n_active = 0;
    for kk = 1:numel(pe_all)
        if strcmp(ext_type(pe_all(kk), 'root_coupling', 'clamped'), 'free_torsion')
            n_free = n_free + 1;
        end
        if any(strcmp(ext_type(pe_all(kk), 'intrinsic_curvature', 'frozen'), {'constant', 'helix'}))
            n_shape = n_shape + 1;
        end
        if ~strcmp(ext_type(pe_all(kk), 'active_moment', 'off'), 'off')
            n_active = n_active + 1;
        end
    end
    if n_free > 0
        errs{end+1} = sprintf(['enable_pili_brown = true is not supported with root_coupling = ', ...
            'free_torsion (%d filament(s)): the thermal scheme requires clamped roots. Use ', ...
            'enable_pili_brown = false (body-only Brownian scheme) for rotating flagella.'], n_free);
    end
    if n_shape > 0
        warns{end+1} = sprintf(['enable_pili_brown = true with an intrinsic_curvature override ', ...
            '(%d filament(s)): the thermal modes are computed at the initial state, which is not ', ...
            'the stress-free shape; the scheme is validated for naturally straight filaments only.'], n_shape);
    end
    if n_active > 0
        warns{end+1} = sprintf(['enable_pili_brown = true with an active moment (%d filament(s)): ', ...
            'the thermal modes are those of the passive rest state; the scheme is validated for ', ...
            'passive filaments only.'], n_active);
    end
    % Parametric curved pili (types 2-5: parabolic, circular, sinusoidal, spiral)
    if ~strcmp(geometry_mode, 'custom') && isfield(cfg, 'Pili_Matrix') ...
            && ~isempty(cfg.Pili_Matrix) && size(cfg.Pili_Matrix, 1) >= 1
        n_curved_type = nnz(cfg.Pili_Matrix(1, :) > 1);
        if n_curved_type > 0
            warns{end+1} = sprintf(['enable_pili_brown = true with curved parametric pilus ', ...
                'geometry (%d filament(s) with type > 1): the thermal centreline-load scheme ', ...
                'is validated for naturally straight filaments only.'], n_curved_type);
        end
    end
    % Optional per-pilus thermal RNG seeds validation
    if isfield(cfg, 'brown_pili_rng_seeds') && ~isempty(cfg.brown_pili_rng_seeds) && n_pili > 0
        ps_raw = cfg.brown_pili_rng_seeds;
        if ~isnumeric(ps_raw) || numel(ps_raw) ~= n_pili || ...
                any(~isfinite(ps_raw(:))) || any(ps_raw(:) <= 0) || ...
                any(ps_raw(:) ~= floor(ps_raw(:)))
            errs{end+1} = sprintf(['brown_pili_rng_seeds must be %d positive finite integer ', ...
                'seed(s) (one per pilus).'], n_pili);
        else
            ps_vec = round(double(ps_raw(:)'));
            if numel(unique(ps_vec)) ~= n_pili
                errs{end+1} = 'brown_pili_rng_seeds entries must all be distinct.';
            elseif isfield(cfg, 'brown_rng_seed') && isnumeric(cfg.brown_rng_seed) ...
                    && isscalar(cfg.brown_rng_seed) && isfinite(cfg.brown_rng_seed) ...
                    && cfg.brown_rng_seed > 0 && any(ps_vec == round(double(cfg.brown_rng_seed)))
                errs{end+1} = 'brown_pili_rng_seeds must not collide with brown_rng_seed.';
            end
        end
    end
end

% Body-only Brownian noise (Tier 1) on a cell with appendages.  The thermal
% force is drawn from the instantaneous mobility, whereas bending modes faster
% than dt_B relax within the interval, so drift and diffusion are exact only
% for rigid bodies.
if isfield(cfg, 'enable_brown') && ~isempty(cfg.enable_brown) && logical(cfg.enable_brown) ...
        && ~(isfield(cfg, 'enable_pili_brown') && ~isempty(cfg.enable_pili_brown) ...
             && logical(cfg.enable_pili_brown))
    n_app = 0;
    if strcmp(geometry_mode, 'custom')
        if isfield(cfg, 'custom_geometry') && isstruct(cfg.custom_geometry) ...
                && isfield(cfg.custom_geometry, 'pili')
            n_app = numel(cfg.custom_geometry.pili);
        end
    elseif isfield(cfg, 'Pili_Matrix') && ~isempty(cfg.Pili_Matrix)
        n_app = size(cfg.Pili_Matrix, 2);
    end
    if n_app > 0
        warns{end+1} = sprintf(['Body-only Brownian noise (Tier 1) on a cell with %d appendage(s): ', ...
            'the thermal force is drawn from the instantaneous mobility, so the realised drift and ', ...
            'diffusion are exact only for rigid bodies and depend on dt_B relative to the bending ', ...
            'relaxation times. Use brownian.pili_thermal (passive clamped filaments) for quantitative ', ...
            'Brownian statistics.'], n_app);
    end
end

%% ---- Report ----

for i = 1:numel(warns)
    logf_h('[VALIDATE] WARNING: %s\n', warns{i});
    warning('validate_params:SuboptimalValue', '%s', warns{i});
end

if ~isempty(errs)
    % P10: build the aggregated message with sprintf in one pass instead of
    % cellfun + strjoin, which avoids the intermediate cell allocation when
    % the error list is long (e.g. per-pilus errors across many pili).
    msg_parts = cell(numel(errs), 1);
    for i = 1:numel(errs)
        msg_parts{i} = sprintf('  - %s', errs{i});
    end
    msg = strjoin(msg_parts, newline);
    % Log before throwing: run_simulation.m wraps this call in try/catch
    % and will also record the exception, but logging here guarantees the
    % failure reason reaches simulation.log even for direct callers that
    % invoke validate_simulation_params without that wrapper.
    logf_h('[VALIDATE] ERROR: parameter validation failed with %d error(s):\n%s\n', numel(errs), msg);
    error('validate_params:InvalidParams', ...
        'Parameter validation failed with %d error(s):\n%s', numel(errs), msg);
end

end


%% ==================== Local helper functions ====================

function errs = validate_pili_shape_params(pm_col, kk, errs)
%VALIDATE_PILI_SHAPE_PARAMS  Check Pili_Matrix rows 5-7 against the type.
%
%  Mirrors the parameter usage in pili_type_building.m:
%    type 2 (parabolic) : PM(5) = K       curvature scale, K > 0, K*L_um <= 4
%                         (the arc-length polynomial is fitted on [0, 4])
%    type 3 (circular)  : PM(5) = angle   subtended angle [rad], 0 < angle <= 2*pi
%    type 4 (sinusoidal): PM(5) = a, PM(6) = b   (finite)
%    type 5 (spiral)    : PM(5) = a, PM(6) = b, PM(7) = c   (finite)
%  parse_pili_config stores unspecified shape parameters as NaN.

    pili_type = pm_col(1);
    L_um      = pm_col(2);
    sp        = pm_col(5:7);

    switch pili_type
        case 1
            % linear: no shape parameters required
        case 2
            if ~isfinite(sp(1)) || sp(1) <= 0
                errs{end+1} = sprintf(['Pili %d: parabolic type requires shape_params(1) = K > 0 ', ...
                    '(curvature scale), got %s.'], kk, num2str(sp(1)));
            elseif isfinite(L_um) && sp(1) * L_um > 4
                errs{end+1} = sprintf(['Pili %d: parabolic type requires K * length_um <= 4 ', ...
                    '(arc-length polynomial fitted on [0, 4]), got K*L = %.3f.'], kk, sp(1) * L_um);
            end
        case 3
            if ~isfinite(sp(1)) || sp(1) <= 0 || sp(1) > 2*pi
                errs{end+1} = sprintf(['Pili %d: circular type requires shape_params(1) = ', ...
                    'subtended angle in (0, 2*pi] rad, got %s.'], kk, num2str(sp(1)));
            end
        case 4
            if ~all(isfinite(sp(1:2)))
                errs{end+1} = sprintf(['Pili %d: sinusoidal type requires finite shape_params ', ...
                    '[a, b] (amplitude growth, wavenumber), got %s.'], kk, mat2str(sp(1:2)'));
            end
        case 5
            if ~all(isfinite(sp(1:3)))
                errs{end+1} = sprintf(['Pili %d: spiral type requires finite shape_params ', ...
                    '[a, b, c] (radial growth, axial pitch, angular rate), got %s.'], kk, mat2str(sp'));
            elseif sp(1) == 0 && sp(2) == 0
                errs{end+1} = sprintf(['Pili %d: spiral type with a = 0 and b = 0 is degenerate ', ...
                    '(zero arc length).'], kk);
            end
    end
end

function pe = collect_pili_ext(cfg)
%COLLECT_PILI_EXT  Per-pilus extension structs of the configuration (may be empty)
    pe = struct([]);
    if isfield(cfg, 'pili_ext') && isstruct(cfg.pili_ext) && ~isempty(cfg.pili_ext)
        pe = cfg.pili_ext(:);
    end
end

function t = ext_type(pe, field, default_type)
%EXT_TYPE  Type string of one per-pilus extension field (string or struct with .type)
    t = default_type;
    if ~isfield(pe, field) || isempty(pe.(field))
        return;
    end
    val = pe.(field);
    if ischar(val) || isstring(val)
        t = char(val);
    elseif isstruct(val) && isfield(val, 'type') && ~isempty(val.type)
        t = char(val.type);
    end
end

function [errs, warns] = validate_pili_ext(pili_ext, M_pili, errs, warns, aux)
%VALIDATE_PILI_EXT  Validate per-pilus extended fields (intrinsic_curvature,
%                   active_moment, root_coupling, motor_torque).
%
%  Used by both the parametric branch (M_pili = size(Pili_Matrix, 2))
%  and the custom branch (M_pili = numel(custom_geometry.pili)).
%
%  aux (optional) is a struct with auxiliary info used for the
%  motor-speed diagnostic on free_torsion + constant motors.  Fields:
%    .pili_lengths_m  - [1 x M_pili] pili total lengths [m]
%    .r_pili          - pili radius [m]
%    .hydro_radius_factor - eps_pili / r_pili of the hydrodynamic regularisation
%                      (optional; default sqrt(2))
%    .mu              - dynamic viscosity [Pa*s]
%  An empty aux disables the motor-speed check (used by the custom-mode
%  call where centreline lengths require reading the user files).

    if nargin < 5
        aux = struct();
    end

    valid_ic = {'frozen', 'zero', 'constant', 'helix'};
    valid_am = {'off', 'traveling_wave', 'custom'};
    valid_rc = {'clamped', 'free_torsion'};
    valid_mt = {'off', 'constant'};

    aux_has_lengths = isstruct(aux) && isfield(aux, 'pili_lengths_m') && ...
                      isfield(aux, 'r_pili') && isfield(aux, 'mu') && ...
                      ~isempty(aux.pili_lengths_m);

    for kk = 1:min(numel(pili_ext), M_pili)
        pe = pili_ext(kk);

        % ---- Intrinsic curvature ----
        % P7: unified string/struct acceptance (same as motor_torque).
        if isfield(pe, 'intrinsic_curvature') && ~isempty(pe.intrinsic_curvature)
            ic_val = pe.intrinsic_curvature;
            if ischar(ic_val) || isstring(ic_val)
                ic_val = struct('type', char(ic_val));
            end
            if isstruct(ic_val) && isfield(ic_val, 'type')
                ic_type = char(ic_val.type);
            else
                ic_type = '';
            end
            if ~any(strcmp(ic_type, valid_ic))
                errs{end+1} = sprintf(['Pili %d: intrinsic_curvature type must be ', ...
                    'one of {frozen, zero, constant, helix}, got ''%s''.'], kk, ic_type);
            end
            if strcmp(ic_type, 'constant')
                if isstruct(ic_val) && isfield(ic_val, 'kappa')
                    if ~isnumeric(ic_val.kappa) || numel(ic_val.kappa) ~= 3 || any(~isfinite(ic_val.kappa(:)))
                        errs{end+1} = sprintf(['Pili %d: intrinsic_curvature.kappa must be ', ...
                            'a finite numeric 3-element vector.'], kk);
                    end
                else
                    errs{end+1} = sprintf(['Pili %d: intrinsic_curvature ''constant'' ', ...
                        'requires .kappa field.'], kk);
                end
            end
            if strcmp(ic_type, 'helix')
                if isstruct(ic_val) && isfield(ic_val, 'kappa_d2') && isfield(ic_val, 'kappa_d3')
                    if ~isnumeric(ic_val.kappa_d2) || ~isscalar(ic_val.kappa_d2) || ~isfinite(ic_val.kappa_d2)
                        errs{end+1} = sprintf(['Pili %d: intrinsic_curvature.kappa_d2 must be ', ...
                            'a finite scalar.'], kk);
                    end
                    if ~isnumeric(ic_val.kappa_d3) || ~isscalar(ic_val.kappa_d3) || ~isfinite(ic_val.kappa_d3)
                        errs{end+1} = sprintf(['Pili %d: intrinsic_curvature.kappa_d3 must be ', ...
                            'a finite scalar.'], kk);
                    end
                else
                    errs{end+1} = sprintf(['Pili %d: intrinsic_curvature ''helix'' ', ...
                        'requires .kappa_d2 and .kappa_d3 fields.'], kk);
                end
            end
        end

        % ---- Active moment ----
        % P7: unified string/struct acceptance (matches intrinsic_curvature
        % and motor_torque).  parse_pili_config / parse_custom_pili_ext
        % always emit structs, but direct callers may pass strings.
        if isfield(pe, 'active_moment') && ~isempty(pe.active_moment)
            am_val = pe.active_moment;
            if ischar(am_val) || isstring(am_val)
                am_val = struct('type', char(am_val));
            end
            if isstruct(am_val)
                am_type = '';
                if isfield(am_val, 'type')
                    am_type = char(am_val.type);
                end
                if ~any(strcmp(am_type, valid_am))
                    errs{end+1} = sprintf(['Pili %d: active_moment type must be one of ', ...
                        '{off, traveling_wave, custom}, got ''%s''.'], kk, am_type);
                end
                if strcmp(am_type, 'traveling_wave')
                    if ~isfield(am_val, 'amplitude_Nm') || ~isnumeric(am_val.amplitude_Nm) ...
                            || ~isscalar(am_val.amplitude_Nm) || ~isfinite(am_val.amplitude_Nm) ...
                            || am_val.amplitude_Nm < 0
                        errs{end+1} = sprintf('Pili %d: active_moment.amplitude_Nm must be a finite scalar >= 0.', kk);
                    end
                    if ~isfield(am_val, 'omega_Hz') || ~isnumeric(am_val.omega_Hz) ...
                            || ~isscalar(am_val.omega_Hz) || ~isfinite(am_val.omega_Hz) ...
                            || am_val.omega_Hz <= 0
                        errs{end+1} = sprintf('Pili %d: active_moment.omega_Hz must be a finite scalar > 0.', kk);
                    end
                    if isfield(am_val, 'wavenumber') && isnumeric(am_val.wavenumber) && am_val.wavenumber < 0
                        warns{end+1} = sprintf(['Pili %d: active_moment.wavenumber = %.4g is ', ...
                            'negative. Wave propagates in -s direction (from tip to root).'], ...
                            kk, am_val.wavenumber);
                    end
                    if isfield(am_val, 'd3_amp') && isnumeric(am_val.d3_amp) && am_val.d3_amp ~= 0
                        warns{end+1} = sprintf(['Pili %d: active_moment.d3_amp = %.4g (non-zero). ', ...
                            'This drives torsion rather than bending.'], kk, am_val.d3_amp);
                    end
                    if isfield(am_val, 'phase_rad')
                        if ~isnumeric(am_val.phase_rad) || ~isscalar(am_val.phase_rad) || ~isfinite(am_val.phase_rad)
                            errs{end+1} = sprintf('Pili %d: active_moment.phase_rad must be a finite scalar.', kk);
                        end
                    end
                elseif strcmp(am_type, 'custom')
                    if ~isfield(am_val, 'fun') || ~isa(am_val.fun, 'function_handle')
                        errs{end+1} = sprintf(['Pili %d: active_moment ''custom'' requires a ', ...
                            'function handle in .fun (note: saved JSON snapshots strip .fun).'], kk);
                    end
                end
            else
                errs{end+1} = sprintf('Pili %d: active_moment must be a struct or string, got %s.', ...
                    kk, class(am_val));
            end
        end

        % ---- Root coupling ----
        if isfield(pe, 'root_coupling') && ~isempty(pe.root_coupling)
            rc_val = char(pe.root_coupling);
            if ~any(strcmp(rc_val, valid_rc))
                errs{end+1} = sprintf(['Pili %d: root_coupling must be one of ', ...
                    '{clamped, free_torsion}, got ''%s''.'], kk, rc_val);
            end
        end

        % ---- Motor torque ----
        if isfield(pe, 'motor_torque') && ~isempty(pe.motor_torque)
            mt_val = pe.motor_torque;
            if ischar(mt_val) || isstring(mt_val)
                mt_val = struct('type', char(mt_val));
            end
            if ~isstruct(mt_val)
                errs{end+1} = sprintf('Pili %d: motor_torque must be a struct or string, got %s.', ...
                    kk, class(mt_val));
            else
                mt_type = '';
                if isfield(mt_val, 'type')
                    mt_type = char(mt_val.type);
                end
                if ~any(strcmp(mt_type, valid_mt))
                    errs{end+1} = sprintf(['Pili %d: motor_torque type must be one of ', ...
                        '{off, constant}, got ''%s''.'], kk, mt_type);
                end
                if strcmp(mt_type, 'constant')
                    if ~isfield(mt_val, 'torque_pN_nm') || ~isnumeric(mt_val.torque_pN_nm) ...
                            || ~isfinite(mt_val.torque_pN_nm) || mt_val.torque_pN_nm == 0
                        errs{end+1} = sprintf('Pili %d: motor_torque.torque_pN_nm must be a finite non-zero value.', kk);
                    end
                    if ~isfield(mt_val, 'max_omega_Hz') || ~isnumeric(mt_val.max_omega_Hz) ...
                            || ~isfinite(mt_val.max_omega_Hz) || mt_val.max_omega_Hz <= 0
                        errs{end+1} = sprintf('Pili %d: motor_torque.max_omega_Hz must be > 0.', kk);
                    end
                end

                rc_actual = 'clamped';
                if isfield(pe, 'root_coupling') && ~isempty(pe.root_coupling)
                    rc_actual = char(pe.root_coupling);
                end
                if ~strcmp(mt_type, 'off')
                    if strcmp(rc_actual, 'clamped')
                        errs{end+1} = sprintf(['Pili %d: motor_torque is active (''%s'') but ', ...
                            'root_coupling = clamped. Motor torque has no effect on clamped ', ...
                            'pili. Set root_coupling = ''free_torsion'' to enable torsional dynamics.'], ...
                            kk, mt_type);
                    end

                    % --- Motor-speed diagnostic (Issue #7+#9, v7.3.0) ---
                    %
                    % The motor model is the signed linear torque-speed law
                    % tau_eff = tau_motor*(1 - omega_rel/omega_max), omega_rel
                    % measured in the driving direction (v8.2.0; see
                    % solve_motor_self_consistent.m).  On the working branch
                    % (omega_rel > 0) the steady-state estimate below is unchanged.
                    % In steady state, motor torque balances the torsional drag
                    % of the WHOLE filament (v8.4.0 root row):
                    %     tau_motor*(1 - omega/omega_max) = xi_t * omega
                    % with xi_t = 2*pi*mu*eps^2*L_pilus, the axial rotational
                    % drag of a straight regularised-rotlet-segment line with
                    % the Cortez (2018) 7/2 blob with eps = hydro_radius_factor*r_pili
                    % (default sqrt(2), which makes xi_t equal to the no-slip-cylinder
                    % value 4*pi*mu*r^2*L; with eps = r_pili it would be half of it).
                    % For an isolated straight filament the simulator's own steady
                    % state agrees with this to <1e-3.
                    % Solving: omega_steady = tau_motor / (xi_t + tau_motor/omega_max)
                    % => omega_steady/omega_max = tau_motor / (xi_t*omega_max + tau_motor)
                    %
                    % This ratio is 0 at stall and 1 at the zero-torque speed.
                    % If it is close to 1 the motor runs near its zero-torque
                    % (no-load) speed, where:
                    %   (a) the speed limiter dominates the dynamics, so the
                    %       ode15s step may shrink as it resolves the stiff
                    %       torque balance (the torque-speed law itself is
                    %       solved EXACTLY in-call -- see ode_coupled_rhs.m
                    %       Step 9 -- so there is no lag-approximation error,
                    %       but the underlying dynamics are still stiff);
                    %   (b) results become highly sensitive to the empirical
                    %       linear torque-speed law (max_omega_Hz) and rarely
                    %       represent real biological motors well.
                    if strcmp(mt_type, 'constant') && strcmp(rc_actual, 'free_torsion') && ...
                       aux_has_lengths && kk <= numel(aux.pili_lengths_m) && ...
                       isfield(mt_val, 'torque_pN_nm') && isnumeric(mt_val.torque_pN_nm) ...
                           && isfinite(mt_val.torque_pN_nm) && ...
                       isfield(mt_val, 'max_omega_Hz') && isnumeric(mt_val.max_omega_Hz) ...
                           && mt_val.max_omega_Hz > 0
                        L_k         = aux.pili_lengths_m(kk);            % [m]
                        tau_motor_N = abs(mt_val.torque_pN_nm) * 1e-21;  % pN*nm -> N*m
                        omega_max   = 2*pi * mt_val.max_omega_Hz;        % Hz -> rad/s
                        hrf_k       = sqrt(2);
                        if isfield(aux, 'hydro_radius_factor'), hrf_k = aux.hydro_radius_factor; end
                        xi_t        = 2*pi*aux.mu*(hrf_k*aux.r_pili)^2*L_k;   % N*m*s/rad (RSS line, eps = hrf*r_pili)
                        ratio       = tau_motor_N / (xi_t*omega_max + tau_motor_N);
                        if ratio >= 0.7
                            warns{end+1} = sprintf(['Pili %d: motor is operating ', ...
                                'near its zero-torque speed (omega_steady/omega_max ~ %.2f). The ', ...
                                'speed limiter dominates the dynamics; although ', ...
                                'tau_eff is now solved exactly in-call, the ', ...
                                'stiff torque balance may still shrink the ode15s step. ', ...
                                'Consider a larger max_omega_Hz, smaller torque_pN_nm, ', ...
                                'or a longer pilus.'], kk, ratio);
                        elseif ratio >= 0.4
                            warns{end+1} = sprintf(['Pili %d: motor steady-state ', ...
                                'speed reaches ~%.0f%% of max_omega_Hz for the torsional ', ...
                                'drag of an isolated straight filament. Body+pilus ', ...
                                'hydrodynamic feedback may push this higher; if step ', ...
                                'size shrinks unexpectedly, increase max_omega_Hz or ', ...
                                'check the motor operating point.'], ...
                                kk, 100*ratio);
                        end
                    end
                elseif strcmp(rc_actual, 'free_torsion')
                    warns{end+1} = sprintf(['Pili %d: root_coupling = free_torsion but ', ...
                        'motor_torque = off. The root acts as a frictionless bearing: ', ...
                        'psi_1 evolves so that the net axial hydrodynamic torque on the ', ...
                        'filament vanishes (no torque is transmitted to the body).'], kk);
                end
            end
        end
    end
end
