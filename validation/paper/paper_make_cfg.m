function cfg = paper_make_cfg(spec, P, rep)
%PAPER_MAKE_CFG  Build the run_simulation configuration of one case / repeat
%
%  Syntax:
%    cfg = paper_make_cfg(spec, P)          % rep = 0 (deterministic or single run)
%    cfg = paper_make_cfg(spec, P, rep)     % Brownian repeat number rep >= 1
%
%  Inputs:
%    spec - case specification from paper_cases_define
%    P    - parameter set from paper_params
%    rep  - repeat index (default 0)
%
%  Output:
%    cfg  - struct accepted by run_simulation (headless: no preview, no dialogs)
%
%  Notes:
%    * output goes to output/<P.run.out_root>/<group>/<id>[/rep###]
%    * the Brownian seed is P.run.seed_base + 1000*spec.index + rep (reproducible)
%    * sphere cases refuse body point counts that hit the known degenerate-mesh
%      windows of capsule_body_building (see paper_check_sphere_N)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-10-12
%  Updated: 2026-12-04 — v10.3.0: moved to validation/paper/; body spacing for eps/h
%           cases computed with base MATLAB (no Statistics Toolbox pdist).

if nargin < 3, rep = 0; end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src')));

if ~isempty(spec.json)
    cfg = load_sim_config(fullfile(root, 'configs', spec.json));
else
    cfg = struct();
    cfg.geometry_mode = 'parametric';
    if strcmp(spec.body, 'sphere')
        paper_check_sphere_N(spec.N_body);
        cfg.minor_axis = P.body.sphere_radius;
        cfg.major_axis = P.body.sphere_radius;
    else
        cfg.minor_axis = P.body.minor_axis;
        cfg.major_axis = P.body.major_axis;
    end
    cfg.N_body  = spec.N_body;
    cfg.alpha_0 = spec.alpha_0;
    if isempty(spec.pili)
        cfg.Pili_Matrix = zeros(8, 0);
        cfg.pili_ext = struct('intrinsic_curvature', {}, 'active_moment', {}, ...
                              'root_coupling', {}, 'motor_torque', {});
    else
        [cfg.Pili_Matrix, cfg.pili_ext] = parse_pili_config(spec.pili);
    end
    cfg.seg_per_um = spec.seg_per_um;
    cfg.E       = spec.E;
    cfg.r_pili  = P.pilus.r_pili;
    cfg.sigma_p = P.pilus.sigma_p;
    cfg.mu        = P.fluid.mu;
    cfg.rho_bac   = P.fluid.rho_bac;
    cfg.rho_fluid = P.fluid.rho_fluid;
    if spec.no_gravity, cfg.rho_bac = cfg.rho_fluid; end      % pure diffusion (Eg = 0)
    if ~isempty(spec.exp_override), cfg = apply_override(cfg, spec.exp_override); end
    cfg.delta = P.num.delta;
    if ~isempty(spec.delta), cfg.delta = spec.delta; end      % per-case Euler margin (see paper_cases_define)
    cfg.dt = spec.dt;
    cfg.flowfield_grid_spacing = 0.05;  cfg.flowfield_grid_range = 10.0;
    cfg.flowfield_quiver_skip = 5;      cfg.flowfield_chunk_size = 2000;
    cfg.animation_fps = 30;             cfg.animation_skip = 5;
end

cfg.T_obs  = spec.T_obs;
cfg.AbsTol = spec.tol;  cfg.RelTol = spec.tol;
cfg.tlim   = P.num.tlim;
cfg.dt     = spec.dt;
if ~isempty(spec.bg), cfg.background_flow = spec.bg; end
if ~isempty(spec.beta), cfg.hydro_radius_factor = spec.beta; end
if ~isempty(spec.eps_over_h)
    cfg.eps_body = spec.eps_over_h * body_h_mean_dimless(cfg);
end

cfg.enable_brown = spec.brown;
cfg.enable_pili_brown = logical(spec.pili_thermal);
cfg.pili_brown_orders = spec.pili_orders;
%  Temperature: the experiment block may supply its own value (P.exp.Temper via exp_override);
%  every other case uses the suite default.
if ~isempty(spec.exp_override) && isfield(spec.exp_override, 'Temper')
    cfg.Temper = spec.exp_override.Temper;
else
    cfg.Temper = P.fluid.Temper;
end
cfg.dt_B   = spec.dt_B;
if spec.brown
    cfg.brown_rng_seed = P.run.seed_base + 1000 * spec.index + rep;
end

% headless production run
cfg.preview_initial    = false;
cfg.auto_confirm       = true;
cfg.silent             = true;
cfg.generate_animation = logical(spec.figures);
cfg.compute_flowfield  = logical(spec.figures);

sub = spec.id;
if rep > 0, sub = sprintf('%s/rep%03d', spec.id, rep); end
cfg.case_name = [P.run.out_root '/' spec.group '/' sub];
end

function cfg = apply_override(cfg, ov)
f = fieldnames(ov);
for i = 1:numel(f), cfg.(f{i}) = ov.(f{i}); end
end

function h = body_h_mean_dimless(cfg)
%  mean nearest-neighbour spacing of the body points in units of L_0 (= major_axis),
%  exactly the quantity init_coupled_params uses for eps_body = h_mean/2.6667
S = capsule_body_building(cfg.N_body, cfg.minor_axis, cfg.major_axis);
X = [S.rxB(:), S.ryB(:), S.rzB(:)] / cfg.major_axis;
N = size(X, 1);
D2 = sum((reshape(X, [N, 1, 3]) - reshape(X, [1, N, 3])).^2, 3);
D2(1:N + 1:end) = Inf;
h = mean(sqrt(min(D2, [], 2)));
end
