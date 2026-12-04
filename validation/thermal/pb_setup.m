function [params, Z0, cfg] = pb_setup(case_id, varargin)
%PB_SETUP  Build params and Z0 of a paper case without running it
%
%  [params, Z0, cfg] = pb_setup('VAL-ein-pili1', 'N_body', 100)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-11-11
%  Updated: 2026-12-04 — v10.3.0: case definitions read from validation/paper/.

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(root); addpath(genpath(fullfile(root, 'src'))); addpath(fullfile(root, 'validation', 'paper'));

P = paper_params();
specs = paper_cases_define(P);
ids = {specs.id};
spec = specs(strcmp(ids, case_id));
assert(~isempty(spec), 'unknown case %s', case_id);
cfg = paper_make_cfg(spec, P, 1);
for i = 1:2:numel(varargin), cfg.(varargin{i}) = varargin{i+1}; end

if size(cfg.Pili_Matrix, 2) > 0
    N_segments = max(round(cfg.Pili_Matrix(2, :) * cfg.seg_per_um), 10);
else
    N_segments = zeros(1, 0);
end
quiet = @(varargin) [];
ic = {}; am = {}; rc = {}; mt = {};
if isfield(cfg, 'pili_ext') && ~isempty(cfg.pili_ext)
    ic = {cfg.pili_ext.intrinsic_curvature};
    am = {cfg.pili_ext.active_moment};
    if isfield(cfg.pili_ext, 'root_coupling'), rc = {cfg.pili_ext.root_coupling}; end
    if isfield(cfg.pili_ext, 'motor_torque'),  mt = {cfg.pili_ext.motor_torque};  end
end
hrf = sqrt(2);
if isfield(cfg, 'hydro_radius_factor'), hrf = cfg.hydro_radius_factor; end
params = init_coupled_params( ...
    'geometry_mode', 'parametric', 'N_body', cfg.N_body, ...
    'minor_axis', cfg.minor_axis, 'major_axis', cfg.major_axis, ...
    'alpha_0', cfg.alpha_0, 'mu', cfg.mu, 'E', cfg.E, 'r_pili', cfg.r_pili, ...
    'hydro_radius_factor', hrf, 'sigma', cfg.sigma_p, ...
    'rho_bac', cfg.rho_bac, 'rho_fluid', cfg.rho_fluid, ...
    'N_segments', N_segments, 'Pili_Matrix', cfg.Pili_Matrix, ...
    'seg_per_um', cfg.seg_per_um, 'delta', cfg.delta, 'Temper', cfg.Temper, ...
    'enable_brown', cfg.enable_brown, 'intrinsic_curvature', ic, ...
    'active_moment', am, 'root_coupling', rc, 'motor_torque', mt, ...
    'logf', quiet, 'logf_file', quiet);
Z0 = init_coupled_state(params, quiet);
[Z0, params] = adaptive_basis_check(Z0, params);     % as run_simulation does before segment 1
end
