function st = paper_run_job(spec, P, rep)
%PAPER_RUN_JOB  Run ONE case (or one Brownian repeat) and write its marker file
%
%  Description:
%    Executed on a parallel worker.  Never throws: on failure a marker in
%    output/<out_root>/_failed is written and the status struct reports it.
%    On success a marker in output/<out_root>/_done holds the scalar observables
%    and the compact time traces (paper_metrics); the full run output stays in
%    output/<out_root>/<group>/<id>[/rep###].
%
%  Syntax:
%    st = paper_run_job(spec, P, rep)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-10-12
%  Updated: 2026-12-04 — v10.3.0: moved to validation/paper/; the linear model of the
%           thermalised-filament prediction is taken from validation/thermal/.

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(root); addpath(root); addpath(fullfile(root, 'validation', 'paper')); addpath(genpath(fullfile(root, 'src')));
try, maxNumCompThreads(P.run.blas_threads); catch, end %#ok<NOCOM>
warning('off', 'all');

tag = job_tag(spec, rep);
dir_done = fullfile(root, 'output', P.run.out_root, '_done');
dir_fail = fullfile(root, 'output', P.run.out_root, '_failed');
if ~isfolder(dir_done), mkdir(dir_done); end
if ~isfolder(dir_fail), mkdir(dir_fail); end

st = struct('id', spec.id, 'rep', rep, 'ok', false, 'wall_s', NaN, 'message', '');
t0 = tic;
try
    cfg = paper_make_cfg(spec, P, rep);
    outdir_old = fullfile(root, 'output', strrep(cfg.case_name, '/', filesep));
    if isfolder(outdir_old)                                  % leftover of an interrupted run
        assert(contains(outdir_old, [filesep P.run.out_root filesep]), 'refusing to delete outside the suite folder');
        rmdir(outdir_old, 's');
    end
    [res, params, outdir] = run_simulation(cfg);
    st.wall_s = toc(t0);
    % A segment timeout returns a truncated trajectory without throwing.  Such a run must not
    % become a "done" marker (it would be skipped on resume and break the ensemble statistics).
    if isempty(res) || ~isfield(res, 'completed') || ~res.completed
        reason = 'no results';
        if ~isempty(res) && isfield(res, 'termination_reason'), reason = char(res.termination_reason); end
        error('paper_run_job:IncompleteRun', ...
            'Run did not complete (termination reason: %s, achieved %.4g s of %.4g s).', ...
            reason, getfield_default(res, 'achieved_time_s', NaN), spec.T_obs);
    end
    [M, trace] = paper_metrics(res, params, spec);
    M.wall_s = st.wall_s;  M.rep = rep;  M.outdir = outdir;  M.seed = getfield_default(cfg, 'brown_rng_seed', NaN);
    % actual discretisation (the nominal N_body of the spec differs from the generated point count)
    M.N_body_actual = params.N_body;  M.eps_body = params.eps_body;  M.h_mean = params.body_h_mean;
    if spec.brown && rep == 1                                        % model prediction from the initial state
        M.pred = diffusion_prediction(params);
        if isfield(spec, 'pili_thermal') && spec.pili_thermal
            M.pred.t_eq_s = spec.t_eq;
        end
    end
    save(fullfile(outdir, 'paper_metrics.mat'), 'M', 'trace', 'spec', '-v7');
    save(fullfile(dir_done, [tag '.mat']), 'M', 'trace', 'spec', '-v7');
    delete_if_exists(fullfile(dir_fail, [tag '.txt']));
    st.ok = true;
catch ME
    st.wall_s = toc(t0);
    st.message = ME.message;
    fid = fopen(fullfile(dir_fail, [tag '.txt']), 'w');
    if fid > 0
        fprintf(fid, '%s\n\n%s\n', ME.message, getReport(ME, 'extended', 'hyperlinks', 'off'));
        fclose(fid);
    end
end
end

function tag = job_tag(spec, rep)
tag = sprintf('%s__rep%03d', spec.id, rep);
end

function v = getfield_default(s, f, d)
if isstruct(s) && isfield(s, f), v = s.(f); else, v = d; end
end

function delete_if_exists(f)
if isfile(f), delete(f); end
end

function pred = diffusion_prediction(params)
%  Diffusion coefficients of the model itself at the INITIAL state.
%  Body-only runs use the fully flexible effective mobility of
%  compute_effective_body_brownian (the mobility the thermal force is built from):
%    DT_iso_um2_s       tr(D_TT)/3 [um^2/s] (invariant under rotation)
%    DR_trace_rad2_s    tr(D_RR)/3 [rad^2/s] (invariant under rotation)
%    D_perp_rad2_s      rotational diffusion of the long axis [rad^2/s] (axisymmetric bodies)
%  Runs with pilus bending orders thermalised replace those two traces by
%  kT * mu_rigid, the body mobility with the filament shape frozen.  That is
%  the long-time diffusion of the thermalised scheme.  The flexible values
%  are kept as DT_flex_um2_s and DR_flex_rad2_s.
%  Mean sinking speed under Brownian rotation: the body is axisymmetric and gravity exerts no
%  torque, so the orientation stays uniformly distributed and the orientation-averaged
%  velocity is V = F_sink * tr(M_TT)/3 = F_sink * tr(D_TT) / (3 kB T)   [um/s].
%  params is the FINAL parameter set of the run (its pilus bases may have been rotated during the
%  run); init_coupled_state rebuilds a consistent initial state in the current bases, as
%  run_simulation does (adaptive_basis_check before the first step).
nolog = @(varargin) [];
Z0 = init_coupled_state(params, nolog);
[Z0, params] = adaptive_basis_check(Z0, params);
[~, D] = compute_effective_body_brownian(Z0, params);
Rb = quat_to_rotmat(params.q_0_init(:));
e = Rb(:, 1);
DRR = D(4:6, 4:6);
pred.DT_iso_um2_s = trace(D(1:3, 1:3)) / 3 * 1e12;
pred.DR_trace_rad2_s = trace(DRR) / 3;
pred.D_perp_rad2_s = (trace(DRR) - e' * DRR * e) / 2;
pred.reference = 'flexible';
F_sink_N = params.Eg * params.scales.F_0;                         % sinking force [N]
kBT = 1.380649e-23 * params.dim.Temper;
pred.V_iso_um_s = F_sink_N * trace(D(1:3, 1:3)) / (3 * kBT) * 1e6;
thermal = isfield(params, 'brown_pili') && isstruct(params.brown_pili) && ...
    isfield(params.brown_pili, 'enabled') && params.brown_pili.enabled;
if ~thermal
    return
end
pred.DT_flex_um2_s = pred.DT_iso_um2_s;
pred.DR_flex_rad2_s = pred.DR_trace_rad2_s;
params.logf = [];
addpath(fullfile(fileparts(fileparts(fileparts(mfilename('fullpath')))), 'validation', 'thermal'));
lm = pba_linear_model(params, Z0, params.brown_pili.n_orders);
Dr = diffusion_from_mobility(lm.mu_rigid, params);
pred.DT_iso_um2_s = trace(Dr(1:3, 1:3)) / 3 * 1e12;
pred.DR_trace_rad2_s = trace(Dr(4:6, 4:6)) / 3;
pred.D_perp_rad2_s = (trace(Dr(4:6, 4:6)) - e' * Dr(4:6, 4:6) * e) / 2;
pred.reference = 'rigid';
end

function D = diffusion_from_mobility(M_dimless, params)
%DIFFUSION_FROM_MOBILITY  D = kT M for a dimensionless 6x6 body mobility.
%  Same congruence as compute_effective_body_brownian.
mu = params.dim.mu;
L_0 = params.scales.L_0;
coeff = 8 * pi * mu;
S = [sqrt(coeff * L_0) * ones(3, 1); sqrt(coeff * L_0^3) * ones(3, 1)];
M_dim = M_dimless ./ (S * S');
D = 1.380649e-23 * params.dim.Temper * M_dim;
end
