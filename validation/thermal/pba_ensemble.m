function pba_ensemble(tag, case_id, n_rep, n_workers, varargin)
%PBA_ENSEMBLE  Monte-Carlo ensemble for the acceptance of pilus thermal fluctuations
%
%  Runs n_rep independent realisations of one paper case through
%  run_simulation (the production driver) on a process pool and keeps one
%  compact file per realisation in output/test_pb/<tag>/rep###.mat:
%
%      t [s], X_cm (L_0), q, a (mode amplitudes), elastic_kT (bend; twist),
%      tau_s, order, kT_dimless, wall_s, n_intervals
%
%  Mode amplitudes are recorded for both schemes: with the pilus noise on
%  they are the ones stored by run_simulation; with it off (body-only
%  control) they are projected afterwards from the saved states.
%  Finished realisations are skipped, so the ensemble can be resumed.
%
%  Syntax:
%    pba_ensemble(tag, case_id, n_rep, n_workers, 'field', value, ...)
%    name-value pairs override cfg fields; 'seed0' sets the seed offset.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-11-11
%  Updated: 2026-12-04 — v10.3.0: case definitions read from validation/paper/.

here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
cd(root); addpath(root); addpath(here); addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'validation', 'paper'));
out = fullfile(root, 'output', 'test_pb', tag);
if ~isfolder(out), mkdir(out); end
opts = varargin;

todo = [];
for rep = 1:n_rep
    if ~isfile(fullfile(out, sprintf('rep%03d.mat', rep))), todo(end + 1) = rep; end %#ok<AGROW>
end
fprintf('[%s] %s: %d of %d realisations to run on %d workers\n', tag, case_id, numel(todo), n_rep, n_workers);
if isempty(todo), return; end

t0 = tic;
if n_workers > 1
    pool = gcp('nocreate');
    if isempty(pool) || pool.NumWorkers ~= n_workers
        delete(pool);
        cl = parcluster('Processes');  cl.NumWorkers = max(cl.NumWorkers, n_workers);
        parpool(cl, n_workers);
    end
    ok = false(1, numel(todo));  msg = cell(1, numel(todo));
    parfor i = 1:numel(todo)
        [ok(i), msg{i}] = pba_job(root, here, tag, case_id, todo(i), opts);
    end
else
    ok = false(1, numel(todo));  msg = cell(1, numel(todo));
    for i = 1:numel(todo)
        [ok(i), msg{i}] = pba_job(root, here, tag, case_id, todo(i), opts);
    end
end
fprintf('[%s] finished %d / %d in %.1f min\n', tag, nnz(ok), numel(todo), toc(t0) / 60);
bad = find(~ok);
for i = bad(1:min(end, 5)), fprintf('   rep %d failed: %s\n', todo(i), msg{i}); end
end

function [ok, msg] = pba_job(root, here, tag, case_id, rep, opts)
ok = false;  msg = '';
cd(root); addpath(root); addpath(here); addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'validation', 'paper'));
try, maxNumCompThreads(1); catch, end %#ok<NOCOM>
warning('off', 'all');
try
    P = paper_params();
    specs = paper_cases_define(P);
    spec = specs(strcmp({specs.id}, case_id));
    cfg = paper_make_cfg(spec, P, rep);
    seed0 = 910000;
    for i = 1:2:numel(opts)
        if strcmp(opts{i}, 'seed0'), seed0 = opts{i + 1}; else, cfg.(opts{i}) = opts{i + 1}; end
    end
    cfg.brown_rng_seed     = seed0 + rep;
    cfg.case_name          = sprintf('test_pb/%s/run%03d', tag, rep);
    cfg.generate_animation = false;
    cfg.compute_flowfield  = false;
    cfg.preview_initial    = false;
    cfg.auto_confirm       = true;
    cfg.silent             = true;
    run_dir = fullfile(root, 'output', 'test_pb', tag, sprintf('run%03d', rep));
    if isfolder(run_dir), rmdir(run_dir, 's'); end

    t0 = tic;
    [res, params, od] = run_simulation(cfg);
    wall_s = toc(t0);
    assert(~isempty(res) && res.completed, 'run did not complete');

    S = struct();
    S.t = res.t(:)';  S.X_cm = res.X_cm;  S.q = res.q;
    S.wall_s = wall_s;  S.n_intervals = numel(res.brownian_step_sizes_s);
    S.seed = cfg.brown_rng_seed;  S.Temper = cfg.Temper;  S.dt_B = cfg.dt_B;
    S.pili_brown = isfield(cfg, 'enable_pili_brown') && cfg.enable_pili_brown;
    if S.pili_brown
        S.a = res.pili_modes.a;  S.elastic_kT = res.pili_modes.elastic_energy_kT;
        S.tau_s = res.pili_modes.tau_s;  S.order = res.pili_modes.order;
        S.kT_dimless = res.pili_modes.kT_dimless;
    elseif ~isempty(params.N_segments)
        % body-only control: project the saved states on the same thermal modes
        nolog = @(varargin) [];
        Z0 = init_coupled_state(params, nolog);
        [Z0, p] = adaptive_basis_check(Z0, params);
        p.logf = nolog;  p.logf_file = nolog;
        p.brown_pili = init_pili_brownian_modes(Z0, p, 2);
        fs = res.flow_state;  NT = numel(res.t);
        S.a = zeros(p.brown_pili.n_modes, NT);  S.elastic_kT = zeros(2, NT);
        for i = 1:NT
            for k = 1:numel(p.rot), p.rot{k} = fs.rot{k}(:, :, i); end
            [S.a(:, i), ~, S.elastic_kT(:, i)] = pili_mode_amplitudes(fs.Z(:, i), p);
        end
        S.tau_s = p.brown_pili.tau_s;  S.order = p.brown_pili.order;
        S.kT_dimless = 1.380649e-23 * params.dim.Temper / (params.scales.F_0 * params.scales.L_0);
    end
    S.N_body = params.N_body;  S.N_segments = params.N_segments;
    S.L_0 = params.scales.L_0;  S.T_0 = params.scales.T_0;
    save(fullfile(root, 'output', 'test_pb', tag, sprintf('rep%03d.mat', rep)), '-struct', 'S', '-v7');
    if isfolder(od) && contains(od, [filesep 'test_pb' filesep tag filesep]), rmdir(od, 's'); end
    ok = true;
catch ME
    msg = getReport(ME, 'basic', 'hyperlinks', 'off');
end
end
