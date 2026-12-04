function R = paper_run_stages(varargin)
%PAPER_RUN_STAGES  Run the publication suite in the recommended order, stage by stage
%
%  Description:
%    Runs the stages below one after another.  After every run stage the finished jobs are
%    gathered (paper_collect, which also calls paper_fdt_linear), the number of failed jobs is
%    checked, and the run stops at the first stage with failures (restart the same command to
%    retry them; finished jobs are skipped).  Everything is resumable: an interrupted stage
%    continues where it stopped.  The console output is also written to
%    output/paper/stages_<timestamp>.log.  The paper figures are drawn afterwards by
%    post_processing/plot_nature_figures.py and plot_cpc_paper_figures.py (see reproduce_paper).
%
%    Stage        What it runs                                                       Cost (19 workers; core-h of the paper runs)
%    static       paper_static_checks (checks S1-S4)                                 about 2 min
%    smoke        every case of every tier shortened to <= 2 s (output/paper_smoke)  about 30 min   [optional]
%    tier1_det    tier 1: CONV, SED, VAL-sph-sed / cap-orient / motor / ein           about 0.3 h (5.7 core-h)
%    tier1_brown  tier 1: VAL-sph-brown, VAL-cap-brown, VAL-cap-brown-sed            about 0.2 h (3.1 core-h)
%    tier2        tier 2 cases of the paper (convergence grids, dt_B, flexibility,   about 0.3 h (6.3 core-h)
%                 shear)
%    tier3_fdt    VAL-ein-th-*: FDT with bending orders 1-2 thermalised (Fig. S5)     about 3.6 d (1620 core-h)
%    extras       tier 1-2 diagnostics not used in the paper: VAL-bg-uniform-*,       about 2 h   [optional]
%                 FIG-* (animation cases), VAL-ein-pili* (body-only FDT of cells
%                 with filaments)
%    exp          EXP cases (needs P.exp filled in and P.exp.enabled = true)          depends   [optional]
%    demo         DEMO cases (tier 3; motor-driven flagellum about 30 min)             about 0.5 h  [optional]
%    brn          BRN cases (tier 3, exploratory Brownian runs with filaments)         about 26 h   [optional]
%
%    The default is {'static', 'tier1_det', 'tier1_brown', 'tier2'}; reproduce_paper adds tier3_fdt.
%    The paper's uniform-flow invariance check is part of validation/run_cpc_tests.m.
%
%  Syntax:
%    paper_run_stages
%    paper_run_stages('Stages', {'tier1_det'})
%    paper_run_stages('Stages', {'static', 'smoke'}, 'DryRun', true)
%
%  Name-value options:
%    Stages         - stage names, a cell array of char (default: see above)
%    DryRun         - list what would be run, run and collect nothing (default false)
%    Workers        - number of worker processes (default P.run.n_workers)
%    StopOnFailure  - stop at the first stage that has failed jobs (default true)
%    Collect        - run paper_collect after every run stage (default true)
%
%  Output:
%    R - table with one row per stage: status, minutes, failed jobs, pending jobs of the stage
%
%  Do not start two instances (or two paper_run calls) at the same time, and do not edit paper_*.m
%  or src/ while it runs: the workers load those files on demand.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-11-04
%  Updated: 2026-12-04 — v10.3.0: moved to validation/paper/; stages tier3_fdt and extras
%           added (tier1_det and tier2 now hold exactly the cases of the paper); the MATLAB
%           preview figures (paper_figures) are no longer drawn.

ip = inputParser;
addParameter(ip, 'Stages', {'static', 'tier1_det', 'tier1_brown', 'tier2'});
addParameter(ip, 'DryRun', false);
addParameter(ip, 'Workers', []);
addParameter(ip, 'StopOnFailure', true);
addParameter(ip, 'Collect', true);
parse(ip, varargin{:});
o = ip.Results;
stages = o.Stages;
if ischar(stages) || isstring(stages), stages = cellstr(stages); end

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(root); addpath(root); addpath(fullfile(root, 'validation', 'paper')); addpath(genpath(fullfile(root, 'src')));
defs = stage_table();
known = {defs.name};
bad = stages(~ismember(stages, known));
if ~isempty(bad)
    error('paper_run_stages:UnknownStage', 'Unknown stage(s): %s.  Available: %s.', strjoin(bad, ', '), strjoin(known, ', '));
end

P = paper_params();
logdir = fullfile(root, 'output', P.run.out_root);
if ~isfolder(logdir), mkdir(logdir); end
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
diary(fullfile(logdir, ['stages_' stamp '.log']));
cleaner = onCleanup(@() diary('off'));
fprintf('paper_run_stages started %s | stages: %s | DryRun = %d\n', stamp, strjoin(stages, ', '), o.DryRun);

rows = cell(0, 5);
stop = false;
for i = 1:numel(stages)
    d = defs(strcmp(known, stages{i}));
    fprintf('\n##### stage %s: %s\n', d.name, d.desc);
    t0 = tic;
    status = 'ok';  failed = 0;  pending = NaN;
    try
        switch d.kind
            case 'static'
                if ~o.DryRun, paper_static_checks(); else, fprintf('(dry run) would run paper_static_checks\n'); end
            case 'run'
                if strcmp(d.name, 'exp') && ~P.exp.enabled
                    status = 'skipped: P.exp.enabled = false';
                    fprintf('%s\n', status);
                else
                    args = [d.args, {'DryRun', o.DryRun}];
                    if ~isempty(o.Workers), args = [args, {'Workers', o.Workers}]; end %#ok<AGROW>
                    s = paper_run(args{:});
                    if istable(s) && ismember('ok', s.Properties.VariableNames), failed = sum(~s.ok); end
                    if ~o.DryRun && o.Collect
                        collect_results(d.out_root);
                    end
                end
        end
        if strcmp(d.kind, 'run') && ~strcmp(d.out_root, 'paper_smoke') && ~startsWith(status, 'skipped')
            pending = count_pending(P, d.args);
        end
    catch ME
        status = ['error: ' ME.message];
        fprintf(2, '%s\n', status);
    end
    rows(end+1, :) = {d.name, status, toc(t0) / 60, failed, pending}; %#ok<AGROW>
    if failed > 0 && o.StopOnFailure
        fprintf(2, 'stage %s: %d job(s) failed (details in output/%s/_failed); stopping.  Run the same command again to retry them.\n', ...
            d.name, failed, P.run.out_root);
        stop = true;
    end
    if startsWith(status, 'error'), stop = true; end
    if stop, break; end
end

R = cell2table(rows, 'VariableNames', {'stage', 'status', 'minutes', 'failed_jobs', 'pending_jobs'});
fprintf('\n===== paper_run_stages summary\n');
disp(R);
if ~o.DryRun
    fprintf('Pending jobs of tier 1: %d,  tier 2: %d,  tier 3: %d\n', count_pending(P, {'Tier', 1}), ...
        count_pending(P, {'Tier', 2}), count_pending(P, {'Tier', 3}));
end
end

%% ============================================================== helpers

function defs = stage_table()
rx_det = '^(CONV|SED)-|^VAL-(sph-sed|cap-orient|motor|bg|ein)';
rx_brn = '^VAL-(sph|cap)-brown';
rx_extra = '^(VAL-bg-uniform-|FIG-|VAL-ein-pili)';      % defined diagnostics that the paper does not use
defs = struct('name', {}, 'desc', {}, 'kind', {}, 'args', {}, 'out_root', {});
defs(end+1) = mk('static', 'static first-principles checks S1-S4', 'static', {}, 'paper');
defs(end+1) = mk('smoke', 'every case shortened to <= 2 s (pipeline test, output/paper_smoke)', 'run', {'Smoke', true, 'Tier', [1 2 3]}, 'paper_smoke');
defs(end+1) = mk('tier1_det', 'tier 1 deterministic cases and the short validations', 'run', ...
    {'Tier', 1, 'Ids', rx_det, 'Exclude', rx_extra}, 'paper');
defs(end+1) = mk('tier1_brown', 'tier 1 Brownian ensembles of the pilus-free cells', 'run', {'Tier', 1, 'Ids', rx_brn}, 'paper');
defs(end+1) = mk('tier2', 'tier 2 cases of the paper', 'run', {'Tier', 2, 'Exclude', rx_extra}, 'paper');
defs(end+1) = mk('tier3_fdt', 'tier 3 FDT ensembles with thermalised bending modes (VAL-ein-th-*)', 'run', ...
    {'Tier', 3, 'Ids', '^VAL-ein-th-'}, 'paper');
defs(end+1) = mk('extras', 'tier 1-2 diagnostics not used in the paper (uniform flow, FIG, VAL-ein-pili)', 'run', ...
    {'Tier', [1 2], 'Ids', rx_extra}, 'paper');
defs(end+1) = mk('exp', 'experiment comparison (needs P.exp)', 'run', {'Groups', {'EXP'}, 'Tier', [1 2 3]}, 'paper');
defs(end+1) = mk('demo', 'tier 3 demonstrations (motor, active moment)', 'run', {'Groups', {'DEMO'}, 'Tier', 3}, 'paper');
defs(end+1) = mk('brn', 'tier 3 exploratory Brownian runs with filaments', 'run', {'Groups', {'BRN'}, 'Tier', 3}, 'paper');
end

function s = mk(name, desc, kind, args, out_root)
s = struct('name', name, 'desc', desc, 'kind', kind, 'args', {args}, 'out_root', out_root);
end

function collect_results(out_root)
try
    paper_collect('OutRoot', out_root);
catch ME
    fprintf(2, 'collect skipped: %s\n', ME.message);
end
end

function n = count_pending(P, args)
%COUNT_PENDING  Jobs of the selection (paper_run options Tier / Groups / Ids / Exclude) without a done marker.
tiers = [1 2];  groups = {};  ids = '';  excl = '';
for k = 1:2:numel(args)
    switch args{k}
        case 'Tier',    tiers = args{k + 1};
        case 'Groups',  groups = args{k + 1};
        case 'Ids',     ids = args{k + 1};
        case 'Exclude', excl = args{k + 1};
    end
end
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
specs = paper_cases_define(P);
sel = ismember([specs.tier], tiers);
if ~isempty(groups), sel = sel & ismember({specs.group}, groups); end
if ~isempty(ids), sel = sel & ~cellfun(@isempty, regexp({specs.id}, ids, 'once')); end
if ~isempty(excl), sel = sel & cellfun(@isempty, regexp({specs.id}, excl, 'once')); end
specs = specs(sel);
dd = fullfile(root, 'output', P.run.out_root, '_done');
n = 0;
for i = 1:numel(specs)
    reps = 0;  if specs(i).brown, reps = 1:specs(i).n_rep; end
    for r = reps
        if ~isfile(fullfile(dd, sprintf('%s__rep%03d.mat', specs(i).id, r))), n = n + 1; end
    end
end
end
