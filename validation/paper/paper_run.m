function summary = paper_run(varargin)
%PAPER_RUN  Execute the publication case suite (resumable, parallel)
%
%  Description:
%    Expands the case list of paper_cases_define into jobs (one job per case,
%    one per Brownian repeat), skips jobs that already have a marker in
%    output/<out_root>/_done, and runs the rest on a pool of worker processes
%    (one BLAS thread per worker), longest jobs first.  The run can be
%    interrupted at any time and resumed by calling paper_run again.
%
%  Syntax:
%    paper_run                          % tiers 1 and 2, all groups
%    paper_run('Tier', 1)               % required cases only
%    paper_run('Tier', 1:3, 'Groups', {'VAL','CONV'})
%    paper_run('Ids', '^CONV-seg')      % regular expression on the case id
%    paper_run('DryRun', true)          % list jobs and cost estimate, run nothing
%    paper_run('Smoke', true)           % tiny version of every selected case (pipeline test)
%
%  Name-value options:
%    Tier     - tiers to run (default [1 2])
%    Groups   - cell array of group names (default all)
%    Ids      - regular expression selecting case ids (default all)
%    Exclude  - regular expression of case ids to leave out (default none)
%    Workers  - number of worker processes (default P.run.n_workers)
%    DryRun   - only report (default false)
%    Force    - re-run jobs that are already done (default false)
%    Retry    - re-run jobs that failed before (default true)
%    Smoke    - shrink every case to T_obs <= 2 s and <= 2 repeats; results go to
%               output/paper_smoke instead of output/paper (default false)
%
%  Output:
%    summary - table of all selected jobs with status, wall time (also written to
%              output/<out_root>/run_summary_<timestamp>.csv)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-10-12
%  Updated: 2026-12-04 — v10.3.0: moved from paper_cases/ to validation/paper/; option Exclude.

ip = inputParser;
addParameter(ip, 'Tier', [1 2]);
addParameter(ip, 'Groups', {});
addParameter(ip, 'Ids', '');
addParameter(ip, 'Exclude', '');
addParameter(ip, 'Workers', []);
addParameter(ip, 'DryRun', false);
addParameter(ip, 'Force', false);
addParameter(ip, 'Retry', true);
addParameter(ip, 'Smoke', false);
parse(ip, varargin{:});
o = ip.Results;

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(root); addpath(root); addpath(fullfile(root, 'validation', 'paper')); addpath(genpath(fullfile(root, 'src')));

P = paper_params();
if o.Smoke, P.run.out_root = 'paper_smoke'; end
if ~isempty(o.Workers), P.run.n_workers = o.Workers; end
specs = paper_cases_define(P);

sel = ismember([specs.tier], o.Tier);
if ~isempty(o.Groups), sel = sel & ismember({specs.group}, o.Groups); end
if ~isempty(o.Ids), sel = sel & ~cellfun(@isempty, regexp({specs.id}, o.Ids, 'once')); end
if ~isempty(o.Exclude), sel = sel & cellfun(@isempty, regexp({specs.id}, o.Exclude, 'once')); end
specs = specs(sel);
if isempty(specs), fprintf('paper_run: no case matches the selection.\n'); summary = table(); return; end

if o.Smoke
    for i = 1:numel(specs)
        specs(i).T_obs = min(specs(i).T_obs, 2);
        specs(i).n_rep = min(specs(i).n_rep, 2);
        specs(i).dt = min(specs(i).dt, specs(i).T_obs / 4);
        specs(i).dt_B = min(specs(i).dt_B, specs(i).dt);
        specs(i).est_min = max(0.2, specs(i).est_min * 0.02);
        % Thermal-filament Einstein cases have dt_B = 0.002 s.  A 2 s smoke repeat is still
        % about a thousand Brownian intervals.  Keep four intervals, one repeat.
        if isfield(specs(i), 'pili_thermal') && specs(i).pili_thermal
            specs(i).T_obs = 4 * specs(i).dt_B;
            specs(i).dt = specs(i).dt_B;
            specs(i).t_eq = 0;
            specs(i).n_rep = 1;
            specs(i).est_min = 1;
        end
    end
end

% ---- expand to jobs
dir_done = fullfile(root, 'output', P.run.out_root, '_done');
J = struct('si', {}, 'rep', {}, 'tag', {}, 'est', {});
for i = 1:numel(specs)
    reps = 0;  if specs(i).brown, reps = 1:specs(i).n_rep; end
    for r = reps
        tag = sprintf('%s__rep%03d', specs(i).id, r);
        done = isfile(fullfile(dir_done, [tag '.mat']));
        failed = isfile(fullfile(root, 'output', P.run.out_root, '_failed', [tag '.txt']));
        if done && ~o.Force, continue; end
        if failed && ~o.Retry && ~o.Force, continue; end
        J(end+1) = struct('si', i, 'rep', r, 'tag', tag, 'est', specs(i).est_min); %#ok<AGROW>
    end
end
n_all = sum(arrayfun(@(s) max(1, s.brown * s.n_rep), specs));
[~, ord] = sort([J.est], 'descend');  J = J(ord);

nw = P.run.n_workers;
est_total = sum([J.est]);
fprintf('\n=== paper_run: %d cases selected, %d jobs total, %d pending (%d already done)\n', ...
    numel(specs), n_all, numel(J), n_all - numel(J));
fprintf('    estimated CPU time of pending jobs: %.1f core-hours; with %d workers: about %.1f h wall\n', ...
    est_total / 60, nw, max([est_total / nw, J.est]) / 60);
fprintf('    output root: output/%s\n', P.run.out_root);
if o.DryRun || isempty(J)
    summary = table({specs.id}', [specs.tier]', [specs.n_rep]', [specs.est_min]', 'VariableNames', {'id', 'tier', 'n_rep', 'est_min_per_job'});
    if isempty(J), fprintf('    nothing to do.\n'); end
    return;
end

% ---- body point-set caches (serial, once)
fprintf('Preparing body geometries ...\n');
paper_prepare_geometry(specs(unique([J.si])));

% ---- pool
pool = gcp('nocreate'); if ~isempty(pool), delete(pool); end
cl = parcluster('Processes'); cl.NumWorkers = max(cl.NumWorkers, nw);
pool = parpool(cl, nw);

logdir = fullfile(root, 'output', P.run.out_root);
if ~isfolder(logdir), mkdir(logdir); end
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
logf = fopen(fullfile(logdir, ['run_log_' stamp '.txt']), 'w');
log = @(varargin) tee(logf, varargin{:});
log('paper_run started %s | jobs %d | workers %d\n', stamp, numel(J), nw);

F = parallel.FevalFuture.empty;
for k = 1:numel(J)
    F(k) = parfeval(pool, @paper_run_job, 1, specs(J(k).si), P, J(k).rep);
end

res_rows = cell(numel(J), 1);
t_start = tic;  n_done = 0;
job_groups = arrayfun(@(j) specs(j.si).group, J, 'UniformOutput', false);
batch_eta = BatchEtaEstimator(numel(J), nw, ...
    'PriorSec', [J.est] * 60.0, 'Groups', job_groups, ...
    'JobIds', 1:numel(J), 'TicStart', t_start);

while n_done < numel(F)
    [idx, st] = fetchNext(F);
    n_done = n_done + 1;
    elap_s = toc(t_start);
    batch_eta.markComplete(idx, st.wall_s, st.ok, elap_s);
    est = batch_eta.estimate(elap_s);
    if isfinite(est.eta_s) && n_done < numel(F)
        eta_str = format_duration(est.eta_s, 'compact');
        if est.eta_s >= 60 && ~isempty(est.finish_str)
            eta_str = sprintf('%s (~%s)', eta_str, est.finish_str);
        end
    else
        eta_str = '0.0 s';
    end
    if st.ok, flag = 'OK'; else, flag = ['FAILED: ' st.message]; end
    log('[%4d/%4d] %7.1f min elapsed | ETA %-22s | %-40s rep%03d  %7.1f s  %s\n', ...
        n_done, numel(F), elap_s / 60, eta_str, st.id, st.rep, st.wall_s, flag);
    res_rows{idx} = {st.id, st.rep, st.ok, st.wall_s, st.message};
end
fclose(logf);

summary = cell2table(vertcat(res_rows{:}), 'VariableNames', {'id', 'rep', 'ok', 'wall_s', 'message'});
writetable(summary, fullfile(logdir, ['run_summary_' stamp '.csv']));
fprintf('\n=== paper_run finished: %d ok, %d failed, %.1f h wall\n', sum(summary.ok), sum(~summary.ok), toc(t_start) / 3600);
if any(~summary.ok)
    fprintf('Failed jobs (details in output/%s/_failed): rerun paper_run to retry them.\n', P.run.out_root);
end
end

function tee(fid, varargin)
fprintf(varargin{:});
if fid > 0, fprintf(fid, varargin{:}); end
end
