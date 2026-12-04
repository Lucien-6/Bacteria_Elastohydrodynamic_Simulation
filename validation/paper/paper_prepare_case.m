function must_run = paper_prepare_case(case_dir, force)
%PAPER_PREPARE_CASE  Decide whether a single production run has to be (re)computed
%
%  Description:
%    A folder that holds a completed simulation_results.mat is reused unless
%    force is true.  A folder that has to be recomputed (forced, incomplete,
%    or without results) is renamed to <case_dir>-superseded-<timestamp>
%    before the new run starts.  With auto_confirm = true, run_simulation
%    would otherwise write the new run to a timestamped sibling folder that
%    the downstream scripts do not read.  Nothing is deleted.
%
%  Syntax:
%    must_run = paper_prepare_case(case_dir)
%    must_run = paper_prepare_case(case_dir, force)
%
%  Inputs:
%    case_dir - Absolute path of output/<case_name>
%    force    - Recompute even if a completed run exists (default false)
%
%  Output:
%    must_run - true if the caller has to integrate the case
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04

if nargin < 2 || isempty(force)
    force = false;
end
if ~isfolder(case_dir)
    must_run = true;
    return;
end

complete = false;
mat_file = fullfile(case_dir, 'simulation_results.mat');
if isfile(mat_file)
    try
        S = load(mat_file, 'results');
        complete = isfield(S, 'results') && isfield(S.results, 'completed') ...
            && logical(S.results.completed);
    catch
        complete = false;
    end
end

if complete && ~force
    must_run = false;
    fprintf('[paper] reusing %s\n', case_dir);
    return;
end

stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
retired = sprintf('%s-superseded-%s', case_dir, stamp);
movefile(case_dir, retired);
fprintf('[paper] moved %s -> %s\n', case_dir, retired);
must_run = true;
end
