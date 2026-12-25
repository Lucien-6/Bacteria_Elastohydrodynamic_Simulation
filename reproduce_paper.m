function report = reproduce_paper(varargin)
%REPRODUCE_PAPER  Regenerate the figures, tables and movies of the BacEHD paper
%
%  Description:
%    Master entry for the CPC manuscript and its Supplementary Material.  The
%    stages below run in dependency order.  Every long stage is resumable:
%    finished jobs, Brownian repeats and production runs are detected and
%    reused, so an interrupted call can simply be repeated.  Supplementary
%    Table S7 lists the driver of every figure, table and movie.  Times are
%    wall-clock times on the 24-core Windows 11 workstation of the paper
%    (MATLAB R2026a; case suite with its default 19 workers, thermal ensembles
%    with 24).
%
%    Stage          Paper items                                        Time
%    tests          Table S4 (22 built-in checks), Note S4, Ito drift  10 min
%    external       Figs. 3-4, S5; Table S4 (4 literature benchmarks)  6 min
%    coupled_refs   Fig. 5, Note S3.5 (Higdon/Hu/Gutierrez refs)       < 1 min
%    root_gap       Fig. S10, Note S3.5 (root-gap sensitivity)         5 min
%    comparison     Sec. 5.2, Table S6 (code of Walker et al.)         17 min
%    performance    Fig. 7(a-b), Table S5 (operator & end-to-end)      8 min
%    reciprocity    Table S2, Note S2.2                                0.2 min
%    suite          Fig. 8(a-c), Figs. S1-S4, S6-S7; Table 2 (SED)     0.8 h + 3.6 d
%    thermal        Fig. 6; Note S1.4 hold ablation                    2.0 h
%    cyano          Fig. 8(d); Table 2 (Brownian); Movie S2 data       4.3 h
%    cyano_ensemble Sec. 6.1, Note S3.3 twelve-run equipartition       32 h
%    ecoli          Fig. 9; Table 2; Movies S3-S4; Note S3.4           35 min
%    parallel       Fig. 7(c-d), Table S5 (parfor and GPU rows)        41 min
%    chlamy         Fig. 10, Figs. S8-S9; Table 2; Movie S5            1.8 h
%    plotdata       data record of Figs. 9, 10, S9 & Sec. 6.1/6.2      0.2 min
%    figures        every figure PDF (Python, see requirements.txt)    < 5 min
%    movies         Movies S2-S4 (Movie S1 is an experimental video)   20 min
%
%    The 3.6 d of stage suite are the tier-3 thermal FDT ensembles behind the
%    filament rows of Fig. S7 (600 runs, 1620 core-hours); 'SkipFDT'
%    leaves them out.  Stage dependencies: cyano needs suite (deterministic
%    reference run), parallel needs ecoli, plotdata needs ecoli and chlamy,
%    movies need cyano and ecoli, and figures need the data of the others.
%
%  Requirements beyond base MATLAB R2022a+:
%    * Parallel Computing Toolbox for suite, thermal, parallel and the
%      out-of-plane screen of chlamy
%    * Python 3 with the packages of requirements.txt for figures
%    * the Dryad archive doi:10.5061/dryad.sbcc2frj6 (measured gait of the
%      Chlamydomonas cell 1p00A, plus Gutierrez et al. 2025 simulation files)
%      for chlamy (Fig. S8), coupled_refs (Fig. 5d) and figures (Fig. 10a);
%      see validation/paper/paper_dryad_gait_file.m
%    * the Hu et al. (2026) J. Fluid Mech. 1028 A16 waveform archive in
%      chlamydomonas/Refers/hu2026_jfm/ for coupled_refs (Fig. 5c)
%    * a clone of https://gitlab.com/bjwalker/3d-filaments (commit 0ba2b5d)
%      in external/3d-filaments for comparison (Table S6)
%    * an FP64 CUDA GPU is optional (parallel, movies)
%
%  Syntax:
%    reproduce_paper                                   % every stage
%    reproduce_paper('Stages', 'reviewer')             % tests, external, performance, reciprocity
%    reproduce_paper('Stages', {'ecoli', 'parallel'})
%    reproduce_paper('DryRun', true)                   % plan, existing outputs, requirements
%    report = reproduce_paper(...)                     % table: stage, status, minutes
%
%  Name-value options:
%    Stages      - 'all' (default), 'reviewer', one stage name, or a cell array of names
%    DryRun      - print the plan and check the requirements, run nothing (default false)
%    Workers     - pool size for suite, thermal and chlamy (default: settings of the paper runs)
%    Python      - Python executable of the figures stage (default 'python')
%    Force       - recompute the single production runs (Tier-2 thermal, Tier-1 10 s,
%                  E. coli, Chlamydomonas 3-D, out-of-plane screen) even if a completed
%                  run exists; the old folders are renamed, not deleted (default false)
%    SkipFDT     - leave out the tier-3 thermal FDT ensembles of stage suite (default false)
%    StopOnError - stop at the first failing stage (default true)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04

ip = inputParser;
addParameter(ip, 'Stages', 'all');
addParameter(ip, 'DryRun', false);
addParameter(ip, 'Workers', []);
addParameter(ip, 'Python', 'python');
addParameter(ip, 'Force', false);
addParameter(ip, 'SkipFDT', false);
addParameter(ip, 'StopOnError', true);
parse(ip, varargin{:});
o = ip.Results;

root = fileparts(mfilename('fullpath'));
old_dir = cd(root);
restore_dir = onCleanup(@() cd(old_dir));
add_paths(root);

plan = stage_plan();
names = resolve_stages(o.Stages, {plan.name});
stamp = char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'));
o.diary_file = '';
if ~o.DryRun
    if ~isfolder(fullfile(root, 'output'))
        mkdir(fullfile(root, 'output'));
    end
    o.diary_file = fullfile(root, 'output', ['reproduce_paper_' stamp '.log']);
    diary(o.diary_file);
    stop_diary = onCleanup(@() diary('off'));
end

fprintf('================================================================\n');
fprintf('  BacEHD v%s -- reproduce the paper (%s)\n', project_version(), stamp);
fprintf('  MATLAB %s on %s\n', version, computer);
fprintf('  stages: %s | DryRun = %d | Force = %d | SkipFDT = %d\n', ...
    strjoin(names, ', '), o.DryRun, o.Force, o.SkipFDT);
fprintf('================================================================\n');

if o.DryRun
    report = dry_run(plan, names, root, o);
    return;
end

rows = cell(0, 3);
for i = 1:numel(names)
    st = plan(strcmp({plan.name}, names{i}));
    fprintf('\n##### stage %s: %s\n', st.name, st.items);
    t0 = tic;
    status = 'ok';
    try
        st.run(root, o);
    catch ME
        status = ['error: ' ME.message];
        fprintf(2, '%s\n', getReport(ME, 'extended', 'hyperlinks', 'off'));
    end
    minutes = toc(t0) / 60;
    rows(end + 1, :) = {st.name, status, minutes}; %#ok<AGROW>
    fprintf('##### stage %s: %s (%.1f min)\n', st.name, status, minutes);
    if ~strcmp(status, 'ok') && o.StopOnError
        fprintf(2, 'Stopping at stage %s; fix the error and repeat the same call.\n', st.name);
        break;
    end
end
report = cell2table(rows, 'VariableNames', {'stage', 'status', 'minutes'});
fprintf('\n===== reproduce_paper summary\n');
disp(report);
end


%% ======================================================================= plan

function plan = stage_plan()
plan = struct('name', {}, 'items', {}, 'time', {}, 'needs', {}, 'outputs', {}, 'run', {});
plan(end + 1) = mk('tests', 'Table S4 (22 built-in checks), Note S4, Ito drift', '10 min', {}, ...
    {'output/cpc_package/cpc_test_report.csv', 'output/cpc_checks/ito_drift.csv', ...
     'output/cpc_checks/ito_drift_tier2.csv'}, @stage_tests);
plan(end + 1) = mk('external', 'Figs. 3-4, S5; Table S4 (literature benchmarks)', '6 min', {}, ...
    {'output/cpc_checks/helix_propulsive_matrix.csv', 'output/cpc_checks/cantilever_relaxation.csv', ...
     'output/cpc_checks/elastica_uniform_flow_sweep.csv', 'output/cpc_checks/whirling_summary.csv'}, ...
    @stage_external);
plan(end + 1) = mk('coupled_refs', 'Fig. 5, Note S3.5 (Higdon/Hu/Gutierrez refs)', '< 1 min', {}, ...
    {'output/cpc_checks/higdon_helix_body.csv', 'output/cpc_checks/hu_chlamy.csv', ...
     'output/cpc_checks/gutierrez_eps06.csv'}, @stage_coupled_refs);
plan(end + 1) = mk('root_gap', 'Fig. S10, Note S3.5 (root-gap sensitivity)', '5 min', {}, ...
    {'output/root_gap/root_gap_resistance.csv', 'output/root_gap/root_gap_chlamy.csv'}, ...
    @stage_root_gap);
plan(end + 1) = mk('comparison', 'Sec. 5.2, Table S6 (code of Walker et al.)', '17 min', {'external'}, ...
    {'output/cpc_checks/walker_comparison.csv'}, @stage_comparison);
plan(end + 1) = mk('performance', 'Fig. 7(a-b), Table S5 (operator & end-to-end)', '8 min', {}, ...
    {'output/cpc_checks/performance_benchmark_operators.csv', ...
     'output/cpc_checks/performance_benchmark_e2e.csv'}, @stage_performance);
plan(end + 1) = mk('reciprocity', 'Table S2, Note S2.2', '0.2 min', {}, ...
    {'output/cpc_checks/reciprocity_audit.csv'}, @stage_reciprocity);
plan(end + 1) = mk('suite', 'Fig. 8(a-c), Figs. S1-S4, S6-S7; Table 2 (SED)', '0.8 h + 3.6 d (tier3_fdt)', {}, ...
    {'output/paper/results/convergence_grid.csv', 'output/paper/results/brownian_ensembles.csv', ...
     'output/paper/results/sed_arrangement_length.csv', 'output/paper/results/validation_fdt.csv'}, ...
    @stage_suite);
plan(end + 1) = mk('thermal', 'Fig. 6; Note S1.4 hold ablation', '2.0 h', {}, ...
    {'output/test_pb/pba_analysis.mat', 'output/test_pb/hold_ablation.csv'}, @stage_thermal);
plan(end + 1) = mk('cyano', 'Fig. 8(d); Table 2 (Brownian); Movie S2 data', '4.3 h', {'suite'}, ...
    {'output/FourPili-Thermal-Full/simulation_results.mat', ...
     'output/FourPili-Thermal-Body-10s/simulation_results.mat', ...
     'output/FourPili-Thermal-Body-10s-dtB10ms/simulation_results.mat', ...
     'output/cpc_checks/cyano_thermal_sed_comparison.csv', ...
     'output/cpc_checks/cyano_tier1_dtB_sensitivity.csv'}, @stage_cyano);
plan(end + 1) = mk('cyano_ensemble', 'Sec. 6.1, Note S3.3 equipartition (12 x 10 s)', '32 h', {}, ...
    {'output/cpc_checks/cyano_thermal_ensemble.csv'}, @stage_cyano_ensemble);
plan(end + 1) = mk('ecoli', 'Fig. 9; Table 2; Movies S3-S4; Note S3.4', '35 min', {}, ...
    {'output/Ecoli-Single-Polar-Flagellum/simulation_results.mat', ...
     'output/paper/results/ecoli_resolution.csv'}, @stage_ecoli);
plan(end + 1) = mk('parallel', 'Fig. 7(c-d), Table S5 (parfor and GPU rows)', '41 min', {'ecoli'}, ...
    {'output/cpc_checks/parallel_scaling_benchmark.csv', ...
     'output/cpc_checks/flowfield_gpu_benchmark.csv'}, @stage_parallel);
plan(end + 1) = mk('chlamy', 'Fig. 10, Figs. S8-S9; Table 2; Movie S5', '1.8 h', {}, ...
    {'output/Chlamy-3D-Helix-2s/simulation_results.mat', ...
     'output/Chlamy-Planar-Phase/dphi-00/simulation_results.mat', ...
     'output/chlamy_inverse/tab_1p00A.mat', 'output/chlamy_oop/oop_summary.csv'}, @stage_chlamy);
plan(end + 1) = mk('plotdata', 'data record of Figs. 9, 10, S9 & Sec. 6.1/6.2', '0.2 min', {'ecoli', 'chlamy'}, ...
    {'output/cpc_checks/app_ecoli_chlamy_plotdata.mat', ...
     'output/cpc_checks/ecoli_flow_decay.mat', ...
     'output/cpc_checks/cyano_rft_shielding.csv'}, @stage_plotdata);
plan(end + 1) = mk('figures', 'every figure PDF (Python)', '< 5 min', ...
    {'external', 'coupled_refs', 'root_gap', 'performance', 'suite', 'thermal', 'cyano', 'parallel', 'chlamy', 'plotdata'}, ...
    {'output/paper/results/figures/fig_convergence.pdf', ...
     'output/cpc_checks/figures/fig_helix_and_elastica.pdf', ...
     'output/cpc_checks/fig_chlamy_reference_overview.pdf', ...
     'output/root_gap/figures/fig_root_gap_sensitivity.pdf', ...
     'output/cpc_paper_figures/fig_performance_combined.pdf', ...
     'output/cpc_paper_figures/fig_app_chlamy.pdf'}, @stage_figures);
plan(end + 1) = mk('movies', 'Movies S2-S4', '20 min', {'cyano', 'ecoli'}, ...
    {'output/FourPili-Thermal-Full/bacteria_3d_motion_rerender.mp4', ...
     'output/Ecoli-Single-Polar-Flagellum/bacteria_3d_motion_rerender.mp4'}, @stage_movies);
end


function s = mk(name, items, time, needs, outputs, fun)
s = struct('name', name, 'items', items, 'time', time, 'needs', {needs}, ...
    'outputs', {outputs}, 'run', fun);
end


function names = resolve_stages(req, known)
if ischar(req) || isstring(req)
    req = cellstr(req);
end
if isscalar(req) && strcmpi(req{1}, 'all')
    names = known;
    return;
end
if isscalar(req) && strcmpi(req{1}, 'reviewer')
    names = {'tests', 'external', 'performance', 'reciprocity'};
    return;
end
bad = req(~ismember(req, known));
if ~isempty(bad)
    error('reproduce_paper:UnknownStage', 'Unknown stage(s): %s.  Available: all, reviewer, %s.', ...
        strjoin(bad, ', '), strjoin(known, ', '));
end
names = known(ismember(known, req));
end


%% ================================================================== stages

function stage_tests(~, ~)
s = run_cpc_tests('SkipExternal', true);
require_passed(s, 'run_cpc_tests');
s = cpc_ito_drift();
require_passed(s, 'cpc_ito_drift');
cpc_tier2_drift();
end


function stage_external(~, ~)
s = run_cpc_external_checks();
require_passed(s, 'run_cpc_external_checks');
end


function stage_coupled_refs(root, ~)
cpc_body_filament_reference();
hu_file = fullfile(root, 'chlamydomonas', 'Refers', 'hu2026_jfm', 'Dataset__Waveform1.mat');
if isfile(hu_file)
    cpc_hu_chlamy();
else
    fprintf(['  Notice: skipping cpc_hu_chlamy (Fig. 5c) -- external dataset not found:\n', ...
        '          %s\n', ...
        '          Download Hu et al. (2026) J. Fluid Mech. 1028 A16 supplementary waveform\n', ...
        '          archive and place Dataset__Waveform1.mat & Fig3__Fig3a.csv there.\n'], hu_file);
end
g_file = fullfile(root, 'chlamydomonas', 'Refers', ...
    'doi_10_5061_dryad_sbcc2frj6__v20250425', 'Simulation_Source', 'md19.0400.csv');
if isfile(g_file)
    cpc_gutierrez_chlamy('EpsMatch', 0.06);
else
    fprintf(['  Notice: skipping cpc_gutierrez_chlamy (Fig. 5d) -- external Dryad archive not found:\n', ...
        '          %s\n', ...
        '          Download doi:10.5061/dryad.sbcc2frj6 (Gutierrez et al. 2025) and unpack\n', ...
        '          Simulation_Source & Simulation_Data under chlamydomonas/Refers/.\n'], g_file);
end
end


function stage_root_gap(~, ~)
cpc_root_gap_sensitivity();
end


function stage_comparison(~, ~)
cpc_walker_comparison();
end


function stage_performance(~, ~)
s = cpc_performance_benchmark();
require_passed(s, 'cpc_performance_benchmark');
end


function stage_reciprocity(~, ~)
s = cpc_reciprocity_audit();
require_passed(s, 'cpc_reciprocity_audit');
end


function stage_suite(~, o)
stages = {'static', 'tier1_det', 'tier1_brown', 'tier2'};
if ~o.SkipFDT
    stages{end + 1} = 'tier3_fdt';
end
args = {'Stages', stages};
if ~isempty(o.Workers)
    args = [args, {'Workers', o.Workers}];
end
% paper_run_stages keeps its own diary and switches it off when it returns.
resume_log = onCleanup(@() resume_diary(o.diary_file));
R = paper_run_stages(args{:});
bad = ~strcmp(R.status, 'ok') | R.failed_jobs > 0;
if any(bad) || height(R) < numel(stages)
    error('reproduce_paper:SuiteIncomplete', ...
        'Paper suite incomplete (see output/paper/_failed); repeat the call to resume.');
end
end


function stage_thermal(~, o)
n_workers = 24;
if ~isempty(o.Workers)
    n_workers = o.Workers;
end
pba_run_all(n_workers);
pba_analyse();
pba_hold_ablation();
end


function stage_cyano(root, o)
if paper_prepare_case(fullfile(root, 'output', 'FourPili-Thermal-Full'), o.Force)
    paper_run_compare_thermal('full', 10);
end
paper_cyano_thermal_comparison('Force', o.Force);
end


function stage_cyano_ensemble(~, ~)
paper_cyano_thermal_ensemble('Seeds', 1:12);
end


function stage_ecoli(~, o)
paper_run_ecoli('Force', o.Force);
paper_ecoli_resolution('Force', o.Force);
end


function stage_parallel(~, ~)
s = cpc_parallel_and_flowfield_benchmark();
require_passed(s, 'cpc_parallel_and_flowfield_benchmark');
end


function stage_chlamy(root, o)
if paper_prepare_case(fullfile(root, 'output', 'Chlamy-3D-Helix-2s'), o.Force)
    chlamy_run_preset('HELIX3D_2S');
end
run_planar_phase_sweep();
paper_chlamy_inverse();
oop_args = {'Force', o.Force};
if ~isempty(o.Workers)
    oop_args = [oop_args, {'Workers', o.Workers}];
end
paper_chlamy_oop(oop_args{:});
end


function stage_plotdata(~, ~)
paper_export_app_plotdata();
end


function stage_figures(root, o)
scripts = {'plot_nature_figures.py', 'plot_cpc_external_checks.py', 'plot_cpc_paper_figures.py'};
for k = 1:numel(scripts)
    run_python_script(root, o.Python, scripts{k});
end

% Optional standalone verification figures: run automatically when their CSV inputs exist.
optional_figs = { ...
    'plot_chlamy_reference_overview.py', ...
    {'output/cpc_checks/higdon_helix_body.csv', ...
     'output/cpc_checks/hu_chlamy.csv', ...
     'output/cpc_checks/gutierrez_eps06.csv'}, ...
    'cpc_body_filament_reference, cpc_hu_chlamy, cpc_gutierrez_chlamy'; ...
    'plot_root_gap_sensitivity.py', ...
    {'output/root_gap/root_gap_resistance.csv', ...
     'output/root_gap/root_gap_chlamy.csv'}, ...
    'cpc_root_gap_sensitivity'};
for k = 1:size(optional_figs, 1)
    script_name = optional_figs{k, 1};
    req_files = optional_figs{k, 2};
    have = cellfun(@(f) isfile(fullfile(root, f)), req_files);
    if all(have)
        run_python_script(root, o.Python, script_name);
    else
        fprintf('Skipping %s (missing input(s): %s; generate via %s).\n', ...
            script_name, strjoin(req_files(~have), ', '), optional_figs{k, 3});
    end
end
end


function run_python_script(root, python_exe, script_name)
cmd = sprintf('"%s" "%s"', python_exe, fullfile(root, 'post_processing', script_name));
fprintf('>> %s\n', cmd);
[st, out] = system(cmd);
fprintf('%s', out);
if st ~= 0
    error('reproduce_paper:PythonFailed', '%s exited with status %d.', script_name, st);
end
end


function stage_movies(root, ~)
thermal_mat = fullfile(root, 'output', 'FourPili-Thermal-Full', 'simulation_results.mat');
ecoli_mat = fullfile(root, 'output', 'Ecoli-Single-Polar-Flagellum', 'simulation_results.mat');
render_animation_from_results(thermal_mat);              % Movie S2
render_animation_from_results(ecoli_mat);                % Movie S3
render_flowfield_from_results(ecoli_mat, 'animation');   % Movie S4
end


function require_passed(s, name)
if ~(isstruct(s) && isfield(s, 'passed') && s.passed)
    error('reproduce_paper:CheckFailed', '%s did not pass.', name);
end
end


function resume_diary(diary_file)
if ~isempty(diary_file)
    diary(diary_file);
end
end


%% ================================================================= dry run

function report = dry_run(plan, names, root, o)
fprintf('\n%-12s %-50s %-26s %s\n', 'stage', 'paper items', 'time (paper workstation)', 'outputs present');
rows = cell(numel(names), 4);
for i = 1:numel(names)
    st = plan(strcmp({plan.name}, names{i}));
    have = cellfun(@(f) isfile(fullfile(root, f)), st.outputs);
    fprintf('%-12s %-50s %-26s %d/%d\n', st.name, st.items, st.time, nnz(have), numel(have));
    missing_needs = setdiff(st.needs, names);
    if ~isempty(missing_needs)
        fprintf('%12s   needs the outputs of: %s\n', '', strjoin(missing_needs, ', '));
    end
    rows(i, :) = {st.name, st.time, nnz(have), numel(have)};
end
report = cell2table(rows, 'VariableNames', {'stage', 'time', 'outputs_present', 'outputs_expected'});

fprintf('\nRequirements:\n');
has_pct = license('test', 'Distrib_Computing_Toolbox') && ~isempty(ver('parallel'));
fprintf('  Parallel Computing Toolbox : %s\n', yes_no(has_pct));
has_gpu = false;
if has_pct
    try
        has_gpu = gpuDeviceCount('available') > 0;
    catch
        has_gpu = false;
    end
end
fprintf('  CUDA GPU (optional)        : %s\n', yes_no(has_gpu));
[st, out] = system(sprintf('"%s" --version', o.Python));
fprintf('  Python (%s)%s: %s\n', o.Python, blanks(max(1, 19 - numel(o.Python))), ...
    tern(st == 0, strtrim(out), 'not found'));
gait = paper_dryad_gait_file(root);
fprintf('  Dryad gait (Figs. 10a, S8) : %s\n', tern(isfile(gait), 'found', ['missing: ' gait]));
hu_file = fullfile(root, 'chlamydomonas', 'Refers', 'hu2026_jfm', 'Dataset__Waveform1.mat');
fprintf('  Hu et al. 2026 (Fig. 5c)   : %s\n', tern(isfile(hu_file), 'found', ['missing: ' hu_file]));
g_file = fullfile(root, 'chlamydomonas', 'Refers', ...
    'doi_10_5061_dryad_sbcc2frj6__v20250425', 'Simulation_Source', 'md19.0400.csv');
fprintf('  Gutierrez Dryad (Fig. 5d)  : %s\n', tern(isfile(g_file), 'found', ['missing: ' g_file]));
walker = fullfile(root, 'external', '3d-filaments', 'dz_free_space.m');
fprintf('  Walker et al. (Table S6)   : %s\n', tern(isfile(walker), 'found', ['missing: ' fileparts(walker)]));

if any(strcmp(names, 'suite'))
    fprintf('\nPaper suite (validation/paper):\n');
    stages = {'static', 'tier1_det', 'tier1_brown', 'tier2'};
    if ~o.SkipFDT
        stages{end + 1} = 'tier3_fdt';
    end
    paper_run_stages('Stages', stages, 'DryRun', true);
    cd(root);
end
end


function s = yes_no(flag)
s = tern(flag, 'yes', 'no');
end


function s = tern(flag, a, b)
if flag
    s = a;
else
    s = b;
end
end


function add_paths(root)
addpath(root);
addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'validation'));
addpath(fullfile(root, 'validation', 'reference'));
addpath(fullfile(root, 'validation', 'thermal'));
addpath(fullfile(root, 'validation', 'paper'));
addpath(fullfile(root, 'chlamydomonas'));
addpath(fullfile(root, 'chlamydomonas', 'core'));
addpath(fullfile(root, 'chlamydomonas', 'cases'));
addpath(fullfile(root, 'post_processing'));
addpath(fullfile(root, 'MATLAB Add-On', 'Suite of functions to perform uniform sampling of a sphere'));
end
