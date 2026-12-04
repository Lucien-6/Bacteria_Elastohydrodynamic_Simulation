function T = paper_chlamy_oop(varargin)
%PAPER_CHLAMY_OOP  Out-of-plane spin screen of the 3-D Chlamydomonas beat (Supplementary Fig. S7)
%
%  Description:
%    Eight three-beat runs of the biflagellate model driven by the measured
%    gait (chlamydomonas/data/fit_1p00A.mat) with a proximal 1-omega
%    out-of-plane envelope of ratio r_perp (s_w = 0.20, delta_perp = pi/2):
%
%      tag      r_perp  tilt_deg    perp_sign   role
%      OOP0     0.00    [17 17]     [+1 -1]     tilt only
%      OOP05    0.05    [17 17]     [+1 -1]
%      OOP10    0.10    [17 17]     [+1 -1]
%      OOP15    0.15    [17 17]     [+1 -1]
%      OOP20    0.20    [17 17]     [+1 -1]
%      OOP10M   0.10    [17 17]     [-1 +1]     reversed chirality
%      OOP10F   0.10    [ 0  0]     [+1 -1]     out-of-plane only (no tilt)
%      OOP10S   0.10    [17 17]     [+1 +1]     same-sign drive
%
%    Each run is written to output/chlamy_oop_<tag>/ and reused when it has
%    completed; missing runs are integrated in parallel (one BLAS thread per
%    worker).  The swimming analysis (one skipped beat) is summarised in
%    output/chlamy_oop/oop_summary.csv: tag, r_perp, U_fwd_um_s, spin_Hz.
%
%  Syntax:
%    T = paper_chlamy_oop
%    T = paper_chlamy_oop('Workers', 8, 'Force', false)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04

ip = inputParser;
addParameter(ip, 'Workers', 8);
addParameter(ip, 'Force', false);
parse(ip, varargin{:});

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
old_dir = cd(root);
restore_dir = onCleanup(@() cd(old_dir));
addpath(root);
addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'validation', 'paper'));
addpath(fullfile(root, 'chlamydomonas'));
addpath(fullfile(root, 'chlamydomonas', 'core'));

S_fit = load(fullfile(root, 'chlamydomonas', 'data', 'fit_1p00A.mat'), 'fit');
tab_base = S_fit.fit;
cfg_file = fullfile(root, 'configs', 'config_chlamy_biflagellate_gz.json');
specs = { ...
    'OOP0',   0.00, [17, 17], [1, -1]; ...
    'OOP05',  0.05, [17, 17], [1, -1]; ...
    'OOP10',  0.10, [17, 17], [1, -1]; ...
    'OOP15',  0.15, [17, 17], [1, -1]; ...
    'OOP20',  0.20, [17, 17], [1, -1]; ...
    'OOP10M', 0.10, [17, 17], [-1, 1]; ...
    'OOP10F', 0.10, [ 0,  0], [1, -1]; ...
    'OOP10S', 0.10, [17, 17], [1,  1]};
n_cases = size(specs, 1);
case_dirs = cell(n_cases, 1);
must_run = false(n_cases, 1);
for i = 1:n_cases
    case_dirs{i} = fullfile(root, 'output', ['chlamy_oop_' specs{i, 1}]);
    must_run(i) = paper_prepare_case(case_dirs{i}, ip.Results.Force);
end

todo_specs = specs(must_run, :);
if ~isempty(todo_specs)
    n_workers = min([ip.Results.Workers, size(todo_specs, 1), feature('numcores')]);
    pool = gcp('nocreate');
    if isempty(pool)
        parpool('Processes', n_workers);
    end
    parfor j = 1:size(todo_specs, 1)
        run_one(root, cfg_file, tab_base, todo_specs(j, :));
    end
end

tags = strings(n_cases, 1);
r_perps = zeros(n_cases, 1);
u_fwds = zeros(n_cases, 1);
spins = zeros(n_cases, 1);
for i = 1:n_cases
    S = load(fullfile(case_dirs{i}, 'simulation_results.mat'), 'results');
    an = chlamy_swim_analysis(S.results, struct('f_Hz', tab_base.f_Hz, 'n_skip', 1));
    tags(i) = string(specs{i, 1});
    r_perps(i) = specs{i, 2};
    u_fwds(i) = an.U_fwd_um_s;
    spins(i) = an.spin_Hz;
    fprintf('[OOP] %-6s r_perp=%.2f -> U_fwd=%.2f um/s, spin=%.4f Hz\n', ...
        specs{i, 1}, r_perps(i), u_fwds(i), spins(i));
end

out_dir = fullfile(root, 'output', 'chlamy_oop');
if ~isfolder(out_dir)
    mkdir(out_dir);
end
T = table(tags, r_perps, u_fwds, spins, 'VariableNames', {'tag', 'r_perp', 'U_fwd_um_s', 'spin_Hz'});
writetable(T, fullfile(out_dir, 'oop_summary.csv'));
disp(T);
end


function run_one(root, cfg_file, tab_base, spec)
%RUN_ONE  Integrate one out-of-plane case on a worker
cd(root);
maxNumCompThreads(1);
tag = spec{1};
rp = spec{2};
if rp > 0
    tab = chlamy_make_perp_envelope(tab_base, struct('r_perp', rp, 'r_perp2', 0, ...
        's_w', 0.20, 'delta_perp', pi/2, 'delta_perp2', pi/2, 'quiet', true));
else
    tab = tab_base;
end
ov = struct('case_name', ['chlamy_oop_' tag], 'moment_table', tab, ...
    'tilt_deg', spec{3}, 'perp_sign', spec{4}, 'drive_amp', [1, 1], 'drive_amp_perp', [1, 1], ...
    'T_obs', 3 / tab_base.f_Hz, 'rel_tol', 1e-4, 'abs_tol', 1e-4, ...
    'silent', true, 'generate_animation', false, 'compute_flowfield', false);
chlamy_run_case(cfg_file, ov);
end
