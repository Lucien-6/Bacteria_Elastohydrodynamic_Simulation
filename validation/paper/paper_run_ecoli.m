function [results, params, output_dir] = paper_run_ecoli(varargin)
%PAPER_RUN_ECOLI  Production run of the single-flagellum E. coli swimmer (Fig. 12)
%
%  Description:
%    Runs configs/config_ecoli_single_flagellum.json headless: no preview, no
%    dialogs and no in-run animation, which is the configuration stored in the
%    config.json snapshot of the run behind Fig. 12, the E. coli row of
%    Table 5, Supplementary Movies S3-S4 and the flow-field benchmark of
%    Fig. 10.  Output: output/Ecoli-Single-Polar-Flagellum/.  A completed run
%    in that folder is reused unless 'Force' is true.
%
%  Syntax:
%    paper_run_ecoli
%    paper_run_ecoli('Force', true)
%    [results, params, output_dir] = paper_run_ecoli(...)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04

ip = inputParser;
addParameter(ip, 'Force', false);
parse(ip, varargin{:});

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
old_dir = cd(root);
restore_dir = onCleanup(@() cd(old_dir));
addpath(root);
addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'validation', 'paper'));

output_dir = fullfile(root, 'output', 'Ecoli-Single-Polar-Flagellum');
if ~paper_prepare_case(output_dir, ip.Results.Force)
    results = [];
    params = [];
    if nargout > 0
        S = load(fullfile(output_dir, 'simulation_results.mat'), 'results', 'params');
        results = S.results;
        params = S.params;
    end
    return;
end

cfg = load_sim_config(fullfile(root, 'configs', 'config_ecoli_single_flagellum.json'));
cfg.preview_initial = false;
cfg.generate_animation = false;
cfg.auto_confirm = true;
[results, params, output_dir] = run_simulation(cfg);
end
