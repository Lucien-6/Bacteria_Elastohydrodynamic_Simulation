function pba_recover_rep(tag, rep, wall_s)
%PBA_RECOVER_REP  Build rep###.mat of an ensemble from a completed run directory
%
%  For a realisation whose simulation finished and saved its results but
%  whose job failed afterwards (e.g. in the export of the summary figure).
%  Writes the same fields as pba_ensemble / pba_job.  Only for runs with the
%  pilus noise on (the mode amplitudes are taken from results.pili_modes).
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-11-12

here = fileparts(mfilename('fullpath'));  root = fileparts(fileparts(here));
d  = fullfile(root, 'output', 'test_pb', tag);
od = fullfile(d, sprintf('run%03d', rep));
L  = load(fullfile(od, 'simulation_results.mat'));
res = L.results;  params = L.params;
assert(isfield(res, 'completed') && res.completed, 'run did not complete');
assert(isfield(res, 'pili_modes') && ~isempty(res.pili_modes.a), 'no pilus mode record');
cfg = jsondecode(fileread(fullfile(od, 'config.json')));

S = struct();
S.t = res.t(:)';  S.X_cm = res.X_cm;  S.q = res.q;
S.wall_s = wall_s;  S.n_intervals = numel(res.brownian_step_sizes_s);
S.seed = str2double(regexp(fileread(fullfile(od, 'brownian_rng_seed.txt')), '\d{4,}', 'match', 'once'));
S.Temper = params.dim.Temper;  S.dt_B = cfg.brownian.dt_B_ratio * cfg.simulation.dt;
S.pili_brown = true;
S.a = res.pili_modes.a;  S.elastic_kT = res.pili_modes.elastic_energy_kT;
S.tau_s = res.pili_modes.tau_s;  S.order = res.pili_modes.order;
S.kT_dimless = res.pili_modes.kT_dimless;
S.N_body = params.N_body;  S.N_segments = params.N_segments;
S.L_0 = params.scales.L_0;  S.T_0 = params.scales.T_0;

ref = load(fullfile(d, 'rep001.mat'));
fprintf('recovered %s rep %d: %d outputs, %d intervals, seed %d, T = %.4g K, dt_B = %.4g s\n', ...
    tag, rep, numel(S.t), S.n_intervals, S.seed, S.Temper, S.dt_B);
fprintf('  reference rep001: %d outputs, %d intervals, seed %d, T = %.4g K, dt_B = %.4g s\n', ...
    numel(ref.t), ref.n_intervals, ref.seed, ref.Temper, ref.dt_B);
assert(isequal(sort(fieldnames(S)), sort(fieldnames(ref))), 'field set differs from the other realisations');
assert(numel(S.t) == numel(ref.t) && S.n_intervals == ref.n_intervals && ...
    abs(S.dt_B - ref.dt_B) < 1e-12 && S.Temper == ref.Temper && S.seed == ref.seed + rep - 1, ...
    'recovered realisation is not consistent with the ensemble');
save(fullfile(d, sprintf('rep%03d.mat', rep)), '-struct', 'S', '-v7');
end
