function R = pba_hold_ablation(varargin)
%PBA_HOLD_ABLATION  Modal mobility with and without the hold of the non-thermal pilus modes
%
%  Description:
%    The Tier-2 sampler probes the joint mobility of the body and the
%    thermal bending modes with every non-thermal pilus mode (all twist
%    modes and the faster bending modes) held fixed.  This driver measures
%    what the hold changes on the capsule with one 3 um filament of the
%    Tier-2 acceptance ensembles (VAL-ein-pili1, N_body = 100, 293.15 K).
%    Four probes are compared: every non-thermal mode held (production),
%    only the twist modes held, only the fast bending modes held, and no
%    hold.  The modal mobility is the diagonal of the modal block of
%    M_joint.
%
%      Part 1  bent state: a constant modal load bends the four thermal
%              modes to a fifth of their thermal amplitude, a_j = sqrt(kT)/5,
%              and the state is relaxed to rest; the modal mobilities are
%              divided by the relaxation rates of the straight filament.
%      Part 2  thermal trajectory: one Tier-2 run of 1.5 s (the seed of
%              realisation 1 of ensemble D1); at every saved state in
%              0.5-1.5 s the first-order modal mobility of each partial
%              hold is divided by the production value.
%
%    Output: output/test_pb/hold_ablation.csv (one row per probe and part)
%    and output/test_pb/hold_ablation.mat.
%
%  Syntax:
%    R = pba_hold_ablation
%    R = pba_hold_ablation('TObs', 1.5, 'TStart', 0.5, 'Stride', 5)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04

ip = inputParser;
addParameter(ip, 'TObs', 1.5);
addParameter(ip, 'TStart', 0.5);
addParameter(ip, 'Stride', 5);
parse(ip, varargin{:});

here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(here));
old_dir = cd(root);
restore_dir = onCleanup(@() cd(old_dir));
addpath(root); addpath(here); addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'validation', 'paper'));
w_state = warning('off', 'all');
restore_warn = onCleanup(@() warning(w_state));
out_dir = fullfile(root, 'output', 'test_pb');
if ~isfolder(out_dir), mkdir(out_dir); end

%% Tier-2 run of the acceptance case (also provides params and the mode set)
P = paper_params();
specs = paper_cases_define(P);
spec = specs(strcmp({specs.id}, 'VAL-ein-pili1'));
cfg = paper_make_cfg(spec, P, 1);
cfg.dt_B = 0.002;  cfg.dt = 0.002;  cfg.N_body = 100;  cfg.T_obs = ip.Results.TObs;
cfg.enable_pili_brown  = true;
cfg.brown_rng_seed     = 911001;
cfg.case_name          = 'test_pb/hold_ablation_run';
cfg.generate_animation = false;
cfg.compute_flowfield  = false;
cfg.preview_initial    = false;
cfg.auto_confirm       = true;
cfg.silent             = true;
run_dir = fullfile(root, 'output', 'test_pb', 'hold_ablation_run');
if isfolder(run_dir), rmdir(run_dir, 's'); end
t_run = tic;
[res, params, od] = run_simulation(cfg);
assert(~isempty(res) && res.completed, 'pba_hold_ablation: the Tier-2 run did not complete');
fprintf('Tier-2 run: %.1f s simulated in %.0f s\n', cfg.T_obs, toc(t_run));

quiet = @(varargin) [];
params.logf = quiet;  params.logf_file = quiet;
bp = params.brown_pili;
kT = 1.380649e-23 * params.dim.Temper / (params.scales.F_0 * params.scales.L_0);
variants = hold_variants(bp);
names = {variants.name};

%% Part 1: bent state at a fifth of the thermal amplitude
Z0 = init_coupled_state(params, quiet);
[Z0, p0] = adaptive_basis_check(Z0, params);
[~, info0] = compute_effective_coupled_brownian(Z0, p0);
g = sqrt(kT) / 5 * ones(bp.n_modes, 1);
pl = p0;
pl.brown_pili_force = reshape(info0.P_load(:, 7:end) * g, 3, []);
opts = odeset('RelTol', 1e-8, 'AbsTol', 1e-10);
sol = ode15s(@(t, Z) ode_coupled_rhs(t, Z, pl), [0, 14 / min(bp.rate)], Z0, opts);
Zb = sol.y(:, end);
Zb(4:7) = Zb(4:7) / norm(Zb(4:7));
[Zb, pb] = adaptive_basis_check(Zb, p0);
a_b = pili_mode_amplitudes(Zb, pb);
fprintf('Part 1: bent state a / sqrt(kT) = %s\n', mat2str(a_b' / sqrt(kT), 3));
rows = {};
for v = 1:numel(variants)
    m = modal_mobility(Zb, pb, variants(v));
    r = m ./ bp.rate;
    fprintf('   %-18s modal mobility / straight relaxation rate: %s\n', names{v}, mat2str(r', 4));
    rows{end + 1} = table("bent_a_kT_over_5", string(names{v}), min(r), median(r), max(r), numel(r), ...
        'VariableNames', {'part', 'probe', 'ratio_min', 'ratio_median', 'ratio_max', 'n'}); %#ok<AGROW>
end

%% Part 2: states of the thermal trajectory
fs = res.flow_state;
t = res.t(:);
idx = find(t >= ip.Results.TStart);
idx = idx(1:ip.Results.Stride:end);
first = find(bp.order == 1);
ratio = zeros(numel(first), numel(idx), numel(variants));
for i = 1:numel(idx)
    p = params;
    for k = 1:numel(p.rot), p.rot{k} = fs.rot{k}(:, :, idx(i)); end
    Zi = fs.Z(:, idx(i));
    m_ref = modal_mobility(Zi, p, variants(1));
    for v = 1:numel(variants)
        m = modal_mobility(Zi, p, variants(v));
        ratio(:, i, v) = m(first) ./ m_ref(first);
    end
end
fprintf('Part 2: %d states in %.2f-%.2f s, first-order modal mobility / production probe\n', ...
    numel(idx), t(idx(1)), t(idx(end)));
for v = 2:numel(variants)
    r = reshape(ratio(:, :, v), [], 1);
    fprintf('   %-18s median %.3f | max %.3f\n', names{v}, median(r), max(r));
    rows{end + 1} = table("trajectory_293K", string(names{v}), min(r), median(r), max(r), numel(r), ...
        'VariableNames', {'part', 'probe', 'ratio_min', 'ratio_median', 'ratio_max', 'n'}); %#ok<AGROW>
end

T = vertcat(rows{:});
writetable(T, fullfile(out_dir, 'hold_ablation.csv'));
R = struct('table', T, 'bent_amplitude_over_sqrt_kT', a_b / sqrt(kT), 'ratio', ratio, ...
    't_states', t(idx), 'probes', {names}, 'run_dir', od);
save(fullfile(out_dir, 'hold_ablation.mat'), 'R');
if isfolder(run_dir), rmdir(run_dir, 's'); end
end


function variants = hold_variants(bp)
%HOLD_VARIANTS  Production hold and its partial versions (twist / fast bending columns)
U_hold = bp.A_hold ./ sqrt((bp.layout.wK .* bp.layout.wE)');
is_bend = sum(U_hold(bp.layout.comp < 3, :).^2, 1) >= 0.5;
sets = {true(size(is_bend)), ~is_bend, is_bend, false(size(is_bend))};
labels = {'all_held', 'twist_held_only', 'bending_held_only', 'none_held'};
variants = struct('name', labels, 'cols', sets);
end


function m = modal_mobility(Z, p, variant)
%MODAL_MOBILITY  Diagonal of the modal block of M_joint for one hold set
p.brown_pili.Q_hold = p.brown_pili.Q_hold(:, variant.cols);
p.brown_pili.A_hold = p.brown_pili.A_hold(:, variant.cols);
M = compute_effective_coupled_brownian(Z, p);
m = diag(M(7:end, 7:end));
end
