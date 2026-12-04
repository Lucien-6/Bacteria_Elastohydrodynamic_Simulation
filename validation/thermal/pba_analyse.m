function R = pba_analyse(tags, out_name)
%PBA_ANALYSE  Acceptance statistics of the pilus thermal-fluctuation ensembles
%
%  For every ensemble of pba_run_all the simulated statistics are compared
%  with the exact covariance recursion of the linearised model
%  (pba_linear_model / pba_linear_cov) built at the same resolution,
%  temperature and Brownian interval, and for the same noise scheme:
%
%   * Var[a_j(t)] / kT of the thermal modes, runs started from rest
%   * total bending energy and twist energy of the filaments
%   * body-frame diffusivities MSD(lag) / (2 lag) of the stationary part
%
%  Results go to output/test_pb/pba_analysis.mat.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-11-11

if nargin < 1, tags = {'D1', 'D1c', 'C1', 'D4', 'D4c', 'C4'}; end
here = fileparts(mfilename('fullpath'));  root = fileparts(fileparts(here));
addpath(here);
case_of = struct('D1', 'VAL-ein-pili1', 'D1c', 'VAL-ein-pili1', 'C1', 'VAL-ein-pili1', ...
                 'D4', 'VAL-ein-pili4', 'D4c', 'VAL-ein-pili4', 'C4', 'VAL-ein-pili4');
lags_s = [0.002 0.01 0.05 0.2];
R = struct();
lm_cache = struct();

for it = 1:numel(tags)
    tag = tags{it};
    d = fullfile(root, 'output', 'test_pb', tag);
    f = dir(fullfile(d, 'rep*.mat'));
    if isempty(f), fprintf('[%s] no realisations found\n', tag); continue; end
    C = cell(1, numel(f));
    load_vars = {'a', 'elastic_kT', 't', 'dt_B', 'kT_dimless', 'order', 'pili_brown', ...
        'X_cm', 'q', 'wall_s', 'n_intervals', 'Temper', 'N_body', 'tau_s'};
    for ir = 1:numel(f)
        C{ir} = load(fullfile(d, f(ir).name), load_vars{:});
    end
    S = [C{:}];                             % struct array, one element per realisation
    nR = numel(S);  t = S(1).t;  NT = numel(t);  dtB = S(1).dt_B;
    a  = cat(3, S.a);                       % [n x NT x nR]
    Ee = cat(3, S.elastic_kT);              % [2 x NT x nR]
    kT = S(1).kT_dimless;  order = S(1).order(:);  n = size(a, 1);
    coupled = S(1).pili_brown;
    scheme = 'body';  if coupled, scheme = 'coupled'; end

    % ---- linear model at the same resolution (temperature only scales the noise)
    cid = case_of.(regexp(tag, '^[A-Za-z0-9]+', 'match', 'once'));   % 'D1_v2' -> case of 'D1'
    key = matlab.lang.makeValidName(cid);
    if ~isfield(lm_cache, key)
        [params, Z0] = pb_setup(cid, 'N_body', 100);
        lm_cache.(key).lm = pba_linear_model(params, Z0, 2);
        lm_cache.(key).R0 = quat_to_rotmat(Z0(4:7));
    end
    lm = lm_cache.(key).lm;  R0 = lm_cache.(key).R0;
    assert(lm.n == n && isequal(lm.order(:), order), 'mode set of the run differs from the linear model');
    th  = pba_linear_cov(lm, kT, dtB, NT - 1, scheme, 'rest');
    ths = pba_linear_cov(lm, kT, dtB, round(max(lags_s) / dtB), scheme, 'stationary');

    % ---- mode variances
    var_sim = mean(a.^2, 3) / kT;                              % [n x NT]
    var_th  = th.var_a / kT;
    % stationary window: every thermal mode within 2 % of its stationary value in the theory
    i_eq = find(all(th.var_a >= 0.98 * th.var_a_stat, 1), 1);
    if isempty(i_eq) || i_eq > 0.7 * NT, i_eq = round(0.5 * NT); end
    w = i_eq:NT;
    rep_mean = squeeze(mean(a(:, w, :).^2, 2)) / kT;           % [n x nR]
    no = max(order);
    eq = struct('sim', zeros(1, no), 'se', zeros(1, no), 'theory', zeros(1, no));
    for o = 1:no
        m = order == o;
        r = mean(rep_mean(m, :), 1);                           % per realisation
        eq.sim(o) = mean(r);  eq.se(o) = std(r) / sqrt(nR);
        eq.theory(o) = mean(mean(var_th(m, w), 2));
    end
    % growth from rest: time-resolved ratio of the order-averaged variances
    grow = struct('t', t, 'sim', zeros(no, NT), 'theory', zeros(no, NT));
    for o = 1:no
        grow.sim(o, :)    = mean(var_sim(order == o, :), 1);
        grow.theory(o, :) = mean(var_th(order == o, :), 1);
    end

    % ---- elastic energy
    Eb = squeeze(Ee(1, w, :));  Et = squeeze(Ee(2, w, :));
    el.bend = mean(Eb(:));  el.bend_se = std(mean(Eb, 1)) / sqrt(nR);
    el.twist = mean(Et(:));  el.twist_share = el.twist / el.bend;
    el.thermal = sum(eq.sim .* arrayfun(@(o) nnz(order == o), 1:no)) / 2;
    el.bend_theory = stationary_energy(lm, kT, dtB, scheme);

    % ---- body-frame increments of the stationary part
    nl = numel(lags_s);
    D_sim = zeros(6, nl);  D_se = zeros(6, nl);  D_th = zeros(6, nl);
    T0 = blkdiag(R0, R0);
    for il = 1:nl
        k = round(lags_s(il) / dtB);
        if i_eq + k > NT, D_sim(:, il) = NaN; D_se(:, il) = NaN; continue; end
        msd_rep = zeros(6, nR);
        for r = 1:nR
            X = S(r).X_cm;  q = S(r).q;
            idx = i_eq:(NT - k);
            acc = zeros(6, 1);
            for i = idx
                Ri = quat_to_rotmat(q(:, i));  Rj = quat_to_rotmat(q(:, i + k));
                dx = Ri' * (X(:, i + k) - X(:, i));
                dth = rotvec(Ri' * Rj);
                acc = acc + [dx; dth].^2;
            end
            msd_rep(:, r) = acc / numel(idx);
        end
        D_sim(:, il) = mean(msd_rep, 2) / (2 * lags_s(il));
        D_se(:, il)  = std(msd_rep, 0, 2) / sqrt(nR) / (2 * lags_s(il));
        Cb = T0' * ths.C_body(:, :, k + 1) * T0;
        D_th(:, il) = diag(Cb) / (2 * lags_s(il));
    end
    D_rigid = diag(T0' * lm.mu_rigid * T0) * kT / lm.T_0;
    D_flex  = diag(T0' * lm.mu_body  * T0) * kT / lm.T_0;

    wall = [S.wall_s];  nint = [S.n_intervals];
    out = struct('tag', tag, 'case_id', cid, 'n_rep', nR, 'T_obs', t(end), 'dt_B', dtB, 'Temper', S(1).Temper, ...
        'scheme', scheme, 'N_body', S(1).N_body, 'order', order, 'tau_s', S(1).tau_s(:), ...
        't_eq', t(i_eq), 'eq', eq, 'grow', grow, 'elastic', el, 'lags_s', lags_s, ...
        'D_sim', D_sim, 'D_se', D_se, 'D_th', D_th, 'D_rigid', D_rigid, 'D_flex', D_flex, ...
        'wall_per_interval', mean(wall ./ nint), 'kT', kT);
    R.(tag) = out;

    fprintf('\n===== %s | %s | %s scheme | T = %.4g K | %d realisations x %.2f s | N_body %d | dt_B %.3g s =====\n', ...
        tag, cid, scheme, out.Temper, nR, t(end), out.N_body, dtB);
    fprintf('wall time per interval (single thread, incl. overhead): %.2f s\n', out.wall_per_interval);
    fprintf('stationary window t >= %.3f s\n', out.t_eq);
    for o = 1:no
        fprintf('  order %d: <a^2>/kT  simulation %.3f +/- %.3f | linear theory %.3f | ratio %.3f (%.1f sigma)\n', ...
            o, eq.sim(o), eq.se(o), eq.theory(o), eq.sim(o) / eq.theory(o), (eq.sim(o) - eq.theory(o)) / eq.se(o));
    end
    fprintf('  bending energy %.3f +/- %.3f kT (linear theory %.3f; thermal modes hold %.3f) | twist/bend %.2e\n', ...
        el.bend, el.bend_se, el.bend_theory, el.thermal, el.twist_share);
    names = {'Dt_1', 'Dt_2', 'Dt_3', 'Dr_1', 'Dr_2', 'Dr_3'};
    fprintf('  body-frame diffusivity MSD/(2 lag) [L_0^2/s | rad^2/s], simulation / linear theory:\n');
    fprintf('  %-6s %-12s %-12s', 'comp', 'kT mu_flex', 'kT mu_rigid');
    fprintf(' | lag %-5.3g s             ', lags_s);  fprintf('\n');
    for c = 1:6
        fprintf('  %-6s %-12.4g %-12.4g', names{c}, D_flex(c), D_rigid(c));
        for il = 1:nl
            fprintf(' | %.4f+/-%.4f / %.4f', D_sim(c, il), D_se(c, il), D_th(c, il));
        end
        fprintf('\n');
    end
end
if nargin < 2 || isempty(out_name), out_name = 'pba_analysis.mat'; end
save(fullfile(root, 'output', 'test_pb', out_name), 'R');
end

function E = stationary_energy(lm, kT, dtB, scheme)
o = pba_linear_cov(lm, kT, dtB, 1, scheme, 'rest');
E = o.E_stat;
end

function v = rotvec(Rm)
%  rotation vector of a rotation matrix (angle < pi)
c = max(-1, min(1, (trace(Rm) - 1) / 2));
ang = acos(c);
w = [Rm(3, 2) - Rm(2, 3); Rm(1, 3) - Rm(3, 1); Rm(2, 1) - Rm(1, 2)];
if ang < 1e-8
    v = w / 2;
else
    v = w * (ang / (2 * sin(ang)));
end
end
