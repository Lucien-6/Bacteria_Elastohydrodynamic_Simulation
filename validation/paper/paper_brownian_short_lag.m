function T = paper_brownian_short_lag(varargin)
%PAPER_BROWNIAN_SHORT_LAG  Short-lag diffusivity of the Tier-1 Brownian ensembles (Fig. 7)
%
%  Description:
%    paper_collect fits D_T to the time-averaged mean-square displacement on
%    the lags 0.1 T to 0.5 T, where a 100-run capsule ensemble has a
%    standard error of 4-6 %.  This function evaluates the same trajectories
%    at the output step dt,
%
%        D_T = <|X(t + dt) - X(t)|^2> / (6 dt),
%
%    with the standard error over the independent runs, together with the
%    correlation coefficient of consecutive increments, which is zero for a
%    scheme that draws an independent force in every interval.  The mean
%    increment is removed when gravity acts.  Predictions are those of
%    brownian_ensembles.csv: the effective mobility of the discrete body for
%    capsules, Stokes-Einstein for the sphere; for the sphere the table also
%    lists the discrete-mobility predictions divided by Stokes-Einstein.
%    Reads the markers in output/<OutRoot>/_done and writes
%    output/<OutRoot>/results/brownian_short_lag.csv.
%
%  Syntax:
%    T = paper_brownian_short_lag
%    T = paper_brownian_short_lag('OutRoot', 'paper')
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04

ip = inputParser;
addParameter(ip, 'OutRoot', 'paper');
parse(ip, varargin{:});
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(fullfile(root, 'validation', 'paper'));
P = paper_params();
dd = fullfile(root, 'output', ip.Results.OutRoot, '_done');
od = fullfile(root, 'output', ip.Results.OutRoot, 'results');
if ~isfolder(od), mkdir(od); end

ids = {'VAL-sph-brown', 'VAL-cap-brown', 'VAL-cap-brown-sed', 'VAL-dtB-0.0500', 'VAL-dtB-0.0250', ...
       'VAL-dtB-0.0100', 'VAL-dtB-0.0050'};
kT = 1.380649e-23 * P.fluid.Temper;
a = P.body.sphere_radius;
rows = {};
for q = 1:numel(ids)
    files = dir(fullfile(dd, [ids{q} '__rep*.mat']));
    if isempty(files), continue; end
    n = numel(files);
    for i = 1:n
        S = load(fullfile(dd, files(i).name), 'M', 'trace', 'spec');
        if i == 1
            NT = numel(S.trace.t);
            dt = S.trace.t(2) - S.trace.t(1);
            X = zeros(3, NT, n);
            spec = S.spec;
            pred = [];
        end
        X(:, :, i) = S.trace.X_um;
        if S.M.rep == 1 && isfield(S.M, 'pred'), pred = S.M.pred; end
    end
    d = X(:, 2:end, :) - X(:, 1:end - 1, :);
    if ~spec.no_gravity
        d = d - mean(d, [2 3]);
    end
    s2 = squeeze(sum(d.^2, 1));                                % (NT - 1) x n  [um^2]
    D_run = mean(s2, 1)' / (6 * dt);                           % one estimate per run
    c1 = squeeze(sum(d(:, 1:end - 1, :) .* d(:, 2:end, :), 1));
    incr_corr = mean(c1(:)) / mean(s2(:));
    D_disc = pred.DT_iso_um2_s;
    if strcmp(spec.body, 'sphere')
        D_pred = kT / (6 * pi * P.fluid.mu * a) * 1e12;
        disc_T = D_disc / D_pred;
        disc_R = pred.D_perp_rad2_s / (kT / (8 * pi * P.fluid.mu * a^3));
    else
        D_pred = D_disc;
        disc_T = NaN;
        disc_R = NaN;
    end
    D = mean(D_run);
    se = std(D_run) / sqrt(n);
    rows{end + 1} = {ids{q}, n, dt, D, se, D_pred, D / D_pred, se / D_pred, incr_corr, disc_T, disc_R}; %#ok<AGROW>
    fprintf('  %-18s dt = %6.4f s | D_T(dt) / D_pred = %.4f +- %.4f | increment correlation %+.4f\n', ...
        ids{q}, dt, D / D_pred, se / D_pred, incr_corr);
end
T = cell2table(vertcat(rows{:}), 'VariableNames', {'id', 'n_repeats', 'dt_s', 'D_T_short_um2_s', ...
    'D_T_short_se', 'D_T_pred', 'D_T_short_ratio', 'D_T_short_ratio_se', 'increment_corr_lag1', ...
    'discrete_over_SE_T', 'discrete_over_SE_R'});
writetable(T, fullfile(od, 'brownian_short_lag.csv'));
end
