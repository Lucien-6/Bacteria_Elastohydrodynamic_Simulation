function m = paper_est_minutes(spec)
%PAPER_EST_MINUTES  Wall-clock estimate [min] of ONE job of a case (one worker)
%
%  Description:
%    Empirical cost model for planning.  It was fitted to
%      - the smoke run of the whole suite (T_obs <= 2 s, 16 concurrent workers), and
%      - production-length probes of representative jobs (14 concurrent workers),
%    on the i9-13900KF workstation (24 cores / 32 threads).  Timings are taken
%    with all workers busy, so they include memory-bandwidth contention and are
%    deliberately on the conservative side.  Treat the numbers as +-50 %.
%
%    Deterministic job (seconds):
%      t = 17 + 0.0125 * n_seg^2 * (N_body/300)^1.6,   then * f_T
%        n_seg = total number of filament segments,
%        f_T   = 1.0 (T_obs < 20 s), 1.2 (20..49 s), 1.6 (>= 50 s)
%    Brownian job (one repeat, seconds):
%      t = 30 + 1.4 * n_seg + (T_obs/dt_B) * (0.7 + 0.14 * n_seg) * (N_body/300)
%      (the 1.4 s per segment was added after the 0.3 s fluctuation-dissipation runs, VAL-ein-*,
%      where 120 segments took 300 s against 135 s predicted without it)
%    Cases with 'figures' add 1.5 min.  Cases loaded from JSON are timed
%    individually (motor-driven flagellum 28 min, active filament 6 min).
%
%  Syntax:
%    m = paper_est_minutes(spec)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-10-12

if ~isempty(spec.json)
    if contains(spec.json, 'motor'), m = 28; else, m = 6; end
    return
end

n_seg = 0;
for q = 1:numel(spec.pili)
    n_seg = n_seg + ceil(spec.pili(q).length_um * spec.seg_per_um);
end
fN = spec.N_body / 300;

if spec.brown
    nodes = spec.T_obs / spec.dt_B;
    t = 30 + 1.4 * n_seg + nodes * (0.7 + 0.14 * n_seg) * fN;   % 1.4 s/seg: set-up and M_eff probe (matters for short runs)
else
    if spec.T_obs >= 50, fT = 1.6; elseif spec.T_obs >= 20, fT = 1.2; else, fT = 1.0; end
    t = (17 + 0.0125 * n_seg^2 * fN^1.6) * fT;
    if n_seg == 0, t = t * max(1, fN^1.1); end      % body-only runs grow ~linearly with N_body
end
if spec.figures, t = t + 90; end
m = t / 60;
end
