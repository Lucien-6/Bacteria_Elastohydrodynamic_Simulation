function out = pba_linear_cov(lm, kT, dt_B_s, n_steps, scheme, start)
%PBA_LINEAR_COV  Exact covariance of the linear model under the discrete noise scheme
%
%  The thermal force is constant over each interval dt_B, with covariance
%  2 kT inv(mu) / dt_B on the thermal coordinates, exactly as the sampler
%  draws it.  Over one interval  s_{n+1} = Phi s_n + Gam w_n, hence
%
%      C_{n+1} = Phi C_n Phi' + Gam S Gam' ,   S = 2 kT inv(mu) / dt_B .
%
%  scheme: 'coupled' (body + pilus modes) or 'body' (body-only scheme).
%  start : 'rest' (s = 0) or 'stationary' (x stationary, xi = 0).
%
%  Output: .t_s, .var_a [n x (n_steps+1)], .C_body [6 x 6 x (n_steps+1)],
%          .var_a_stat [n x 1] stationary mode variances,
%          .E_stat total elastic energy (kT) in the stationary state,
%          .var_a_white [n x 1] stationary variances in the limit dt_B -> 0.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-11-11

if nargin < 5, scheme = 'coupled'; end
if nargin < 6, start = 'rest'; end
dt = dt_B_s / lm.T_0;
ns = size(lm.A, 1);
switch scheme
    case 'coupled'
        G = lm.G_coupled;            mu = lm.mu;
    case 'body'
        G = lm.G_body;               mu = lm.mu_body;
    otherwise
        error('unknown scheme %s', scheme);
end
nw = size(G, 2);
E  = expm([lm.A, G; zeros(nw, ns + nw)] * dt);
Phi = E(1:ns, 1:ns);
Gam = E(1:ns, ns+1:end);
S   = 2 * kT * inv(mu) / dt;                 %#ok<MINV>
Qd  = Gam * S * Gam';  Qd = 0.5 * (Qd + Qd');

ix = 7:ns;
% stationary covariance of x under the discrete scheme (xi does not feed back)
Cx = dlyap_fixed(Phi(ix, ix), Qd(ix, ix));
% white-noise limit
Qc = 2 * kT * (G * (mu \ G'));  Qc = 0.5 * (Qc + Qc');
Cw = sylvester(lm.A(ix, ix), lm.A(ix, ix)', -Qc(ix, ix));     % A C + C A' + Qc = 0

C = zeros(ns);
if strcmp(start, 'stationary')
    C(ix, ix) = Cx;
end
out.t_s    = (0:n_steps) * dt_B_s;
out.var_a  = zeros(lm.n, n_steps + 1);
out.C_body = zeros(6, 6, n_steps + 1);
for k = 0:n_steps
    if k > 0
        C = Phi * C * Phi' + Qd;  C = 0.5 * (C + C');
    end
    out.var_a(:, k + 1)   = diag(lm.F' * C(ix, ix) * lm.F);
    out.C_body(:, :, k + 1) = C(1:6, 1:6);
end
out.var_a_stat  = diag(lm.F' * Cx * lm.F);
out.var_a_white = diag(lm.F' * Cw * lm.F);
out.E_stat      = 0.5 * sum(lm.K .* diag(Cx)) / kT;
out.E_white     = 0.5 * sum(lm.K .* diag(Cw)) / kT;
end

function X = dlyap_fixed(Phi, Q)
%  Solve X = Phi X Phi' + Q without toolboxes (doubling algorithm).
X = Q;  P = Phi;
for it = 1:60
    Xn = X + P * X * P';
    P  = P * P;
    if norm(Xn - X, 'fro') <= 1e-14 * norm(Xn, 'fro'), X = Xn; break; end
    X = Xn;
end
X = 0.5 * (X + X');
end
