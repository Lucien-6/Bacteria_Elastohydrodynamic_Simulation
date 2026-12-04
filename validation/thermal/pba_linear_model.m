function lm = pba_linear_model(params, Z0, n_orders)
%PBA_LINEAR_MODEL  Linearised elastohydrodynamics of the cell about its rest state
%
%  Acceptance tests of the pilus thermal-fluctuation scheme (v9.0.0).
%
%  State of the linear model:  s = [xi (6); x (nx)], xi the body displacement
%  (translation in L_0, rotation vector in rad) and x the curvature
%  coordinates of pili_bending_coords.  With K = diag(wK.*wE),
%
%      x_dot  = -Mx K x + Xb f_b + Mx F g
%      xi_dot = -Bx K x + Mb f_b + Bx F g
%
%  where every block is probed from the coupled operator of the code
%  (build_coupled_lin_sys) and F = M_meas holds the modal force patterns in
%  the space conjugate to x (a = F' x).  The model is independent of the
%  sampler and of the time integrator.
%
%  In the coupled scheme the thermal forces [f_b; g] act together with the
%  loads that hold the non-thermal modes (as the sampler applies them), so
%  s_dot = A s + G_coupled [f_b; g].
%
%  Output fields: A, G_body (body-only scheme, columns: body force),
%  G_coupled (coupled scheme, columns: body force and modal force), mu
%  (joint mobility as sampled: non-thermal modes held, symmetrised), mu_free
%  (thermal coordinates, all other modes force-free), mu_body (6x6,
%  body-only scheme), mu_rigid, F, K, rate [1/T_0], nx, n.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-11-11

if nargin < 3, n_orders = 2; end
bp = init_pili_brownian_modes(Z0, params, n_orders);
[Zr, pr] = adaptive_basis_check(Z0(:), params);
layout = bp.layout;
nx = layout.nx;  n = bp.n_modes;

lin_sys = build_coupled_lin_sys(Zr, pr);
n_state = size(lin_sys, 1);

Rx = zeros(n_state, nx);
Rx(sub2ind(size(Rx), layout.rows, 1:nx)) = -1 ./ layout.wE;
Rb = zeros(n_state, 6);  Rb(1:6, 1:6) = -eye(6);
zz = lin_sys \ [Rx, Rb];
zx = zz(:, 1:nx);  zb = zz(:, nx+1:end);

Mx = pili_bending_rates(Zr, pr, layout, zx);      % x rates  <- x forces
Bx = zx(1:6, :);                                  % body rates <- x forces
Xb = pili_bending_rates(Zr, pr, layout, zb);      % x rates  <- body forces
Mb = zb(1:6, :);                                  % body rates <- body forces

K = (layout.wK .* layout.wE)';
F = bp.M_meas;

lm = struct();
lm.A      = [zeros(6), -Bx .* K'; zeros(nx, 6), -Mx .* K'];
lm.G_body = [Mb; Xb];                     % body-only scheme: every pilus mode force-free
% coupled scheme: thermal forces are applied together with the loads that
% hold the non-thermal modes (H = A_hold in the space conjugate to x)
H   = bp.A_hold;
Gx  = [Xb, Mx * F];                       % x rates    <- [f_b; g], no hold
Gb  = [Mb, Bx * F];                       % body rates <- [f_b; g], no hold
Lam = -(H' * Mx * H) \ (H' * Gx);         % holding forces, H' * x_dot = 0
lm.G_coupled = [Gb + Bx * H * Lam; Gx + Mx * H * Lam];
mu        = [lm.G_coupled(1:6, :); F' * lm.G_coupled(7:end, :)];
lm.mu_asym = norm(mu - mu', 'fro') / norm(mu, 'fro');
lm.mu      = 0.5 * (mu + mu');
mu_free    = [Mb, Bx * F; F' * Xb, F' * Mx * F];
lm.mu_free = 0.5 * (mu_free + mu_free');  % thermal coordinates with all other modes force-free
lm.mu_body = 0.5 * (Mb + Mb');
lm.F = F;  lm.K = K;  lm.nx = nx;  lm.n = n;
lm.rate = bp.rate;  lm.tau_s = bp.tau_s;  lm.order = bp.order;
lm.bp = bp;
lm.T_0 = params.scales.T_0;  lm.L_0 = params.scales.L_0;
lm.FL  = params.scales.F_0 * params.scales.L_0;
% rigid-shape mobility of the body (pili frozen): Schur complement of the x block
lm.mu_rigid = Mb - Bx * (Mx \ Xb);
lm.mu_rigid = 0.5 * (lm.mu_rigid + lm.mu_rigid');
end
