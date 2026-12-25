function info = cpc_lagged_jacobian_fallback()
%CPC_LAGGED_JACOBIAN_FALLBACK  Same-time finite-difference fallback of LaggedJacobian
%
%  Description:
%    The fast Jacobian is used for an ordinary refresh.  A second fresh
%    request at the same time is the finite-difference Jacobian; ode15s
%    asks for a new Jacobian at a new accepted time, so this branch is
%    exercised by calling evaluate twice at one time.  A later time returns
%    to the fast Jacobian.  A non-finite fast Jacobian raises
%    LaggedJacobian:NonFinite, which run_simulation catches before re-running
%    the segment with the default Jacobian.  A stiff scalar ODE with a zero
%    fast Jacobian must still reach the exact solution.
%
%  Syntax:
%    info = cpc_lagged_jacobian_fallback()
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-18

rhs = @(~, y) -y;
fast = @(~, y) zeros(numel(y), numel(y));
y0 = [1; -2; 0.5];

cache = LaggedJacobian(50);
cache.beginSegment(rhs, fast);
J_fast = cache.evaluate(0, y0);
fd_after_first = cache.stats().n_fd_rhs;
J_fd = cache.evaluate(0, y0);
fd_calls = cache.stats().n_fd_rhs;
J_later = cache.evaluate(0.2, y0);
fd_calls_later = cache.stats().n_fd_rhs;

bad = LaggedJacobian(50);
bad.beginSegment(rhs, @(~, y) NaN(numel(y)));
nonfinite_caught = false;
try
    bad.evaluate(0, y0);
catch ME
    nonfinite_caught = strcmp(ME.identifier, 'LaggedJacobian:NonFinite');
end

ode_cache = LaggedJacobian(50);
ode_rhs = @(~, y) -1e3 * y;
ode_cache.beginSegment(ode_rhs, @(~, y) 0);
opts = odeset('Jacobian', @(t, y) ode_cache.evaluate(t, y), ...
    'RelTol', 1e-6, 'AbsTol', 1e-8);
sol = ode15s(ode_rhs, [0, 1e-2], 1, opts);
ode_err = abs(sol.y(end) - exp(-10));

info = struct( ...
    'fd_rel', norm(J_fd - (-eye(3)), 'fro') / 3, ...
    'first_was_fast', norm(J_fast, 'fro') == 0 && fd_after_first == 0 && fd_calls == 4, ...
    'later_stays_fast', norm(J_later, 'fro') == 0 && fd_calls_later == fd_calls, ...
    'nonfinite_caught', nonfinite_caught, ...
    'ode_err', ode_err, ...
    'ode_fd_rhs', ode_cache.stats().n_fd_rhs);
end
