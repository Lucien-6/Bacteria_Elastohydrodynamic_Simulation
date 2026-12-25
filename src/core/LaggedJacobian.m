classdef LaggedJacobian < handle
%LAGGEDJACOBIAN  Lagged Jacobian for Brownian ode15s restarts
%
%  Description:
%    A Brownian run restarts ode15s at every dt_B node.  This handle class
%    keeps the last Jacobian and hands it back at the start of the following
%    segments.  Refreshes use fast_jac_fun when it is supplied
%    (ode_coupled_jacobian in the production runs) and fall back to a dense
%    finite-difference Jacobian only in the case below.
%
%  Mathematical status:
%    ode15s uses the Jacobian only inside the modified-Newton iteration
%    matrix W = I - gamma*h*J of the implicit BDF/NDF step.  A stale J slows
%    the Newton iteration (contraction factor rho(I - W_old^{-1} W_true));
%    it does not change the discrete equations that the iteration solves
%    nor the local error control.  The solution therefore differs from the
%    fresh-Jacobian solution only at the level of the Newton / integration
%    tolerance.
%
%  Refresh policy:
%    - first request of a segment       : cached J (if any, and not too old)
%    - later request at a new time      : fast_jac_fun, or finite differences
%                                         when no fast Jacobian is supplied
%    - second fresh request at the same : finite-difference Jacobian (the
%      time                           fast Jacobian at that state did not
%                                         converge)
%    - cache age >= max_age nodes       : fresh J (the cache is therefore
%                                         used for at most max_age - 1
%                                         following nodes)
%    - after invalidate()               : fresh J (an Euler-basis rotation
%                                         re-parameterises the pilus angles)
%    A segment that still errors, or stops before its target without an
%    event, is re-run by run_simulation with the default Jacobian.
%
%  Usage (see run_simulation.m):
%    jc = LaggedJacobian(50);
%    jc.beginSegment(@(t, z) rhs(t, z));
%    opts = odeset(opts, 'Jacobian', @(t, z) jc.evaluate(t, z));
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-10-09
%  Updated: 2026-12-18 — finite differences only on a second fresh request
%                        at the same time; ordinary refreshes stay on
%                        fast_jac_fun.

    properties
        max_age = 50;            % maximum age of the cache [Brownian nodes]
    end

    properties (SetAccess = private)
        cache            = [];   % cached Jacobian
        rhs_fun          = [];   % RHS handle used for finite differences
        fast_jac_fun     = [];   % optional fast analytical/frozen-hydro Jacobian handle
        calls_in_segment = 0;    % Jacobian requests in the current ode15s call
        age              = 0;    % Brownian nodes since the cache was computed
        n_fresh          = 0;    % fresh Jacobians computed
        n_lagged         = 0;    % requests answered from the cache
        n_on_demand      = 0;    % refreshes triggered by a second request
        n_age_refresh    = 0;    % refreshes triggered by cache age
        n_invalidated    = 0;    % explicit invalidations (basis rotation)
        n_fallback       = 0;    % segments re-run with the default Jacobian
        n_fd_rhs         = 0;    % RHS calls spent on finite differences
        n_fast_jac       = 0;    % fresh Jacobians computed via fast_jac_fun
        last_fast_t      = NaN;  % time of most recent fast_jac_fun evaluation
        same_t_fast_count = 0;   % fast evaluations at last_fast_t
    end

    methods
        function obj = LaggedJacobian(max_age, fast_jac_fun)
            if nargin >= 1 && ~isempty(max_age)
                if ~(isnumeric(max_age) && isscalar(max_age) && ...
                        isfinite(max_age) && max_age >= 1)
                    error('LaggedJacobian:InvalidMaxAge', ...
                        'max_age must be a finite scalar >= 1 (Brownian nodes).');
                end
                obj.max_age = double(max_age);
            end
            if nargin >= 2 && ~isempty(fast_jac_fun)
                obj.fast_jac_fun = fast_jac_fun;
            end
        end

        function beginSegment(obj, rhs_fun, fast_jac_fun)
        %BEGINSEGMENT  Call before each ode15s call.
            obj.rhs_fun = rhs_fun;
            if nargin >= 3
                obj.fast_jac_fun = fast_jac_fun;
            end
            obj.calls_in_segment = 0;
            obj.last_fast_t = NaN;
            obj.same_t_fast_count = 0;
        end

        function tick(obj)
        %TICK  Call once at the start of every new Brownian node.
            obj.age = obj.age + 1;
        end

        function invalidate(obj)
        %INVALIDATE  Drop the cache (e.g. after an Euler-basis rotation).
            if ~isempty(obj.cache)
                obj.n_invalidated = obj.n_invalidated + 1;
            end
            obj.cache = [];
            obj.last_fast_t = NaN;
            obj.same_t_fast_count = 0;
        end

        function noteFallback(obj)
        %NOTEFALLBACK  Record that a segment was re-run with default Jacobian.
            obj.n_fallback = obj.n_fallback + 1;
            obj.cache = [];
            obj.last_fast_t = NaN;
            obj.same_t_fast_count = 0;
        end

        function J = evaluate(obj, t, y)
        %EVALUATE  Jacobian callback for ode15s ('Jacobian' option).
            obj.calls_in_segment = obj.calls_in_segment + 1;
            stale_request = obj.calls_in_segment > 1;
            too_old       = obj.age >= obj.max_age;
            need_fresh = isempty(obj.cache) || stale_request || too_old ...
                || size(obj.cache, 2) ~= numel(y);
            if need_fresh
                if stale_request
                    obj.n_on_demand = obj.n_on_demand + 1;
                elseif too_old && ~isempty(obj.cache)
                    obj.n_age_refresh = obj.n_age_refresh + 1;
                end
                % Use fast_jac_fun for normal refreshes; only escalate to
                % exact finite differences if Newton requests a second fresh
                % Jacobian at the exact same time t (meaning fast_jac_fun at
                % t failed to converge).
                at_same_t = isfinite(obj.last_fast_t) && ...
                    abs(t - obj.last_fast_t) <= 1e-12 * max(1, abs(t));
                use_fast = ~isempty(obj.fast_jac_fun) && (~at_same_t || obj.same_t_fast_count < 1);
                if use_fast
                    Jn = obj.fast_jac_fun(t, y);
                    obj.n_fast_jac = obj.n_fast_jac + 1;
                    if at_same_t
                        obj.same_t_fast_count = obj.same_t_fast_count + 1;
                    else
                        obj.last_fast_t = t;
                        obj.same_t_fast_count = 1;
                    end
                else
                    f0 = obj.rhs_fun(t, y);
                    Jn = LaggedJacobian.fd_jacobian(obj.rhs_fun, t, y, f0);
                    obj.n_fd_rhs = obj.n_fd_rhs + 1 + numel(y);
                    obj.last_fast_t = NaN;
                    obj.same_t_fast_count = 0;
                end
                if ~all(isfinite(Jn(:)))
                    error('LaggedJacobian:NonFinite', ...
                        'Jacobian contains non-finite entries.');
                end
                obj.cache = Jn;
                obj.age = 0;
                obj.n_fresh = obj.n_fresh + 1;
            else
                obj.n_lagged = obj.n_lagged + 1;
            end
            J = obj.cache;
        end

        function s = stats(obj)
        %STATS  Counters as a plain struct (safe to save in results).
            s = struct('enabled', true, 'max_age', obj.max_age, ...
                'n_fresh', obj.n_fresh, 'n_lagged', obj.n_lagged, ...
                'n_on_demand', obj.n_on_demand, ...
                'n_age_refresh', obj.n_age_refresh, ...
                'n_invalidated', obj.n_invalidated, ...
                'n_fallback', obj.n_fallback, 'n_fd_rhs', obj.n_fd_rhs, ...
                'n_fast_jac', obj.n_fast_jac);
        end
    end

    methods (Static)
        function J = fd_jacobian(f, t, y, f0)
        %FD_JACOBIAN  Forward-difference Jacobian, step 1e-7*max(|y_j|,1).
            n = numel(y);
            J = zeros(numel(f0), n);
            for j = 1:n
                dy = 1e-7 * max(abs(y(j)), 1);
                yj = y;
                yj(j) = y(j) + dy;
                J(:, j) = (f(t, yj) - f0) / dy;
            end
        end
    end
end
