function [M, trace] = paper_metrics(res, params, spec)
%PAPER_METRICS  Compact per-run observables and time traces of one finished simulation
%
%  Syntax:
%    [M, trace] = paper_metrics(res, params, spec)
%
%  Inputs:
%    res    - results struct returned by run_simulation
%    params - params struct returned by run_simulation
%    spec   - case specification (only used for metadata)
%
%  Outputs:
%    M     - struct of scalar observables
%            V_sink_um_s    positive sinking speed, regression slope of Z over the last 25 % [um/s]
%            dZ_um, dX_um, dY_um   net displacement of the body centre [um]
%            tilt_end_rad   final angle of the body long axis (XZ plane, run_simulation definition)
%            axis_end       final unit vector of the body long axis (lab frame)
%            chord_end      per filament: end-to-end distance / contour length at the end
%            chord_min      per filament: smallest end-to-end / contour length over the run
%            completed, termination_reason, Eg, L0_m, T0_s
%    trace - time traces for post-processing: t [s], X_um [3 x NT], axis [3 x NT]
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-10-12

t = res.t(:)';
X = res.X_cm_um;
NT = numel(t);

nlast = max(3, round(0.25 * NT));
il = NT - nlast + 1 : NT;
pz = polyfit(t(il), X(3, il), 1);
M.V_sink_um_s = -pz(1);
M.dZ_um = X(3, end) - X(3, 1);
M.dX_um = X(1, end) - X(1, 1);
M.dY_um = X(2, end) - X(2, 1);
M.tilt_end_rad = res.tilt_angle(end);

axis_lab = zeros(3, NT);
for i = 1:NT
    Rb = quat_to_rotmat(res.q(:, i));
    axis_lab(:, i) = Rb(:, 1);
end
M.axis_end = axis_lab(:, end);

nP = numel(res.X_pili);
M.chord_end = zeros(1, nP);  M.chord_min = zeros(1, nP);
for k = 1:nP
    Xp = res.X_pili_um{k};                                  % (N+1) x 3 x NT
    chord = zeros(1, NT);
    for i = 1:NT
        P_i = Xp(:, :, i);
        contour = sum(sqrt(sum(diff(P_i, 1, 1).^2, 2)));
        chord(i) = norm(P_i(end, :) - P_i(1, :)) / contour;
    end
    M.chord_end(k) = chord(end);  M.chord_min(k) = min(chord);
end

M.completed = logical(res.completed);
M.termination_reason = char(res.termination_reason);
M.Eg = params.Eg;
M.L0_m = params.scales.L_0;
M.T0_s = params.scales.T_0;
M.id = spec.id;

trace.t = t;  trace.X_um = X;  trace.axis = axis_lab;  trace.q = res.q;

%% ---- motor-driven filaments: rotor speed relative to the cell body
%  chi(t) is the rotation angle about the root tangent d3 of the first filament frame (d1,d2,d3)
%  relative to the frame that a clamped root would have, D_body = R_body * D_local; positive chi
%  is right-handed about the outward root tangent (the motor sign convention).  Its slope is the
%  rotor speed relative to the body, omega_rel = dpsi_1 + cos(theta_1) dphi_1 - Omega_body . d3,
%  which is what the torque-speed law of the motor acts on.  Needs results.flow_state.
M.rotor = [];
is_motor = false(1, numel(spec.pili));
for q = 1:numel(spec.pili)
    is_motor(q) = isfield(spec.pili, 'root_coupling') && strcmp(spec.pili(q).root_coupling, 'free_torsion');
end
if any(is_motor)
    k = find(is_motor, 1);
    fs = res.flow_state;
    p = params;
    chi = zeros(1, NT);
    for i = 1:NT
        for kk = 1:nP, p.rot{kk} = fs.rot{kk}(:, :, i); end
        g = reconstruct_geometry(fs.Z(:, i), p);
        F = [g.d1{k}(1, :)', g.d2{k}(1, :)', g.d3{k}(1, :)'];
        Dref = quat_to_rotmat(res.q(:, i)) * params.D_local{k};
        Q = Dref' * F;
        chi(i) = atan2(Q(2, 1), Q(1, 1));
    end
    chi = unwrap(chi);
    w = t >= t(1) + 0.4 * (t(end) - t(1));                   % steady part of the run
    pf = polyfit(t(w), chi(w), 1);
    Xp0 = res.X_pili_um{k}(:, :, 1);
    M.rotor.k = k;
    M.rotor.omega_rel_rad_s = pf(1);
    M.rotor.fit_residual_rad = max(abs(chi(w) - polyval(pf, t(w))));
    M.rotor.chi_end_rad = chi(end);
    M.rotor.contour_um = sum(sqrt(sum(diff(Xp0, 1, 1).^2, 2)));
    trace.chi = chi;
end
end
