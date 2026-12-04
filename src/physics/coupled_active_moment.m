function M_active = coupled_active_moment(t, k, N_k, d1, d2, d3, d1N, d2N, d3N, am_cfg, root_coupling_k) %#ok<INUSD>  (retained for interface stability)
%COUPLED_ACTIVE_MOMENT  Per-pili time-varying active internal moments
%
%  Description:
%    Computes the integrated active internal moments for pilus k at
%    dimensionless time t.  The result contains one moment triplet per
%    segment and is expressed in the local nodal director basis
%    (d1N, d2N, d3N) at balance nodes i = 1,...,N_k, matching the
%    elastic-curvature layout in R_global.  The geometric tip node
%    i = N_k+1 supplies director data but has no separate output column.
%
%    The algorithm follows 3D-Flexible-Filaments/integrated_internal_moments.m:
%      1. Specify moment density as antiderivatives f(s) on s in [0,1].
%      2. Evaluate one integral on each segment j = 1,...,N_k:
%         f(s_{j+1}) - f(s_j).
%      3. Reverse cumulative sum to get the integral from node
%         s_i to the tip for i = 1,...,N_k.
%      4. Project those N_k values onto the local director basis at
%         nodes i = 1,...,N_k.
%
%    Supported modes:
%      'off'             - Zero active moments (default)
%      'traveling_wave'  - Sinusoidal traveling wave along the pilus
%      'custom'          - User-provided function handle
%
%  Syntax:
%    M_active = coupled_active_moment(t, k, N_k, d1, d2, d3, ...
%                                     d1N, d2N, d3N, am_cfg)
%    M_active = coupled_active_moment(t, k, N_k, d1, d2, d3, ...
%                                     d1N, d2N, d3N, am_cfg, root_coupling_k)
%
%  Inputs:
%    t      - Current dimensionless time
%    k      - Pilus index (for custom mode identification)
%    N_k    - Number of segments for this pilus
%    d1,d2,d3   - [N_k x 3] Segment directors (rot_k basis)
%    d1N,d2N,d3N - [(N_k+1) x 3] Nodal directors (rot_k basis)
%    am_cfg - Active moment configuration struct with fields:
%               .type  - 'off' | 'traveling_wave' | 'custom'
%             For 'traveling_wave':
%               .amplitude_dimless - Dimensionless amplitude (pre-converted)
%               .omega_dimless     - Dimensionless angular frequency
%               .wavenumber        - Spatial wavenumber (on s in [0,1])
%               .phase_rad         - Optional phase offset [rad] in cos(kw*s - w*t + phase_rad)
%                                    (default 0); shifts temporal phase of the wave
%               .d1_amp  - Weight for d1 (normal) bending component
%               .d2_amp  - Weight for d2 (binormal) bending component
%               .d3_amp  - Weight for d3 (tangent) torsional component
%                          Non-zero d3_amp drives twist rather than bending;
%                          typically zero for standard flagellar/pili beating.
%             For 'custom':
%               .fun - Function handle: fun(t, k, N_k, d1, d2, d3, d1N, d2N, d3N)
%    root_coupling_k - (Optional) 'clamped' (default) | 'free_torsion'
%                      Root boundary condition type for this pilus.
%
%  Outputs:
%    M_active - [3 x N_k] Integrated active moments, one column per
%               segment-associated balance node i = 1,...,N_k, in the
%               local nodal director basis.
%               Row 1: d1 component, Row 2: d2 component, Row 3: d3 component.
%               Column 1 (root node) is zeroed for both coupling modes: the
%               root internal moment is the body->rod torque (clamped
%               reaction or motor torque), not the integrated active moment.
%
%  References:
%    [1] Walker et al. (2020), Phys. Rev. Fluids 5, 123103.
%    [2] 3D-Flexible-Filaments/integrated_internal_moments.m
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-04-03
%  Updated: 2026-09-04 (v8.4.0: root column zeroed for both coupling modes;
%                       root_coupling_k retained for interface stability)

if strcmp(am_cfg.type, 'off')
    M_active = zeros(3, N_k);
    return
end

switch am_cfg.type
    case 'traveling_wave'
        A    = am_cfg.amplitude_dimless;
        w    = am_cfg.omega_dimless;
        kw   = am_cfg.wavenumber;
        a1   = am_cfg.d1_amp;
        a2   = am_cfg.d2_amp;
        a3   = am_cfg.d3_amp;
        if isfield(am_cfg, 'phase_rad') && ~isempty(am_cfg.phase_rad)
            phi_rad = am_cfg.phase_rad;
        else
            phi_rad = 0;
        end

        s = (0 : 1/N_k : 1)';

        % Antiderivatives of A * a_i * cos(kw*s - w*t + phi_rad):
        %   integral = (A * a_i / kw) * sin(kw*s - w*t + phi_rad)
        phase = @(s_val) kw * s_val - w * t + phi_rad;

        if abs(kw) > 1e-15
            inv_kw = 1.0 / kw;
            d1_anti = @(s_val) A * a1 * inv_kw * sin(phase(s_val));
            d2_anti = @(s_val) A * a2 * inv_kw * sin(phase(s_val));
            d3_anti = @(s_val) A * a3 * inv_kw * sin(phase(s_val));
        else
            d1_anti = @(s_val) A * a1 * s_val .* cos(phi_rad - w * t);
            d2_anti = @(s_val) A * a2 * s_val .* cos(phi_rad - w * t);
            d3_anti = @(s_val) A * a3 * s_val .* cos(phi_rad - w * t);
        end

        seg_d1 = d1_anti(s(2:end)) - d1_anti(s(1:end-1));
        seg_d2 = d2_anti(s(2:end)) - d2_anti(s(1:end-1));
        seg_d3 = d3_anti(s(2:end)) - d3_anti(s(1:end-1));

        seg_moments = seg_d1 .* d1 + seg_d2 .* d2 + seg_d3 .* d3;

        integrated_moments = cumsum(seg_moments, 1, 'reverse');

        M_active = [dot(d1N(1:end-1,:), integrated_moments, 2), ...
                    dot(d2N(1:end-1,:), integrated_moments, 2), ...
                    dot(d3N(1:end-1,:), integrated_moments, 2)]';

    case 'custom'
        M_active = am_cfg.fun(t, k, N_k, d1, d2, d3, d1N, d2N, d3N);

    otherwise
        error('coupled_active_moment:UnknownType', ...
            'Unknown active_moment type: ''%s'' for pili %d.', am_cfg.type, k);
end

%% Zero the root column (node 1) for both root-coupling modes (v8.4.0)
%  The integrated active moment int_{s_i}^{1} m ds is the INTERNAL moment
%  carried across the cross-section at node i.  At s = 0 the internal moment
%  equals the torque the body applies to the rod: for clamped roots this is
%  an unknown reaction (rows replaced by kinematic constraints); for
%  free_torsion the d3 component is the motor torque supplied in
%  ode_coupled_rhs (zero for a free bearing).  Internal moments cannot spin
%  the rod as a whole, so keeping M_active(3,1) (pre-8.4.0) let a purely
%  internal twist wave rotate a free-bearing filament -- unphysical.
M_active(:, 1) = 0;

end
