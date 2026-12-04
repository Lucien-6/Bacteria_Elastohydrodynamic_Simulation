function [Z_new, params_new, rotated_flags] = adaptive_basis_check(Z, params)
%ADAPTIVE_BASIS_CHECK  Move Euler singularities away from pili tangents
%
%  Description:
%    Checks each pilus independently and triggers a basis change when
%    min(theta) < params.delta or min(pi - theta) < params.delta.  Angles
%    are in radians.  The state layout is
%      Z = [x_body(3); q_body(4); theta_1; phi_1; psi_1; ...],
%    with N_segments(k) entries in each angle block for pilus k.
%
%    The replacement basis is chosen from a 100-by-100 (theta, phi)
%    spherical search.  The objective maximises the minimum squared
%    distance from every current tangent and its antipode.  The selected
%    direction is averaged with the basis z-axis, normalised, and used as
%    the axis of a proper pi rotation.  The resulting matrix
%      rot_local = 2*v_opt*v_opt' - I
%    preserves handedness; it is not a reflection.
%
%    params.rot{k} maps lab-frame vectors into pilus-k basis coordinates.
%    The basis update is rot_new = rot_local*rot_old.  Directors and Euler
%    angles are transformed consistently, and both the corresponding
%    theta/phi/psi blocks in Z_new and params_new.rot{k} are updated
%    together.  Callers must therefore capture and retain both Z_new and
%    params_new; using either output with its pre-update counterpart makes
%    the Euler angles and basis inconsistent.  An SVD polar projection
%    re-orthogonalises rot_new and is restricted to det +1, so the stored
%    basis stays right-handed with the pi rotation above.
%
%    Numerical safeguards use 1e-12 for a degenerate averaged rotation
%    axis and warn when the post-rotation angular margin is below
%    params.delta/2; the next event may then trigger another repair.
%
%  Syntax:
%    [Z_new, params_new, rotated_flags] = adaptive_basis_check(Z, params)
%
%  Inputs:
%    Z      - [n x 1] Current state vector in the layout above
%    params - Parameter structure containing delta, M_pili, N_segments,
%             rot, and kb0
%
%  Outputs:
%    Z_new         - [n x 1] State with repaired Euler-angle blocks
%    params_new    - Parameters synchronised with Z_new, including rot{k}
%    rotated_flags - [M_pili x 1] True where a basis repair was applied
%
%  Warnings:
%    Emits adaptive_basis_check:InsufficientRotation when a repaired pilus
%    remains within params.delta/2 of an Euler-angle singularity.
%
%  References:
%    [1] Walker et al. (2020), Phys. Rev. Fluids 5, 123103.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-02-06
%  Updated: 2026-07-12
%  Updated: 2026-11-18 — SVD cleanup keeps det(rot) = +1.

%% Initialise
delta  = params.delta;
M      = params.M_pili;
N_segs = params.N_segments;

Z_new         = Z;
params_new    = params;
rotated_flags = false(M, 1);

if M == 0
    return;
end

%% Pre-compute test points on unit sphere
phis_test   = linspace(0, 2*pi, 100);
thetas_test = linspace(0, pi,   100);
[thetas_grid, phis_grid] = meshgrid(thetas_test, phis_test);
thetas_flat = thetas_grid(:);
phis_flat   = phis_grid(:);
v1s = sin(thetas_flat) .* cos(phis_flat);
v2s = sin(thetas_flat) .* sin(phis_flat);
v3s = cos(thetas_flat);

%% Check each pilus
[~, ~, pili_angles] = unpack_state(Z, N_segs);
idx = 8;

for k = 1:M
    N_k     = N_segs(k);
    theta_k = pili_angles{k}.theta;

    % Check proximity to singularity
    if min(pi - theta_k) < delta || min(theta_k) < delta
        rotated_flags(k) = true;

        phi_k = pili_angles{k}.phi;
        psi_k = pili_angles{k}.psi;
        [d1_k, d2_k, d3_k] = pili_directors(theta_k, phi_k, psi_k);

        % Find optimal new z-axis direction
        x_test = [d3_k(:,1); -d3_k(:,1)];
        y_test = [d3_k(:,2); -d3_k(:,2)];
        z_test = [d3_k(:,3); -d3_k(:,3)];

        d_dist = (x_test - v1s').^2 + (y_test - v2s').^2 + (z_test - v3s').^2;
        [~, ind] = max(min(d_dist, [], 1));
        v_opt = [v1s(ind), v2s(ind), v3s(ind)];

        % Average with z-axis and normalise (Walker's smoothing)
        v_opt = mean([v_opt; 0, 0, 1]);
        v_opt_norm = norm(v_opt);
        if v_opt_norm < 1e-12
            % Degenerate case: v_opt was nearly anti-parallel to z-axis.
            % Fall back to x-axis as rotation axis (guaranteed safe since
            % the singularity axis is z).
            v_opt = [1, 0, 0];
        else
            v_opt = v_opt / v_opt_norm;
        end

        % Basis rotation by pi about the axis v_opt:
        %   K = skew(v_opt),  rot_local = I + 2*K^2 = 2*v_opt*v_opt' - I
        %   For a UNIT vector v_opt this is a PROPER rotation of angle pi
        %   about v_opt (eigenvalues {+1, -1, -1}, so det = +1) -- NOT a
        %   reflection.  It maps the basis z-axis (the Euler-angle
        %   singularity location) to its image mirrored across v_opt,
        %   relocating the singularity away from the current tangents while
        %   PRESERVING frame handedness (the right-handed triad d1 x d2 = d3
        %   is retained, so curvature/twist signs are unaffected).  Walker
        %   (2020) uses this form for its simplicity and numerical stability.
        K = [0, -v_opt(3), v_opt(2); ...
             v_opt(3), 0, -v_opt(1); ...
            -v_opt(2), v_opt(1), 0];
        rot_local = eye(3) + 2 * K^2;

        rot_k_old = params.rot{k};
        rot_k_new = rot_local * rot_k_old;

        % Transform directors to new basis
        d1_new = (rot_local * d1_k')';
        d2_new = (rot_local * d2_k')';
        d3_new = (rot_local * d3_k')';

        [theta_new, phi_new, psi_new] = pili_euler_angles(d1_new, d2_new, d3_new);

        % Post-rotation safety check: verify new thetas are away from
        % singularity.  If not, issue a warning (the next ODE segment
        % will re-trigger the event and retry).
        new_margin = min([theta_new; pi - theta_new]);
        if new_margin < delta / 2
            logf_h = get_basis_logf(params);
            logf_h(['[ODE] WARNING: Pili %d basis rotation insufficient. ' ...
                'Post-rotation min(theta, pi-theta) = %.4f < delta/2 = %.4f. ' ...
                'ODE event will re-trigger.\n'], k, new_margin, delta/2);
            warning('adaptive_basis_check:InsufficientRotation', ...
                ['Pili %d: basis rotation was insufficient. ', ...
                 'Post-rotation min(theta, pi-theta) = %.4f < delta/2 = %.4f. ', ...
                 'ODE event will re-trigger.'], ...
                k, new_margin, delta/2);
        end

        % Update state vector
        Z_new(idx        : idx+N_k-1)   = theta_new;
        Z_new(idx+N_k    : idx+2*N_k-1) = phi_new;
        Z_new(idx+2*N_k  : idx+3*N_k-1) = psi_new;

        % Re-orthogonalise against drift from repeated multiplications.
        % Singular values are descending, so a negative determinant is
        % corrected on the smallest mode and the result stays a rotation.
        [U_rot, ~, V_rot] = svd(rot_k_new);
        if det(U_rot * V_rot') < 0
            U_rot(:, 3) = -U_rot(:, 3);
        end
        rot_k_new = U_rot * V_rot';
        params_new.rot{k} = rot_k_new;

        % Intrinsic curvature is basis-invariant (dot products preserved)
        params_new.kb0{k} = params.kb0{k};
    end

    idx = idx + 3 * N_k;
end

end


%% ==================== Local Helper Function ====================

function logf_h = get_basis_logf(params)
%GET_BASIS_LOGF  Retrieve logf handle from params, or fallback to fprintf
    if isstruct(params) && isfield(params, 'logf') && ~isempty(params.logf)
        logf_h = params.logf;
    else
        logf_h = @(varargin) fprintf(varargin{:});
    end
end
