function [dB_theta, dB_phi] = frozen_load_arm_blocks(theta, phi, c_seg, m_axial, ell, n_seg, d1_node, d2_node, d3_node)
%FROZEN_LOAD_ARM_BLOCKS  Angle derivatives of a frozen centreline-load moment
%
%  Description:
%    Analytical upper-triangular blocks of d(-B*f)/d(theta, phi) at fixed
%    nodal directors.  The tangent depends on theta and phi only, so there
%    is no psi block.  Rows 1:3:end, 2:3:end and 3:3:end are the theta,
%    phi and psi residual components.  The caller still owns the clamped
%    or free-torsion boundary rows.
%
%  Syntax:
%    [dB_theta, dB_phi] = frozen_load_arm_blocks(theta, phi, c_seg, ...
%        m_axial, ell, n_seg, d1_node, d2_node, d3_node)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-18

arguments
    theta (:,1) double
    phi (:,1) double
    c_seg (:,3) double
    m_axial (:,1) double
    ell (1,1) double {mustBePositive}
    n_seg (1,1) double {mustBeInteger, mustBePositive}
    d1_node (:,3) double
    d2_node (:,3) double
    d3_node (:,3) double
end

cT = cos(theta);  sT = sin(theta);
cP = cos(phi);    sP = sin(phi);
dd3_dth = [cT .* cP,  cT .* sP, -sT];
dd3_dph = [-sT .* sP, sT .* cP,  zeros(n_seg, 1)];
twist_weight = (ell^2 / n_seg) * m_axial(:);
g_theta = cross(dd3_dth, c_seg, 2) + twist_weight .* dd3_dth;
g_phi   = cross(dd3_dph, c_seg, 2) + twist_weight .* dd3_dph;

upper = triu(true(n_seg, n_seg));
dB_theta = zeros(3 * n_seg, n_seg);
dB_phi = zeros(3 * n_seg, n_seg);

dB_theta(1:3:3*n_seg, :) = -(upper .* (d1_node * g_theta'));
dB_theta(2:3:3*n_seg, :) = -(upper .* (d2_node * g_theta'));
dB_theta(3:3:3*n_seg, :) = -(upper .* (d3_node * g_theta'));

dB_phi(1:3:3*n_seg, :) = -(upper .* (d1_node * g_phi'));
dB_phi(2:3:3*n_seg, :) = -(upper .* (d2_node * g_phi'));
dB_phi(3:3:3*n_seg, :) = -(upper .* (d3_node * g_phi'));
end
