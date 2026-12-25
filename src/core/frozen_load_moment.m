function [M_vec, c_seg] = frozen_load_moment(f_lab, m_axial, d3_seg, rot_root, ell, n_seg)
%FROZEN_LOAD_MOMENT  Integrated moment of a frozen centreline load
%
%  Description:
%    Builds the nodal moment vector used when a thermal force or a
%    background-flow traction is held fixed while the filament angles
%    change.  f_lab is the lab-frame force at the n_seg+1 nodes.  The
%    segment weights c_seg reproduce the discrete force balance, and
%    M_vec is the tip-to-root cumulative moment about the segment tangents.
%
%  Syntax:
%    [M_vec, c_seg] = frozen_load_moment(f_lab, m_axial, d3_seg, rot_root, ell, n_seg)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-18

arguments
    f_lab (:,3) double
    m_axial (:,1) double
    d3_seg (:,3) double
    rot_root (3,3) double
    ell (1,1) double {mustBePositive}
    n_seg (1,1) double {mustBeInteger, mustBePositive}
end

f_basis = (f_lab * rot_root') * (ell^3);
c_seg = zeros(n_seg, 3);
if n_seg >= 2
    tail_sum = zeros(n_seg - 1, 3);
    if n_seg >= 3
        tail_sum(1:n_seg-2, :) = cumsum(f_basis(3:n_seg, :), 1, 'reverse');
    end
    c_seg(1:n_seg-1, :) = (f_basis(1:n_seg-1, :) / 6 + (5/6) * f_basis(2:n_seg, :) ...
        + tail_sum + 0.5 * f_basis(n_seg+1, :)) / (n_seg^2);
end
c_seg(n_seg, :) = (f_basis(n_seg, :) / 6 + (1/3) * f_basis(n_seg+1, :)) / (n_seg^2);
segment_moment = cross(d3_seg, c_seg, 2) + ((ell^2 / n_seg) * m_axial(:)) .* d3_seg;
M_vec = cumsum(segment_moment, 1, 'reverse');
end
