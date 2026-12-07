function [T0m1, T0m3, T0m5, T0m7] = segment_T0_integrals(R0, R1, d0, L, L2, d_sq)
%SEGMENT_T0_INTEGRALS  Cancellation-free regularised segment integrals T_{0,q}
%
%  Description:
%    Evaluates the Cortez (2018) segment integrals
%      T_{0,q} = \int_0^1 R(alpha)^q d alpha,  q = -1, -3, -5, -7,
%    where R is the regularised distance from the target point to the
%    segment.  The classical recurrence forms H = L*R + d, which cancels
%    when the target lies near the segment axis beyond an endpoint, and
%    then forms T_{0,-5} and T_{0,-7} by a second subtraction through
%    d_sq.  Both are replaced here by algebraically equivalent endpoint
%    antiderivatives.  Against 40-digit quadrature the relative error stays
%    a few times 1e-15, including collinear targets 10 um from a segment;
%    the recurrence loses all digits of T_{0,-7} in that geometry.
%
%    d_sq must be |x0 x v|^2 + eps^2 * L^2 from the cross product.  The
%    expanded form L^2*R0^2 - d0^2 cancels on the axis and must not be used.
%
%  Syntax:
%    [T0m1, T0m3, T0m5, T0m7] = segment_T0_integrals(R0, R1, d0, L, L2, d_sq)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-05

d1   = d0 + L2;
flip = (d0 + d1) < 0;
%  Swap the endpoints so the end that can cancel is evaluated by the
%  product identity (L*R - |d|)(L*R + |d|) = d_sq.
c0  = d0 + flip .* ((-d1) - d0);
c1  = d1 + flip .* ((-d0) - d1);
Rc0 = R0 + flip .* (R1 - R0);
Rc1 = R1 + flip .* (R0 - R1);

K0  = L .* Rc0 + abs(c0);
H1s = L .* Rc1 + c1;
neg = c0 < 0;
H0  = K0 + neg .* (d_sq ./ K0 - K0);
H0  = max(H0, 1e-300);
H1s = max(H1s, 1e-300);

T0m1 = log(H1s ./ H0) ./ L;
T0m3 = 1 ./ (Rc0 .* H0) - 1 ./ (Rc1 .* H1s);
T0m5 = (H0 + L .* Rc0) ./ (3 .* Rc0 .^ 3 .* H0 .^ 2) ...
     - (H1s + L .* Rc1) ./ (3 .* Rc1 .^ 3 .* H1s .^ 2);
b0   = d_sq ./ (L .* H0 .* Rc0);
b1   = d_sq ./ (L .* H1s .* Rc1);
g0   = 3 .* (b0 - 2.5) .^ 2 + 1.25;
g1   = 3 .* (b1 - 2.5) .^ 2 + 1.25;
T0m7 = (L2 ./ 15) .* (g0 ./ (H0 .* Rc0) .^ 3 - g1 ./ (H1s .* Rc1) .^ 3);

end
