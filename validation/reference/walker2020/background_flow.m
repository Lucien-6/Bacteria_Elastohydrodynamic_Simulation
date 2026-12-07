function ub = background_flow(x,~,~,d3,~,row_order,rot)
%BACKGROUND_FLOW  Uniform stream for the code of Walker et al. (2020), used by cpc_walker_comparison
%
%  Description:
%    Replaces background_flow.m of https://gitlab.com/bjwalker/3d-filaments
%    (MIT License, B. J. Walker) while cpc_walker_comparison runs: a uniform
%    stream of speed WALKER_UNIFORM_U along the laboratory x axis, without
%    vorticity, in the dimensionless units of that code.  The signature and the
%    ordering of the output follow the original function.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04

global WALKER_UNIFORM_U %#ok<GVMIS> the original signature has no flow argument
u = WALKER_UNIFORM_U * ones(length(x), 1);
v = zeros(length(x), 1);
w = zeros(length(x), 1);
Omega = zeros(length(d3), 3);
ub = (rot * [u, v, w]')';
ub = ub(row_order);
ub = [ub; dot(d3, Omega, 2)];
end
