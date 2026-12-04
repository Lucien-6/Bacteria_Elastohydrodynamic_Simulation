function paper_prepare_geometry(specs)
%PAPER_PREPARE_GEOMETRY  Create every body point-set cache serially before the workers start
%
%  Description:
%    capsule_body_building caches its optimised spherical point sets on disk the
%    first time a point count is requested (slow, several minutes for large N).
%    If many workers request the same new count simultaneously they all pay
%    that cost.  This routine builds each distinct (body, N_body) once, up front.
%
%  Syntax:
%    paper_prepare_geometry(specs)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-10-12

P = paper_params();
keys = {};
for i = 1:numel(specs)
    s = specs(i);
    if ~isempty(s.json), continue; end
    if strcmp(s.body, 'sphere')
        mn = P.body.sphere_radius; mj = P.body.sphere_radius;
    else
        mn = P.body.minor_axis; mj = P.body.major_axis;
    end
    key = sprintf('%s-%d', s.body, s.N_body);
    if any(strcmp(keys, key)), continue; end
    keys{end+1} = key; %#ok<AGROW>
    if strcmp(s.body, 'sphere'), paper_check_sphere_N(s.N_body); end
    t0 = tic;
    capsule_body_building(s.N_body, mn, mj);
    fprintf('  geometry %-14s ready (%.1f s)\n', key, toc(t0));
end
end
