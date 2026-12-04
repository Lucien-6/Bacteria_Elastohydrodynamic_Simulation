function paper_check_sphere_N(N)
%PAPER_CHECK_SPHERE_N  Refuse sphere point counts that break capsule_body_building
%
%  Description:
%    For major_axis == minor_axis (sphere) capsule_body_building snaps the cap
%    count to native mesh sizes.  Requested N within +-5 of a native size
%    (but not equal to it) leaves a remainder for a zero-length cylinder and
%    crashes; N equal to a native size duplicates the equator points of the two
%    caps and gives a singular mobility matrix.  The suite only uses counts
%    that avoid both windows; this guard makes that explicit.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-10-12
cache = capsule_sphere_mesh_cache();
native = unique([cache.Nico(:); cache.Nquad(:)])';
if any(abs(N - native) <= 5)
    error('paper_check_sphere_N:DegenerateSphereMesh', ...
        ['Sphere body with N_body = %d falls in a known degenerate-mesh window ', ...
         '(native sizes %s, +-5).  Choose another point count.'], N, mat2str(native));
end
end
