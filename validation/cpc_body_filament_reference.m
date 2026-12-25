function summary = cpc_body_filament_reference(varargin)
%CPC_BODY_FILAMENT_REFERENCE  Sphere plus filament against published Stokes references
%
%  Higdon (1979) J. Fluid Mech. 94, 331-351, and the boundary-element
%  recomputation of Das & Lauga (arXiv:1806.09694, Fig. 5): a sphere of
%  radius a with a tapered helix, pitch angle 45 deg (alpha*k = 1),
%  filament radius rho/a = 0.02, taper k_E = k.  The published curves are
%  figures, not a table.  The executable reference on the same centreline
%  is Lighthill resistive-force theory plus the Stokes drag and torque of
%  the sphere, without head-tail images.  Higdon reports that those
%  Lighthill coefficients miss his slender-body swimming speed by about
%  10 to 20 percent for L/a < 15.  The project column is RSM on the sphere
%  plus RSS on the filament, with eps_line = sqrt(2)*rho.
%
%  de Mestre & Katz (1974) J. Fluid Mech. 64, 817-826: a sphere towed with
%  a coaxial slender tail.  They find the combined drag about 10 percent
%  below the sum of the isolated drags for a sperm-shaped body.  The same
%  ratio is computed here for L/a = 10 and rho/a = 0.02.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-18

ip = inputParser;
addParameter(ip, 'OutDir', '');
parse(ip, varargin{:});
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'validation', 'reference'));
if isempty(ip.Results.OutDir)
    outdir = fullfile(root, 'output', 'cpc_checks');
else
    outdir = ip.Results.OutDir;
end
if ~isfolder(outdir), mkdir(outdir); end

a = 1;
rho = 0.02 * a;
beta = sqrt(2);
n_body = 300;
X_body = fibonacci_sphere(n_body, a);
eps_body = mean_nearest(X_body) / 2.6667;
eps_line = beta * rho;
[F_stokes, ~] = deal(6 * pi * a, 0);
fprintf('[BODY] eps_body/a = %.4f  (h_mean/2.6667)  Stokes drag/muU = %.4f\n', ...
    eps_body, F_stokes);

ref = struct();
ref.L5 = [ ...
    1.0, 0.04567584298837288; ...
    1.5, 0.04818727793898034; ...
    2.0, 0.046740268923046224; ...
    2.5, 0.04502069880090716; ...
    3.0, 0.044117638429649];
ref.L10 = [ ...
    1.0, 0.0536; ...
    1.5, 0.07083332110866944; ...
    2.0, 0.07920936741765221; ...
    2.5, 0.0830836078992844; ...
    3.0, 0.08436455708086761];
cases = [repmat(5, size(ref.L5, 1), 1), ref.L5(:, 1); ...
         repmat(10, size(ref.L10, 1), 1), ref.L10(:, 1)];
refs = [ref.L5(:, 2); ref.L10(:, 2)];
rows = cell(size(cases, 1), 1);
fprintf('--- Higdon geometry vs Phan-Thien et al. (1987) Fig. 2(a) ---\n');
for i = 1:size(cases, 1)
    L = cases(i, 1);
    Nlam = cases(i, 2);
    Uref = refs(i);
    [X, lam, alpha] = tapered_helix(L, Nlam, 24);
    swim = free_swim(X_body, X, eps_body, eps_line);
    U_over_V = swim.U(3) / alpha;
    rel = U_over_V / Uref - 1;
    fprintf('  L/a=%4.1f  Nlam=%5.3f  U/V rss=%.4f  ref=%.4f  rel=%+.2f%%\n', ...
        L, Nlam, U_over_V, Uref, 100 * rel);
    rows{i} = table(L, Nlam, lam, alpha, U_over_V, Uref, rel, swim.U(3), swim.Om(3), ...
        'VariableNames', {'L_over_a', 'N_lambda', 'lambda_over_a', 'alpha_over_a', ...
        'U_over_V_rss', 'U_over_V_ref', 'rel_to_ref', 'U_z', 'Omega_z_rss'});
end
T_swim = vertcat(rows{:});

L_tail = 10;
n_rod = 80;
z_rod = linspace(a, a + L_tail, n_rod).';
X_rod = [zeros(n_rod, 2), z_rod];
U_rod = repmat([0 0 1], n_rod, 1);
U_body = repmat([0 0 1], n_body, 1);
F_comb = rss_body_line_load(X_body, X_rod, U_body, U_rod, eps_body, eps_line);
F_rod = rss_line_load(X_rod, U_rod, eps_line);
F_sum = F_stokes + F_rod(3);
reduction = 1 - F_comb(3) / F_sum;
fprintf('--- de Mestre & Katz diagnostic, L/a = %.0f, rho/a = %.3f ---\n', L_tail, rho);
fprintf('  F_sphere/muU = %.4f (Stokes)  F_rod/muU = %.4f  F_combined/muU = %.4f\n', ...
    F_stokes, F_rod(3), F_comb(3));
fprintf('  combined / (sphere+rod) = %.4f, reduction = %.2f%%\n', ...
    F_comb(3) / F_sum, 100 * reduction);
fprintf('  de Mestre & Katz: about 10%% below the isolated sum for a sperm-shaped body\n');

writetable(T_swim, fullfile(outdir, 'higdon_helix_body.csv'));
fid = fopen(fullfile(outdir, 'demestre_sphere_rod.txt'), 'w');
fprintf(fid, 'F_stokes %.8g\nF_rod %.8g\nF_combined %.8g\nreduction %.8g\n', ...
    F_stokes, F_rod(3), F_comb(3), reduction);
fclose(fid);
summary = struct('swim', T_swim, 'demestre_reduction', reduction, ...
    'F_stokes', F_stokes, 'F_rod', F_rod(3), 'F_combined', F_comb(3));
end


function swim = free_swim(X_body, X_line, eps_body, eps_line)
nB = size(X_body, 1);
nL = size(X_line, 1);
R = zeros(6, 6);
for i = 1:3
    Ub = zeros(nB, 3); Ub(:, i) = 1;
    Ul = zeros(nL, 3); Ul(:, i) = 1;
    [F, Tq] = rss_body_line_load(X_body, X_line, Ub, Ul, eps_body, eps_line);
    R(:, i) = [F(:); Tq(:)];
    e = zeros(1, 3); e(i) = 1;
    Ub = cross(repmat(e, nB, 1), X_body, 2);
    Ul = cross(repmat(e, nL, 1), X_line, 2);
    [F, Tq] = rss_body_line_load(X_body, X_line, Ub, Ul, eps_body, eps_line);
    R(:, 3 + i) = [F(:); Tq(:)];
end
Ub = zeros(nB, 3);
e = [0 0 1];
Ul = cross(repmat(e, nL, 1), X_line, 2);
[F, Tq] = rss_body_line_load(X_body, X_line, Ub, Ul, eps_body, eps_line);
load_spin = [F(:); Tq(:)];
xi = -R \ load_spin;
swim = struct('U', xi(1:3).', 'Om', xi(4:6).');
end


function swim = free_swim_rft(X, lambda, rho, a)
nL = size(X, 1);
R = zeros(6, 6);
F_sph = @(U) (-6 * pi * a) * U;
T_sph = @(Om) (-8 * pi * a^3) * Om;
for i = 1:3
    e = zeros(1, 3); e(i) = 1;
    Ul = repmat(e, nL, 1);
    [F, Tq] = lighthill_load(X, Ul, lambda, rho);
    R(:, i) = [F(:) + F_sph(e).'; Tq(:) + T_sph(zeros(1, 3)).'];
    Ul = cross(repmat(e, nL, 1), X, 2);
    [F, Tq] = lighthill_load(X, Ul, lambda, rho);
    R(:, 3 + i) = [F(:) + F_sph(zeros(1, 3)).'; Tq(:) + T_sph(e).'];
end
Ul = cross(repmat([0 0 1], nL, 1), X, 2);
[F, Tq] = lighthill_load(X, Ul, lambda, rho);
xi = -R \ [F(:); Tq(:)];
swim = struct('U', xi(1:3).', 'Om', xi(4:6).');
end


function [F, Tq] = lighthill_load(X, U, lambda, rho)
dX = diff(X, 1, 1);
ds = sqrt(sum(dX.^2, 2));
t = dX ./ ds;
mid = 0.5 * (X(1:end-1, :) + X(2:end, :));
Um = 0.5 * (U(1:end-1, :) + U(2:end, :));
log_arg = log(0.18 * lambda / rho);
c_t = 2 * pi / log_arg;
c_n = 4 * pi / (log_arg + 0.5);
vt = sum(Um .* t, 2);
f = c_n * Um + (c_t - c_n) * (vt .* t);
F = (ds.' * f).';
moment = cross(mid, f, 2);
Tq = (ds.' * moment).';
end


function [X, lambda, alpha] = tapered_helix(L_contour, N_lambda, n_per_turn)
lam_lo = 0.15;
lam_hi = max(L_contour, 1);
for iter = 1:50
    lambda = 0.5 * (lam_lo + lam_hi);
    [~, s_end] = helix_until(lambda, L_contour);
    if s_end / lambda > N_lambda
        lam_lo = lambda;
    else
        lam_hi = lambda;
    end
end
lambda = 0.5 * (lam_lo + lam_hi);
alpha = lambda / (2 * pi);
[X, ~] = helix_until(lambda, L_contour);
n_turn = s_end_of(X, lambda);
n_node = max(16, round(n_per_turn * max(n_turn, 0.5))) + 1;
X = resample_arclength(X, n_node);
end


function n_turn = s_end_of(X, lambda)
n_turn = (X(end, 3) - X(1, 3)) / lambda;
end


function [X, s_end] = helix_until(lambda, L_contour)
alpha = lambda / (2 * pi);
k = 2 * pi / lambda;
s = linspace(0, L_contour, 8000).';
E = 1 - exp(-(k * s).^2);
Xfull = [alpha * E .* cos(k * s), alpha * E .* sin(k * s), 1 + s];
arc = [0; cumsum(sqrt(sum(diff(Xfull, 1, 1).^2, 2)))];
L_cut = min(L_contour, arc(end));
s_q = interp1(arc, s, linspace(0, L_cut, 1500).', 'linear');
E = 1 - exp(-(k * s_q).^2);
X = [alpha * E .* cos(k * s_q), alpha * E .* sin(k * s_q), 1 + s_q];
s_end = s_q(end);
end


function X = resample_arclength(X, n_node)
d = sqrt(sum(diff(X, 1, 1).^2, 2));
s = [0; cumsum(d)];
s_q = linspace(0, s(end), n_node).';
X = interp1(s, X, s_q, 'pchip');
end


function X = fibonacci_sphere(n_point, radius)
i = (0:n_point - 1).' + 0.5;
phi = acos(1 - 2 * i / n_point);
theta = pi * (1 + sqrt(5)) * i;
X = radius * [sin(phi) .* cos(theta), sin(phi) .* sin(theta), cos(phi)];
end


function h = mean_nearest(X)
n = size(X, 1);
nearest = inf(n, 1);
for i = 1:n
    d = sqrt(sum((X - X(i, :)).^2, 2));
    d(i) = inf;
    nearest(i) = min(d);
end
h = mean(nearest);
end
