function summary = cpc_hu_chlamy(varargin)
%CPC_HU_CHLAMY  Free-swim speed against Hu et al., J. Fluid Mech. 1028, A16 (2026)
%
%  Sample cell (their Waveform1): flagellum length L, spheroid semi-axes
%  a = 3.89 um and b = 5.95 um, root on the surface at an anchored angle
%  0.05*pi from the major axis.  Both flagella use the measured centreline;
%  lengths in units of L and time in beat periods (28 frames spanning t/T
%  in [0, 1], dt = 1/27, non-periodic endpoints matching the published curve),
%  matching their Stokes scaling.  Evaluates both eps_line = r_flag (matching
%  the flagellum radius) and the BacEHD default eps_line = sqrt(2)*r_flag,
%  along with a matched-epsilon control (eps_body = eps_line = r_flag).
%  BacEHD integrates a linear force density along each segment; Hu et al.
%  use boundary elements.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-18
%  Updated: 2026-12-21 — non-periodic dt = 1/(n_frame-1) endpoints & beta=sqrt(2).

ip = inputParser;
addParameter(ip, 'OutDir', '');
parse(ip, varargin{:});

root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
addpath(genpath(fullfile(root, 'src')));
data_dir = fullfile(root, 'chlamydomonas', 'Refers', 'hu2026_jfm');
if isempty(ip.Results.OutDir)
    outdir = fullfile(root, 'output', 'cpc_checks');
else
    outdir = ip.Results.OutDir;
end
if ~isfolder(outdir), mkdir(outdir); end

S = load(fullfile(data_dir, 'Dataset__Waveform1.mat'));
xs = S.xs;
ys = S.ys;
L_um = S.L_flag;
a_um = S.a;
b_um = S.b;
fps = S.fps;
r_um = 0.125;
[n_node, n_frame] = size(xs);
a = a_um / L_um;
b = b_um / L_um;
eps = r_um / L_um;
phi = 0.45 * pi;
att = [a * cos(phi), b * sin(phi), 0];

X1 = zeros(n_node, 3, n_frame);
for k = 1:n_frame
    X1(:, :, k) = [xs(:, k), -ys(:, k), zeros(n_node, 1)] / L_um + att;
end
X2 = X1;
X2(:, 1, :) = -X1(:, 1, :);

% Dataset__Waveform1.mat holds 28 frames spanning t/T = 0..1 (27 intervals;
% wrapping frame 28 to frame 1 mixes a larger 1.22 um rms jump than adjacent
% steps ~0.71-0.89 um). Use non-periodic central differences with one-sided
% forward/backward differences at the cycle endpoints.
dt = 1 / (n_frame - 1);
U1 = zeros(n_node, 3, n_frame);
U2 = zeros(n_node, 3, n_frame);
U1(:, :, 1) = (X1(:, :, 2) - X1(:, :, 1)) / dt;
U2(:, :, 1) = (X2(:, :, 2) - X2(:, :, 1)) / dt;
for k = 2:n_frame - 1
    U1(:, :, k) = (X1(:, :, k + 1) - X1(:, :, k - 1)) / (2 * dt);
    U2(:, :, k) = (X2(:, :, k + 1) - X2(:, :, k - 1)) / (2 * dt);
end
U1(:, :, n_frame) = (X1(:, :, n_frame) - X1(:, :, n_frame - 1)) / dt;
U2(:, :, n_frame) = (X2(:, :, n_frame) - X2(:, :, n_frame - 1)) / dt;

n_body = 200;
X_body = fibonacci_spheroid(n_body, a, b);
ref = readtable(fullfile(data_dir, 'Fig3__Fig3a.csv'));
u_ref = ref{:, 2};
if numel(u_ref) ~= n_frame
    error('cpc_hu_chlamy:Frames', ...
        'Reference series has %d frames and the waveform has %d.', numel(u_ref), n_frame);
end

fprintf('[HU] L=%.3f um  a=%.3f  b=%.3f  eps/L=%.5f  N_flag=%d  N_body=%d\n', ...
    L_um, a, b, eps, n_node - 1, n_body);
fprintf('[HU] root speed max = %.3e lengths/period\n', ...
    max(sqrt(sum(U1(1, :, :).^2, 2)), [], 'all'));

h_body = mean_nearest(X_body);
eps_body = h_body / 2.6667;
fprintf('[HU] body h_mean/L=%.4f  eps_body/L=%.4f  eps_line/L=%.5f\n', ...
    h_body, eps_body, eps);
[u_same, res_same] = swim_series(X_body, X1, X2, U1, U2, eps, eps);
[u_bac, res_body] = swim_series(X_body, X1, X2, U1, U2, eps_body, eps);
[u_bac_s2, res_s2] = swim_series(X_body, X1, X2, U1, U2, eps_body, sqrt(2) * eps);
res_max = max([res_same, res_body, res_s2]);

f_Hz = fps / (n_frame - 1);
u0_um_s = L_um * f_Hz;
mean_ref = mean(u_ref);
mean_same = mean(u_same);
mean_bac = mean(u_bac);
mean_s2 = mean(u_bac_s2);
rel_same = mean_same / mean_ref - 1;
rel_mean = mean_bac / mean_ref - 1;
rel_s2 = mean_s2 / mean_ref - 1;
corr_same = corr(u_ref, u_same);
corr_u = corr(u_ref, u_bac);
corr_s2 = corr(u_ref, u_bac_s2);
fprintf('[HU] eps_body=eps_line=r  mean %.4f (%.2f um/s)  rel=%+.2f%%  corr %.4f\n', ...
    mean_same, mean_same * u0_um_s, 100 * rel_same, corr_same);
fprintf('[HU] eps_body=h/2.6667, eps_line=r        mean %.4f (%.2f um/s)  rel=%+.2f%%  corr %.4f\n', ...
    mean_bac, mean_bac * u0_um_s, 100 * rel_mean, corr_u);
fprintf('[HU] eps_body=h/2.6667, eps_line=sqrt(2)r mean %.4f (%.2f um/s)  rel=%+.2f%%  corr %.4f\n', ...
    mean_s2, mean_s2 * u0_um_s, 100 * rel_s2, corr_s2);
fprintf('[HU] Hu mean %.4f (%.2f um/s at dt=1/27); stated 70.4 um/s; max residual %.3e\n', ...
    mean_ref, mean_ref * u0_um_s, res_max);

t_over_T = ref{:, 1};
T = table(t_over_T, u_ref, u_same, u_bac, u_bac_s2, u_ref * u0_um_s, u_bac * u0_um_s, ...
    'VariableNames', {'t_over_T', 'U_hu', 'U_same_eps', 'U_bacehd', ...
    'U_bacehd_beta_sqrt2', 'U_hu_um_s', 'U_bacehd_um_s'});
writetable(T, fullfile(outdir, 'hu_chlamy.csv'));
summary = struct('mean_hu', mean_ref, 'mean_bacehd', mean_bac, ...
    'mean_bacehd_beta_sqrt2', mean_s2, 'rel_mean', rel_mean, ...
    'rel_s2', rel_s2, 'correlation', corr_u, 'U0_um_s', u0_um_s, ...
    'residual', res_max);
end


function [u_series, res_max] = swim_series(X_body, X1, X2, U1, U2, eps_body, eps_line)
n_frame = size(X1, 3);
u_series = zeros(n_frame, 1);
res_max = 0;
for k = 1:n_frame
    [U, ~, rel] = free_swim(X_body, X1(:, :, k), X2(:, :, k), ...
        U1(:, :, k), U2(:, :, k), eps_body, eps_line);
    u_series(k) = U(2);
    res_max = max(res_max, rel);
end
end


function [U, Om, rel] = free_swim(Xb, X1, X2, U1, U2, eps_body, eps_line)
nB = size(Xb, 1);
n1 = size(X1, 1);
n2 = size(X2, 1);
X = [Xb; X1; X2];
N = size(X, 1);
d3 = {segment_tangent(X1), segment_tangent(X2)};
params = struct('N_body', nB, 'M_pili', 2, 'N_segments', [n1 - 1, n2 - 1], ...
    'eps_body', eps_body, 'epsilon', eps_line);
geom = struct('d3', {d3});
M = build_global_resistance(X, params, geom);
u_pres = zeros(N, 3);
u_pres(nB + (1:n1), :) = U1;
u_pres(nB + n1 + (1:n2), :) = U2;
Q = rigid_modes(X);
% Node-interleaved (x,y,z).  u_pres(:) is column-major and would assign
% every x-component to the wrong node and direction.
Fcols = M \ [reshape(u_pres.', [], 1), Q];
w1 = trap_weights(X1);
w2 = trap_weights(X2);
K = zeros(6, 7);
for j = 1:7
    fj = reshape(Fcols(:, j), 3, []).';
    K(:, j) = wrench(fj, X, nB, w1, w2);
end
xi = K(:, 2:7) \ (-K(:, 1));
rel = norm(K(:, 2:7) * xi + K(:, 1)) / max(norm(K(:, 1)), 1);
U = xi(1:3);
Om = xi(4:6);
end


function Q = rigid_modes(X)
N = size(X, 1);
Q = zeros(3 * N, 6);
for i = 1:N
    Q(3 * i - 2, 1) = 1;
    Q(3 * i - 1, 2) = 1;
    Q(3 * i, 3) = 1;
    Q(3 * i - 2:3 * i, 4) = [0; -X(i, 3); X(i, 2)];
    Q(3 * i - 2:3 * i, 5) = [X(i, 3); 0; -X(i, 1)];
    Q(3 * i - 2:3 * i, 6) = [-X(i, 2); X(i, 1); 0];
end
end


function g = wrench(f, X, nB, w1, w2)
n1 = numel(w1);
fB = f(1:nB, :);
f1 = f(nB + (1:n1), :);
f2 = f(nB + n1 + (1:numel(w2)), :);
F = sum(fB, 1) + w1.' * f1 + w2.' * f2;
Tq = sum(cross(X(1:nB, :), fB, 2), 1) ...
    + w1.' * cross(X(nB + (1:n1), :), f1, 2) ...
    + w2.' * cross(X(nB + n1 + (1:numel(w2)), :), f2, 2);
g = [F(:); Tq(:)];
end


function w = trap_weights(X)
seg = sqrt(sum(diff(X, 1, 1).^2, 2));
n = size(X, 1);
w = zeros(n, 1);
w(1) = seg(1) / 2;
w(n) = seg(end) / 2;
if n > 2
    w(2:n - 1) = (seg(1:end - 1) + seg(2:end)) / 2;
end
end


function d3 = segment_tangent(X)
dX = diff(X, 1, 1);
d3 = dX ./ sqrt(sum(dX.^2, 2));
end


function h = mean_nearest(X)
n = size(X, 1);
nearest = inf(n, 1);
for i = 1:n
    d2 = sum((X - X(i, :)).^2, 2);
    d2(i) = inf;
    nearest(i) = min(d2);
end
h = mean(sqrt(nearest));
end


function X = fibonacci_spheroid(n_point, a, b)
i = (0:n_point - 1).' + 0.5;
theta = acos(1 - 2 * i / n_point);
phi = pi * (1 + sqrt(5)) * i;
X = [a * sin(theta) .* cos(phi), b * cos(theta), a * sin(theta) .* sin(phi)];
end
