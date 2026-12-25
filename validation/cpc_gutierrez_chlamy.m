function summary = cpc_gutierrez_chlamy(varargin)
%CPC_GUTIERREZ_CHLAMY  Prescribed-gait free swim vs Gutierrez et al. (2025)
%
%  Description:
%    Compares BacEHD's coupled RSM (body) + RSS (flagella) free-swimming
%    solve against the published 3-D regularised-Stokeslet solver of
%    Gutierrez et al., Philos. Trans. R. Soc. A 383 (2025) 20240505 (Dryad
%    doi:10.5061/dryad.sbcc2frj6) on two tracked Chlamydomonas gaits:
%      - 1p00A (water,  1.00 cP)
%      - 2p6B  (Ficoll, 2.61 cP)
%
%    To isolate the discretisation difference (linear RSS segments vs
%    Gutierrez's point regularised Stokeslets with spherical-harmonic
%    restriction/interpolation) from regularisation length choice, both
%    solvers are evaluated at the matched value eps_body = eps_line = 0.06
%    (saving output/cpc_checks/gutierrez_eps06.csv).  For provenance, the
%    script also records Gutierrez's original saved Dryad series (epsilon =
%    0.05) and a mixed run with eps_body = 0.05, eps_line = 0.06.
%
%  Syntax:
%    summary = cpc_gutierrez_chlamy()
%    summary = cpc_gutierrez_chlamy('EpsMatch', 0.06, 'OutDir', '...')
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-21

ip = inputParser;
addParameter(ip, 'EpsMatch', 0.06, @(x) isnumeric(x) && isscalar(x) && x > 0);
addParameter(ip, 'OutDir', '');
parse(ip, varargin{:});

eps_match = ip.Results.EpsMatch;
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
addpath(genpath(fullfile(root, 'src')));

g_root = fullfile(root, 'chlamydomonas', 'Refers', ...
    'doi_10_5061_dryad_sbcc2frj6__v20250313', ...
    'Quantification_of_Flagellar_Gait_Changes_Gutierrez_Code');
g_src = fullfile(g_root, 'Simulation_Source');
g_dat = fullfile(g_root, 'Simulation_Data');
addpath(g_src);

outdir = ip.Results.OutDir;
if isempty(outdir)
    outdir = fullfile(root, 'output', 'cpc_checks');
end
if ~isfolder(outdir), mkdir(outdir); end

% Spheroidal body point sets and spherical-harmonic operators (simulation.m)
s_small = readmatrix(fullfile(g_src, 'md19.0400.csv'));
s_big   = readmatrix(fullfile(g_src, 'md29.0900.csv'));
v = 19;
dAsmall = s_small(:, 4);
dAbig   = s_big(:, 4);
radius  = 0.4873;
radius2 = 0.8 * radius;
atch    = 0.2147;

body_s = [radius2 * s_small(:, 1), radius * s_small(:, 2), radius2 * s_small(:, 3)];
body_b = [radius2 * s_big(:, 1),   radius * s_big(:, 2),   radius2 * s_big(:, 3)];

[P, R] = restriction_operator_sphm(body_s, body_b, v, radius2, radius, radius2);
P = diag(dAbig) * P * diag(1 ./ dAsmall);
Zp = zeros(size(P));
Zr = zeros(size(R));
PP = [P Zp Zp; Zp P Zp; Zp Zp P];
RR = [R Zr Zr; Zr R Zr; Zr Zr R];

M_big_match = form_reg_stokes_matrix_3D_XX(body_b, body_b, eps_match, 1);
M_small_match = RR * M_big_match * PP;

M_big_05 = form_reg_stokes_matrix_3D_XX(body_b, body_b, 0.05, 1);
M_small_05 = RR * M_big_05 * PP;

theta = [pi/2 - atch; pi/2 + atch];
X0_f1 = [radius * cos(theta(1)), radius * sin(theta(1)), 0];
X0_f2 = [radius * cos(theta(2)), radius * sin(theta(2)), 0];

cases = { ...
    '1p00A', 'Newtonian 1p00 A_shapemodel_Ns13_Nt100_Nper1_Ncoeff2_Nmode4.mat'; ...
    '2p6B',  'Newtonian 2p6 B_shapemodel_Ns13_Nt100_Nper1_Ncoeff2_Nmode4.mat'};

rows = cell(numel(cases) / 2, 1);
for ic = 1:size(cases, 1)
    tag = cases{ic, 1};
    G = load(fullfile(g_dat, cases{ic, 2}));
    sm = space_res_phimodel(G.shapemodel, G.Ns);
    Nt = G.Nt;
    t_over_T = ((0:Nt) / Nt).';
    u_saved_05 = G.UT(2, :).';

    u_g_match = zeros(Nt + 1, 1);
    u_g_b05   = zeros(Nt + 1, 1);
    u_bac     = zeros(Nt + 1, 1);
    R_eye = eye(3);
    X0 = [0, 0, 0];
    nB = size(body_s, 1);
    nBb = size(body_b, 1);

    for k = 1:Nt + 1
        t_dim = t_over_T(k) * abs(sm.per);
        [Xp, Up, ~] = XU_from_shapemodel(t_dim, sm);
        Xp = Xp / sm.len;
        Up = Up / sm.len * abs(sm.per);
        if sm.side == -1
            X1 = Xp - Xp(1, :) + X0_f1;
            X2 = [-Xp(:, 1), Xp(:, 2), Xp(:, 3)];
            X2 = X2 - X2(1, :) + X0_f2;
            U1 = Up;
            U2 = [-Up(:, 1), Up(:, 2), Up(:, 3)];
        else
            X2 = Xp - Xp(1, :) + X0_f1;
            X1 = [-Xp(:, 1), Xp(:, 2), Xp(:, 3)];
            X1 = X1 - X1(1, :) + X0_f2;
            U2 = Up;
            U1 = [-Up(:, 1), Up(:, 2), Up(:, 3)];
        end

        Xp_all = [X1; X2; body_s];
        Up_all = [U1; U2; zeros(nB, 3)];
        [~, U0_m, ~, ~] = cons_solve(Xp_all, Up_all, X0, R_eye, eps_match, 1, nB, M_small_match, PP, RR, body_b);
        [~, U0_b, ~, ~] = cons_solve(Xp_all, Up_all, X0, R_eye, eps_match, 1, nB, M_small_05, PP, RR, body_b);
        u_g_match(k) = U0_m(2);
        u_g_b05(k)   = U0_b(2);

        U_bac = free_swim_bacehd(body_s, X1, X2, U1, U2, eps_match, eps_match);
        u_bac(k) = U_bac(2);
    end

    rel = 100 * (mean(u_bac) / mean(u_g_match) - 1);
    rms = sqrt(mean((u_bac - u_g_match).^2));
    cval = corr(u_bac, u_g_match);
    fprintf('[GUTIERREZ] %-5s eps=%.2f: mean G=%.4f, BacEHD=%.4f (%+.2f%%), rms=%.4f, r=%.5f\n', ...
        tag, eps_match, mean(u_g_match), mean(u_bac), rel, rms, cval);

    rows{ic} = table(repmat(string(tag), Nt + 1, 1), t_over_T, ...
        u_g_match, u_bac, u_g_b05, u_saved_05, ...
        repmat(eps_match, Nt + 1, 1), repmat(eps_match, Nt + 1, 1), ...
        'VariableNames', {'cell', 't_over_T', 'U_G', 'U_bacehd', ...
        'U_G_b05_f06', 'U_G_saved_05', 'eps_body', 'eps_line'});
end

T = vertcat(rows{:});
out_csv = fullfile(outdir, sprintf('gutierrez_eps%02d.csv', round(100 * eps_match)));
writetable(T, out_csv);
summary = struct('table', T, 'csv', out_csv);
end


function U = free_swim_bacehd(Xb, X1, X2, U1, U2, eps_body, eps_line)
nB = size(Xb, 1);
n1 = size(X1, 1);
n2 = size(X2, 1);
X = [Xb; X1; X2];
N = size(X, 1);
dX1 = diff(X1, 1, 1); d31 = dX1 ./ sqrt(sum(dX1.^2, 2));
dX2 = diff(X2, 1, 1); d32 = dX2 ./ sqrt(sum(dX2.^2, 2));
params = struct('N_body', nB, 'M_pili', 2, 'N_segments', [n1 - 1, n2 - 1], ...
    'eps_body', eps_body, 'epsilon', eps_line);
geom = struct('d3', {{d31, d32}});
M = build_global_resistance(X, params, geom);
u_pres = zeros(N, 3);
u_pres(nB + (1:n1), :) = U1;
u_pres(nB + n1 + (1:n2), :) = U2;
Q = zeros(3 * N, 6);
for i = 1:N
    Q(3 * i - 2, 1) = 1;
    Q(3 * i - 1, 2) = 1;
    Q(3 * i, 3) = 1;
    Q(3 * i - 2:3 * i, 4) = [0; -X(i, 3); X(i, 2)];
    Q(3 * i - 2:3 * i, 5) = [X(i, 3); 0; -X(i, 1)];
    Q(3 * i - 2:3 * i, 6) = [-X(i, 2); X(i, 1); 0];
end
Fcols = M \ [reshape(u_pres.', [], 1), Q];
w1 = trap_weights(X1);
w2 = trap_weights(X2);
K = zeros(6, 7);
for j = 1:7
    fj = reshape(Fcols(:, j), 3, []).';
    fB = fj(1:nB, :);
    f1 = fj(nB + (1:n1), :);
    f2 = fj(nB + n1 + (1:n2), :);
    F = sum(fB, 1) + w1.' * f1 + w2.' * f2;
    Tq = sum(cross(X(1:nB, :), fB, 2), 1) ...
        + w1.' * cross(X(nB + (1:n1), :), f1, 2) ...
        + w2.' * cross(X(nB + n1 + (1:n2), :), f2, 2);
    K(:, j) = [F(:); Tq(:)];
end
xi = K(:, 2:7) \ (-K(:, 1));
U = xi(1:3).';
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
