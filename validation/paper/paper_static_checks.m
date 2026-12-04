function T = paper_static_checks(varargin)
%PAPER_STATIC_CHECKS  Cheap verification tables that need no time integration
%
%  Description:
%    Four independent first-principles checks of the hydrodynamic and rod
%    discretisations.  All run in minutes on one core and write CSV tables to
%    output/<out_root>/static/ for the verification section of the paper.
%
%      S1  sphere resistance: RSM mobility vs Stokes (6 pi mu a, 8 pi mu a^3), N_body sweep
%          and the Stokes-Einstein diffusion coefficients of compute_effective_body_brownian
%      S2  straight filament: finite-rod drag of the segment-Stokeslet line vs Broersma's
%          cylinder formulas, for the radius factor beta and the segment density
%      S3  Kirchhoff rod: curvature operator on an exact helix (convergence order)
%      S4  Kirchhoff rod: clamped cantilever under uniform load, residual of the moment
%          balance B*f + kappa vs filament segments (convergence order)
%
%  Syntax:
%    paper_static_checks
%    T = paper_static_checks('OutRoot', 'paper')
%
%  Output:
%    T - struct of result tables (S1 ... S4)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-10-12
%  Updated: 2026-12-04 — v10.3.0: moved from paper_cases/ to validation/paper/.

ip = inputParser; addParameter(ip, 'OutRoot', 'paper'); parse(ip, varargin{:});
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
cd(root); addpath(root); addpath(fullfile(root, 'validation', 'paper')); addpath(genpath(fullfile(root, 'src')));
P = paper_params();
outdir = fullfile(root, 'output', ip.Results.OutRoot, 'static');
if ~isfolder(outdir), mkdir(outdir); end
nolog = @(varargin) [];
kB = 1.380649e-23;

%% ---- S1: sphere Stokes and Stokes-Einstein
a = P.body.sphere_radius; mu = P.fluid.mu; Tk = P.fluid.Temper;
Vol = 4/3 * pi * a^3; Frho = (P.fluid.rho_bac - P.fluid.rho_fluid) * Vol * 9.81;
Vst = Frho / (6 * pi * mu * a); DT0 = kB * Tk / (6 * pi * mu * a); DR0 = kB * Tk / (8 * pi * mu * a^3);
Ns = unique([P.disc.N_body_sweep, P.disc.N_body_extra]);
rows = zeros(numel(Ns), 5);
for i = 1:numel(Ns)
    paper_check_sphere_N(Ns(i));
    p = init_coupled_params('N_body', Ns(i), 'minor_axis', a, 'major_axis', a, 'Pili_Matrix', zeros(8, 0), ...
        'logf', nolog, 'logf_file', nolog);
    Z0 = init_coupled_state(p, nolog);
    ls = build_coupled_lin_sys(Z0, p);
    R = zeros(6, 1); R(1:3) = -p.Eg * p.g_hat(:);
    zd = ls \ R;
    [~, D] = compute_effective_body_brownian(Z0, p);
    rows(i, :) = [p.N_body, -zd(3) * p.scales.U_0 / Vst, mean(diag(D(1:3, 1:3))) / DT0, mean(diag(D(4:6, 4:6))) / DR0, ...
        p.eps_body / p.body_h_mean];
end
T.S1 = array2table(rows, 'VariableNames', {'N_body', 'V_over_Stokes', 'DT_over_StokesEinstein', 'DR_over_StokesEinstein', 'eps_over_h'});
writetable(T.S1, fullfile(outdir, 'S1_sphere_stokes.csv'));
disp(T.S1);

%% ---- S2: straight filament drag vs Broersma
L0 = P.body.major_axis; ar = P.pilus.r_pili / L0;
rows = [];
for Lum = [1 3 10]
    L = Lum * 1e-6 / L0; p_ar = L / (2 * ar);
    zp = 4*pi*L / (log(p_ar) + 0.839 + 0.185/p_ar + 0.233/p_ar^2);
    zl = 2*pi*L / (log(p_ar) - 0.207 + 0.980/p_ar - 0.133/p_ar^2);
    zr = (pi*L^3/3) / (log(p_ar) - 0.662 + 0.917/p_ar - 0.050/p_ar^2);
    for spu = [5 10 20 40 80 160]
        N = max(8, round(spu * Lum));
        for beta = P.disc.beta_sweep
            x = linspace(-L/2, L/2, N + 1)';
            X = [x, zeros(N + 1, 2)];
            geom.d3 = {repmat([1 0 0], N, 1)};
            prm = struct('N_body', 0, 'M_pili', 1, 'N_segments', N, 'eps_body', 0.05, 'epsilon', beta * ar);
            Mw = build_global_resistance(X, prm, geom);
            ds = L / N; w = ds * [0.5; ones(N - 1, 1); 0.5];
            r = zeros(1, 3);
            for comp = 1:3
                u = zeros(3 * (N + 1), 1);
                switch comp
                    case 1, u(2:3:end) = 1;
                    case 2, u(1:3:end) = 1;
                    case 3, u(2:3:end) = x;
                end
                F = reshape(Mw \ u, 3, [])';
                switch comp
                    case 1, r(1) = 8*pi*sum(w .* F(:, 2)) / zp;
                    case 2, r(2) = 8*pi*sum(w .* F(:, 1)) / zl;
                    case 3, r(3) = 8*pi*sum(w .* (x .* F(:, 2))) / zr;
                end
            end
            rows = [rows; Lum, spu, N, beta, r]; %#ok<AGROW>
        end
    end
end
T.S2 = array2table(rows, 'VariableNames', {'length_um', 'seg_per_um', 'N_seg', 'beta', 'perp_over_Broersma', 'par_over_Broersma', 'tumble_over_Broersma'});
writetable(T.S2, fullfile(outdir, 'S2_rod_drag_vs_Broersma.csv'));
disp(T.S2(T.S2.length_um == 3 & T.S2.seg_per_um >= 10, :));

%% ---- S3: curvature operator on an exact helix
r = 0.3; c = 0.2; L = 1.0; kap = r / (r^2 + c^2); tau = c / (r^2 + c^2);
Nlist = [10 20 40 80 160 320]; rows = zeros(numel(Nlist), 4);
for i = 1:numel(Nlist)
    N = Nlist(i); ds = L / N; s = ((1:N)' - 0.5) * ds; t = s / sqrt(r^2 + c^2);
    Tt = [-r * sin(t), r * cos(t), c * ones(N, 1)] / sqrt(r^2 + c^2);
    Nn = [-cos(t), -sin(t), zeros(N, 1)]; Bb = cross(Tt, Nn, 2);
    k = compute_pili_curvature(-Bb, Nn, Tt, N);
    ii = 3:N-1;
    rows(i, :) = [N, max(abs(k(ii, 1) + kap)), max(abs(k(ii, 2))), max(abs(k(ii, 3) - tau))];
end
T.S3 = array2table(rows, 'VariableNames', {'N', 'err_kappa1', 'err_kappa2', 'err_kappa3_twist'});
writetable(T.S3, fullfile(outdir, 'S3_helix_curvature.csv'));
disp(T.S3);

%% ---- S4: clamped cantilever under uniform transverse load
f0 = 2e-3; rows = [];
for N = [10 20 40 80 160]
    pc = struct('type', P.pilus.type, 'length_um', 3, 'site', 2);
    p = init_coupled_params('N_body', 120, 'N_segments', N, 'Pili_Matrix', parse_pili_config(pc), 'logf', nolog, 'logf_file', nolog);
    Z0 = init_coupled_state(p, nolog); [Z0, p] = adaptive_basis_check(Z0, p);
    g0 = reconstruct_geometry(Z0, p);
    ell = p.ell(1); rot = p.rot{1};
    t0 = g0.d3{1}(1, :)'; t0 = t0 / norm(t0); en = null(t0'); en = en(:, 1); eb = cross(t0, en);
    ds = ell / N; sm = ((1:N)' - 0.5) * ds;
    beta_s = -f0 * (ell^3 - (ell - sm).^3) / 6;                       % exact small-deflection shape
    D3 = cos(beta_s) * t0' + sin(beta_s) * en';
    D1 = repmat(eb', N, 1);
    D2 = -cos(beta_s) * en' + sin(beta_s) * t0';
    [th, ph, ps] = pili_euler_angles((rot * D1')', (rot * D2')', (rot * D3')');
    Z = Z0; Z(8:7+N) = th; Z(8+N:7+2*N) = ph; Z(8+2*N:7+3*N) = ps;
    [~, g2, hydro] = build_coupled_lin_sys(Z, p);
    fv = zeros(size(hydro.B_global, 2), 1);
    for j = 1:N+1, fv(3*(p.N_body + j - 1) + (1:3)) = f0 * en; end
    Bf = reshape(hydro.B_global(6 + (1:3*N), :) * fv, 3, N)';
    [k1, k2, k3] = compute_pili_elastic_moments(g2.d1_basis{1}, g2.d2_basis{1}, g2.d3_basis{1}, N, p.sigma, p.kb0{1}, 'clamped');
    kc = [k1, k2, k3]; ii = 2:N;
    res = Bf(ii, :) + kc(ii, :);
    rows = [rows; N, norm(res(:, 1)) / norm(kc(ii, 1)), norm(res(:, 2:3), 'fro')]; %#ok<AGROW>
end
T.S4 = array2table(rows, 'VariableNames', {'N_seg', 'rel_residual_bending_row', 'abs_residual_other_rows'});
writetable(T.S4, fullfile(outdir, 'S4_cantilever_residual.csv'));
disp(T.S4);
save(fullfile(outdir, 'static_checks.mat'), 'T');
fprintf('\nStatic checks written to %s\n', outdir);
end
