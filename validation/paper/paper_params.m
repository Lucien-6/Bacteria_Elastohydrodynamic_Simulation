function P = paper_params()
%PAPER_PARAMS  Central parameter set of the publication case suite
%
%  Description:
%    Single source of truth for every number used by the paper case suite
%    (paper_cases_define, paper_make_cfg, paper_run, paper_collect).  Change a
%    value here and the whole suite follows.
%
%    Discretisation policy requested for the suite:
%      * all cases outside the discretisation sweeps use
%            N_body = 300 body points and 10 segments per um of filament;
%      * discretisation sweeps never go below
%            N_body = 200 and 5 segments per um.
%
%    Body/filament/material/fluid defaults are those of the project
%    (configs/config_example.json).  The experiment-comparison block P.exp is
%    DISABLED until the measured quantities of the experiment are filled in.
%
%  Syntax:
%    P = paper_params()
%
%  Output:
%    P - struct with fields body, pilus, fluid, num, disc, run, exp
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-10-12

%% ---- body (capsule: two hemispheres + cylinder, long axis = body x) ----
P.body.minor_axis = 0.4e-6;      % semi-minor axis = cap radius [m]
P.body.major_axis = 1.25e-6;     % semi-major axis = half body length [m]
P.body.sphere_radius = 0.4e-6;   % radius of the sphere used for the Stokes checks [m]

%% ---- filament / material (literature values used by the project) ----
P.pilus.type      = 'linear';
P.pilus.length_um = 3;           % default filament length [um]
P.pilus.r_pili    = 3e-9;        % radius [m]
P.pilus.E         = 3.279e8;     % Young's modulus [Pa]
P.pilus.sigma_p   = 0.2;         % Poisson ratio

%% ---- fluid ----
P.fluid.mu        = 1e-3;        % viscosity [Pa s]
P.fluid.rho_bac   = 1180.0;      % cell density [kg/m^3]
P.fluid.rho_fluid = 998.232;     % fluid density [kg/m^3]
P.fluid.Temper    = 293.15;      % temperature [K]

%% ---- numerics ----
P.num.AbsTol = 1e-4;
P.num.RelTol = 1e-4;
%  Euler-singularity margin [rad]: a filament whose polar angle theta falls below delta gets a new
%  Euler basis, and the integration is interrupted at theta = delta/2.  pi/20 (the code default) is too
%  small for fine filament discretisations: CONV-seg-one-S30 (30 segments/um, T = 100 s) approaches the
%  pole with collapsing ode15s steps and ran for more than an hour (S20: 3 min, 134 steps), whereas
%  pi/6 completes it in 90 s with one basis change; pi/10 still timed out.  delta only selects the basis
%  of the Euler angles; it does not change the physics (results agree within the ODE tolerance).
P.num.delta  = pi / 6;
P.num.tlim   = 6 * 3600;         % wall-clock limit of one integration segment [s]

%% ---- discretisation policy ----
P.disc.N_body_default = 300;     % body points outside the sweeps
P.disc.seg_per_um_default = 10;  % filament segments per um outside the sweeps
P.disc.N_body_min  = 200;        % smallest body point count in any sweep
P.disc.seg_per_um_min = 5;       % smallest segment density in any sweep
P.disc.N_body_sweep   = [200 300 400 600 800 1200];
P.disc.N_body_extra   = 1000;     % added 2026-11-06 (appended after all earlier cases, see paper_cases_define)
P.disc.seg_per_um_sweep = [5 10 15 20 30];
P.disc.seg_per_um_sweep_heavy = [5 10 15 20];     % many-filament cases (30 /um too costly)
P.disc.tol_sweep      = [1e-3 1e-4 1e-5 1e-6];
P.disc.eps_over_h_sweep = [0.25 0.30 0.375 0.45 0.55];   % RSM eps / mean spacing (default 0.375)
P.disc.beta_sweep     = [1, sqrt(2), sqrt(exp(1))];       % pilus hydrodynamic radius factor
%  Abscissae appended for Fig. 2 (2026-11-30).  They are defined after every
%  earlier case so Brownian seeds stay fixed.  beta_sweep itself is unchanged
%  because paper_static_checks uses it.  The joint-grid reference moves from
%  20 to 30 segments/um at N_body = 600.
P.disc.grid_seg_extra = [15 30];
P.disc.beta_extra     = [1.2 1.5];
P.disc.dtB_sweep      = [0.05 0.025 0.01 0.005];          % Brownian interval [s] (changed 2026-11-06: dtB_max = 0.05 s)

%% ---- run policy ----
P.run.out_root   = fullfile('paper');                  % under <project>/output/
P.run.n_workers  = min(20, max(1, floor(0.8 * feature('numcores'))));
P.run.blas_threads = 1;
P.run.seed_base  = 2026101200;                         % Brownian seeds: seed_base + 1000*spec_index + repeat
P.run.dt_sed     = 0.5;                                % output sampling, deterministic runs [s]
P.run.dt_brown   = 0.1;                                % output sampling, Brownian runs [s]
P.run.dt_B       = 0.05;                               % default Brownian interval [s]
%  Brownian policy (2026-11-06), enforced in paper_cases_define: every Brownian case has at least
%  n_rep_brown independent repeats, a Brownian interval of at most dtB_max, and (validation cases of
%  filament-free cells, except the deliberately short VAL-ein-* fluctuation tests) an observation time of
%  at least n_tau_min relaxation times.  The relaxation time is that of the long-axis correlation,
%  <e(t+tau).e(t)> = exp(-2 D_perp tau), i.e. 1/(2 D_perp) (D_perp from paper_collect: sphere 2.516 rad^2/s,
%  capsule 0.2497 rad^2/s; rounded up below).
P.run.n_rep_brown = 100;                               % minimum independent repeats of any Brownian case
P.run.dtB_max     = 0.05;                              % maximum Brownian interval [s]
P.run.n_tau_min   = 50;                                % minimum observation time in relaxation times
P.run.tau_rot_sphere  = 0.2;                           % axis relaxation time 1/(2 D_perp), sphere [s]
P.run.tau_rot_capsule = 2.01;                          % axis relaxation time 1/(2 D_perp), capsule without filaments [s]
P.run.T_brown_capsule = 105;                           % observation window of the capsule Brownian cases [s] (>= 50 * 2.01)
%  Sphere (a = 0.4 um) Brownian validation: D_R = kT/(8 pi mu a^3) = 2.5 rad^2/s, so the
%  axis correlation exp(-2 D_R tau) decays within ~0.2 s.  The output interval must resolve
%  it (>= 3 points above the 0.3 fit threshold of paper_collect) and dt_B must stay below
%  ~0.1 tau_rot = 0.02 s (validate_simulation_params).  With dt = dt_B = 0.0125 s the fit has
%  about 19 points.  T_obs = 20 s still spans 100 correlation times.
P.run.dt_B_sphere  = 0.0125;                           % Brownian interval and output step, sphere [s]
P.run.T_brown_sphere = 20;                             % observation window, sphere [s]
P.run.n_rep_sphere = 400;                              % independent repeats, sphere (100 gave D_T/D_SE = 0.867 +- 0.04 although the short-lag MSD agreed within 1 %)
P.run.T_sed      = 200;                                % deterministic sedimentation window [s]

%% ---- targeted validation cases (VAL-motor, VAL-bg-uniform, VAL-ein) ----
%  Motor: a straight filament at the left pole spins against the viscous torsional drag.  The
%  torque is chosen so that drag and speed limiter matter about equally (omega_rel/omega_max
%  about 0.6 for beta = sqrt(2)); a motor that always runs at omega_max would not test the
%  drag coefficient.  The twist relaxation time (about 0.06 ms) is far below T_obs, and dt
%  resolves one rotation (about 183 Hz) with > 20 samples.
P.val.motor_torque_pN_nm = 1;        % stall torque [pN nm]
P.val.motor_max_omega_Hz = 300;      % zero-torque speed [Hz]
P.val.motor_length_um    = 3;        % filament length [um]
P.val.motor_T_obs        = 0.05;     % observation window [s]
P.val.motor_dt           = 2e-4;     % output step [s]
P.val.motor_seg_sweep    = [5 10 20 40];   % filament segments per um
%  Refinement points (added 2026-11-06 for denser figure abscissae).  They are defined AFTER all
%  earlier cases in paper_cases_define, so that spec indices and hence the Brownian seeds of every
%  existing case stay unchanged, and the finished jobs of the base sweeps are reused.
P.val.motor_seg_extra    = [7 14 28];      % extra segments per um (base: motor_seg_sweep)
P.val.motor_beta_extra   = [1.1 1.2 1.3 1.5];   % extra beta (base: 1, sqrt(2) from VAL-motor-S10, sqrt(e))
P.val.orient_deg_extra   = [15 45 75];     % extra initial tilts of VAL-cap-orient [deg] (base: 0, 30, 60, 90)
%  Uniform background flow: a force- and torque-free cell must move with the fluid.
P.val.uniform_U          = 1e-6;     % flow speed [m/s]
P.val.uniform_T_obs      = 20;       % observation window [s]
%  Fluctuation-dissipation (Einstein) test: Var|dX| = 6 D_T tau and Var|dTheta| = 6 D_R tau with
%  D_T, D_R of the effective mobility at the initial state, for short ensembles of independent runs.
P.val.ein_n_rep          = 300;      % independent runs per case (1-sigma of each ratio = sqrt(2/(3(N-1))) = 4.7 %)
P.val.ein_T_obs          = 0.3;      % [s]
P.val.ein_dt             = 0.05;     % output step = Brownian interval [s]
%  Sphere, fine step (added 2026-11-06): D_R = 2.46 rad^2/s makes 6 D_R tau <= 1.2 hold only for tau <= 0.081 s, so the
%  0.05 s grid leaves a single usable rotation point.  Same 300 runs with step 0.01 s give 8 points (0.01-0.08 s).
P.val.ein_fine_dt        = 0.01;     % output step = Brownian interval [s]
P.val.ein_fine_T_obs     = 0.1;      % [s]
%  Filament fluctuation-dissipation with bending orders 1 and 2 thermalised.
%  dt_B is a quarter of the fastest thermal time of these 3 um filaments (~9 ms).
%  Increments are taken only for t >= t_eq, after the slowest first-order mode
%  of the four-filament cell (0.62 s) has equilibrated.  The ratio uses
%  kT * mu_rigid, the long-time diffusion of that scheme.
P.val.ein_th_n_rep   = 300;
P.val.ein_th_T_obs   = 6;       % [s]
P.val.ein_th_dt      = 0.05;    % output step [s]; the Brownian interval is dt_B
P.val.ein_th_dt_B    = 0.002;   % [s]
P.val.ein_th_t_eq    = 2;       % stationary window starts here [s]

%% ---- experiment comparison (fill in, then set enabled = true) ----
%  The suite cannot invent the experimental organism.  Fill every NaN / empty
%  field with the measured value; paper_cases_define then adds the EXP cases.
P.exp.enabled      = false;
P.exp.minor_axis   = NaN;        % [m]
P.exp.major_axis   = NaN;        % [m]
P.exp.pili         = [];         % struct array: type, length_um, site (see parse_pili_config)
P.exp.rho_bac      = NaN;        % [kg/m^3]
P.exp.rho_fluid    = NaN;        % [kg/m^3]
P.exp.mu           = NaN;        % [Pa s]
P.exp.Temper       = NaN;        % [K]
P.exp.T_obs        = NaN;        % observation window [s]
P.exp.n_repeats    = 100;        % independent Brownian realisations
end
