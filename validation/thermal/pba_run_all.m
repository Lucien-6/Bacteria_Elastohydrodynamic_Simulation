function pba_run_all(n_workers)
%PBA_RUN_ALL  Launch the Monte-Carlo acceptance ensembles of the pilus thermal scheme
%
%  D1  capsule + 1 filament, 293.15 K, pilus noise on      (48 x 1.5 s)
%  D1c capsule + 1 filament, 293.15 K, body-only control   (48 x 1.5 s)
%  C1  capsule + 1 filament, 2.9315 K (linear regime)      (24 x 1.2 s)
%  D4  capsule + 4 filaments, 293.15 K, pilus noise on     (24 x 1.0 s)
%  D4c capsule + 4 filaments, 293.15 K, body-only control  (24 x 1.0 s)
%  C4  capsule + 4 filaments, 2.9315 K (linear regime)     (24 x 1.0 s)
%
%  All with dt_B = output step = 0.002 s, no gravity (VAL-ein cases), body
%  resolution N_body = 100 (nominal), 30 segments per filament.
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-11-11

if nargin < 1, n_workers = 24; end
c = {'dt_B', 0.002, 'dt', 0.002, 'N_body', 100};
pba_ensemble('D1',  'VAL-ein-pili1', 48, n_workers, c{:}, 'T_obs', 1.5, 'enable_pili_brown', true,  'seed0', 911000);
pba_ensemble('D1c', 'VAL-ein-pili1', 48, n_workers, c{:}, 'T_obs', 1.5, 'enable_pili_brown', false, 'seed0', 912000);
pba_ensemble('D4',  'VAL-ein-pili4', 24, n_workers, c{:}, 'T_obs', 1.0, 'enable_pili_brown', true,  'seed0', 914000);
pba_ensemble('D4c', 'VAL-ein-pili4', 24, n_workers, c{:}, 'T_obs', 1.0, 'enable_pili_brown', false, 'seed0', 915000);
pba_ensemble('C1',  'VAL-ein-pili1', 24, n_workers, c{:}, 'T_obs', 1.2, 'enable_pili_brown', true,  'seed0', 913000, ...
    'Temper', 2.9315, 'AbsTol', 1e-7, 'RelTol', 1e-7);
pba_ensemble('C4',  'VAL-ein-pili4', 24, n_workers, c{:}, 'T_obs', 1.0, 'enable_pili_brown', true,  'seed0', 916000, ...
    'Temper', 2.9315, 'AbsTol', 1e-7, 'RelTol', 1e-7);
end
