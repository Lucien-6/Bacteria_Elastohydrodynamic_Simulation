function f = paper_dryad_gait_file(root)
%PAPER_DRYAD_GAIT_FILE  Expected location of the measured Chlamydomonas gait (cell 1p00 A)
%
%  Description:
%    The tracked flagellar centrelines of Qin et al. (2015) and Gutierrez et
%    al. (2025) come from the Dryad archive doi:10.5061/dryad.sbcc2frj6, which
%    is not redistributed with BacEHD.  paper_chlamy_inverse (Fig. S6) and
%    chlamydomonas/plotting/plot_measured_gait_1p00A.py (Fig. 13a) read the
%    file returned here.
%
%  Syntax:
%    f = paper_dryad_gait_file(root)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04

f = fullfile(root, 'chlamydomonas', 'Refers', 'doi_10_5061_dryad_sbcc2frj6__v20250313', ...
    'Quantification_of_Flagellar_Gait_Changes_Gutierrez_Data', 'Data', ...
    'Newtonian 1p00 A_Viscosity1.00.mat');
end
