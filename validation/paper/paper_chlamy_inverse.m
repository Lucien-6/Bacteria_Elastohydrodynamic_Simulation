function tab = paper_chlamy_inverse(varargin)
%PAPER_CHLAMY_INVERSE  Inverse active moment of the measured gait (Supplementary Fig. S6)
%
%  Description:
%    Runs chlamy_inverse_moment on the tracked gait of cell 1p00 A (Qin et al.
%    2015; Gutierrez et al. 2025; Dryad doi:10.5061/dryad.sbcc2frj6) and saves
%    the exact inverse table to output/chlamy_inverse/tab_1p00A.mat.  The
%    compact fit used by every simulation, chlamydomonas/data/fit_1p00A.mat
%    (tracked), is copied next to it, where
%    post_processing/plot_nature_figures.py reads both files.
%
%    The Dryad archive is not redistributed with BacEHD.  Download it and put
%    'Newtonian 1p00 A_Viscosity1.00.mat' in
%      chlamydomonas/Refers/doi_10_5061_dryad_sbcc2frj6__v20250313/
%        Quantification_of_Flagellar_Gait_Changes_Gutierrez_Data/Data/
%    (the same file is read by Fig. 13a), or pass its path with 'GaitFile'.
%
%  Syntax:
%    tab = paper_chlamy_inverse
%    tab = paper_chlamy_inverse('GaitFile', path_to_mat)
%
%  Author:  Lucien (lucien-6@qq.com)
%  Created: 2026-12-04

ip = inputParser;
addParameter(ip, 'GaitFile', '');
parse(ip, varargin{:});

root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
old_dir = cd(root);
restore_dir = onCleanup(@() cd(old_dir));
addpath(root);
addpath(genpath(fullfile(root, 'src')));
addpath(fullfile(root, 'chlamydomonas'));
addpath(fullfile(root, 'chlamydomonas', 'core'));

raw_mat = ip.Results.GaitFile;
if isempty(raw_mat)
    raw_mat = paper_dryad_gait_file(root);
end
if ~isfile(raw_mat)
    error('paper_chlamy_inverse:MissingGait', ...
        ['Measured gait not found: %s\nDownload the Dryad archive ', ...
         'doi:10.5061/dryad.sbcc2frj6 (see the help of this function).'], raw_mat);
end
% tab.file records the path as given; keep it relative to the project root.
if startsWith(raw_mat, [root filesep])
    raw_mat = extractAfter(raw_mat, numel(root) + 1);
end

tab = chlamy_inverse_moment(raw_mat);
out_dir = fullfile(root, 'output', 'chlamy_inverse');
if ~isfolder(out_dir)
    mkdir(out_dir);
end
save(fullfile(out_dir, 'tab_1p00A.mat'), 'tab');
copyfile(fullfile(root, 'chlamydomonas', 'data', 'fit_1p00A.mat'), fullfile(out_dir, 'fit_1p00A.mat'));
fprintf('Saved tab_1p00A.mat & fit_1p00A.mat in %s\n', out_dir);
end
