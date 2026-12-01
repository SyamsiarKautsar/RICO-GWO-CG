function setup_path()
%SETUP_PATH  Add every folder of this repository to the MATLAB path.
%   Run this once per MATLAB session, from any folder:
%       run('<path-to-repo>/setup_path.m')
%   The run/ scripts are then callable by name.

    root = fileparts(mfilename('fullpath'));
    addpath(genpath(fullfile(root, 'src')));
    addpath(fullfile(root, 'run'));
    addpath(fullfile(root, 'figures'));
    fprintf('Path set for %s\n', root);
    if exist('readfis', 'file') ~= 2
        warning('Fuzzy Logic Toolbox not found. simulasiFSTC_multi requires readfis/evalfis.');
    end
    if exist('signrank', 'file') ~= 2
        warning(['Statistics and Machine Learning Toolbox not found. ', ...
                 'signrank/ranksum/friedman are used by validasi_statistik_rev.']);
    end
end
