%add all code folders to the MATLAB path for this session
root=fileparts(mfilename('fullpath'));
addpath(fullfile(root,'graphene'));
addpath(fullfile(root,'ribbon_bands'));
addpath(fullfile(root,'junctions'));
addpath(fullfile(root,'end_states'));
addpath(fullfile(root,'hydrogen'));
addpath(fullfile(root,'topology'));
addpath(fullfile(root,'helpers'));
clear root
