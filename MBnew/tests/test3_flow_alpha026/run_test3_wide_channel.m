% Test 3, wide channel: as run_test3.m (pushed), parabolic flow only, with a
% channel half-width of 6 lambda_F instead of 4. Results in wide_channel/.
clear; close all
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
flow_sweep('test3_flow_alpha026', 0.26, 'wide_channel')
