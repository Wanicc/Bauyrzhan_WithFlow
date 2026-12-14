% Test 2, wide channel: as run_test2.m (pushed), parabolic flow only, with a
% channel half-width of 6 lambda_F instead of 4. Results in wide_channel/.
clear; close all
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
flow_sweep('test2_flow_alpha1', 1, 'wide_channel')
