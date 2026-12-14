% Test 3, from rest: as run_test3.m, but the drop starts at rest in the lab
% frame (tiny random kick only), so the flow and waves pick the direction.
% Results in from_rest/. Needs test 1 (bandpass_mem99) for U0.
clear; close all
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
flow_sweep('test3_flow_alpha026', 0.26, 'from_rest')
