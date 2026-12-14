% Test 2: band-pass waves with uniform and parabolic flow, alpha = 1.
% Needs test 1 (bandpass_mem99) for the free walking speed U0.
clear; close all
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
flow_sweep('test2_flow_alpha1', 1)
