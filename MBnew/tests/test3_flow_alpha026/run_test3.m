% Test 3: band-pass waves with uniform and parabolic flow, alpha = 0.26.
% Needs test 1 (bandpass_mem99) for the free walking speed U0.
clear; close all
addpath(fullfile(fileparts(mfilename('fullpath')),'..','common'));
flow_sweep('test3_flow_alpha026', 0.26)
