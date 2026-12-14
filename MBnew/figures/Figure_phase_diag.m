close all; clear; clc;
addpath(genpath(fullfile(fileparts(mfilename('fullpath')),'..'))); % model folders (core, waves_*, analysis)
tic

figure(1)
clf
subplot(1,2,1)
xlim([3 4.228]);ylim([0.3 1.05])
hold on
I = flipud(imread('phase1.png')); 
hfig = image(xlim,ylim,I); 
hfig.AlphaData=0.8;
uistack(hfig,'bottom')
xlabel('\Gamma')
ylabel('\Omega')
box on

subplot(1,2,2)
xlim([2.5 3.3]);ylim([0.3 1.1])
hold on
I = flipud(imread('phase2.png')); 
hfig = image(xlim,ylim,I); 
hfig.AlphaData=0.8;
uistack(hfig,'bottom')
xlabel('\Gamma')
ylabel('\Omega')
box on

toc