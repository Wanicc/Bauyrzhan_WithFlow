close all; clear; clc;
tic
%
%******************************************
% parameters
rho_o=949; rho_a=1.2;
sigma=20.6e-3; g=9.81;
mu_a=1.81e-5; mu_o=0.019;
freq=80;
R=.38e-3; 
% R=(0.8/2/pi/freq*sqrt(sigma/rho_o))^(2/3);
%
%******************************************
% drop model constants (Molacek & Bush; defined with R and omega_d)
D=0.48; C=0.59; % D=0.48; C=0.59;
Ch=0.17;
Gammaf=4.26; %Gammaf=3.3; %Gammaf=4.228; 
ratio = 0.99;
Gamma=ratio*Gammaf;
%
%******************************************
% Background flow parameters
U0= 0;
%
%******************************************
% dimensionless parameters: lengths in Faraday wavelengths,
% time in Faraday periods (see faraday_params.m)
faraday_params
lambda=2*pi/kf; % = 1
%
Nbounces=5*round(Me);
%
main_ode

plot_stuff

[m,n] = find_mode(zcont,Omega,tcont,tpvec)

% calc_wave_pot

song=load('chirp');
soundsc(song.y);

toc