function [tcont,xcont]=main_function
addpath(genpath(fileparts(mfilename('fullpath')))); % model folders (core, waves_*, analysis)
%
%******************************************
% parameters
rho_o=949; rho_a=1.2;
sigma=20.6e-3; g=9.81;
mu_a=1.84e-5; mu_o=0.019;
freq=80;
% R=.4e-3;
R=(.95/2/pi/freq*sqrt(sigma/rho_o))^(2/3);
%
%******************************************
% drop model constants (Molacek & Bush; defined with R and omega_d)
D=0.48; C=0.59; % D=0.48; C=0.59;
Ch=0.17;
Gammaf=4.228; % Gammaf=4.228;
Gamma=0.99*Gammaf;
%
%******************************************
% dimensionless parameters in Faraday units (see faraday_params.m)
faraday_params
%
Nbounces=3*round(Me);
%
main_ode

end