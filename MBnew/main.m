close all; clear; clc;
tic
addpath(fullfile(fileparts(mfilename('fullpath')),'NewWavefield'));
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
% Background flow: surface flow u_f = U(y) e_x (FaradayBandpass_Model.pdf, sec 1.2)
% The band-pass waves are advected by it, and the droplet's horizontal drag
% acts relative to it (Walker_Flow_Model_Derivation.pdf, eq. 6; funct_coupled.m).
flow_profile = 'uniform';  % 'uniform': free periodic bath, U = Uc everywhere
                           % 'channel': parabolic U = Uc*(1-(y/w_ch)^2), Neumann walls at y = +-w_ch (PDF eq. 24)
Uc_mms    = 0;             % uniform / centreline flow speed [mm/s]
w_ch      = 1.05;          % channel half-width [lambda_F] ('channel' only)
alpha_air = 1;             % air flow = alpha_air*u_f (PDF eq. 20), droplet only
%
% Compression rate in the contact force (Walker_Flow_Model_Derivation.pdf, eq. 7):
% true:  dh/dtau along the drop, d_tau h + xdot.grad(h) (needed with flow)
% false: d_tau h at a fixed point, as in the original Primkulov code
hdot_along_drop = true;
%
%******************************************
% Wave model
wave_model = 'bandpass';   % 'old':      Primkulov kernel (funct_wave.m)
                           % 'bandpass': Faraday band-pass envelope on a grid (NewWavefield/)
bp_memory  = 'ratio';      % 'ratio':    mu_C from Gamma/Gamma_F,bp = ratio (PDF sec 2.1)
                           % 'matchMe':  mu_C = 1/Me, same memory as the old model
bp_grid    = struct('Lx',40,'w',10,'dx',1/8,'dy',1/8,'dt',1/20); % periodic box Lx x 4w [lambda_F], wave step [T_F]
%
%******************************************
% dimensionless parameters: lengths in Faraday wavelengths,
% time in Faraday periods (see faraday_params.m)
faraday_params
lambda=2*pi/kf; % = 1
%
% flow profile in Faraday units (lambda_F/T_F)
Uc = Uc_mms*1e-3*T/L;
switch flow_profile
    case 'uniform'
        Ufun = @(y) Uc + 0*y;
    case 'channel'
        Ufun = @(y) Uc*(1-(y/w_ch).^2);
    otherwise
        error('flow_profile must be ''uniform'' or ''channel''');
end
%
switch wave_model
    case 'bandpass'
        bandpass_params
        fprintf('Band-pass waves: Gamma_F,bp = %.3f g, Gamma_bp = %.3f g, kC/kF = %.4f\n', ...
                Gammaf_bp, Gamma_bp, kC/kf);
        fprintf('  mu_C = %.4g /T_F (Me_bp = %.1f, old Me = %.1f), mu''''_C = %.4g lambda_F^2/T_F\n', ...
                muC, Me_bp, Me, mupp);
    case 'old'
        if Uc ~= 0 || strcmp(flow_profile,'channel')
            warning('The old wave model has no flow advection or walls: the flow acts on the droplet drag only, not on the waves.');
        end
    otherwise
        error('wave_model must be ''old'' or ''bandpass''');
end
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