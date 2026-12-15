close all; clear; clc;
tic
addpath(genpath(fileparts(mfilename('fullpath')))); % model folders (core, waves_*, analysis)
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
flow_profile = 'channel';  % 'uniform': free periodic bath, U = Uc everywhere
                           % 'channel': parabolic U = Uc*(1-(y/w_ch)^2), walls at y = +-w_ch (PDF eq. 24)
Uc_mms    = 0;             % uniform / centreline flow speed [mm/s]
w_ch_mm   = 5;             % channel half-width [mm] ('channel' only); w_ch = w_ch_mm/lambda_F below
wall_bc   = 'neumann';     % reflecting walls for the waves: 'neumann' or 'dirichlet' ('channel' only)
sponge    = struct('d_mm',6,'sigma',10,'p',3); % absorbing layers beside the channel (the
                           % experiment's beaches): thickness [mm] (or 'd' in lambda_F),
                           % peak rate [1/T_F], cubic ramp; [] = bare reflecting walls
%
% Sloped bath (core/sloped_bath.m): the depth acts only through the flow. At
% constant flux Q the centreline speed follows the depth, U_c(x) = 3Q/(4 w d*(x)),
% d* = h - 0.63w; the profile across y is unchanged. The bath is a periodic bump
% (deep plateau | ramp | shallow plateau | ramp), x = 0 in the middle of the
% deep plateau; it sets the wave-grid length bp_grid.Lx and replaces Uc_mms.
% [] = flat bath. The strobed model's experimental geometry:
% depth = struct('Q_mm3s',566,'h_deep_mm',30,'h_shallow_mm',10, ...
%                'deep_mm',47.515,'ramp_mm',99,'shallow_mm',20);
depth = [];
alpha_air = 1;             % air flow = alpha_air*u_f (PDF eq. 20), droplet only
%
% Compression rate in the contact force (Walker_Flow_Model_Derivation.pdf, eq. 7):
% true:  dh/dtau along the drop, d_tau h + xdot.grad(h) (needed with flow)
% false: d_tau h at a fixed point, as in the original Primkulov code
hdot_along_drop = true;
%
%******************************************
% Wave model
wave_model = 'bandpass';   % 'old':      Primkulov kernel (waves_old/)
                           % 'bandpass': Faraday band-pass envelope on a grid (waves_bandpass/),
                           %             at Gamma/Gamma_F,bp = ratio with nu_e = 0.8*nu (bandpass_params.m)
bp_grid   = struct('Lx',40,'w',10,'dx',1/8,'dy',1/8,'dt',1/20); % periodic box Lx x 4w [lambda_F], wave step [T_F]
%
%******************************************
% dimensionless parameters: lengths in Faraday wavelengths,
% time in Faraday periods (see faraday_params.m)
faraday_params
lambda=2*pi/kf; % = 1
w_ch = w_ch_mm*1e-3/L;     % channel half-width [lambda_F] (5 mm = 1.0523 at 80 Hz)
%
% flow profile in Faraday units (lambda_F/T_F)
Uc = Uc_mms*1e-3*T/L;
SB = []; Sfun = @(x) 1 + 0*x;       % flow scale along x: 1 on a flat bath
if ~isempty(depth)                  % sloped bath: flow = Uc_ref*g(y)*S(x)
    SB = sloped_bath(depth, w_ch, L, T);
    Uc = SB.Uc_ref; Sfun = SB.S; bp_grid.Lx = SB.Lx;
    fprintf('Sloped bath: Q = %g mm^3/s, U_c = %.2f to %.2f mm/s (mean %.2f), Lx = %.2f lambda_F\n', ...
            depth.Q_mm3s, SB.Uc_min*L/T*1e3, SB.Uc_max*L/T*1e3, Uc*L/T*1e3, SB.Lx);
end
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
        fprintf('Band-pass waves: Gamma_F,bp = %.3f g (drop: Gammaf = %.3f g), Gamma_bp = %.3f g, kC/kF = %.4f\n', ...
                Gammaf_bp, Gammaf, Gamma_bp, kC/kf);
        fprintf('  mu_C = %.4g /T_F (Me_bp = %.1f; old-model Me = %.1f), mu''''_C = %.4g lambda_F^2/T_F\n', ...
                muC, Me_bp, Me, mupp);
    case 'old'
        if Uc ~= 0 || strcmp(flow_profile,'channel')
            warning('The old wave model has no flow advection or walls: the flow acts on the droplet drag only, not on the waves.');
        end
    otherwise
        error('wave_model must be ''old'' or ''bandpass''');
end
%
Nbounces=10*round(Me);
%
main_ode

plot_stuff

[m,n] = find_mode(zcont,Omega,tcont,tpvec)

% calc_wave_pot

song=load('chirp');
soundsc(song.y);

toc