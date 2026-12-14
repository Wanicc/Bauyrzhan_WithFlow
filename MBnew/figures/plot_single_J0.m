close all; clear; clc;
addpath(genpath(fullfile(fileparts(mfilename('fullpath')),'..'))); % model folders (core, waves_*, analysis)
tic
%
%******************************************
% parameters
rho_o=949; rho_a=1.2;
sigma=20.6e-3; g=9.81;
mu_a=1.84e-5; mu_o=0.019;
freq=80;
%R=.47e-3;
R=(.8/2/pi/freq*sqrt(sigma/rho_o))^(2/3);
omega_d=sqrt(sigma/(rho_o*R^3));
%
%******************************************
% dimensionless parameters
D=0.48; C=0.59; % D=0.48; C=0.59;
Ch=0.3; Cd=6*pi*mu_a*R/(omega_d*4/3*pi*R^3*rho_o);
Gammaf=4.228;
%
Oh=mu_o/sqrt(sigma*rho_o*R); Bo=rho_o*g*R^2/sigma;
Omega=2*pi*freq/omega_d;
[kf] = funct_dispersion(Bo,Omega);
a=a_calculator(Oh,kf,Bo); m = effective_viscosity_multiplier(a); Oh=Oh*m;
kc=kf*(1-(Oh*Omega*kf/(3*kf^2+Bo))^2);
taud=1/(Oh*kc^2); tauf=4*pi/Omega;
%
Gamma=4.1; Me=taud/(tauf*(1-Gamma/Gammaf));
epsilon=(kf*Omega*Oh)/(3*kf^2+Bo); xi=sqrt(2*epsilon^2/(kf^2*Oh*tauf*Me*(1+2*epsilon^2)));
beta1=Oh/(2*epsilon^2)*(1+2*epsilon^2);
%
Nbounces=100;
%
for t0=linspace(0,tauf/2,5)
% t0=0.1*tauf/2;
    t=linspace(0,5*tauf,10000);
    Fn=10*gaussmf(t,[.1 t0]);
    
    figure('Position', [10 10 500 200])
    yyaxis left
    plot(t./tauf,Fn); hold on
    xlabel('\tau/\tau_F')
    ylabel('Fn')
    xlim([0 2])
    
    yyaxis right
    x=linspace(-15/kf,15/kf,100);
    An=4/3*sqrt(2*pi*Oh)*kf^3/(3*kf^2+Bo)*(trapz(t,-Fn.*sin(Omega*(t/2))));
    h=An.*cos(Omega.*(t)./2).*exp(-(t-t0)./(Me*tauf))./sqrt(t-t0).*heaviside(t-t0);
    
    Ana=4*kc^2/(3*Omega)*sqrt(pi/beta1)*trapz(t,-Fn.*sin(Omega*(t/2)));
    ha=Ana.*cos(Omega.*(t)./2).*exp(-(t-t0)./(Me*tauf))./sqrt(t-t0).*heaviside(t-t0)./exp(1./(16*epsilon^2*kf^2*beta1*(t-t0)));

    % plot(t./tauf,h); hold on
    plot(t./tauf,h,'-'); hold on
    ylim([-.5 .5])
    xlabel('\tau/\tau_F')
    ylabel('h(0,t)')
    xlim([0 2])

    title(['\tau_0/\tau_F = ' num2str(t0./tauf)])
end



song=load('chirp');
soundsc(song.y);

toc