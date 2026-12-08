function [tcont,xcont]=main_function
%
%******************************************
% parameters
rho_o=949; rho_a=1.2;
sigma=20.6e-3; g=9.81;
mu_a=1.84e-5; mu_o=0.019;
freq=80;
% R=.4e-3;
R=(.95/2/pi/freq*sqrt(sigma/rho_o))^(2/3);
omega_d=sqrt(sigma/(rho_o*R^3));
%
%******************************************
% dimensionless parameters
D=0.48; C=0.59; % D=0.48; C=0.59;
Ch=0.17; Oha=mu_a/sqrt(sigma*rho_o*R);
Gammaf=4.228; % Gammaf=4.228;
%
Oh=mu_o/sqrt(sigma*rho_o*R); Bo=rho_o*g*R^2/sigma;
Omega=2*pi*freq/omega_d;
[kf] = funct_dispersion(Bo,Omega);
a=a_calculator(Oh,kf,Bo); m = effective_viscosity_multiplier(a); Ohe=Oh*m;
kc=kf*(1-(Ohe*Omega*kf/(3*kf^2+Bo))^2);
taud=1/(Ohe*kc^2); tauf=4*pi/Omega;
%
Gamma=0.99*Gammaf; Me=taud/(tauf*(1-Gamma/Gammaf));
epsilon=(kf*Omega*Ohe)/(3*kf^2+Bo); xi=sqrt(2*epsilon^2/(kf^2*Ohe*tauf*Me*(1+2*epsilon^2)));
beta1=Ohe/(2*epsilon^2)*(1+2*epsilon^2);
%
Nbounces=3*round(Me);
%
main_ode

end