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
R=.38e-3;
% R=(.8/2/pi/freq*sqrt(sigma/rho_o))^(2/3);
%
%******************************************
% drop model constants (Molacek & Bush; defined with R and omega_d)
D=0.41; C=0.6; % D=0.48; C=0.59;
Ch=0.17; % Ch=0.3;
Gammaf=4.228;
%
[GammaM,Y] = meshgrid(linspace(0.4,4.225,20),linspace(0.1,1.2,10));
data_Phi=[]; data_U=[];
for Gamma=Gamma_vec
    faraday_params % Faraday-unit parameters for this Gamma
    %
    Nbounces=100;
    %
    main_ode
    %
    % plot_stuff
    %
    ltemp=round(length(Phi_vec)/10);
    data_Phi=[data_Phi;Gamma*ones(ltemp+1,1),Phi_vec(end-ltemp:end)];
    ltemp=round(length(Ucont)/10);
    data_U=[data_U;Gamma,mean(Ucont(end-ltemp:end)),std(Ucont(end-ltemp:end))];
end

figure(1)
clf
%
colororder({'r','b'})
% yyaxis left
plot(data_Phi(:,1),data_Phi(:,2)./pi,'r.','MarkerSize',12)
xlim([0.4 4.5]);ylim([0.1 1.2])
hold on
I = flipud(imread('MB1_fig12.png')); 
hfig = image(xlim,ylim,I); 
uistack(hfig,'bottom')
xlabel('\Gamma')
ylabel('\Phi/\pi')
%
% yyaxis right
% errorbar(data_U(:,1),data_U(:,2),data_U(:,3),'b.-','LineWidth',1.5,'MarkerSize',12)
% xlabel('\Gamma')
% ylabel('U')
% xlim([0 4.5]);


% figure(2)
% clf
% %
% errorbar(data_U(:,1)./Gammaf,data_U(:,2).*(L/T*1e3),data_U(:,3).*(L/T*1e3),'r.-','LineWidth',1.5,'MarkerSize',12)
% xlim([0.75 1]);
% ylim([0 max(data_U(:,2).*(L/T*1e3))])
% hold on
% I = flipud(imread('MB_speed.png')); 
% hfig = image(xlim,[0 15],I); 
% uistack(hfig,'bottom')
% xlabel('\Gamma/\Gamma_F')
% ylabel('U(mm/s)')


song=load('chirp');
soundsc(song.y);

toc