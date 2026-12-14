close all; clear; clc;
addpath(genpath(fullfile(fileparts(mfilename('fullpath')),'..'))); % model folders (core, waves_*, analysis)

load('data_intermittent.mat')

figure('Position',[10 10 600 400])
subplot(2,2,1)
plot(tcont./tauf,zcont,'r-'); hold on
plot(tcont./tauf,zb,'b-');
% plot(t.*Omega./(2*pi),Fn);
% plot(t.*Omega./(2*pi),h_funct(t),'k-');
plot(tpvec./tauf,zpvec,'bo');
xlim([max(t)./tauf-5 max(t)./tauf])
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$z$','Interpreter','latex')
ylim([-1 2])

subplot(2,2,2)
plot(tcont./tauf,ucont)
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$U$','Interpreter','latex')
% xlim([0 500])

subplot(2,2,3)
plot(t_vec./tauf,Phi_vec,'.'); hold on
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$\Phi_F$','Interpreter','latex')
ylim([0 2*pi])
yticks([0 pi 2*pi])
yticklabels({'0','\pi','2\pi'})
% xlim([0 500])
yline(pi/2,'r')
yline(3*pi/2,'r')

subplot(2,2,4)
histogram(Phi_vec,50,'Normalization','probability')
xlabel('$\Phi_F$','Interpreter','latex');
ylabel('$p(\Phi_f)$','Interpreter','latex');
set(gca,'XTick',[0 pi/2 pi 3*pi/2 2*pi],'XTickLabel',{0,'\pi/2','\pi','3\pi/2','2\pi'})
xlim([0 2*pi])