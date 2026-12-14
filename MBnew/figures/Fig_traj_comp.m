close all; clear; clc;
addpath(genpath(fullfile(fileparts(mfilename('fullpath')),'..'))); % model folders (core, waves_*, analysis)

figure(2301)
clf

load("data_55.mat")
subplot(3,6,1)
%***********************************
zb=-Gamma*Bo/(Omega^2)*sin(Omega*tcont);
plot(tcont./tauf,zcont,'r-'); hold on
plot(tcont./tauf,zb,'b-');
xlabel('${\tau}/{\tau_F}$','Interpreter','latex')
ylabel('$z$','Interpreter','latex')
xlim([max(tcont)./tauf-5 max(t)./tauf])
ylim([-1 2])
%***********************************
subplot(3,6,7)
plot(t_vec./tauf,Phi_vec,'.')
xlabel('${\tau}/{\tau_F}$','Interpreter','latex')
ylabel('$\Phi_F$','Interpreter','latex')
ylim([0 2*pi])
xlim([max(tcont)./tauf-50 max(t)./tauf])
yticks([0 pi 2*pi])
yticklabels({'0','\pi','2\pi'})
%***********************************
subplot(3,6,13)
histogram(Phi_vec(end-250:end),0:0.05*pi:2*pi,'Normalization','probability')
xlabel('$\Phi_F$','Interpreter','latex')
ylabel('$\rho(\Phi_F)$','Interpreter','latex')
ylim([0 1])
xticks([0 pi 2*pi])
xticklabels({'0','\pi','2\pi'})
%***********************************

load("data_65.mat")
subplot(3,6,2)
%***********************************
zb=-Gamma*Bo/(Omega^2)*sin(Omega*tcont);
plot(tcont./tauf,zcont,'r-'); hold on
plot(tcont./tauf,zb,'b-');
xlabel('${\tau}/{\tau_F}$','Interpreter','latex')
ylabel('$z$','Interpreter','latex')
xlim([max(tcont)./tauf-5 max(t)./tauf])
ylim([-1 2])
%***********************************
subplot(3,6,8)
plot(t_vec./tauf,Phi_vec,'.')
xlabel('${\tau}/{\tau_F}$','Interpreter','latex')
ylabel('$\Phi_F$','Interpreter','latex')
ylim([0 2*pi])
xlim([max(tcont)./tauf-50 max(t)./tauf])
yticks([0 pi 2*pi])
yticklabels({'0','\pi','2\pi'})
%***********************************
subplot(3,6,14)
histogram(Phi_vec(end-250:end),0:0.05*pi:2*pi,'Normalization','probability')
xlabel('$\Phi_F$','Interpreter','latex')
ylabel('$\rho(\Phi_F)$','Interpreter','latex')
ylim([0 1])
xticks([0 pi 2*pi])
xticklabels({'0','\pi','2\pi'})
%***********************************

load("data_85.mat")
subplot(3,6,3)
%***********************************
zb=-Gamma*Bo/(Omega^2)*sin(Omega*tcont);
plot(tcont./tauf,zcont,'r-'); hold on
plot(tcont./tauf,zb,'b-');
xlabel('${\tau}/{\tau_F}$','Interpreter','latex')
ylabel('$z$','Interpreter','latex')
xlim([max(tcont)./tauf-5 max(t)./tauf])
ylim([-1 2])
%***********************************
subplot(3,6,9)
plot(t_vec./tauf,Phi_vec,'.')
xlabel('${\tau}/{\tau_F}$','Interpreter','latex')
ylabel('$\Phi_F$','Interpreter','latex')
ylim([0 2*pi])
xlim([max(tcont)./tauf-50 max(t)./tauf])
yticks([0 pi 2*pi])
yticklabels({'0','\pi','2\pi'})
%***********************************
subplot(3,6,15)
histogram(Phi_vec(end-250:end),0:0.05*pi:2*pi,'Normalization','probability')
xlabel('$\Phi_F$','Interpreter','latex')
ylabel('$\rho(\Phi_F)$','Interpreter','latex')
ylim([0 1])
xticks([0 pi 2*pi])
xticklabels({'0','\pi','2\pi'})
%***********************************

load("data_88.mat")
subplot(3,6,4)
%***********************************
zb=-Gamma*Bo/(Omega^2)*sin(Omega*tcont);
plot(tcont./tauf,zcont,'r-'); hold on
plot(tcont./tauf,zb,'b-');
xlabel('${\tau}/{\tau_F}$','Interpreter','latex')
ylabel('$z$','Interpreter','latex')
xlim([max(tcont)./tauf-5 max(t)./tauf])
ylim([-1 2])
%***********************************
subplot(3,6,10)
plot(t_vec./tauf,Phi_vec,'.')
xlabel('${\tau}/{\tau_F}$','Interpreter','latex')
ylabel('$\Phi_F$','Interpreter','latex')
ylim([0 2*pi])
xlim([max(tcont)./tauf-50 max(t)./tauf])
yticks([0 pi 2*pi])
yticklabels({'0','\pi','2\pi'})
%***********************************
subplot(3,6,16)
histogram(Phi_vec(end-250:end),0:0.05*pi:2*pi,'Normalization','probability')
xlabel('$\Phi_F$','Interpreter','latex')
ylabel('$\rho(\Phi_F)$','Interpreter','latex')
ylim([0 1])
xticks([0 pi 2*pi])
xticklabels({'0','\pi','2\pi'})
%***********************************

load("data_93.mat")
subplot(3,6,5)
%***********************************
zb=-Gamma*Bo/(Omega^2)*sin(Omega*tcont);
plot(tcont./tauf,zcont,'r-'); hold on
plot(tcont./tauf,zb,'b-');
xlabel('${\tau}/{\tau_F}$','Interpreter','latex')
ylabel('$z$','Interpreter','latex')
xlim([max(tcont)./tauf-5 max(t)./tauf])
ylim([-1 2])
%***********************************
subplot(3,6,11)
plot(t_vec./tauf,Phi_vec,'.')
xlabel('${\tau}/{\tau_F}$','Interpreter','latex')
ylabel('$\Phi_F$','Interpreter','latex')
ylim([0 2*pi])
xlim([max(tcont)./tauf-50 max(t)./tauf])
yticks([0 pi 2*pi])
yticklabels({'0','\pi','2\pi'})
%***********************************
subplot(3,6,17)
histogram(Phi_vec(end-250:end),0:0.05*pi:2*pi,'Normalization','probability')
xlabel('$\Phi_F$','Interpreter','latex')
ylabel('$\rho(\Phi_F)$','Interpreter','latex')
ylim([0 1])
xticks([0 pi 2*pi])
xticklabels({'0','\pi','2\pi'})
%***********************************

load("data_99.mat")
subplot(3,6,6)
%***********************************
zb=-Gamma*Bo/(Omega^2)*sin(Omega*tcont);
plot(tcont./tauf,zcont,'r-'); hold on
plot(tcont./tauf,zb,'b-');
xlabel('${\tau}/{\tau_F}$','Interpreter','latex')
ylabel('$z$','Interpreter','latex')
xlim([max(tcont)./tauf-5 max(t)./tauf])
ylim([-1 2])
%***********************************
subplot(3,6,12)
plot(t_vec./tauf,Phi_vec,'.')
xlabel('${\tau}/{\tau_F}$','Interpreter','latex')
ylabel('$\Phi_F$','Interpreter','latex')
ylim([0 2*pi])
xlim([max(tcont)./tauf-50 max(t)./tauf])
yticks([0 pi 2*pi])
yticklabels({'0','\pi','2\pi'})
%***********************************
subplot(3,6,18)
histogram(Phi_vec(end-250:end),0:0.05*pi:2*pi,'Normalization','probability')
xlabel('$\Phi_F$','Interpreter','latex')
ylabel('$\rho(\Phi_F)$','Interpreter','latex')
ylim([0 1])
xticks([0 pi 2*pi])
xticklabels({'0','\pi','2\pi'})
%***********************************