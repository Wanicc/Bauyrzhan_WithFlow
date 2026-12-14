close all; clear; clc;
addpath(genpath(fullfile(fileparts(mfilename('fullpath')),'..'))); % model folders (core, waves_*, analysis)

load('data_walker_up.mat')

figure('Position',[10 10 1100 400])
subplot(2,3,1)
plot(tcont./tauf,zcont,'r-'); hold on
plot(tcont./tauf,zb,'b-');
% plot(t.*Omega./(2*pi),Fn);
% plot(t.*Omega./(2*pi),h_funct(t),'k-');
plot(tpvec./tauf,zpvec,'bo');
xlim([max(t)./tauf-5 max(t)./tauf])
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$z$','Interpreter','latex')
ylim([-1 2])

subplot(2,3,2)
plot(tcont./tauf,ucont)
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$U$','Interpreter','latex')
xlim([0 500])

subplot(2,3,3)
inds_strobe=find(islocalmin(mod(tcont./tauf-4.41,1)));
plot_wavefield(tcont(inds_strobe(end)),xcont(inds_strobe(end)),ycont(inds_strobe(end)),param)
view(2)
axis equal tight off
grid off
xlabel('$x$','Interpreter','latex')
ylabel('$y$','Interpreter','latex')
colorbar; clim([-0.15 0.15]);
colormap(redblue)
box on

subplot(2,3,5)
yyaxis left
plot(t_vec./tauf,Phi_vec,'.'); hold on
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$\Phi_F$','Interpreter','latex')
ylim([0 2*pi])
yticks([0 pi 2*pi])
yticklabels({'0','\pi','2\pi'})
xlim([0 500])
yline(pi/2,'r')
yline(3*pi/2,'r')

subplot(2,3,4)
plot(tcont./tauf,ucont)
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$U$','Interpreter','latex')
xlim([168 200])

%----------------------------------------------------------
load('data_walker_down.mat')

subplot(2,3,5)
yyaxis right
plot(t_vec./tauf,Phi_vec,'.'); hold on
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$\Phi_F$','Interpreter','latex')
ylim([0 2*pi])
yticks([0 pi 2*pi])
yticklabels({'0','\pi','2\pi'})
xlim([0 500])
yline(pi/2,'r')
yline(3*pi/2,'r')

subplot(2,3,6)
inds_strobe=find(islocalmin(mod(tcont./tauf-4.41,1)));
plot_wavefield(tcont(inds_strobe(end)),xcont(inds_strobe(end)),ycont(inds_strobe(end)),param)
view(2)
axis equal tight off
grid off
xlabel('$x$','Interpreter','latex')
ylabel('$y$','Interpreter','latex')
colorbar; clim([-0.15 0.15]);
colormap(redblue)
box on
