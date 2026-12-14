close all; clear; clc;
addpath(genpath(fullfile(fileparts(mfilename('fullpath')),'..'))); % model folders (core, waves_*, analysis)

figure(102)
clf

load("data_mixed_coupled.mat")

lambda=2*pi/kf;

subplot(2,2,1)
% plot(xcont./lambda,zcont,'r-'); hold on
plot(tcont./tauf,zcont,'r-'); hold on
plot(tcont./tauf,zb,'b-');
plot(tpvec./tauf,zpvec,'bo');
xlim([max(t)./tauf-5 max(t)./tauf])
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$z$','Interpreter','latex')
ylim([-1 2])

%***********************************
% pre-process data
x_vec=zeros(size(t_vec)); y_vec=zeros(size(t_vec)); U_vec=zeros(size(t_vec));
for i=1:length(t_vec)
    ind=find(abs(tcont-t_vec(i))==min(abs(tcont-t_vec(i))));
    x_vec(i)=xcont(ind(1)); y_vec(i)=ycont(ind(1)); U_vec(i)=Ucont(ind(1));
end
l_vec=[0;sqrt(diff(x_vec).^2+diff(y_vec).^2)];
lcont=[0;sqrt(diff(xcont).^2+diff(ycont).^2)];
lambda=2*pi/kf;
%***********************************
subplot(2,2,2)
yyaxis left
plot(tcont./tauf,ucont)
xlabel('${\tau}/{\tau_F}$','Interpreter','latex')
ylabel('$U$','Interpreter','latex')
xlim([950 1000])
ylim([-0.1 0])
%***********************************
yyaxis right
plot(t_vec./tauf,Phi_vec,'.')
xlabel('${\tau}/{\tau_F}$','Interpreter','latex')
ylabel('$\Phi_F$','Interpreter','latex')
ylim([0 2*pi])
xlim([950 1000])
yticks([0 pi 2*pi])
yticklabels({'0','\pi','2\pi'})
%***********************************

load("data_mixed_uncoupled.mat")
subplot(2,2,3)
plot(tcont./tauf,zcont,'r-'); hold on
plot(tcont./tauf,zb,'b-');
plot(tpvec./tauf,zpvec,'bo');
xlim([max(t)./tauf-5 max(t)./tauf])
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$z$','Interpreter','latex')
ylim([-1 2])
%***********************************
% pre-process data
x_vec=zeros(size(t_vec)); y_vec=zeros(size(t_vec)); U_vec=zeros(size(t_vec));
for i=1:length(t_vec)
    ind=find(abs(tcont-t_vec(i))==min(abs(tcont-t_vec(i))));
    x_vec(i)=xcont(ind(1)); y_vec(i)=ycont(ind(1)); U_vec(i)=Ucont(ind(1));
end
l_vec=[0;sqrt(diff(x_vec).^2+diff(y_vec).^2)];
lcont=[0;sqrt(diff(xcont).^2+diff(ycont).^2)];
lambda=2*pi/kf;
%***********************************
subplot(2,2,4)
yyaxis left
plot(tcont./tauf,ucont,'-')
xlabel('${\tau}/{\tau_F}$','Interpreter','latex')
ylabel('$U$','Interpreter','latex')
xlim([950 1000])
ylim([-0.05 0])
%***********************************
yyaxis right
plot(t_vec./tauf,Phi_vec,'.')
xlabel('${\tau}/{\tau_F}$','Interpreter','latex')
ylabel('$\Phi_F$','Interpreter','latex')
ylim([0 2*pi])
xlim([950 1000])
yticks([0 pi 2*pi])
yticklabels({'0','\pi','2\pi'})
%***********************************