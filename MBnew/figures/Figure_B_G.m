close all; clear; clc;
addpath(genpath(fullfile(fileparts(mfilename('fullpath')),'..'))); % model folders (core, waves_*, analysis)

load('data_intermittent.mat');
% load('data_walker_up.mat');

numpoints=40000;
tcont(1+numpoints:end)=[]; Fnvec(1+numpoints:end)=[];

figure(1)
subplot(2,2,1)
plot(tcont./tauf,Fnvec)
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$F_N$','Interpreter','latex')
xlim([max(tcont./tauf)-5 max(tcont./tauf)])

subplot(2,2,2)
plot(tcont./tauf,Fnvec.*cos(Omega/2.*tcont))
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$F_N \cos(\Omega\tau/2)$','Interpreter','latex')
xlim([max(tcont./tauf)-5 max(tcont./tauf)])

B=zeros(size(Fnvec));
G=zeros(size(Fnvec));

for i=2:length(B)
    B(i)=trapz(tcont(1:i),Ch.*Fnvec(1:i)+9/2*Oha);
    G(i)=trapz(tcont(1:i),Fnvec(1:i).*cos(Omega/2.*tcont(1:i)));
end

subplot(2,2,3)
plot(tcont./tauf,B)
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$B(\tau)$','Interpreter','latex')
% xlim([1995 2000])

subplot(2,2,4)
plot(tcont./tauf,G)
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$G(\tau)$','Interpreter','latex')
% xlim([1995 2000])


%--------------------------------------------
% Delta function approximation of Fn

Phi_vec(t_vec>tcont(end))=[]; t_vec(t_vec>tcont(end))=[]; 

Ba=zeros(size(Phi_vec)); Ga=zeros(size(Phi_vec));
temp=[0:length(Ba)-1]';
for i=2:length(Ba)
    Ba(i)=Ba(i-1)+(Ch*Bo).*(t_vec(i)-t_vec(i-1));
    Ga(i)=Ga(i-1)+(Bo.*cos(Phi_vec(i)).*(t_vec(i)-t_vec(i-1)));
    % Ba(i)=Ba(i-1)+(Ch*Bo).*t_vec(end)/length(t_vec);
    % Ga(i)=Ga(i-1)+(Bo.*cos(Phi_vec(i)).*t_vec(end)/length(t_vec));
end

subplot(2,2,3)
hold on
plot(t_vec./tauf,Ba+9/2*Oha.*(t_vec-t_vec(1)),'r-')


subplot(2,2,4)
hold on
plot(t_vec./tauf,Ga,'r-')