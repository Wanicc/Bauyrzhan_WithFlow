close all; clear; clc;
addpath(genpath(fullfile(fileparts(mfilename('fullpath')),'..'))); % model folders (core, waves_*, analysis)

load('data_exp_speed.mat');

Gammaf=3.5;

figure(2301)
clf
subplot(2,1,2)
% histogram2(data_Phi(:,1)./Gammaf,data_Phi(:,2),[100 30],'FaceColor','flat','EdgeColor','none');
% view(2)
% colorbar
plot(data_Phi(:,1)./Gammaf,data_Phi(:,2),'.')
ylim([0 2*pi])
ylabel('$\Phi$','Interpreter','latex')
yticks([0 pi/2 pi 3*pi/2 2*pi])
yticklabels({'0','\pi/2','\pi','3\pi/2','2\pi'})
xlabel('$\Gamma/\Gamma_F$','Interpreter','latex')

subplot(2,1,1)
errorbar(data_U(:,1)./Gammaf,data_U(:,2),data_U(:,3),'.-')
hold on
plot(expU(:,1)./Gammaf,expU(:,2),'ro','MarkerFaceColor','r');
ylabel('$U$','Interpreter','latex')
