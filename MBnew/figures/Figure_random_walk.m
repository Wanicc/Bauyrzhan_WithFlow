close all; clear; clc;
addpath(genpath(fullfile(fileparts(mfilename('fullpath')),'..'))); % model folders (core, waves_*, analysis)
tic

%%
% N = 18*20;

% traj=cell(N,1);
% for i=1:N
%     [tdless,xdless]=main_function;
%     traj{i}=[tdless,xdless];
% end

%%

figure(10081)
clf
%********************************************************************
% load('dataswaying.mat')
set(gcf, 'PaperUnits', 'inches','PaperSize',[8 2],'Position',[300 0 800 200]);
subplot(1,2,1)
% plot(tcont./tauf,xcont,'LineWidth',1)

load('data_random_walk.mat');
lambda=2*pi/kf;

data_x=zeros(803000,N);
for i=1:N
    temp=traj{i};
    if i==360
        plot(temp(:,1)./tauf,temp(:,2)./lambda,'k','LineWidth',1.5); hold on
    else
        plot(temp(:,1)./tauf,temp(:,2)./lambda); hold on
    end
    data_x(:,i)=temp(1:803000,2)./lambda;
end
data_time=temp(1:803000,1)./tauf;
ylabel('$x_p/\lambda_F$','Interpreter','latex')
xlabel('$\tau/\tau_f$','Interpreter','latex')
% xlabel('$\tau/\tau_f$','Interpreter','latex')
% ylabel('$x_p$','Interpreter','latex')
axis tight

subplot(1,2,2)
% histogram(data_x(end,:),30,'Normalization','probability');
ms=(mean(data_x.^2,2));
plot((data_time),ms,'.'); hold on;
xfit=0:max((data_time));
p=polyfit((data_time),ms,1);
plot(xfit,polyval(p,xfit),'LineWidth',1); hold off
ylabel('$\langle x_p^2/\lambda_F^2 \rangle$','Interpreter','latex')
xlabel('$\tau/\tau_f$','Interpreter','latex')

% %% 
% % calculate autocorrelation
% 
% timeser=temp(:,2);
% 
% [acf,lags] = autocorr(timeser,NumLags=round(length(timeser)/20));
% 
% figure(1)
% clf
% plot(lags,acf); hold on
% yline(bounds(1),'r-'); yline(bounds(2),'r-'); 

% %%
% %********************************************************************
% load('intermittent_experiment.mat')
% % v = VideoReader('intermittent_walk.mp4');
% % im = read(v,v.NumFrames);
% % theta = 2; % to rotate 90 counterclockwise
% % im = imrotate(im,theta);
% 
% % Rot = [cosd(theta) -sind(theta); sind(theta) cosd(theta)];
% % xy=xy*Rot;
% px_to_mm=60/sqrt((896-346)^2+(299-287)^2);
% 
% x=(xy(:,1)-xy(1,1)).*px_to_mm;
% y=(xy(:,2)-xy(1,2)).*px_to_mm;%+37;
% u=sqrt(diff(x).^2+diff(y).^2)./(1/40);
% 
% figure(10081)
% subplot(1,3,1)
% % imshow(im); hold on;
% scatter(x(2:end),y(2:end),15,u(1:end),'filled')
% xlabel('$x (mm)$','Interpreter','latex')
% ylabel('$y (mm)$','Interpreter','latex')
% % axis equal
% xlim([-5 25])
% ylim([-15 10])
% colormap(redblue)
% box on
% % colorbar