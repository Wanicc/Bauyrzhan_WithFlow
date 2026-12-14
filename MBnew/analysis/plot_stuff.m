tp=t(end);
temp=A(2:end).*exp(-(tp-tpvec(2:end))/(Me*tauf))./sqrt(tp-tpvec(2:end)).*heaviside(tp-tpvec(2:end));

%***********************************
% Plot things
zb=-Gamma*G/(Omega^2)*sin(Omega*tcont);

% tempinds=find(tcont*Omega./(2*pi)>(max(t)*Omega./(2*pi)-100));
% pdrop = seqperiod(zcont(tempinds),0.01*(max(zcont(tempinds))-min(zcont(tempinds))));
% m=round((tcont(tempinds(1)+pdrop)-tcont(tempinds(1)))/(tauf/2))
% n=length(find(tpvec>tcont(tempinds(1))&tpvec<tcont(tempinds(1)+pdrop)))
% inds=tempinds(1):(tempinds(1)+pdrop);

figure(1)
clf
subplot(2,4,1)
% plot(tcont(inds).*Omega./(2*pi),zcont(inds),'r-'); hold on
% plot(tcont(inds).*Omega./(2*pi),zb(inds),'b-');
plot(tcont./tauf,zcont,'r-'); hold on
plot(tcont./tauf,zb,'b-');
% plot(t.*Omega./(2*pi),Fn);
% plot(t.*Omega./(2*pi),h_funct(t),'k-');
plot(tpvec./tauf,zpvec,'bo');
xlim([max(t)./tauf-5 max(t)./tauf])
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$z/\lambda_F$','Interpreter','latex')
ylim([-1 2]*Rd)

% subplot(2,4,2)
% % plot(xcont,ycont,'k-','LineWidth',2); hold on
% cline(xcont,ycont,Ucont); hold on
% axis equal
% xlabel('$x/R$','Interpreter','latex')
% ylabel('$y/R$','Interpreter','latex')

subplot(2,4,2)
histogram(Phi_vec,50,'Normalization','probability')
xlabel('$\Phi_F$','Interpreter','latex');
ylabel('$p(\Phi_f)$','Interpreter','latex');


subplot(2,4,3)
% plot(tcont./tauf,Ucont)
plot(tcont./tauf,ucont.*L./T*1e3)
if exist('Ufun','var') % local surface flow speed at the drop
    hold on; plot(tcont./tauf,Ufun(ycont).*L./T*1e3,'k--'); hold off
end
% xlim([tmax./tauf-50 tmax./tauf])
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$U$ (mm/s)','Interpreter','latex')

% subplot(2,4,4)
% inds_strobe=find(islocalmin(mod(tcont./tauf-1.401/2,1)));
% plot_wavefield(tcont(inds_strobe(end)),xcont(inds_strobe(end)),ycont(inds_strobe(end)),param)
% view(2)
% axis equal tight
% grid off
% xlabel('$x$','Interpreter','latex')
% ylabel('$y$','Interpreter','latex')
% colorbar; clim([-0.05 0.05]);

subplot(2,4,5)
if exist('wave_model','var') && strcmp(wave_model,'bandpass')
    % band-pass memory decay (no 1/sqrt(age) factor on the source amplitude)
    temp=A(2:end).*exp(-(tp-tpvec(2:end))/(Me_bp*tauf)).*(tpvec(2:end)>0);
    plot(temp)
    ylabel('$A_n e^{-\frac{\tau-\tau_n}{\tau_F M_e}}$ (band-pass)','Interpreter','latex')
else
    plot(temp)
    ylabel('$A_n e^{-\frac{\tau-\tau_n}{\tau_F M_e}}/\sqrt{\tau-\tau_n}$','Interpreter','latex')
end
xlabel('$n$','Interpreter','latex')

subplot(2,4,6)
inds_strobe=find(islocalmin(mod(tcont./tauf-1.401/2,1)));
plot_wavefield(tcont(inds_strobe(end)),xcont(inds_strobe(end)),ycont(inds_strobe(end)),param)
view(2)
axis equal tight
grid off
xlabel('$x/\lambda_F$','Interpreter','latex')
ylabel('$y/\lambda_F$','Interpreter','latex')
colorbar; % clim([-0.05 0.05]);

subplot(2,4,7)
plot(tcont./tauf,Fnvec)
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$F_N$','Interpreter','latex')
xlim([max(t)./tauf-5 max(t)./tauf])

subplot(2,4,8)
plot(t_vec./tauf,Phi_vec,'.')
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$\Phi_F$','Interpreter','latex')
ylim([0 2*pi])
yticks([0 pi 2*pi])
yticklabels({'0','\pi','2\pi'})


% locmax = islocalmax(xcont);
% locmin = islocalmin(xcont);

% figure(3)
% clf
% subplot(1,2,1)
% plot(tcont.*Omega./(2*pi),xcont); hold on
% plot(tcont(locmax).*Omega./(2*pi),xcont(locmax),'ro');
% plot(tcont(locmin).*Omega./(2*pi),xcont(locmin),'ro');
% xlabel('t')
% ylabel('x')
% subplot(1,2,2)
% plot(tcont.*Omega./(2*pi),ycont)
% xlabel('t')
% ylabel('y')
% 
% wait_time = tcont(locmax).*Omega./(2*pi);
% wait_time = [wait_time; tcont(locmin).*Omega./(2*pi);];
% wait_time = sort(wait_time);
% wait_time = diff(wait_time);

% figure(4)
% clf
% subplot(2,2,1)
% [N,edges] = histcounts(Ucont,200,'Normalization','probability');
% centers=(edges(1:end-1)+edges(2:end))/2;
% loglog(centers,N,'.')
% xlabel('U')
% 
% subplot(2,2,2)
% [N,edges] = histcounts(wait_time,50,'Normalization','probability');
% centers=(edges(1:end-1)+edges(2:end))/2;
% loglog(centers,N,'.')
% xlabel('2\tau/\tau_f')
% 
% subplot(2,2,3)
% pspectrum(Ucont,tcont)
% 
% subplot(2,2,4)
% pspectrum(Ucont,tcont)