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
% drop velocity, flow at the drop and the mean walking speed. The mean is
% taken over the last 200 T_F (as in tests/common/run_case), or over the
% second half of a shorter run.
mms = L/T*1e3;                                   % lambda_F/T_F -> mm/s
[tu_s,iu_s] = unique(tcont); xu_s = xcont(iu_s); yu_s = ycont(iu_s);
t1_s = max(tu_s(end) - 200*tauf, tu_s(end)/2);
in_s = tu_s >= t1_s; tw_s = tu_s(in_s);
u_walk = (xu_s(find(in_s,1,'last')) - xu_s(find(in_s,1)))/(tw_s(end) - tw_s(1))*mms;
hs = plot(tcont./tauf,ucont.*mms,'Color',[0 0.447 0.741]); hold on
lab_s = {'drop $\dot x_p$'};
if exist('Ufun','var') % local surface flow speed at the drop
    if ~exist('Sfun','var'), Sfun = @(x) 1 + 0*x; end % flow scale along a sloped bath
    U_drop = trapz(tw_s, Sfun(xu_s(in_s)).*Ufun(yu_s(in_s)))/(tw_s(end) - tw_s(1))*mms;
    hs(end+1) = plot(tcont./tauf,Sfun(xcont).*Ufun(ycont).*mms,'k--','LineWidth',1.2);
    lab_s{end+1} = sprintf('flow at drop $U(x_p,y_p)$, mean %.2f mm/s', U_drop);
else
    U_drop = 0;
end
hs(end+1) = plot([t1_s tu_s(end)]./tauf, [u_walk u_walk],'r-','LineWidth',2);
lab_s{end+1} = sprintf('mean walking speed (lab) %.2f mm/s', u_walk);
hold off
legend(hs, lab_s, 'Interpreter','latex','Location','best','FontSize',7)
title(sprintf('relative to the flow: %.2f mm/s', u_walk - U_drop),'FontWeight','normal','FontSize',9)
% xlim([tmax./tauf-50 tmax./tauf])
xlabel('$\tau/\tau_F$','Interpreter','latex')
ylabel('$U$ (mm/s)','Interpreter','latex')

if exist('SB','var') && ~isempty(SB) && numel(t_vec) > 2
    % sloped bath: speed per bounce against the position along the bump
    subplot(2,4,4)
    mms = L/T*1e3;
    [tu4,iu4] = unique(tcont);
    xi4 = interp1(tu4, xcont(iu4), t_vec);       % drop position at each impact
    yi4 = interp1(tu4, ycont(iu4), t_vec);
    ub4 = diff(xi4)./diff(t_vec)*mms;            % lab speed, averaged per bounce
    xm4 = mod((xi4(1:end-1) + xi4(2:end))/2, SB.Lx);
    xs4 = linspace(0, SB.Lx, 1001);
    yyaxis left
    plot(xm4, ub4, '.', 'MarkerSize', 4); hold on
    plot(xs4, Sfun(xs4).*Ufun(mean(yi4))*mms, 'k--', 'LineWidth', 1.2);
    hold off
    ylabel('$U$ (mm/s)','Interpreter','latex')
    yyaxis right
    plot(xs4, SB.h_mm(xs4), '-', 'LineWidth', 1);
    ylabel('depth $h$ (mm)','Interpreter','latex')
    ylim([0 1.5*max(SB.h_mm(xs4))])
    xlim([0 SB.Lx])
    legend({'drop, per bounce (lab)','flow at drop','depth'},'Location','best','FontSize',7)
    title(sprintf('sloped bath, Q = %g mm^3/s', SB.depth.Q_mm3s),'FontWeight','normal','FontSize',9)
    xlabel('$x/\lambda_F$ (mod $L_x$)','Interpreter','latex')
end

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
% in a channel: the whole wave domain, walls and beaches (sponge) marked
chan_s = exist('Wfield','var') && isfield(Wfield,'walls') && Wfield.walls;
if chan_s, ylim_s = [-Wfield.wd, Wfield.wd]; else, ylim_s = []; end
[Xs,~,Hs] = plot_wavefield(tcont(inds_strobe(end)),xcont(inds_strobe(end)),ycont(inds_strobe(end)),param,ylim_s);
view(2)
axis equal tight
grid off
if chan_s
    hold on
    zt = max(abs(Hs(:)))*1.1 + eps;              % draw above the surface
    xe = [min(Xs(:)) max(Xs(:))];
    if Wfield.wd > Wfield.w                      % beaches between |y| = w and wd
        for sg = [-1 1]
            yb = sg*[Wfield.w Wfield.wd];
            patch(xe([1 2 2 1]), yb([1 1 2 2]), zt*[1 1 1 1], [0.5 0.5 0.5], ...
                  'FaceAlpha',0.35,'EdgeColor','none');
            text(mean(xe), mean(yb), zt, 'beach','HorizontalAlignment','center', ...
                 'FontSize',8,'Color',[0.15 0.15 0.15]);
        end
        plot3(xe,  Wfield.w*[1 1], zt*[1 1],'k--', xe, -Wfield.w*[1 1], zt*[1 1],'k--');
    end
    plot3(xe,  Wfield.wd*[1 1], zt*[1 1],'k-','LineWidth',1.5);   % reflecting walls
    plot3(xe, -Wfield.wd*[1 1], zt*[1 1],'k-','LineWidth',1.5);
    hold off
end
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