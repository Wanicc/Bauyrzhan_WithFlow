%******************************************
% initial conditions
tpvec=zeros(Nbounces,1); xpvec=zeros(Nbounces,1); ypvec=zeros(Nbounces,1);
zpvec=zeros(Nbounces,1); A=zeros(Nbounces,1);
% rng(1);
% z0 = one drop radius; u0 = same small kick as before (1e-3 R*omega_d), in Faraday units
x0 = 0; y0 = 0; z0 = Rd; t0=0;
u0 = (1e-3)*Rd*wT*(2*rand()-1); v0 = 0; w0 = 0;
%
% define time interval
tmin = 0; tmax = 600*tauf; dt=.005*tauf;
%
video_flag=false;
if video_flag
    vidRec = VideoWriter('strobed_video','MPEG-4');
    vidRec.FrameRate=18;
    open(vidRec);
end
%
exit_handle=0; i=0; tcont=[]; xcont=[]; ycont=[]; zcont=[]; Ucont=[]; S_vec=[]; t_vec=[]; Fnvec=[]; Phi_vec=[]; nrec=0;
ucont=[]; nrec=0; Fcont=[];
while exit_handle==0
    param={D_F,C_F,G,Omega,Gamma,Ch_F,Oha_F,Me,tauf,kf,...
    tpvec,xpvec,ypvec,A,zpvec,xi,beta1,epsilon,Rd};
    %
    i=i+1;
    %
    % Solve ODEs
    % AbsTol: the ode45 default (1e-6) in drop units, i.e. the same physical accuracy as before
    opts = odeset('Events', @(t,f) myEvent(t,f,param), 'RelTol',1e-10, 'AbsTol',1e-6*Rd*[1 wT 1 wT 1 wT]);
    [t,f] = ode45(@(t,f) funct_coupled(t,f,param),t0:dt:tmax,[z0,w0,x0,u0,y0,v0],opts);
    z=f(:,1); w=f(:,2); x=f(:,3); u=f(:,4); y=f(:,5); v=f(:,6);
    %
    Fn = eval_Fn(t,f,param);
    Fnvec=[Fnvec; Fn(2:end)];
    inds_time=find(Fn>0,1); tcontact=t(inds_time);
    %
    tcont=[tcont;t(2:end)]; xcont=[xcont;x(2:end)]; ycont=[ycont;y(2:end)]; zcont=[zcont;z(2:end)];
    ucont=[ucont;u(2:end)]; Ucont=[Ucont;sqrt(u(2:end).^2+v(2:end).^2)];
    %
    if sum(Fn)>0
        tpvec=[trapz(t,Fn.*t)/trapz(t,Fn);tpvec(1:end-1)];
        xpvec=[trapz(t,Fn.*x)/trapz(t,Fn);xpvec(1:end-1)];
        ypvec=[trapz(t,Fn.*y)/trapz(t,Fn);ypvec(1:end-1)];
        zpvec=[trapz(t,Fn.*z)/trapz(t,Fn);zpvec(1:end-1)];
        S_vec=[S_vec;trapz(t,Fn.*sin(Omega*t/2))/trapz(t,Fn)];
        Phi_vec=[Phi_vec;mod(trapz(t,Fn.*Omega.*t/2)/trapz(t,Fn),2*pi)];
        t_vec=[t_vec;trapz(t,Fn.*t)/trapz(t,Fn)];
        %
        An=Aprefac*(trapz(t,Fn.*sin(Omega*(t/2))));
        % (drop-unit version) An=4*kc^2/(3*Omega)*sqrt(pi/beta1)*(trapz(t,Fn.*sin(Omega*(t/2))));
        A=[An;A(1:end-1)];
    end
    %
    z0=z(end); w0=w(end); x0=x(end); u0=u(end); y0=y(end); v0=v(end);
    t0=t(end);
    %
    if t0>=tmax-dt
        exit_handle=1;
    end
%     plot_stuff
    inds_time=find(mod(t./tauf-0.41/2,1)==min(mod(t./tauf-0.41/2,1)));
    if ~isempty(inds_time)&&video_flag
        inds_time=round(mean(inds_time));
        nrec=nrec+1;
        if (mod(nrec,1)==0)
            figure(0808)
            clf
            plot_wavefield(t(inds_time(1)),x(inds_time(1)),y(inds_time(1)),param);
            hold on;
            plot3(x(inds_time(1)),y(inds_time(1)),z(inds_time(1))+Rd,'ro','MarkerFaceColor','r')
            view(2); axis equal tight;
            clim([-0.07 0.07]*Rd)
            frame = getframe(gcf);
            writeVideo(vidRec,frame);
        end
    end
end

if video_flag
    close(vidRec);
end