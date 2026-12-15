%******************************************
% defaults for callers that do not set the wave/flow options (main_function,
% Figure_*.m): the original model, i.e. old waves, no flow, fixed-point hdot
if ~exist('wave_model','var'),      wave_model = 'old';      end
if ~exist('Ufun','var'),            Ufun = @(y) 0*y;          end
if ~exist('Sfun','var'),            Sfun = @(x) 1 + 0*x;      end % flow scale along x (sloped bath)
if ~exist('alpha_air','var'),       alpha_air = 1;            end
if ~exist('hdot_along_drop','var'), hdot_along_drop = false;  end
if ~exist('flow_profile','var'),    flow_profile = 'uniform'; end
% run options (used by tests/): run length [T_F], wave-grid spacing across a
% channel, initial y, start moving with the local flow, stop near a wall
if ~exist('tmax_TF','var'),         tmax_TF = 600;            end
if ~exist('channel_dy','var'),      channel_dy = [];          end
if ~exist('y0_init','var'),         y0_init = 0;              end
if ~exist('comoving_start','var'),  comoving_start = false;   end
if ~exist('y_stop','var'),          y_stop = Inf;             end
if ~exist('kick_mms','var'),        kick_mms = [];            end % initial speed relative to the flow, +x
% continue from the end state of an earlier run (tests/common/run_stage.m):
% resume = the struct 'state' that this script leaves behind. The drop, its
% impact history and the wave envelope carry over; the flow may differ (the
% wave grid must not). resume_dx shifts drop and waves along x (exact only
% where the flow is uniform along x, e.g. without flow).
if ~exist('resume','var'),          resume = [];              end
if ~exist('resume_dx','var'),       resume_dx = 0;            end
% channel walls for the waves (see waves_bandpass/wave_init.m): reflecting
% 'neumann' or 'dirichlet' walls, optionally behind absorbing sponge layers
% sponge = struct('d',thickness [lambda_F] (or 'd_mm' [mm]),'sigma',peak rate [1/T_F],'p',ramp exponent)
% default: the experiment's 6 mm beaches; sponge = [] gives bare reflecting walls
if ~exist('wall_bc','var'),         wall_bc = 'neumann';      end
if ~exist('sponge','var'),          sponge = struct('d_mm',6,'sigma',10,'p',3); end
if ~isempty(sponge) && isfield(sponge,'d_mm')
    sponge.d = sponge.d_mm*1e-3/L;  % [mm] -> [lambda_F]
    sponge = rmfield(sponge,'d_mm');
end
%
%******************************************
% initial conditions
tpvec=zeros(Nbounces,1); xpvec=zeros(Nbounces,1); ypvec=zeros(Nbounces,1);
zpvec=zeros(Nbounces,1); A=zeros(Nbounces,1);
% rng(1);
% z0 = one drop radius; u0 = same small kick as before (1e-3 R*omega_d), in Faraday units
x0 = 0; y0 = 0; z0 = Rd; t0=0;
u0 = (1e-3)*Rd*wT*(2*rand()-1); v0 = 0; w0 = 0;
y0 = y0_init;
if comoving_start, u0 = Sfun(x0)*Ufun(y0) + abs(u0); end % local flow speed + small kick in +x
if ~isempty(kick_mms), u0 = Sfun(x0)*Ufun(y0) + kick_mms*1e-3*T/L; end % push that sets the walking direction
if ~isempty(resume)
    z0 = resume.z0; w0 = resume.w0; x0 = resume.x0 + resume_dx; u0 = resume.u0;
    y0 = resume.y0; v0 = resume.v0; t0 = resume.t0;
    tpvec = resume.tpvec; xpvec = resume.xpvec + resume_dx; ypvec = resume.ypvec;
    zpvec = resume.zpvec; A = resume.A;
end
%
% define time interval
tmin = t0; tmax = t0 + tmax_TF*tauf; dt=.005*tauf;
%
% band-pass wave field on a grid (see waves_bandpass/)
use_bp = strcmp(wave_model,'bandpass');
Wa = [];
if use_bp
    Pw = bp_grid;
    Pw.muC = muC; Pw.mupp = mupp; Pw.kC = kC; Pw.Ufun = Ufun; Pw.Sfun = Sfun;
    Pw.walls = strcmp(flow_profile,'channel');
    if Pw.walls % channel of half-width w_ch centred at y = 0
        Pw.w = w_ch; Pw.wall_bc = wall_bc; Pw.sponge = sponge;
        wd_ch = w_ch; if ~isempty(sponge), wd_ch = w_ch + sponge.d; end
        % default: at least 16 rows per half-width and dy <= lambda_F/8,
        % with the reflecting walls on grid nodes
        Pw.dy = wd_ch/max(16, ceil(8*wd_ch));
        if ~isempty(channel_dy), Pw.dy = channel_dy; end
    end
    Wfield = wave_init(Pw);
    Wfield.t = t0;
    if ~isempty(resume)
        if ~isequal(size(resume.Hhat), size(Wfield.Hhat)) || abs(resume.dx - Wfield.dx) > 1e-12
            error('main_ode: resume needs the same wave grid');
        end
        Wfield.Hhat = resume.Hhat .* exp(-1i*Wfield.KX*resume_dx); % H(x - resume_dx)
        Wfield.t = resume.Wt;
    end
end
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
    if use_bp, Wa = wave_active(Wfield); end % envelope snapshot at Wfield.t <= t0 + dt_wave
    % 19-20: wave model and band-pass snapshot; 21-22: surface flow U(y) and
    % air-flow fraction for the droplet drag; 23: compression rate along the
    % drop; 24: flow scale S(x) along a sloped bath (flow = S(x)*U(y))
    param={D_F,C_F,G,Omega,Gamma,Ch_F,Oha_F,Me,tauf,kf,...
    tpvec,xpvec,ypvec,A,zpvec,xi,beta1,epsilon,...
    wave_model,Wa,Ufun,alpha_air,hdot_along_drop,Sfun};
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
    % advance the band-pass envelope to (just past) the end of this segment,
    % so the impact below has a non-negative age
    if use_bp
        while Wfield.t < t(end) - 1e-9*tauf
            Wfield = wave_step(Wfield);
        end
    end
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
        if use_bp
            % band-pass source, PDF eq. (6) (see bandpass_params.m)
            An=Aprefac_bp*(trapz(t,Fn.*sin(Omega*(t/2))));
            Wfield = wave_add_impact(Wfield, An, xpvec(1), ypvec(1), tpvec(1));
        else
            An=Aprefac*(trapz(t,Fn.*sin(Omega*(t/2))));
            % (drop-unit version) An=4*kc^2/(3*Omega)*sqrt(pi/beta1)*(trapz(t,Fn.*sin(Omega*(t/2))));
        end
        A=[An;A(1:end-1)];
    end
    %
    z0=z(end); w0=w(end); x0=x(end); u0=u(end); y0=y(end); v0=v(end);
    t0=t(end);
    %
    if t0>=tmax-dt || abs(y0)>y_stop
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
%
% end state, for a later run that continues from here (resume)
state = struct('z0',z0,'w0',w0,'x0',x0,'u0',u0,'y0',y0,'v0',v0,'t0',t0, ...
    'tpvec',tpvec,'xpvec',xpvec,'ypvec',ypvec,'zpvec',zpvec,'A',A);
if use_bp, state.Hhat = Wfield.Hhat; state.Wt = Wfield.t; state.dx = Wfield.dx; end
