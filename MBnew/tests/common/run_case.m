function Out = run_case(cfg)
%RUN_CASE  Run one walker simulation for tests/ and save data and figures.
%   cfg fields: name, outdir, wave_model, ratio, Uc_mms, flow_profile, w_ch,
%   alpha_air, hdot_along_drop, y0, tmax_TF; optional wall_bc, sponge,
%   depth (sloped bath, replaces Uc_mms; see main.m).
%   The physical parameters are the same as in main.m.
mbnew = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(mbnew, fullfile(mbnew,'core'), fullfile(mbnew,'waves_old'), ...
        fullfile(mbnew,'waves_bandpass'), fullfile(mbnew,'analysis'));
datafile = fullfile(cfg.outdir,'data',[cfg.name '.mat']);
if exist(datafile,'file'), S = load(datafile); Out = S.R; fprintf('skip %s (done)\n',cfg.name); return, end
if ~exist(fullfile(cfg.outdir,'data'),'dir'),          mkdir(fullfile(cfg.outdir,'data')); end
if ~exist(fullfile(cfg.outdir,'figures','runs'),'dir'), mkdir(fullfile(cfg.outdir,'figures','runs')); end
tstart = tic; rng(1);
%
% physical parameters and drop model constants (as in main.m)
rho_o=949; rho_a=1.2; sigma=20.6e-3; g=9.81; mu_a=1.81e-5; mu_o=0.019; freq=80; R=.38e-3;
D=0.48; C=0.59; Ch=0.17; Gammaf=4.26;
ratio = cfg.ratio; Gamma = ratio*Gammaf;
flow_profile = cfg.flow_profile; w_ch = cfg.w_ch; alpha_air = cfg.alpha_air;
hdot_along_drop = cfg.hdot_along_drop; wave_model = cfg.wave_model;
bp_grid = struct('Lx',40,'w',10,'dx',1/8,'dy',1/8,'dt',1/20);
kick_mms = cfg.kick_mms; tmax_TF = cfg.tmax_TF; y0_init = cfg.y0;
comoving_start = ~isfield(cfg,'comoving_start') || cfg.comoving_start; % false: at rest in the lab frame
% channel wave grid: main_ode's default (dy <= lambda_F/8); walls and sponge
% (without cfg.sponge, main_ode's default 6 mm sponge; cfg.sponge = [] for bare walls)
wall_bc = 'neumann'; if isfield(cfg,'wall_bc'), wall_bc = cfg.wall_bc; end
if isfield(cfg,'sponge'), sponge = cfg.sponge; end
faraday_params
Uc = cfg.Uc_mms*1e-3*T/L;
SB = []; Sfun = @(x) 1 + 0*x;            % cfg.depth: sloped bath (see main.m, core/sloped_bath.m)
if isfield(cfg,'depth') && ~isempty(cfg.depth)
    SB = sloped_bath(cfg.depth, w_ch, L, T);
    Uc = SB.Uc_ref; Sfun = SB.S; bp_grid.Lx = SB.Lx;
end
if strcmp(flow_profile,'channel')
    Ufun = @(y) Uc*(1-(y/w_ch).^2);
    y_stop = w_ch - 0.5;                 % no wall force on the drop: stop here
else
    Ufun = @(y) Uc + 0*y;
end
if strcmp(wave_model,'bandpass'), bandpass_params, end
Nbounces = 5*round(Me);
main_ode
%
% ---- the standard figure -------------------------------------------------
fig = figure(1); set(fig,'Position',[50 50 1800 850],'Visible','off');
plot_stuff
sgtitle(strrep(cfg.name,'_','\_'));
exportgraphics(fig, fullfile(cfg.outdir,'figures','runs',[cfg.name '.png']),'Resolution',110);
close(fig)
%
% ---- wavefield snapshot at the next whole Faraday period (carrier = 1) ---
taus = ceil(tcont(end));
ui = ucont(end); vi = (ycont(end)-ycont(end-1))/(tcont(end)-tcont(end-1));
xd = xcont(end) + ui*(taus-tcont(end)); yd = ycont(end) + vi*(taus-tcont(end));
if use_bp
    param{20} = wave_active(Wfield);
else
    param(11:15) = {tpvec,xpvec,ypvec,A,zpvec};
end
xr = linspace(-5,5,121);                 % x relative to the drop [lambda_F]
if strcmp(flow_profile,'channel'), yg = linspace(-w_ch,w_ch,round(12*2*w_ch)+1);
else,                              yg = yd + xr;
end
Hf = zeros(numel(yg),numel(xr));
for ii = 1:numel(yg)
    for jj = 1:numel(xr)
        Hf(ii,jj) = funct_wave(taus, xd+xr(jj), yg(ii), param);
    end
end
%
% ---- reduced data ----------------------------------------------------------
tend = tcont(end);
if tend >= tmax_TF-1, t1 = tend-200; else, t1 = tend/2; end
t1 = max(t1,0);
[tu,iu] = unique(tcont);
win = tu>=t1;
tw = tu(win); xw = xcont(iu(win)); yw = ycont(iu(win));
Out.cfg = cfg;
Out.stopped_at_wall = tend < tmax_TF-1;
Out.tend = tend;
toms = L/T*1e3;                                     % lambda_F/T_F -> mm/s
Out.ux_lab = (xw(end)-xw(1))/(tw(end)-tw(1))*toms;    % mean lab x-velocity
Out.U_drop = trapz(tw,Sfun(xw).*Ufun(yw))/(tw(end)-tw(1))*toms; % mean surface speed at the drop
Out.ux_rel = Out.ux_lab - Out.U_drop;
Out.uy     = (yw(end)-yw(1))/(tw(end)-tw(1))*toms;
tb = linspace(tw(1),tw(end),11);                    % spread over sub-windows
ub = diff(interp1(tw,xw,tb))./diff(tb)*toms;
Out.ux_std = std(ub);
in = t_vec>=t1;
Out.impacts_per_TF = sum(in)/(tend-t1);
Out.Phi = mod(Phi_vec(in),2*pi);
ph = mod(Out.Phi,pi);                                  % pi shift is equivalent
Out.Phi_mean_modpi = mod(angle(mean(exp(2i*ph)))/2,pi);
ds = 1:5:numel(tu);
Out.t = single(tu(ds)); Out.x = single(xcont(iu(ds))); Out.y = single(ycont(iu(ds)));
Out.heat.x = xr; Out.heat.y = yg; Out.heat.ydrop = yd; Out.heat.h_um = single(Hf*L*1e6);
if strcmp(flow_profile,'uniform'), Out.heat.y = yg - yd; Out.heat.ydrop = 0; end
Out.L = L; Out.T = T; Out.Me = Me; Out.Me_wave = Me;
if use_bp, Out.Me_wave = Me_bp; end
Out.runtime = toc(tstart);
R = Out; save(datafile,'R');
fprintf('%-40s u_lab %8.3f  u_rel %8.3f mm/s  imp/TF %.2f  tend %.0f  (%.0f s)\n', ...
        cfg.name, Out.ux_lab, Out.ux_rel, Out.impacts_per_TF, Out.tend, Out.runtime);
end
