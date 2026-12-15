function S = run_stage(cfg)
%RUN_STAGE  One stage of a walker run that can continue from an earlier stage.
%   Used by tests 4 and 5 (burn-in without flow, then a run with flow).
%   The physical parameters and model defaults are those of main.m: band-pass
%   waves, 10 mm channel (w = 5 mm) with the default 6 mm sponges, Neumann
%   outer walls, compression rate along the drop.
%
%   cfg fields:
%     file      .mat file for the result; if it exists the stage is loaded, not rerun
%     ratio     Gamma/Gamma_F
%     alpha_air air-flow fraction
%     tmax_TF   length of this stage [T_F]
%     Uc_mms    centreline flow speed [mm/s] (flat bath), or
%     depth     sloped-bath struct (main.m, core/sloped_bath.m); Q_mm3s = 0 for no flow
%     resume    (optional) .mat file of the stage to continue from
%     resume_dx (optional) shift of drop and waves along x [lambda_F]
%     kick_mms  (optional, new runs only) start speed in +x [mm/s], default U_c-free 5
%
%   S fields: cfg; state (end state, for resume); per-T_F series t, x, y, u
%   (lab x-velocity averaged over each T_F) [lambda_F, T_F, mm/s]; impact
%   times and phases; L, T; Lx; SB (sloped bath) or [].
if exist(cfg.file,'file'), S = load(cfg.file); S = S.S; return, end
mbnew = fileparts(fileparts(fileparts(mfilename('fullpath'))));
addpath(mbnew, fullfile(mbnew,'core'), fullfile(mbnew,'waves_old'), ...
        fullfile(mbnew,'waves_bandpass'), fullfile(mbnew,'analysis'));
d = fileparts(cfg.file); if ~isempty(d) && ~exist(d,'dir'), mkdir(d); end
tstart = tic; rng(1);
%
% physical parameters and drop model constants (as in main.m)
rho_o=949; rho_a=1.2; sigma=20.6e-3; g=9.81; mu_a=1.81e-5; mu_o=0.019; freq=80; R=.38e-3;
D=0.48; C=0.59; Ch=0.17; Gammaf=4.26;
ratio = cfg.ratio; Gamma = ratio*Gammaf;
alpha_air = cfg.alpha_air; hdot_along_drop = true; wave_model = 'bandpass';
flow_profile = 'channel'; w_ch_mm = 5;
bp_grid = struct('Lx',40,'w',10,'dx',1/8,'dy',1/8,'dt',1/20);
tmax_TF = cfg.tmax_TF; y0_init = 0;
faraday_params
w_ch = w_ch_mm*1e-3/L;
SB = []; Sfun = @(x) 1 + 0*x;
if isfield(cfg,'depth') && ~isempty(cfg.depth)
    SB = sloped_bath(cfg.depth, w_ch, L, T);
    Uc = SB.Uc_ref; Sfun = SB.S; bp_grid.Lx = SB.Lx;
else
    Uc = cfg.Uc_mms*1e-3*T/L;
end
Ufun = @(y) Uc*(1-(y/w_ch).^2);
bandpass_params
Nbounces = 5*round(Me);
if isfield(cfg,'resume') && ~isempty(cfg.resume)
    R0 = load(cfg.resume); resume = R0.S.state;
    if isfield(cfg,'resume_dx'), resume_dx = cfg.resume_dx; end
else
    kick_mms = 5; if isfield(cfg,'kick_mms'), kick_mms = cfg.kick_mms; end
end
y_stop = w_ch;                            % no wall force on the drop: stop at the channel edge
main_ode
%
% per-T_F series of the lab velocity
[tu,iu] = unique(tcont); xu = xcont(iu); yu = ycont(iu);
tg = (ceil(tu(1)):floor(tu(end))).';     % whole Faraday periods (tauf = 1)
xg = interp1(tu, xu, tg); yg = interp1(tu, yu, tg);
mms = L/T*1e3;
S.cfg = cfg;
S.state = state;
S.t = tg(1:end-1) + 0.5; S.x = (xg(1:end-1) + xg(2:end))/2; S.y = (yg(1:end-1) + yg(2:end))/2;
S.u = diff(xg)*mms;                      % [mm/s], mean over each T_F
S.t_imp = t_vec; S.Phi = mod(Phi_vec, 2*pi);
S.stopped_at_wall = abs(y0) > y_stop;
S.L = L; S.T = T; S.Lx = Wfield.nx*Wfield.dx; S.SB = SB; S.Me_wave = Me_bp;
S.runtime = toc(tstart);
save(cfg.file, 'S');
fprintf('%s: t = %.0f..%.0f T_F, last 100 T_F u = %.3f mm/s, y = %.3f, %.0f s\n', cfg.file, ...
        S.t(1), S.t(end), mean(S.u(max(1,end-99):end)), S.y(end), S.runtime);
end
