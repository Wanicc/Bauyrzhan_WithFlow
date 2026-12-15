function run_test5(stage, Q)
%RUN_TEST5  Sloped bath, full model: the strobed model's FullModel_SlopedTest_alpha026_Sponge.
%   10 mm channel (w = 5 mm) with 6 mm sponges and the default depth profile
%   (main.m: deep plateau 47.5 mm at 30 mm, 99 mm ramps, shallow plateau 20 mm
%   at 10 mm), alpha = 0.26, Gamma/Gamma_F = 0.95. A burn-in of 300 T_F without
%   flow (drop pushed to 5 mm/s upstream, -x), then the drop and its waves are
%   moved back to x = 0 (middle of the deep plateau) and each flux
%   Q = 471, 566, 662, 757 mm^3/s runs for 4000 T_F (100 s) from that state.
%   The flow is +x, so the walker walks upstream onto the ramp.
%
%   run_test5                  all stages (skips finished ones), then the tables
%   run_test5('burnin')        the burn-in
%   run_test5('flow', Q)       one flux (needs the burn-in)
%   run_test5('table')         summary.csv and trajectories.csv
%   Figure: python plot_test5.py
here = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(here),'common'));
Qs = [471 566 662 757];
depth = struct('Q_mm3s',0,'h_deep_mm',30,'h_shallow_mm',10, ...
               'deep_mm',47.515,'ramp_mm',99,'shallow_mm',20);
bf = fullfile(here,'data','burnin_G0.95.mat');
if nargin == 0
    run_test5('burnin');
    for q = Qs, run_test5('flow', q); end
    run_test5('table'); return
end
switch stage
    case 'burnin'
        c = struct('ratio',0.95,'alpha_air',0.26,'depth',depth,'tmax_TF',300, ...
                   'kick_mms',-5,'file',bf);
        run_stage(c);
    case 'flow'
        B = load(bf);
        c = struct('ratio',0.95,'alpha_air',0.26,'depth',depth,'tmax_TF',4000, ...
                   'resume',bf,'resume_dx',-B.S.state.x0, ...
                   'file',fullfile(here,'data',sprintf('flow_Q%d.mat', Q)));
        c.depth.Q_mm3s = Q;
        run_stage(c);
    case 'table'
        B = load(bf); n = numel(B.S.u); U0 = -mean(B.S.u(max(1,n-99):n));
        ft = fopen(fullfile(here,'trajectories.csv'),'w');
        fprintf(ft,'flux_mm3_s,time_s,x_mm,depth_mm,walker_speed_mm_s,surface_flow_mm_s\n');
        fs = fopen(fullfile(here,'summary.csv'),'w');
        fprintf(fs,['flux_mm3_s,U_0_mm_s,surface_flow_deep_mm_s,surface_flow_shallow_mm_s,' ...
            'shallowest_depth_reached_mm,late_mean_depth_mm,late_mean_speed_mm_s,' ...
            'surface_flow_at_late_depth_mm_s,simulated_time_s,terminated\n']);
        for q = Qs
            f = fullfile(here,'data',sprintf('flow_Q%d.mat', q));
            if ~exist(f,'file'), continue, end
            F = load(f); S = F.S; SB = S.SB; lam = S.L*1e3; mms = S.L/S.T*1e3;
            h = SB.h_mm(S.x);
            Uf = SB.Ucx(S.x).*(1-(S.y/(5/lam)).^2)*mms;     % flow at the drop
            ts = (S.t - S.t(1) + 0.5)*S.T;                   % time since flow on [s]
            fprintf(ft,'%g,%.6f,%.6f,%.6f,%.6f,%.6f\n',[q+0*ts, ts, S.x*lam, h, -S.u, Uf].');
            k = max(1,numel(S.u)-399):numel(S.u);           % late: last 400 T_F
            fprintf(fs,'%g,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f,%.4f,%d\n', q, U0, ...
                SB.Ucx(0)*mms, SB.Ucx((SB.b+SB.c)/2)*mms, min(h), mean(h(k)), -mean(S.u(k)), ...
                mean(Uf(k)), ts(end), S.stopped_at_wall);
        end
        fclose(ft); fclose(fs);
        fprintf('wrote summary.csv and trajectories.csv\n');
end
end
