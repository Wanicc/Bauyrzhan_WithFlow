function run_test4(stage, ratio, UcU0)
%RUN_TEST4  Flat bath, full model: the strobed model's FullModel_FlatTest_alpha026_Sponge.
%   10 mm channel (w = 5 mm) with 6 mm sponges (main.m defaults), alpha = 0.26,
%   Gamma/Gamma_F = 0.92, 0.95, 0.99. Per memory: a burn-in of 1000 T_F without
%   flow (drop pushed to 5 mm/s in +x), then from that state 1000 T_F with
%   parabolic flow U_c/U_0 = -1:0.25:1 (U_c < 0 is upstream). U_0 is this
%   model's own free speed: the mean over the last 500 T_F of the burn-in.
%   The walking speed is the mean lab x-velocity over the last 500 T_F.
%
%   run_test4                      all stages in turn (skips finished ones), then the table
%   run_test4('burnin', ratio)     one burn-in
%   run_test4('flow', ratio, UcU0) one run with flow (needs its burn-in)
%   run_test4('table')             results_table.csv from the finished runs
%   Figures: python plot_test4.py
here = fileparts(mfilename('fullpath'));
addpath(fullfile(fileparts(here),'common'));
ratios = [0.92 0.95 0.99]; UcU0s = -1:0.25:1;
if nargin == 0
    for r = ratios, run_test4('burnin', r); end
    for r = ratios, for q = UcU0s, run_test4('flow', r, q); end, end
    run_test4('table'); return
end
base = struct('alpha_air',0.26,'tmax_TF',1000);
switch stage
    case 'burnin'
        c = base; c.ratio = ratio; c.Uc_mms = 0; c.kick_mms = 5;
        c.file = bfile(here, ratio);
        run_stage(c);
    case 'flow'
        B = load(bfile(here, ratio)); U0 = late_speed(B.S);
        c = base; c.ratio = ratio; c.Uc_mms = UcU0*U0;
        c.resume = bfile(here, ratio);
        c.file = fullfile(here,'data',sprintf('flow_G%.2f_U%+.2f.mat', ratio, UcU0));
        run_stage(c);
    case 'table'
        fid = fopen(fullfile(here,'results_table.csv'),'w');
        fprintf(fid,['Gamma_over_Gamma_F,memory_time_T_F,U_0_mm_s,U_c_over_U_0,U_c_mm_s,' ...
            'mean_late_velocity_x_mm_s,mean_late_velocity_x_over_U_0,deviation_from_galilean_mm_s,' ...
            'late_speed_std_mm_s,impacts_per_T_F,y_final_lambda_F,stopped_at_wall\n']);
        for r = ratios
            bf = bfile(here, r); if ~exist(bf,'file'), continue, end
            B = load(bf); U0 = late_speed(B.S);
            for q = UcU0s
                f = fullfile(here,'data',sprintf('flow_G%.2f_U%+.2f.mat', r, q));
                if ~exist(f,'file'), continue, end
                F = load(f); S = F.S; n = numel(S.u); k = max(1,n-499):n;
                u = mean(S.u(k)); Uc = q*U0;
                imp = sum(S.t_imp >= S.t(k(1)) - 0.5)/numel(k);
                fprintf(fid,'%.2f,%.4f,%.6f,%.2f,%.6f,%.6f,%.6f,%.6f,%.6f,%.4f,%.6f,%d\n', ...
                    r, S.Me_wave, U0, q, Uc, u, u/U0, U0 + Uc - u, std(S.u(k)), imp, S.y(end), S.stopped_at_wall);
            end
        end
        fclose(fid);
        % burn-in series for the convergence figure
        fid = fopen(fullfile(here,'burn_in.csv'),'w');
        fprintf(fid,'Gamma_over_Gamma_F,time_T_F,speed_mm_s,U_0_mm_s\n');
        for r = ratios
            bf = bfile(here, r); if ~exist(bf,'file'), continue, end
            B = load(bf); U0 = late_speed(B.S);
            fprintf(fid,'%.2f,%.1f,%.6f,%.6f\n',[r+0*B.S.t, B.S.t, B.S.u, U0+0*B.S.t].');
        end
        fclose(fid);
        fprintf('wrote results_table.csv and burn_in.csv\n');
end
end

function f = bfile(here, ratio)
f = fullfile(here,'data',sprintf('burnin_G%.2f.mat', ratio));
end

function U0 = late_speed(S)
n = numel(S.u); U0 = mean(S.u(max(1,n-499):n));
end
