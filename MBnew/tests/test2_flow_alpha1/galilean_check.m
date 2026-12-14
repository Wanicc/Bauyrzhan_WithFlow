% Galilean check for test 2 (uniform flow, alpha = 1), and the second walking
% state. Results in galilean_check/.
%  1. No flow, started with exactly the fluid-frame initial state of the
%     from-rest run at Uc = -0.5 U0 (from_rest/data/uniform_U-0.50.mat).
%     The two runs should agree up to integration error; the separation is
%     printed against time and plotted.
%  2. No flow, started from a range of initial speeds: shows the two steady
%     walking states (10.306 and 10.250 mm/s) and which start ends in which.
clear; close all
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','common'));
set(0,'DefaultFigureVisible','off');
out = fullfile(here,'galilean_check');
% 1. same fluid-frame start, no flow
S = load_run(fullfile(here,'from_rest','data','uniform_U-0.50.mat'));
rng(1); tiny = (1e-3)*0.38e-3*sqrt(20.6e-3/(949*(0.38e-3)^3))*(2*rand()-1)*1e3; % main_ode's kick, mm/s
cfg = base_cfg('test2_flow_alpha1'); cfg.outdir = out; cfg.Uc_mms = 0;
cfg.kick_mms = -S.cfg.Uc_mms + tiny; cfg.name = 'noflow_fluidframe_IC';
B = run_case(cfg);
% 2. range of initial speeds, no flow
kicks = [2.5 4.9 5.0 5.05 5.2 5.3 7.7];
for kk = kicks
    cfg = base_cfg('test2_flow_alpha1'); cfg.outdir = out; cfg.Uc_mms = 0; cfg.kick_mms = kk;
    cfg.name = sprintf('noflow_kick%.2f',kk); run_case(cfg);
end
for kk = kicks, K(kicks==kk) = load_run(fullfile(out,'data',sprintf('noflow_kick%.2f.mat',kk))); end
% separation in the fluid frame
L = S.L; T = S.T; Uc = S.cfg.Uc_mms*1e-3*T/L;
ta = double(S.t); xa = double(S.x) - Uc*ta; tb = double(B.t); xb = double(B.x);
tt = linspace(0.5, min(ta(end),tb(end)), 2000); dx = abs(interp1(ta,xa,tt) - interp1(tb,xb,tt));
fid = fopen(fullfile(out,'results.txt'),'w');
fprintf(fid,'Same fluid-frame start: with flow (Uc = %.3f mm/s) vs without\n', S.cfg.Uc_mms);
fprintf(fid,'  steady speed relative to the flow: %.4f vs %.4f mm/s\n', S.ux_rel, B.ux_rel);
for t1 = [1 2 5 10 20 40 80 150 300 599]
    fprintf(fid,'  t = %4d T_F: |x_fluid(flow) - x(no flow)| = %.2e lambda_F\n', t1, interp1(tt,dx,t1,'nearest','extrap'));
end
fprintf(fid,'\nNo flow, initial speed -> steady speed [mm/s], mean impact phase mod pi\n');
for k = 1:numel(kicks), fprintf(fid,'  %5.2f -> %.4f   %.4f\n', kicks(k), K(k).ux_rel, K(k).Phi_mean_modpi); end
fclose(fid); type(fullfile(out,'results.txt'))
f = figure('Position',[50 50 700 450]);
semilogy(tt, dx, 'LineWidth',1.3); grid on
xlabel('\tau/T_F'); ylabel('|x_{fluid}(U_c = -U_0/2) - x(U_c = 0)| [\lambda_F]')
title('Galilean check: same fluid-frame start with and without uniform flow (\alpha = 1)')
exportgraphics(f, fullfile(out,'figures','separation.png'),'Resolution',130); close(f)
