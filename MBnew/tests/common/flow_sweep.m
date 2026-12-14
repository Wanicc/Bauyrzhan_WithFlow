function flow_sweep(testname, alpha, variant)
% Tests 2 and 3: band-pass waves, uniform and parabolic flow, speeds -U0..U0.
% variant: 'pushed' (default): start at the local flow speed + 11 mm/s in +x
%          'from_rest': start at rest in the lab frame (tiny random kick only),
%                       results in <test>/from_rest/
%          'wide_channel': pushed, parabolic flow only, half-width 6 lambda_F,
%                       off-centre start at y0 = 3; results in <test>/wide_channel/
if nargin < 3, variant = 'pushed'; end
here = fileparts(fileparts(mfilename('fullpath')));
set(0,'DefaultFigureVisible','off');
S = load(fullfile(here,'test1_old_vs_bandpass','data','bandpass_mem99.mat'));
U0 = abs(S.R.ux_lab);
fr = -1:0.25:1;
w = 4;
cases = {'uniform','uniform',0; 'shear_centre','channel',0; 'shear_offcentre','channel',w/2};
if strcmp(variant,'wide_channel')   % uniform flow has no walls: same as the main sweep
    w = 6; cases = {'shear_centre','channel',0; 'shear_offcentre','channel',w/2};
end
for c = 1:size(cases,1)
    for f = fr
        cfg = base_cfg(testname);
        cfg.alpha_air = alpha; cfg.flow_profile = cases{c,2}; cfg.y0 = cases{c,3};
        cfg.Uc_mms = f*U0; cfg.w_ch = w;
        if strcmp(variant,'from_rest')
            cfg.outdir = fullfile(cfg.outdir,'from_rest');
            cfg.comoving_start = false;
        else
            if strcmp(variant,'wide_channel'), cfg.outdir = fullfile(cfg.outdir,'wide_channel'); end
            cfg.kick_mms = 11;               % sets the walking direction to +x
        end
        cfg.name = sprintf('%s_U%+.2f', cases{c,1}, f);
        run_case(cfg);
    end
end
if strcmp(variant,'pushed'), analyse_flow(testname), else, analyse_flow(testname,variant), end
end
