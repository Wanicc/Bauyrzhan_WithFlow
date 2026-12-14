% Test 1: old (Primkulov kernel) vs band-pass waves, no flow, wide bath.
% Two variants: 'pushed' (results here) and 'from_rest' (results in from_rest/).
clear; close all
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here,'..','common'));
set(0,'DefaultFigureVisible','off');
ratios = [0.99 0.92 0.95 0.97];
for variant = {'pushed','from_rest'}
    for r = ratios
        for m = {'bandpass','old'}
            cfg = base_cfg('test1_old_vs_bandpass');
            cfg.wave_model = m{1}; cfg.ratio = r;
            cfg.name = sprintf('%s_mem%02d', m{1}, round(100*r));
            if strcmp(variant{1},'pushed')
                cfg.kick_mms = 11;   % same push as tests 2-3: fixes the direction, and the old
                                     % model at 0.92 only walks when pushed (bistable)
            else
                cfg.outdir = fullfile(here,'from_rest');
                cfg.comoving_start = false;  % at rest, tiny random kick only
            end
            run_case(cfg);
        end
    end
end
% reference at ratio 0.99: old kernel with the fixed-point compression rate
% d_tau h of the original code (no xdot.grad h term)
cfg = base_cfg('test1_old_vs_bandpass'); cfg.wave_model = 'old';
cfg.hdot_along_drop = false; cfg.kick_mms = 11; cfg.name = 'oldfixedpoint_mem99'; run_case(cfg);
analyse_test1('')
analyse_test1('from_rest')
