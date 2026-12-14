function r = load_run(file)
% Load one run_case result with its settings reduced to a fixed set of fields,
% so results saved by different versions of base_cfg fit in one struct array.
S = load(file); r = S.R;
keep = {'name','outdir','wave_model','ratio','Uc_mms','flow_profile','w_ch', ...
        'alpha_air','hdot_along_drop','y0','tmax_TF','kick_mms','comoving_start'};
c = struct();
for k = 1:numel(keep)
    if isfield(r.cfg,keep{k}), c.(keep{k}) = r.cfg.(keep{k}); else, c.(keep{k}) = []; end
end
r.cfg = c;
end
