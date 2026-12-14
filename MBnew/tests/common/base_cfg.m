function cfg = base_cfg(testname)
% Default run settings shared by the tests.
here = fileparts(fileparts(mfilename('fullpath')));
cfg = struct('name','','outdir',fullfile(here,testname),'wave_model','bandpass', ...
    'ratio',0.99,'Uc_mms',0,'flow_profile','uniform','w_ch',4,'alpha_air',1, ...
    'hdot_along_drop',true,'y0',0,'tmax_TF',600,'kick_mms',[],'comoving_start',true);
end
