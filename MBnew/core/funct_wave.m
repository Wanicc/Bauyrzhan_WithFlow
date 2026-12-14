function [h,hx,hy,hdot] = funct_wave(tp,xp,yp,param)
%FUNCT_WAVE  Wave height h, its slopes hx, hy and dh/dt at a fixed point,
% at (xp,yp,tp), for the wave model chosen in main.m (param{19}):
%   'old'       Primkulov kernel            -> waves_old/funct_wave_old.m
%   'bandpass'  Faraday band-pass envelope  -> waves_bandpass/funct_wave_bp.m
if numel(param)>=19 && strcmp(param{19},'bandpass')
    [h,hx,hy,hdot] = funct_wave_bp(tp,xp,yp,param{20},param{4});
else
    [h,hx,hy,hdot] = funct_wave_old(tp,xp,yp,param);
end
end
