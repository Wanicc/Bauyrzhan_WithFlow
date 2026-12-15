function SB = sloped_bath(depth, w_ch, L, T)
%SLOPED_BATH  Centreline flow speed over a sloped bath at constant flux.
%   SB = sloped_bath(depth, w_ch, L, T)
%
%   The depth does not act on the waves or the drop directly (deep-water
%   waves); it only sets the strength of the background flow. The channel
%   walls fix the shape across y, and the volumetric flux Q is the same in
%   every cross-section, so the centreline speed follows the local depth
%   (strobed FBP model, monochromatic-decay-diffusion-model,
%   docs/depth_channel_flow.md and code/faraday_band_pass/flow.py):
%
%       U_c(x) = 3 Q / (4 w d*(x)),   d*(x) = h(x) - 0.63 w,
%
%   with w the channel half-width. Shallow sections carry the same flux faster.
%
%   Geometry: a periodic symmetric bump, as in the strobed model's
%   scripts/run_depth_channel_study.py. x = 0 is the middle of the deep
%   plateau, which wraps across the periodic boundary:
%       deep plateau | linear ramp down | shallow plateau | linear ramp up | deep
%   so the period is Lx = deep + 2*ramp + shallow and, for flow in +x, the
%   bottom rises over [a,b] and falls back over [c,d] with
%       a = deep/2, b = a + ramp, c = b + shallow, d = c + ramp.
%
%   depth fields (lengths in mm, flux in mm^3/s):
%     Q_mm3s       volumetric flux through the whole cross-section (sign = direction)
%     h_deep_mm    depth of the deep plateau
%     h_shallow_mm depth of the shallow plateau
%     deep_mm      length of the deep plateau
%     ramp_mm      length of each linear ramp
%     shallow_mm   length of the shallow plateau
%     min_h_over_w (optional) smallest allowed h/w, default 2 (accuracy of the
%                  flow relation; must exceed 0.63 so that d* > 0)
%   w_ch is the half-width [lambda_F]; L = lambda_F [m], T = T_F [s].
%
%   SB fields (lambda_F, T_F units unless noted):
%     Lx      period of the bump = periodic length of the wave grid
%     h_mm    @(x) depth [mm]
%     Ucx     @(x) centreline speed U_c(x) [lambda_F/T_F]
%     Uc_ref  mean of U_c over one period: the flow is Uc_ref*g(y)*S(x)
%     S       @(x) U_c(x)/Uc_ref
%     a,b,c,d ramp ends; Uc_min, Uc_max; max_slope (|dh/dx|, dimensionless)
if ~isfield(depth,'min_h_over_w'), depth.min_h_over_w = 2; end
lam_mm = L*1e3;
w_mm = w_ch*lam_mm;
deep = depth.deep_mm/lam_mm; ramp = depth.ramp_mm/lam_mm; shallow = depth.shallow_mm/lam_mm;
if deep <= 0 || ramp <= 0 || shallow < 0
    error('sloped_bath: need deep_mm > 0, ramp_mm > 0 and shallow_mm >= 0');
end
hD = depth.h_deep_mm; hS = depth.h_shallow_mm;
if min(hD,hS) <= 0, error('sloped_bath: depths must be positive'); end
if depth.min_h_over_w <= 0.63, error('sloped_bath: min_h_over_w must exceed 0.63'); end
if min(hD,hS)/w_mm < depth.min_h_over_w
    error('sloped_bath: h_min/w = %.2f is below %.2f (the flow relation needs a deep bath)', ...
          min(hD,hS)/w_mm, depth.min_h_over_w);
end
SB.Lx = deep + 2*ramp + shallow;
SB.a = deep/2; SB.b = SB.a + ramp; SB.c = SB.b + shallow; SB.d = SB.c + ramp;
a = SB.a; b = SB.b; c = SB.c; Lx = SB.Lx;
clip = @(s) min(max(s,0),1);
SB.h_mm = @(x) hD + (hS - hD)*(clip((mod(x,Lx) - a)/ramp) - clip((mod(x,Lx) - c)/ramp));
Q = depth.Q_mm3s;
Uc_mms = @(x) 3*Q./(4*w_mm*(SB.h_mm(x) - 0.63*w_mm));   % [mm/s]
SB.Ucx = @(x) Uc_mms(x)*1e-3*T/L;                        % [lambda_F/T_F]
xs = linspace(0, Lx, 20001);
SB.Uc_ref = trapz(xs, SB.Ucx(xs))/Lx;
if SB.Uc_ref == 0
    SB.S = @(x) ones(size(x));                           % no flux: no flow anywhere
else
    SB.S = @(x) SB.Ucx(x)/SB.Uc_ref;
end
SB.Uc_min = min(SB.Ucx(xs)); SB.Uc_max = max(SB.Ucx(xs));
SB.max_slope = abs(hD - hS)/depth.ramp_mm;
SB.depth = depth; SB.w_mm = w_mm;
end
