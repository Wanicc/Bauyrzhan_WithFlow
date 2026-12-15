function [h,hx,hy,hdot] = funct_wave_bp(t,x,y,Wa,Omega)
%FUNCT_WAVE_BP  Band-pass wave height and derivatives at (x,y,t).
%   Same outputs as funct_wave (old model):
%       h = cos(Omega*t/2) * H(x,y,t),   hx, hy its slopes,
%       hdot = dh/dt at fixed (x,y).
%   Wa is a snapshot of the envelope at time Wa.t (see wave_active). It is
%   propagated to t without sources, exactly in Fourier space:
%       Hhat(t) = Hhat(Wa.t) .* exp(-(MU + 1i*kx*U)*s),   s = t - Wa.t,
%   with U = S(x)U(y) the local flow. This is exact for uniform flow; in shear
%   or over a sloped bath it neglects the variation of U across the wave over
%   s (a bounce or two).
%   For s < 0 the decay is not applied (no backward growth of the
%   short-lived band-edge modes); only the advection is undone.
s = t - Wa.t;
U = Wa.Sfun(x)*Wa.Ufun(y);
E = Wa.Hhat .* exp(1i*(Wa.kx*(x - U*s) + Wa.ky*y) - Wa.MU*max(s,0));
N = Wa.N;
H   =  real(sum(E))/N;
Hx  = -imag(Wa.kx.'*E)/N;
Hy  = -imag(Wa.ky.'*E)/N;
muH =  real(Wa.MU.'*E)/N;
Ht  = -U*Hx - muH;               % envelope equation without sources
%
c = cos(Omega*t/2); sn = sin(Omega*t/2);
h    = c*H;
hx   = c*Hx;
hy   = c*Hy;
hdot = -Omega/2*sn*H + c*Ht;
end
