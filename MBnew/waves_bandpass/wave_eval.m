function [H, Hx, Hy, Ht] = wave_eval(W, xp, yp)
%WAVE_EVAL  Envelope and derivatives at an arbitrary (off-grid) point.
%   Exact spectral evaluation (direct Fourier sum), no interpolation noise.
%   Ht is the local time derivative from the PDE without sources:
%       H_t = -S(xp) U(yp) H_x - mu(|grad|) H
%   For the drop's spring compression rate you need the derivative along the
%   drop, dH/dtau = H_t + xdot_p*Hx + ydot_p*Hy  (Galilean-consistent).
N  = W.nx*W.ny;
ex = exp(1i*W.kx*xp).';           % nx x 1
ey = exp(1i*W.ky*yp).';           % 1 x ny
H  = real(ey*(W.Hhat)*ex)/N;
Hx = real(ey*(1i*W.KX.*W.Hhat)*ex)/N;
Hy = real(ey*(1i*W.KY.*W.Hhat)*ex)/N;
muH = real(ey*(W.MU.*W.Hhat)*ex)/N;
Ht = -W.Sfun(xp)*W.Ufun(yp)*Hx - muH;
end
