function W = wave_step(W)
%WAVE_STEP  Advance the envelope H by one step W.dt (Strang splitting).
%   Advection by U(y) is exact per row (Fourier in x); damping mu(|k|) is
%   exact in 2D Fourier space.  Second-order in dt; the only splitting error
%   comes from the commutator of U(y)d/dx with mu(|grad|) (i.e. from shear).
%   A sponge damping sigma(y) (wave_init) is exact per row, like the
%   advection, and is part of W.advH.
%   Flow that varies along x (W.varflow, a sloped bath): the extra advection
%   (S(x)-1)U(y) d/dx is a half-step of RK4 on each side of the damping,
%   in the symmetric order A B D B A, so the scheme stays second order.
Hx = ifft(W.Hhat, [], 1);          % (y, kx)
Hx = Hx .* W.advH;
if W.varflow, Hx = adv_var(Hx, W, W.dt/2); end
Hh = fft(Hx, [], 1) .* W.damp;
Hx = ifft(Hh, [], 1);
if W.varflow, Hx = adv_var(Hx, W, W.dt/2); end
Hx = Hx .* W.advH;
W.Hhat = fft(Hx, [], 1);
W.t = W.t + W.dt;
end

function Hx = adv_var(Hx, W, h)
% one RK4 step of H_t = -dU(x,y) H_x, with Hx in (y, kx) representation
f = @(G) -fft(W.dU .* ifft(W.ikx .* G, [], 2), [], 2);
k1 = f(Hx);
k2 = f(Hx + h/2*k1);
k3 = f(Hx + h/2*k2);
k4 = f(Hx + h*k3);
Hx = Hx + h/6*(k1 + 2*k2 + 2*k3 + k4);
end
