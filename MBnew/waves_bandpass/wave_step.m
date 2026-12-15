function W = wave_step(W)
%WAVE_STEP  Advance the envelope H by one step W.dt (Strang splitting).
%   Advection by U(y) is exact per row (Fourier in x); damping mu(|k|) is
%   exact in 2D Fourier space.  Second-order in dt; the only splitting error
%   comes from the commutator of U(y)d/dx with mu(|grad|) (i.e. from shear).
%   A sponge damping sigma(y) (wave_init) is exact per row, like the
%   advection, and is part of W.advH.
Hx = ifft(W.Hhat, [], 1);          % (y, kx)
Hx = Hx .* W.advH;
Hh = fft(Hx, [], 1) .* W.damp;
Hx = ifft(Hh, [], 1) .* W.advH;
W.Hhat = fft(Hx, [], 1);
W.t = W.t + W.dt;
end
