function Wa = wave_active(W)
%WAVE_ACTIVE  Compact copy of the wave field for fast point evaluation.
%   Keeps only the Fourier modes inside the band-pass annulus (W.mask, about
%   10% of the grid), as column vectors. Hhat is zero outside the annulus, so
%   nothing is lost. Evaluate with funct_wave_bp.
m = W.mask(:);
Wa.kx   = W.KX(m);
Wa.ky   = W.KY(m);
Wa.MU   = W.MU(m);
Wa.Hhat = W.Hhat(m);
Wa.N    = W.nx*W.ny;     % ifft2 normalisation, as in wave_eval
Wa.t    = W.t;
Wa.Ufun = W.Ufun;
Wa.Sfun = W.Sfun;
end
