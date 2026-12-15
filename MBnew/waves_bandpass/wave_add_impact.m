function W = wave_add_impact(W, A, xi, yi, ti)
%WAVE_ADD_IMPACT  Add the standing wave of one impact to the envelope.
%   A      amplitude in band-pass normalisation (see note below)
%   xi,yi  impact location (force-weighted, as in Primkulov)
%   ti     impact time (force-weighted); must satisfy ti <= W.t.
%   The wave is inserted with its correct age W.t - ti: damped by
%   exp(-mu(k)*age) and carried age*S(xi)*U(yi) downstream (the local flow;
%   the age is less than one wave step after a bounce).
%
%   Normalisation: the band-pass kernel at the impact point is
%       H(0,t) = A * kF/sqrt(2*pi*mupp*t) * exp(-muC*t),
%   whereas Primkulov's Eq. (4) has A_P * t^(-1/2) * exp(-t/(T_F Me)).
%   So A = A_P * sqrt(2*pi*mupp)/kF  (with t^(-1/2) in the same time units).
age = W.t - ti;
if age < 0, error('wave_add_impact: impact time is after current wave time'); end
xc = xi + W.Sfun(xi)*W.Ufun(yi)*age;                      % centre drifts along its streamline
src = exp(-1i*(W.KX*xc + W.KY*yi));
if W.walls                                      % image across the wall y = +wd
    s_im = 1;                                   % Neumann: even image
    if strcmp(W.wall_bc,'dirichlet'), s_im = -1; end % Dirichlet: odd image
    src = src + s_im*exp(-1i*(W.KX*xc + W.KY*(2*W.wd - yi)));
end
W.Hhat = W.Hhat + A/(W.dx*W.dy) * src .* exp(-W.MU*age) .* W.mask;
end
