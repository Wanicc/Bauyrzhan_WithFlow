function W = wave_init(P)
%WAVE_INIT  Faraday band-pass wave field on a channel grid (lab frame).
%
%   Physical wave height:   h(x,y,tau) = cos(2*pi*tau + phase0) * H(x,y,tau)
%   Envelope equation:      H_t + U(y) H_x = -mu(|grad|) H + sum_i A_i delta(t-t_i) delta(x-x_i)
%
%   Units: lengths in lambda_F, times in T_F (so kF = 2*pi).
%
%   P fields (all required unless noted):
%     Lx      periodic length in x
%     w       channel half-width (walls at y = +-w, Neumann dH/dy = 0)
%             set P.walls = false for a free bath of width Ly = 4*w (periodic)
%     dx, dy  grid spacing (lambda_F/8 or finer)
%     muC     decay rate at kF            = 1/Me
%     mupp    curvature of mu(k) at kF    (lambda_F^2/T_F)
%     Ufun    handle, surface flow U(y) along x, for |y| <= w
%     dt      wave time step (e.g. 1/20)
%     kmin,kmax (optional) annulus limits, default 0.5*kF and 1.5*kF
%     kC      (optional) centre of mu(k), PDF eq. (3); default kF
%     walls   (optional) default true

if ~isfield(P,'walls'), P.walls = true; end
kF = 2*pi;
if ~isfield(P,'kC'), P.kC = kF; end
if ~isfield(P,'kmin'), P.kmin = 0.5*kF; end
if ~isfield(P,'kmax'), P.kmax = 1.5*kF; end

nx = round(P.Lx/P.dx);
ny = round(4*P.w/P.dy);          % y-period 4w: Neumann walls by even images
W.dx = P.Lx/nx;  W.dy = 4*P.w/ny;
W.nx = nx; W.ny = ny; W.w = P.w; W.walls = P.walls; W.kF = kF;
W.x = (0:nx-1)*W.dx;                       % row vector
W.y = (-P.w + (0:ny-1)*W.dy).';            % column vector, walls on nodes

kx = 2*pi/P.Lx   * [0:floor((nx-1)/2), -floor(nx/2):-1];
ky = 2*pi/(4*P.w)* [0:floor((ny-1)/2), -floor(ny/2):-1];
W.kx = kx; W.ky = ky.';
[KX,KY] = meshgrid(kx, ky);                % ny x nx
K = hypot(KX,KY);
W.KX = KX; W.KY = KY;
W.mask = (K > P.kmin) & (K < P.kmax);
W.MU   = P.muC + 0.5*P.mupp*(K - P.kC).^2; % band-pass decay rate
W.MU(~W.mask) = 0;
W.muC = P.muC; W.mupp = P.mupp;

% flow profile on the extended y-grid (even about each wall => period 2w)
if P.walls
    yy = mod(W.y + P.w, 2*P.w) - P.w;
else
    yy = W.y;
end
W.Ufun = P.Ufun;
W.Uy = P.Ufun(yy);                         % ny x 1
W.dt = P.dt;
W.damp   = exp(-W.MU*P.dt) .* W.mask;      % exact damping over dt
W.advH   = exp(-1i * W.Uy * kx * P.dt/2);  % exact half-step advection, per row (ny x nx)
W.Hhat = zeros(ny, nx);                    % fft2 coefficients of H
W.t = 0;
end
