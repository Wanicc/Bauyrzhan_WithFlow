function W = wave_init(P)
%WAVE_INIT  Faraday band-pass wave field on a channel grid (lab frame).
%
%   Physical wave height:   h(x,y,tau) = cos(2*pi*tau + phase0) * H(x,y,tau)
%   Envelope equation:      H_t + S(x) U(y) H_x = -mu(|grad|) H - sigma(y) H
%                                            + sum_i A_i delta(t-t_i) delta(x-x_i)
%
%   Units: lengths in lambda_F, times in T_F (so kF = 2*pi).
%
%   P fields (all required unless noted):
%     Lx      periodic length in x
%     w       channel half-width: the flow U(y) lives in |y| <= w
%             set P.walls = false for a free bath of width Ly = 4*w (periodic)
%     dx, dy  grid spacing (lambda_F/8 or finer; dy is checked, see below)
%     muC     decay rate at kC            = 1/Me
%     mupp    curvature of mu(k) at kC    (lambda_F^2/T_F)
%     Ufun    handle, surface flow U(y) along x, for |y| <= w
%     Sfun    (optional) handle, scale of the flow along x: the flow is
%             S(x)*U(y), periodic in x with period Lx (a sloped bath at
%             constant flux, see core/sloped_bath.m). Default: S = 1.
%     dt      wave time step (e.g. 1/20)
%     kmin,kmax (optional) annulus limits, default 0.5*kF and 1.5*kF
%     kC      (optional) centre of mu(k), PDF eq. (3); default kF
%     walls   (optional) default true
%     wall_bc (optional) 'neumann' (default, dH/dy = 0) or 'dirichlet' (H = 0)
%             at the reflecting walls y = +-wd (see sponge)
%     sponge  (optional) struct with fields
%               d      layer thickness [lambda_F]
%               sigma  peak damping rate sigma_max [1/T_F]
%               p      ramp exponent (default 3)
%             Absorbing layers (the experiment's beaches) outside the channel:
%             the reflecting walls move out to y = +-wd, wd = w + d, and
%                 sigma(y) = sigma*(max(|y| - w, 0)/d)^p,   U = 0 for |y| > w,
%             as in the strobed FBP model (monochromatic-decay-diffusion-model,
%             code/faraday_band_pass/sponge.py). Without a sponge wd = w.
%
%   Walls are imposed by mirror images: the y-period is 4*wd, the channel
%   [-wd, wd] and its mirror image across y = wd. Neumann walls take an even
%   image, Dirichlet walls an odd one (wave_add_impact). U(y) and sigma(y)
%   are even about the walls, and mu(|k|) is isotropic, so the solver keeps
%   the parity of the initial field.
%
%   Flow that varies along x (Sfun): the advection is split as
%   U(y) d/dx (exact per row, as without Sfun) plus (S(x)-1) U(y) d/dx,
%   integrated with RK4 pseudo-spectrally (wave_step). With S = 1 the solver
%   is unchanged.

if ~isfield(P,'walls'), P.walls = true; end
if ~isfield(P,'wall_bc') || isempty(P.wall_bc), P.wall_bc = 'neumann'; end
if ~isfield(P,'sponge'), P.sponge = []; end
kF = 2*pi;
if ~isfield(P,'kC'), P.kC = kF; end
if ~isfield(P,'kmin'), P.kmin = 0.5*kF; end
if ~isfield(P,'kmax'), P.kmax = 1.5*kF; end
P.wall_bc = lower(P.wall_bc);
if ~any(strcmp(P.wall_bc, {'neumann','dirichlet'}))
    error('wave_init: wall_bc must be ''neumann'' or ''dirichlet''');
end
if ~isempty(P.sponge)
    if ~P.walls, error('wave_init: a sponge needs walls (P.walls = true)'); end
    if ~isfield(P.sponge,'p'), P.sponge.p = 3; end
    if P.sponge.d <= 0 || P.sponge.sigma < 0
        error('wave_init: sponge needs d > 0 and sigma >= 0');
    end
    wd = P.w + P.sponge.d;
else
    wd = P.w;
end

nx = round(P.Lx/P.dx);
ny = round(4*wd/P.dy);           % y-period 4*wd: walls by mirror images
W.dx = P.Lx/nx;  W.dy = 4*wd/ny;
W.nx = nx; W.ny = ny; W.w = P.w; W.wd = wd; W.walls = P.walls; W.kF = kF;
W.wall_bc = P.wall_bc; W.sponge = P.sponge;
W.x = (0:nx-1)*W.dx;                       % row vector
% Row j of ifft(Hhat) lies at y = (j-1)*dy: the Fourier phases exp(-i k.x) of
% wave_add_impact and wave_eval use absolute coordinates, so the y-period
% [0, 4wd) holds the domain [-wd, wd] (rows 0..wd and 3wd..4wd) and its
% mirror image (wd..3wd). Walls at y = +-wd lie on nodes when wd/dy is an integer.
W.y = ((0:ny-1)*W.dy).';                   % column vector, row positions

kx = 2*pi/P.Lx   * [0:floor((nx-1)/2), -floor(nx/2):-1];
ky = 2*pi/(4*wd) * [0:floor((ny-1)/2), -floor(ny/2):-1];
W.kx = kx; W.ky = ky.';
[KX,KY] = meshgrid(kx, ky);                % ny x nx
K = hypot(KX,KY);
W.KX = KX; W.KY = KY;
W.mask = (K > P.kmin) & (K < P.kmax);
W.MU   = P.muC + 0.5*P.mupp*(K - P.kC).^2; % band-pass decay rate
W.MU(~W.mask) = 0;
W.muC = P.muC; W.mupp = P.mupp;

% Resolution: the grid must hold the whole annulus with some margin, also
% for the products U(y)*H and sigma(y)*H (cf. print_scales in the FBP model).
kxmax = pi/W.dx; kymax = pi/W.dy;
if min(kxmax, kymax) < 1.6/1.5*P.kmax
    error(['wave_init: grid too coarse, k_max = (%.2f, %.2f) kF in (x, y) for an ' ...
           'annulus up to %.2f kF; use dx, dy <= lambda_F/8'], kxmax/kF, kymax/kF, P.kmax/kF);
end

% flow profile and sponge rate at the row positions. With walls: fold y onto
% the domain [-wd, wd] (even about each wall). Without walls: U on the
% periodic interval [-2w, 2w).
if P.walls
    yy = mod(W.y + wd, 4*wd) - wd;         % in [-wd, 3wd)
    im = yy > wd;
    yy(im) = 2*wd - yy(im);                % image half -> [-wd, wd]
    W.Uy = P.Ufun(min(max(yy,-P.w),P.w)) .* (abs(yy) <= P.w);  % no flow in a sponge
else
    yy = mod(W.y + 2*P.w, 4*P.w) - 2*P.w;  % in [-2w, 2w)
    W.Uy = P.Ufun(yy);                     % ny x 1
end
W.sig = zeros(ny,1);
if ~isempty(P.sponge)
    W.sig = P.sponge.sigma * (max(abs(yy) - P.w, 0)/P.sponge.d).^P.sponge.p;
end
W.yfold = yy;
W.Ufun = P.Ufun;
% flow along x: S(x)*U(y), split into the exact part U(y) and the rest
W.Sfun = @(x) ones(size(x));
W.varflow = false;
if isfield(P,'Sfun') && ~isempty(P.Sfun)
    W.Sfun = P.Sfun;
    dS = P.Sfun(W.x) - 1;                  % 1 x nx
    if any(abs(dS) > 1e-12)
        W.varflow = true;
        W.dU = W.Uy * dS;                  % ny x nx, (S(x)-1)*U(y) on the grid
        W.ikx = 1i*kx;
        % explicit RK4 for i*k*dU: stable for dt*max|dU|*kmax_grid < 2.8
        cfl = P.dt/2 * max(abs(W.dU(:))) * pi/W.dx;
        if cfl > 1
            error('wave_init: flow variation too strong for dt (dt/2*max|dU|*pi/dx = %.2f > 1)', cfl);
        end
    end
end
W.dt = P.dt;
W.damp   = exp(-W.MU*P.dt) .* W.mask;      % exact damping over dt
% exact half-step advection and sponge damping, per row (ny x nx)
W.advH   = exp(-(1i * W.Uy * kx + W.sig) * P.dt/2);
W.Hhat = zeros(ny, nx);                    % fft2 coefficients of H
W.t = 0;
end
