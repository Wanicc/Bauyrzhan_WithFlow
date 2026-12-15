% Tests for the band-pass wave module (units: lambda_F, T_F).
clear; kF = 2*pi;
Me = 14.7; muC = 1/Me; mupp = 1.2;     % 95% memory, 20 cSt / 80 Hz values
fprintf('--- T1: free bath, no flow: grid kernel vs exact Hankel integral\n');
P = struct('Lx',40,'w',10,'dx',1/8,'dy',1/8,'muC',muC,'mupp',mupp, ...
           'Ufun',@(y) 0*y,'dt',1/20,'walls',false);
W = wave_init(P);
W = wave_add_impact(W, 1, 20, 10, 0);
nsteps = round(0.5*Me/P.dt);
for n = 1:nsteps, W = wave_step(W); end
t = W.t; r = linspace(0,6,61);
Hg = arrayfun(@(rr) wave_eval(W, 20+rr, 10), r);
k = linspace(0.5*kF,1.5*kF,4001); mu = muC + 0.5*mupp*(k-kF).^2;
Hex = arrayfun(@(rr) trapz(k, k.*besselj(0,k*rr).*exp(-mu*t))/(2*pi), r);
Has = kF/sqrt(2*pi*mupp*t)*exp(-muC*t)*besselj(0,kF*r).*exp(-r.^2/(2*mupp*t));
fprintf('  age %.2f T_F: max|grid-exact|/max = %.2e,  max|asymptotic-exact|/max = %.2e\n', ...
        t, max(abs(Hg-Hex))/max(abs(Hex)), max(abs(Has-Hex))/max(abs(Hex)));

fprintf('--- T2: late insertion (age bookkeeping) equals early insertion\n');
W2 = wave_init(P);
for n = 1:nsteps, W2 = wave_step(W2); end
W2 = wave_add_impact(W2, 1, 20, 10, 0);       % inserted at the end with age t
Hg2 = arrayfun(@(rr) wave_eval(W2, 20+rr, 10), r);
fprintf('  max diff = %.2e\n', max(abs(Hg2-Hg))/max(abs(Hg)));

fprintf('--- T3: uniform flow U=0.5 is an exact translation (Galilean)\n');
P3 = P; P3.Ufun = @(y) 0.5 + 0*y;
W3 = wave_init(P3); W3 = wave_add_impact(W3, 1, 20, 10, 0);
for n = 1:nsteps, W3 = wave_step(W3); end
Hg3 = arrayfun(@(rr) wave_eval(W3, 20+0.5*t+rr, 10), r);
fprintf('  max diff = %.2e\n', max(abs(Hg3-Hg))/max(abs(Hg)));

fprintf('--- T4: channel w=1.05, parabolic U, Neumann walls\n');
w = 1.05; Uc = 0.5;  % Uc in lambda_F/T_F (11.2 mm/s ~ 0.059)
Upar = @(y) Uc*(1-(y/w).^2);
for dt = [1/20 1/40]
    P4 = struct('Lx',70,'w',w,'dx',1/8,'dy',w/16,'muC',muC,'mupp',mupp, ...
                'Ufun',Upar,'dt',dt,'walls',true);
    W4 = wave_init(P4); tic;
    for n = 1:round(30/dt)          % 30 Faraday periods, impacts every T_F along y=0.3
        W4 = wave_step(W4);
        if abs(mod(W4.t,1)) < 1e-9 || abs(mod(W4.t,1)-1) < 1e-9
            W4 = wave_add_impact(W4, 1, 10+0.06*W4.t, 0.3, W4.t-0.3);
        end
    end
    el = toc;
    [H,Hx,Hy] = wave_eval(W4, 10+0.06*W4.t, 0.3);
    [~,~,Hyw] = wave_eval(W4, 10+0.06*W4.t, w);
    fprintf('  dt=1/%d: H=%.6f Hx=%.6f Hy=%.6f  dH/dy at wall=%.1e  (%d steps in %.2f s, grid %dx%d)\n', ...
            round(1/dt), H, Hx, Hy, Hyw, round(30/dt), el, W4.ny, W4.nx);
end
fprintf('--- T5: centred impact in channel gives Hy=0 on the centreline\n');
P5 = P4; W5 = wave_init(P5); W5 = wave_add_impact(W5,1,10,0,0);
for n=1:100, W5 = wave_step(W5); end
[~,~,Hy0] = wave_eval(W5, 10.7, 0); [H0] = wave_eval(W5, 10.7, 0);
fprintf('  Hy(0)/H = %.1e\n', Hy0/H0);

fprintf('--- T6: channel with parabolic flow: each impact drifts at its local U(y_i)\n');
w = 4; Uc = 0.5; Upar = @(y) Uc*(1-(y/w).^2);
P6 = struct('Lx',40,'w',w,'dx',1/8,'dy',1/8,'muC',muC,'mupp',mupp,'Ufun',Upar,'dt',1/20,'walls',true);
for yi = [0 2 -3]
    W6 = wave_init(P6); W6 = wave_add_impact(W6, 1, 10, yi, 0);
    for n = 1:40, W6 = wave_step(W6); end            % t = 2 T_F
    xs = linspace(8,14,601); H6 = arrayfun(@(x) wave_eval(W6,x,yi), xs);
    [~,i6] = max(H6);
    fprintf('  impact at y = %+g: centre moved %.3f, U(y_i)*t = %.3f\n', yi, xs(i6)-10, Upar(yi)*W6.t);
end

fprintf('--- T7: flow varying along x (sloped bath), S(x)*U(y)\n');
% (a) constant S = 2 through the RK4 path equals the exact translation at 2*U
P7 = P; P7.Ufun = @(y) 0.25 + 0*y; P7.Sfun = @(x) 2 + 0*x;
W7 = wave_init(P7); W7 = wave_add_impact(W7, 1, 20, 10, 0);
for n = 1:nsteps, W7 = wave_step(W7); end
Hg7 = arrayfun(@(rr) wave_eval(W7, 20+0.5*t+rr, 10), r);
fprintf('  (a) S = 2, U = 0.25 vs exact U = 0.5: max diff = %.2e\n', max(abs(Hg7-Hg))/max(abs(Hg)));
% (b) S(x) varying: time-step convergence of the full scheme
Lx7 = 40; S7 = @(x) 1 + 0.6*sin(2*pi*x/Lx7);
for dt = [1/10 1/20 1/40]
    Pb = P; Pb.Ufun = @(y) 0.5 + 0*y; Pb.Sfun = S7; Pb.dt = dt;
    Wb = wave_init(Pb); Wb = wave_add_impact(Wb, 1, 12, 10, 0);
    for n = 1:round(5/dt), Wb = wave_step(Wb); end
    Hb = arrayfun(@(xx) wave_eval(Wb, xx, 10), linspace(10,20,201));
    if dt == 1/10, Hb0 = Hb; elseif dt == 1/20, Hb1 = Hb; else, Hb2 = Hb; end
end
e1 = max(abs(Hb0-Hb2)); e2 = max(abs(Hb1-Hb2));
fprintf('  (b) dt 1/10 and 1/20 vs 1/40: errors %.2e, %.2e (ratio %.1f, 2nd order ~ 5)\n', e1, e2, e1/e2);
% (c) a wave packet drifts with the local flow: centre after t vs the
%     characteristic dx/dt = U*S(x)
[~,ib] = max(Hb2); xsb = linspace(10,20,201);
[~,xc] = ode45(@(tt,xx) 0.5*S7(xx), [0 5], 12);
fprintf('  (c) peak at x = %.3f, characteristic x(t) = %.3f (grid spacing 0.05)\n', xsb(ib), xc(end));
