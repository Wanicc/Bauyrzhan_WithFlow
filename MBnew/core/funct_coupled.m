function df = funct_coupled(t,f,param)
%
% parameters in Faraday units (see faraday_params.m)
D=param{1}; C=param{2}; G=param{3};
Omega=param{4}; Gamma=param{5}; Ch=param{6}; Oha=param{7};
%
% background flow S(x)*U(y) e_x and air-flow fraction (see main.m), and whether
% the compression rate uses dh/dtau along the drop (Walker_Flow_Model_Derivation eq. 7);
% S(x) is the flow scale along a sloped bath (core/sloped_bath.m), 1 on a flat bath
Ufun=param{21}; alpha_air=param{22}; hdot_along_drop=param{23}; Sfun=param{24};
%
z=f(1); w=f(2); x=f(3); u=f(4); y=f(5); v=f(6);
%
zb=-Gamma*G/(Omega^2)*sin(Omega*t);
zbdot=-Gamma*G/(Omega)*cos(Omega*t);
[h,hx,hy,hdot] = funct_wave(t,x,y,param);
% h=0; hdot=0;
%
% Compression rate, eq. (7): hdot from funct_wave is dh/dtau at a fixed lab
% point; along the drop dh/dtau = hdot + xdot.grad(h). With the band-pass
% waves this gives eq. (21): -Omega/2 sin H + cos[(xdot-U).grad H - mu H].
if hdot_along_drop
    hdot = hdot + u*hx + v*hy;
end
%
Fn=heaviside(-(z-zb-h)).*(-D*(w-zbdot-hdot)-C.*(z-zb-h));
%
% Horizontal drag, eq. (6): contact drag relative to the liquid surface,
% air drag relative to the air, which moves at alpha_air*U. U is along x only.
U = Sfun(x)*Ufun(y);
df = zeros(6,1); % as column vector
df(1) = w;
df(2) =  -G + Fn;
df(3) = u;
df(4) = -Ch*Fn*(u-U)-9/2*Oha*(u-alpha_air*U)-Fn*(hx);
df(5) = v;
df(6) = -(Ch*Fn+9/2*Oha)*v-Fn*(hy);
%
end

