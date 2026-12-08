function df = funct_coupled(t,f,param)
%
D=param{1}; C=param{2}; Bo=param{3};
Omega=param{4}; Gamma=param{5}; Ch=param{6}; Oha=param{7};
%
z=f(1); w=f(2); x=f(3); u=f(4); y=f(5); v=f(6);
%
zb=-Gamma*Bo/(Omega^2)*sin(Omega*t);
zbdot=-Gamma*Bo/(Omega)*cos(Omega*t);
[h,hx,hy,hdot] = funct_wave(t,x,y,param);
% h=0; hdot=0;
%
Fn=heaviside(-(z-zb-h)).*(-D*(w-zbdot-hdot)-C.*(z-zb-h));
%
df = zeros(6,1); % as column vector
df(1) = w;
df(2) =  -Bo + Fn;
df(3) = u;
df(4) = -(Ch*Fn+9/2*Oha)*u-Fn*(hx);
df(5) = v;
df(6) = -(Ch*Fn+9/2*Oha)*v-Fn*(hy);
%
end

