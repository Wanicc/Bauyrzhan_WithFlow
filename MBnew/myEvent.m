function [value, isterminal, direction] = myEvent(t,f,param)
% we define two events.
% at minimum, dydx = 0, direction = 1 event function is increasing after
% the minimum.
%
% at maximum, dydx = 0, direction = -1 event function is decreasing after
% the maximum
%
% We create a vector for each output.
Bo=param{3}; Omega=param{4}; Gamma=param{5};
%
z=f(1); w=f(2); x=f(3); u=f(4); y=f(5); v=f(6);
%
zb=-Gamma*Bo/(Omega^2)*sin(Omega*t);
[h,~,~,~] = funct_wave(t,x,y,param);

habove=(z-zb-h);

value = habove; % this is the derivative
isterminal = 1;   % stop the integration
direction = 1;
end