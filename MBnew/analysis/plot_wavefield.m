function [X,Y,H] = plot_wavefield(t,x,y,param,ylims)
%PLOT_WAVEFIELD  Wave height around (x,y) at time t, as a surface (use view(2)).
%   The window is x +- 2.5 lambda_F and y +- 2.5 lambda_F; pass ylims = [ymin ymax]
%   for another y-range (e.g. the whole channel and its beaches).

w=2.5*2*pi/param{10}; % half-width: 2.5 Faraday wavelengths
if nargin < 5 || isempty(ylims), ylims = [y-w, y+w]; end
[X,Y]=meshgrid(linspace(x-w,x+w,50),linspace(ylims(1),ylims(2),50));

H=zeros(size(X));
for ii = 1:size(X,1)
    for jj=1:size(X,2)
        H(ii,jj) = funct_wave(t,X(ii,jj),Y(ii,jj),param);
    end
end

surf(X,Y,H)
shading interp
alpha(.5)
if nargout == 0, clear X Y H; end
end
