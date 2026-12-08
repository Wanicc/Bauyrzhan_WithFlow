function plot_wavefield(t,x,y,param)

w=2.5*2*pi/param{10}; % half-width: 2.5 Faraday wavelengths
[X,Y]=meshgrid(linspace(x-w,x+w,50),linspace(y-w,y+w,50));

H=zeros(size(X));
for ii = 1:size(X,1)
    for jj=1:size(X,2)
        [h,hx,hy] = funct_wave(t,X(ii,jj),Y(ii,jj),param);
        H(ii,jj)=h;
        Hx(ii,jj)=hx;
        Hy(ii,jj)=hy;
    end
end

surf(X,Y,H)
shading interp
alpha(.5)
end