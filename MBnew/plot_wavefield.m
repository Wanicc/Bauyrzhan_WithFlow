function plot_wavefield(t,x,y,param)

[X,Y]=meshgrid(linspace(x-30,x+30,50),linspace(y-30,y+30,50));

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