Ewp=[];

for Rmax=(1:200)*Rd % 1 to 200 drop radii, as before

% Rmax=200;
    Nmax=round(Rmax/(0.05*lambda));
    
    [Xgrid,Ygrid] = meshgrid(linspace(xpvec(1)-Rmax,xpvec(1)+Rmax,Nmax),linspace(ypvec(1)-Rmax,ypvec(1)+Rmax,Nmax));
    Hgrid=zeros(size(Xgrid));
    
    for i=1:size(Xgrid,1)
        for j=1:size(Xgrid,2)
            [h,~,~,~] = funct_wave(tpvec(1),Xgrid(i,j),Ygrid(i,j),param);
            Hgrid(i,j)=h;
        end
    end

    Ewp=[Ewp;sum(sum(1/2*rho_o*g*L^2.*Hgrid.^2))];
end