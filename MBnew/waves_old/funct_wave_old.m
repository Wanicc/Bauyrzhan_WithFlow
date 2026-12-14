function [h,hx,hy,hdot] = funct_wave_old(tp,xp,yp,param)
%FUNCT_WAVE_OLD  Primkulov et al. (2025) wave kernel: a sum of spatially
% damped J0 waves, one per past impact. Called through core/funct_wave.m.
Omega=param{4}; Me=param{8}; tauf=param{9}; kf=param{10};
tpvec=param{11}; xpvec=param{12}; ypvec=param{13}; A=param{14};
xi=param{16};
rc=1/kf; % radius where the damped kernel switches on: 1/kF (Couchman et al. 2019, eq. B 6)
%
rn=sqrt((xp-xpvec(:)).^2+(yp-ypvec(:)).^2);
rn(rn==0)=eps;
%
inds=abs(tp-tpvec)<tauf/100;
%
spatial_damping=true; % spatial damping 
%
if spatial_damping==false
    %-------------------------------------
    % no spatial damping
    if sum(~inds)==0
        h=0; hx=0; hy=0; hdot=0;
    else
        J0=besselj(0,kf.*rn);
        J1=besselj(1,kf.*rn);
        %
        temp = A.*cos(Omega.*(tp)./2).*exp(-(tp-tpvec)./(Me*tauf))./sqrt(tp-tpvec).*heaviside(tp-tpvec);
        h = temp.*J0;
        hdot = -h.*(Omega./2.*tan(Omega*(tp)/2)+1/(tauf*Me)+1/2./(tp-tpvec)); % d/dtau of cos*exp(-age/(tauf*Me))/sqrt(age)
        %
        hx = -temp.*J1.*kf.*(xp-xpvec(:))./rn;
        hy = -temp.*J1.*kf.*(yp-ypvec(:))./rn;
        %
        h=sum(h(~inds)); hdot=sum(hdot(~inds));
        hx=sum(hx((~inds)&(~isnan(hx)))); hy=sum(hy((~inds)&(~isnan(hy)))); 
        %
        if isnan(h)||isnan(hx)||isnan(hy)
            'check here'
        end
    end
else
    %-------------------------------------
    % spatial damping
    if sum(~inds)==0
        h=0; hx=0; hy=0; hdot=0;
    else
        J0=besselj(0,kf.*rn);
        J1=besselj(1,kf.*rn);
        K1=besselk(1,xi.*rn);
        K0=besselk(0,xi.*rn);
    
        temp = A.*cos(Omega.*(tp)./2).*exp(-(tp-tpvec)./(Me*tauf))./sqrt(tp-tpvec).*heaviside(tp-tpvec);
        h = temp.*J0.*(1+(xi.*rn.*K1-1).*exp(-(rc./rn).^2));
        hdot = -h.*(Omega./2.*tan(Omega*(tp)/2)+1/(tauf*Me)+1/2./(tp-tpvec)); % d/dtau of cos*exp(-age/(tauf*Me))/sqrt(age)
        %
        tempB=temp.*...
            (kf.*J1.*(1+(rn.*xi.*K1-1).*exp(-(rc./rn).^2))-...
              (exp(-(rc./rn).^2)./rn.^3).*J0.*(-2*rc^2-rn.^4*xi.^2.*K0+2*rc^2.*rn.*xi.*K1));
        %--------------------------------------
        %
        hx = -((xp-xpvec(:))./rn).*tempB;
        hy = -((yp-ypvec(:))./rn).*tempB;
        %
        h=sum(h(~inds)); hdot=sum(hdot(~inds));
        hx=sum(hx((~inds)&(~isnan(hx)))); hy=sum(hy((~inds)&(~isnan(hy))));     %
        if isnan(h)||isnan(hx)||isnan(hy)
            'check funct_wave'
        end
    end
end

end