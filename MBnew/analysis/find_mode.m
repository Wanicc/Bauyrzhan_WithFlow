function [m,n] = find_mode(zcont,Omega,tcont,tpvec)

m = 0;

t = tcont.*Omega./(2*pi);
Fs = length(t)/(t(end)-t(1));                       % Sampling frequency                    
%T = 1/Fs;                                           % Sampling period       
L = length(tcont);                                  % Length of signal

f_z = fft(zcont);                                   %Fourier transform of droplet height

P2 = abs(f_z/L);
P1 = P2(1:round(L/2+1));
P1(2:end-1) = 2*P1(2:end-1);

f = Fs/L*(0:(L/2));

f(1:round(length(L)/5))

sgf_sm = sgolayfilt(P1, 10, 101);

% figure(2)
% plot(f(1:2000),P1(1:2000))
% hold on
% plot(f(1:2000),sgf_sm(1:2000))

%[maxm,argmax] = max(P1(5:end));

[pks,locs] = findpeaks(P1(5:end));

for i=1:length(pks)
    if pks(i) > 0.2
        m = round(1/f(locs(i)));
        break
    end
end

if m == 0
    disp('chaotic bouncing')
end

tvec = tpvec.*Omega./(2*pi);

s = 0;
q = 25; %number of periods you evaluate bounce number over

for j=0:length(tvec)-1
    if max(t)-q*m < tvec(length(tvec) - j)
        s = s+1;
    end
end

n = round(s/q);