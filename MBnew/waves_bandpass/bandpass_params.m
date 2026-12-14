%BANDPASS_PARAMS  Coefficients of the Faraday band-pass wave model
% (J. Been, "Faraday band-pass model", eqs. 3-9 and 35), in Faraday units.
%
% Script: runs in the caller's workspace. Call it after faraday_params.
%
% Needs:  rho_o, sigma, g, mu_o, omega, ratio   physical parameters (SI)
%         k_F, L, T, Rd, Omega, tauf             from faraday_params
%
% Viscosity: the effective kinematic viscosity nu_e = 0.8*nu is used in place
% of the bare one (Walker_Flow_Model_Derivation.pdf, Table 1). For 20 cSt at
% 80 Hz this puts the band-pass threshold at about 4.28 g, close to the
% measured one, where the bare viscosity gives about 5.3 g.
%
% Memory: all coefficients are evaluated at Gamma_bp = ratio*Gammaf_bp, i.e.
% at the same fraction of the threshold as the drop's bath forcing
% (FaradayBandpass_Model.pdf, sec 2.1). The memory then follows from mu_C.
%
% Gives:  Gammaf_bp   band-pass Faraday threshold (eq. 35, with nu_e)
%         Gamma_bp    forcing used in the band-pass decay rate (= ratio*Gammaf_bp)
%         kC          k_C   (eq. 7)        [1/lambda_F]
%         muC         mu_C  (eq. 4)        [1/T_F]
%         mupp        mu''_C (eq. 5)       [lambda_F^2/T_F]
%         Me_bp       band-pass memory 1/(muC*tauf)
%         Aprefac_bp  wave amplitude per impact:
%                     A_n = Aprefac_bp * int F_N(s) sin(Omega*s/2) ds
%
% Phase convention: the drop model drives the bath as zb'' = Gamma*G*sin(Omega*t),
% the PDF as cos(omega_0*t). Shifting time by pi/(2*Omega) turns the PDF's
% eta = cos(omega_0 t/2 + pi/4) H and source int F_N cos(omega_0 s/2 - pi/4) ds
% into h = cos(Omega*t/2)*H and int F_N sin(Omega*s/2) ds, the same convention
% as the old wave model.
%
% Amplitude: eq. (6) with (18)-(19) gives a jump in H-hat of S_C*T_F per Faraday
% period, A = 2*k_C/(rho*omega_0) * int F_N sin(...) ds. With F_N per unit drop
% mass in L/T^2 and A in L^3 this is A = 2*kC*m/Omega * int ..., m = 4*pi/3*Rd^3.
%
% The drop's own bath forcing stays Gamma = ratio*Gammaf: Gamma_bp only sets
% the decay rate of the waves.

nu_bp = 0.8*mu_o/rho_o;                              % effective kinematic viscosity nu_e = 0.8*nu [m^2/s]
om_k  = @(k) sqrt(k.*(g + sigma*k.^2/rho_o));        % dispersion relation, eq. (9)
del_k = @(k) omega*((om_k(k)/omega).^2 - 1/4);       % eq. (8)
klo = 0.5*k_F; khi = 1.5*k_F;                        % annulus, as in the Python model
fopt = optimset('TolX',1e-10*k_F);
%
% Faraday threshold, eq. (35)
[~, Gammaf_bp] = fminbnd(@(k) 2*omega./(g*k).*sqrt((2*nu_bp*k.^2).^2 + del_k(k).^2), klo, khi, fopt);
Gamma_bp = ratio*Gammaf_bp;
%
% Total decay rate, eqs. (4) and (7), at Gamma_bp. Outside the resonance
% tongue (f^2 < delta^2) mu is set to 2*nu*k^2, above the in-tongue values,
% so the minimum is unchanged.
f_k  = @(k) g*Gamma_bp*k/(2*omega);
rad  = @(k) f_k(k).^2 - del_k(k).^2;
mu_k = @(k) 2*nu_bp*k.^2 - sqrt(max(rad(k),0));
[kC_SI, muC_SI] = fminbnd(mu_k, klo, khi, fopt);
%
% Curvature, eq. (5): 5-point central difference, as in parameters.py
hk = 1e-3*kC_SI; kk = kC_SI + (-2:2)*hk;
if any(rad(kk) < 0)
    error('bandpass_params: finite-difference stencil leaves the resonance tongue');
end
mv = mu_k(kk);
mupp_SI = (-mv(1) + 16*mv(2) - 30*mv(3) + 16*mv(4) - mv(5))/(12*hk^2);
if mupp_SI <= 0
    error('bandpass_params: the total-decay curvature mu''''_C is not positive');
end
%
% Faraday units
kC   = kC_SI*L;
mupp = mupp_SI*T/L^2;
muC  = muC_SI*T;
if muC <= 0
    error('bandpass_params: mu_C <= 0, the bath is above the band-pass Faraday threshold');
end
Me_bp = 1/(muC*tauf);
%
Aprefac_bp = 2*kC*(4*pi/3*Rd^3)/Omega;
