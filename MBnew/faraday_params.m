%FARADAY_PARAMS  Dimensionless model parameters, scaled by the Faraday
% wavelength and Faraday period.
%
% Script: runs in the caller's workspace. Call it after the physical
% parameters are set (and again whenever Gamma changes).
%
%   Length scale  L = lambda_F            (x = 1 is one Faraday wavelength)
%   Time scale    T = T_F = 1/f_F = 2/freq (tau = 1 is one Faraday period)
%
% Needs:  rho_o, sigma, g, mu_o, mu_a, freq, R   physical parameters (SI)
%         D, C, Ch       drop contact/drag constants, defined with R and
%                        omega_d as in Table I of Primkulov et al. (2025)
%         Gamma, Gammaf  driving acceleration and Faraday threshold (in g)
%
% The wave/bath parameters (kf, Omega, tauf, G, epsilon, Me, xi) depend only
% on the fluid and the driving, not on R. The drop radius still enters the
% model through the drop's mass and contact model: D_F, C_F, Ch_F, Oha_F
% and Aprefac depend on R (Rd sets the initial height and solver tolerances).

%------------------------------------------
% Faraday scales (independent of R)
omega    = 2*pi*freq;                       % angular driving frequency [rad/s]
T_F      = 2/freq;                          % Faraday period [s], f_F = freq/2
l_c      = sqrt(sigma/(rho_o*g));           % capillary length [m], used only to solve the dispersion relation
k_F      = funct_dispersion(1,omega*sqrt(rho_o*l_c^3/sigma))/l_c;  % Faraday wavenumber [1/m]
lambda_F = 2*pi/k_F;                        % Faraday wavelength [m]
%
L = lambda_F;   % length scale
T = T_F;        % time scale
%
%------------------------------------------
% Wave properties (fluid and driving only)
Oh_c    = mu_o/sqrt(sigma*rho_o*l_c);
m_e     = effective_viscosity_multiplier(a_calculator(Oh_c,k_F*l_c,1));
nu_e    = m_e*mu_o/rho_o;                            % effective kinematic viscosity [m^2/s]
epsilon = nu_e*omega*k_F/(3*sigma*k_F^2/rho_o + g);  % = Ohe*Omega*kf/(3kf^2+Bo) in drop units
k_c     = k_F*(1-epsilon^2);
T_d     = 1/(nu_e*k_c^2);                            % wave decay time [s]
Me      = T_d/(T_F*(1-Gamma/Gammaf));                % memory parameter
beta    = nu_e*(1+2*epsilon^2)/(2*epsilon^2);        % [m^2/s]
%
%------------------------------------------
% Drop properties (depend on R)
omega_d = sqrt(sigma/(rho_o*R^3));   % drop natural frequency [rad/s]
Bo      = rho_o*g*R^2/sigma;         % Bond number (reference only, not used in the ODEs)
Oh      = mu_o/sqrt(sigma*rho_o*R);
Oha     = mu_a/sqrt(sigma*rho_o*R);
%
%------------------------------------------
% Dimensionless parameters in Faraday units
kf    = k_F*L;          % Faraday wavenumber (= 2*pi)
Omega = omega*T;        % driving frequency  (= 4*pi)
tauf  = T_F/T;          % Faraday period     (= 1)
G     = g*T^2/L;        % gravity; the bath moves as zb = -Gamma*G/Omega^2*sin(Omega*tau)
Rd    = R/L;            % drop radius
wT    = omega_d*T;      % drop natural frequency
D_F   = D*wT;           % vertical damping:  FN = -D_F*(dz/dtau) - C_F*z
C_F   = C*wT^2;         % vertical spring
Ch_F  = Ch/(Rd*wT);     % horizontal drag from impacts
Oha_F = Oha*wT;         % air drag, enters as 9/2*Oha_F
beta1 = beta*T/L^2;
%
% Wave amplitude per impact: A_n = Aprefac * int F_N(s) sin(Omega*s/2) ds.
% Equals 4/3*sqrt(2*pi*Ohe)*kf^3/(3kf^2+Bo) of the drop-unit model, converted.
Aprefac = 4/3*sqrt(2*pi*nu_e*T)*rho_o*R^3*k_F^3/((3*sigma*k_F^2+rho_o*g)*T^2);
%
% Spatial damping coefficient, following Couchman, Turton & Bush (JFM 2019),
% Table 1 and eq. (B 6): xi_d = 2*sqrt(beta_C/(T_F*Me)) [1/m], where
% beta_C = 2eps^2/(nu_e*(1+2eps^2)) = 1/beta. Converted to units of 1/L.
% (Table I of Primkulov et al. 2025 gives half of Couchman's value, and the
% drop-unit code read it in units of 1/R instead of 1/kF.)
xi = 2*L/sqrt(beta*T_F*Me);
