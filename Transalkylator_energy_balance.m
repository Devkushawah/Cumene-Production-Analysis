% Cumene Column Energy Balance (total condenser, partial reboiler)
clc; clear;

% ---------------------------
% Inputs (kmol/year, kJ/kmol)
% Values from report calculations
% ---------------------------
F   = 1591652.356;     % Feed to column (kmol/yr)
D   = 1444621.945;     % Distillate (cumene) (kmol/yr)
B   = 147030.411;      % Bottoms (DIPB) (kmol/yr)
R   = 3.0;             % Reflux ratio L/D [cite: 563]
HV_cond  = 45.10e3;    % Latent heat at condenser (kJ/kmol), cumene @ 152.6 C
HVap_reb = 56.5e3;     % Latent heat at reboiler (kJ/kmol), mixture @ 210.5 C

% ---------------------------
% Derived flow rates
% ---------------------------
L  = R * D;                 % Reflux liquid (kmol/yr)
VR = L + D;                 % Condenser vapor load (kmol/yr) = (R+1)*D

% --- CORRECTED LINE ---
% The reboiler boilup rate (VS) is calculated from an overall
% energy balance, which simplifies to VS = L + F - B for a
% saturated liquid feed.
VS = F + L - B;             % Reboiler boilup (kmol/yr)

% ---------------------------
% Duties (kJ/year)
% ---------------------------
Qcond_kJyr = HV_cond  * VR;   % Condenser duty
QR_kJyr    = HVap_reb * VS;   % Reboiler duty

% ---------------------------
% Convert to per hour basis
% ---------------------------
conv_factor = 1 / 8760;       % 1 year = 8760 hours
Qcond_kJhr = Qcond_kJyr * conv_factor;
QR_kJhr    = QR_kJyr    * conv_factor;

% ---------------------------
% Also convert to MW (for intuition)
% ---------------------------
Qcond_MW = Qcond_kJhr / 3600 / 1000;   % (kJ/h) / 3600 s/h / 1000 = MW
QR_MW    = QR_kJhr    / 3600 / 1000;

% ---------------------------
% Display results (kJ/h and MW)
% -------------------- -------
fprintf('Condenser duty  Qcond = %.5e kJ/h  (%.3f MW)\n', Qcond_kJhr, Qcond_MW);
fprintf('Reboiler duty   QR    = %.5e kJ/h  (%.3f MW)\n', QR_kJhr,    QR_MW);