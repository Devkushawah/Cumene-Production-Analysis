clc; clear;

% Given values for benzene column (kmol/year)
D = 5.96885684e6;   % Distillate
B = 1.591652356e6;  % Bottoms
F = 7.560509202e6;  % Feed
L_over_D = 2;       % Reflux ratio (L/D)

% Enthalpy data (kJ/kmol)
HVap = 30.765e3;    % Vaporization enthalpy of benzene at bp
HF = 4.0e4;         % Feed enthalpy
HD = 5.725e4;       % Distillate enthalpy
HB = -1.673e4;      % Bottoms enthalpy

% Perform energy calculations (per year)
[Qcond_yr, Qreb_yr, VR_yr] = benzene_column_energy(D,B,F,L_over_D,HVap,HF,HD,HB);

% --- Convert from per year → per hour ---
conv_factor = 1 / 8760;

Qcond_hr = Qcond_yr * conv_factor;
Qreb_hr  = Qreb_yr  * conv_factor;
VR_hr    = VR_yr    * conv_factor;

% --- Display results in per hour units ---
fprintf('VR      = %.3e kmol/h\n', VR_hr);
fprintf('Qcond   = %.5e kJ/h\n', Qcond_hr);
fprintf('Qreb    = %.5e kJ/h\n', Qreb_hr);

% ============================================================
% Function Definition
% ============================================================
function [Qcond_kJ_per_yr, Qreb_kJ_per_yr, VR_kmol_per_yr] = ...
    benzene_column_energy(D_kmol_per_yr, B_kmol_per_yr, F_kmol_per_yr, ...
                           L_over_D, HVap_kJ_per_kmol, ...
                           HF_kJ_per_kmol, HD_kJ_per_kmol, HB_kJ_per_kmol)
% BENZENE_COLUMN_ENERGY
% Energy balance for a total condenser + partial reboiler.
% All flows in kmol/yr, enthalpies in kJ/kmol. Returns duties in kJ/yr.
%
% Equations:
%   VR = L + D = (L/D + 1) * D
%   Qcond = HVap * VR
%   Qreb  = -F*HF + D*HD + B*HB + Qcond

% Vapor rate leaving top (to condenser)
VR_kmol_per_yr = (L_over_D + 1) * D_kmol_per_yr;

% Condenser duty (total condenser)
Qcond_kJ_per_yr = HVap_kJ_per_kmol * VR_kmol_per_yr;

% Reboiler duty (partial reboiler)
Qreb_kJ_per_yr  = -F_kmol_per_yr * HF_kJ_per_kmol ...
                  + D_kmol_per_yr * HD_kJ_per_kmol ...
                  + B_kmol_per_yr * HB_kJ_per_kmol ...
                  + Qcond_kJ_per_yr;
end

