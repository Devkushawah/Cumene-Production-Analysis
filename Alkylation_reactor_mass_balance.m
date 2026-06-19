function [Qcond_kJhr, QR_kJhr] = depropanizer_energy_balance()
% Reproduces the depropanizer duties used in the report.
% All flows are kmol/year, enthalpies kJ/kmol.
% Duties will be calculated in kJ/year, then converted to kJ/hr.

% ---------------------------
% Inputs (kmol/year, kJ/kmol)
% Values from CHE495FinalReport.pdf, Section 2.3.B
% ---------------------------
D = 60553.73652;           % kmol/yr (Distillate) [cite: 690]
F = 7327002.117;           % kmol/yr (Feed) [cite: 689]
B = F - D;                 % kmol/yr (Bottoms) [cite: 691]
conv_factor = 1 / 8760;    % 1 year = 8760 hours

% ---------------------------
% Reflux ratio and condenser
% ---------------------------
L_over_D = 3;              % Reflux Ratio [cite: 679]
VR = (L_over_D + 1) * D;   % Vapor rate to the condenser = L + D [cite: 681]
Hvap_propane = 18.77e3;    % kJ/kmol (propane latent heat at its bp) [cite: 680]

% --- FIX 1: Calculate Qcond in kJ/year FIRST ---
Qcond_kJyr = Hvap_propane * VR; % This is the kJ/year value [cite: 682]

% ---------------------------
% Stream enthalpies (kJ/kmol)
% ---------------------------
HF = 6.569e4;              % feed (F) [cite: 686]
HD = -1.274e5;             % distillate (D) [cite: 687]
HB = 4.134e4;              % bottoms (B) [cite: 688]

% --- FIX 2: Use the correct formula from the report  ---
% Report formula: QR = -F*HF + D*HD + B*HB + Qcond
% Using the kJ/year values for all terms:
QR_kJyr = -F*HF + D*HD + B*HB + Qcond_kJyr; % [cite: 693]

% --- FIX 3: Convert final values to kJ/hr for output ---
Qcond_kJhr = Qcond_kJyr * conv_factor;
QR_kJhr    = QR_kJyr    * conv_factor;

% ---------------------------
% Display results (kJ/hr)
% ---------------------------
fprintf('Qcond = %.6e kJ/hr\n', Qcond_kJhr);
fprintf('QR    = %.6e kJ/hr\n', QR_kJhr);
end