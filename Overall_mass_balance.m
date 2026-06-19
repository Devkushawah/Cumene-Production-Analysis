%% Transalkylation reactor energy balance (adiabatic, liquid phase)
% Reaction: C6H6 + C12H18 -> 2 C9H12
% Inlet T = 220 °C (liquid); Solve outlet T from enthalpy balance.
% Units: flows in kmol/yr, enthalpies in kJ/kmol, temperatures in °C

clear; clc;

%% ---- Given/assumed data (from the report) ----
Tin = 220;             % °C (reactor inlet)
Tref = 25;             % reference temperature for Cp integrals

% Inlet flowrates (kmol/yr): benzene and DIPB 1:1 (report uses 147030.4108)
F_B_in  = 147030.4108; % benzene
F_D_in  = 147030.4108; % DIPB

% Conversion of DIPB in transalkylation reactor
X = 0.60;

% Outlet flows from stoichiometry (ξ = X * F_D_in)
xi      = X * F_D_in;
F_B_out = F_B_in - xi;
F_D_out = F_D_in - xi;
F_C_out = 2 * xi;      % cumene produced

% Heats of formation (kJ/mol) at 25 °C, liquid
Hf_B =  49.26;     % benzene
Hf_D = -132.3;     % DIPB
Hf_C = -41.2;      % cumene

% Convert to kJ/kmol (multiply by 1000)
Hf_B = 1000*Hf_B;  Hf_D = 1000*Hf_D;  Hf_C = 1000*Hf_C;

% Cp polynomials for liquids (Table 2-9), CP(J/mol·°C) = C1*T^3 + C2*T^2 + C3*T + C4
Cp.B = [1.0e-5, -0.0037, 0.6512, 102.97];   % benzene
Cp.D = [3.0e-6, -0.0018, 0.9147, 247.08];   % DIPB
Cp.C = [7.0e-6, -0.0026, 0.7888, 179.57];   % cumene

%% ---- Helper: integral of Cp from T1 to T2 (returns kJ/kmol) ----
CpInt = @(C,T1,T2) polyInt_kJperKmol(C,T2) - polyInt_kJperKmol(C,T1);

%% ---- Enthalpy balance: Sum_in = Sum_out, solve for Tout ----
% H_in = sum n_i * (Hf_i + ∫Cp_i dT from Tref to Tin)
H_in = F_B_in * (Hf_B + CpInt(Cp.B, Tref, Tin)) + ...
       F_D_in * (Hf_D + CpInt(Cp.D, Tref, Tin));

% Residual function f(T) = H_in - H_out(T) -> solve f(T)=0
f = @(T) H_in - ( ...
       F_B_out * (Hf_B + CpInt(Cp.B, Tref, T)) + ...
       F_D_out * (Hf_D + CpInt(Cp.D, Tref, T)) + ...
       F_C_out * (Hf_C + CpInt(Cp.C, Tref, T)) );

% Solve for T (°C). Use a bracket around expected solution (~215–222 °C)
T_guess = 218;
Tout = fzero(f, T_guess);

fprintf('Transalkylation reactor outlet temperature: %.3f °C\n', Tout);

%% ------------ Functions ------------
function I = polyInt_kJperKmol(C, T)
% Integral of Cp(T) dT where Cp(J/mol·°C) = C1*T^3 + C2*T^2 + C3*T + C4
% Returns kJ/kmol. Note: 1 J/mol = 1 kJ/kmol, so the polynomial integral in J/mol
% is numerically equal to kJ/kmol.
C1 = C(1); C2 = C(2); C3 = C(3); C4 = C(4);
I = (C1/4)*T.^4 + (C2/3)*T.^3 + (C3/2)*T.^2 + C4*T;   % J/mol  == kJ/kmol
end
