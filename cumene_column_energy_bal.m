% Alkylation reactor energy balance (adiabatic) — Cumene process
% Solves for outlet T (°C) such that sum(n*H_in) = sum(n*H_out)
% Units: kJ, kmol, °C (kJ/kmol for enthalpies). Cp correlations are in kJ/kmol-°C.

clear; clc;

Tref = 25;          % reference temperature for sensible enthalpies
Tin  = 170;         % reactor inlet temperature (°C)             
% Inlet flows (Stream 1): propylene, propane, benzene
nIn.C3H6 = 1453289.676;      % propylene                         
nIn.C3H8 =   60553.73652;    % propane                           
nIn.C6H6 =  7266448.38;      % benzene                           

% Outlet flows (Stream 2): propane, benzene, cumene, DIPB
nOut.C3H8 =   60553.73652;   % propane                           
nOut.C6H6 =  5910044.682;    % benzene                           
nOut.C9H12 = 1259517.72;     % cumene                            
nOut.C12H18=   96885.9784;   % DIPB                              

% Heats of formation at 25°C (kJ/kmol)
Hf.C3H6   =  4.37e3;     % propylene (liquid)                   
Hf.C3H8   = -119.8e3;    % propane  (liquid)
Hf.C6H6   =  49.26e3;    % benzene  (liquid)
Hf.C9H12  = -41.2e3;     % cumene   (liquid)
Hf.C12H18 = -132.3e3;    % DIPB     (liquid)

% -------- Physical data for C3 phase changes (from report workflow) ---
Tb_propylene = 68.5;      % °C (used in inlet enthalpy split)   
Tb_propane   = 75.0;      % °C                                   
Hvap.C3H6    = 10351.222; % kJ/kmol at Tb 
Hvap.C3H8    = 10351.222;     

% Cp = c1*T^3 + c2*T^2 + c3*T + c4
Cp.C3H6_liq = @(T) (0.0012).*T.^3 + (-0.1318).*T.^2 + (5.4797).*T + 37.035;
Cp.C3H6_gas = @(T) (-9e-7).*T.^3 + (8e-4).*T.^2 + (-0.1017).*T + 94.836;

Cp.C3H8_liq = @(T) (0.0010).*T.^3 + (-0.1136).*T.^2 + (4.7705).*T + 57.533;
Cp.C3H8_gas = @(T) (-1e-6).*T.^3 + (0.0012).*T.^2 + (-0.1811).*T + 115.69;

Cp.C6H6_liq = @(T) (1e-5).*T.^3 + (-0.0037).*T.^2 + (0.6512).*T + 102.97;
Cp.C9H12_liq= @(T) (7e-6).*T.^3 + (-0.0026).*T.^2 + (0.7888).*T + 179.57;
Cp.C12H18_liq=@(T) (3e-6).*T.^3 + (-0.0018).*T.^2 + (0.9147).*T + 247.08;

% handy integral helper for any polynomial Cp:
CpInt = @(CpFun, T1, T2) integral(@(x) CpFun(x), T1, T2, 'RelTol',1e-9,'AbsTol',1e-9);
% returns ∫_{T1}^{T2} Cp(T) dT in kJ/kmol

% Inlet enthalpies relative to 25°C
Hin = 0;

% Benzene (liquid 25→Tin)
Hin = Hin + nIn.C6H6*( Hf.C6H6 + CpInt(Cp.C6H6_liq, Tref, Tin) );

% Propylene: liquid 25→Tb, +ΔHvap, gas Tb→Tin
Hin = Hin + nIn.C3H6*( Hf.C3H6 ...
    + CpInt(Cp.C3H6_liq, Tref, Tb_propylene) ...
    + Hvap.C3H6 ...
    + CpInt(Cp.C3H6_gas, Tb_propylene, Tin) );

% Propane: liquid 25→Tb, +ΔHvap, gas Tb→Tin
Hin = Hin + nIn.C3H8*( Hf.C3H8 ...
    + CpInt(Cp.C3H8_liq, Tref, Tb_propane) ...
    + Hvap.C3H8 ...
    + CpInt(Cp.C3H8_gas, Tb_propane, Tin) );

% Outlet enthalpy function of Tout (°C)
Hout_of_T = @(Tout) ...
    nOut.C6H6 *( Hf.C6H6   + CpInt(Cp.C6H6_liq,  Tref, Tout) ) + ...
    nOut.C9H12*( Hf.C9H12  + CpInt(Cp.C9H12_liq, Tref, Tout) ) + ...
    nOut.C12H18*(Hf.C12H18 + CpInt(Cp.C12H18_liq,Tref, Tout) ) + ...
    nOut.C3H8 *( Hf.C3H8   + CpInt(Cp.C3H8_liq,  Tref, Tb_propane) ...
                           + Hvap.C3H8 ...
                           + CpInt(Cp.C3H8_gas,  Tb_propane, Tout) );

% Solve ΔHdot(T)=0 for Tout
resid = @(T) Hin - Hout_of_T(T);      % adiabatic: Hin = Hout
Tout_guess = 200;                     % °C
Tout = fzero(resid, Tout_guess);

fprintf('Alkylation reactor outlet temperature: %.3f °C\n', Tout);