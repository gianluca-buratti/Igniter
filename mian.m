clear; clc

%% 1) Energia per scaldare il grain principale (unità SI; energie in kJ)
rho_par = 900;   k_par = 0.25;  c_par = 2700;    % c in J/(kg K)
rho_abs = 1050;  k_abs = 0.17;  c_abs = 1750;
w_par = 0.9;  w_abs = 0.1;

rho_mix = 1/(w_par/rho_par + w_abs/rho_abs);
c_mix   = w_par*c_par + w_abs*c_abs;
phi_par = (w_par/rho_par)*rho_mix;
phi_abs = 1 - phi_par;
k_mix   = phi_par*k_par + phi_abs*k_abs;

T_ig = 650;  T0 = 288.15;  t_ig = 0.5;
q_req = (T_ig-T0)*sqrt(pi*k_mix*rho_mix*c_mix)/(2*sqrt(t_ig));   % W/m^2

D_min = 0.02;                 % m, da definire
L  = 2*D_min;                 % L_riscaldata = n*D, n = 2
As = pi*D_min*L;
Q_fuel = q_req*As*t_ig/1000;  % kJ

mdot_ox_ign = 0.1;            % kg/s, PORTATA N2O ALL'ACCENSIONE: da scegliere
delta_h = 423;                % kJ/kg, N2O gas 288.15 -> 700 K (JANAF)
Q_ox = mdot_ox_ign*delta_h*t_ig;   % kJ

rend_th = 0.3;  SF = 2;
E_ign = (Q_fuel + Q_ox)/rend_th*SF;   % kJ

%% 2) Reagenti CEA
cea = py.importlib.import_module('cea');
cea_matlab = py.importlib.import_module('cea.matlab');

hf_pdms = -749;     % kJ/mol (prova anche -653 per la sensibilita')
pdms = cea.Reactant(pyargs('name','PDMS', ...
    'formula', py.dict(pyargs('C',2,'H',6,'O',1,'Si',1)), ...
    'molecular_weight', 74.155, ...
    'enthalpy', hf_pdms, 'enthalpy_units','kJ/mol', ...
    'temperature', 298.15));

dHvap_molare = 8.3;                 % kJ/mol a 288.15 K (stima)
hl_n2o = 81.66 - dHvap_molare;      % kJ/mol
n2o = cea.Reactant(pyargs('name','N2O_L', ...
    'formula', py.dict(pyargs('N',2,'O',1)), ...
    'molecular_weight', 44.013, ...
    'enthalpy', hl_n2o, 'enthalpy_units','kJ/mol', ...
    'temperature', 288.15));

reac = py.list({pdms, n2o});        % [combustibile, ossidante]
fa = py.list({1.0, 0.0});           % fuel_amounts
oa = py.list({0.0, 1.0});           % oxid_amounts

%% 3) Δh_mix dall'equilibrio CEA
pc = 10;   % bar, pressione di camera dell'igniter (scelta tua)
OF = 3;    % scelta tua / sweep
Treac = py.list({298.15, 288.15});   % [PDMS, N2O_L]

sol = cea_matlab.rocket_solve(reac, pc, pyargs('pi_p',10, ...
    'T_reac', Treac, ...
    'fuel_amounts',fa,'oxid_amounts',oa,'of_ratio',OF));

eq  = cea_matlab.eq_solve(cea.TP, reac, pyargs('T',T0,'P',pc, ...
    'T_reac', Treac, ...
    'fuel_amounts',fa,'oxid_amounts',oa,'of_ratio',OF));

Tc   = double(sol.T);         Tc   = Tc(1);          % K, camera
h_c  = double(sol.enthalpy);  h_c  = h_c(1);         % kJ/kg, camera
h_T0 = double(eq.enthalpy);   h_T0 = h_T0(1);        % kJ/kg, prodotti a T0
dh_mix_rig = h_c - h_T0;                             % kJ/kg di miscela

cp = double(sol.cp);                                 % kJ/(kg K)
dh_mix_cp = cp(1)*(Tc - T0);                         % controllo

%% 4) Massa di propellente dell'igniter
eta_comb = 0.9;
m_p  = E_ign/(eta_comb*dh_mix_rig);   % kg
m_f  = m_p/(1+OF);
m_ox = m_p - m_f;

fprintf('Tc = %.0f K | dh_mix (rig) = %.0f kJ/kg | dh_mix (cp) = %.0f kJ/kg\n', ...
    Tc, dh_mix_rig, dh_mix_cp);
fprintf('Q_fuel = %.2f kJ | Q_ox = %.2f kJ | E_ign = %.1f kJ | m_p = %.1f g\n', ...
    Q_fuel, Q_ox, E_ign, m_p*1e3);

%% 5) Lunghezza minima del grain di silicone
rho_sil = 1080;
a_r = 5e-5;  n_r = 0.6;   % ASSUNTI: SI (r in m/s, G in kg/m^2 s). Da sostituire!
r0  = D_min/2;
N   = 2*n_r + 1;
t_burn_v = 0.5:0.25:2;                 % s
OF_v     = 1.5:0.5:5;

L_sil = nan(numel(OF_v), numel(t_burn_v));
G0    = L_sil;
for i = 1:numel(OF_v)
    OFi = OF_v(i);
    s  = cea_matlab.rocket_solve(reac, pc, pyargs('pi_p',10,'T_reac',Treac, ...
        'fuel_amounts',fa,'oxid_amounts',oa,'of_ratio',OFi));
    e  = cea_matlab.eq_solve(cea.TP, reac, pyargs('T',T0,'P',pc,'T_reac',Treac, ...
        'fuel_amounts',fa,'oxid_amounts',oa,'of_ratio',OFi));
    hc = double(s.enthalpy); hc = hc(1);
    h0 = double(e.enthalpy); h0 = h0(1);
    dh = hc - h0;                          % kJ/kg
    mp  = E_ign/(eta_comb*dh);             % kg
    mf  = mp/(1+OFi);   mox = mp - mf;
    for j = 1:numel(t_burn_v)
        tb = t_burn_v(j);
        mdot = mox/tb;                     % kg/s N2O dell'igniter
        rb = (a_r*N*(mdot/pi)^n_r*tb + r0^N)^(1/N);
        L_sil(i,j) = mf/(rho_sil*pi*(rb^2 - r0^2));   % m
        G0(i,j)    = mdot/(pi*r0^2);                  % kg/m^2 s iniziale
    end
end

% Vincolo sul flusso di ossidante (esempio: 100-600 kg/m^2 s)
ok = (G0 > 100) & (G0 < 600);
L_ok = L_sil;  L_ok(~ok) = NaN;
[Lmin, idx] = min(L_ok(:));
[ii, jj] = ind2sub(size(L_ok), idx);
fprintf('L_min = %.1f mm  (O/F = %.1f, t_burn = %.2f s, G0 = %.0f kg/m2s)\n', ...
    Lmin*1e3, OF_v(ii), t_burn_v(jj), G0(ii,jj));