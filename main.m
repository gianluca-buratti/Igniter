clear; clc

%% 0) Moduli Python
cea        = py.importlib.import_module('cea');
cea_matlab = py.importlib.import_module('cea.matlab');

%% 1) Energia richiesta all'igniter (unita' SI; energie in kJ)
rho_par = 900;   k_par = 0.25;  c_par = 2700;    % c in J/(kg K)
rho_abs = 1050;  k_abs = 0.17;  c_abs = 1750;
w_par = 0.9;  w_abs = 0.1;

rho_mix = 1/(w_par/rho_par + w_abs/rho_abs);
c_mix   = w_par*c_par + w_abs*c_abs;
phi_par = (w_par/rho_par)*rho_mix;
phi_abs = 1 - phi_par;
k_mix   = phi_par*k_par + phi_abs*k_abs;      % regola in parallelo (limite superiore)

T_ig = 650;  T0 = 288.15;  t_ig = 0.5;

D_min = 0.08;                 % m, porta del grain PRINCIPALE, da definire
L  = 2*D_min;                 % L_riscaldata = n*D, n = 2
As = pi*D_min*L;

mdot_ox_ign  = 0.1;           % kg/s, PORTATA N2O ALL'ACCENSIONE: da scegliere
delta_h_gas  = 423;           % kJ/kg, N2O gas 288.15 -> 700 K (JANAF)
dHvap_molare = 8.3;           % kJ/mol a 288.15 K (stima)
N2O_principale_liquido = false;   % true se all'accensione l'N2O principale arriva liquido
delta_h = delta_h_gas + N2O_principale_liquido*dHvap_molare/44.013*1e3;   % kJ/kg quello sotto è la massa molare in g/mol

rend_th = 0.3;  SF = 2;

% Energia in funzione della durata t: q_req ~ 1/sqrt(t), Q_ox ~ t
q_req  = @(t) (T_ig-T0)*sqrt(pi*k_mix*rho_mix*c_mix)./(2*sqrt(t));   % W/m^2
Q_fuel = @(t) q_req(t)*As.*t/1000;                                   % kJ
Q_ox   = @(t) mdot_ox_ign*delta_h*t;                                 % kJ
E_ign  = @(t) (Q_fuel(t) + Q_ox(t))/rend_th*SF;                      % kJ

%% 2) Propellente dell'igniter: KNSB (KNO3/sorbitolo)
OF = 1.86;        % KNO3/sorbitolo in massa (65/35)

% Nel database CEA non ci sono come reagenti: li definisco io.
% NON chiamare il reagente 'KNO3': CEA prenderebbe la specie GASSOSA del
% database (-315.8 kJ/mol) ignorando l'entalpia del solido scritta qui.
kno3 = cea.Reactant(pyargs('name','KNO3_solido', ...
    'formula', py.dict(pyargs('K',1,'N',1,'O',3)), ...
    'molecular_weight', 101.103, ...
    'enthalpy', -494.63, 'enthalpy_units','kJ/mol', ...   % NIST, solido a 298.15 K
    'temperature', 298.15));
sorb = cea.Reactant(pyargs('name','SORBITOLO', ...
    'formula', py.dict(pyargs('C',6,'H',14,'O',6)), ...
    'molecular_weight', 182.17, ...
    'enthalpy', -1353.7, 'enthalpy_units','kJ/mol', ...   % NIST, solido a 298.15 K
    'temperature', 298.15));

reac  = py.list({sorb, kno3});       % [combustibile, ossidante]
fa    = py.list({1.0, 0.0});         % fuel_amounts
oa    = py.list({0.0, 1.0});         % oxid_amounts
Treac = py.list({298.15, 298.15});   % richiesto da rocket_solve

pc = 10;          % bar, pressione a cui brucia la carica (a 1 atm Tc scende di ~110 K)
T_target = 700;   % K: sotto questa T il gas dell'igniter non scalda piu' grain (650 K) ne' N2O (700 K)

rho_kno3 = 2109;  rho_sorb = 1489;   % kg/m^3, componenti puri
f_dens   = 0.95;  % frazione della densita' ideale ottenuta nel casting: MISURALA sui grani

%% 3) Combustione (CEA) e calore utile
r = cea_igniter(cea, cea_matlab, reac, fa, oa, Treac, pc, OF, T_target);
dh_check = r.cp_fr*(r.Tc - T_target);   % controllo grossolano (cp congelato, senza latente K2CO3)

%% 4) Massa e volume della carica
eta_comb = 0.9;
E_p  = E_ign(t_ig);                    % kJ, da fornire entro t_ig
m_p  = E_p/(eta_comb*r.dh);            % kg di KNSB
m_ox = m_p*OF/(1+OF);                  % kg di KNO3
m_f  = m_p - m_ox;                     % kg di sorbitolo

w_ox   = OF/(1+OF);
rho_id = 1/(w_ox/rho_kno3 + (1-w_ox)/rho_sorb);   % kg/m^3, densita' ideale
rho_p  = f_dens*rho_id;
V_p    = m_p/rho_p;                    % m^3

D_carica = 0.08;
D_int= 0.04;   
L_cil    = V_p/(pi/4*(D_carica^2-D_int^2));      % m, cilindro pieno equivalente

fprintf('Tc = %.0f K | dh utile (congelato, -> %.0f K) = %.0f kJ/kg | controllo cp_fr = %.0f kJ/kg\n', ...
    r.Tc, T_target, r.dh, dh_check);
fprintf('Q_fuel = %.2f kJ | Q_ox = %.2f kJ | E_ign = %.1f kJ\n', Q_fuel(t_ig), Q_ox(t_ig), E_p);
fprintf('m_p = %.1f g (KNO3 %.1f g, sorbitolo %.1f g)\n', m_p*1e3, m_ox*1e3, m_f*1e3);
fprintf('rho = %.0f kg/m^3 (%.0f%% di %.0f) | V = %.1f cm^3 | cilindro D = %.0f mm -> L = %.0f mm\n', ...
    rho_p, f_dens*100, rho_id, V_p*1e6, D_carica*1e3, L_cil*1e3);

%% Funzioni locali
function r = cea_igniter(cea, cea_matlab, reac, fa, oa, Treac, pc, OF, T_target)
% Camera di combustione (HP) e calore utile fino a T_target a composizione congelata.
sol = cea_matlab.rocket_solve(reac, pc, pyargs('pi_p',10, 'T_reac',Treac, ...
    'fuel_amounts',fa, 'oxid_amounts',oa, 'of_ratio',OF));
if ~sol.converged
    error('CEA non converge (O/F = %.2f, last_error = %d)', OF, sol.last_error);
end
T   = double(sol.T);         r.Tc    = T(1);      % K, camera
h   = double(sol.enthalpy);  r.h_c   = h(1);      % kJ/kg, camera
cpf = double(sol.cp_fr);     r.cp_fr = cpf(1);    % kJ/(kg K), congelato
r.dh = r.h_c - h_congelata(cea, sol.mass_fractions, T_target);   % kJ/kg
end

function h = h_congelata(cea, mf, T)
% Entalpia (kJ/kg) della composizione di camera congelata, alla temperatura T.
% Le specie condensate passano alla fase valida a T (calore latente incluso);
% i gas restano gas, anche KOH (stima conservativa di ~5%).
nomi = cellfun(@char, cell(py.list(mf.keys())), 'UniformOutput', false);
y = zeros(1, numel(nomi));
for k = 1:numel(nomi)
    v = double(mf.get(nomi{k}));
    y(k) = v(1);                                   % stazione 1 = camera
end
tieni = y > 1e-7;
nomi = cellfun(@(n) fase_stabile(n, T), nomi(tieni), 'UniformOutput', false);
y = y(tieni);
[nomi, ~, ic] = unique(nomi);
y = accumarray(ic(:), y(:));
mix = cea.Mixture(py.list(nomi(:)'));
h = mix.calc_property(cea.ENTHALPY, py.numpy.ravel(py.numpy.array(y(:)')), T)/1e3;   % J/kg -> kJ/kg
end

function nome = fase_stabile(nome, T)
% Fase condensata valida a T, con i range del thermo.inp di CEA.
% Fuori dal suo range CEA estrapola senza avvisi, quindi serve la mappa.
if ~contains(nome, '(')
    return                                         % specie gassosa
end
switch extractBefore(nome, '(')
    case 'K2CO3'   % (a) 300-693 K, (b) 693-1173 K, (L) > 1173 K
        fasi = {'K2CO3(a)', 'K2CO3(b)', 'K2CO3(L)'};  Tlim = [693 1173];
    case 'KOH'     % (b) 298-517 K, (c) 517-679 K, (L) > 679 K
        fasi = {'KOH(b)', 'KOH(c)', 'KOH(L)'};        Tlim = [517 679];
    otherwise
        error('Fase condensata non prevista: %s (aggiungila in fase_stabile)', nome);
end
nome = fasi{1 + sum(T >= Tlim)};
end