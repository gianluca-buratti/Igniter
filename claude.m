clear; clc

%% 0) Moduli Python
cea        = py.importlib.import_module('cea');
cea_matlab = py.importlib.import_module('cea.matlab');

%% 1) Energia richiesta all'igniter (unita' SI; energie in kJ)
rho_par = 900;   k_par = 0.25;  c_par = 2700;    % paraffina; c in J/(kg K)
rho_abs = 1050;  k_abs = 0.17;  c_abs = 1750;    % ABS; c medio fino a ~650 K (sopra Tg ~1800)
w_par = 0.9;  w_abs = 0.1;

rho_mix = 1/(w_par/rho_par + w_abs/rho_abs);
c_mix   = w_par*c_par + w_abs*c_abs;
phi_par = (w_par/rho_par)*rho_mix;
phi_abs = 1 - phi_par;
k_mix   = phi_par*k_par + phi_abs*k_abs;      % regola in parallelo (limite superiore)

T_ig = 650;  T0 = 288.15;  t_ig = 0.5;        % T_ig: ipotesi (la fusione a ~343 K non e' modellata)

D_min = 0.08;                 % m, porta del grain PRINCIPALE, da definire
L  = 2*D_min;                 % L_riscaldata = n*D, n = 2
As = pi*D_min*L;

mdot_ox_ign  = 0.1;           % kg/s, portata N2O di riferimento per la stampa
delta_h_gas  = 423;           % kJ/kg, N2O gas 288.15 -> 700 K (JANAF)
dHvap_molare = 8.3;           % kJ/mol a 288.15 K (stima)
N2O_principale_liquido = false;   % true se all'accensione l'N2O principale arriva liquido
delta_h = delta_h_gas + N2O_principale_liquido*dHvap_molare/44.013*1e3;   % kJ/kg (44.013 g/mol = massa molare N2O)

rend_th = 0.3;  SF = 2;

% Energia in funzione della durata t e della portata di N2O mdot
q_req  = @(t) (T_ig-T0)*sqrt(pi*k_mix*rho_mix*c_mix)./(2*sqrt(t));   % W/m^2
Q_fuel = @(t) q_req(t)*As.*t/1000;                                   % kJ
Q_ox   = @(t, mdot) mdot*delta_h*t;                                  % kJ
E_ign  = @(t, mdot) (Q_fuel(t) + Q_ox(t, mdot))/rend_th*SF;          % kJ

%% 2) Propellente dell'igniter: KNSB (KNO3/sorbitolo)
OF = 1.86;        % KNO3/sorbitolo in massa (65/35)

% Nel database CEA non ci sono come reagenti: li definisco io.
% NON chiamare il reagente 'KNO3': CEA prenderebbe la specie GASSOSA del
% database (-315.8 kJ/mol) ignorando l'entalpia del solido scritta qui.
kno3 = cea.Reactant(pyargs('name','KNO3_solido', ...
    'formula', py.dict(pyargs('K',1,'N',1,'O',3)), ...
    'molecular_weight', 101.103, ...
    'enthalpy', -494.00, 'enthalpy_units','kJ/mol', ...   % solido a 298.15 K, come nel database CEA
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

pc = 1.01325;     % bar, la carica brucia a ~1 atm (a 10 bar: Tc +110 K)
T_target = 700;   % K: sotto questa T il gas dell'igniter non scalda piu' grain (650 K) ne' N2O (700 K)
condensa_KOH = true;   % true: KOH condensa a T_target (fisico); false: resta gas (conservativo)

rho_kno3 = 2109;  rho_sorb = 1489;   % kg/m^3, componenti puri
f_dens   = 0.95;  % frazione della densita' ideale ottenuta nel casting: MISURALA sui grani

%% 3) Combustione (CEA) e calore utile -- una volta sola
r = cea_igniter(cea, cea_matlab, reac, fa, oa, Treac, pc, OF, T_target, condensa_KOH);
dh_check = r.cp_fr*(r.Tc - T_target);   % controllo grossolano (cp congelato, senza calori latenti)

%% 4) Densita', geometria e punto di riferimento
eta_comb = 0.9;
w_ox   = OF/(1+OF);
rho_id = 1/(w_ox/rho_kno3 + (1-w_ox)/rho_sorb);   % kg/m^3, densita' ideale
rho_p  = f_dens*rho_id;

D_int = 0.040;                            % m, diametro del foro
D_est = 0.080;                            % m, diametro esterno
A_corona = pi/4*(D_est^2 - D_int^2);      % m^2

E_p  = E_ign(t_ig, mdot_ox_ign);          % kJ
m_p  = E_p/(eta_comb*r.dh);               % kg di KNSB
m_ox = m_p*OF/(1+OF);                     % kg di KNO3
m_f  = m_p - m_ox;                        % kg di sorbitolo
V_p  = m_p/rho_p;                         % m^3
H_ciambella = V_p/A_corona;               % m

fprintf('Tc = %.0f K | dh utile (congelato, -> %.0f K) = %.0f kJ/kg | controllo cp_fr = %.0f kJ/kg\n', ...
    r.Tc, T_target, r.dh, dh_check);
fprintf('Riferimento t = %.2f s, mdot = %.3f kg/s: E_ign = %.1f kJ | m_p = %.1f g (KNO3 %.1f g, sorbitolo %.1f g)\n', ...
    t_ig, mdot_ox_ign, E_p, m_p*1e3, m_ox*1e3, m_f*1e3);
fprintf('rho = %.0f kg/m^3 | V = %.1f cm^3 | ciambella %.0f/%.0f mm -> H = %.1f mm\n', ...
    rho_p, V_p*1e6, D_int*1e3, D_est*1e3, H_ciambella*1e3);

%% 5) Controllo: la carica brucia entro t_ig?
r_b    = 2.6e-3;    % m/s, KNSB a ~1 atm (Nakka: 0.102 in/s). Cresce con la pressione: AGGIORNA
web    = min((D_est - D_int)/4, H_ciambella/2);   % m, spessore da consumare con tutte le facce libere
t_burn = web/r_b;                                 % s
fprintf('Combustione ciambella: web = %.1f mm -> t_burn = %.1f s (t_ig = %.1f s)\n', web*1e3, t_burn, t_ig);
if t_burn > t_ig
    warning('Entro t_ig la carica rilascia solo ~%.0f%% di E_ign: serve uno spessore di ~%.1f mm.', ...
        100*t_ig/t_burn, r_b*t_ig*1e3);
end

%% 6) Sweep: altezza della ciambella vs portata di N2O, per vari t_ign
t_ign_v   = linspace(0.2, 1.0, 9);        % s, passo 0.1
mdot_ox_v = linspace(0.1, 1.0, 901);      % kg/s, passo 0.001

H_mat = zeros(numel(t_ign_v), numel(mdot_ox_v));   % m

m_p_mat = zeros(size(H_mat));    

for i = 1:numel(t_ign_v)                  % ciclo esterno: tempo di accensione
    t = t_ign_v(i);
    for j = 1:numel(mdot_ox_v)            % ciclo interno: portata di N2O
        E  = E_ign(t, mdot_ox_v(j));      % kJ
        mp = E/(eta_comb*r.dh);           % kg di KNSB
        m_p_mat(i,j) = mp;              
        V  = mp/rho_p;                    % m^3
        H_mat(i,j) = V/A_corona;          % m
    end
end

figure; hold on; grid on; box on
colori = parula(numel(t_ign_v));
for i = 1:numel(t_ign_v)
    plot(mdot_ox_v, H_mat(i,:)*1e3, 'LineWidth', 1.3, 'Color', colori(i,:), ...
        'DisplayName', sprintf('t_{ign} = %.1f s', t_ign_v(i)));
end
xlabel('Portata di N_2O all''accensione  [kg/s]');
ylabel('Altezza della ciambella  [mm]');
title(sprintf('Igniter KNSB, ciambella %.0f/%.0f mm, p_c = %.2f bar', D_int*1e3, D_est*1e3, pc));
legend('Location', 'northwest');

%% 7) Massa di propellente vs portata di ossidante

figure;
hold on
grid on
box on

colori = parula(numel(t_ign_v));

for i = 1:numel(t_ign_v)

    plot(mdot_ox_v, m_p_mat(i,:)*1e3, ...
        'LineWidth', 1.8, ...
        'Color', colori(i,:), ...
        'DisplayName', sprintf('t_{ign} = %.1f s', t_ign_v(i)));

end

% Retta orizzontale di riferimento a 80 g
yline(80, 'r', '80 g', ...
    'LineWidth', 1.8, ...
    'LabelHorizontalAlignment', 'right', ...
    'HandleVisibility', 'off');


xlabel('Portata di N_2O [kg/s]', ...
    'FontSize',13, 'FontWeight','bold');

ylabel('Massa di propellente [g]', ...
    'FontSize',13, 'FontWeight','bold');

title('Massa di propellente in funzione della portata di ossidante', ...
    'FontSize',14);

legend('Location','northwest');

xlim([0.1 1]);
xticks(0.1:0.1:1);

set(gca,'FontSize',12);
set(gca,'LineWidth',1);
set(gca,'GridAlpha',0.3);

hold off
