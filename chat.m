clear; clc; close all;

%% 0) Moduli Python
cea        = py.importlib.import_module('cea');
cea_matlab = py.importlib.import_module('cea.matlab');

%% 1) Energia richiesta all'igniter (unita' SI; energie in kJ)

rho_par = 900;   k_par = 0.25;  c_par = 2700;    % c in J/(kg K)
rho_abs = 1050;  k_abs = 0.17;  c_abs = 1750;

w_par = 0.9;
w_abs = 0.1;

rho_mix = 1/(w_par/rho_par + w_abs/rho_abs);
c_mix   = w_par*c_par + w_abs*c_abs;

phi_par = (w_par/rho_par)*rho_mix;
phi_abs = 1 - phi_par;

k_mix = phi_par*k_par + phi_abs*k_abs;  % regola in parallelo

T_ig = 650;
T0   = 288.15;

% Vettori dei parametri da variare
t_ign       = 0.2:0.1:1.0;      % s, durata dell'accensione
mdot_ox_ign = 0.1:0.001:1.0;    % kg/s, portata di N2O all'accensione

D_min = 0.08;                    % m, porta del grain PRINCIPALE
L     = 2*D_min;                 % L_riscaldata = n*D, n = 2
As    = pi*D_min*L;

delta_h_gas  = 423;              % kJ/kg, N2O gas 288.15 -> 700 K
dHvap_molare = 8.3;              % kJ/mol a 288.15 K (stima)

N2O_principale_liquido = false;

delta_h = delta_h_gas + ...
    N2O_principale_liquido*dHvap_molare/44.013*1e3;  % kJ/kg

rend_th = 0.3;
SF      = 2;

% Energia in funzione della durata e della portata di ossidante

q_req = @(t) (T_ig-T0)*sqrt(pi*k_mix*rho_mix*c_mix) ...
    ./(2*sqrt(t));                                      % W/m^2

Q_fuel = @(t) q_req(t)*As.*t/1000;                      % kJ

Q_ox = @(t, mdot) mdot.*delta_h.*t;                     % kJ

E_ign = @(t, mdot) (Q_fuel(t) + Q_ox(t, mdot)) ...
    /rend_th*SF;                                        % kJ


%% 2) Propellente dell'igniter: KNSB (KNO3/sorbitolo)

OF = 1.86;        % KNO3/sorbitolo in massa (65/35)

% Nel database CEA non ci sono come reagenti: li definisco io.
% NON chiamare il reagente 'KNO3': CEA prenderebbe la specie GASSOSA
% del database (-315.8 kJ/mol) ignorando l'entalpia del solido.

kno3 = cea.Reactant(pyargs('name','KNO3_solido', ...
    'formula', py.dict(pyargs('K',1,'N',1,'O',3)), ...
    'molecular_weight', 101.103, ...
    'enthalpy', -494.63, 'enthalpy_units','kJ/mol', ...
    'temperature', 298.15));

sorb = cea.Reactant(pyargs('name','SORBITOLO', ...
    'formula', py.dict(pyargs('C',6,'H',14,'O',6)), ...
    'molecular_weight', 182.17, ...
    'enthalpy', -1353.7, 'enthalpy_units','kJ/mol', ...
    'temperature', 298.15));

reac  = py.list({sorb, kno3});
fa    = py.list({1.0, 0.0});
oa    = py.list({0.0, 1.0});
Treac = py.list({298.15, 298.15});

pc = 10;          % bar, pressione a cui brucia la carica

T_target = 700;   % K, temperatura finale di riferimento

rho_kno3 = 2109;  % kg/m^3
rho_sorb = 1489;  % kg/m^3

f_dens = 0.95;    % frazione della densita' ideale


%% 3) Combustione (CEA) e calore utile

% Questo calcolo viene eseguito una sola volta poiche' i parametri
% di ingresso di CEA rimangono costanti durante i due cicli for.

r = cea_igniter(cea, cea_matlab, reac, fa, oa, ...
    Treac, pc, OF, T_target);

dh_check = r.cp_fr*(r.Tc - T_target);


%% 4) Parametri costanti della carica

eta_comb = 0.9;

w_ox = OF/(1+OF);

rho_id = 1/(w_ox/rho_kno3 + (1-w_ox)/rho_sorb);

rho_p = f_dens*rho_id;

D_carica = 0.08;                  % m
D_int    = 0.04;                  % m

A_cil = pi/4*(D_carica^2-D_int^2);  % m^2, sezione anulare


%% 5) Doppio ciclo for su tempo di accensione e portata ossidante

% Numero di elementi dei due vettori

nT = length(t_ign);
nP = length(mdot_ox_ign);

% Preallocazione delle matrici dei risultati

E_p   = zeros(nT,nP);
m_p   = zeros(nT,nP);
m_ox  = zeros(nT,nP);
m_f   = zeros(nT,nP);
V_p   = zeros(nT,nP);
L_cil = zeros(nT,nP);

% Ciclo esterno: variazione del tempo di accensione

for i = 1:nT

    t = t_ign(i);

    % Ciclo interno: variazione della portata di ossidante

    for j = 1:nP

        mdot = mdot_ox_ign(j);

        % Energia richiesta [kJ]

        E_p(i,j) = E_ign(t, mdot);

        % Massa totale della carica [kg]

        m_p(i,j) = E_p(i,j)/(eta_comb*r.dh);

        % Massa di KNO3 [kg]

        m_ox(i,j) = m_p(i,j)*OF/(1+OF);

        % Massa di sorbitolo [kg]

        m_f(i,j) = m_p(i,j) - m_ox(i,j);

        % Volume della carica [m^3]

        V_p(i,j) = m_p(i,j)/rho_p;

        % Lunghezza finale della carica [m]

        L_cil(i,j) = V_p(i,j)/A_cil;

    end

end


%% 6) Grafico della lunghezza in funzione della portata di ossidante

figure('Color','w', ...
       'Name','Lunghezza finale della carica', ...
       'NumberTitle','off', ...
       'Position',[100 100 900 540]);

hold on
grid on
box on

% Definizione dei colori delle curve

colori = turbo(nT + 2);
colori = colori(2:end-1,:);

% Plot di una curva per ogni tempo di accensione

for i = 1:nT

    plot(mdot_ox_ign, L_cil(i,:)*1000, ...
        'LineWidth', 2, ...
        'Color', colori(i,:), ...
        'DisplayName', sprintf('t_{ign} = %.1f s', t_ign(i)));

end

% Etichette degli assi

xlabel('Portata di ossidante [kg/s]', ...
    'FontSize', 13, ...
    'FontWeight','bold');

ylabel('Lunghezza finale della carica [mm]', ...
    'FontSize', 13, ...
    'FontWeight','bold');

% Titolo del grafico

title('Lunghezza finale in funzione della portata di ossidante', ...
    'FontSize', 15, ...
    'FontWeight','bold');

% Legenda

legend('show', ...
    'Location','eastoutside', ...
    'FontSize',11);

% Limiti e suddivisione asse x

xlim([0.1 1]);
xticks(0.1:0.1:1);

% Impostazioni grafiche

set(gca,'FontSize',12);
set(gca,'LineWidth',1);
set(gca,'GridAlpha',0.3);

hold off


%% 7) Riepilogo del caso originale

% Caso di riferimento:
% t_ign = 0.5 s
% mdot_ox_ign = 0.1 kg/s

[~, i0] = min(abs(t_ign - 0.5));
[~, j0] = min(abs(mdot_ox_ign - 0.1));

fprintf('\n========================================\n');
fprintf('CASO DI RIFERIMENTO\n');
fprintf('========================================\n');

fprintf('Tempo di accensione = %.1f s\n', t_ign(i0));

fprintf('Portata di ossidante = %.3f kg/s\n', ...
    mdot_ox_ign(j0));

fprintf('Tc = %.0f K\n', r.Tc);

fprintf('dh utile = %.0f kJ/kg\n', r.dh);

fprintf('Controllo cp_fr = %.0f kJ/kg\n', dh_check);

fprintf('Q_fuel = %.2f kJ\n', Q_fuel(t_ign(i0)));

fprintf('Q_ox = %.2f kJ\n', ...
    Q_ox(t_ign(i0), mdot_ox_ign(j0)));

fprintf('E_ign = %.1f kJ\n', E_p(i0,j0));

fprintf('Massa totale = %.1f g\n', m_p(i0,j0)*1e3);

fprintf('Massa KNO3 = %.1f g\n', m_ox(i0,j0)*1e3);

fprintf('Massa sorbitolo = %.1f g\n', m_f(i0,j0)*1e3);

fprintf('Densita = %.0f kg/m^3\n', rho_p);

fprintf('Volume = %.1f cm^3\n', V_p(i0,j0)*1e6);

fprintf('Diametro esterno = %.0f mm\n', D_carica*1e3);

fprintf('Diametro interno = %.0f mm\n', D_int*1e3);

fprintf('Lunghezza finale = %.2f mm\n', L_cil(i0,j0)*1e3);

fprintf('========================================\n');


%% Funzioni locali

function r = cea_igniter(cea, cea_matlab, reac, fa, oa, ...
    Treac, pc, OF, T_target)

% Camera di combustione (HP) e calore utile fino a T_target
% a composizione congelata.

sol = cea_matlab.rocket_solve(reac, pc, ...
    pyargs('pi_p',10, ...
    'T_reac',Treac, ...
    'fuel_amounts',fa, ...
    'oxid_amounts',oa, ...
    'of_ratio',OF));

if ~sol.converged

    error('CEA non converge (O/F = %.2f, last_error = %d)', ...
        OF, sol.last_error);

end

T = double(sol.T);
r.Tc = T(1);

h = double(sol.enthalpy);
r.h_c = h(1);

cpf = double(sol.cp_fr);
r.cp_fr = cpf(1);

r.dh = r.h_c - h_congelata(cea, ...
    sol.mass_fractions, T_target);

end


function h = h_congelata(cea, mf, T)

% Entalpia (kJ/kg) della composizione di camera congelata,
% alla temperatura T.
% Le specie condensate passano alla fase valida a T.
% I gas restano gas, anche KOH.

nomi = cellfun(@char, cell(py.list(mf.keys())), ...
    'UniformOutput', false);

y = zeros(1, numel(nomi));

for k = 1:numel(nomi)

    v = double(mf.get(nomi{k}));

    y(k) = v(1);      % stazione 1 = camera

end

tieni = y > 1e-7;

nomi = cellfun(@(n) fase_stabile(n, T), ...
    nomi(tieni), 'UniformOutput', false);

y = y(tieni);

[nomi, ~, ic] = unique(nomi);

y = accumarray(ic(:), y(:));

mix = cea.Mixture(py.list(nomi(:)'));

h = mix.calc_property(cea.ENTHALPY, ...
    py.numpy.ravel(py.numpy.array(y(:)')), T)/1e3;

end


function nome = fase_stabile(nome, T)

% Fase condensata valida a T, con i range del thermo.inp di CEA.
% Fuori dal suo range CEA estrapola senza avvisi.

if ~contains(nome, '(')

    return

end

switch extractBefore(nome, '(')

    case 'K2CO3'

        fasi = {'K2CO3(a)', 'K2CO3(b)', 'K2CO3(L)'};

        Tlim = [693 1173];

    case 'KOH'

        fasi = {'KOH(b)', 'KOH(c)', 'KOH(L)'};

        Tlim = [517 679];

    otherwise

        error('Fase condensata non prevista: %s (aggiungila in fase_stabile)', ...
            nome);

end

nome = fasi{1 + sum(T >= Tlim)};

end