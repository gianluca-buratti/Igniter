function r = cea_igniter(cea, cea_matlab, reac, fa, oa, Treac, pc, OF, T_target, condensa_KOH)
% Camera di combustione (HP) e calore utile fino a T_target a composizione congelata.
sol = cea_matlab.rocket_solve(reac, pc, pyargs('pi_p',10, 'T_reac',Treac, ...
    'fuel_amounts',fa, 'oxid_amounts',oa, 'of_ratio',OF));
if ~sol.converged
    error('CEA non converge (O/F = %.2f, last_error = %d)', OF, sol.last_error);
end
T   = double(sol.T);         r.Tc    = T(1);      % K, camera
h   = double(sol.enthalpy);  r.h_c   = h(1);      % kJ/kg, camera
cpf = double(sol.cp_fr);     r.cp_fr = cpf(1);    % kJ/(kg K), congelato
r.dh = r.h_c - h_congelata(cea, sol.mass_fractions, T_target, condensa_KOH);   % kJ/kg
end