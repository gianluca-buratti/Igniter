function h = h_congelata(cea, mf, T, condensa_KOH)
% Entalpia (kJ/kg) della composizione di camera congelata, alla temperatura T.
% La chimica resta congelata; cambiano solo le fasi (calori latenti inclusi).
nomi = cellfun(@char, cell(py.list(mf.keys())), 'UniformOutput', false);
y = zeros(1, numel(nomi));
for k = 1:numel(nomi)
    v = double(mf.get(nomi{k}));
    y(k) = v(1);                                   % stazione 1 = camera
end
tieni = y > 1e-7;
nomi = cellfun(@(n) fase_stabile(n, T, condensa_KOH), nomi(tieni), 'UniformOutput', false);
y = y(tieni);
[nomi, ~, ic] = unique(nomi);
y = accumarray(ic(:), y(:));
mix = cea.Mixture(py.list(nomi(:)'));
h = mix.calc_property(cea.ENTHALPY, py.numpy.ravel(py.numpy.array(y(:)')), T)/1e3;   % J/kg -> kJ/kg
end
