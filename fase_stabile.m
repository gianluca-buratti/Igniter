function nome = fase_stabile(nome, T, condensa_KOH)
% Fase valida a T, con i range del thermo.inp di CEA (fuori range CEA estrapola senza avvisi).
% Con condensa_KOH, il KOH gassoso e il suo dimero K2O2H2 condensano:
% sotto ~1000 K la tensione di vapore del KOH e' trascurabile.
if condensa_KOH && T < 1000 && any(strcmp(nome, {'KOH', 'K2O2H2'}))
    base = 'KOH';                                  % stessa composizione in massa
elseif contains(nome, '(')
    base = extractBefore(nome, '(');
else
    return                                         % gas: resta gas
end
switch base
    case 'K2CO3'   % (a) 300-693 K, (b) 693-1173 K, (L) > 1173 K
        fasi = {'K2CO3(a)', 'K2CO3(b)', 'K2CO3(L)'};  Tlim = [693 1173];
    case 'KOH'     % (b) 298-517 K, (c) 517-679 K, (L) > 679 K
        fasi = {'KOH(b)', 'KOH(c)', 'KOH(L)'};        Tlim = [517 679];
    otherwise
        error('Fase condensata non prevista: %s (aggiungila in fase_stabile)', nome);
end
nome = fasi{1 + sum(T >= Tlim)};
end