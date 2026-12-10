% Part 4: net load of buses 2..33 (original numbering) for one hour, kW and kvar,
% with the DER real powers applied (DER Q is added by the caller).
function [p, q] = Part4_LoadHour(indir, hour)
persistent cache
if isempty(cache), cache = containers.Map('KeyType', 'double', 'ValueType', 'any'); end
if isKey(cache, hour), c = cache(hour); p = c{1}; q = c{2}; return; end
base = readtable(fullfile(indir, 'base loads.csv'), 'VariableNamingRule', 'preserve');
mult = readtable(fullfile(indir, 'load multipliers.csv'), 'VariableNamingRule', 'preserve');
gen  = readtable(fullfile(indir, 'wind and solar real powers.csv'), 'VariableNamingRule', 'preserve');
lf = mult.LoadFactor(mult.Hour == hour);
g  = gen(gen.Hour == hour, :);
p = base.P_KW(2:end) * lf;   q = base.Q_KVAR(2:end) * lf;
p(33-1) = p(33-1) - g.PV1kw;   p(22-1) = p(22-1) - g.PV2kw;
p(25-1) = p(25-1) - g.Wind1kw; p(18-1) = p(18-1) - g.Wind2kw;
cache(hour) = {p, q};
end
