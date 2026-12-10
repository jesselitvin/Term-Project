% Part 3: validate the 24-hour schedule (and two reference cases) with the unmodified SolveDistFlow.m.
% Reads  ..\..\Part3_Cases.csv (written by part3_stage4_finalize.py)
% Writes ..\..\Part3_CA_Voltages.csv, ..\..\Part3_CA_Results.csv, ..\..\Part3_validation_log.txt
% The reported Part 3 numbers (voltages, metric, constraint checks) are the ones written here.
function Part3_Validate
here = fileparts(mfilename('fullpath'));
addpath(here);
out = fullfile(here, '..', '..');
indir = fullfile(here, '..', 'inputs');
logf = fopen(fullfile(out, 'Part3_validation_log.txt'), 'w');
say = @(varargin) both(logf, varargin{:});

C = readtable(fullfile(out, 'Part3_Cases.csv'), 'TextType', 'string');
Vcols = compose('V%d', 1:33);
n = height(C);
Vca = zeros(n, 33);
for i = 1:n
    S = setup(indir, C.hour(i));
    Vca(i, :) = run_pf(S, C.Q_wind1(i), C.Q_wind2(i), C.Q_PV1(i), C.Q_PV2(i), C.Tap1(i), C.Tap2(i))';
end
dV = max(abs(Vca - C{:, Vcols}), [], 'all');
say('Python exact DistFlow vs SolveDistFlow.m on %d hourly operating points: max |dV| = %.2e pu\n\n', n, dV);

VT = [C(:, {'scenario', 'hour'}), array2table(Vca, 'VariableNames', Vcols)];
writetable(VT, fullfile(out, 'Part3_CA_Voltages.csv'));

cases = unique(C.scenario, 'stable');
R = table();
for c = 1:numel(cases)
    m = C.scenario == cases(c);
    V = Vca(m, :);  T = C(m, :);
    assert(isequal(T.hour', 1:24), 'hours must be 1..24 in order');
    r.scenario = cases(c);
    r.metric = sqrt(mean((V - 1).^2, 'all'));
    [r.Vmin, k] = min(V(:));  [h, b] = ind2sub(size(V), k);  r.Vmin_hour = h;  r.Vmin_bus = b;
    [r.Vmax, k] = max(V(:));  [h, b] = ind2sub(size(V), k);  r.Vmax_hour = h;  r.Vmax_bus = b;
    n1 = (T.Tap1 - 1) / 0.00625;  n2 = (T.Tap2 - 1) / 0.00625;
    night = ismember(T.hour, [1:4, 20:24]);
    chk.voltage    = all(V >= 0.95 & V <= 1.05, 'all') && all(abs(V(:, 1) - 1) < 1e-12);
    chk.Q_wind     = all(abs([T.Q_wind1; T.Q_wind2]) <= 400 + 1e-9);
    chk.Q_PV       = all(abs([T.Q_PV1; T.Q_PV2]) <= 300 + 1e-9);
    chk.PV_night0  = all(T.Q_PV1(night) == 0 & T.Q_PV2(night) == 0);
    chk.tap_steps  = all(abs([n1; n2] - round([n1; n2])) < 1e-9) && all(abs([n1; n2]) <= 16 + 1e-9);
    chk.tap_speed  = all(abs(diff(round(n1))) <= 2) && all(abs(diff(round(n2))) <= 2);
    chk.tap_cycle  = round(n1(1)) == round(n1(24)) && round(n2(1)) == round(n2(24));
    f = fieldnames(chk);
    for q = 1:numel(f), r.(f{q}) = chk.(f{q}); end
    r.all_constraints_met = all(cellfun(@(x) chk.(x), f));
    R = [R; struct2table(r, 'AsArray', true)]; %#ok<AGROW>
    say('%-16s metric %.7f  Vmin %.4f (hour %d, bus %d)  Vmax %.4f (hour %d, bus %d)\n', ...
        r.scenario, r.metric, r.Vmin, r.Vmin_hour, r.Vmin_bus, r.Vmax, r.Vmax_hour, r.Vmax_bus);
    bad = f(~cellfun(@(x) chk.(x), f));
    if isempty(bad)
        say('                 all constraints met: voltage, Q limits, PV Q = 0 at night, discrete taps, <=2 steps/h, Tap1 = Tap24\n');
    else
        say('                 FAILS: %s\n', strjoin(bad, ', '));
    end
end
writetable(R, fullfile(out, 'Part3_CA_Results.csv'));
fclose(logf);
end

% ------------------------------------------------------------------------
function S = setup(indir, hour)
persistent cache
if isempty(cache), cache = containers.Map('KeyType', 'double', 'ValueType', 'any'); end
if isKey(cache, hour), S = cache(hour); return; end
lines = readtable(fullfile(indir, 'line parameters.csv'), 'VariableNamingRule', 'preserve');
base  = readtable(fullfile(indir, 'base loads.csv'), 'VariableNamingRule', 'preserve');
mult  = readtable(fullfile(indir, 'load multipliers.csv'), 'VariableNamingRule', 'preserve');
gen   = readtable(fullfile(indir, 'wind and solar real powers.csv'), 'VariableNamingRule', 'preserve');
assert(isequal(lines.to_bus, (2:33)'), 'line k must end at bus k+1');
Grid.N  = height(lines);
Grid.rk = lines.r_ohm;  Grid.xk = lines.x_ohm;
Grid.Vo = 12660;
C = eye(Grid.N);
for k = 1:Grid.N
    up = lines.from_bus(k) - 1;
    if up >= 1, C(k, up) = 1; end
end
Grid.L = abs(inv(C));
lf = mult.LoadFactor(mult.Hour == hour);
g  = gen(gen.Hour == hour, :);
p = base.P_KW(2:end) * lf;   q = base.Q_KVAR(2:end) * lf;           % kW, kvar, buses 2..33
p(33-1) = p(33-1) - g.PV1kw;   p(22-1) = p(22-1) - g.PV2kw;
p(25-1) = p(25-1) - g.Wind1kw; p(18-1) = p(18-1) - g.Wind2kw;
S.Grid = Grid;  S.p = p;  S.q = q;
cache(hour) = S;
end

function V = run_pf(S, Qw1, Qw2, Qpv1, Qpv2, t1, t2)
Grid = S.Grid;
q = S.q;
q(25-1) = q(25-1) - Qw1;  q(18-1) = q(18-1) - Qw2;
q(33-1) = q(33-1) - Qpv1; q(22-1) = q(22-1) - Qpv2;
Grid.pN = 1000 * S.p;  Grid.qN = 1000 * q;                         % W, var
Grid.tap_ratio = ones(Grid.N, 1);
Grid.tap_ratio(5) = t1;  Grid.tap_ratio(10) = t2;
y = SolveDistFlow(Grid, 50, 1e-6);
assert(max(abs(y{5})) < 1e-3, 'SolveDistFlow did not converge');
V = y{3} / Grid.Vo;
end

function both(fid, varargin)
fprintf(varargin{:});  fprintf(fid, varargin{:});
end
