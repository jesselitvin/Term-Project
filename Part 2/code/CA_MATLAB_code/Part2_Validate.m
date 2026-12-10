% Part 2: validate every candidate solution with the unmodified SolveDistFlow.m.
% Reads  ..\..\Part2_Solutions.csv and ..\..\Part2_PF_check_points.csv (written by part2_search.py)
% Writes ..\..\Part2_CA_Results.csv, ..\..\Part2_CA_Voltages.csv, ..\..\Part2_validation_log.txt
% The reported Part 2 numbers (voltages, metric, limit checks) are the ones written here.
function Part2_Validate
here = fileparts(mfilename('fullpath'));
addpath(here);
out = fullfile(here, '..', '..');
S = setup(fullfile(here, '..', 'inputs'), 20);
logf = fopen(fullfile(out, 'Part2_validation_log.txt'), 'w');
say = @(varargin) both(logf, varargin{:});

% ---- 1. Python exact power flow vs SolveDistFlow.m on 36 operating points ----
pts = readtable(fullfile(out, 'Part2_PF_check_points.csv'));
dmax = 0;
for i = 1:height(pts)
    V = run_pf(S, pts.Q_wind1(i), pts.Q_wind2(i), pts.Q_PV1(i), pts.Q_PV2(i), pts.Tap1(i), pts.Tap2(i));
    Vpy = pts{i, compose('V%d', 1:33)}';
    dmax = max(dmax, max(abs(V - Vpy)));
end
say('Python exact DistFlow vs SolveDistFlow.m on %d operating points: max |dV| = %.2e pu\n\n', height(pts), dmax);

% ---- 2. Every candidate solution ----
sol = readtable(fullfile(out, 'Part2_Solutions.csv'), 'TextType', 'string');
n = height(sol);
Vall = zeros(33, n);
res = table(sol.method, sol.Q_wind1, sol.Q_wind2, sol.Q_PV1, sol.Q_PV2, sol.Tap1, sol.Tap2, ...
    'VariableNames', {'method', 'Q_wind1_kvar', 'Q_wind2_kvar', 'Q_PV1_kvar', 'Q_PV2_kvar', 'Tap1', 'Tap2'});
res.n1 = round((sol.Tap1 - 1) / 0.00625, 4);  res.n2 = round((sol.Tap2 - 1) / 0.00625, 4);
[res.metric, res.Vmin, res.bus_min, res.Vmax, res.bus_max, res.dV_vs_python] = deal(zeros(n, 1));
res.all_within_limits = false(n, 1);
for i = 1:n
    V = run_pf(S, sol.Q_wind1(i), sol.Q_wind2(i), sol.Q_PV1(i), sol.Q_PV2(i), sol.Tap1(i), sol.Tap2(i));
    Vall(:, i) = V;
    [res.Vmin(i), res.bus_min(i)] = min(V);
    [res.Vmax(i), res.bus_max(i)] = max(V);
    res.metric(i) = sqrt(mean((V - 1).^2));
    res.all_within_limits(i) = all(V >= 0.95 & V <= 1.05);
    res.dV_vs_python(i) = abs(res.metric(i) - sol.py_metric(i));
    say('%-36s Q=(%8.2f,%8.2f) Tap=(%.5f,%.5f) n=(%+.2f,%+.2f)  metric %.6f  V %.4f (bus %d) .. %.4f (bus %d)  %s\n', ...
        sol.method(i), sol.Q_wind1(i), sol.Q_wind2(i), sol.Tap1(i), sol.Tap2(i), res.n1(i), res.n2(i), ...
        res.metric(i), res.Vmin(i), res.bus_min(i), res.Vmax(i), res.bus_max(i), ...
        ternary(res.all_within_limits(i), 'within 0.95-1.05', 'VIOLATES LIMITS'));
end
res.Properties.VariableNames{'dV_vs_python'} = 'abs_metric_diff_vs_python';
writetable(res, fullfile(out, 'Part2_CA_Results.csv'));
VT = array2table([(1:33)' Vall], 'VariableNames', [{'bus'}, cellstr(sol.method)']);
writetable(VT, fullfile(out, 'Part2_CA_Voltages.csv'));
fclose(logf);
end

% ------------------------------------------------------------------------
function S = setup(indir, hour)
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

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
