% Part 4: validate the 24-hour switching schedule (and the reference cases) with the
% UNMODIFIED SolveDistFlow.m; each hour's network is re-labelled by Part4_BuildGrid.m.
% Reads  ..\..\Part4_Cases.csv (written by part4_stage4_finalize.py)
% Writes ..\..\Part4_CA_Voltages.csv, ..\..\Part4_CA_Results.csv, ..\..\Part4_validation_log.txt
% The reported Part 4 numbers (voltages, metric, constraint checks) are the ones written here.
function Part4_Validate
here = fileparts(mfilename('fullpath'));
addpath(here);
out = fullfile(here, '..', '..');
indir = fullfile(here, '..', 'inputs');
logf = fopen(fullfile(out, 'Part4_validation_log.txt'), 'w');
say = @(varargin) both(logf, varargin{:});

lines = [readtable(fullfile(indir, 'line parameters.csv'), 'VariableNamingRule', 'preserve');
         readtable(fullfile(indir, 'line parameters - (tie lines for part 3).csv'), 'VariableNamingRule', 'preserve')];
C = readtable(fullfile(out, 'Part4_Cases.csv'), 'TextType', 'string', 'VariableNamingRule', 'preserve');
bcols = {'b_25-29', 'b_8-21', 'b_12-22', 'b_2-19', 'b_3-23', 'b_6-26', 'b_7-8', 'b_11-12'};
Vcols = compose('V%d', 1:33);
n = height(C);
Vca = zeros(n, 33);  nrev = zeros(n, 1);  radial = true(n, 1);
for i = 1:n
    [p, q] = Part4_LoadHour(indir, C.hour(i));
    q(25-1) = q(25-1) - C.Q_wind1(i);  q(18-1) = q(18-1) - C.Q_wind2(i);
    q(33-1) = q(33-1) - C.Q_PV1(i);    q(22-1) = q(22-1) - C.Q_PV2(i);
    try                                                     % Part4_BuildGrid asserts radial + connected
        [Grid, back, nrev(i)] = Part4_BuildGrid(lines, C{i, bcols}, p, q, C.Tap1(i), C.Tap2(i));
    catch
        radial(i) = false;  Vca(i, :) = NaN;  continue
    end
    y = SolveDistFlow(Grid, 50, 1e-6);
    assert(max(abs(y{5})) < 1e-3, 'SolveDistFlow did not converge (row %d)', i);
    Vca(i, :) = y{3}(back)' / Grid.Vo;
end
dV = max(abs(Vca - C{:, Vcols}), [], 'all');
say('Python tree DistFlow vs SolveDistFlow.m (re-labelled networks) on %d hourly operating points: max |dV| = %.2e pu\n', n, dV);
say('(%d of them with regulator #2 entered in reverse)\n\n', nnz(nrev));

VT = [C(:, {'scenario', 'hour', 'config'}), array2table(Vca, 'VariableNames', Vcols)];
writetable(VT, fullfile(out, 'Part4_CA_Voltages.csv'));

cases = unique(C.scenario, 'stable');
R = table();
for c = 1:numel(cases)
    m = C.scenario == cases(c);
    V = Vca(m, :);  T = C(m, :);  B = T{:, bcols};
    assert(isequal(T.hour', 1:24), 'hours must be 1..24 in order');
    r = struct();
    r.scenario = cases(c);
    r.metric = sqrt(mean((V - 1).^2, 'all'));
    [r.Vmin, k] = min(V(:));  [h, b] = ind2sub(size(V), k);  r.Vmin_hour = h;  r.Vmin_bus = b;
    [r.Vmax, k] = max(V(:));  [h, b] = ind2sub(size(V), k);  r.Vmax_hour = h;  r.Vmax_bus = b;
    night = ismember(T.hour, [1:4, 20:24]);
    changes = sum(abs(diff(B([1:24, 1], :))), 2);           % hours 1->2, ..., 23->24, 24->1
    r.switch_changes_total = sum(changes);
    r.switch_changes_max = max(changes);
    chk.voltage     = all(V >= 0.95 & V <= 1.05, 'all') && all(abs(V(:, 1) - 1) < 1e-12);
    chk.Q_wind      = all(abs([T.Q_wind1; T.Q_wind2]) <= 400 + 1e-9);
    chk.Q_PV        = all(abs([T.Q_PV1; T.Q_PV2]) <= 300 + 1e-9);
    chk.PV_night0   = all(T.Q_PV1(night) == 0 & T.Q_PV2(night) == 0);
    chk.taps_fixed  = all(T.Tap1 == 1.0125 & T.Tap2 == 1.0125);
    chk.three_open  = all(sum(B == 0, 2) == 3);
    chk.radial      = all(radial(m));
    chk.switching   = all(changes <= 2);
    f = fieldnames(chk);
    for q = 1:numel(f), r.(f{q}) = chk.(f{q}); end
    r.all_constraints_met = all(cellfun(@(x) chk.(x), f));
    R = [R; struct2table(r, 'AsArray', true)]; %#ok<AGROW>
    say('%-22s metric %.7f  Vmin %.4f (hour %d, bus %d)  Vmax %.4f (hour %d, bus %d)  switch changes %d (max %d/h)\n', ...
        r.scenario, r.metric, r.Vmin, r.Vmin_hour, r.Vmin_bus, r.Vmax, r.Vmax_hour, r.Vmax_bus, ...
        r.switch_changes_total, r.switch_changes_max);
    bad = f(~cellfun(@(x) chk.(x), f));
    if isempty(bad)
        say('                       all constraints met: voltage, Q limits, PV Q = 0 at night, taps 1.0125, radial, 3 open, <=2 changes/h incl. 24->1\n');
    else
        say('                       FAILS: %s\n', strjoin(bad, ', '));
    end
end
writetable(R, fullfile(out, 'Part4_CA_Results.csv'));
fclose(logf);
end

function both(fid, varargin)
fprintf(varargin{:});  fprintf(fid, varargin{:});
end
