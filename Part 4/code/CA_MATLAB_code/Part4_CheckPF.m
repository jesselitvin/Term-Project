% Part 4: check the Python tree power flow against the UNMODIFIED SolveDistFlow.m on every
% valid configuration (points written by part4_check_pf.py to ..\..\work\pf_check_points.csv).
% The re-labelling for the CA code is done independently here (Part4_BuildGrid.m).
% Appends to ..\..\Part4_pf_check_log.txt.
function Part4_CheckPF
here = fileparts(mfilename('fullpath'));
addpath(here);
out = fullfile(here, '..', '..');
indir = fullfile(here, '..', 'inputs');
lines = [readtable(fullfile(indir, 'line parameters.csv'), 'VariableNamingRule', 'preserve');
         readtable(fullfile(indir, 'line parameters - (tie lines for part 3).csv'), 'VariableNamingRule', 'preserve')];
P = readtable(fullfile(out, 'work', 'pf_check_points.csv'), 'VariableNamingRule', 'preserve');
bcols = {'b_25-29', 'b_8-21', 'b_12-22', 'b_2-19', 'b_3-23', 'b_6-26', 'b_7-8', 'b_11-12'};
Vcols = compose('V%d', 1:33);
n = height(P);
dV = zeros(n, 1);  rev = zeros(n, 1);
for i = 1:n
    [p, q] = Part4_LoadHour(indir, P.hour(i));
    q(25-1) = q(25-1) - P.Q_wind1(i);  q(18-1) = q(18-1) - P.Q_wind2(i);
    q(33-1) = q(33-1) - P.Q_PV1(i);    q(22-1) = q(22-1) - P.Q_PV2(i);
    [Grid, back, rev(i)] = Part4_BuildGrid(lines, P{i, bcols}, p, q, P.Tap1(i), P.Tap2(i));
    y = SolveDistFlow(Grid, 50, 1e-6);
    assert(max(abs(y{5})) < 1e-3, 'SolveDistFlow did not converge (point %d)', i);
    V = y{3}(back) / Grid.Vo;
    dV(i) = max(abs(V' - P{i, Vcols}));
end
logf = fopen(fullfile(out, 'Part4_pf_check_log.txt'), 'a');
msg = sprintf(['\nSolveDistFlow.m (unmodified; network re-labelled by Part4_BuildGrid.m) vs the Python tree DistFlow\n' ...
    '  %d points, %d configurations: max |dV| = %.2e pu\n' ...
    '  of which %d points with regulator #2 entered in reverse: max |dV| = %.2e pu\n'], ...
    n, numel(unique(P.config)), max(dV), nnz(rev), max([dV(rev > 0); 0]));
fprintf('%s', msg);  fprintf(logf, '%s', msg);  fclose(logf);
end
