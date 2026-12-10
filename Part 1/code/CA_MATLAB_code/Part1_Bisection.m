% Part 1: EV hosting capacity at 16:00 for nodes 21, 24 and 9.
% The setup is adapted from Part1_CA_PowerFlow.m. Every power flow is solved
% by the unmodified SolveDistFlow.m. Results are written two folders up.
function Part1_Bisection
here = fileparts(mfilename('fullpath'));
addpath(here);
out  = fullfile(here, '..', '..');
S    = setup(fullfile(here, '..', 'inputs'));
nodes = [21 24 9];
pf    = 0.99;
L2 = 7.2;  DC = 150;                     % charger ratings, kW

logf = fopen(fullfile(out, 'Part1_run_log.txt'), 'w');
say  = @(varargin) both(logf, varargin{:});

% ---- Base case (no EV) ----
b = run_pf(S, 21, 0, pf);
say('BASE CASE  ok=%d  Vmin %.4f pu (bus %d)  Vmax %.4f pu (bus %d)  max loading %.1f%% (line %s)\n\n', ...
    b.ok, b.Vlo, b.jlo, b.Vhi, b.jhi, b.Lmax, lname(S, b.kmax));
assert(b.ok, 'Base case violates a limit');

% ---- Setup check against the CA example figure: node 4 first fails at 5506 ----
[p4, f4] = bisect(S, 4, pf);
say('CHECK node 4: Pmax %d kW, first violation at %d kW: %s\n', p4, p4+1, violations(S, f4));
assert(p4 + 1 == 5506, 'Node 4 does not match the CA example');
p15 = bisect(S, 15, pf);
say('CHECK node 15: Pmax %d kW, first violation at %d kW\n\n', p15, p15+1);

cap = {};  chg = {};
for node = nodes
    % ---- Hosting capacity by bisection ----
    [Pmax, fail, nruns] = bisect(S, node, pf);
    at = run_pf(S, node, Pmax, pf);
    element = violations(S, fail);
    say('NODE %d: Pmax = %d kW after %d power flows; first violation at %d kW: %s\n', ...
        node, Pmax, nruns, Pmax+1, element);
    say('   at Pmax  : Vmin %.5f pu (bus %d), max loading %.3f%% (line %s)\n', at.Vlo, at.jlo, at.Lmax, lname(S, at.kmax));
    say('   at Pmax+1: Vmin %.5f pu (bus %d), max loading %.3f%% (line %s)\n', fail.Vlo, fail.jlo, fail.Lmax, lname(S, fail.kmax));

    % ---- Sweep every 1 kW: verifies the bisection and supplies the figure ----
    P  = 0:ceil(1.15*Pmax/100)*100;
    V  = zeros(33, numel(P));  LD = zeros(S.N, numel(P));  ok = false(size(P));
    for i = 1:numel(P)
        r = run_pf(S, node, P(i), pf);
        assert(r.converged, 'No convergence at %d kW', P(i));
        V(:,i) = r.V_pu;  LD(:,i) = r.loading;  ok(i) = r.ok;
    end
    assert(isequal(ok, P <= Pmax), 'Feasibility is not a single pass/fail switch');
    say('   1-kW sweep 0-%d kW: all points <= Pmax pass, all points above fail\n', P(end));
    % load at which each line / node would reach its own limit (within sweep)
    for k = find(any(LD > 100, 2))'
        say('   line %s first above 100%% at %d kW\n', lname(S, k), P(find(LD(k,:) > 100, 1)));
    end
    for j = find(any(V < S.Vmin | V > S.Vmax, 2))'
        say('   bus %d first out of range at %d kW\n', j, P(find(V(j,:) < S.Vmin | V(j,:) > S.Vmax, 1)));
    end

    cap(end+1,:) = {node, Pmax, element, at.Vlo, at.jlo, at.Lmax, lname(S, at.kmax), b.Vlo, b.Lmax}; %#ok<AGROW>
    make_figure(S, node, P, V, LD, Pmax, fullfile(out, sprintf('Part1_Fig_Node%d.png', node)));

    % ---- Charger counts (integers in 0.1 kW avoid floating-point floor errors) ----
    n1 = floor(10*Pmax/72);
    n2 = floor(Pmax/DC);
    n3 = floor(10*(Pmax - DC*n2)/72);
    designs = {'(i) L2 only', n1, 0; '(ii) DCFC only', 0, n2; '(iii) DCFC + L2', n3, n2};
    for d = 1:3
        nL = designs{d,2};  nD = designs{d,3};  kW = L2*nL + DC*nD;
        r = run_pf(S, node, kW, pf);               % confirmation power flow
        assert(r.ok, 'Design violates a limit');
        if d == 2, extra = DC; else, extra = L2; end
        more = run_pf(S, node, kW + extra, pf);    % one more charger must fail
        assert(~more.ok, 'One more charger would still fit');
        say('   %-16s L2 %4d  DCFC %3d  %.1f kW  Vmin %.4f (bus %d)  load %.2f%% (line %s)  ok=%d; one more: ok=%d\n', ...
            designs{d,1}, nL, nD, kW, r.Vlo, r.jlo, r.Lmax, lname(S, r.kmax), r.ok, more.ok);
        chg(end+1,:) = {node, designs{d,1}, nL, nD, kW, r.Vlo, r.jlo, r.Lmax, lname(S, r.kmax), 'None'}; %#ok<AGROW>
    end
    say('\n');
end
fclose(logf);
writetable(cell2table(cap, 'VariableNames', {'Node','Pmax_kW','LimitingElement','MinV_pu','MinV_Bus', ...
    'MaxLoading_pct','MaxLoading_Line','Base_MinV_pu','Base_MaxLoading_pct'}), fullfile(out, 'Part1_HostingCapacity.csv'));
writetable(cell2table(chg, 'VariableNames', {'Node','Design','L2','DCFC','Station_kW','MinV_pu','MinV_Bus', ...
    'MaxLoading_pct','MaxLoading_Line','Violations'}), fullfile(out, 'Part1_ChargerDesigns.csv'));
end

% ------------------------------------------------------------------------
function [lo, fail, n] = bisect(S, node, pf)
lo = 0;  hi = 10000;  n = 2;             % lo must pass, hi must fail
a = run_pf(S, node, lo, pf);  fail = run_pf(S, node, hi, pf);
assert(a.ok && ~fail.ok, 'Bisection bracket is not valid');
while hi - lo > 1
    mid = floor((lo + hi)/2);
    r = run_pf(S, node, mid, pf);  n = n + 1;
    if r.ok, lo = mid; else, hi = mid; fail = r; end
end
end

% ------------------------------------------------------------------------
function S = setup(indir)                % fixed 16:00 operating point
rd = @(f) readtable(fullfile(indir, f), 'VariableNamingRule', 'preserve');
ln = rd('line parameters.csv');  ld = rd('base loads.csv');
lm = rd('load multipliers.csv'); g = rd('wind and solar real powers.csv');
rt = rd('line_ratings.csv');
S.N = height(ln);  S.from = ln.from_bus;  S.to = ln.to_bus;
S.Irated = rt.I_rated_A;  S.Vmin = 0.95;  S.Vmax = 1.05;
assert(isequal([rt.from_bus rt.to_bus], [ln.from_bus ln.to_bus]));
G.N = S.N;  G.rk = ln.r_ohm;  G.xk = ln.x_ohm;  G.Vo = 12660;
C = eye(S.N);
for k = 1:S.N
    up = S.from(k) - 1;
    if up >= 1, C(k, up) = 1; end
end
G.L = abs(inv(C));
LF = lm.LoadFactor(lm.Hour == 16);  h = g(g.Hour == 16, :);
p = 1e3*ld.P_KW(2:end)*LF;  q = 1e3*ld.Q_KVAR(2:end)*LF;
bus = [25 18 33 22];                     % wind 1, wind 2, PV 1, PV 2
Pg  = [h.Wind1kw h.Wind2kw h.PV1kw h.PV2kw];
Qg  = [-400 -400 -300 -300];             % kvar, all absorbing
p(bus-1) = p(bus-1) - 1e3*Pg(:);
q(bus-1) = q(bus-1) - 1e3*Qg(:);
G.pN = p;  G.qN = q;
G.tap_ratio = ones(S.N, 1);
G.tap_ratio(5)  = 1;                     % regulator 1, n = 0
G.tap_ratio(10) = 1 + 0.00625*2;         % regulator 2, n = +2
S.G = G;
end

% ------------------------------------------------------------------------
function r = run_pf(S, node, kW, pf)     % one SolveDistFlow run + limit checks
G = S.G;
G.pN(node-1) = G.pN(node-1) + 1e3*kW;
G.qN(node-1) = G.qN(node-1) + 1e3*kW*tan(acos(pf));
y = SolveDistFlow(G, 50, 1e-6);
P = y{1};  Q = y{2};  V = y{3};
r.converged = norm(abs(y{5}), 1) < 1e-6 && all(isfinite(V)) && isreal(V);
% Independent balance check at every node, P and Q (the solver checks P only)
I2 = (P.^2 + Q.^2)./V(S.from).^2;        % (sqrt(3)*I)^2
resP = P - G.rk.*I2 - G.pN;  resQ = Q - G.xk.*I2 - G.qN;
for k = 1:S.N
    if S.from(k) > 1
        resP(S.from(k)-1) = resP(S.from(k)-1) - P(k);
        resQ(S.from(k)-1) = resQ(S.from(k)-1) - Q(k);
    end
end
r.res = max(abs([resP; resQ]));          % W / var
r.converged = r.converged && r.res < 1;
r.V_pu = V/G.Vo;
r.I_A = sqrt(P.^2 + Q.^2)./(sqrt(3)*V(S.from));
r.loading = 100*r.I_A./S.Irated;
r.badV = find(r.V_pu < S.Vmin | r.V_pu > S.Vmax);
r.badI = find(r.I_A > S.Irated);
r.ok = r.converged && isempty(r.badV) && isempty(r.badI);
[r.Vlo, r.jlo] = min(r.V_pu);  [r.Vhi, r.jhi] = max(r.V_pu);
[r.Lmax, r.kmax] = max(r.loading);
end

% ------------------------------------------------------------------------
function s = lname(S, k)
s = sprintf('%d-%d', S.from(k), S.to(k));
end

function s = violations(S, r)
p = {};
for k = r.badI(:)', p{end+1} = ['Line ' lname(S,k) ' over-current']; end %#ok<AGROW>
for j = r.badV(:)', p{end+1} = sprintf('Bus %d voltage', j); end %#ok<AGROW>
if ~r.converged, p{end+1} = 'No convergence'; end
s = strjoin(p, '; ');
end

function both(f, varargin)
fprintf(varargin{:});  fprintf(f, varargin{:});
end

% ------------------------------------------------------------------------
function make_figure(S, node, P, V, LD, Pmax, file)
col = [42 120 214; 235 104 52; 27 175 122]/255;
i = find(P == Pmax);
[~, kl] = sort(LD(:,i), 'descend');  kl = kl(1:3);       % 3 most loaded lines at Pmax
[~, jv] = sort(V(:,i));              jv = jv(1:2);       % 2 lowest voltages at Pmax
if ~any(jv == node), jv(2) = node; end                   % always show the EV node
f = figure('Visible', 'off', 'Color', 'w', 'Position', [50 50 1200 1000]);
try theme(f, 'light'); catch, end
ax = axes(f, 'Position', [0.10 0.27 0.79 0.65]);
yyaxis(ax, 'left');  hold(ax, 'on');
h = gobjects(0);  t = {};
for n = 1:3
    h(end+1) = plot(ax, P, LD(kl(n),:), '-', 'Color', col(n,:), 'LineWidth', 2.5, 'Marker', 'none'); %#ok<AGROW>
    t{end+1} = sprintf('Line %s loading (%d A)', lname(S, kl(n)), S.Irated(kl(n))); %#ok<AGROW>
end
h(end+1) = yline(ax, 100, '-', 'Color', [.2 .2 .2], 'LineWidth', 1.5);  t{end+1} = '100% of rating';
ylabel(ax, 'Line current / rating (%) - solid');  ylim(ax, [0 140]);  ax.YColor = [.15 .15 .15];
yyaxis(ax, 'right');  hold(ax, 'on');
sty = {'--', ':'};  vc = [110 60 160; 110 60 160]/255;
for n = 1:2
    h(end+1) = plot(ax, P, V(jv(n),:), sty{n}, 'Color', vc(n,:), 'LineWidth', 2.5, 'Marker', 'none'); %#ok<AGROW>
    t{end+1} = sprintf('Bus %d voltage', jv(n)); %#ok<AGROW>
end
h(end+1) = yline(ax, 0.95, '-.', 'Color', [.45 .45 .45], 'LineWidth', 1.5);  t{end+1} = '0.95 p.u. limit';
ylabel(ax, 'Bus voltage (p.u.) - dashed / dotted');  ylim(ax, [0.92 1.06]);  ax.YColor = [.15 .15 .15];
h(end+1) = xline(ax, Pmax, ':', 'Color', [.2 .2 .2], 'LineWidth', 2);
t{end+1} = sprintf('Hosting capacity = %d kW', Pmax);
xlabel(ax, sprintf('EV real power at node %d (kW)', node));  xlim(ax, [0 P(end)]);
title(ax, sprintf('Node %d: EV hosting capacity %d kW', node, Pmax));
ax.FontSize = 18;  ax.XGrid = 'on';  ax.GridAlpha = 0.12;  ax.XAxis.Exponent = 0;
lg = legend(ax, h, t, 'NumColumns', 2, 'FontSize', 15, 'Box', 'off');
lg.Position = [0.08 0.01 0.84 0.17];
exportgraphics(f, file, 'Resolution', 200);
close(f);
end
