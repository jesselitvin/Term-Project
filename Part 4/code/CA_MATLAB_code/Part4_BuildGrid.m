% Part 4: build the CA Grid struct for any radial configuration, so that the UNMODIFIED
% SolveDistFlow.m can solve it.
%
% SolveDistFlow.m needs line k to end at bus k+1, with each line's from-bus numbered lower
% than its to-bus. A reconfigured feeder breaks the original numbering, so the buses are
% re-labelled here: starting from bus 1, the next label always goes to the smallest original
% bus number among the buses whose feeding bus is already labelled. The normal configuration
% therefore keeps its original numbering exactly.
%
% Regulators keep Tap = V5/V6 and V10/V11 whatever the direction of power flow. As in
% SolveDistFlow.m the tap acts at the load-side end of the line (bus 6, bus 11):
% V_inner = Tap * V_load-side, with the line impedance between the source-side bus and the
% inner point. If the tree reaches the regulator from its load side (possible only for #2,
% bus 11 fed through 12-22 and 11-12), the line is entered as two lines in tree order:
%   bus 11 -> virtual bus : r = x = 0, tap_ratio = 1/Tap   (so V_virtual = Tap * V11)
%   virtual bus -> bus 10 : the line's r and x, tap_ratio = 1
%
% Inputs:  lines = all 35 lines (from_bus, to_bus, r_ohm, x_ohm); bits = 1x8 switch states in
%          the order 25-29, 8-21, 12-22, 2-19, 3-23, 6-26, 7-8, 11-12 (1 = closed);
%          p, q = net load of buses 2..33 in kW / kvar (original numbering, DER P and Q
%          already applied); t1, t2 = tap ratios of regulators #1 and #2.
% Outputs: Grid for SolveDistFlow; back(b) = CA bus index of original bus b (1..33), so that
%          V = y{3}(back) / Grid.Vo; nrev = number of regulators entered in reverse.
function [Grid, back, nrev] = Part4_BuildGrid(lines, bits, p, q, t1, t2)
SW  = [25 29; 8 21; 12 22; 2 19; 3 23; 6 26; 7 8; 11 12];
REG = [5 6; 10 11];
nb = 33;
u = lines.from_bus;  v = lines.to_bus;
closed = true(height(lines), 1);
for s = 1:8
    m = (u == SW(s,1) & v == SW(s,2)) | (u == SW(s,2) & v == SW(s,1));
    assert(nnz(m) == 1, 'switchable line %d-%d not found', SW(s,1), SW(s,2));
    closed(m) = bits(s) == 1;
end
assert(nnz(closed) == nb - 1, 'a radial 33-bus network needs exactly 32 closed lines');
idx = find(closed);

% ---- tree search from bus 1 (connected + 32 lines = radial)
parent = zeros(nb, 1);  pline = zeros(nb, 1);  seen = false(nb, 1);  seen(1) = true;  stack = 1;
while ~isempty(stack)
    a = stack(end);  stack(end) = [];
    for i = idx'
        if u(i) == a, b = v(i); elseif v(i) == a, b = u(i); else, continue; end
        if ~seen(b)
            seen(b) = true;  parent(b) = a;  pline(b) = i;  stack(end+1) = b; %#ok<AGROW>
        end
    end
end
assert(all(seen), 'configuration does not reach every bus (it has a loop)');

% ---- directed lines [from to r x regulator mode]; mode 1 = tap, -1 = 1/tap; virtual buses 101, 102
E = zeros(0, 6);  nv = 100;  nrev = 0;
for b = 2:nb
    a = parent(b);  i = pline(b);
    reg = find((REG(:,1) == a & REG(:,2) == b) | (REG(:,1) == b & REG(:,2) == a));
    if isempty(reg)
        E(end+1, :) = [a b lines.r_ohm(i) lines.x_ohm(i) 0 0]; %#ok<AGROW>
    elseif REG(reg,1) == a                                  % fed from the source side: normal
        E(end+1, :) = [a b lines.r_ohm(i) lines.x_ohm(i) reg 1]; %#ok<AGROW>
    else                                                    % fed from the load side
        nv = nv + 1;  nrev = nrev + 1;
        E(end+1, :) = [a nv 0 0 reg -1]; %#ok<AGROW>
        E(end+1, :) = [nv b lines.r_ohm(i) lines.x_ohm(i) 0 0]; %#ok<AGROW>
    end
end

% ---- labels
order = 1;  avail = E(E(:,1) == 1, 2)';
while ~isempty(avail)
    ks = zeros(size(avail));
    for j = 1:numel(avail)
        n = avail(j);
        if n < 100, ks(j) = n; else, ks(j) = E(E(:,1) == n, 2) - 0.5; end
    end
    [~, j] = min(ks);  n = avail(j);  avail(j) = [];
    order(end+1) = n; %#ok<AGROW>
    avail = [avail, E(E(:,1) == n, 2)']; %#ok<AGROW>
end
N = numel(order) - 1;
assert(N == size(E, 1));

Grid.N = N;  Grid.Vo = 12660;
Grid.rk = zeros(N, 1);  Grid.xk = zeros(N, 1);  Grid.tap_ratio = ones(N, 1);
Grid.pN = zeros(N, 1);  Grid.qN = zeros(N, 1);
from = zeros(N, 1);  t = [t1 t2];
for k = 1:N
    n = order(k + 1);
    e = E(E(:,2) == n, :);
    from(k) = find(order == e(1));                          % CA bus index (bus 1 = 1)
    assert(from(k) < k + 1);
    Grid.rk(k) = e(3);  Grid.xk(k) = e(4);
    if e(5) > 0
        Grid.tap_ratio(k) = t(e(5)) ^ e(6);
    end
    if n < 100
        Grid.pN(k) = 1000 * p(n - 1);  Grid.qN(k) = 1000 * q(n - 1);   % W, var
    end
end
C = eye(N);                                                 % the CA snippet, with the new labels
for k = 1:N
    up = from(k) - 1;
    if up >= 1, C(k, up) = 1; end
end
Grid.L = abs(inv(C));
back = zeros(nb, 1);
for b = 1:nb, back(b) = find(order == b); end
end
