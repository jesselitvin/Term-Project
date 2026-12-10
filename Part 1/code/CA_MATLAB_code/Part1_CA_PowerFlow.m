% =========================================================================
%  ECE 9613 Term Project - Part 1: EV charger hosting capacity at 16:00
%  CA power-flow driver (single power flow)                 version 2.0
% =========================================================================
%
%  WHAT THIS SCRIPT DOES
%  It runs ONE power flow of the 33-bus feeder at hour 16 with the CA's
%  DistFlow solver (SolveDistFlow.m, in this same folder), after adding ONE
%  EV charging station that you describe in the "USER INPUT" block below:
%      EV_bus  = the bus where the station is connected (Bus ID, 2..33)
%      EV_kW   = the real power the station draws from the grid (kW)
%      EV_pf   = the power factor of the station (lagging, 0 < pf <= 1)
%  It then prints every bus voltage, every line current and its rating, and
%  says which limit (if any) is violated.
%
%  HOW TO USE IT
%  1. Keep the folder layout:   CA_MATLAB_code/  (this file + SolveDistFlow.m)
%                               inputs/          (the five CSV files)
%  2. Edit the three numbers in the USER INPUT block and run the script
%     (MATLAB: press Run / F5; Octave: run Part1_CA_PowerFlow).
%  3. Read the printed tables, or use the variables left in the workspace:
%        V_pu      (33x1)  bus voltages in pu, bus 1 first
%        I_A       (32x1)  line currents in A (sending end), line k ends at bus k+1
%        loading   (32x1)  I_A ./ I_rated * 100  (%)
%        ok        (true/false)  true if the power flow converged and no
%                  voltage or current limit is violated
%
%  Running it by hand for many EV sizes is slow. Making it run many cases
%  automatically (a loop over EV_kW, a search, a function wrapper, ...) is
%  part of YOUR work in Part 1. You may restructure this script for that,
%  but the power flow itself must be solved by SolveDistFlow.m.
%
%  The rest of the script sets up the fixed operating point of Part 1 (hour
%  16, DER P and Q, regulator taps). Do not change it.
% =========================================================================

clear; clc;

%% ======================= USER INPUT (edit these) ========================
EV_bus = 21;      % Bus ID of the EV charging station (integer, 2..33)
EV_kW  = 1000;    % EV station real power drawn from the grid (kW, >= 0)
EV_pf  = 0.99;    % EV station power factor (lagging; 1.0 means Q_EV = 0)
%% ========================================================================

%% ---------------- Fixed operating point of Part 1 (do not edit) ---------
hour   = 16;                  % 4:00 pm
Vnom   = 12660;               % V, line-to-line, substation (bus 1) voltage
Vmin   = 0.95;  Vmax = 1.05;  % pu voltage limits
% DER reactive power at hour 16 (kvar, + = inject, - = absorb)
Q_Wind1 = -400;  Q_Wind2 = -400;  Q_PV1 = -300;  Q_PV2 = -300;
bus_Wind1 = 25;  bus_Wind2 = 18;  bus_PV1 = 33;  bus_PV2 = 22;
% Regulator taps, Tap = Vs/Vr = 1 + 0.00625*n
n_reg1 = 0;    % regulator #1, line 5-6   (line index 5)
n_reg2 = 2;    % regulator #2, line 10-11 (line index 10)
MaxIter = 50;  tol = 1e-6;    % solver settings (tol is in W)

%% ---------------- Check the user input ----------------------------------
if EV_bus ~= round(EV_bus) || EV_bus < 2 || EV_bus > 33
    error('EV_bus must be an integer from 2 to 33 (bus 1 is the substation).');
end
if EV_kW < 0, error('EV_kW must be >= 0.'); end
if EV_pf <= 0 || EV_pf > 1, error('EV_pf must be in (0, 1].'); end

%% ---------------- Read the input files ----------------------------------
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
addpath(here);                                         % so SolveDistFlow.m is found
indir = fullfile(here, '..', 'inputs');

fid = fopen(fullfile(indir, 'line parameters.csv'));
c = textscan(fid, '%f %f %f %f %f', 'Delimiter', ',', 'HeaderLines', 1); fclose(fid);
from_bus = c{2};  to_bus = c{3};  r_ohm = c{4};  x_ohm = c{5};

fid = fopen(fullfile(indir, 'base loads.csv'));
c = textscan(fid, '%f %s %f %f', 'Delimiter', ',', 'HeaderLines', 1); fclose(fid);
P_base_kW = c{3};  Q_base_kvar = c{4};                 % 33x1, bus 1 first

fid = fopen(fullfile(indir, 'load multipliers.csv'));
c = textscan(fid, '%f %f', 'Delimiter', ',', 'HeaderLines', 1); fclose(fid);
LF = c{2}(c{1} == hour);

fid = fopen(fullfile(indir, 'wind and solar real powers.csv'));
c = textscan(fid, '%f %f %f %f %f', 'Delimiter', ',', 'HeaderLines', 1); fclose(fid);
row = (c{1} == hour);
P_PV1 = c{2}(row);  P_PV2 = c{3}(row);  P_Wind1 = c{4}(row);  P_Wind2 = c{5}(row);

fid = fopen(fullfile(indir, 'line_ratings.csv'));
c = textscan(fid, '%f %f %f %f %f', 'Delimiter', ',', 'HeaderLines', 1); fclose(fid);
I_rated = c{4};                                        % A, 32x1

%% ---------------- Build the Grid structure for SolveDistFlow ------------
N = numel(r_ohm);                                      % 32 lines
Grid.N  = N;
Grid.rk = r_ohm;
Grid.xk = x_ohm;
Grid.Vo = Vnom;
C = eye(N);                                            % line k ends at bus k+1
for k = 1:N
    up = from_bus(k) - 1;                              % line feeding the from-bus of line k
    if up >= 1, C(k, up) = 1; end
end
Grid.L = abs(inv(C));

% Net load at buses 2..33 (entry k = bus k+1), in W and var
pN = 1e3 * P_base_kW(2:end)   * LF;
qN = 1e3 * Q_base_kvar(2:end) * LF;
der_bus = [bus_Wind1; bus_Wind2; bus_PV1; bus_PV2];
der_P   = [P_Wind1;   P_Wind2;   P_PV1;   P_PV2];      % kW
der_Q   = [Q_Wind1;   Q_Wind2;   Q_PV1;   Q_PV2];      % kvar
for k = 1:4                                            % generation = negative load
    pN(der_bus(k)-1) = pN(der_bus(k)-1) - 1e3*der_P(k);
    qN(der_bus(k)-1) = qN(der_bus(k)-1) - 1e3*der_Q(k);
end

% ---- EV charging station (from the USER INPUT block) ----
EV_kvar = EV_kW * tan(acos(EV_pf));                    % lagging pf: it consumes Q
pN(EV_bus-1) = pN(EV_bus-1) + 1e3*EV_kW;
qN(EV_bus-1) = qN(EV_bus-1) + 1e3*EV_kvar;
Grid.pN = pN;
Grid.qN = qN;

tap = ones(N, 1);
tap(5)  = 1 + 0.00625*n_reg1;
tap(10) = 1 + 0.00625*n_reg2;
Grid.tap_ratio = tap;

%% ---------------- Run ONE power flow with the CA code -------------------
y = SolveDistFlow(Grid, MaxIter, tol);
P_W   = y{1};                  % W,   real power entering each line (sending end)
Q_var = y{2};                  % var, reactive power entering each line
V_V   = y{3};                  % V,   line-to-line voltage of buses 1..33
mismatch = norm(abs(y{5}), 1); % W,   solver residual
converged = (mismatch < tol) && all(isfinite(V_V)) && isreal(V_V);
if ~converged
    warning('SolveDistFlow did not converge (residual %.3g W). Results are not valid.', mismatch);
end

%% ---------------- Post-processing: voltages, currents, limits -----------
V_pu    = V_V / Vnom;
I_A     = sqrt(P_W.^2 + Q_var.^2) ./ (sqrt(3) * V_V(from_bus));   % note the sqrt(3)
loading = 100 * I_A ./ I_rated;

badV = find(V_pu < Vmin | V_pu > Vmax);
badI = find(I_A > I_rated);
ok   = converged && isempty(badV) && isempty(badI);   % no convergence = not acceptable

%% ---------------- Print the results -------------------------------------
fprintf('Part 1 single power flow (CA DistFlow), hour %d, load multiplier %.6f\n', hour, LF);
fprintf('EV station: bus %d, P = %.1f kW, pf = %.4f lagging, Q = %.1f kvar\n\n', ...
        EV_bus, EV_kW, EV_pf, EV_kvar);

fprintf(' Bus   V (pu)\n');
for j = 1:33
    flag = '';
    if V_pu(j) < Vmin, flag = '  << below 0.95'; elseif V_pu(j) > Vmax, flag = '  << above 1.05'; end
    fprintf(' %3d   %.4f%s\n', j, V_pu(j), flag);
end

fprintf('\n Line     P (kW)   Q (kvar)    I (A)  Rating (A)  Loading (%%)\n');
for k = 1:N
    flag = '';
    if I_A(k) > I_rated(k), flag = '  << over rating'; end
    fprintf(' %2d-%-2d  %9.1f  %9.1f  %7.1f  %10.0f  %10.1f%s\n', from_bus(k), to_bus(k), ...
            P_W(k)/1e3, Q_var(k)/1e3, I_A(k), I_rated(k), loading(k), flag);
end

[Vlo, jlo] = min(V_pu);  [Vhi, jhi] = max(V_pu);  [Lmax, kmax] = max(loading);
fprintf('\nLowest voltage : %.4f pu at bus %d\n', Vlo, jlo);
fprintf('Highest voltage: %.4f pu at bus %d\n', Vhi, jhi);
fprintf('Highest loading: %.1f %% on line %d-%d\n', Lmax, from_bus(kmax), to_bus(kmax));
if ~converged
    fprintf('RESULT: POWER FLOW DID NOT CONVERGE - this EV size is not acceptable.\n');
elseif ok
    fprintf('RESULT: no voltage or line current limit is violated.\n');
else
    fprintf('RESULT: LIMIT VIOLATED:');
    for j = badV(:)', fprintf('  bus %d voltage;', j); end
    for k = badI(:)', fprintf('  line %d-%d current;', from_bus(k), to_bus(k)); end
    fprintf('\n');
end
