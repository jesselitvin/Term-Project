# Project equations and problem setups

ECE-GY 6623 term project. The problem setups for each part, as solved, for use in the report. Checked against the code on 12/04/2026; Stage 3 checks (Parts 3 and 4) completed 12/05/2026.

---

## 0. Common model

**Network.** 33 buses, 32 lines, 12.66 kV line-to-line (V₀ = 12,660 V), balanced three-phase totals. Line k runs from its parent bus π(k) to bus k+1. Bus 1 is the slack, V₁ = 1.0 pu.

**Loads and DERs.** Bus loads are base load × hourly multiplier (P and Q). Generation is negative load; positive Q means injection:

```
p_j = p_j^load − P_j^gen          q_j = q_j^load − Q_j^DER
Wind #1 at bus 25, wind #2 at bus 18   (|Q| ≤ 400 kvar)
PV #1 at bus 33,   PV #2 at bus 22     (|Q| ≤ 300 kvar; Q = 0 in hours 1–4, 20–24)
```

**Exact DistFlow (as in SolveDistFlow.m; backward/forward sweep).** For line k with resistance r_k, reactance x_k, z_k = r_k² + x_k²:

```
P_k = p_{k+1} + Σ_{children c of bus k+1} P_c + r_k (P_k² + Q_k²) / V²_{π(k)}
Q_k = q_{k+1} + Σ_{children c of bus k+1} Q_c + x_k (P_k² + Q_k²) / V²_{π(k)}

V²_{k+1} = [ V²_{π(k)} − 2 (r_k P_k + x_k Q_k) + z_k (P_k² + Q_k²) / V²_{π(k)} ] / Tap_k²
```

Tap_k = 1 except on the two regulator lines: regulator #1 on line 5–6, regulator #2 on line 10–11. The tap is applied after the line's voltage drop (load side), as in SolveDistFlow.m.

**Regulators.**

```
Tap = V_s / V_r = 1 + 0.00625 n,     n ∈ {−16, …, +16}   (33 steps; 33² = 1,089 tap pairs)
```

A higher tap means a lower load-side voltage.

**Voltage limits.** 0.95 ≤ V_j ≤ 1.05 pu for every bus j.

**Metric (Parts 2–4).** RMS voltage deviation over all 33 buses, including bus 1:

```
Part 2 (one hour):   M = sqrt( (1/33) Σ_{j=1..33} (V_j − 1)² )
Parts 3–4 (24 h):    M = sqrt( (1/24)(1/33) Σ_{t=1..24} Σ_{j=1..33} (V_{j,t} − 1)² )
```

The squared day metric is the mean of the squared hourly metrics, not the mean of the hourly metrics.

**Validation.** Every reported number comes from SolveDistFlow.m. The Python exact DistFlow used in the searches agrees with it to within 7.4e-12 pu (Part 2, 36 points) and 5.0e-12 pu (Part 3, 72 hourly points).

---

## 1. Part 1: EV hosting capacity at 16:00

For each node i ∈ {21, 24, 9}, find the largest EV station load the network can host at the 16:00 operating point:

```
maximize    P_EV                                       (integer kW)
subject to  EV load at node i:  P_EV,  Q_EV = P_EV · tan(arccos 0.99)
            power flow solved by SolveDistFlow.m (unmodified)
            0.95 ≤ V_j ≤ 1.05 pu,          j = 1..33
            I_k ≤ I_k^rated,               k = 1..32   (line_ratings.csv)
```

**Method: bisection.** Start with lo = 0 kW (must pass) and hi = 10,000 kW (must fail). Repeat until hi − lo = 1:

```
mid = floor((lo + hi) / 2)
if all limits hold at mid:  lo = mid   else:  hi = mid
P_max = lo
```

A 1-kW sweep from 0 to 1.15 P_max confirmed that feasibility switches from pass to fail exactly once.

**Charger designs** (L2 = 7.2 kW, DCFC = 150 kW):

```
(i)   L2 only:      N_L2 = floor(P_max / 7.2)
(ii)  DCFC only:    N_DC = floor(P_max / 150)
(iii) DCFC + L2:    N_DC = floor(P_max / 150),   N_L2 = floor((P_max − 150 N_DC) / 7.2)
```

Each design was confirmed with its own power flow, and adding one more charger was confirmed to break a limit.

---

## 2. Part 2: voltage regulation at 20:00

**Decision variables:** Q_w1, Q_w2 (continuous, ±400 kvar) and tap steps n1, n2 (integer, −16…+16). PV Q = 0 (night).

**Full problem (mixed-integer, nonlinear):**

```
minimize    M² = (1/33) Σ_{j=1..33} (V_j(Q_w1, Q_w2, n1, n2) − 1)²
over        Q_w1, Q_w2 ∈ [−400, 400] kvar,   n1, n2 ∈ {−16, …, +16}
subject to  exact DistFlow (Section 0)
            0.95 ≤ V_j ≤ 1.05,   j = 2..33
```

### Method A: exact enumeration (the answer)

Outer loop over all 1,089 tap pairs. For each fixed pair (n1, n2), the Q subproblem is:

```
minimize    F(Q) = (1/33) Σ_{j=1..33} (V_j(Q; n1, n2) − 1)²
over        Q = (Q_w1, Q_w2)
subject to  V(Q) = DistFlow solution (exact, nonlinear; slack V_1 = 1.0)
            −400 ≤ Q_w1, Q_w2 ≤ 400 kvar
```

1. Score a 17 × 17 grid at 50-kvar steps (289 power flows) and take the lowest-objective point.
2. From it, run L-BFGS-B within the ±400 kvar box (finite-difference gradients, step 1e-4 kvar).
3. Check the voltage limits at the optimum. A pair that breaks them but beats the best feasible pair would be re-solved with SLSQP and the limits as constraints (none needed it; 184 of 1,089 pairs are feasible).
4. The answer is the feasible pair with the lowest F.

**Check:** a 5-kvar brute-force grid (161² = 25,921 points) on the top 5 pairs found nothing better than L-BFGS-B.

### Method B: LinDistFlow QP (comparison)

Squared voltages v_j = V_j², losses dropped, V₀ = 12,660 V. The regulator is linearized as an additive term:

```
v_{k+1} = v_{π(k)} − 2 (r_k P_k + x_k Q_k) / V₀² + τ_k,     τ_k = 1/Tap_k² − 1   (τ_k = 0 off the regulators)
```

This is linear in y = [Q_w1, Q_w2, τ1, τ2]:

```
v (buses 2..33) = v⁰ + G_u [Q_w1, Q_w2]ᵀ + G_τ [τ1, τ2]ᵀ
```

QP (convex):

```
minimize    (1/33) Σ_j ((v_j − 1) / 2)²          ((v − 1)/2 ≈ V − 1)
over        Q_w1, Q_w2 ∈ [−400, 400] kvar,   τ1, τ2 ∈ [1/1.1² − 1, 1/0.9² − 1]   (Tap ∈ [0.9, 1.1])
subject to  0.95² ≤ v_j ≤ 1.05²,   j = 2..33
```

Solved with SciPy SLSQP from three starts. Variants:

| Variant | Taps | Q |
|---|---|---|
| B0 | continuous τ from the QP (not a valid answer) | from the QP |
| B1 | B0's taps rounded to the nearest step | B0's Q |
| B2 | B0's taps rounded to the nearest step | QP re-solved for Q with τ fixed |
| B3 | MIQP: QP in Q solved for every one of the 1,089 integer pairs; lowest predicted value chosen | from that QP |

Every variant was then evaluated on the exact model and SolveDistFlow.m.

---

## 3. Part 3: voltage regulation over 24 h

**Decision variables (144):** for each hour t = 1…24, Q_w1,t, Q_w2,t, Q_pv1,t, Q_pv2,t (continuous) and n1,t, n2,t (integer).

**Full problem:**

```
minimize    M² = (1/24)(1/33) Σ_{t=1..24} Σ_{j=1..33} (V_{j,t} − 1)²
subject to  exact DistFlow in every hour
            0.95 ≤ V_{j,t} ≤ 1.05,                 j = 2..33, all t
            −400 ≤ Q_w1,t, Q_w2,t ≤ 400 kvar
            −300 ≤ Q_pv1,t, Q_pv2,t ≤ 300 kvar      (hours 5–19)
            Q_pv1,t = Q_pv2,t = 0                   (hours 1–4, 20–24)
            n1,t, n2,t ∈ {−16, …, +16}
            |n_i,t − n_i,t−1| ≤ 2,                  i = 1, 2;  t = 2..24
            n_i,24 = n_i,1,                         i = 1, 2
```

**Decomposition.** Hour t's Qs affect only hour t's voltages, and the objective is a sum over hours. So the problem splits exactly into per-(hour, tap pair) Q subproblems plus one tap-path problem.

### 3a. Q subproblem (Stage 1), for hour t and fixed taps (n1, n2)

```
minimize    F_t(Q) = (1/33) Σ_{j=1..33} (V_{j,t}(Q; n1, n2) − 1)²
over        Q = (Q_w1, Q_w2, Q_pv1, Q_pv2)
subject to  V_t(Q) = DistFlow solution (exact, nonlinear; slack V_1 = 1.0)
            0.95 ≤ V_{j,t} ≤ 1.05,       j = 2..33
            −400 ≤ Q_w1, Q_w2 ≤ 400 kvar
            −300 ≤ Q_pv1, Q_pv2 ≤ 300 kvar   (hours 5–19)
            Q_pv1 = Q_pv2 = 0                (hours 1–4, 20–24)
```

The cost table is c_t(n1, n2) = min F_t, or ∞ if no Q meets the limits (24 × 1,089 entries).

**Solver: SLSQP**, with the voltage limits as 64 inequality constraints (margin 10⁻⁷ pu inside the limits) and gradient ∇F = (2/33)(V − 1)ᵀ J, where J = ∂V/∂Q comes from forward differences (0.01 kvar). It runs from up to 3 starts, taken from a coarse grid (night 17 × 17 at 50 kvar; day 5⁴ at 200 kvar for wind and 150 kvar for PV):
1. the grid's lowest-objective point;
2. its best voltage-feasible point, or its least-violating point if none is feasible;
3. Q = 0.

The lowest result confirmed feasible by the exact power flow is kept.

### 3b. Tap path (Stage 2): cyclic dynamic program

State = tap pair n = (n1, n2). Allowed moves: ‖n_t − n_{t−1}‖_∞ ≤ 2. For each possible starting pair s (all 1,089, solved at once):

```
D_1^s(n) = c_1(s)                              if n = s,   ∞ otherwise
D_t^s(n) = c_t(n) + min_{m : ‖m − n‖_∞ ≤ 2} D_{t−1}^s(m),     t = 2..24

M*² = (1/24) · min_s D_24^s(s)                 (path must end where it started)
```

The optimal path is recovered by backtracking from the minimizing s. The DP is exhaustive, so it is exactly optimal given the cost table.

### 3c. Brute-force check of the cost table (Stage 3)

For each hour, the pairs checked are re-solved on the exact model by full grid search, then polished with SLSQP from the best feasible grid point:

| Hours | Free Qs | Grid | Points per tap pair |
|---|---|---|---|
| Night (1–4, 20–24) | Q_w1, Q_w2 | 5 kvar, −400…400 | 161² = 25,921 |
| Day (5–19) | 2 wind + 2 PV | 20 kvar, wind −400…400, PV −300…300 | 41² × 31² = 1,615,441 |

An entry is replaced if the check beats Stage 1 by more than a relative 10⁻⁹. Pairs checked: the schedule's pair ± 2 steps in every hour (25 per hour; no improvements), and all 1,089 pairs in the night hours (finished 12/05). No pair Stage 1 marked infeasible turned out feasible, and the largest gain anywhere was a relative 6.4 × 10⁻⁸ (hour 1, one pair, numerical noise), so the schedule is unchanged.

### Results

| Case | Day metric (pu) |
|---|---|
| Optimal schedule | 0.0071119 |
| Each hour on its own, ignoring the tap rules (lower bound, not valid) | 0.0067254 |
| Do nothing (Q = 0, taps 1.0) | 0.0237777, violates voltage |

---

## 4. Part 4: network reconfiguration over 24 h

**Decision variables (288):** for each hour t = 1…24, the states of the 8 switchable lines s_{ℓ,t} ∈ {0, 1} (1 = closed) and the 4 DER Qs (Q_w1,t, Q_w2,t, Q_pv1,t, Q_pv2,t). Both taps are fixed at 1.0125 (n = +2) all day.

Switchable lines ℓ (in this order everywhere): 25–29, 8–21, 12–22 (normally open); 2–19, 3–23, 6–26, 7–8, 11–12 (normally closed). The other 27 lines are always closed.

**Full problem:**

```
minimize    M² = (1/24)(1/33) Σ_{t=1..24} Σ_{j=1..33} (V_{j,t} − 1)²
subject to  exact DistFlow on the network formed by the closed lines in hour t
            closed lines form a tree reaching all 33 buses (radial, connected)
            Σ_ℓ |s_{ℓ,t} − s_{ℓ,t−1}| ≤ 2,      t = 2..24
            Σ_ℓ |s_{ℓ,1} − s_{ℓ,24}| ≤ 2        (hour 24 → hour 1 of the next day)
            0.95 ≤ V_{j,t} ≤ 1.05,               j = 2..33, all t
            −400 ≤ Q_w1,t, Q_w2,t ≤ 400 kvar
            −300 ≤ Q_pv1,t, Q_pv2,t ≤ 300 kvar    (hours 5–19)
            Q_pv1,t = Q_pv2,t = 0                 (hours 1–4, 20–24)
            Tap_1 = V_5 / V_6 = 1.0125,  Tap_2 = V_10 / V_11 = 1.0125   (whatever the flow direction)
```

The network has 35 lines (32 plus 3 ties), and a tree on 33 buses has exactly 32 lines, so exactly 3 of the 8 switchable lines are open every hour. Opening or closing a single line breaks radiality, so every change is a swap (one line closed, one opened), and the switching rule allows at most one swap per hour.

### 4a. Valid configurations

A configuration C is a vector of the 8 switch states with 3 zeros. Of the C(8,3) = 56 candidates, **24 are radial and connected** (checked by a tree search from bus 1). They are listed in `Part 4\work\configs.csv`. The normal configuration (25–29, 8–21, 12–22 open) is one of them.

### 4b. Power flow on any configuration

**Re-labelling.** A tree search from bus 1 gives each bus its feeding bus. Buses are then re-labelled so that, as SolveDistFlow.m requires, line k ends at bus k+1 and each line's from-bus has a lower label than its to-bus. The next label always goes to the smallest original bus number among the buses whose feeding bus is already labelled, so the normal configuration keeps its original numbering.

With π(k) = the label of the from-bus of line k, the equations are those of Section 0:

```
P_k = p_{k+1} + Σ_{children c of bus k+1} P_c + r_k (P_k² + Q_k²) / V²_{π(k)}
Q_k = q_{k+1} + Σ_{children c of bus k+1} Q_c + x_k (P_k² + Q_k²) / V²_{π(k)}
V²_{k+1} = [ V²_{π(k)} − 2 (r_k P_k + x_k Q_k) + z_k (P_k² + Q_k²) / V²_{π(k)} ] / τ_k²
```

τ_k = 1 for a plain line.

**Regulators.** The device stays on its line: its impedance runs from the source-side bus (5 or 10) to an inner point m, and an ideal transformer sets V_m = Tap · V_load-side (bus 6 or 11). This is how SolveDistFlow.m applies the tap.

- **Fed from the source side** (normal direction; always the case for regulator #1, because lines 1–2 … 5–6 are not switchable): one line, τ = Tap:

```
V_6² = [ V_5² − 2 (r P + x Q) + z (P² + Q²) / V_5² ] / Tap²
```

- **Fed from the load side** (regulator #2 when bus 11 is fed through 12–22 and 11–12; 3 of the 24 configurations): two lines in tree order, a zero-impedance line 11 → m with τ = 1/Tap, then m → 10 with the line's r and x:

```
V_m²  = Tap² · V_11²
V_10² = V_m² − 2 (r P + x Q) + z (P² + Q²) / V_m²        (P, Q = flow from m toward bus 10)
```

Both forms describe the same device, so Tap = V_10 / V_11 is kept under reverse flow.

**Independent check: Newton-Raphson AC power flow.** This works on the original bus numbering and never uses the tree. Each line adds its series admittance y = 1/(r + jx) to the admittance matrix Y. A regulator line (s = source side, l = load side) uses the off-nominal tap model, the same in either flow direction:

```
Y_ss += y      Y_sl −= Tap · y      Y_ls −= Tap · y      Y_ll += Tap² · y
```

The mismatch equations V_j (Y V)_j* = −(p_j + j q_j) for j = 2..33 (V_1 = 1∠0) are solved by Newton-Raphson in polar form to 10⁻¹² pu.

**Agreement** (720 points: all 24 configurations, hours 1, 6, 12, 17, 20, 24, five Q settings each):

| Comparison | max \|ΔV\| (pu) |
|---|---|
| Tree DistFlow vs Newton-Raphson | 8.7e-14 |
| Tree DistFlow vs unmodified SolveDistFlow.m on the re-labelled networks | 1.2e-13 (reversed-regulator points: 7.3e-14) |
| Normal configuration vs the Part 3 model | 0 (identical) |

The power drawn at bus 1 agrees with Newton-Raphson to 1.3e-9 kW. It equals the total net load plus non-negative losses at every point.

### 4c. Q subproblem (Stage 1), for hour t and fixed configuration C

```
minimize    F_t(Q) = (1/33) Σ_{j=1..33} (V_{j,t}(Q; C) − 1)²
over        Q = (Q_w1, Q_w2, Q_pv1, Q_pv2)
subject to  V_t(Q) = DistFlow solution on configuration C (4b; taps 1.0125; slack V_1 = 1.0)
            0.95 ≤ V_{j,t} ≤ 1.05,       j = 2..33
            −400 ≤ Q_w1, Q_w2 ≤ 400 kvar
            −300 ≤ Q_pv1, Q_pv2 ≤ 300 kvar   (hours 5–19)
            Q_pv1 = Q_pv2 = 0                (hours 1–4, 20–24)
```

The cost table is c_t(C) = min F_t, or ∞ if no Q meets the limits (24 × 24 entries). The solver is the same as in Part 3: SLSQP with the 64 voltage limits as constraints, from up to 3 starts taken from a coarse grid.

### 4d. Switching path (Stage 2): cyclic dynamic program

State = configuration C. Let h(C', C) = Σ_ℓ |s_ℓ(C) − s_ℓ(C')| be the number of switch changes (0 or 2 between valid configurations). For each possible starting configuration s:

```
D_1^s(C) = c_1(s)                              if C = s,   ∞ otherwise
D_t^s(C) = c_t(C) + min_{C' : h(C', C) ≤ 2} D_{t−1}^s(C'),     t = 2..24

M*² = (1/24) · min_s  min_{C : h(C, s) ≤ 2} D_24^s(C)
```

Unlike Part 3, where hour 24's taps must equal hour 1's, the closing condition here is a move limit: hour 24's configuration must be within one swap of hour 1's. The DP is exhaustive, so it is exactly optimal given the cost table.

### 4e. Brute-force check of the cost table (Stage 3)

With only 24 configurations, every configuration in every hour is checked, using the same grids and SLSQP polish as Part 3 (3c):

| Hours | Free Qs | Grid | Points per configuration |
|---|---|---|---|
| Night (1–4, 20–24) | Q_w1, Q_w2 | 5 kvar, −400…400 | 161² = 25,921 |
| Day (5–19) | 2 wind + 2 PV | 20 kvar, wind −400…400, PV −300…300 | 41² × 31² = 1,615,441 |

Status (12/05): all 24 hours × 24 configurations checked. Zero improvements over Stage 1, and no configuration Stage 1 marked infeasible was feasible. Re-running Stage 2 left the schedule unchanged (Q values differ by at most 4 × 10⁻⁵ kvar; same configurations), so the metric stands.

### Results (final, after the full Stage 3 check; all metrics from SolveDistFlow.m)

| Case | Day metric (pu) |
|---|---|
| Optimal switching schedule (24 switch changes, at most 2 per hour incl. 24 → 1) | 0.0094243 |
| Each hour in its own best configuration, ignoring the switching limit (lower bound, not valid) | 0.0093814 |
| Normal configuration all day, best Q each hour | infeasible: no Q keeps 0.95–1.05 pu in hours 20–22 |
| Do nothing (normal configuration, Q = 0, taps 1.0125) | 0.0203430, violates voltage |

In hours 19–23 the schedule uses the configuration with 8–21, 6–26 and 7–8 open, in which regulator #2 is fed from bus 11.

