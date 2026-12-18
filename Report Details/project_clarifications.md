# Project clarifications

ECE-GY 6623 term project. Questions asked about the methods (Sets 1–2 on 12/04/2026, Parts 2–3; Set 3 on 12/07/2026, Parts 1–3; Set 4 on 12/08/2026, Part 3; Set 5 on 12/09/2026, Parts 2–3), with the answers checked against the code (`Part1_Bisection.m`, `part2_search.py`, `part3_stage1_tables.py`, `part3_stage2_schedule.py`, `part3_stage3_verify.py`) and the Stage 3 log.

---

## Set 1

### Part 2: what kind of optimization problem is the wind-Q search for each tap pair? Is the result a guaranteed optimum (is the problem convex)?

- **Form:** a smooth, nonlinear program in two variables, Q_wind1 and Q_wind2, each bounded to ±400 kvar (PV Q is 0 at hour 20). The objective is the RMS of (V − 1) over the 33 buses, computed with the exact DistFlow power flow. The search optimizes with only the ±400 bounds and checks the voltage limits afterwards; feasible pairs never needed the constrained (SLSQP) re-solve.
- **Solver:** a coarse 17 × 17 grid at 50-kvar steps, then L-BFGS-B started from the grid's best point.
- **Guaranteed global optimum?** No. The exact power-flow equations are nonlinear, so the problem is not provably convex. Only the LinDistFlow approximation is a convex QP, and it gave worse answers. The evidence for the global optimum is empirical:
  - with only two variables, the grid nearly covers the whole box;
  - a 5-kvar brute-force search confirmed the optimum for the top 5 tap pairs;
  - over the ±400 kvar range the objective behaves almost like a quadratic.

### Part 3: what are the variables?

For each hour t = 1…24:
- Q_wind1,t and Q_wind2,t: continuous, ±400 kvar.
- Q_PV1,t and Q_PV2,t: continuous, ±300 kvar in hours 5–19; fixed at 0 in hours 1–4 and 20–24.
- n1,t and n2,t: integer tap steps from −16 to +16, with Tap = 1 + 0.00625n.

That is 24 × 6 = 144 values: 76 free continuous Qs, 20 Qs fixed at 0, and 48 integer taps.

Coupling constraints between hours: each tap moves at most 2 steps per hour, and hour 24's taps equal hour 1's.

### Part 3: is the method to try every tap pair in each hour, find the best values of the other variables for it, and then find the best path from hour to hour?

Yes:
1. **Stage 1:** for every hour and all 1,089 tap pairs, find the best Qs. This builds a cost table by (hour, pair).
2. **Stage 2:** a dynamic program over tap pairs finds the cheapest cyclic path, with ±2 steps per hour and the path ending where it started.

The split is exact because hour t's Qs affect only hour t, and the day metric squared is the sum of hourly squared deviations (divided by 24), so the cost adds up hour by hour. The DP is therefore globally optimal given the tables. **Stage 3** checks the tables by brute force: the schedule's pair and its ±2-step neighbours in every hour (done 12/04, no improvements), plus all 1,089 pairs in the night hours (run started 12/04).

### Part 3: what kind of optimization problem is the Q subproblem?

A smooth, continuous, nonconvex nonlinear program:
- **Variables:** 2 Qs at night, 4 in the day.
- **Bounds:** box bounds on each Q.
- **Constraints:** 64 voltage inequalities, an upper and lower limit for each of the 32 buses other than the slack. Unlike Part 2, the limits are part of the solve.
- **Objective:** the mean of (V − 1)² over the 33 buses, from the exact DistFlow power flow.
- **Solver:** SLSQP from several starts.

As in Part 2, this guarantees a local optimum, not a proven global one. The evidence for global is empirical: the starts never disagreed, and the Stage 3 brute-force grids found no improvements.

---

## Set 2

### Part 2: for each tap pair, is there a mini-grid over the two wind Qs, followed by a search from the best grid point to refine the Qs?

Yes, with one detail:
- For each of the 1,089 tap pairs, a 17 × 17 grid of the two wind Qs at 50-kvar steps is scored (289 power flows).
- The grid point with the lowest objective is taken. Voltage limits are ignored at this step.
- From that point, L-BFGS-B searches continuously within ±400 kvar. It is not a finer grid: it follows the slope down to a local minimum, to any precision.
- Voltage limits are checked afterwards. A pair whose unconstrained optimum broke them, while beating the best feasible pair, would be re-solved with SLSQP and the limits as constraints; none needed it.

### Part 2: for each of the top 5 tap pairs, was there a brute-force grid from −400 to +400 kvar at 5-kvar steps instead of 50?

Yes. For each of the 5 best feasible pairs, every point of a 5-kvar grid on both wind Qs was scored: 161 × 161 = 25,921 power flows per pair. Points that break the voltage limits were thrown out.
- No optimizer ran after this grid; it was only compared with L-BFGS-B's answer.
- For all 5 pairs, the L-BFGS-B result was at least as good as the best grid point.

### What is L-BFGS-B?

A quasi-Newton optimizer for smooth problems whose only constraints are bounds on each variable.
- "BFGS": it builds an approximation of the curvature (the Hessian) from successive gradients.
- "L" (limited memory): it stores only the last few gradient updates.
- "B": it handles box bounds such as −400 ≤ Q ≤ 400.
- It cannot handle general constraints such as voltage limits, which is why Part 3 uses SLSQP instead.
- In Part 2 the gradients are estimated by finite differences with a 1e-4 kvar step.

### What is the SLSQP setup in Part 3 (Stage 1, for each hour and tap pair)?

- **Method:** Sequential Least-Squares Quadratic Programming. Each iteration solves a quadratic model of the objective with linearized constraints.
- **Variables:** x = [Q_w1, Q_w2] at night, or [Q_w1, Q_w2, Q_pv1, Q_pv2] in hours 5–19.
- **Objective:** f(x) = 10⁴ · (1/33) Σ_{j=1..33} (V_j(x) − 1)². The 10⁴ only scales the numbers for the solver.
- **Gradient:** ∇f = 10⁴ · (2/33) (V − 1)ᵀ J, where J = ∂V/∂Q comes from forward differences (each Q nudged by 0.01 kvar and the exact power flow rerun).
- **Bounds:** ±400 kvar for wind, ±300 kvar for PV.
- **Constraints:** 64 inequalities, V_j − 0.95 − 10⁻⁷ ≥ 0 and 1.05 − 10⁻⁷ − V_j ≥ 0 for buses j = 2..33. Bus 1 is fixed at 1.0. The 10⁻⁷ margin makes the answer land strictly inside the limits. The constraint Jacobians are ±J.
- **Settings:** ftol 1e-13, maxiter 300.
- **Starts:** up to 3, with duplicates dropped:
  1. the coarse grid's lowest-objective point;
  2. its best voltage-feasible point, or its least-violating point if no grid point is feasible;
  3. Q = 0.
- **Acceptance:** keep the lowest result that the exact power flow confirms is within limits. A feasible start point also counts as a fallback answer.
- **Coarse grid:** night 17 × 17 at 50 kvar; day 5⁴ = 625 points, at 200-kvar steps for wind and 150-kvar steps for PV.

Note: an earlier summary said 4 starts. The code uses 3: it takes either the best feasible grid point or the least-violating one, never both.

### Write out the Part 3 Q subproblem and explain the brute-force grids.

For hour t and fixed taps (n1, n2):

```
minimize    F_t(Q) = (1/33) Σ_{j=1..33} (V_{j,t}(Q; n1, n2) − 1)²
over        Q = (Q_w1, Q_w2, Q_pv1, Q_pv2)
subject to  V_t(Q) = DistFlow solution (exact, nonlinear; slack V_1 = 1.0)
            0.95 ≤ V_{j,t} ≤ 1.05,       j = 2..33
            −400 ≤ Q_w1, Q_w2 ≤ 400 kvar
            −300 ≤ Q_pv1, Q_pv2 ≤ 300 kvar   (hours 5–19)
            Q_pv1 = Q_pv2 = 0                (hours 1–4, 20–24)
```

The table entry c_t(n1, n2) is the minimum value of F_t, or ∞ if no Q meets the limits. Stage 2 then minimizes Σ_t c_t(n1_t, n2_t) over tap paths that move at most ±2 steps per hour and have hour 24's pair equal hour 1's. The day metric is √((1/24) Σ_t c_t).

**Brute-force grids (Stage 3), each scored on the exact power flow:**

| Hours | Free Qs | Grid | Points per tap pair |
|---|---|---|---|
| Night (1–4, 20–24) | Q_w1, Q_w2 | 5 kvar, −400…400 | 161² = 25,921 |
| Day (5–19) | 2 wind + 2 PV | 20 kvar, wind −400…400, PV −300…300 | 41² × 31² = 1,615,441 |

For each pair checked:
1. Every grid point is scored with the exact power flow, in vectorized chunks of 60,000. Points that break the voltage limits are thrown out.
2. SLSQP, with the same setup as Stage 1, is started from the best feasible grid point.
3. If the result beats Stage 1 by more than a relative 10⁻⁹, it replaces the table entry, and Stage 2 picks it up on its next run.

Because the grid covers the whole Q box, it guards against Stage 1 stopping at a poor local optimum: any better basin the grid can resolve would be found. It also catches a pair Stage 1 wrongly called infeasible. Neither has happened in any hour checked.

---

## Set 3 (12/07/2026)

Checked against `Part1_Bisection.m`, `part2_search.py`, `Part2_search_log.txt` and `part3_stage1_tables.py`.

### Part 1: what initial guesses (bracket) did the bisection use?

The same bracket for every node: **lo = 0 kW, hi = 10,000 kW** (`Part1_Bisection.m`, line 88).
- 0 kW is the base case with no EV load added, so it must pass every limit.
- 10,000 kW is far enough above any node's capacity that it must break a limit.
- Before bisecting, the script runs the power flow at both ends and stops with an error unless 0 passes and 10,000 fails.
- Each step tests the whole-kW midpoint, `floor((lo+hi)/2)`. A pass moves lo up; a fail moves hi down. It stops when hi − lo = 1. Then Pmax = lo, and Pmax + 1 is the first load that fails.
- That takes about 14 halvings (2¹⁴ > 10,000), so about 16 power flows per node.
- Two cross-checks:
  - a 1-kW sweep from 0 to about 115% of Pmax confirms that every load up to Pmax passes and every load above it fails, so the pass/fail boundary is a single crossing;
  - the same search on node 4 reproduces the course example's first failure at 5506 kW.

### Part 2: did any tap pair that broke a voltage limit have an L-BFGS-B optimum better than the best feasible pair, so that it needed an SLSQP re-solve?

No. 184 of the 1,089 pairs were feasible at their Q optimum. None of the other 905 had an unconstrained optimum below the best feasible metric (0.0093274), so the SLSQP re-solve never ran. The search log says: "0 infeasible pairs beat the best feasible one and are re-solved with limits" (`part2_search.py`, lines 81–82).

### Part 2: were the top 5 pairs for the brute-force check chosen purely by objective value?

Yes. The script takes the 5 feasible pairs with the lowest metric, `df[df.feasible].nsmallest(5, 'metric')` (`part2_search.py`, line 100):

| Pair (n1, n2) | L-BFGS-B metric | Best 5-kvar grid point |
|---|---|---|
| (−7, +2) | 0.0093274 | 0.0093276 |
| (−7, +3) | 0.0094798 | 0.0094799 |
| (−8, +3) | 0.0096216 | 0.0096216 |
| (−7, +1) | 0.0096875 | 0.0096875 |
| (−7, +4) | 0.0098360 | 0.0098360 |

Each pair's 25,921-point grid (points that break a voltage limit thrown out) never beat L-BFGS-B. The largest gap, 2e-7 for (−7, +2), is only because the grid cannot land exactly on Q = −387.0 kvar.

### Part 2: how were the comparison methods (B0–B3) computed?

All four solve the same linearized model (LinDistFlow, the `LinDist` class in `part2_common.py`) and differ only in how they handle the taps.

**Shared model:**
- Squared voltage v = V², line losses ignored. Down each line:
  ```
  v_to = v_from − 2(r·P + x·Q)/Vo² + τ
  ```
  τ is nonzero only on the two regulator lines: τ = 1/Tap² − 1, which linearizes the code's v_to = v'/Tap² (with v' ≈ 1).
- Line flows P and Q are fixed sums of downstream loads, so every bus voltage is linear in the decisions:
  ```
  v = v0 + Gu·[Q_w1, Q_w2] + Gt·[τ1, τ2]
  ```
- Objective: (1/33) Σ ((v − 1)/2)². Since (v − 1)/2 ≈ V − 1, this approximates the mean of (V − 1)².
- Constraints (all linear): 0.95² ≤ v ≤ 1.05²; −400 ≤ Q_w ≤ 400 kvar; in B0, τ limited to taps 0.9–1.1 (n = ±16).
- This is a convex QP. With no QP solver installed, it is solved with SciPy SLSQP (exact gradients) from 3 starts: Q = 0, +200 and −200 kvar.

**The four variants:**

| | How it is computed | Taps (n1, n2) |
|---|---|---|
| **B0** continuous QP | Solve for Q1, Q2, τ1, τ2 together, then convert τ back to taps. Not a valid answer (taps not on a step); shown as the linear model's ideal | (−6.49, +2.55) |
| **B1** rounded | Round B0's taps to the nearest step; keep B0's Qs | (−6, +3) |
| **B2** rounded, Q re-solved | B1's taps fixed, QP re-solved for Q only | (−6, +3) |
| **B3** "MIQP" | Fix each of the 1,089 tap pairs, solve the QP for Q, keep the pair with the lowest linear-model objective. Enumeration solves the mixed-integer problem exactly without an MIQP solver | (−6, +2) |

**Scoring:**
- Every candidate's Qs and taps are rerun on the exact Python power flow (`add()` in `part2_search.py`). The LinDistFlow value is kept as the "predicted" metric.
- `Part2_Validate.m` then runs all six cases (do nothing, B0–B3, A) through `SolveDistFlow.m`. The reported metrics come from that run.

| Method | LinDistFlow metric | Exact metric (SolveDistFlow.m) |
|---|---|---|
| B0 | 0.00903 | 0.01058 |
| B1 | 0.00982 | 0.01268 |
| B2 | 0.00941 | 0.01124 |
| B3 | 0.00928 | 0.01140 |
| A (exact enumeration) | (exact model) | **0.009327** |

(LinDistFlow values from the `model_metric` column of `Part2_Solutions.csv`.) The linear model underestimates every candidate by 15–23%, and it ranks them differently from the exact model. B0 looks best in the linear model but loses on the exact power flow: the linearization error is larger than the rounding error.

### Part 3: does SLSQP (Stage 1) rely on the coarse grid?

Yes, for its start points only; the grid does not limit where SLSQP can go.
- **Grid** (`grid_starts` in `part3_stage1_tables.py`): for each hour, every tap pair is scored at every coarse grid point with the vectorized exact power flow (night 17 × 17 at 50 kvar; day 5⁴).
- **Starts** (up to 3, duplicates dropped):
  1. the grid point with the lowest objective, voltage limits ignored;
  2. Q = 0;
  3. the best grid point that meets the voltage limits, or, if no grid point does, the one that breaks them least.
- **Solve:** SLSQP runs from each start with the 64 voltage limits as constraints. It moves continuously, off the grid. The lowest result that meets the limits is kept.

**Figure:** `Part 3\Part3_Fig_Method_Stage1Search.png` (script `code\python\part3_method_stage1_figure.py`, about 30 s). It shows hour 21 (night, so only the 2 wind Qs are free and the search can be drawn in 2-D), one panel per case of the start rule. The background is the RMS objective on a 5-kvar grid. Hatching marks where some bus breaks 0.95–1.05 pu. Every SLSQP iterate is drawn, run with exactly the Stage 1 setup.

| Panel | Tap pair | Case | Starts | Kept answer |
|---|---|---|---|---|
| 1 | (−7, +2), the schedule's pair | grid best point is feasible | 2 | RMS 0.00966 at Q = (400, −239.0), between grid points |
| 2 | (−2, −6) | grid best point (400, −250) breaks a limit | 3 (adds best feasible grid point (400, 50)) | RMS 0.02662 at (400, 41.3), on the voltage limit |
| 3 | (−2, −7) | none of the 289 grid points is feasible | 3 (adds least-violating point (350, 50)) | RMS 0.02854 at (400, 40.7), on the voltage limit |

- In panel 3 the feasible region is only about 386–400 × 41–43.5 kvar; an inset zooms in on it. SLSQP still reaches it from all 3 starts. This is why Stage 1 does not call a pair infeasible just because the grid found no feasible point.
- In all three cases every start ends at the same optimum (to about 1e-16), and the script asserts that the kept answer matches the saved Stage 1 table.
- Day hours (4 free Qs) work the same way but cannot be drawn in 2-D.

---

## Set 4 (12/08/2026)

Checked against `part3_stage2_schedule.py`, `part3_stage3_verify.py` and `Part 3\work\stage3\stage3_log.txt`.

### Part 3: how does the tap path program (Stage 2) work?

`part3_stage2_schedule.py`, about 2 s. It picks the 24-hour tap path from the Stage 1 cost tables.

**Why the problem splits.** The only rules that link hours are on the taps (±2 steps per hour; hour 24 = hour 1). Hour t's Qs affect only hour t. So for a fixed tap pair, each hour's best Qs can be found on their own (Stage 1), and what is left is a shortest-path problem over tap pairs:

```
minimise   Σ_t c_t(n1_t, n2_t)
subject to |n1_t − n1_{t−1}| ≤ 2,  |n2_t − n2_{t−1}| ≤ 2,   t = 2..24
           (n1, n2)_24 = (n1, n2)_1
```

c_t is the Stage 1 table (∞ if no Q meets the voltage limits), with any better Stage 3 values swapped in (`load_tables`). The day metric is √((1/24) Σ_t c_t).

**Dynamic program** (`dp_cyclic`):
- State: the tap pair in hour t, 33 × 33 = 1,089 states per hour.
- Recursion: D_t(i, j) = c_t(i, j) + min over a, b ∈ {−2..2} of D_{t−1}(i+a, j+b). The edges are padded with ∞ so steps beyond ±16 cannot be chosen. The winning offset is stored for the traceback.
- Cyclic rule: an ordinary DP picks its start freely, so it cannot force the path to end where it began. The script runs 1,089 DPs at once, one per starting pair s. In DP s, only pair s is allowed in hour 1; at hour 24, only the path ending at s is kept. The best of the 1,089 is the optimum. Since hour 24 = hour 1, the 24 → 1 move is 0 steps.
- Size: 1,089 starts × 1,089 states × 25 neighbours × 23 steps ≈ 680 million comparisons, vectorized in NumPy.
- Traceback: walk back from hour 24 through the stored offsets. Assertions check that the path starts at s, ends where it starts, and never moves more than 2 steps.

**Why it is exact.** The DP covers every allowed tap path, so it is optimal given the tables. Infeasible pairs cost ∞, so the voltage limits are built in. The only approximation is whether each table entry is the true minimum over Q, which Stage 3 checks.

**Output:** `work\stage2_schedule.csv`, the DP optimum 0.0071119, and the per-hour lower bound (each hour at its own best pair, ignoring the tap rules) 0.0067254. The ~6% gap is the cost of the tap rules, mostly in hours 1 and 22–24, where regulator #1 climbs back from −7 to −1 at 2 steps per hour.

Part 4 uses the same DP with switch configurations in place of tap pairs and "at most one swap per hour" in place of ±2 steps.

### Part 3: how long did the Stage 3 brute-force checks take, and did they find anything?

From `stage3_log.txt`.

**Check 1: the schedule's pair and its ±2-step neighbours (25 pairs), all 24 hours.**

| Hours | Grid per pair | Time per hour | Total |
|---|---|---|---|
| Night (1–4, 20–24) | 5 kvar, 25,921 points | 11–16 s | about 1.8 min (108 s) |
| Day (5–19) | 20 kvar, 1,615,441 points | about 10–21 min (579–1,246 s) | about 3.1 h logged (11,043 s) |

Hour 15 was paused partway on 12/03; the log records only its last 8 pairs, so the full check took roughly 3.2 h, run over 12/03–12/04.

Result: **no improvements.** In no hour did the grid or the SLSQP polish beat Stage 1 on any pair, and no pair Stage 1 marked infeasible was feasible.

**Check 2: all 1,089 tap pairs, night hours only** (the 1,064 pairs not covered by check 1, per hour).
- 331–488 s per hour (about 5.5–8 min); about 57 min logged (3,438 s). Hour 22 was paused on 12/04 and resumed on 12/05, and the log records only the 611 pairs done after the restart, so the full check took about 1 h.
- Result: **no real improvements.** One pair in hour 1 improved by a relative 6.4e-8 (numerical noise). No pair Stage 1 marked infeasible was feasible. The Stage 2 rerun gave a byte-identical schedule, so the metric stays 0.0071119.

For the night hours, the claim that pairs far from the path are not underestimated by Stage 1 is now checked against all 1,089 pairs. For the day hours it stays a stated assumption: all pairs would take about 5 h per hour, about 75 h in total.

### Part 3: what grid step did the night all-pairs check use?

5 kvar (`part3_stage3_verify.py`, line 37):
- Q_wind1 and Q_wind2 from −400 to +400 kvar in 5-kvar steps, 161 values each.
- Q_PV1 = Q_PV2 = 0 (required at night).
- 161 × 161 = 25,921 points per tap pair, 1,064 pairs per hour.

SLSQP then started from each pair's best feasible grid point, so the final Qs are not limited to multiples of 5 kvar. Check 1 used the same 5-kvar grid at night; in the day it used a 20-kvar step over all four Qs (41² × 31² = 1,615,441 points), since a 5-kvar grid in four dimensions would be far too large.

---

## Set 5 (12/09/2026)

Checked against `part3_stage1_tables.py`, `part2_search.py`, `Part 3\work\stage1\hour_XX.npz` and `Part 3\work\stage2_schedule.csv`.

### Part 3: did the Stage 1 grid use 50-kvar steps before SLSQP?

Only at night (`part3_stage1_tables.py`, lines 125–127):

| Hours | Free Qs | Grid | Step |
|---|---|---|---|
| Night (1–4, 20–24) | 2 wind (PV Q = 0) | 17 × 17 = 289 points | 50 kvar |
| Day (5–19) | 2 wind + 2 PV | 5⁴ = 625 points | 200 kvar (wind), 150 kvar (PV) |

- The day grid is coarse because a finer 4-D grid for all 1,089 pairs in 15 hours would cost too much.
- The grid only supplies start points (best point, best feasible point, least-violating point, plus Q = 0). SLSQP then moves continuously, off the grid, and the starts never disagreed on any pair in any hour.
- Not to be confused with: Part 2 (17 × 17 at 50 kvar, then L-BFGS-B) or the Stage 3 checks (5 kvar at night, 20 kvar in the day).

### Part 3: how many hours are not at their own best tap pair because of the tap rules?

6 of 24: hours 1, 18, 21, 22, 23 and 24. The other 18 hours use their own best pair (from the Stage 1 tables) in the schedule.

| Hour | Hour's own best (n1, n2) | Schedule | Hourly RMS | Squared error increase |
|---|---|---|---|---|
| 1 | (+1, +5) | (−1, +6) | 0.00726 → 0.01162 | +156% |
| 18 | (−2, +1) | (−3, +2) | 0.00377 → 0.00397 | +11% |
| 21 | (−8, +2) | (−7, +2) | 0.00938 → 0.00966 | +6% |
| 22 | (−6, +2) | (−5, +2) | 0.00784 → 0.00871 | +23% |
| 23 | (−3, +3) | (−3, +4) | 0.00658 → 0.00692 | +11% |
| 24 | (−1, +4) | (−1, +6) | 0.00608 → 0.00754 | +54% |

- Hours 18 and 21–22: regulator #1 cannot drop from −2 (hour 18's best) to −5 (hour 19) in one hour, so hour 18 starts the ramp at −3; and the bottom of the ramp stays at −7 rather than −8 so the climb back is shorter.
- Hours 23, 24 and 1: the path must return to where it started (hour 24 = hour 1). Hour 1 pays the most.
- Together these raise the day metric from 0.0067254 (each hour at its own best) to 0.0071119, about 6%.
- Wording: the method did not find each hour's best pair and then adjust it. The DP picks all 24 pairs at once and is optimal under the tap rules. "6 hours differ from their own best pair" is accurate; "6 hours were adjusted afterwards" is not.

### Part 3: why SLSQP?

It was a reasonable default that fits the problem and the available tools, not the winner of a solver comparison; the brute-force checks then confirmed it was good enough.

**Fit to the problem** (one hour, one fixed tap pair):
- 2 (night) or 4 (day) variables, with box bounds (±400 kvar wind, ±300 kvar PV).
- 64 voltage limits (0.95 ≤ V ≤ 1.05 at buses 2–33), nonlinear in Q through the exact DistFlow.
- Smooth objective (RMS of V − 1) with gradients from a finite-difference Jacobian.

SLSQP handles bounds plus general nonlinear inequality constraints and converges quickly on small smooth problems, which matters because it runs for 24 hours × 1,089 pairs (about 26,000 problems).

**Alternatives and why not:**
- L-BFGS-B (Part 2): bounds only, no voltage limits. Some pairs are feasible only when the limits are enforced (hour 21, pair (−2, −7): feasible region about 14 × 2.5 kvar).
- Gurobi, cvxpy, OSQP, HiGHS, MATLAB Optimization Toolbox: not installed, and the problem is not convex in Q.
- SciPy trust-constr (slower on tiny problems) and COBYLA (no gradients, looser convergence).
- Grid search alone: cannot hit exact optima and is too costly in 4-D at fine resolution.

**Guards, since SLSQP finds a local optimum:** multiple starts per pair (never disagreed), and the Stage 3 brute-force checks (25 pairs near the path every hour; all 1,089 pairs at night) found no better point and no pair wrongly marked infeasible.

Settings (`part3_stage1_tables.py`, lines 92–104): limits tightened by a 1e-7 pu margin, ftol 1e-13, maxiter 300. Part 4 uses the same setup.

Slide line: "SLSQP: handles the nonlinear voltage limits directly and is fast for 2–4 variables; multi-start + brute-force grid checks found no better solution."

### Part 2: why L-BFGS-B?

Part 2 optimized each pair's two wind Qs with the voltage limits switched off and checked them afterwards. With only the ±400 kvar bounds left, L-BFGS-B is SciPy's standard solver for a smooth bounds-only problem. Again a reasonable default, not the result of a comparison.

**Why switching the limits off was safe in Part 2:**
- The objective pulls voltages toward 1.0 pu, so the optimum usually sits inside 0.95–1.05 and the limits rarely bind there.
- Only one answer was needed: the best feasible pair at hour 20.
- Fallback (`part2_search.py`, lines 51–59): any pair that broke a limit but beat the best feasible pair would be re-solved with SLSQP and the limits as constraints. None qualified (184 of 1,089 pairs feasible at their optimum; none of the other 905 beat 0.0093274).
- Settings: finite-difference gradients (1e-4 kvar), ftol 1e-15, gtol 1e-10, maxiter 500. The 5-kvar brute-force grid on the top 5 pairs never beat it.

**Why Part 3 switched to SLSQP:**
- The DP needs the constrained cost of every pair in every hour, not just the overall winner; the path can pass through pairs that are no hour's favourite.
- Some pairs meet the limits only when the solver enforces them, so checking afterwards would mark them infeasible or give them the wrong cost.

Slide line: "Part 2: L-BFGS-B (bounds only), voltage limits checked after; SLSQP fallback never needed. Part 3: SLSQP with voltage limits as constraints, because the DP needs every pair's constrained cost."

### Part 2: was the brute-force check done for all tap pairs, or only the top 5?

Only the top 5 (by lowest metric among feasible pairs). Two different steps:
1. **Main search, all 1,089 pairs:** a 17 × 17 grid at 50 kvar (289 power flows), then L-BFGS-B from the grid's best point. Every pair is scored at its own best Q, so the enumeration covers every pair.
2. **5-kvar brute-force check, top 5 pairs only:** 161 × 161 = 25,921 power flows per pair. It never beat L-BFGS-B (largest gap 2e-7, because the grid cannot hit −387.0 kvar exactly).

Pairs outside the top 5 were not re-checked on a fine grid. That could only matter if L-BFGS-B underestimated one of them enough to beat 0.009327; the runner-up, (−8, +3) at 0.009622, is already 3% behind.

Slide wording: "exact enumeration of all 1,089 pairs; 5-kvar brute-force check on the top 5." (Part 3's check is wider: 25 pairs near the path every hour, plus all 1,089 pairs in the night hours.)

### Part 3: hourly tap-pair maps figure (redrawn 12/18)

`Part 3\Part3_Fig_Method_HourlyMaps.png` (`part3_method_figures.py`, `hourly_maps()`):
- **Layout:** 6 rows of 4 hours, drawn at 6.5 in wide with 10–11 pt text so it reads at report size.
- **Axis labels:** "Regulator #1 tap step n₁" and "Regulator #2 tap step n₂" (italic n with subscript), because a plain "n1" was easy to misread as "h1", the hour label used in the panel titles.
- **Panel labels:** hour and chosen pair in the title; in the lower-left corner, how far that hour's **RMS** is above its own best (hour 1: +60%; hours 18, 21, 22, 23, 24: +5%, +3%, +11%, +5%, +24%). The table above gives the same hours in **squared error** (hour 1: +156%). Use one measure on a slide; RMS matches the figure.

