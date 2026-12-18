# ECE-GY 6623 Term Project: code and results

Smart Power Distribution and DERs (Prof. Yuzhang Lin), Fall 2026. 33-bus distribution system: EV hosting capacity (Part 1), voltage regulation at one hour (Part 2) and over 24 hours (Part 3), and network reconfiguration over 24 hours (Part 4, bonus).

Every reported number comes from the course solver `SolveDistFlow.m` (unmodified). The Python power flows used for the searches agree with it to about 1e-11 pu.

## Results

| Part | Answer | Metric |
|---|---|---|
| 1. EV hosting capacity at 16:00 | Node 21: 2938 kW (line 19-20 current); node 24: 2503 kW (line 23-24 current); node 9: 1358 kW (bus 11 voltage) | - |
| 2. Voltage regulation at 20:00 | Taps n = (-7, +2); Q wind = (+400, -387.0) kvar; PV Q = 0 | 0.009327 pu |
| 3. Voltage regulation over 24 h | Schedule in `Part 3/Part3_Schedule.csv` | 0.0071119 pu |
| 4. Reconfiguration over 24 h | Schedule in `Part 4/Part4_Schedule.csv` | 0.0094243 pu |

All voltage, Q, tap and switching constraints are met (see each part's `*_validation_log.txt`).

## Layout

```
Part N/
  *.png, *.csv, *_log.txt    results (figures, tables, logs)
  code/
    inputs/                  course input CSVs (copy)
    CA_MATLAB_code/          SolveDistFlow.m (unmodified) + our validation scripts
    python/                  search / optimization / figure scripts (Parts 2-4)
Term_Project_Source_Code.zip   source code submission (Parts 1-4 and a README)
Term_Project_Presentation.pdf  presentation slides
Report Details/
  project_equations.md       problem setup and equations for each part
  project_clarifications.md  method Q&A (solver choices, grid steps, checks)
  Report_Outline.docx        technical report skeleton: sections, placeholders, figures, result tables
  Term_Project_Report.pdf    final technical report
  Report_Draft.docx          earlier Word draft of the report
```

The `work/` checkpoint folders of Parts 3 and 4 are not in the repo; the Stage 1 scripts recreate them.

## Requirements

- MATLAB (tested with R2025b, no toolboxes needed).
- Python 3.14 with numpy 2.4, scipy 1.17, pandas 3.0, matplotlib 3.10:
  `pip install numpy scipy pandas matplotlib`
- On Windows, set `PYTHONIOENCODING=utf-8` (some scripts print math symbols).

Run Python scripts from the part's `code/python` folder and MATLAB scripts from its `code/CA_MATLAB_code` folder (`matlab -batch <ScriptName>`).

## How to rerun

**Part 1** (MATLAB only, as required): `Part1_Bisection` (bisection on the CA solver, 0-10,000 kW bracket).

**Part 2** (~30 s):
1. `python part2_search.py`: all 1,089 tap pairs, best Q for each (50-kvar grid + L-BFGS-B), plus the LinDistFlow comparison methods
2. `matlab -batch Part2_Validate`: reported numbers from SolveDistFlow.m
3. `python part2_figures.py`

**Part 3:**
1. `python part3_stage1_tables.py` (~10 min on 7 cores): best Q for every hour and tap pair, voltage limits enforced (grid start points + SLSQP)
2. `python part3_stage2_schedule.py` (~2 s): cyclic DP over tap pairs (at most 2 steps per hour, Tap 1 = Tap 24)
3. Optional, long: `python part3_stage3_verify.py` (brute-force check of Stage 1 around the schedule; ~3.5 h, resumable). It found no improvements; if run, repeat step 2.
4. `python part3_stage4_finalize.py`, then `matlab -batch Part3_Validate`, then `python part3_figures.py`
5. Method figures: `python part3_method_figures.py`, `python part3_method_stage1_figure.py`

**Part 4:** see `Part 4/code/RUN_ORDER.md` (power-flow checks, Stage 1-4, ~2 min without the optional ~3 h brute-force check).
