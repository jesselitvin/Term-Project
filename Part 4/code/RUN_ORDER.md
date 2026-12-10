# Part 4: run order

Python scripts in `python\` (term-project venv, `PYTHONIOENCODING=utf-8`); MATLAB scripts in `CA_MATLAB_code\` (run from that folder). Checkpoints go to `..\work\`, outputs to `..\` (Deliverable Outputs\Part 4).

| Step | Command | Time | What it does |
|---|---|---|---|
| 0a | `python part4_check_pf.py` | ~10 s | Lists the 24 valid configurations (`work\configs.csv`); checks the tree DistFlow against an independent Newton-Raphson power flow and the Part 3 model; exports check points |
| 0b | `matlab -batch Part4_CheckPF` | ~30 s | Unmodified SolveDistFlow.m on every check point (network re-labelled by `Part4_BuildGrid.m`) vs Python |
| 1 | `python part4_stage1_tables.py` | ~40 s | Best Q for every (hour, configuration), voltage limits enforced (SLSQP, multi-start) |
| 2 | `python part4_stage2_schedule.py` | ~1 s | Cyclic DP over configurations, ≤ 2 switch changes per hour incl. 24 → 1 |
| 3 | `python part4_stage3_verify.py --hours 1-4 20-24` | ~5 min | Brute-force check, night hours, all configurations (5-kvar grid) |
| 3 | `python part4_stage3_verify.py --hours 5-19` | ~2.5–3 h | Brute-force check, day hours, all configurations (20-kvar grid); saved after every configuration, resumable |
| 2 again | `python part4_stage2_schedule.py` | ~1 s | Picks up any Stage 3 improvements |
| 4a | `python part4_stage4_finalize.py` | ~1 s | `Part4_Cases.csv` (optimal + references), `Part4_Schedule.csv` |
| 4b | `matlab -batch Part4_Validate` | ~10 s | Reported numbers: SolveDistFlow.m voltages, metric, every constraint |
| 4c | `python part4_figures.py` | ~10 s | 6 voltage graphs, Q graph, 8 switch graphs, hourly RMS |

Files: `part4_common.py` (data, configurations, tree power flow, Newton-Raphson check), `Part4_BuildGrid.m` (re-labels any configuration for SolveDistFlow.m; reversed regulator #2 entered as a zero-impedance line with tap 1/Tap plus the impedance), `Part4_LoadHour.m` (hourly loads).
