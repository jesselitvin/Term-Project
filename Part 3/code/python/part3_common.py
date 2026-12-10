"""Shared data and models for Part 3 (same as part2_common.py of Part 2).

Two network models of the 33-bus feeder:
  * pf_exact / pf_exact_scalar : the full (nonlinear) DistFlow equations, the same
    equations SolveDistFlow.m solves, including where it applies the tap ratio
    (after the line's voltage drop, on the load side of the regulator line).
  * LinDist                     : the linearised DistFlow (LinDistFlow) model.

Units: powers in W / var inside the power flow (kW / kvar at the interface),
voltages in V line-to-line (Vo = 12660 V) or pu.
"""
import os
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
INPUTS = os.path.join(HERE, '..', 'inputs')
OUT = os.path.normpath(os.path.join(HERE, '..', '..'))      # Deliverable Outputs\Part 3
WORK = os.path.join(OUT, 'work')                             # stage checkpoints
PV_ON_HOURS = range(5, 20)                                   # PV Q may be nonzero in hours 5-19 only

VO = 12660.0
NB, NL = 33, 32
STEPS = np.arange(-16, 17)
TAPS = 1 + 0.00625 * STEPS                    # the 33 allowed tap ratios
REG = (4, 9)                                  # 0-based line index: line 5 (5-6), line 10 (10-11)
BUS = {'Wind1': 25, 'Wind2': 18, 'PV1': 33, 'PV2': 22}
QLIM = {'Wind1': 400.0, 'Wind2': 400.0, 'PV1': 300.0, 'PV2': 300.0}
VMIN, VMAX = 0.95, 1.05


def load_case(hour):
    lines = pd.read_csv(os.path.join(INPUTS, 'line parameters.csv'))
    base = pd.read_csv(os.path.join(INPUTS, 'base loads.csv'))
    mult = pd.read_csv(os.path.join(INPUTS, 'load multipliers.csv'))
    gen = pd.read_csv(os.path.join(INPUTS, 'wind and solar real powers.csv'))
    assert (lines.to_bus.values == np.arange(2, 34)).all(), 'line k must end at bus k+1'
    assert (base.bus_no.values == np.arange(1, 34)).all()
    lf = float(mult.loc[mult.Hour == hour, 'LoadFactor'].item())
    g = gen.loc[gen.Hour == hour].iloc[0]
    p = base.P_KW.values[1:].astype(float) * lf          # net load at buses 2..33, kW
    q = base.Q_KVAR.values[1:].astype(float) * lf
    Pgen = {'PV1': g.PV1kw, 'PV2': g.PV2kw, 'Wind1': g.Wind1kw, 'Wind2': g.Wind2kw}
    for k, b in BUS.items():
        p[b - 2] -= Pgen[k]
    r = lines.r_ohm.values.astype(float)
    x = lines.x_ohm.values.astype(float)
    par = lines.from_bus.values.astype(int) - 1         # 0-based from-bus of each line
    return dict(hour=hour, lf=lf, Pgen=Pgen, r=r, x=x, z=r**2 + x**2, par=par,
                p0=p * 1e3, q0=q * 1e3)                  # W, var (DER Q not yet included)


# ---------------------------------------------------------------- exact DistFlow
def pf_exact(case, Qw1, Qw2, t1, t2, Qpv1=0.0, Qpv2=0.0, tol=1e-7, maxit=200):
    """Vectorised exact DistFlow. Decision inputs broadcast to a batch of size B.
    Returns V in pu, shape (B, 33), bus 1 first."""
    Qw1, Qw2, t1, t2, Qpv1, Qpv2 = np.broadcast_arrays(*[np.atleast_1d(np.asarray(a, float))
                                                       for a in (Qw1, Qw2, t1, t2, Qpv1, Qpv2)])
    B = Qw1.size
    r, x, z, par = case['r'], case['x'], case['z'], case['par']
    p = np.tile(case['p0'], (B, 1))
    q = np.tile(case['q0'], (B, 1))
    for Qg, b in ((Qw1, BUS['Wind1']), (Qw2, BUS['Wind2']), (Qpv1, BUS['PV1']), (Qpv2, BUS['PV2'])):
        q[:, b - 2] -= 1e3 * Qg.ravel()
    tap2 = np.ones((B, NL))
    tap2[:, REG[0]] = t1.ravel() ** 2
    tap2[:, REG[1]] = t2.ravel() ** 2
    V2 = np.full((B, NB), VO ** 2)
    P = np.zeros((B, NL)); Q = np.zeros((B, NL))
    for it in range(maxit):
        S = P ** 2 + Q ** 2
        Pdn = np.zeros((B, NB)); Qdn = np.zeros((B, NB))
        Pn = np.empty_like(P); Qn = np.empty_like(Q)
        for k in range(NL - 1, -1, -1):              # backward sweep: children have larger k
            loss = S[:, k] / V2[:, par[k]]
            Pn[:, k] = p[:, k] + Pdn[:, k + 1] + r[k] * loss
            Qn[:, k] = q[:, k] + Qdn[:, k + 1] + x[k] * loss
            Pdn[:, par[k]] += Pn[:, k]
            Qdn[:, par[k]] += Qn[:, k]
        V2n = V2.copy()
        for k in range(NL):                          # forward sweep
            vi = V2n[:, par[k]]
            V2n[:, k + 1] = (vi - 2 * (r[k] * Pn[:, k] + x[k] * Qn[:, k])
                             + z[k] * (Pn[:, k] ** 2 + Qn[:, k] ** 2) / vi) / tap2[:, k]
        dP = max(np.abs(Pn - P).max(), np.abs(Qn - Q).max())
        P, Q, V2 = Pn, Qn, V2n
        if dP < tol:
            break
    else:
        raise RuntimeError('exact power flow did not converge')
    return np.sqrt(V2) / VO


def pf_exact_scalar(case, Qw1, Qw2, t1, t2, Qpv1=0.0, Qpv2=0.0, tol=1e-7, maxit=200):
    """Same equations as pf_exact for one operating point, in plain Python (fast for one case)."""
    r, x, z, par = case['r'], case['x'], case['z'], case['par']
    p = list(case['p0'])
    q = list(case['q0'])
    q[BUS['Wind1'] - 2] -= 1e3 * Qw1
    q[BUS['Wind2'] - 2] -= 1e3 * Qw2
    q[BUS['PV1'] - 2] -= 1e3 * Qpv1
    q[BUS['PV2'] - 2] -= 1e3 * Qpv2
    tap2 = [1.0] * NL
    tap2[REG[0]] = t1 * t1
    tap2[REG[1]] = t2 * t2
    r, x, z, par = list(r), list(x), list(z), list(par)
    V2 = [VO * VO] * NB
    P = [0.0] * NL; Q = [0.0] * NL
    for it in range(maxit):
        Pdn = [0.0] * NB; Qdn = [0.0] * NB
        Pn = [0.0] * NL; Qn = [0.0] * NL
        for k in range(NL - 1, -1, -1):
            loss = (P[k] * P[k] + Q[k] * Q[k]) / V2[par[k]]
            Pk = p[k] + Pdn[k + 1] + r[k] * loss
            Qk = q[k] + Qdn[k + 1] + x[k] * loss
            Pn[k] = Pk; Qn[k] = Qk
            Pdn[par[k]] += Pk; Qdn[par[k]] += Qk
        V2n = V2[:]
        for k in range(NL):
            vi = V2n[par[k]]
            V2n[k + 1] = (vi - 2 * (r[k] * Pn[k] + x[k] * Qn[k])
                          + z[k] * (Pn[k] * Pn[k] + Qn[k] * Qn[k]) / vi) / tap2[k]
        dP = max(max(abs(a - b) for a, b in zip(Pn, P)), max(abs(a - b) for a, b in zip(Qn, Q)))
        P, Q, V2 = Pn, Qn, V2n
        if dP < tol:
            break
    else:
        raise RuntimeError('exact power flow did not converge')
    return np.sqrt(np.array(V2)) / VO


def sq_dev(V):
    """Objective: mean over the 33 buses of (V-1)^2 (what is under the square root)."""
    return np.mean((np.asarray(V) - 1.0) ** 2, axis=-1)


def metric(V):
    return np.sqrt(sq_dev(V))


def feasible(V, eps=0.0):
    V = np.asarray(V)
    return (V.min(axis=-1) >= VMIN - eps) & (V.max(axis=-1) <= VMAX + eps)


# ---------------------------------------------------------------- LinDistFlow
class LinDist:
    """LinDistFlow in squared pu voltage v = V^2:
         P_k = sum of downstream net loads (no losses)
         v_{k+1} = v_from - 2 (r_k P_k + x_k Q_k) / Vo^2  +  tau_k   (tau_k = 0 except regulators)
       where tau = 1/Tap^2 - 1 is the linearised regulator action
       (v_to = v'/Tap^2 with v' ~ 1 gives v_to ~ v' + tau).
       Everything is linear in u = [Qw1, Qw2, Qpv1, Qpv2] (kvar) and tau = [tau1, tau2]:
         v (buses 2..33) = v0 + Gu @ u + Gt @ tau
    """
    order = ('Wind1', 'Wind2', 'PV1', 'PV2')

    def __init__(self, case):
        par = case['par']
        M = np.zeros((NL, NL))                       # M[b, k] = 1 if line k is on the path to bus b+2
        for k in range(NL):
            M[k, k] = 1.0
            if par[k] > 0:
                M[k] += M[par[k] - 1]
        self.M = M
        R = np.diag(case['r']); X = np.diag(case['x'])
        self.v0 = 1 - 2 / VO ** 2 * M @ (R @ M.T @ case['p0'] + X @ M.T @ case['q0'])
        Gu = np.zeros((NL, 4))
        for i, name in enumerate(self.order):        # +1 kvar of DER Q = -1000 var of net load
            e = np.zeros(NL); e[BUS[name] - 2] = -1e3
            Gu[:, i] = -2 / VO ** 2 * M @ (X @ M.T @ e)
        self.Gu = Gu
        self.Gt = M[:, list(REG)].copy()

    def v(self, u, tau):
        return self.v0 + self.Gu @ np.asarray(u, float) + self.Gt @ np.asarray(tau, float)

    def V(self, u, tau):
        """Approximate pu voltage magnitude at all 33 buses (bus 1 = 1)."""
        return np.concatenate([[1.0], np.sqrt(self.v(u, tau))])


def tap_to_tau(t):
    return 1.0 / np.asarray(t, float) ** 2 - 1.0


def tau_to_tap(tau):
    return 1.0 / np.sqrt(1.0 + np.asarray(tau, float))


def nearest_step(t):
    return int(np.clip(np.round((t - 1) / 0.00625), -16, 16))
