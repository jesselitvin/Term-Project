"""Shared data and models for Part 4 (network reconfiguration over 24 h).

The feeder has 35 possible lines (the 32 of line parameters.csv plus 3 tie lines) and
8 switchable ones. A configuration is the tuple of the 8 switch states, in the order of
SWITCHES (1 = closed). It is valid when the closed lines form a tree that reaches all 33
buses, which needs exactly 3 of the 8 switches open.

Power flow for any valid configuration (pf_* below) uses the same DistFlow equations as
SolveDistFlow.m. The tree is re-labelled so that, as in the CA code, line k ends at bus k+1
and every line's from-bus has a smaller label than its to-bus (labels are given in the order
of the original bus numbers wherever the tree allows, so the normal configuration keeps the
original numbering exactly).

Regulators. The device sits on its line whatever the configuration: Tap = V5/V6 for #1 and
V10/V11 for #2. As in SolveDistFlow.m the tap acts on the load side (bus 6 / bus 11) of the
line, after the line impedance:  V_inner = Tap * V_load-side,  impedance between the source-
side bus and the inner point. When the tree is fed through the load side (only possible for
#2: bus 11 fed through 12-22 and 11-12), the line is entered as two lines, written in the
direction of the tree:  bus 11 -> virtual bus (r = x = 0, tap ratio 1/Tap, so V_inner =
Tap * V11),  then virtual bus -> bus 10 with the line's r and x and tap ratio 1. That is the
same physical device, written in the form the CA code understands. Regulator #1 can never
be reversed: lines 1-2 ... 5-6 are not switchable, so bus 5 is always on the path to bus 6.

An independent check, pf_newton(), solves the same network as a bus-injection AC power flow
(Newton-Raphson on the admittance matrix, off-nominal tap model). It never uses the tree.

Units: W / var inside the power flow (kW / kvar at the interface); V in pu of 12,660 V.
"""
import os
import heapq
import itertools
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
INPUTS = os.path.join(HERE, '..', 'inputs')
OUT = os.path.normpath(os.path.join(HERE, '..', '..'))      # Deliverable Outputs\Part 4
WORK = os.path.join(OUT, 'work')
PV_ON_HOURS = range(5, 20)                                   # PV Q may be nonzero in hours 5-19 only

VO = 12660.0
NB = 33
TAP_FIXED = 1.0125                                           # both regulators, n = +2, all day
BUS = {'Wind1': 25, 'Wind2': 18, 'PV1': 33, 'PV2': 22}
DER = ('Wind1', 'Wind2', 'PV1', 'PV2')                       # order of the 4 Qs everywhere
VMIN, VMAX = 0.95, 1.05

SWITCHES = ((25, 29), (8, 21), (12, 22), (2, 19), (3, 23), (6, 26), (7, 8), (11, 12))
SWITCH_NAMES = tuple(f'{a}-{b}' for a, b in SWITCHES)
NORMAL = (0, 0, 0, 1, 1, 1, 1, 1)
REGULATORS = ((5, 6), (10, 11))                              # (source side, load side)


def key(a, b):
    return (min(a, b), max(a, b))


# ---------------------------------------------------------------- data
_LINES = None


def read_lines():
    """All 35 lines: from_bus, to_bus, r_ohm, x_ohm (branch_no 1-35)."""
    global _LINES
    if _LINES is None:
        a = pd.read_csv(os.path.join(INPUTS, 'line parameters.csv'))
        b = pd.read_csv(os.path.join(INPUTS, 'line parameters - (tie lines for part 3).csv'))
        L = pd.concat([a, b], ignore_index=True)
        assert len(L) == 35 and len({key(u, v) for u, v in zip(L.from_bus, L.to_bus)}) == 35
        _LINES = L
    return _LINES


def load_hour(hour):
    """Net load per bus (buses 2..33, original numbering) in W / var, DER Q not included."""
    base = pd.read_csv(os.path.join(INPUTS, 'base loads.csv'))
    mult = pd.read_csv(os.path.join(INPUTS, 'load multipliers.csv'))
    gen = pd.read_csv(os.path.join(INPUTS, 'wind and solar real powers.csv'))
    assert (base.bus_no.values == np.arange(1, 34)).all()
    lf = float(mult.loc[mult.Hour == hour, 'LoadFactor'].item())
    g = gen.loc[gen.Hour == hour].iloc[0]
    p = base.P_KW.values[1:].astype(float) * lf
    q = base.Q_KVAR.values[1:].astype(float) * lf
    Pgen = {'PV1': g.PV1kw, 'PV2': g.PV2kw, 'Wind1': g.Wind1kw, 'Wind2': g.Wind2kw}
    for k, b in BUS.items():
        p[b - 2] -= Pgen[k]
    return dict(hour=hour, lf=lf, Pgen=Pgen, p0=p * 1e3, q0=q * 1e3)


def nvars(hour):
    return 4 if hour in PV_ON_HOURS else 2


def q_bounds(hour):
    return [(-400.0, 400.0)] * 2 + ([(-300.0, 300.0)] * 2 if nvars(hour) == 4 else [])


# ---------------------------------------------------------------- topology
def closed_lines(bits):
    """Row indices (into read_lines()) of the closed lines for switch states `bits`."""
    L = read_lines()
    sw = {key(a, b): s for s, (a, b) in zip(bits, SWITCHES)}
    return [i for i, (u, v) in enumerate(zip(L.from_bus, L.to_bus)) if sw.get(key(u, v), 1) == 1]


def build_topology(bits):
    """Tree for one configuration, in CA form, or None if it is not radial and connected.

    Returns dict with: N lines; par[k] = label of the from-bus of line k (line k ends at bus
    label k+1, labels 0-based, bus 1 = label 0); r, x, z per line; reg[k] = 0 (plain line),
    1 or 2 (regulator #1 / #2) and regpow[k] = +2 (tap^2 divides, normal direction) or -2
    (virtual line of a reversed regulator: tap ratio 1/Tap); orig[label] = original bus
    number (0 for a virtual bus); lab[b] = label of original bus b; reversed = set of
    reversed regulators.
    """
    L = read_lines()
    idx = closed_lines(bits)
    if len(idx) != NB - 1:
        return None
    adj = {b: [] for b in range(1, NB + 1)}
    for i in idx:
        u, v = int(L.from_bus[i]), int(L.to_bus[i])
        adj[u].append((v, i)); adj[v].append((u, i))
    parent, pline, seen, stack = {1: None}, {}, {1}, [1]
    while stack:                                            # tree search from bus 1
        u = stack.pop()
        for v, i in adj[u]:
            if v not in seen:
                seen.add(v); parent[v] = u; pline[v] = i; stack.append(v)
    if len(seen) != NB:                                     # 32 lines, not connected -> a loop somewhere
        return None
    # directed edges parent -> child, regulators split where they run backward
    children = {}                                           # node -> list of (child, r, x, reg, regpow)
    reversed_regs = set()
    vnode = 100
    for v in range(2, NB + 1):
        u, i = parent[v], pline[v]
        r, x = float(L.r_ohm[i]), float(L.x_ohm[i])
        reg = next((n + 1 for n, (s, l) in enumerate(REGULATORS) if key(s, l) == key(u, v)), 0)
        if reg and (u, v) != REGULATORS[reg - 1]:           # fed from the load side
            vnode += 1
            reversed_regs.add(reg)
            children.setdefault(u, []).append((vnode, 0.0, 0.0, reg, -2))
            children.setdefault(vnode, []).append((v, r, x, 0, 0))
        else:
            children.setdefault(u, []).append((v, r, x, reg, 2 if reg else 0))
    # labels: smallest original number first among the buses whose parent is labelled
    # (a virtual bus sorts just before the bus it feeds)
    order, heap, info = [], [(1.0, 1)], {1: None}
    while heap:
        _, u = heapq.heappop(heap)
        order.append(u)
        for c, r, x, reg, rp in children.get(u, []):
            info[c] = (u, r, x, reg, rp)
            sk = c if c < 100 else children[c][0][0] - 0.5
            heapq.heappush(heap, (float(sk), c))
    lab = {u: k for k, u in enumerate(order)}
    N = len(order) - 1
    par = np.empty(N, int); r = np.empty(N); x = np.empty(N)
    reg = np.zeros(N, int); regpow = np.zeros(N, int)
    for k in range(N):
        u, rr, xx, rg, rp = info[order[k + 1]]
        par[k], r[k], x[k], reg[k], regpow[k] = lab[u], rr, xx, rg, rp
    assert (par < np.arange(1, N + 1)).all()
    orig = np.array([u if u < 100 else 0 for u in order])
    return dict(bits=tuple(bits), N=N, par=par, r=r, x=x, z=r ** 2 + x ** 2, reg=reg,
                regpow=regpow, orig=orig, lab={b: lab[b] for b in range(1, NB + 1)},
                reversed=reversed_regs)


_CONFIGS = None


def enumerate_configs():
    """All valid configurations (3 of the 8 switches open, radial, connected), sorted."""
    global _CONFIGS
    if _CONFIGS is None:
        out = []
        for open3 in itertools.combinations(range(8), 3):
            bits = tuple(0 if s in open3 else 1 for s in range(8))
            if build_topology(bits) is not None:
                out.append(bits)
        _CONFIGS = sorted(out, reverse=True)
    return _CONFIGS


def open_names(bits):
    return ' '.join(n for n, s in zip(SWITCH_NAMES, bits) if s == 0)


def n_changes(a, b):
    return int(sum(x != y for x, y in zip(a, b)))


# ---------------------------------------------------------------- tree power flow
class Net:
    """One (hour, configuration): exact DistFlow in the CA form, any batch of Q settings."""

    def __init__(self, case, topo, t1=TAP_FIXED, t2=TAP_FIXED):
        self.topo, self.case = topo, case
        N = topo['N']
        self.N, self.par, self.r, self.x, self.z = N, topo['par'], topo['r'], topo['x'], topo['z']
        self.tap2 = np.ones(N)
        for k in range(N):
            if topo['reg'][k]:
                t = (t1, t2)[topo['reg'][k] - 1]
                self.tap2[k] = t ** topo['regpow'][k]           # +2: Tap^2 ; -2: 1/Tap^2
        orig = topo['orig']
        self.p0 = np.array([case['p0'][o - 2] if o else 0.0 for o in orig[1:]])
        self.q0 = np.array([case['q0'][o - 2] if o else 0.0 for o in orig[1:]])
        self.der = [topo['lab'][BUS[d]] - 1 for d in DER]       # line index whose to-bus is the DER bus
        self.back = np.array([topo['lab'][b] for b in range(1, NB + 1)])   # label of buses 1..33
        self._lists = (list(self.par), list(self.r), list(self.x), list(self.z), list(self.tap2))

    def V(self, Q, tol=1e-7, maxit=200, flows=False):
        """Q: (B, k) or (k,) kvar in DER order (k = 2 or 4). Returns V pu (B, 33), original bus order
        (and, with flows=True, the P and Q drawn from bus 1, W and var, for balance checks)."""
        Q = np.atleast_2d(np.asarray(Q, float))
        B, kq = Q.shape
        N, par, r, x, z, tap2 = self.N, self.par, self.r, self.x, self.z, self.tap2
        p = np.tile(self.p0, (B, 1))
        q = np.tile(self.q0, (B, 1))
        for i in range(kq):
            q[:, self.der[i]] -= 1e3 * Q[:, i]
        V2 = np.full((B, N + 1), VO ** 2)
        P = np.zeros((B, N)); Qf = np.zeros((B, N))
        for _ in range(maxit):
            S = P ** 2 + Qf ** 2
            Pdn = np.zeros((B, N + 1)); Qdn = np.zeros((B, N + 1))
            Pn = np.empty_like(P); Qn = np.empty_like(Qf)
            for k in range(N - 1, -1, -1):                  # backward sweep: children have larger k
                loss = S[:, k] / V2[:, par[k]]
                Pn[:, k] = p[:, k] + Pdn[:, k + 1] + r[k] * loss
                Qn[:, k] = q[:, k] + Qdn[:, k + 1] + x[k] * loss
                Pdn[:, par[k]] += Pn[:, k]
                Qdn[:, par[k]] += Qn[:, k]
            V2n = V2.copy()
            for k in range(N):                              # forward sweep
                vi = V2n[:, par[k]]
                V2n[:, k + 1] = (vi - 2 * (r[k] * Pn[:, k] + x[k] * Qn[:, k])
                                 + z[k] * (Pn[:, k] ** 2 + Qn[:, k] ** 2) / vi) / tap2[k]
            d = max(np.abs(Pn - P).max(), np.abs(Qn - Qf).max())
            P, Qf, V2 = Pn, Qn, V2n
            if d < tol:
                break
        else:
            raise RuntimeError('tree power flow did not converge')
        V = (np.sqrt(V2) / VO)[:, self.back]
        if flows:
            top = self.par == 0                              # lines leaving bus 1
            return V, P[:, top].sum(1), Qf[:, top].sum(1)
        return V

    def V1(self, Q, tol=1e-7, maxit=200):
        """Same equations for one point, plain Python (fast for SLSQP)."""
        par, r, x, z, tap2 = self._lists
        N = self.N
        p = list(self.p0); q = list(self.q0)
        for i, qq in enumerate(Q):
            q[self.der[i]] -= 1e3 * float(qq)
        V2 = [VO * VO] * (N + 1)
        P = [0.0] * N; Qf = [0.0] * N
        for _ in range(maxit):
            Pdn = [0.0] * (N + 1); Qdn = [0.0] * (N + 1)
            Pn = [0.0] * N; Qn = [0.0] * N
            for k in range(N - 1, -1, -1):
                loss = (P[k] * P[k] + Qf[k] * Qf[k]) / V2[par[k]]
                Pk = p[k] + Pdn[k + 1] + r[k] * loss
                Qk = q[k] + Qdn[k + 1] + x[k] * loss
                Pn[k] = Pk; Qn[k] = Qk
                Pdn[par[k]] += Pk; Qdn[par[k]] += Qk
            V2n = V2[:]
            for k in range(N):
                vi = V2n[par[k]]
                V2n[k + 1] = (vi - 2 * (r[k] * Pn[k] + x[k] * Qn[k])
                              + z[k] * (Pn[k] * Pn[k] + Qn[k] * Qn[k]) / vi) / tap2[k]
            d = max(max(abs(a - b) for a, b in zip(Pn, P)), max(abs(a - b) for a, b in zip(Qn, Qf)))
            P, Qf, V2 = Pn, Qn, V2n
            if d < tol:
                break
        else:
            raise RuntimeError('tree power flow did not converge')
        return (np.sqrt(np.array(V2)) / VO)[self.back]


# ---------------------------------------------------------------- independent check
def pf_newton(case, bits, Q, t1=TAP_FIXED, t2=TAP_FIXED, tol=1e-12, maxit=30):
    """Bus-injection AC power flow (Newton-Raphson, polar), original bus numbering.

    Each line i-j is a series impedance; a regulator line (s, l) is the impedance from bus s
    to an inner point followed by an ideal transformer with V_inner = Tap * V_l (the same
    device as in SolveDistFlow.m, whatever the direction of power flow).
    Returns |V| pu (33,), and the complex power drawn from bus 1 (pu of 1 MVA)."""
    L = read_lines()
    Sb = 1e6
    Zb = VO ** 2 / Sb
    Y = np.zeros((NB, NB), complex)
    for i in closed_lines(bits):
        u, v = int(L.from_bus[i]), int(L.to_bus[i])
        y = 1.0 / complex(L.r_ohm[i] / Zb, L.x_ohm[i] / Zb)
        reg = next((n for n, (s, l) in enumerate(REGULATORS) if key(s, l) == key(u, v)), None)
        if reg is None:
            a, b, t = u - 1, v - 1, 1.0
        else:
            s, l = REGULATORS[reg]
            a, b, t = s - 1, l - 1, (t1, t2)[reg]
        Y[a, a] += y; Y[a, b] -= t * y; Y[b, a] -= t * y; Y[b, b] += t * t * y
    p = np.concatenate([[0.0], case['p0']]) / Sb
    q = np.concatenate([[0.0], case['q0']]) / Sb
    for i, qq in enumerate(Q):
        q[BUS[DER[i]] - 1] -= 1e3 * float(qq) / Sb
    Ssp = -(p + 1j * q)                                     # specified injection
    Vm = np.ones(NB); Va = np.zeros(NB)
    pq = np.arange(1, NB)
    for _ in range(maxit):
        V = Vm * np.exp(1j * Va)
        I = Y @ V
        mis = V * np.conj(I) - Ssp
        F = np.r_[mis.real[pq], mis.imag[pq]]
        if np.abs(F).max() < tol:
            break
        dS_dVm = np.diag(V) @ np.conj(Y @ np.diag(V / Vm)) + np.conj(np.diag(I)) @ np.diag(V / Vm)
        dS_dVa = 1j * np.diag(V) @ np.conj(np.diag(I) - Y @ np.diag(V))
        J = np.block([[dS_dVa.real[np.ix_(pq, pq)], dS_dVm.real[np.ix_(pq, pq)]],
                      [dS_dVa.imag[np.ix_(pq, pq)], dS_dVm.imag[np.ix_(pq, pq)]]])
        dx = np.linalg.solve(J, -F)
        Va[pq] += dx[:NB - 1]
        Vm[pq] += dx[NB - 1:]
    else:
        raise RuntimeError('Newton-Raphson did not converge')
    V = Vm * np.exp(1j * Va)
    S1 = V[0] * np.conj((Y @ V)[0])
    return Vm, S1


# ---------------------------------------------------------------- objective, limits
def sq_dev(V):
    """Mean over the 33 buses of (V-1)^2 (what is under the square root)."""
    return np.mean((np.asarray(V) - 1.0) ** 2, axis=-1)


def feasible(V, eps=0.0):
    V = np.asarray(V)
    return (V.min(axis=-1) >= VMIN - eps) & (V.max(axis=-1) <= VMAX + eps)


def parse_hours(tokens):
    hours = []
    for tok in tokens:
        a, _, b = tok.partition('-')
        hours += list(range(int(a), int(b or a) + 1))
    return hours
