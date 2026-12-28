"""冷卻式批次反應器的暫態模擬（質量與能量平衡）。

dC/dt = -k(T)·C^n
ρc_p·dT/dt = (-ΔH)·k(T)·C^n - (UA/V)·(T - Tc)
"""

from dataclasses import dataclass, replace
import time

import numpy as np
from scipy.integrate import solve_ivp

from ._checks import check_samples, nonnegative, positive, require_finite
from .kinetics import Arrhenius


@dataclass(frozen=True)
class BatchReactor:
    kinetics: Arrhenius
    order: float
    dH: float  # J/mol（放熱為負）
    C0: float  # mol/m^3
    rho_cp: float  # J/(m^3·K)
    UA_V: float  # 單位體積熱傳 UA/V, W/(m^3·K)
    Tc: float  # 冷卻介質溫度 K

    def with_(self, **changes):
        return replace(self, **changes)

    @property
    def dT_ad(self):
        return -self.dH * self.C0 / self.rho_cp

    def rhs(self, t, y):
        C, T = y
        C = max(C, 0.0)
        r = self.kinetics.k(T) * C**self.order
        dC = -r
        dT = (-self.dH * r - self.UA_V * (T - self.Tc)) / self.rho_cp
        return [dC, dT]

    def jac(self, t, y):
        C, T = y
        C = max(C, 0.0)
        k = self.kinetics.k(T)
        dk = self.kinetics.dk_dT(T)
        n = self.order
        dr_dC = k * n * C ** (n - 1) if C > 0 else 0.0
        dr_dT = dk * C**n
        return [
            [-dr_dC, -dr_dT],
            [-self.dH * dr_dC / self.rho_cp, (-self.dH * dr_dT - self.UA_V) / self.rho_cp],
        ]


@dataclass
class BatchResult:
    t: np.ndarray
    C: np.ndarray
    T: np.ndarray
    nfev: int
    wall_time: float
    success: bool
    message: str

    @property
    def T_max(self):
        return float(np.max(self.T))

    @property
    def conversion(self):
        return 1.0 - self.C / self.C[0]


def simulate(reactor, T0, t_end, method="Radau", rtol=1e-8, atol=None, max_step=np.inf, n_eval=600):
    r = reactor
    positive(T0=T0, t_end=t_end, rtol=rtol, Tc=r.Tc, C0=r.C0, rho_cp=r.rho_cp, A=r.kinetics.A)
    nonnegative(UA_V=r.UA_V, order=r.order, E=r.kinetics.E)
    require_finite(dH=r.dH)
    check_samples(n_eval)
    if max_step != np.inf:
        positive(max_step=max_step)
    atol = atol if atol is not None else [1e-8 * max(reactor.C0, 1.0), 1e-6]
    kwargs = dict(method=method, rtol=rtol, atol=atol, max_step=max_step, dense_output=True)
    if method in ("Radau", "BDF", "LSODA"):
        kwargs["jac"] = reactor.jac
    start = time.perf_counter()
    sol = solve_ivp(reactor.rhs, (0.0, t_end), [reactor.C0, T0], **kwargs)
    wall = time.perf_counter() - start
    t_eval = np.unique(np.concatenate([np.linspace(0.0, sol.t[-1], n_eval), sol.t]))
    y = sol.sol(t_eval)
    if not np.isfinite(y).all():
        raise RuntimeError("積分結果含非有限值，無法判定最高溫度。")
    return BatchResult(t=t_eval, C=y[0], T=y[1], nfev=sol.nfev, wall_time=wall, success=sol.success, message=sol.message)


def compare_solvers(reactor, T0, t_end, methods=("RK45", "Radau", "BDF", "LSODA")):
    """比較顯式與隱式積分器在同一個（可能 stiff 的）問題上的表現。"""
    rows = []
    for m in methods:
        res = simulate(reactor, T0, t_end, method=m, rtol=1e-6)
        rows.append({"method": m, "nfev": res.nfev, "wall_time_s": res.wall_time, "T_max": res.T_max, "success": res.success})
    return rows
