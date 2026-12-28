"""Semenov 熱爆炸理論：放熱曲線、移熱曲線、穩態點與臨界冷卻溫度。

假設反應物消耗可忽略（零階近似），容器內溫度均勻，熱量只經由 UA 傳給溫度 Tc 的冷卻介質。
"""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from .kinetics import R, Arrhenius


@dataclass(frozen=True)
class SemenovSystem:
    kinetics: Arrhenius
    dH: float  # 反應熱 J/mol（放熱為負）
    C: float  # 濃度 mol/m^3
    order: float  # 反應級數 n
    V: float  # 體積 m^3
    UA: float  # W/K

    def q_gen(self, T):
        """Q_g = (-ΔH)·V·k(T)·C^n  [W]"""
        return -self.dH * self.V * self.kinetics.k(T) * self.C**self.order

    def q_rem(self, T, Tc):
        """Q_r = UA·(T - Tc)  [W]"""
        return self.UA * (np.asarray(T, dtype=float) - Tc)

    def steady_states(self, Tc, T_max=None, n_grid=4000):
        """在 [Tc, T_max] 內找出所有 Q_g = Q_r 的根。"""
        T_max = T_max if T_max is not None else Tc + 400.0
        grid = np.linspace(Tc, T_max, n_grid)
        # 相切時函數不變號，插入極值點以捕捉重根與非常接近的兩根。
        tangent = None
        try:
            tc_star, tangent = self.critical_point()
        except ValueError:
            pass
        else:
            if Tc <= tangent <= T_max:
                grid = np.unique(np.append(grid, tangent))
        f = self.q_gen(grid) - self.q_rem(grid, Tc)
        if tangent is not None and abs(Tc - tc_star) < 1e-10:
            f[grid == tangent] = 0.
        roots = []
        for i in range(len(grid) - 1):
            if f[i] == 0.0:
                roots.append(grid[i])
            elif f[i] * f[i + 1] < 0.0:
                roots.append(brentq(lambda T: self.q_gen(T) - self.q_rem(T, Tc), grid[i], grid[i + 1], xtol=1e-10))
        if f[-1] == 0:
            roots.append(grid[-1])
        return np.array(roots)

    def critical_point(self, T_lo=None, T_hi=None):
        """切點條件：Q_g = Q_r 且 dQ_g/dT = UA。

        由 dQ_g/dT = Q_g·E/(R·T²) = UA 解出臨界反應溫度 T_cr，
        再由 Q_g(T_cr) = UA·(T_cr - Tc) 得到 T_cr - Tc = R·T_cr²/E，
        回傳低溫支的 (Tc_crit, T_cr)。產熱斜率在 E/(2R) 以前單調增加，
        下限以 E/R 縮放，避免固定從 200 K 起找而漏掉較低溫的切點。
        """
        E = self.kinetics.E
        if E <= 0 or self.UA <= 0 or not np.isfinite([E, self.UA]).all():
            raise ValueError("切點需要有限且為正的活化能與冷卻能力。")
        T_lo = E / (500 * R) if T_lo is None else T_lo
        T_hi = E / (2 * R) if T_hi is None else T_hi
        if not 0 < T_lo < T_hi or not np.isfinite(T_hi):
            raise ValueError("請指定遞增、有限且為正的切點搜尋範圍。")
        g = lambda T: self.q_gen(T) * E / (R * T**2) - self.UA
        T_cr = brentq(g, T_lo, T_hi, xtol=1e-10)
        Tc_crit = T_cr - R * T_cr**2 / E
        return Tc_crit, T_cr

    def semenov_number(self, Tc):
        """ψ = (-ΔH)·V·k(Tc)·C^n·E / (UA·R·Tc²)；Frank-Kamenetskii 近似下臨界值 ψ_cr = 1/e。"""
        return self.q_gen(Tc) * self.kinetics.E / (self.UA * R * Tc**2)


def approx_critical_rise(Tc, E):
    """Semenov 近似：ΔT_cr ≈ R·Tc²/E。"""
    return R * Tc**2 / E


def exact_critical_rise(Tc, E):
    """切點的精確解：T_cr = E/(2R)·(1 - sqrt(1 - 4R·Tc/E))，回傳 T_cr - Tc。"""
    T_cr = E / (2 * R) * (1 - np.sqrt(1 - 4 * R * Tc / E))
    return T_cr - Tc
