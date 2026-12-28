"""參數敏感度與安全操作邊界（Morbidelli–Varma 廣義敏感度準則）。

正規化敏感度 s(T_max; φ) = (φ / T_max)·∂T_max/∂φ；
對每一組其他參數，使 s 達最大的 φ 即為「安全／失控」的臨界值。
"""

import numpy as np

from .batch import simulate


def t_max_grid(reactor, T0_fn, Tc_values, C0_values, t_end, n_eval=200):
    """掃描冷卻溫度 Tc 與初始濃度 C0，回傳 T_max 矩陣（列 = C0、行 = Tc）。

    T0_fn(Tc) 決定起始溫度（通常令 T0 = Tc）。
    """
    Tmax = np.empty((len(C0_values), len(Tc_values)))
    for i, C0 in enumerate(C0_values):
        for j, Tc in enumerate(Tc_values):
            res = simulate(reactor.with_(C0=C0, Tc=Tc), T0_fn(Tc), t_end, n_eval=n_eval, rtol=1e-7)
            if not res.success:
                raise RuntimeError(res.message)
            Tmax[i, j] = res.T_max
    return Tmax


def normalized_sensitivity(phi, T_max):
    """沿參數 φ 計算 s = (φ/T_max)·dT_max/dφ（中央差分）。"""
    phi = np.asarray(phi, dtype=float)
    T_max = np.asarray(T_max, dtype=float)
    if phi.ndim != 1 or phi.size < 3 or not np.isfinite(phi).all() or not np.all(np.diff(phi) > 0):
        raise ValueError("敏感度至少需三個有限、嚴格遞增的參數值")
    if T_max.shape != phi.shape or not np.isfinite(T_max).all() or not np.all(T_max > 0):
        raise ValueError("參數與最高溫度須一一對應，絕對溫度須為有限正數。")
    with np.errstate(over="raise", divide="raise", invalid="raise"):
        return phi / T_max * np.gradient(T_max, phi)


def critical_parameter(phi, T_max):
    """回傳敏感度最大處的 φ 與該敏感度值。"""
    s = normalized_sensitivity(phi, T_max)
    i = int(np.argmax(s))
    # 端點只有單側資訊，無法確認內部峰值。
    if i in (0, len(s) - 1) or np.isclose(s, s[i]).all():
        return np.nan, s[i]
    return phi[i], s[i]


def safety_boundary(Tc_values, C0_values, Tmax):
    """對每個 C0 找出臨界冷卻溫度 Tc*；回傳 (C0, Tc*) 陣列。"""
    Tmax = np.asarray(Tmax, dtype=float)
    if Tmax.shape != (len(C0_values), len(Tc_values)) or not len(C0_values):
        raise ValueError("溫度矩陣尺寸必須符合濃度與冷卻溫度的取樣數。")
    if not np.isfinite(C0_values).all() or np.any(np.asarray(C0_values) <= 0):
        raise ValueError("濃度須為有限正數。")
    out = []
    for i, C0 in enumerate(C0_values):
        Tc_star, _ = critical_parameter(np.asarray(Tc_values, dtype=float), Tmax[i])
        out.append((C0, Tc_star))
    return np.array(out)
