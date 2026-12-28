"""Stoessel 熱風險評估：ΔT_ad、MTSR、TMR_ad、TD24 與危險度分級（1–5 級）。

參考：F. Stoessel, Thermal Safety of Chemical Processes (Wiley-VCH, 2008/2020)。
"""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import brentq

from ._checks import positive, require_finite
from .kinetics import R

SECONDS_PER_HOUR = 3600.0


def adiabatic_temperature_rise(dH, C0, rho_cp):
    """ΔT_ad = (-ΔH)·C0 / (ρc_p)；dH [J/mol]、C0 [mol/m^3]、ρc_p [J/(m^3·K)]。"""
    require_finite(dH=dH, C0=C0)
    positive(rho_cp=rho_cp)
    if C0 < 0:
        raise ValueError("濃度不可為負。")
    return -dH * C0 / rho_cp


def mtsr(T_process, dT_ad, accumulation=1.0):
    """MTSR = T_p + X_ac·ΔT_ad；批次反應 X_ac = 1（全部未反應物都可能累積）。"""
    require_finite(T_process=T_process, dT_ad=dT_ad, accumulation=accumulation)
    if not 0 <= accumulation <= 1:
        raise ValueError("累積度須介於 0 與 1。")
    return T_process + accumulation * dT_ad


def self_heat_rate(T, T_ref, rate_ref, E):
    """以 Arrhenius 關係由參考點外推絕熱自熱速率 (dT/dt)(T)；單位與 rate_ref 相同。"""
    positive(T_ref=T_ref, rate_ref=rate_ref, E=E)
    T = np.asarray(T, dtype=float)
    if not np.all(np.isfinite(T) & (T > 0)):
        raise ValueError("絕對溫度須為有限正數。")
    with np.errstate(over="raise", divide="raise", invalid="raise"):
        return rate_ref * np.exp(-E / R * (1.0 / T - 1.0 / T_ref))


def tmr_ad(T0, rate0, E):
    """零階近似 TMR_ad = R·T0² / (E·(dT/dt)_0)；時間單位與 rate0 一致。"""
    positive(T0=T0, rate0=rate0, E=E)
    result = R * T0**2 / (E * rate0)
    positive(TMR_ad=result)
    return result


def td24(rate_fn, E, T_lo, T_hi, hours=24.0, time_unit_s=1.0):
    """解 TMR_ad(T) = 24 h 的溫度；rate_fn(T) 回傳 K/(time_unit)，time_unit_s 為該時間單位的秒數。"""
    positive(E=E, T_lo=T_lo, T_hi=T_hi, hours=hours, time_unit_s=time_unit_s)
    if T_lo >= T_hi:
        raise ValueError("TD24 搜尋區間必須遞增。")
    target = hours * SECONDS_PER_HOUR / time_unit_s
    f = lambda T: np.log(tmr_ad(T, rate_fn(T), E)) - np.log(target)
    return brentq(f, T_lo, T_hi, xtol=1e-8)


CLASS_TEXT = {
    1: r"$\mathrm{MTSR} < \mathrm{MTT} < T_{D24}$。兩項基準皆未達，技術上限較近。",
    2: r"$\mathrm{MTSR} < T_{D24} \le \mathrm{MTT}$。兩項基準皆未達，分解指標較近或等於技術上限。",
    3: r"$\mathrm{MTT} \le \mathrm{MTSR} < T_{D24}$。已達技術上限，尚未達分解指標。",
    4: r"$\mathrm{MTT} < T_{D24} \le \mathrm{MTSR}$。兩項基準皆已達，技術上限較低。",
    5: r"$T_{D24} \le \min(\mathrm{MTT},\mathrm{MTSR})$。已達分解指標，此指標不高於技術上限。分級無法預測實際分解時刻。",
}


@dataclass(frozen=True)
class StoesselAssessment:
    T_process: float
    MTSR: float
    MTT: float
    TD24: float
    criticality: int

    @property
    def description(self):
        return CLASS_TEXT[self.criticality]


def criticality_class(MTSR, MTT, TD24):
    """依 Stoessel 判定危險度等級。"""
    require_finite(MTSR=MTSR, MTT=MTT, TD24=TD24)
    if MTSR < TD24:
        if MTSR < MTT:
            return 1 if MTT < TD24 else 2
        return 3
    return 4 if MTT < TD24 else 5


def assess(T_process, MTSR, MTT, TD24):
    require_finite(T_process=T_process)
    return StoesselAssessment(T_process, MTSR, MTT, TD24, criticality_class(MTSR, MTT, TD24))


def antoine_boiling_point(P_bar, A, B, C):
    """由 Antoine 式 log10(P/bar) = A - B/(T + C) 反解沸點 T [K]。"""
    positive(P_bar=P_bar)
    require_finite(A=A, B=B, C=C)
    if A <= np.log10(P_bar):
        raise ValueError("指定壓力超出 Antoine 反算範圍。")
    return B / (A - np.log10(P_bar)) - C
