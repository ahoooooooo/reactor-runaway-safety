"""每一頁的計算與顯示內容（不含版面）。

函式只呼叫 runaway/ 套件並整理成「讀值 + 狀態 + 圖」，不依賴 Dash，
所以 tests/test_app.py 可以直接檢查數值；app.py 負責把它們排成畫面。
"""

from dataclasses import dataclass, field

import numpy as np

import app_figures as figs
from experiments import margin_text
from runaway import t2 as t2model
from runaway.batch import BatchReactor, simulate
from runaway.demo import DEMO_SEMIBATCH, DEMO_SEMIBATCH_MTT, DEMO_SEMIBATCH_TD24
from runaway.kinetics import Arrhenius
from runaway.semenov import SemenovSystem, approx_critical_rise, exact_critical_rise
from runaway.semibatch import SemiBatchReactor, check_feed_settings, max_safe_feed_rate, simulate_semibatch
from runaway.sensitivity import safety_boundary, t_max_grid
from runaway.stoessel import CLASS_TEXT, antoine_boiling_point, assess, mtsr, self_heat_rate, td24, tmr_ad

# 危險度 1、2 為正常，3 需注意，4、5 為警報
CLASS_TONE = {1: "normal", 2: "normal", 3: "caution", 4: "alarm", 5: "alarm"}


@dataclass
class Readout:
    label: str
    value: str
    unit: str = ""
    tone: str = "normal"

    @property
    def text(self):
        return f"{self.value} {self.unit}".strip()


@dataclass
class Status:
    tone: str  # normal / caution / alarm / idle
    title: str
    detail: str = ""


@dataclass
class View:
    readouts: list = field(default_factory=list)
    status: Status | None = None
    figures: list = field(default_factory=list)
    notes: list = field(default_factory=list)
    table: list | None = None
    error: str | None = None
    columns: tuple = ()
    cursor: dict | None = None
    feed_checks: tuple = ()

    def value(self, label):
        return next(r.text for r in self.readouts if r.label == label)


def batch_reactor(logA, E_kJ, dH_kJ, C0, rho_cp_MJ, UA_V):
    """與報告相同的批次反應器：V = 1 m^3、一級反應、T0 = 330 K（各頁會再改 Tc）。"""
    return BatchReactor(Arrhenius(10**logA, E_kJ * 1e3), 1.0, -dH_kJ * 1e3, C0, rho_cp_MJ * 1e6, UA_V, 330.0)


def semenov_system(r):
    return SemenovSystem(r.kinetics, r.dH, r.C0, 1.0, 1.0, r.UA_V)


def semenov_critical(r):
    """回傳 (Tc,crit, T 切點)；找不到臨界點時回傳 None。"""
    if r.UA_V <= 0:
        return None
    try:
        return semenov_system(r).critical_point()
    except ValueError:
        return None


# ---------------------------------------------------------------- 1. Semenov
def semenov(r, Tc_user):
    if r.UA_V <= 0:
        return View(error="絕熱條件沒有移熱線切點，請將 UA/V 調高。")
    sys = semenov_system(r)
    crit = semenov_critical(r)
    if crit is None:
        return View(error="此組參數在低溫支找不到產熱與移熱的切點。請檢查反應與冷卻參數。")
    Tc_crit, T_cr = crit
    roots = sys.steady_states(Tc_user, T_max=max(Tc_crit + 120, T_cr + 5, Tc_user + 5))
    psi = sys.semenov_number(Tc_user)
    runaway = len(roots) == 0
    v = View(readouts=[
        Readout(r"臨界冷卻溫度 $T_{c,\mathrm{crit}}$", f"{Tc_crit:.2f}", "K"),
        Readout("臨界溫升（切點）", f"{T_cr - Tc_crit:.2f}", "K"),
        Readout(r"近似 $RT_{c,\mathrm{crit}}^2/E$", f"{approx_critical_rise(Tc_crit, r.kinetics.E):.2f}", "K"),
        Readout(r"Semenov 數 $\psi$", f"{psi:.3f}", "", "alarm" if runaway else "normal"),
    ])
    if abs(Tc_user - Tc_crit) < 1e-10:
        v.status = Status("caution", f"臨界切點 {T_cr:.2f} K",
                          "產熱與移熱的斜率相等，交點為重根。升溫擾動可能使系統離開切點。")
    elif runaway:
        v.status = Status("alarm", "低溫區沒有穩態",
                          f"$T_c$ 高出臨界 {Tc_user - Tc_crit:.1f} K，移熱線與產熱曲線不再相交。")
    else:
        v.status = Status("normal", f"低溫穩定點 {roots[0]:.2f} K",
                          f"冷卻溫度距臨界值 {Tc_crit - Tc_user:.1f} K。" + (f"第二個交點在 {roots[1]:.2f} K。" if len(roots) > 1 else ""))
    v.figures = [figs.semenov(sys, Tc_user, Tc_crit, T_cr, roots)]
    exact = exact_critical_rise(Tc_crit, r.kinetics.E)
    v.notes = [f"解析解檢核：臨界溫升 {exact:.5f} K，與數值切點的絕對差 {abs(T_cr - Tc_crit - exact):.2e} K。",
               r"$\psi$ 的臨界值 $1/e$ 是近似值。圓點是所選冷卻溫度的穩態。兩根並存時，低溫根穩定，高溫根不穩定。"]
    return v


# ---------------------------------------------------------------- 2. 批次反應器
def batch(r, Tcs, hours):
    crit = semenov_critical(r)
    Tc_crit = crit[0] if crit else None
    Tcs = sorted(float(t) for t in Tcs)
    over = [t for t in Tcs if Tc_crit is not None and t > Tc_crit]
    v = View(readouts=[
        Readout(r"絕熱溫升 $\Delta T_{\mathrm{ad}}$", f"{r.dT_ad:.1f}", "K"),
        Readout(r"Semenov 臨界 $T_c$", f"{Tc_crit:.2f}" if Tc_crit else "—", "K" if Tc_crit else ""),
        Readout("高於臨界的曲線", f"{len(over)} / {len(Tcs)}" if Tc_crit is not None else "—",
                "", "alarm" if over else "normal"),
    ])
    if not Tcs:
        v.error = "至少勾選一個冷卻溫度。"
        return v
    if over:
        v.status = Status("caution", f"{len(over)} 個溫度超過 Semenov 臨界值",
                          "$T_c$ = " + '、'.join(f'{t:g}' for t in over) + f" K 高於 Semenov 臨界 {Tc_crit:.2f} K。")
    elif Tc_crit is not None and Tcs[-1] == Tc_crit:
        v.status = Status("caution", "最高冷卻溫度恰在臨界值", "固定濃度的穩態解為重根。")
    elif Tc_crit is not None:
        v.status = Status("normal", "所選冷卻溫度都低於臨界",
                          f"最高的 $T_c$ = {Tcs[-1]:g} K，距 Semenov 臨界 {Tc_crit:.2f} K 還有 {Tc_crit - Tcs[-1]:.1f} K。")
    results = [simulate(r.with_(Tc=t), t, hours*3600) for t in Tcs]
    if not all(x.success for x in results):
        return View(error="積分未完成，請檢查反應參數。")
    v.figures = [figs.batch(results, Tcs, Tc_crit)]
    v.readouts.append(Readout("最高槽溫", f"{max(x.T_max for x in results):.1f}", "K"))
    if Tc_crit:
        v.notes = [f"Semenov 臨界值 {Tc_crit:.2f} K 假設濃度固定。批次反應物會消耗，請以動態曲線判讀實際溫升。"]
    else:
        v.status = Status("caution", "無可比較的 Semenov 切點", "請以批次模擬曲線判讀。")
    v.columns = ("起始與冷卻溫度", "最高槽溫", "達峰時間", "最終轉化率")
    v.table = [(f"{t:g} K", f"{x.T_max:.2f} K", f"{x.t[x.T.argmax()]/3600:.3f} h",
                f"{100*x.conversion[-1]:.1f}%") for t,x in zip(Tcs,results)]
    return v


# ---------------------------------------------------------------- 3. Stoessel
def stoessel(Tp_C, dH_mass, cp, acc, MTT_C, E_dec_kJ, T_ref_C, rate_ref):
    Tp, MTT, T_ref, E_dec = Tp_C + 273.15, MTT_C + 273.15, T_ref_C + 273.15, E_dec_kJ * 1e3
    dTad = dH_mass / cp
    M = mtsr(Tp, dTad, acc)
    rate_fn = lambda T: self_heat_rate(T, T_ref, rate_ref, E_dec)  # noqa: E731
    try:
        T24 = td24(rate_fn, E_dec, 250.0, 900.0, time_unit_s=60.0)
    except (ValueError, ArithmeticError):
        return View(error=r"$T_{D24}$ 不在 250 至 900 K 之間。請檢查分解活化能、參考溫度與自熱速率。")
    a = assess(Tp, M, MTT, T24)
    tone = CLASS_TONE[a.criticality]
    v = View(readouts=[
        Readout(r"$\Delta T_{\mathrm{ad}}$", f"{dTad:.1f}", "K"),
        Readout(r"$\mathrm{MTSR}$", f"{M - 273.15:.1f}", "°C", "alarm" if M >= min(MTT, T24) else "normal"),
        Readout(r"$T_{D24}$", f"{T24 - 273.15:.1f}", "°C"),
        Readout("MTSR 下的 TMRad", f"{tmr_ad(M, rate_fn(M), E_dec) / 60:.2f}", "h"),
        Readout("危險度", f"Class {a.criticality}", "", tone),
    ])
    v.status = Status(tone, f"Stoessel Class {a.criticality}", CLASS_TEXT[a.criticality])
    v.figures = [figs.stoessel(a)]
    v.columns = ("比較基準", "溫度", "基準 − MTSR", "判讀")
    v.table = [(label, f"{val-273.15:.2f} °C", f"{margin_text(val-M, 2)} K",
                "尚未達到" if val > M else "已達或超過")
               for label, val in [("技術上限 MTT", MTT), ("分解指標 TD24", T24)]]
    v.notes = ["差值為負表示預測溫度超過該項基準。分級依相對溫度排列，無法換算事故發生機率。"]
    return v


# ---------------------------------------------------------------- 4. 安全操作邊界
def safety_map(r, Tc_range, C0_range, n_Tc=46, n_C0=6):
    Tc_v = np.linspace(*Tc_range, n_Tc)
    C0_v = np.linspace(*C0_range, n_C0)
    Tm = t_max_grid(r, lambda Tc: Tc, Tc_v, C0_v, 5 * 3600)
    bd = safety_boundary(Tc_v, C0_v, Tm)
    v = View(figures=[figs.safety_map(Tc_v, C0_v, Tm, bd),
                      figs.sensitivity(Tc_v, C0_v, Tm, [0, len(C0_v) // 2, len(C0_v) - 1])])
    v.table = [(f"{c:.0f}", f"{t:.2f}" if np.isfinite(t) else "待擴展") for c, t in bd]
    peaks = bd[np.isfinite(bd[:, 1]), 1]
    span = f"{peaks.min():.1f} 至 {peaks.max():.1f}" if len(peaks) else "無內部峰值"
    partial = len(peaks) < n_C0
    v.status = Status("caution" if partial else "normal", "部分邊界未確認" if partial else "安全邊界已算出",
                      f"{len(peaks)} / {n_C0} 組濃度找到內部峰值，溫度間距 {Tc_v[1]-Tc_v[0]:.2f} K。")
    v.readouts = [
        Readout("模擬次數", f"{n_Tc * n_C0}", ""),
        Readout(r"臨界 $T_c$ 範圍", span, "K" if len(peaks) else ""),
    ]
    return v


# ---------------------------------------------------------------- 5. T2 事故
def t2(UA, psig, t_restore, UA_restore):
    p = t2model.T2Params().with_(UA=UA, P_set=t2model.psig_to_atm_abs(psig),
                                 t_restore=(t_restore if t_restore < 4.0 else np.inf), UA_restore=UA_restore)
    res = t2model.simulate_t2(p)
    TD24 = t2model.decomposition_td24(p)
    dTad = t2model.metalation_dT_ad(p)
    MTT = float(antoine_boiling_point(t2model.psig_to_atm_abs(psig) * 1.01325, 4.87223, 1922.137, -38.063))
    a = assess(p.T0, p.T0 + dTad, MTT, TD24)
    v = View(readouts=[
        Readout("破裂時間" if res.exploded else "觀察時間", f"{res.t[-1]:.3f}", "h"),
        Readout("最高槽溫", f"{res.T.max():.1f}", "K"),
        Readout("分解指標 TD24", f"{TD24:.1f}", "K"),
        Readout("Stoessel 分級", f"Class {a.criticality}"),
    ])
    if res.exploded:
        v.status = Status("alarm", "反應器破裂",
                          f"第 {res.t_rupture:.3f} h 達模型停止條件。破裂片設定為 {psig:g} psig。")
    else:
        v.status = Status("normal", "4 h 內未破裂", f"未達模型停止條件。破裂片設定為 {psig:g} psig。")
    if res.diverged:
        return View(error="積分未收斂，無法確認破裂時刻。")
    v.figures = [figs.t2(res, TD24)]
    switched = t_restore < 4.0 and t_restore < res.t[-1] and UA != UA_restore
    v.cursor = dict(time=res.t.tolist(), axes=4, initial=0,
                    phase={"at": t_restore, "before": "冷卻中" if UA else "失冷",
                           "after": "冷卻中" if UA_restore else "失冷", "switch": bool(switched)},
                    terminal=bool(res.exploded), caption="濃度、槽溫、壓力、熱速率",
                    limits=[["分解指標 TD24", TD24], ["破裂片", p.P_set], None],
                    channels={"槽溫 (K)": res.T.tolist(), "壓力 (atm)": res.P.tolist(),
                              "MCP (mol/L)": res.CA.tolist()},
                    events={"恢復冷卻" if UA == 0 and UA_restore > 0 else "切換冷卻設定":
                            p.t_restore if switched else np.inf, "破裂片開啟": res.t_disk_burst,
                            "模擬終點": res.t[-1]})
    v.notes = [
        (f"破裂片開啟於 {res.t_disk_burst:.7f} h。" if np.isfinite(res.t_disk_burst) else "本次未觸發破裂片。")
        + "單次模擬觀察 4 h。下方對照實驗觀察 24 h，並以完全失冷為起點。",
        f"Stoessel 檢核：$T_p$ = {p.T0:.0f} K、$\\mathrm{{MTSR}}$ = {p.T0 + dTad:.1f} K、$T_{{D24}}$ = {TD24:.1f} K、"
        f"$\\mathrm{{MTT}}$（純 diglyme 在 {psig:g} psig 的估計沸點，超出 NIST 的 286–433 K 範圍，為 Antoine 外插值）= {MTT:.1f} K，屬於 Class {a.criticality}："
        + CLASS_TEXT[a.criticality],
    ]
    return v


# ---------------------------------------------------------------- 6. 半批次
SB = DEMO_SEMIBATCH
SEMIBATCH_DEFAULTS = dict(
    logA=float(np.log10(SB.kinetics.A)), E_kJ=SB.kinetics.E / 1e3, dH_kJ=-SB.dH / 1e3, UA_V=SB.UA_V,
    V0=SB.V0, CA0=SB.CA0, V_feed=SB.V_feed, CBf=SB.CBf, T0=SB.T0, Tc=SB.Tc, T_feed=SB.T_feed,
    MTT=DEMO_SEMIBATCH_MTT, TD24=DEMO_SEMIBATCH_TD24, t_feed_h=2.0,
)


def semibatch_reactor(logA, E_kJ, dH_kJ, UA_V, V0, CA0, V_feed, CBf, T0, Tc, T_feed):
    # 預設值直接取原始 A，避免 log10 再取冪讓匯出值多出浮點尾數。
    A = SB.kinetics.A if logA == SEMIBATCH_DEFAULTS["logA"] else 10**logA
    return SemiBatchReactor(Arrhenius(A, E_kJ * 1e3), -dH_kJ * 1e3, SB.rho_cp, V0, CA0, V_feed, CBf,
                            UA_V, Tc, T_feed, T0)


def semibatch(r, MTT, TD24, t_feed_h):
    res = simulate_semibatch(r, t_feed_h * 3600)
    a = assess(r.T0, res.MTSR_max, MTT, TD24)
    limit = min(MTT, TD24)
    tone = CLASS_TONE[a.criticality]
    v = View(readouts=[
        Readout(r"一次加入 $\mathrm{MTSR}$", f"{r.batch_MTSR:.1f}", "K", "alarm" if r.batch_MTSR > limit else "normal"),
        Readout(r"進料峰值 $\mathrm{MTSR}$", f"{res.MTSR_max:.1f}", "K", "alarm" if res.MTSR_max > limit else "normal"),
        Readout(r"最大累積度 $X_{\mathrm{ac}}$", f"{res.X_ac_max:.3f}"),
        Readout("正常最高槽溫", f"{res.T_max:.1f}", "K"),
        Readout(r"Stoessel 危險度", f"Class {a.criticality}", "", tone),
    ])
    if res.MTSR_max > limit:
        v.status = Status("alarm", f"本次進料：$\\mathrm{{MTSR}}$ 超過上限 {limit:.2f} K",
                          f"最大 $\\mathrm{{MTSR}}$ {res.MTSR_max:.1f} K，Stoessel Class {a.criticality}。請比較不同進料時間與冷卻條件。")
    else:
        v.status = Status(tone, f"Stoessel Class {a.criticality}：$\\mathrm{{MTSR}}$ 未超過上限",
                          f"最大 $\\mathrm{{MTSR}}$ {res.MTSR_max:.1f} K，上限 $\\min(\\mathrm{{MTT}},\\,T_{{D24}})$ = {limit:.2f} K。")
    v.cursor = dict(time=(res.t/3600).tolist(), axes=2, initial=1,
                    phase={"at": t_feed_h, "before": "進料中", "after": "停止進料", "switch": True},
                    terminal=False, caption="失冷溫度、累積度",
                    limits=[None, ["溫度上限", limit], None],
                    channels={"槽溫 (K)": res.T.tolist(), "MTSR (K)": res.MTSR.tolist(),
                              "累積度 (%)": (100*res.accumulation).tolist()},
                    events={"進料結束": t_feed_h, "最大累積": res.t[res.accumulation.argmax()]/3600,
                            "最高 MTSR": res.t[res.MTSR.argmax()]/3600})
    v.notes = [f"最大 MTSR 出現在第 {res.t[res.MTSR.argmax()]/3600:.3f} h，"
               f"距上限 {margin_text(limit-res.MTSR_max, 2)} K。假設失冷時立即停止進料。",
               f"本次頻率因子 A = {r.kinetics.A:,.10g} m³/(mol·s)。重設可還原預設值 3,000,000。"]
    v.figures = [figs.semibatch(res, {"MTT": MTT, "TD24": TD24})]
    return v


FEED_STEP_H, FEED_MAX_H = 0.05, 12.0


def feed_rate(r, MTT, TD24):
    limit = min(MTT, TD24)
    fs = max_safe_feed_rate(r, limit)
    grid = np.asarray(fs.scan)
    v = View(figures=[figs.feed_safety(grid, {"MTT": MTT, "TD24": TD24}, fs)])
    if fs.feasible and fs.t_feed_min <= 60.00001:
        v.status = Status("caution", "搜尋下限 1 分鐘已符合條件",
                          f"此時流率為 {fs.q_max_m3_per_h:.3f} m³/h。尚未確認更快的進料界線。")
    elif fs.feasible:
        v.feed_checks = check_feed_settings(r, fs, step_h=FEED_STEP_H, max_h=FEED_MAX_H)
        v.columns = ("時間取法", "進料 (h)", "流率 (m³/h)", "最大 MTSR (K)", "距上限 (K)", "判讀")
        v.table = [(x.label, f"{x.hours:.2f}", f"{x.flow_m3_h:.6f}", f"{x.peak_K:.3f}",
                    margin_text(x.margin_K), "未超限" if x.meets_limit else "超限") for x in v.feed_checks]
        detail = f"對應流率約 {fs.q_max_m3_per_h:.6f} m³/h。"
        tone = "caution"
        if len(v.feed_checks) == 2:
            slider = v.feed_checks[-1]
            outcome = "未超限" if slider.meets_limit else "超限"
            tone = "normal" if slider.meets_limit else "alarm"
            detail += f"滑桿 {slider.hours:.2f} h 代回試算，最大 MTSR 為 {slider.peak_K:.3f} K（{outcome}）。"
        else:
            detail += "交點超出滑桿可選範圍。"
        v.status = Status(tone, f"首個可行邊界約 {fs.t_feed_min_h:.6f} h", detail)
        v.readouts = [
            Readout("進料邊界估計", f"{fs.t_feed_min_h:.6f}", "h"),
            Readout("對應進料速率", f"{fs.q_max_m3_per_h:.6f}", r"$\mathrm{m^3/h}$"),
            Readout(r"此時最大 $\mathrm{MTSR}$", f"{fs.MTSR_max:.2f}", "K"),
        ]
    else:
        v.status = Status("alarm", "掃描點皆超限",
                          f"最大 $\\mathrm{{MTSR}}$ {fs.MTSR_max:.1f} K 為取樣中最低峰值，仍高於上限 {limit:.2f} K。")
    return v
