"""共用繪圖函式（README 與報告用的靜態圖，由 scripts/make_figures.py 呼叫）。

圖內文字與數學式交給 XeLaTeX 排版（matplotlib pgf backend），導言區與課程講義相同：
內文 Times New Roman、中文標楷體、數學式 TeX Gyre Termes Math（unicode-math）；全部不用斜體（math-style=upright）。
找不到 xelatex 或 PDF 轉 PNG 工具（pdftocairo／ghostscript）時，退回 Agg + mathtext（STIX）近似排版。
"""

import os
import shutil

import matplotlib


def _latex_preamble():
    """與講義導言區相同的字型設定；Windows 直接指定字型檔，其他系統以字型名稱查找。"""
    fonts = "C:/Windows/Fonts/"
    if os.name == "nt" and os.path.exists(fonts + "times.ttf"):
        main = (r"\setmainfont{Times New Roman}[Path=" + fonts + r",Extension=.ttf,"
                r"UprightFont=times,BoldFont=timesbd,ItalicFont=times,BoldItalicFont=timesbd]")
        cjk = r"\setCJKmainfont{kaiu.ttf}[Path=" + fonts + r",BoldFont=kaiu.ttf,BoldFeatures={FakeBold=2.2}]"
    else:
        main = r"\setmainfont{Times New Roman}"
        cjk = r"\setCJKmainfont{DFKai-SB}[AutoFakeBold=2.2]"
    return "\n".join([r"\usepackage{fontspec}", r"\usepackage{xeCJK}", r"\usepackage[math-style=upright]{unicode-math}",
                      main, cjk, r"\setmathfont{TeX Gyre Termes Math}"])


USE_LATEX = bool(shutil.which("xelatex")) and any(shutil.which(t) for t in ("pdftocairo", "gswin64c", "gs"))
matplotlib.use("pgf" if USE_LATEX else "Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from .batch import simulate  # noqa: E402
from .sensitivity import normalized_sensitivity  # noqa: E402
from .stoessel import CLASS_TEXT  # noqa: E402

plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["Times New Roman", "DFKai-SB", "STIXGeneral"],
    "mathtext.fontset": "stix",
    "mathtext.default": "regular",  # 退回 mathtext 時同樣不用斜體
    "axes.unicode_minus": False,
})
if USE_LATEX:
    plt.rcParams.update({"pgf.texsystem": "xelatex", "pgf.rcfonts": False, "pgf.preamble": _latex_preamble()})

COLORS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b"]


def semenov_diagram(system, Tc_values, T_range):
    T = np.linspace(*T_range, 600)
    fig, ax = plt.subplots(figsize=(7, 4.5))
    ax.plot(T, system.q_gen(T), color="#d62728", lw=2.5, label=r"$Q_g=(-\Delta H)Vk(T)C^n$")
    for i, (label, Tc) in enumerate(Tc_values):
        ax.plot(T, system.q_rem(T, Tc), color=COLORS[i], lw=1.8, ls="--", label=f"$Q_r$, {label}: $T_c = {Tc:.1f}$ K")
        for Ts in system.steady_states(Tc, T_max=T_range[1]):
            ax.plot(Ts, system.q_gen(Ts), "o", color=COLORS[i], ms=6)
    ymax = system.q_rem(T_range[1], min(tc for _, tc in Tc_values)) * 1.05
    ax.set_ylim(0, ymax)
    ax.set_xlim(*T_range)
    ax.set_xlabel(r"Reactor temperature $T$ (K)")
    ax.set_ylabel("Heat rate (W)")
    ax.set_title("Semenov diagram: heat generation vs. heat removal")
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(alpha=0.3)
    fig.tight_layout()
    return fig


def batch_profiles(reactor, Tc_values, t_end_s):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
    for i, Tc in enumerate(Tc_values):
        res = simulate(reactor.with_(Tc=Tc), Tc, t_end_s)
        ax1.plot(res.t / 3600, res.T, color=COLORS[i % len(COLORS)], label=f"$T_c = T_0 = {Tc:.0f}$ K")
        ax2.plot(res.t / 3600, res.conversion, color=COLORS[i % len(COLORS)])
    ax1.set_xlabel("time (h)")
    ax1.set_ylabel(r"$T$ (K)")
    ax1.set_title("Batch reactor temperature")
    ax1.legend(fontsize=8)
    ax2.set_xlabel("time (h)")
    ax2.set_ylabel(r"conversion $X$")
    ax2.set_title("Conversion")
    for a in (ax1, ax2):
        a.grid(alpha=0.3)
    fig.tight_layout()
    return fig


def safety_map(Tc_values, C0_values, Tmax, boundary, semenov_line=None):
    fig, ax = plt.subplots(figsize=(7, 4.8))
    rise = Tmax - np.asarray(Tc_values)[None, :]
    pcm = ax.pcolormesh(Tc_values, C0_values / 1000, rise, shading="auto", cmap="inferno")
    fig.colorbar(pcm, ax=ax, label=r"$T_{\max}-T_c$ (K)")
    ax.plot(boundary[:, 1], boundary[:, 0] / 1000, "c-o", ms=4, lw=2, label="Morbidelli-Varma boundary (max sensitivity)")
    if semenov_line is not None:
        ax.plot(semenov_line[:, 1], semenov_line[:, 0] / 1000, "w--", lw=1.8, label=r"Semenov critical $T_c$ (no reactant consumption)")
    ax.set_xlabel(r"Coolant / initial temperature $T_c$ (K)")
    ax.set_ylabel(r"Initial concentration $C_0$ ($\mathrm{kmol/m^3}$)")
    ax.set_title("Safe operating map (left = safe, right = runaway)")
    ax.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2, frameon=True, facecolor="0.3", labelcolor="white", edgecolor="none", framealpha=1.0)
    fig.tight_layout()
    return fig


def sensitivity_curves(Tc_values, C0_values, Tmax, picks):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4))
    for k, i in enumerate(picks):
        c = COLORS[k % len(COLORS)]
        ax1.plot(Tc_values, Tmax[i], color=c, label=f"$C_0 = {C0_values[i]/1000:.1f}\\ \\mathrm{{kmol/m^3}}$")
        ax2.plot(Tc_values, normalized_sensitivity(np.asarray(Tc_values, float), Tmax[i]), color=c)
    ax1.set_xlabel(r"$T_c$ (K)")
    ax1.set_ylabel(r"$T_{\max}$ (K)")
    ax1.set_title("Maximum temperature")
    ax1.legend(fontsize=8)
    ax2.set_xlabel(r"$T_c$ (K)")
    ax2.set_ylabel(r"$s=(T_c/T_{\max})\,\partial T_{\max}/\partial T_c$")
    ax2.set_title("Normalized sensitivity (peak = critical)")
    for a in (ax1, ax2):
        a.grid(alpha=0.3)
    fig.tight_layout()
    return fig


def t2_reconstruction(res, TD24=None):
    p = res.params
    fig, axs = plt.subplots(2, 2, figsize=(11, 7))
    ax = axs[0, 0]
    ax.plot(res.t, res.CA, label=r"$C_A$ (MCP)")
    ax.plot(res.t, res.y[1], label=r"$C_B$ (Na)")
    ax.plot(res.t, res.CS, label=r"$C_S$ (diglyme)")
    ax.set_ylabel(r"$C$ ($\mathrm{mol/dm^3}$)")
    ax.set_title("Concentrations")
    ax = axs[0, 1]
    ax.plot(res.t, res.T, color="#d62728")
    if TD24 is not None:
        ax.axhline(TD24, color="k", ls=":", label=f"$T_{{D24}}$ (decomp.) $= {TD24:.1f}$ K")
    ax.set_ylabel(r"$T$ (K)")
    ax.set_title("Reactor temperature")
    ax = axs[1, 0]
    ax.plot(res.t, res.P, color="#9467bd")
    ax.axhline(p.P_set, color="k", ls="--", label=f"rupture disk {p.P_set:.1f} atm")
    ax.set_ylabel(r"$P$ (atm)")
    ax.set_title("Head-space pressure")
    ax = axs[1, 1]
    Qg, Qr = res.heat_rates()
    ax.semilogy(res.t, np.maximum(Qg, 1.0), label=r"$Q_g$")
    if np.any(Qr > 0):
        ax.semilogy(res.t, np.maximum(Qr, 1.0), label=r"$Q_r$")
    else:
        ax.set_title(r"Heat generation (cooling failed: $Q_r = 0$)")
    ax.set_ylabel(r"$Q$ (J/h)")
    if np.any(Qr > 0):
        ax.set_title("Heat generation / removal")
    for a in axs.flat:
        a.set_xlabel("time (h)")
        a.grid(alpha=0.3)
        if np.isfinite(res.t_rupture):
            a.axvline(res.t_rupture, color="r", alpha=0.4, lw=6)
        if np.isfinite(res.t_decomp_onset):
            a.axvline(res.t_decomp_onset, color="orange", ls="-.", lw=1, label=r"$T$ reaches 470 K")
        a.legend(fontsize=8)
    title = f"T2 reconstruction: $UA = {p.UA:.3g}\\ \\mathrm{{J/(h\\,K)}}$"
    if res.diverged:
        raise ValueError("T2 integration failed before the end of the observation")
    title += f", rupture at $t = {res.t_rupture:.3f}$ h" if res.exploded else ", no rupture"
    fig.suptitle(title)
    fig.tight_layout()
    return fig


def stoessel_diagram(cases):
    """cases: list of (label, StoesselAssessment)。"""
    fig, ax = plt.subplots(figsize=(9, 4.5))
    for i, (label, a) in enumerate(cases):
        x = i
        ax.bar(x, a.MTSR - a.T_process, bottom=a.T_process, width=0.35, color="#ff7f0e", alpha=0.7)
        for name, val, style in ((r"$T_p$", a.T_process, "k-"), (r"$\mathrm{MTSR}$", a.MTSR, "r-"), (r"$\mathrm{MTT}$", a.MTT, "b-"), (r"$T_{D24}$", a.TD24, "g-")):
            ax.plot([x - 0.3, x + 0.3], [val, val], style, lw=2.5)
            ax.text(x + 0.32, val, f"{name} {val:.0f} K", va="center", fontsize=8)
        ax.text(x, a.T_process - 12, f"Class {a.criticality}", ha="center", fontsize=11, fontweight="bold")
    ax.set_xticks(range(len(cases)))
    ax.set_xticklabels([c[0] for c in cases], fontsize=9)
    ax.set_xlim(-0.6, len(cases) - 0.1)
    lo = min(c[1].T_process for c in cases) - 25
    hi = max(max(c[1].MTT, c[1].MTSR, c[1].TD24) for c in cases) + 15
    ax.set_ylim(lo, hi)
    ax.set_ylabel("Temperature (K)")
    ax.set_title("Stoessel criticality: temperature levels")
    ax.grid(axis="y", alpha=0.3)
    fig.tight_layout()
    return fig


def restore_curve(UA_values, t_latest, UA_crit):
    fig, ax = plt.subplots(figsize=(7, 4))
    ax.semilogx(UA_values, t_latest, "o-")
    ax.axvline(UA_crit, color="k", ls=":", label=f"critical $UA = {UA_crit:.3g}\\ \\mathrm{{J/(h\\,K)}}$")
    ax.set_xlabel(r"$UA$ after cooling is restored ($\mathrm{J/(h\,K)}$)")
    ax.set_ylabel("latest restore time (h)")
    ax.set_title("How late can cooling be restored and still avoid rupture?")
    ax.legend(fontsize=8)
    ax.grid(alpha=0.3, which="both")
    fig.tight_layout()
    return fig


def _limit_lines(ax, limits):
    styles = ["--", ":", "-."]
    tex = {"MTT": r"\mathrm{MTT}", "TD24": r"T_{D24}"}
    for (name, val), ls in zip(limits.items(), styles):
        ax.axhline(val, color="crimson", ls=ls, lw=1.2, label=f"${tex.get(name, name)} = {val:.2f}$ K")


def semibatch_profiles(results, limits):
    """results: 不同進料時間的 SemiBatchResult；limits: {"MTT": 373.15, ...}。"""
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2))
    for res in results:
        th = res.t / 3600.0
        label = f"feed {res.t_feed / 3600:.3g} h"
        line, = ax1.plot(th, res.MTSR, lw=1.8, label=rf"$\mathrm{{MTSR}}$, {label}")
        ax1.plot(th, res.T, color=line.get_color(), ls="--", lw=1.0)
        ax2.plot(th, res.accumulation, color=line.get_color(), label=label)
        ax2.axvline(res.t_feed / 3600.0, color=line.get_color(), ls=":", lw=0.8)
    _limit_lines(ax1, limits)
    ax1.set_xlabel(r"$t$ (h)")
    ax1.set_ylabel("temperature (K)")
    ax1.set_title(r"$\mathrm{MTSR}(t)$ (solid) and reactor $T(t)$ (dashed)")
    ax1.legend(fontsize=7)
    ax1.grid(alpha=0.3)
    ax2.set_xlabel(r"$t$ (h)")
    ax2.set_ylabel(r"accumulation $X_{\mathrm{ac}}$")
    ax2.set_title("Unreacted limiting reactant (dotted: end of feed)")
    ax2.set_ylim(0, 1.02)
    ax2.legend(fontsize=7)
    ax2.grid(alpha=0.3)
    fig.tight_layout()
    return fig


def feed_safety(grid, limits, safety=None, Tc_scan=None):
    """grid: mtsr_max_vs_feed_time 的輸出；Tc_scan: (Tc, MTSR_max, X_ac_max, t_feed_h) 或 None。"""
    ncol = 2 if Tc_scan is not None else 1
    fig, axs = plt.subplots(1, ncol, figsize=(5.5 * ncol, 4.2), squeeze=False)
    ax = axs[0, 0]
    th = grid[:, 0] / 3600.0
    ax.semilogx(th, grid[:, 1], "o-", ms=3, label=r"max $\mathrm{MTSR}$ during operation")
    ax.semilogx(th, grid[:, 2], "s-", ms=3, color="0.5", label=r"max $T$ (normal cooling)")
    _limit_lines(ax, limits)
    if safety is not None and safety.feasible:
        ax.axvline(safety.t_feed_min_h, color="k", ls=":", lw=1)
        ax.plot([safety.t_feed_min_h], [safety.MTSR_max], "k*", ms=11,
                label=f"estimated boundary {safety.t_feed_min_h:.6f} h")
        ax.axvspan(th[0], safety.t_feed_min_h, color="crimson", alpha=0.08)
    ax.set_xlabel(r"feed time (h)  [feed rate $= V_{\mathrm{feed}}/t_{\mathrm{feed}}$]")
    ax.set_ylabel("temperature (K)")
    ax.set_title(r"Faster feed $\rightarrow$ more accumulation $\rightarrow$ higher $\mathrm{MTSR}$")
    ax.legend(fontsize=7)
    ax.grid(alpha=0.3, which="both")
    if Tc_scan is not None:
        Tc, mt, xac, tfh = Tc_scan
        ax2 = axs[0, 1]
        ax2.plot(Tc, mt, "o-", ms=3, label=r"max $\mathrm{MTSR}$")
        _limit_lines(ax2, limits)
        ax2.set_xlabel("jacket temperature $T_c$ (K)")
        ax2.set_ylabel("temperature (K)")
        ax2.set_title(f"Effect of jacket temperature (feed {tfh:.2g} h)")
        ax3 = ax2.twinx()
        ax3.plot(Tc, xac, "^--", ms=3, color="tab:green", label=r"max $X_{\mathrm{ac}}$")
        ax3.set_ylabel(r"max accumulation $X_{\mathrm{ac}}$", color="tab:green")
        h1, l1 = ax2.get_legend_handles_labels()
        h2, l2 = ax3.get_legend_handles_labels()
        ax2.legend(h1 + h2, l1 + l2, fontsize=7, loc="upper center")
        ax2.grid(alpha=0.3)
    fig.tight_layout()
    return fig


__all__ = [
    "semenov_diagram",
    "batch_profiles",
    "safety_map",
    "sensitivity_curves",
    "t2_reconstruction",
    "stoessel_diagram",
    "restore_curve",
    "semibatch_profiles",
    "feed_safety",
    "CLASS_TEXT",
]
