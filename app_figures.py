"""互動介面的 Plotly 圖。

以鈷藍、深灰與褐色區分物種，紅色用於事件、邊界與超限情境。
README 與報告用的靜態圖仍由 runaway/plots.py（matplotlib）產生。
"""

import numpy as np
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from runaway.sensitivity import normalized_sensitivity

INK = "#17191b"
MUTED = "#464b51"
FAINT = "#626970"
GRID = "#e0e1df"
PANEL = "#FFFFFF"
PROCESS = "#144fa7"  # 正常製程值
ALARM = "#a32116"
CAUTION = "#805008"

FONT = "'Segoe UI Variable Text', 'Segoe UI', 'Noto Sans TC', 'Microsoft JhengHei', sans-serif"

CONFIG = {
    "displaylogo": False,
    "modeBarButtonsToRemove": ["select2d", "lasso2d", "autoScale2d", "toggleSpikelines"],
    "toImageButtonOptions": {"format": "png", "scale": 2},
}


def _axis(title, **kw):
    base = dict(
        title=dict(text=title, font=dict(size=14, color=MUTED), standoff=8),
        gridcolor=GRID, griddash="dot", zeroline=False, linecolor="#babbbd", ticks="",
        tickcolor="#adb3bc", ticklen=0, tickfont=dict(size=13, color=MUTED),
        showline=False, mirror=False,
    )
    base.update(kw)
    return base


def _layout(fig, height=420, legend=True, **kw):
    # 有小圖標題時，圖例獨立放在最上面一列，避免壓到標題
    titled = legend and any(a.yanchor == "bottom" for a in fig.layout.annotations)
    kw.setdefault("margin", dict(l=64, r=24, t=72 if titled else 36, b=52))
    fig.update_layout(
        height=height,
        font=dict(family=FONT, size=13, color=INK),
        paper_bgcolor=PANEL,
        plot_bgcolor=PANEL,
        hoverlabel=dict(bgcolor="white", bordercolor="#adb3bc", font=dict(family=FONT, size=13, color=INK)),
        showlegend=legend,
        legend=dict(orientation="h", x=0, y=1.02, yanchor="bottom", xanchor="left",
                    font=dict(size=13, color=MUTED), bgcolor="rgba(0,0,0,0)", itemwidth=40),
        **kw,
    )
    fig.update_xaxes(showgrid=False, showline=True)
    if titled:
        fig.update_layout(legend=dict(yref="container", y=0.99, yanchor="top"))
    return fig


def _grid(rows, cols, titles, **kw):
    """make_subplots，並把每個小圖標題對齊到該小圖左緣。"""
    fig = make_subplots(rows=rows, cols=cols, subplot_titles=titles, **kw)
    for i, ann in enumerate(fig.layout.annotations):
        axis = fig.layout["xaxis" if i == 0 else f"xaxis{i + 1}"]
        ann.update(x=axis.domain[0], xanchor="left", font=dict(size=14, color=INK, weight=600))
    return fig


# ---------------------------------------------------------------- Semenov
def semenov(system, Tc_user, Tc_crit, T_cr, roots):
    # 摘要與圖沿用同一次求根結果。冷卻較強時，高溫根可能在 Tc,crit + 60 K 以外。
    lo = min(Tc_user, Tc_crit) - 10
    hi = max(Tc_crit + 60, T_cr + 10, Tc_user + 10, roots[-1] + 10 if len(roots) else 0)
    T = np.unique(np.r_[np.linspace(lo, hi, 500), T_cr, roots])
    qg = system.q_gen(T)
    ymax = float(system.q_rem(hi, min(Tc_user, Tc_crit)) * 1.05)
    fig = go.Figure()
    fig.add_scatter(x=T, y=qg, name="產熱 Qg", line=dict(color="#144fa7", width=3),
                    hovertemplate="<i>T</i> = %{x:.1f} K<br><i>Q</i><sub>g</sub> = %{y:.4g} W<extra></extra>")
    fig.add_scatter(x=T, y=system.q_rem(T, Tc_crit), name=f"臨界移熱 · {Tc_crit:.1f} K",
                    line=dict(color=FAINT, width=1.6, dash="dot"),
                    hovertemplate="<i>T</i> = %{x:.1f} K<br><i>Q</i><sub>r</sub> = %{y:.4g} W<extra>臨界</extra>")
    sel_color = ALARM if not len(roots) else "#855220"
    fig.add_scatter(x=T, y=system.q_rem(T, Tc_user), name=f"移熱 · {Tc_user:.1f} K",
                    line=dict(color=sel_color, width=2.6),
                    hovertemplate="<i>T</i> = %{x:.1f} K<br><i>Q</i><sub>r</sub> = %{y:.4g} W<extra>所選</extra>")
    if abs(Tc_user - Tc_crit) >= 1e-10:
        fig.add_scatter(x=[T_cr], y=[system.q_gen(T_cr)], mode="markers", name="臨界切點",
                        marker=dict(size=9, symbol="diamond", color=FAINT),
                        hovertemplate="切點 <i>T</i> = %{x:.2f} K<extra>臨界</extra>")
    if len(roots):
        fig.add_scatter(x=roots, y=system.q_gen(roots), mode="markers", name="穩態點",
                        marker=dict(size=11, color=PANEL, line=dict(color=INK, width=2.5)),
                        hovertemplate="穩態 <i>T</i> = %{x:.2f} K<extra></extra>")
    for i, root in enumerate(roots[:2]):
        ax, ay = 22, -43
        if i:
            ax, ay = (-56, -43) if hi - root < .22 * (hi - lo) else (49, 26)
        fig.add_annotation(x=root, y=system.q_gen(root), text=f"<b>{root:.2f} K</b>",
                           font=dict(size=13, color=INK), bgcolor=PANEL, borderpad=3,
                           ax=ax, ay=ay,
                           arrowwidth=1, arrowcolor=FAINT, arrowhead=0, standoff=9)
    fig.update_xaxes(_axis("反應器溫度 (K)", range=[lo, hi]))
    fig.update_yaxes(_axis("熱速率 (W)", range=[0, ymax]))
    return _layout(fig, height=440, hovermode="closest")


# ---------------------------------------------------------------- 批次反應器
def batch(results, Tcs, Tc_crit=None):
    fig = _grid(1, 2, ("反應器溫度", "轉化率"), horizontal_spacing=0.11)
    palette = [PROCESS, "#96500c", "#374353", "#7e3544", "#365c44"]
    for i, (Tc, res) in enumerate(zip(Tcs, results)):
        c = palette[i % len(palette)]
        dash = ("solid", "dash", "dot", "dashdot")[i % 4]
        name = f"{Tc:.0f} K"
        tag = f"<i>T</i><sub>c</sub> = <i>T</i><sub>0</sub> = {Tc:.0f} K"
        th = res.t / 3600
        fig.add_scatter(x=th, y=res.T, name=name, legendgroup=name, line=dict(color=c, width=2.35, dash=dash),
                        hovertemplate="<i>t</i> = %{x:.2f} h<br><i>T</i> = %{y:.1f} K<extra>" + tag + "</extra>", row=1, col=1)
        fig.add_scatter(x=th, y=res.conversion, name=name, legendgroup=name, showlegend=False,
                        line=dict(color=c, width=2.35, dash=dash),
                        hovertemplate="<i>t</i> = %{x:.2f} h<br><i>X</i> = %{y:.3f}<extra>" + tag + "</extra>", row=1, col=2)
    fig.update_xaxes(_axis("時間 (h)"))
    fig.update_yaxes(_axis(r"$T\ (\mathrm{K})$"), row=1, col=1)
    fig.update_yaxes(_axis(r"$\text{轉化率 }X$", range=[0, 1.02]), row=1, col=2)
    _layout(fig, height=400, hovermode="closest")
    fig.update_layout(margin=dict(t=64))
    return fig


# ---------------------------------------------------------------- Stoessel
def stoessel(a, unit="°C"):
    """溫度尺：Tp 到 MTSR 的失控溫升是一段粗棒，MTT 與 TD24 是兩道防線。"""
    off = 273.15 if unit == "°C" else 0.0
    u = r"{}^\circ\mathrm{C}" if unit == "°C" else r"\mathrm{K}"
    Tp, M, MTT, TD = (a.T_process - off, a.MTSR - off, a.MTT - off, a.TD24 - off)
    bar_color = {1: PROCESS, 2: PROCESS, 3: CAUTION, 4: ALARM, 5: ALARM}[a.criticality]
    fig = go.Figure()
    fig.add_shape(type="rect", x0=Tp, x1=M, y0=-0.1, y1=0.1, fillcolor=bar_color, line_width=0)
    fig.add_shape(type="rect", x0=min(MTT, TD), x1=max(MTT, TD, Tp, M) + 30,
                  y0=-0.55, y1=0.95, fillcolor="rgba(199,73,38,.06)", layer="below", line_width=0)
    for name, val, color, dash, ypos in (
        (r"\mathrm{MTT}", MTT, PROCESS, "dash", 0.82),
        (r"T_{D24}", TD, ALARM, "dash", 0.62),
    ):
        fig.add_shape(type="line", x0=val, x1=val, y0=-0.55, y1=0.95, line=dict(color=color, width=1.6, dash=dash))
        fig.add_annotation(x=val, y=ypos, text=f"${name}\\ {val:.1f}\\ {u}$", showarrow=False,
                           xanchor="right" if val > (M + Tp)/2 else "left", xshift=-6 if val > (M + Tp)/2 else 6, font=dict(color=color, size=13))
    fig.add_annotation(x=Tp, y=-0.36, text=f"$T_p\\ {Tp:.1f}\\ {u}$", showarrow=False, xanchor="left",
                       font=dict(color=MUTED, size=13))
    fig.add_annotation(x=M, y=-0.56, text=f"$\\mathrm{{MTSR}}\\ {M:.1f}\\ {u}$", showarrow=False, xanchor="right" if M > (max(Tp,M,TD,MTT)+min(Tp,M,TD,MTT))/2 else "left",
                       font=dict(color=bar_color, size=13))
    fig.add_scatter(x=[Tp, M], y=[0, 0], mode="markers", marker=dict(size=1, color=PANEL), showlegend=False,
                    hoverinfo="skip")
    lo = min(Tp, M, MTT, TD) - 20
    hi = max(Tp, M, MTT, TD) + 30
    fig.update_xaxes(_axis(f"溫度 ({unit})", range=[lo, hi]))
    fig.update_yaxes(visible=False, range=[-0.85, 1.0], fixedrange=True)
    return _layout(fig, height=300, legend=False, margin=dict(l=24, r=24, t=16, b=52))


# ---------------------------------------------------------------- 安全操作邊界
HEAT_SCALE = [[0.0, "#f7f8fa"], [0.25, "#cbdaf0"], [0.55, "#86acd8"], [0.8, "#446eaa"], [1.0, "#183864"]]


def safety_map(Tc_v, C0_v, Tm, bd):
    rise = Tm - np.asarray(Tc_v)[None, :]
    fig = go.Figure()
    fig.add_heatmap(x=Tc_v, y=np.asarray(C0_v) / 1000, z=rise, colorscale=HEAT_SCALE,
                    colorbar=dict(title=dict(text="溫升 (K)", side="top", font=dict(size=13, color=MUTED)),
                                  x=1.01, thickness=14, outlinewidth=0, tickfont=dict(size=11, color=MUTED)),
                    hovertemplate="<i>T</i><sub>c</sub> = %{x:.1f} K<br><i>C</i><sub>0</sub> = %{y:.2f} kmol/m<sup>3</sup>"
                                  "<br><i>T</i><sub>max</sub> − <i>T</i><sub>c</sub> = %{z:.1f} K<extra></extra>")
    fig.add_scatter(x=bd[:, 1], y=bd[:, 0] / 1000, mode="lines+markers", name="臨界邊界（敏感度極大）",
                    line=dict(color=ALARM, width=2.4), marker=dict(size=7, color=ALARM),
                    hovertemplate="<i>C</i><sub>0</sub> = %{y:.2f} kmol/m<sup>3</sup><br>臨界 <i>T</i><sub>c</sub> = %{x:.2f} K<extra></extra>")
    fig.update_xaxes(_axis(r"$\text{冷卻溫度 = 起始溫度 }T_c\ (\mathrm{K})$"))
    fig.update_yaxes(_axis(r"$\text{起始濃度 }C_0\ (\mathrm{kmol/m^3})$"))
    return _layout(fig, height=420, hovermode="closest")


def sensitivity(Tc_v, C0_v, Tm, picks):
    fig = _grid(1, 2, ("最高溫度", "正規化敏感度（峰值即臨界）"), horizontal_spacing=0.11)
    Tc_arr = np.asarray(Tc_v, float)
    for c, i in zip(["#144fa7", "#855220", "#674977"], picks):
        name = rf"$C_0 = {C0_v[i] / 1000:.1f}\ \mathrm{{kmol/m^3}}$"
        tag = f"<i>C</i><sub>0</sub> = {C0_v[i] / 1000:.1f} kmol/m<sup>3</sup>"
        fig.add_scatter(x=Tc_arr, y=Tm[i], name=name, legendgroup=name, line=dict(color=c, width=2),
                        hovertemplate="<i>T</i><sub>c</sub> = %{x:.1f} K<br><i>T</i><sub>max</sub> = %{y:.1f} K<extra>" + tag + "</extra>", row=1, col=1)
        fig.add_scatter(x=Tc_arr, y=normalized_sensitivity(Tc_arr, Tm[i]), name=name, legendgroup=name,
                        showlegend=False, line=dict(color=c, width=2),
                        hovertemplate="<i>T</i><sub>c</sub> = %{x:.1f} K<br><i>s</i> = %{y:.2f}<extra>" + tag + "</extra>", row=1, col=2)
    fig.update_xaxes(_axis(r"$T_c\ (\mathrm{K})$"))
    fig.update_yaxes(_axis(r"$T_{\max}\ (\mathrm{K})$"), row=1, col=1)
    fig.update_yaxes(_axis(r"$s$"), row=1, col=2)
    _layout(fig, height=360, hovermode="closest")
    fig.update_layout(margin=dict(t=64))
    return fig


# ---------------------------------------------------------------- T2 事故
def t2(res, TD24):
    p = res.params
    fig = _grid(2, 2, ("濃度", "反應器溫度", "頂部氣相壓力", "產熱與移熱"), shared_xaxes=True, vertical_spacing=0.13, horizontal_spacing=0.1)
    h = "<i>t</i> = %{x:.3f} h<br>"
    for y, name, c in ((res.CA, "MCP", INK), (res.y[1], "Na", "#144fa7"), (res.CS, "diglyme", "#855220")):
        fig.add_scatter(x=res.t, y=y, name=name, line=dict(color=c, width=2), legendgroup="c",
                        hovertemplate=h + name + " = %{y:.3f} mol/dm<sup>3</sup><extra></extra>", row=1, col=1)
    fig.add_scatter(x=res.t, y=res.T, name="T", showlegend=False, line=dict(color=PROCESS, width=2.35),
                    hovertemplate=h + "<i>T</i> = %{y:.1f} K<extra></extra>", row=1, col=2)
    fig.add_hline(y=TD24, line=dict(color=ALARM, width=1.4, dash="dash"), row=1, col=2,
                  annotation=dict(text=rf"$\text{{diglyme 分解 }}T_{{D24}}\ {TD24:.1f}\ \mathrm{{K}}$", font=dict(color=ALARM, size=12),
                                  xanchor="left", x=0.02, yanchor="bottom"))
    fig.add_scatter(x=res.t, y=res.P, name="P", showlegend=False, line=dict(color=PROCESS, width=2.35),
                    hovertemplate=h + "<i>P</i> = %{y:.2f} atm<extra></extra>", row=2, col=1)
    fig.add_hline(y=p.P_set, line=dict(color=MUTED, width=1.4, dash="dash"), row=2, col=1,
                  annotation=dict(text=f"破裂片 {p.P_set:.1f} atm", font=dict(color=MUTED, size=12),
                                  xanchor="left", x=0.02, yanchor="bottom"))
    Qg, Qr = res.heat_rates()
    fig.add_scatter(x=res.t, y=np.maximum(Qg, 1.0), name="產熱 Qg", line=dict(color=INK, width=2), legendgroup="q",
                    hovertemplate=h + "<i>Q</i><sub>g</sub> = %{y:.3g} J/h<extra></extra>", row=2, col=2)
    if np.any(Qr > 0):
        fig.add_scatter(x=res.t, y=np.maximum(Qr, 1.0), name=r"$\text{移熱 }Q_r$", line=dict(color=FAINT, width=2, dash="dash"),
                        legendgroup="q", hovertemplate=h + "<i>Q</i><sub>r</sub> = %{y:.3g} J/h<extra></extra>", row=2, col=2)
    fig.update_yaxes(type="log", row=2, col=2)
    if np.isfinite(res.t_rupture):
        for r_, c_ in ((1, 1), (1, 2), (2, 1), (2, 2)):
            fig.add_vline(x=res.t_rupture, line=dict(color=ALARM, width=1.4), row=r_, col=c_)
        fig.add_annotation(x=res.t_rupture, y=1.0, xref="x2", yref="paper", text=f"破裂 {res.t_rupture:.3f} h",
                           showarrow=False, xanchor="right", xshift=-4, yanchor="bottom",
                           font=dict(color=ALARM, size=12))
    fig.update_xaxes(_axis(""), range=[0, float(res.t[-1])*1.035])
    fig.update_xaxes(_axis("時間 (h)"), row=2)
    fig.update_yaxes(_axis(r"$C\ (\mathrm{mol/dm^3})$"), row=1, col=1)
    fig.update_yaxes(_axis(r"$T\ (\mathrm{K})$"), row=1, col=2)
    fig.update_yaxes(_axis(r"$P\ (\mathrm{atm})$"), row=2, col=1)
    fig.update_yaxes(_axis(r"$Q\ (\mathrm{J/h})$", type="log", exponentformat="power", showexponent="all"), row=2, col=2)
    _layout(fig, height=514, hovermode="x unified")
    fig.update_layout(margin=dict(t=68), legend=dict(traceorder="normal"))
    return fig


# ---------------------------------------------------------------- 半批次
LIMIT_TEX = {"MTT": r"\mathrm{MTT}", "TD24": r"T_{D24}"}


def _limits(fig, limits, **rc):
    for (name, val), color in zip(limits.items(), (CAUTION, ALARM)):
        lab = LIMIT_TEX.get(name, name)
        fig.add_hline(y=val, line=dict(color=color, width=1.4, dash="dash"),
                      annotation=dict(text=f"${lab}\\ {val:.2f}\\ \\mathrm{{K}}$", font=dict(color=color, size=12),
                                      xanchor="right", x=0.98, yanchor="bottom"), **rc)


def semibatch(res, limits):
    fig = _grid(1, 2, ("冷卻失效時可達溫度", r"$\text{累積度 }X_{\mathrm{ac}}$"),
                horizontal_spacing=0.11)
    th = res.t / 3600.0
    limit = min(limits.values())
    over = res.MTSR_max > limit
    fig.add_scatter(x=th, y=res.MTSR, name=r"$\mathrm{MTSR}(t)$", line=dict(color=ALARM if over else PROCESS, width=2.4),
                    hovertemplate="<i>t</i> = %{x:.2f} h<br>MTSR = %{y:.2f} K<extra></extra>", row=1, col=1)
    fig.add_scatter(x=th, y=res.T, name=r"$T(t)$", line=dict(color=FAINT, width=1.8, dash="dash"),
                    hovertemplate="<i>t</i> = %{x:.2f} h<br><i>T</i> = %{y:.2f} K<extra></extra>", row=1, col=1)
    _limits(fig, limits, row=1, col=1)
    fig.add_scatter(x=th, y=res.accumulation, name=r"$\text{累積度 }X_{\mathrm{ac}}$", showlegend=False,
                    line=dict(color=PROCESS, width=2.35),
                    hovertemplate="<i>t</i> = %{x:.2f} h<br><i>X</i><sub>ac</sub> = %{y:.3f}<extra></extra>", row=1, col=2)
    tf = res.t_feed / 3600.0
    fig.add_vline(x=tf, line=dict(color=FAINT, width=1.2, dash="dot"), row=1, col=2,
                  annotation=dict(text=f"進料結束 {tf:.2f} h", font=dict(color=MUTED, size=12),
                                  xanchor="left", yanchor="top", y=0.98))
    fig.update_xaxes(_axis("時間 (h)"))
    fig.update_yaxes(_axis("溫度 (K)"), row=1, col=1)
    fig.update_yaxes(_axis(r"$X_{\mathrm{ac}}$", range=[0, 1.02]), row=1, col=2)
    _layout(fig, height=400, hovermode="x unified")
    fig.update_layout(margin=dict(t=64))
    return fig


def feed_safety(grid, limits, fs):
    th = grid[:, 0] / 3600.0
    fig = go.Figure()
    # 非單調時仍逐點標出超限，不把整段時間染色。
    over = grid[:, 1] > min(limits.values())
    fig.add_scatter(x=th, y=grid[:, 1], mode="lines+markers", name=r"$\text{冷卻失效時的最大 }\mathrm{MTSR}$",
                    line=dict(color=PROCESS, width=2.35), marker=dict(size=5, color=INK),
                    hovertemplate="進料 %{x:.3g} h<br>最大 MTSR = %{y:.2f} K<extra></extra>")
    fig.add_scatter(x=th, y=grid[:, 2], mode="lines", name="正常冷卻下的最高溫度",
                    line=dict(color=FAINT, width=1.8, dash="dash"),
                    hovertemplate="進料 %{x:.3g} h<br><i>T</i><sub>max</sub> = %{y:.2f} K<extra></extra>")
    if over.any():
        fig.add_scatter(x=th[over], y=grid[over, 1], mode="markers", name="超限試算點",
                        marker=dict(size=8, color=ALARM, symbol="x"), hoverinfo="skip")
    _limits(fig, limits)
    if fs.feasible and fs.t_feed_min > 60.00001:
        fig.add_scatter(x=[fs.t_feed_min_h], y=[fs.MTSR_max], mode="markers", name="可行邊界估計",
                        marker=dict(size=13, color=PANEL, line=dict(color=ALARM, width=2.6), symbol="diamond"),
                        hovertemplate="可行邊界約 %{x:.6f} h<br>MTSR = %{y:.2f} K<extra></extra>")
    ticks = [0.02, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20]
    fig.update_xaxes(_axis("進料時間 (h，對數)", type="log", tickvals=ticks, ticktext=[f"{t:g}" for t in ticks]))
    fig.update_yaxes(_axis("溫度 (K)"))
    return _layout(fig, height=420, hovermode="closest")


def comparison(exp, limit=None):
    """兩圖共用情境顏色。T2 預設聚焦前 4 h，可雙擊放大至完整時間軸。"""
    fig = _grid(1, 2, exp.axes, horizontal_spacing=0.105)
    for (name, t, left, right), color, dash in zip(
        exp.curves, [ALARM, "#144fa7", "#25282b"], ["solid", "dash", "dot"]
    ):
        for col, y in enumerate((left, right), 1):
            fig.add_scatter(x=t, y=y, name=name, legendgroup=name, showlegend=col == 1,
                            mode="lines", line=dict(width=2.6, color=color, dash=dash, simplify=False),
                            hovertemplate=name + " · %{x:.5f} h<br>" + exp.axes[col-1] + " %{y:.2f}<extra></extra>",
                            row=1, col=col)
    if limit is not None:
        fig.add_hline(y=limit, row=1, col=2, line_dash="dash", line_color=MUTED,
                      annotation_text=f"上限 {limit:g} K")
    else:
        fig.update_xaxes(range=[0, 4])
        for x in (2, 3.5):
            fig.add_vline(x=x, line_dash="dot", line_color=FAINT, line_width=1)
    fig.update_xaxes(_axis("時間 (h)"))
    fig.update_yaxes(_axis(""))
    _layout(fig, height=380, hovermode="closest")
    return fig
