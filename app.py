"""互動介面：python app.py，然後開 http://127.0.0.1:8050

介面用 Dash + dash-mantine-components（Mantine 元件）+ Plotly；
計算在 app_views.py（呼叫 runaway/ 套件），圖在 app_figures.py，樣式在 assets/app.css。
"""

import json
import errno
import math
import socket

import dash_mantine_components as dmc
from dash import ALL, MATCH, Dash, Input, Output, State, callback, clientside_callback, ctx, dcc, html, no_update
from dash.exceptions import PreventUpdate

import experiments
import app_figures as figs
import app_views as views
from runaway._checks import finite_number

FONT = figs.FONT
STEEL = ["#F0F3F6", "#DDE3EA", "#C2CDD8", "#9DB0C3", "#7C93AA", "#5C7891", "#476683", "#2C4A66", "#1C3249", "#101F30"]
THEME = {
    "fontFamily": FONT,
    "headings": {"fontFamily": FONT, "fontWeight": "600"},
    "colors": {"steel": STEEL},
    "primaryColor": "steel",
    "primaryShade": 7,
    "defaultRadius": "xs",
    "black": figs.INK,
}

# ---------------------------------------------------------------- 控制元件
# 滑桿 id = {"type": "ps", "name": 頁-參數}；旁邊的數值顯示 id = {"type": "pv", ...}，由 clientside callback 更新。


def S(name):
    return {"type": "ps", "name": name}


def tex(s):
    """含 $…$ 的文字交給 MathJax（assets/tex.js）排版成 LaTeX；不含數學的文字原樣回傳。

    key 跟著文字變：內容一改 React 就換一個新節點，MathJax 才會重新排版，
    不會去更新已被 MathJax 取代掉的舊文字節點。
    """
    if not isinstance(s, str) or "$" not in s:
        return s
    return html.Span(s, className="tex", key=s)


def _ctl_head(name, label, unit):
    return html.Div(className="ctl-head", children=[
        html.Label(tex(label), className="ctl-label"),
        html.Span(className="ctl-read", children=[
            html.Span(id={"type": "pv", "name": name}, className="ctl-val"),
            html.Span(tex(unit), className="ctl-unit") if unit else None,
        ]),
    ])


def slider(name, label, unit, lo, hi, value, step):
    return html.Div(className="ctl", children=[
        _ctl_head(name, label, unit),
        dmc.Slider(id=S(name), min=lo, max=hi, step=step, value=value, label=None, size="sm",
                   thumbSize=14, updatemode="mouseup", color="steel", thumbLabel=label.replace("$", "")),
    ])


def range_slider(name, label, unit, lo, hi, value, step):
    return html.Div(className="ctl", children=[
        _ctl_head(name, label, unit),
        dmc.RangeSlider(id=S(name), min=lo, max=hi, step=step, value=list(value), label=None, size="sm",
                        thumbSize=14, minRange=step * 4, updatemode="mouseup", color="steel",
                        thumbFromLabel=label+"下限", thumbToLabel=label+"上限"),
    ])


def number(id_, label, unit, value, step, decimals=None, **kw):
    return dmc.NumberInput(id=id_, label=tex(label), value=value, step=step, decimalScale=decimals,
                           rightSection=html.Span(tex(unit), className="num-unit") if unit else None,
                           rightSectionWidth=(60 if id_.startswith("sb-") else 84) if unit else None, debounce=False, size="sm", hideControls=True,
                           classNames={"root": "num", "label": "ctl-label"}, **kw)


def presets(kind, options):
    return html.Div([html.Button(label, type="button", id={"type": kind, "at": str(value)},
                                 **{"aria-pressed": "false"})
                     for label, value in options], className="presets", role="group",
                    **{"aria-label": "時間快選"})


def group(title, *children):
    return html.Fieldset(className="group", children=[html.Legend(tex(title)), *children])


REACTOR = [  # name, label, unit, lo, hi, default, step
    ("logA", r"頻率因子 $\log_{10}A$", r"$\mathrm{s^{-1}}$", 8.0, 14.0, 11.3, 0.1),
    ("E", r"活化能 $E$", r"$\mathrm{kJ/mol}$", 60.0, 160.0, 100.0, 1.0),
    ("dH", r"反應熱 $-\Delta H$", r"$\mathrm{kJ/mol}$", 20.0, 300.0, 100.0, 5.0),
    ("C0", r"初始濃度 $C_0$", r"$\mathrm{mol/m^3}$", 200.0, 5000.0, 2000.0, 100.0),
    ("rcp", r"體積熱容 $\rho c_p$", r"$\mathrm{MJ/(m^3\,K)}$", 1.0, 4.0, 2.0, 0.1),
    ("UA", r"冷卻能力 $UA/V$", r"$\mathrm{W/(m^3\,K)}$", 0.0, 10000.0, 2000.0, 100.0),
]
REACTOR_DEFAULT = views.batch_reactor(*[row[5] for row in REACTOR])
TC_CRIT_DEFAULT = views.semenov_critical(REACTOR_DEFAULT)[0]


def reactor_controls(p, skip=()):
    """反應器參數面板；skip 內的參數不出現（例如安全邊界頁的 C0 由掃描範圍決定）。"""
    rows = [slider(f"{p}-{n}", lab, u, lo, hi, v, st) for n, lab, u, lo, hi, v, st in REACTOR if n not in skip]
    return [group("反應動力學", *rows[:3]), group("進料與冷卻" if "C0" not in skip else "熱容與冷卻", *rows[3:])]


def reactor_inputs(p, skip=()):
    return [Input(S(f"{p}-{row[0]}"), "value") for row in REACTOR if row[0] not in skip]


# ---------------------------------------------------------------- 版面零件
# 線條圖示由同一組 24 × 24 座標描繪，顏色跟隨控制項狀態。
ICONS = {
    "semenov": "M3 3v18h18 M5 18C15 18 17 12 19 3 M6 19 21 7",
    "batch": "M7 6q5-4 10 0v12q-5 4-10 0z M3 7v10m18-10v10M10 12h4m-2-10v13",
    "stoessel": "M12 2 3 6v5q0 7 9 11 9-4 9-11V6z M8 12l3 3 5-6",
    "map": "M3 4h18v16H3z M9 4v16M15 4v16M3 12h18",
    "t2": "M2 12h5l3-9 4 18 3-9h5",
    "semibatch": "M10 3c-2 4-7 9-7 12a7 7 0 0 0 14 0c0-3-5-8-7-12M7 15q0 3 3 3 M19 3v6m-3-3h6",
    "reset": "M4 10a8 8 0 1 1 .8 7M4 4v6h6",
    "focus": "M4 9V4h5m6 0h5v5m0 6v5h-5M9 20H4v-5",
    "compare": "M3 7h17l-4-4m5 14H4l4 4",
    "params": "M3 6h4m4 0h10M3 18h10m4 0h4M7 4h4v4H7zM13 16h4v4h-4z",
    "alert": "M12 3 1.5 21h21zM12 9v5m0 3v.4",
    "check": "M21 12a9 9 0 1 1-18 0 9 9 0 0 1 18 0M8 12l3 3 5-6",
    "book": "M12 6Q7 3 2 5v14q5-2 10 1 5-3 10-1V5Q17 3 12 6v14",
    "menu": "M3 6h18M3 12h18M3 18h18",
    "info": "M21 12a9 9 0 1 1-18 0 9 9 0 0 1 18 0M12 11v5m0-9v.4",
    "arrow": "M5 12h14m-6-6 6 6-6 6",
    "play": "M6 4v16l13-8z", "pause": "M8 5v14m8-14v14",
    "clock": "M21 12a9 9 0 1 1-18 0 9 9 0 0 1 18 0M12 7v5l4 2",
    "zoom": "M19 10a8 8 0 1 1-16 0 8 8 0 1 1 16 0M17 16l5 5M7 10h8M11 6v8",
    "out": "M19 10a8 8 0 1 1-16 0 8 8 0 1 1 16 0M17 16l5 5M7 10h8",
    "run": "M3 18h18M4 14l5-5 4 3 7-8M14 4h6v6",
    "close": "M5 5l14 14M5 19 19 5",
    "download": "M12 3v12m-5-5 5 5 5-5M4 16v5h16v-5",
}


def icon(name):
    svg = (f"<svg xmlns='http://www.w3.org/2000/svg' viewBox='0 0 24 24' stroke='black' "
           f"stroke-linejoin='round' stroke-linecap='round' stroke-width='1.8' fill='none'>"
           f"<path d='{ICONS[name]}'/></svg>")
    return html.I(className="ico ico-" + name, style={"maskImage": f'url("data:image/svg+xml,{svg}")'},
                  **{"aria-hidden": "true"})


def annunciator(status):
    status = status or views.Status("idle", "尚未計算")
    symbol = {"idle": "info", "normal": "check"}.get(status.tone, "alert")
    return html.Div(className=f"annun annun--{status.tone}", role="status", children=[
        icon(symbol), html.Strong(tex(status.title)), html.Span(tex(status.detail)) if status.detail else None,
    ])


def readout_strip(readouts):
    return html.Dl(className="readouts", children=[
        html.Div(className=f"readout readout--{r.tone}", children=[
            html.Dt(tex(r.label)),
            html.Dd([html.Span(r.value, className="ro-val"),
                     html.Span(tex(r.unit), className="ro-unit") if r.unit else None]),
        ]) for r in readouts
    ])


def graph(fig):
    # mathjax=True 才會讓 Plotly 排版 $…$；window.MathJax 已由 index_string 載入，dcc 不會再載自帶的 MathJax 3。
    return html.Div(dcc.Graph(figure=fig, config=figs.CONFIG, mathjax=True, className="graph"),
                    className="chart")


def data_table(columns, rows):
    return html.Div(html.Table([
        html.Thead(html.Tr([html.Th(x, scope="col") for x in columns])),
        html.Tbody([html.Tr([html.Td(x, **{"data-label": label}) for label, x in zip(columns, row)])
                    for row in rows])
    ]), className="scroll-table")


def probe(data, readouts, figures):
    times = data["time"]
    events = [html.Button(label, type="button", title=f"{t:.7f} h", **{"data-time": str(t)})
              for label, t in data["events"].items() if t <= times[-1]]
    payload = json.dumps({k: v for k, v in data.items() if k != "events"}, allow_nan=False)
    tabs, readings = [], []
    for i, (name, values) in enumerate(data["channels"].items()):
        label, unit = name.rsplit(" (", 1)
        tabs.append(html.Button(label, type="button", **{"data-channel": i,
                                "aria-pressed": str(i == data["initial"]).lower()}))
        readings.append(html.Div([html.Dt(label), html.Dd([html.B(f"{values[0]:.3f}"), unit[:-1]])]))
    return html.Div(className="probe", key=str(hash(payload)), **{"data-series": payload}, children=[
        html.Div(className="instrument", children=[
            html.Div(className="trend", children=[
                readout_strip(readouts),
                html.Div(className="plot-head", children=[
                    html.Div(tabs, className="tabs", role="group", **{"aria-label": "趨勢曲線"}),
                    html.Button([icon("zoom"), icon("out"), html.Span("末段放大")], className="zoom", type="button", **{"aria-pressed": "false"}),
                ]),
                html.Div(className="trace", role="img", **{"aria-label": "時間趨勢，拖曳或使用下方時間游標讀取模擬值"}),
                html.Div(className="transport", children=[
                    html.Button([icon("play"), icon("pause")], className="play", title="播放模擬",
                                **{"aria-label": "播放模擬", "aria-pressed": "false"}, type="button"),
                    html.Label(["時間游標", dcc.Input(type="range", min=0, max=times[-1], step="any",
                                                     value=0, className="scrub")], className="timeline"),
                    html.Output(f"{times[0]:.3f} h", className="now"),
                ]),
                html.Div([icon("clock"), "跳至事件", *events], className="probe-head"),
            ]),
            html.Aside(className="monitor", children=[
                html.H3(["反應器狀態", html.Small(className="phase")]),
                html.Div([html.Img(src="/assets/reactor.svg", alt="攪拌式反應器剖面示意圖")], className="scene"),
                html.Dl([html.Div([html.Dt("時間"), html.Dd([html.B("0.0000000"), "h"])]),
                         *readings], className="channels"),
            ]),
        ]),
        html.Details([html.Summary([icon("t2"), "完整趨勢圖", html.Span(data["caption"])]),
                      *[graph(f) for f in figures]], className="full-plots"),
    ])


def render(view):
    """圖表、操作元件與狀態說明共用同一次求解。"""
    if view.error:
        return [html.P(tex(view.error), className="msg msg--alarm")], annunciator(views.Status("alarm", "無法計算"))
    if view.cursor:
        body = [html.Span([tex(view.status.title), tex(view.status.detail)], className="sr-only"),
                probe(view.cursor, view.readouts, view.figures)]
    else:
        body = [html.Div([readout_strip(view.readouts), *[graph(f) for f in view.figures]], className="sheet")]
    if view.columns:
        body.append(data_table(view.columns, view.table))
    if view.notes:
        body.append(html.Div([html.P(tex(n), className="note") for n in view.notes], className="notes"))
    return body, annunciator(view.status)


def page(p, title, question, equation, controls, source=None, extra=None):
    method, path = {
        "s": ("Semenov", "/semenov"), "b": ("Batch", "/batch"),
        "t": ("Stoessel", "/stoessel"), "m": ("Morbidelli–Varma", "/map"),
        "x": ("Fogler 13-6", "/t2"), "sb": ("Semi-batch", "/semibatch"),
    }[p]
    return html.Div(className="page page-" + p, key=p, children=[
        html.Header(className="page-head", children=[
            html.Div([html.H1(title), html.P(question, className="question")]),
            html.Div(className="tools", children=[
                html.Button([icon("params"), "參數"], id="show-params", type="button",
                            **{"aria-expanded": "false", "aria-controls": "controls"}),
                html.A([icon("reset"), "重設"], href=path, title="恢復此頁預設參數"),
                html.Button([icon("focus"), html.Span("專注模式")], id="focus-mode", type="button",
                            **{"aria-pressed": "false"}),
                html.A([icon("compare"), "情境比較"], href="#"+p+"-experiment", className="jump") if extra else None,
            ]),
        ]),
        html.Div(className="page-grid", children=[
            html.Aside(id="controls", className="faceplate", children=[
                html.H2([icon("params"), "模型參數"], className="panel-title"), *controls,
                html.Details([html.Summary([icon("book"), "模型原理與假設"]),
                              html.P(tex(equation), className="equation"),
                              html.P(tex(source), className="source") if source else None], className="theory"),
            ]),
            html.Div(className="workspace", children=[
                html.Div(id=f"{p}-annun", className="annun-slot"),
                html.Section(id=f"{p}-body", className="results", **{"aria-live": "polite"}),
                extra,
            ]),
        ]),
        html.Footer([html.Span("ReactorLab    /    " + method),
                     html.Span("教學模擬，無法用於現場操作或設備設計。")], className="foot"),
    ])


# ---------------------------------------------------------------- 六個頁面
def page_semenov():
    tc = slider("s-Tc", r"冷卻溫度 $T_c$", "K", round(TC_CRIT_DEFAULT - 40, 1), round(TC_CRIT_DEFAULT + 20, 1),
                round((TC_CRIT_DEFAULT - 6) * 2) / 2, 0.5)
    return page(
        "s", "Semenov 臨界分析", "以產熱與移熱曲線的切點，求出臨界冷卻溫度。",
        r"產熱 $Q_g=(-\Delta H)V k_0e^{-E/RT}C^n$ 隨溫度指數上升，移熱 $Q_r=UA(T-T_c)$ 只線性上升；"
        r"兩者相切（$Q_g=Q_r$ 且 $dQ_g/dT=UA$）時的 $T_c$ 就是臨界冷卻溫度。",
        [group("操作點", html.Div(tc, id="s-manual"),
               html.P(["依切點條件求解冷卻溫度。", html.Br(), "取消勾選可手動調整。"], className="exact-hint"),
               dmc.Checkbox(id="s-exact", label="使用精確臨界冷卻溫度", checked=False, size="xs", color="steel")),
         *reactor_controls("s")],
    )


def page_batch():
    tcs = dmc.CheckboxGroup(id="b-Tcs", value=["325", "335", "340", "345"], children=html.Div(
        className="tc-grid", children=[dmc.Checkbox(label=str(t), value=str(t), size="xs", color="steel")
                                       for t in range(300, 371, 5)]))
    return page(
        "b", "批次反應器", "比較不同冷卻溫度下的槽溫、達峰時間與轉化率。",
        r"$\dfrac{dC}{dt}=-kC^n$，$\rho c_p\dfrac{dT}{dt}=(-\Delta H)kC^n-\dfrac{UA}{V}(T-T_c)$，"
        r"起始溫度 $T_0=T_c$，以 SciPy 的 solve_ivp（Radau 法）求解。",
        [group(r"比較的冷卻溫度 $T_c$（K）", tcs, slider("b-hours", "模擬時間", "h", 0.5, 24.0, 5.0, 0.5)),
         *reactor_controls("b")],
    )


def page_stoessel():
    return page(
        "t", "Stoessel 危險度分級", "以最高合成反應溫度判讀分解風險與設備限制。",
        r"$\mathrm{MTSR}=T_p+X_{\mathrm{ac}}\,\Delta T_{\mathrm{ad}}$。本模型以 $\mathrm{MTSR}$、$\mathrm{MTT}$ 與 $T_{D24}$ 的相對位置分為 1 至 5 級。"
        r"$T_{D24}$ 是絕熱下 24 小時才達最大反應速率的溫度。",
        [
            group("目標反應",
                  number("t-Tp", r"製程溫度 $T_p$", "°C", 80.0, 1, 1),
                  number("t-dH", r"反應熱 $-\Delta H$", r"$\mathrm{kJ/kg}$", 217.0, 1, 1),
                  number("t-cp", r"比熱 $c_p$", r"$\mathrm{kJ/(kg\,K)}$", 2.51, 0.01, 2),
                  slider("t-acc", r"累積度 $X_{\mathrm{ac}}$（批次 $=1$）", "", 0.0, 1.0, 1.0, 0.05),
                  number("t-MTT", r"$\mathrm{MTT}$：沸點或設備上限", "°C", 180.4, 1, 1)),
            group("二次分解",
                  number("t-Ed", r"活化能 $E_d$", r"$\mathrm{kJ/mol}$", 80.0, 1, 1),
                  number("t-Tref", r"參考溫度 $T_{\mathrm{ref}}$", "°C", 200.0, 1, 1),
                  number("t-rate", "參考溫度下的自熱速率", r"$\mathrm{K/min}$", 0.5, 0.05, 4)),
        ],
        source=r"反應熱、$c_p$、$\mathrm{MTT}$ 與分解活化能取自 CCPS 對 T2 事故的數據；製程溫度與分解參考速率為示範值。",
    )


def page_map():
    return page(
        "m", "安全操作邊界", "以溫度敏感度峰值找出各初始濃度的臨界冷卻溫度。",
        r"在 $(T_c, C_0)$ 網格上每一格解一次批次 ODE；Morbidelli–Varma 正規化敏感度 "
        r"$s=\dfrac{T_c}{T_{\max}}\dfrac{\partial T_{\max}}{\partial T_c}$ 的極大值即為臨界點。",
        [
            group("掃描範圍",
                  range_slider("m-Tcr", r"冷卻溫度 $T_c$", "K", 280, 420, (315, 360), 1),
                  range_slider("m-C0r", r"初始濃度 $C_0$", r"$\mathrm{mol/m^3}$", 200, 5000, (1000, 3000), 100),
                  dmc.Button("計算安全邊界", id="m-run", leftSection=icon("run"), fullWidth=True, color="steel", mt=6),
                  html.P(tex(r"$46\times 6$ 格，共 276 次模擬，約 10 至 30 秒。"), className="hint")),
            *reactor_controls("m", skip=("C0",)),
        ],
    )


def experiment_panel(prefix, title, subtitle, action):
    return html.Section(id=prefix+"-experiment", className="feed lab", children=[
        html.Div(className="feed-head", children=[
            html.Div([html.H2(title), html.P(subtitle, className="feed-limit")]),
            dmc.Button(action, id=prefix+"-compare", leftSection=icon("compare"), color="steel"),
        ]),
        dcc.Loading(html.Div(id=prefix+"-result", className="feed-body", role="status"),
                    type="dot", color=figs.PROCESS, delay_show=250),
    ])


def download_csv(label, filename, data):
    from urllib.parse import quote

    return html.A([icon("download"), label], download=filename,
                  href="data:text/csv;charset=utf-8," + quote(data))


def experiment_result(exp, filename, limit=None):
    result = [
        html.Div(exp.conclusion, className="finding"),
        data_table(exp.columns, exp.rows),
        graph(figs.comparison(exp, limit)),
        html.Div([html.Span(exp.settings),
                  download_csv("下載曲線 CSV", filename, exp.csv())], className="export"),
    ]
    if exp.trace:
        result.insert(2, html.Div([
            html.Button(label, type="button", **{"data-window": f"{start},{end}",
                        "aria-pressed": str(start == 0 and end == 4).lower()})
            for label, start, end in [("前 4 h", 0, 4), ("3–4 h", 3, 4), ("全程 24 h", 0, 24)]
        ], className="tabs time-window", role="group", **{"aria-label": "兩張圖的觀察時間"}))
        # 缺少任一側的界線時，仍提供試算記錄，但不顯示無法反推的輸入框。
        if len({failed for _, failed in exp.trace}) == 2:
            _, time, temp, _ = exp.curves[0]
            result.insert(2, html.Section([
                dcc.Store(id="x-reference", data=dict(time=time.tolist(), temp=temp.tolist(), trace=exp.trace)),
                html.H3("只知道槽溫，距恢復界線還有多久？"),
                html.Div([
                    number("x-observed", "量測槽溫", "K", 484, 0.1, 3),
                    number("x-error", "讀值誤差", "± K", 0.1, 0.1, 3, min=0),
                    html.Div(id="x-inference", role="status"),
                ], className="inverse-grid"),
                html.P("僅適用於本次完全失冷曲線。以讀值兩端外側的取樣點估時，正值在恢復界線前，"
                       "負值在界線後。區間涵蓋讀值、取樣與二分搜尋的寬度，未計入模型偏差。"
                       "此界線不同於容器破裂時刻，僅供教學。", className="note"),
            ], className="inverse"))
        if exp.heat_balance:
            summary = [html.Span(f"{h:g} h　{rate:+.2f} K/h") for h, _, _, rate in exp.heat_balance]
            result.insert(2, html.Details([
                html.Summary(["恢復瞬間的升降溫速率", *summary]),
                data_table(("恢復時刻", "產熱 (MJ/h)", "移熱 (MJ/h)", "槽溫變化率 (K/h)"),
                           [(f"{h:g} h", f"{qg/1e6:.2f}", f"{qr/1e6:.2f}", f"{rate:+.2f}")
                            for h, qg, qr, rate in exp.heat_balance]),
                html.P("取切換後瞬間，以產熱減移熱，再除以總熱容。正值代表槽溫仍在上升。"
                       "瞬間斜率只說明當下，是否達到停止條件仍要看完整曲線。", className="note"),
            ], className="audit"))
        result.append(html.Details([
            html.Summary(f"查看二分搜尋過程（共 {len(exp.trials)} 次試算）"),
            data_table(("次序", "要求恢復 (h)", "實際終點 (h)", "停止原因"),
                       [(i, str(obs.request_h), f"{obs.end_h:.7f}", obs.cause or "觀察期滿")
                        for i, obs in enumerate(exp.trials, 1)]),
            html.Div([html.Span("若終點早於要求恢復時間，模型已先停止。"),
                      download_csv("下載二分試算 CSV", "T2-search.csv", exp.trials_csv())], className="export"),
        ], className="audit"))
        result.append(html.P("圖中先顯示前 4 h，下載包含完整觀察期。模型以 45 atm 或 600 K 為停止條件。"
                             "小數位用於檢查事件先後與數值收斂，不能用來推定事故現場的應變時間。", className="note"))
    return result


def page_t2():
    return page(
        "x", "T2 事故重建", "T2 Laboratories 的失冷情境，追蹤槽溫、壓力與反應物濃度。",
        r"甲基環戊二烯與鈉的金屬化反應放熱，冷卻失效後升溫觸發溶劑 diglyme 分解產氣；"
        r"追蹤破裂片開啟及容器停止條件。單次模擬最長 4 h，對照實驗最長 24 h。",
        [
            group("冷卻系統",
                  number("x-UA", r"初始冷卻能力 $UA$（0 為失冷）", r"$\mathrm{J/(h\,K)}$", 0, 1e4, 0, min=0,
                         thousandSeparator=","),
                  slider("x-tres", "恢復時間（4 代表不恢復）", "h", 0.0, 4.0, 4.0, 0.05),
                  presets("recovery", [("2 h", 2), ("3.5 h", 3.5), ("不恢復", 4)]),
                  number("x-UAres", r"恢復後的冷卻能力 $UA$", r"$\mathrm{J/(h\,K)}$", 1.0e6, 1e5, 0, min=0, thousandSeparator=",")),
            group("洩壓系統", slider("x-psig", "破裂片設定壓力", "psig", 25, 400, 400, 5)),
        ],
        extra=experiment_panel("x", "冷卻恢復時機比較",
                               "從完全失冷開始，固定恢復後 UA 與破裂片設定。比較不恢復、2 h、3.5 h，再於 0–4 h 搜尋界線。",
                               "比較三種情境並搜尋界線"),
        source="模型：Fogler, Elements of Chemical Reaction Engineering, 5th ed., Example 13-6"
               "（Willey, Fogler & Cutlip, 2011）；破裂片閂鎖與冷卻恢復情境為本專題加入。",
    )


def page_semibatch():
    d = views.SEMIBATCH_DEFAULTS
    feed = html.Section(className="feed", children=[
        html.Div(className="feed-head", children=[
            html.Div([html.H2("最大安全進料速率"), html.P(id="sb-limit", className="feed-limit")]),
            dmc.Button("計算最大安全進料速率", id="sb-run", leftSection=icon("run"), color="steel"),
        ]),
        html.Div(id="sb-feed", className="feed-body", children=html.P(
            tex(r"掃描 1 分鐘到 48 小時的進料時間並求根，找出最大 $\mathrm{MTSR}$ 剛好等於上限的進料時間，約 5 至 10 秒。"),
            className="empty")),
    ])
    return page(
        "sb", "半批次安全進料", "評估進料時間對累積度與失冷溫升的影響。",
        r"$\mathrm{A}$（槽內）$+\ \mathrm{B}$（進料）$\rightarrow\mathrm{P}$，$r=k(T)\,C_AC_B$。"
        r"若在時間 $t$ 冷卻失效並停止進料，已累積的反應物全部絕熱反應："
        r"$\mathrm{MTSR}(t)=T(t)+\dfrac{(-\Delta H)\min(n_A,n_B)}{\rho c_pV(t)}$。",
        [
            group("進料", slider("sb-tf", r"進料時間 $t_f$", "h", views.FEED_STEP_H, views.FEED_MAX_H,
                               d["t_feed_h"], views.FEED_STEP_H),
                  presets("dosing", [("30 min", .5), ("1 h", 1), ("2 h", 2)])),
            group("反應與冷卻",
                  slider("sb-logA", r"頻率因子 $\log_{10}A$", r"$\mathrm{m^3/(mol\,s)}$", 4.0, 9.0, d["logA"], 0.01),
                  slider("sb-E", r"活化能 $E$", r"$\mathrm{kJ/mol}$", 40.0, 120.0, d["E_kJ"], 1.0),
                  slider("sb-dH", r"反應熱 $-\Delta H$", r"$\mathrm{kJ/mol}$", 50.0, 400.0, d["dH_kJ"], 10.0),
                  slider("sb-UA", r"冷卻能力 $UA/V$", r"$\mathrm{W/(m^3\,K)}$", 0.0, 5000.0, d["UA_V"], 100.0)),
            group("物料",
                  html.Div(className="num-pair", children=[
                      number("sb-V0", r"起始液量 $V_0$", r"$\mathrm{m^3}$", d["V0"], 0.1, 2, min=0.1),
                      number("sb-Vf", r"進料體積 $V_f$", r"$\mathrm{m^3}$", d["V_feed"], 0.1, 2, min=0.01)]),
                  html.Div(className="num-pair", children=[
                      number("sb-CA", r"槽內濃度 $C_{A0}$", r"$\mathrm{mol/m^3}$", d["CA0"], 100, 0, min=1),
                      number("sb-CB", r"進料濃度 $C_{Bf}$", r"$\mathrm{mol/m^3}$", d["CBf"], 100, 0, min=1)])),
            group("溫度（K）",
                  html.Div(className="num-pair", children=[
                      number("sb-T0", r"起始 $T_0$", "", d["T0"], 1, 2),
                      number("sb-Tc", r"夾套 $T_c$", "", d["Tc"], 1, 2)]),
                  html.Div(className="num-pair", children=[
                      number("sb-Tfd", r"進料 $T_f$", "", d["T_feed"], 1, 2),
                      number("sb-MTT", r"$\mathrm{MTT}$", "", d["MTT"], 1, 2)]),
                  number("sb-TD24", r"$T_{D24}$", "", d["TD24"], 1, 2)),
        ],
        source="預設值為教學示範參數，不代表特定物系，見 runaway/demo.py。",
        extra=html.Div([experiment_panel("sb", "進料策略比較",
                                "沿用目前的物料、動力學、溫度與冷卻條件，只改變進料時間。", "比較兩種進料策略"), feed]),
    )


PAGES = {
    "/semenov": page_semenov, "/batch": page_batch, "/stoessel": page_stoessel,
    "/map": page_map, "/t2": page_t2, "/semibatch": page_semibatch,
}
NAV = [
    ("機制", [("/semenov", "Semenov 臨界分析"), ("/batch", "批次反應器")]),
    ("評估", [("/stoessel", "Stoessel 危險度分級"), ("/map", "安全操作邊界")]),
    ("應用", [("/t2", "T2 事故重建"), ("/semibatch", "半批次安全進料")]),
]
NAV_HREFS = [href for _, links in NAV for href, _ in links]


def navbar():
    labels = ["臨界分析", "批次反應", "危險分級", "操作邊界", "T2 事故", "半批次進料"]
    items = [dmc.NavLink(id={"type": "nav", "href": href}, label=label, href=href, refresh=False,
                         leftSection=icon(href[1:]), className="nav-link")
             for href, label in zip(NAV_HREFS, labels)]
    return html.Header(className="bar", children=[
        html.Div(className="bar-inner", children=[
            html.A([html.Img(src="/assets/mark.svg", alt=""), "ReactorLab"], className="brand",
                   title="反應器熱失控安全評估", href="/"),
            html.Button([icon("menu"), icon("close")], id="burger", type="button", **{"aria-label": "分析選單",
                        "aria-controls": "nav", "aria-expanded": "false"}),
            html.Nav(items, id="nav", **{"aria-label": "分析模型"}),
            html.Button([icon("info"), "操作說明"], className="guide", type="button"),
        ]),
        html.Dialog([html.Div([html.H2("反應器熱失控安全評估"),
                               html.Button(icon("close"), type="button", **{"aria-label": "關閉說明"})]),
                     html.P("從上方選擇分析模型。調整參數後，曲線和讀值會一起更新。操作邊界需另按計算。"),
                     html.H3("查看模型"), html.P("打開參數底部的「模型原理與假設」查閱公式。窄螢幕請先點「參數」。"),
                     html.H3("讀取動態曲線"),
                     html.P("在 T2 或半批次頁拖曳曲線、按播放，或用方向鍵移動時間游標。事件按鈕會跳到對應的積分點。"
                            "設備剖面為示意，右側讀值取自模擬。"),
                     html.H3("重現實驗"),
                     html.P("選「情境比較」前往對照實驗，執行後可下載 CSV。重設會清除此頁的設定與試算結果。"),
                     html.P("本工具採用教學模型，請勿用來決定現場應變時間或設備設計。", className="note")]),
    ])


# assets/mathjax/ 是本地附帶的 MathJax 4（Termes 字型，與 Times New Roman 同系），由下方 index_string 手動載入，
# 不讓 Dash 自動把整個資料夾的 .js 塞進頁面。
app = Dash(__name__, title="反應器熱失控安全評估", suppress_callback_exceptions=True, update_title=None,
           assets_path_ignore=["mathjax"])
app.index_string = """<!DOCTYPE html>
<html lang="zh-Hant">
<head>
{%metas%}
<title>{%title%}</title>
<link rel="icon" type="image/svg+xml" href="/assets/mark.svg">
<script>
window.MathJax = {
  loader: {paths: {'mathjax-termes': '/assets/mathjax/termes'}},
  // mathStyle: 'upright'：數學式的英文與希臘字母一律用直立體，不用斜體
  tex: {inlineMath: {'[+]': [['$', '$']]}, mathStyle: 'upright'},
  output: {font: 'mathjax-termes', mtextInheritFont: true},
  // MathJax 4 的選單設定會覆寫 enableEnrichment／enableSpeech，所以兩處都關掉，
  // 否則它會去載入本地沒附帶的 sre/speech-worker.js（404）。
  options: {enableMenu: false, enableEnrichment: false, enableSpeech: false,
            enableBraille: false, enableExplorer: false,
            menuOptions: {settings: {enrich: false, speech: false, braille: false, collapsible: false}}},
  startup: {typeset: false}
};
</script>
<script src="/assets/mathjax/tex-svg-nofont.js"></script>
{%css%}
</head>
<body>
{%app_entry%}
<footer>{%config%}{%scripts%}{%renderer%}</footer>
</body>
</html>"""

app.layout = dmc.MantineProvider(theme=THEME, forceColorScheme="light", children=[
    dcc.Location(id="url"),
    navbar(),
    html.Main(id="page"),
])

# ---------------------------------------------------------------- 外殼與導覽
clientside_callback(
    """function(v, step) {
        if (v === null || v === undefined) { return ""; }
        const s = String(step);
        const d = s.includes(".") ? s.split(".")[1].length : 0;
        const f = x => {
            const label = Number(x).toFixed(d);
            // 預設的 log10(3 000 000) 落在兩個刻度之間，避免和手調 6.48 混淆。
            return Math.abs(Number(label) - x) > 1e-9 ? "≈" + Number(x).toFixed(4) : label;
        };
        return Array.isArray(v) ? f(v[0]) + " 至 " + f(v[1]) : f(v);
    }""",
    Output({"type": "pv", "name": MATCH}, "children"),
    Input({"type": "ps", "name": MATCH}, "value"),
    State({"type": "ps", "name": MATCH}, "step"),
)


@callback(Output("page", "children"), Output({"type": "nav", "href": ALL}, "active"), Input("url", "pathname"))
def route(path):
    path = path if path in PAGES else "/semenov"
    return PAGES[path](), [href == path for href in NAV_HREFS]


# 時間快選只改本頁的時間，滑桿仍可微調。所有讀值共用原本的 callback。
for kind, name in (("recovery", "x-tres"), ("dosing", "sb-tf")):
    clientside_callback(
        """function(clicks) {
            const button = dash_clientside.callback_context.triggered_id;
            return button ? Number(button.at) : dash_clientside.no_update;
        }""",
        Output(S(name), "value"), Input({"type": kind, "at": ALL}, "n_clicks"),
        prevent_initial_call=True,
    )


    clientside_callback(
        """function(value, buttons) {
            return buttons.map(b => String(Number(b.at) === value));
        }""",
        Output({"type": kind, "at": ALL}, "aria-pressed"),
        Input(S(name), "value"), State({"type": kind, "at": ALL}, "id"),
    )


# ---------------------------------------------------------------- 計算 callbacks
MODEL_ERRORS = (ValueError, RuntimeError, ArithmeticError)
CALC_ERROR = "這組條件無法完成計算。請檢查數值、單位與範圍，再重新試算。"


def failed_view(detail=CALC_ERROR):
    return render(views.View(error=detail))


def valid_reactor(params):
    return len(params) == len(REACTOR) and all(
        finite_number(value) and row[3] <= value <= row[4]
        for value, row in zip(params, REACTOR)
    )


def valid_interval(bounds):
    return (isinstance(bounds, (list, tuple)) and len(bounds) == 2
            and all(finite_number(x) for x in bounds) and 0 < bounds[0] < bounds[1])


@callback(Output(S("s-Tc"), "min"), Output(S("s-Tc"), "max"), Output(S("s-Tc"), "value"),
          *reactor_inputs("s"), prevent_initial_call=True)
def semenov_range(*params):
    if not valid_reactor(params):
        return no_update, no_update, no_update
    crit = views.semenov_critical(views.batch_reactor(*params))
    if crit is None:
        return no_update, no_update, no_update
    Tc = crit[0]
    return round(Tc - 40, 1), round(Tc + 20, 1), round((Tc - 6) * 2) / 2


@callback(Output("s-body", "children"), Output("s-annun", "children"), Output("s-manual", "hidden"),
          Input(S("s-Tc"), "value"), Input("s-exact", "checked"), *reactor_inputs("s"))
def semenov_action(Tc, exact, *params):
    body, status = semenov_view(Tc, *params, exact=exact)
    return body, status, exact


def semenov_view(Tc, *params, exact=False):
    if not finite_number(Tc) or Tc <= 0 or not valid_reactor(params):
        return failed_view("請檢查冷卻溫度與反應參數。")
    try:
        reactor = views.batch_reactor(*params)
        if exact and (critical := views.semenov_critical(reactor)):
            Tc = critical[0]
        return render(views.semenov(reactor, Tc))
    except MODEL_ERRORS:
        return failed_view()


@callback(Output("b-body", "children"), Output("b-annun", "children"),
          Input("b-Tcs", "value"), Input(S("b-hours"), "value"), *reactor_inputs("b"))
def batch_view(Tcs, hours, *params):
    if not valid_reactor(params) or not finite_number(hours) or not 0 < hours <= 24:
        return failed_view("請檢查反應參數與模擬時間。")
    try:
        return render(views.batch(views.batch_reactor(*params), Tcs or [], hours))
    except MODEL_ERRORS:
        return failed_view()


@callback(Output("t-body", "children"), Output("t-annun", "children"),
          *[Input(i, "value") for i in ("t-Tp", "t-dH", "t-cp")], Input(S("t-acc"), "value"),
          *[Input(i, "value") for i in ("t-MTT", "t-Ed", "t-Tref", "t-rate")])
def stoessel_view(Tp, dH, cp, acc, MTT, Ed, Tref, rate):
    if not all(finite_number(v) for v in (Tp, dH, cp, acc, MTT, Ed, Tref, rate)):
        return failed_view("請填妥所有數值。")
    if min(cp, rate, Ed, dH) <= 0 or min(Tp, Tref, MTT) <= -273.15:
        return failed_view("比熱、放熱量、活化能、自熱速率及絕對溫度必須為正。")
    if not 0 <= acc <= 1:
        return failed_view("累積度須介於 0 與 1。")
    try:
        return render(views.stoessel(Tp, dH, cp, acc, MTT, Ed, Tref, rate))
    except MODEL_ERRORS:
        return failed_view()


# 同一輸出只交給一個 callback。參數變動時，較早送出的掃描不可再蓋回預覽。
@callback(Output("m-body", "children"), Output("m-annun", "children"), Input("m-run", "n_clicks"),
          Input(S("m-Tcr"), "value"), Input(S("m-C0r"), "value"), *reactor_inputs("m", skip=("C0",)),
          running=[(Output("m-run", "loading"), True, False)])
def map_action(n, *params):
    if ctx.triggered_id == "m-run" and n:
        return map_view(n, *params)
    return map_idle(None, *params)


def map_idle(_id, temperatures, concentrations, *_):
    if not valid_interval(temperatures) or not valid_interval(concentrations):
        return failed_view("請指定遞增的溫度與濃度範圍。")
    grid = html.Div([
        html.Div([html.Span(f"{(concentrations[0] + i * (concentrations[1] - concentrations[0]) / 5):.0f}"),
                  html.Div(className="scan-row")]) for i in range(5, -1, -1)
    ], className="scan-grid")
    return [html.Div([
        html.H2("掃描範圍預覽"),
        html.P("每個點代表一組初始條件。計算後會顯示最高溫升與臨界邊界。"),
        html.H3("初始濃度 (mol/m³)"), grid,
        html.Div([html.Span(str(temperatures[0])), "冷卻溫度 (K)", html.Span(str(temperatures[1]))],
                 className="scan-axis"),
        html.Button("開啟參數", id="open-map", type="button"),
    ], className="empty map-idle")], annunciator(views.Status("idle", "等待計算", "46 個溫度 × 6 組濃度，共 276 次模擬。"))


def map_view(_n, Tc_range, C0_range, logA, E, dH, rcp, UA):
    if not valid_interval(Tc_range) or not valid_interval(C0_range):
        return failed_view("請指定遞增的溫度與濃度範圍。")
    params = (logA, E, dH, C0_range[0], rcp, UA)
    if not valid_reactor(params):
        return failed_view("請檢查反應條件與初始濃度。")
    try:
        v = views.safety_map(views.batch_reactor(*params), Tc_range, C0_range)
    except MODEL_ERRORS:
        return failed_view("掃描未完成，請檢查反應參數與範圍。")
    heat, sens = (graph(f) for f in v.figures)
    head = dmc.TableThead(dmc.TableTr([dmc.TableTh("C₀ (mol/m³)"),
                                       dmc.TableTh("臨界 Tc (K)")]))
    rows = dmc.TableTbody([dmc.TableTr([dmc.TableTd(str(c)) for c in row]) for row in v.table])
    table = dmc.Table([head, rows], className="bd-table", highlightOnHover=True)
    body = [html.Div(readout_strip(v.readouts), className="sheet"),
            html.Div(className="map-row", children=[heat, html.Div(table, className="bd-wrap")]),
            sens,
            html.P(tex(r"色階表示最高溫升。紅線連接各濃度的敏感度峰值。若峰值落在端點，請擴大掃描區間。"),
                   className="note")]
    return body, annunciator(v.status)


@callback(Output("x-body", "children"), Output("x-annun", "children"),
          Input("x-UA", "value"), Input(S("x-psig"), "value"), Input(S("x-tres"), "value"), Input("x-UAres", "value"))
def t2_view(UA, psig, tres, UAres):
    if not all(finite_number(v) and v >= 0 for v in (UA, UAres)):
        return failed_view("兩項冷卻能力均須填入非負數。")
    if not finite_number(psig) or not 25 <= psig <= 400 or not finite_number(tres) or not 0 <= tres <= 4:
        return failed_view("請檢查破裂片設定（25 至 400 psig）與恢復時間（0 至 4 h）。")
    try:
        return render(views.t2(float(UA), psig, tres, float(UAres)))
    except MODEL_ERRORS:
        return failed_view()


SB_SLIDERS = ["sb-logA", "sb-E", "sb-dH", "sb-UA"]
SB_NUMS = ["sb-V0", "sb-CA", "sb-Vf", "sb-CB", "sb-T0", "sb-Tc", "sb-Tfd"]


def valid_feed(args):
    return (len(args) == 13 and all(finite_number(v) for v in args)
            and 4 <= args[0] <= 9 and 40 <= args[1] <= 120 and 50 <= args[2] <= 400
            and 0 <= args[3] <= 5000 and all(v > 0 for v in args[4:]))


def _sb_args():
    return [Input(S(n), "value") for n in SB_SLIDERS] + [
        Input(n, "value") for n in [*SB_NUMS, "sb-MTT", "sb-TD24"]
    ]


@callback(Output("sb-body", "children"), Output("sb-annun", "children"), Output("sb-limit", "children"),
          Input(S("sb-tf"), "value"), *_sb_args())
def semibatch_view(tf, *args):
    if not valid_feed(args) or not finite_number(tf) or not views.FEED_STEP_H <= tf <= views.FEED_MAX_H:
        return (*failed_view("請檢查進料時間、物料與溫度。液量、濃度及絕對溫度須為正。"), "")
    *rp, MTT, TD24 = args
    try:
        body, annun = render(views.semibatch(views.semibatch_reactor(*rp), MTT, TD24, tf))
    except MODEL_ERRORS:
        return (*failed_view(), "")
    return body, annun, tex(rf"溫度上限取 $\min(\mathrm{{MTT}},\,T_{{D24}}) = {min(MTT, TD24):.2f}\ \mathrm{{K}}$")


@callback(Output("sb-feed", "children"), Input("sb-run", "n_clicks"), *_sb_args(),
          running=[(Output("sb-run", "loading"), True, False)], prevent_initial_call=True)
def feed_action(n, *args):
    if ctx.triggered_id == "sb-run" and n:
        return feed_view(n, *args)
    return html.P("參數已變更，請重新計算流率。", className="empty")


def feed_view(_n, *args):
    if not valid_feed(args):
        return "請先填妥正值的物料與溫度。"
    *rp, MTT, TD24 = args
    try:
        reactor = views.semibatch_reactor(*rp)
        v = views.feed_rate(reactor, MTT, TD24)
    except MODEL_ERRORS:
        return html.P(CALC_ERROR, className="msg msg--alarm")
    s = v.status
    verdict = html.Div(className=f"verdict verdict--{s.tone}",
                       children=[html.Strong(tex(s.title)), html.Span(tex(s.detail))])
    how = html.Ul(className="how", children=[
        html.Li("橫軸是進料時間（對數），越左代表進料越快。"),
        html.Li(tex(r"深藍線：冷卻在最糟時刻失效時的最大 $\mathrm{MTSR}$；灰線：正常冷卻下的最高溫度。")),
        html.Li(tex(r"紅叉標出 $\mathrm{MTSR}$ 超限的取樣點。若求得交點，以菱形標出。取樣間仍可能有未偵測的區間。")),
    ])
    results = [verdict]
    if v.feed_checks:
        results.extend([
            data_table(v.columns, v.table),
            html.Div([html.Span(f"以 {min(MTT, TD24):.2f} K 減去各次峰值。負值代表超限，判讀採用未取整的溫度。"),
                      download_csv("下載代回 CSV", "feed-checks.csv",
                                   experiments.feed_checks_csv(reactor, v.feed_checks, MTT, TD24))],
                     className="export"),
        ])
    results.append(html.Div(className="feed-row", children=[graph(v.figures[0]), how]))
    return results


@callback(Output("x-inference", "children"), Input("x-reference", "data"),
          Input("x-observed", "value"), Input("x-error", "value"))
def inverse_view(ref, observed, error):
    if not finite_number(observed) or not finite_number(error):
        return html.Span("請填入槽溫和讀值誤差。", className="note")
    try:
        est = experiments.infer_time(ref["time"], ref["temp"], ref["trace"], float(observed), float(error))
    except ValueError as exc:
        return html.Span(str(exc), className="inverse-alert")
    except (KeyError, TypeError, ArithmeticError):
        return html.Span("本次基準曲線不完整，請重新比較。", className="inverse-alert")
    # 向外取整，避免顯示比原始區間更窄。
    t0 = math.floor(est.earliest_h*10000)/10000
    t1 = math.ceil(est.latest_h*10000)/10000
    low = math.floor(est.margin_low_min*100)/100
    high = math.ceil(est.margin_high_min*100)/100
    return [html.Strong(f"{est.position}　{low:+.2f} 至 {high:+.2f} min",
                        className="inverse-ok" if est.margin_low_min > 0 else "inverse-alert"),
            html.Span(f"推估已失冷 {t0:.4f} 至 {t1:.4f} h", className="note")]


@callback(Output("x-result", "children"), Input("x-compare", "n_clicks"),
          Input("x-UAres", "value"), Input(S("x-psig"), "value"),
          running=[(Output("x-compare", "loading"), True, False)], prevent_initial_call=True)
def compare_recovery(n, ua, psig):
    if ctx.triggered_id != "x-compare":
        return "參數已變更，請重新比較。"
    if not finite_number(ua) or ua < 0 or not finite_number(psig) or not 25 <= psig <= 400:
        return "請檢查恢復後的 UA 與破裂片設定壓力。"
    try:
        return experiment_result(experiments.recovery(float(ua), psig), "T2.csv")
    except MODEL_ERRORS:
        return html.P(CALC_ERROR, className="msg msg--alarm")


@callback(Output("sb-result", "children"), Input("sb-compare", "n_clicks"), *_sb_args(),
          running=[(Output("sb-compare", "loading"), True, False)], prevent_initial_call=True)
def compare_dosing(n, *args):
    if ctx.triggered_id != "sb-compare":
        return "參數已變更，請重新比較。"
    if not valid_feed(args):
        return "請填妥正值的物料、絕對溫度與限制。"
    *rp, mtt, td24 = args
    try:
        return experiment_result(experiments.dosing(views.semibatch_reactor(*rp), mtt, td24),
                                 "feed.csv", min(mtt, td24))
    except MODEL_ERRORS:
        return html.P(CALC_ERROR, className="msg msg--alarm")


def local_server(port=8050):
    """只在本機提供服務，預設埠已使用時由作業系統分配空埠。"""
    from werkzeug.serving import make_server

    host = "127.0.0.1"
    with socket.socket() as probe:
        if hasattr(socket, "SO_EXCLUSIVEADDRUSE"):
            probe.setsockopt(socket.SOL_SOCKET, socket.SO_EXCLUSIVEADDRUSE, 1)
        try:
            probe.bind((host, port))
        except OSError as exc:
            if exc.errno not in (errno.EADDRINUSE, errno.EACCES):
                raise
            port = 0
    return make_server(host, port, app.server, threaded=True)


if __name__ == "__main__":
    with local_server() as server:
        print(f"ReactorLab   http://127.0.0.1:{server.server_port}/t2", flush=True)
        print("Press Ctrl+C to stop.", flush=True)
        server.serve_forever()
