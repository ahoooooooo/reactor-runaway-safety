"""介面測試：用每頁版面上的預設值直接呼叫 Dash callbacks，檢查六頁、兩個計算按鈕與 T2 冷卻情境。"""

import json
from collections import Counter

import pytest

app = pytest.importorskip("app")


def walk(node):
    """依序走訪 Dash 元件樹中的所有元件與字串。"""
    yield node
    children = getattr(node, "children", None)
    if isinstance(node, (list, tuple)):
        children = node
    if children is None or isinstance(children, (str, int, float)):
        if isinstance(children, str):
            yield children
        return
    for child in children if isinstance(children, (list, tuple)) else [children]:
        yield from walk(child)


def text(*nodes):
    out = []
    for n in nodes:
        for x in walk(n):
            if isinstance(x, str):
                out.append(x)
            for prop in ("label", "title"):
                v = getattr(x, prop, None)
                if isinstance(v, str):
                    out.append(v)
    return " ".join(out)


def defaults(path):
    """回傳 {id 名稱: 預設值}；滑桿的 id 是 {"type": "ps", "name": ...}。"""
    values = {}
    for c in walk(app.PAGES[path]()):
        cid = getattr(c, "id", None)
        if cid is None or not hasattr(c, "value"):
            continue
        values[cid["name"] if isinstance(cid, dict) else cid] = c.value
    return values


def reactor(d, p):
    return [d[f"{p}-{row[0]}"] for row in app.REACTOR]


def test_every_page_routes_and_ids_are_unique():
    for path in app.PAGES:
        page, active = app.route(path)
        assert active.count(True) == 1 and active[app.NAV_HREFS.index(path)]
        ids = [str(getattr(c, "id")) for c in walk(page) if getattr(c, "id", None) is not None]
        assert not [i for i, n in Counter(ids).items() if n > 1], path
    _, active = app.route("/")
    assert active[0]  # 根路徑落到 Semenov


def test_semenov_and_batch():
    d = defaults("/semenov")
    body, annun = app.semenov_view(d["s-Tc"], *reactor(d, "s"))
    assert "331.42" in text(body)  # 拉桿 log10 A = 11.3（示範 A = 2e11 時為 331.40 K）
    assert "穩定" in text(annun)
    d = defaults("/batch")
    body, annun = app.batch_view(d["b-Tcs"], d["b-hours"], *reactor(d, "b"))
    assert "3 個溫度超過 Semenov 臨界值" in text(annun)


def test_stoessel():
    d = defaults("/stoessel")
    args = [d[k] for k in ("t-Tp", "t-dH", "t-cp", "t-acc", "t-MTT", "t-Ed", "t-Tref", "t-rate")]
    body, annun = app.stoessel_view(*args)
    assert "Class 5" in text(annun)


def _sb_args(d):
    keys = app.SB_SLIDERS + app.SB_NUMS + ["sb-MTT", "sb-TD24"]
    return [d[k] for k in keys]


def test_semibatch_and_feed_rate():
    d = defaults("/semibatch")
    body, annun, limit = app.semibatch_view(d["sb-tf"], *_sb_args(d))
    assert "Class 1" in text(body)
    assert "373.15" in text(limit)
    data = next(json.loads(getattr(c, "data-series")) for c in walk(body) if hasattr(c, "data-series"))
    assert list(data["channels"])[data["initial"]] == "MTSR (K)"
    assert data["phase"]["at"] == d["sb-tf"]
    assert data["limits"][data["initial"]][1] == pytest.approx(373.15)
    feed = app.feed_view(1, *_sb_args(d))
    assert "首個可行邊界約 1.133825 h" in text(feed)
    assert "滑桿 1.15 h 代回試算，最大 MTSR 為 372.772 K（未超限）" in text(feed)


def test_safety_map_button():
    d = defaults("/map")
    assert "m-C0" not in d  # C0 只由掃描範圍決定，不另放一支會被忽略的拉桿
    params = [d[f"m-{n}"] for n in ("logA", "E", "dH", "rcp", "UA")]
    body, annun = app.map_view(1, d["m-Tcr"], d["m-C0r"], *params)
    assert any(type(c).__name__ == "Table" for c in walk(body))
    assert "安全邊界已算出" in text(annun)
    preview, status = app.map_idle("m-annun", [300, 345], [800, 2800])
    assert "276" in text(status)
    assert all(x in text(preview) for x in ("300", "345", "800", "2800"))
    assert sum(getattr(c, "className", "") == "scan-row" for c in walk(preview)) == 6


def test_t2_rupture_and_cooling():
    d = defaults("/t2")
    body, annun = app.t2_view(d["x-UA"], d["x-psig"], d["x-tres"], d["x-UAres"])
    assert "反應器破裂" in text(body) and "3.634 h" in text(body)
    body, annun = app.t2_view(100000.0, d["x-psig"], d["x-tres"], d["x-UAres"])
    assert "未破裂" in text(body)
    for at, terminal in [(2, False), (3.5, True), (4, True)]:
        body, _ = app.t2_view(0, 400, at, 1e6)
        data = next(json.loads(getattr(c, "data-series")) for c in walk(body) if hasattr(c, "data-series"))
        assert data["terminal"] is terminal
        assert data["phase"]["switch"] == (at < 4)
        assert data["phase"]["at"] == at
        assert data["phase"]["before"] == "失冷" and data["phase"]["after"] == "冷卻中"
        assert all(len(series) == len(data["time"]) for series in data["channels"].values())
