"""README §4 的示範情境。數值改變時，測試會提醒同步核對文件。"""

import pytest

from runaway import t2
from runaway.demo import DEMO_SEMIBATCH, DEMO_SEMIBATCH_MTT, DEMO_SEMIBATCH_TD24
from runaway.semibatch import simulate_semibatch
from runaway.stoessel import assess, mtsr, self_heat_rate, td24

C2K = 273.15


def test_stoessel_tab_defaults_class5_and_lower_Tp_class2():
    """介面 ③ 的預設值（CCPS T2 案例）為 Class 5；製程溫度由 80 °C 降到 30 °C 後成為 Class 2。"""
    dT_ad = 217.0 / 2.51  # 反應熱 217 kJ/kg ÷ c_p 2.51 kJ/(kg·K)
    rate_fn = lambda T: self_heat_rate(T, 200.0 + C2K, 0.5, 80e3)
    T24 = td24(rate_fn, 80e3, 250.0, 900.0, time_unit_s=60.0)
    MTT = 180.4 + C2K
    hot = assess(80.0 + C2K, mtsr(80.0 + C2K, dT_ad), MTT, T24)
    cold = assess(30.0 + C2K, mtsr(30.0 + C2K, dT_ad), MTT, T24)
    assert T24 - C2K == pytest.approx(126.0, abs=0.1)
    assert hot.MTSR - C2K == pytest.approx(166.5, abs=0.1)
    assert (hot.criticality, cold.criticality) == (5, 2)


def test_t2_cooling_restored_at_2h_survives_but_3p5h_ruptures():
    """冷卻失效後以 UA = 1e6 J/(h·K) 恢復：第 2 h 恢復可避免破裂，第 3.5 h 恢復則仍破裂。"""
    p = t2.T2Params()
    early = t2.simulate_t2(p.with_(t_restore=2.0, UA_restore=1e6))
    late = t2.simulate_t2(p.with_(t_restore=3.5, UA_restore=1e6))
    assert not early.exploded
    assert late.exploded


@pytest.mark.parametrize("t_feed_h, MTSR_max, cls", [(2.0, 365.4, 1), (0.5, 407.7, 4)])
def test_semibatch_feed_time_changes_class(t_feed_h, MTSR_max, cls):
    """介面 ⑥：進料 2 h 為 Class 1；縮短到 0.5 h 時累積增加，MTSR 超過 TD24 而成為 Class 4。"""
    r = DEMO_SEMIBATCH
    res = simulate_semibatch(r, t_feed_h * 3600.0)
    assert res.MTSR_max == pytest.approx(MTSR_max, abs=0.1)
    assert assess(r.T0, res.MTSR_max, DEMO_SEMIBATCH_MTT, DEMO_SEMIBATCH_TD24).criticality == cls
