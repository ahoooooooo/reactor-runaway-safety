"""半批次模組：以守恆關係與兩個解析極限驗證。"""

import numpy as np
import pytest

from runaway.demo import DEMO_SEMIBATCH, DEMO_SEMIBATCH_MTT
from runaway.kinetics import Arrhenius
from runaway.semibatch import max_safe_feed_rate, mtsr_max_vs_feed_time, simulate_semibatch

H = 3600.0


def test_mass_balance():
    """消耗的 A 等於消耗的 B：n_A0 − n_A = （已進料 B）− n_B。"""
    r = DEMO_SEMIBATCH
    res = simulate_semibatch(r, 2 * H)
    fed = r.CBf * (res.V - r.V0)
    assert np.allclose(r.n_A0 - res.nA, fed - res.nB, rtol=0, atol=1e-6 * r.n_A0)


def test_adiabatic_energy_invariant():
    """絕熱且進料溫度等於起始溫度時，ρc_p·V·(T − T0) = (−ΔH)·n_P 對任何時間成立。"""
    r = DEMO_SEMIBATCH.with_(UA_V=0.0, T_feed=DEMO_SEMIBATCH.T0)
    res = simulate_semibatch(r, 1 * H)
    lhs = r.rho_cp * res.V * (res.T - r.T0)
    rhs = -r.dH * (r.n_A0 - res.nA)
    assert np.allclose(lhs, rhs, rtol=1e-5, atol=1e-6 * abs(rhs).max())


def test_batch_limit():
    """進料極快（1 s）時尚未反應就全部加入，MTSR 應等於批次值 T_mix + ΔT_ad。"""
    r = DEMO_SEMIBATCH
    res = simulate_semibatch(r, 1.0)
    assert res.MTSR_max == pytest.approx(r.batch_MTSR, abs=0.01 * r.dT_ad)
    assert res.X_ac_max == pytest.approx(1.0, abs=0.01)


def test_fast_reaction_limit():
    """反應極快時進料即被消耗，不會累積：X_ac → 0，MTSR → 操作溫度。"""
    r = DEMO_SEMIBATCH.with_(kinetics=Arrhenius(A=3.0e10, E=80_000.0))
    res = simulate_semibatch(r, 4 * H)
    assert res.X_ac_max < 0.01
    assert res.MTSR_max - res.T_max < 0.01 * r.dT_ad


def test_max_safe_feed_rate():
    """回傳的最短進料時間使 max MTSR 恰等於上限；再快 10% 就超過上限。"""
    r, T_lim = DEMO_SEMIBATCH, DEMO_SEMIBATCH_MTT
    fs = max_safe_feed_rate(r, T_lim)
    assert fs.feasible
    assert fs.MTSR_max == pytest.approx(T_lim, abs=0.05)
    assert simulate_semibatch(r, 0.9 * fs.t_feed_min).MTSR_max > T_lim
    slower = mtsr_max_vs_feed_time(r, fs.t_feed_min * np.array([1.5, 3.0, 10.0]))
    assert np.all(slower[:, 1] < T_lim)
