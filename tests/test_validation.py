"""以解析解、文獻數據與原始模型驗證各模組。"""

import numpy as np
import pytest
from scipy.integrate import odeint

from runaway.batch import simulate
from runaway.demo import CCPS_T2_SCREENING, DEMO_REACTOR, DEMO_SEMENOV
from runaway.semenov import exact_critical_rise
from runaway.stoessel import antoine_boiling_point, criticality_class, self_heat_rate, tmr_ad
from runaway import t2

CAL = 4.184


# ---------- Stoessel：TMR_ad 與 CCPS RAST 報告值比對 ----------
@pytest.mark.parametrize("T_C, expected_min", [(150.0, 71.1), (180.0, 11.4), (100.0, 2.1 * 24 * 60)])
def test_tmr_matches_ccps_rast(T_C, expected_min):
    d = CCPS_T2_SCREENING
    E = d["E_cal_per_mol"] * CAL
    T_ref = d["T_onset_C"] + 273.15
    T = T_C + 273.15
    rate = self_heat_rate(T, T_ref, d["rate_onset_K_per_min"], E)
    assert tmr_ad(T, rate, E) == pytest.approx(expected_min, rel=0.03)


@pytest.mark.parametrize(
    "MTSR, MTT, TD24, cls",
    [
        (350, 380, 400, 1),
        (350, 420, 400, 2),
        (390, 370, 400, 3),
        (420, 370, 400, 4),
        (420, 410, 400, 5),
        (405, 430, 400, 5),
    ],
)
def test_criticality_classes(MTSR, MTT, TD24, cls):
    assert criticality_class(MTSR, MTT, TD24) == cls


def test_antoine_normal_boiling_point_of_diglyme():
    # NIST WebBook：A=4.87223, B=1922.137, C=-38.063（P/bar, T/K）；文獻沸點 435.2 K
    Tb = antoine_boiling_point(1.01325, 4.87223, 1922.137, -38.063)
    assert Tb == pytest.approx(435.2, abs=3.0)


# ---------- Semenov ----------
def test_semenov_tangency_matches_exact_formula():
    Tc_crit, T_cr = DEMO_SEMENOV.critical_point()
    assert T_cr - Tc_crit == pytest.approx(exact_critical_rise(Tc_crit, DEMO_SEMENOV.kinetics.E), rel=1e-6)
    assert DEMO_SEMENOV.q_gen(T_cr) == pytest.approx(DEMO_SEMENOV.q_rem(T_cr, Tc_crit), rel=1e-6)


def test_semenov_number_near_one_over_e():
    Tc_crit, _ = DEMO_SEMENOV.critical_point()
    assert DEMO_SEMENOV.semenov_number(Tc_crit) == pytest.approx(1 / np.e, rel=0.05)


def test_semenov_steady_state_count():
    Tc_crit, _ = DEMO_SEMENOV.critical_point()
    assert len(DEMO_SEMENOV.steady_states(Tc_crit - 2.0)) == 2
    assert len(DEMO_SEMENOV.steady_states(Tc_crit + 2.0)) == 0


# ---------- 批次反應器 ----------
def test_adiabatic_batch_energy_balance():
    r = DEMO_REACTOR.with_(UA_V=0.0)
    res = simulate(r, 320.0, 3600 * 10)
    assert res.T[-1] == pytest.approx(320.0 + r.dT_ad, abs=0.05)
    assert res.conversion[-1] == pytest.approx(1.0, abs=1e-4)


# ---------- T2 事故重建 ----------
def fogler_lep_13_6(Y, t, UA=0.0):
    """Fogler LEP-13-6 原始方程式（odeint + SW1 開關），作為比對基準。"""
    CA, CB, CS, P, T = Y
    k1A = 4e14 * np.exp(-128000 / (8.31 * T))
    k2S = 1e84 * np.exp(-800000 / (8.31 * T))
    r1A, r2S = -k1A * CA * CB, -k2S * CS
    FD = (-0.5 * r1A - 3 * r2S) * 4000
    SW1 = 0 if (T > 600 or P > 45) else 1
    if FD < 11400:
        Fv = FD
    elif P < 28.2:
        Fv = (P - 1) * 3360
    else:
        Fv = (P - 1) * (3360 + 53600)
    Qg = 4000 * (r1A * -45400 + r2S * -3.2e5)
    Qr = UA * (T - 373.15)
    return [SW1 * r1A, SW1 * r1A, SW1 * r2S, SW1 * (FD - Fv) * 0.082 * T / 5000, SW1 * (Qg - Qr) / 1.26e7]


def test_t2_reproduces_fogler_lep():
    ts = np.linspace(0, 4, 4001)
    ref = odeint(fogler_lep_13_6, [4.3, 5.1, 3, 4.4, 422], ts)
    t_ref = ts[np.argmax((ref[:, 3] > 45) | (ref[:, 4] > 600))]
    res = t2.simulate_t2()
    assert res.exploded
    assert res.t_rupture == pytest.approx(t_ref, abs=2e-3)
    assert res.T.max() == pytest.approx(ref[:, 4].max(), abs=0.5)


def test_t2_td24_close_to_csb_second_exotherm():
    # CSB：第二個（diglyme）放熱反應在約 198.9 °C（472 K）以上發生
    td24 = t2.decomposition_td24(t2.T2Params())
    assert 465.0 < td24 < 485.0


def test_t2_critical_UA_agrees_with_semenov_estimate():
    p = t2.T2Params()
    ua = t2.critical_UA(p)
    plateau = t2.simulate_t2(p.with_(UA=ua * 1.001), t_end=24.0, max_step=0.05).T.max()
    assert t2.semenov_UA_estimate(p, plateau) == pytest.approx(ua, rel=0.05)


def test_rupture_disk_stays_open():
    res = t2.simulate_t2()
    assert res.t_disk_burst <= res.t_rupture

    # 關掉兩個反應，初壓已使破裂片開啟。壓力降回設定值下方後，
    # 冷卻切換造成積分重啟，仍應沿用開啟時的兩條排放路徑。
    p = t2.T2Params(CA0=0., CS0=0., P_set=3., t_restore=.002, UA_restore=1e5, Ta=422.)
    vent = t2.simulate_t2(p, t_end=.005)
    k = (p.Cv1 + p.Cv2) * t2.R_GAS * p.T0 / p.VH
    expected = 1 + (p.P0 - 1)*np.exp(-k*vent.t)
    assert vent.t_disk_burst == 0 and vent.P[-1] < p.P_set
    assert np.interp(p.t_restore, vent.t, vent.P) < p.P_set
    np.testing.assert_allclose(vent.P, expected, rtol=1e-7)
