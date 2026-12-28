"""示範用反應系統：一階放熱反應（Semenov、批次模擬、安全邊界圖）與二級半批次反應。

數值為教學示範參數，量級參考一般液相放熱反應（E ≈ 100 kJ/mol、ΔT_ad ≈ 100 K），並非特定物質的量測值。
"""

from .batch import BatchReactor
from .kinetics import Arrhenius
from .semenov import SemenovSystem
from .semibatch import SemiBatchReactor

DEMO_KINETICS = Arrhenius(A=2.0e11, E=100_000.0)  # 1/s, J/mol

DEMO_REACTOR = BatchReactor(
    kinetics=DEMO_KINETICS,
    order=1.0,
    dH=-100_000.0,  # J/mol
    C0=2000.0,  # mol/m^3
    rho_cp=2.0e6,  # J/(m^3·K)
    UA_V=2000.0,  # W/(m^3·K)
    Tc=330.0,  # K
)

DEMO_SEMENOV = SemenovSystem(
    kinetics=DEMO_KINETICS,
    dH=DEMO_REACTOR.dH,
    C=DEMO_REACTOR.C0,
    order=1.0,
    V=1.0,
    UA=DEMO_REACTOR.UA_V,
)

# CCPS RAST 案例（T2 metalation 篩選數據）：用於驗證 TMR_ad 公式
# 來源：CCPS, "Risk Analysis Screening Tools (RAST) – Case Study T2 Industries" (2020)
CCPS_T2_SCREENING = {
    "E_cal_per_mol": 25_000.0,  # 25 kcal/mol
    "T_onset_C": 150.0,
    "rate_onset_K_per_min": 0.2,
    "TMR_reported_min": {150.0: 71.1, 180.0: 11.4},
    "TMR_reported_days": {100.0: 2.1},
}

# 半批次示範：A + B → P（二級），A 起始在槽內，B 溶液進料。教學示範參數，非特定物系；
# 量級參考一般液相放熱反應（ΔH = −200 kJ/mol、E = 80 kJ/mol、ΔT_ad = 150 K）。
DEMO_SEMIBATCH = SemiBatchReactor(
    kinetics=Arrhenius(A=3.0e6, E=80_000.0),  # m^3/(mol·s), J/mol；323 K 時 k ≈ 3.5e-7 m^3/(mol·s)
    dH=-200_000.0,  # J/mol
    rho_cp=2.0e6,  # J/(m^3·K)
    V0=3.0,  # m^3
    CA0=2000.0,  # mol/m^3 → n_A0 = 6000 mol
    V_feed=1.0,  # m^3
    CBf=6000.0,  # mol/m^3 → n_B = 6000 mol（等當量）
    UA_V=1500.0,  # W/(m^3·K)
    Tc=318.15,  # K
    T_feed=298.15,  # K
    T0=323.15,  # K
)
DEMO_SEMIBATCH_MTT = 373.15  # K，示範：溶劑沸點 100 °C
DEMO_SEMIBATCH_TD24 = 400.0  # K，示範：二次分解反應的 TD24
