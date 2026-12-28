"""Arrhenius 動力學與共用常數。"""

from dataclasses import dataclass

import numpy as np

R = 8.314  # J/(mol·K)


@dataclass(frozen=True)
class Arrhenius:
    """k(T) = A·exp(-E/(R·T))；A 的單位由使用者的速率式決定，E 為 J/mol。"""

    A: float
    E: float

    def k(self, T):
        return self.A * np.exp(-self.E / (R * np.asarray(T, dtype=float)))

    def dk_dT(self, T):
        T = np.asarray(T, dtype=float)
        return self.k(T) * self.E / (R * T**2)
