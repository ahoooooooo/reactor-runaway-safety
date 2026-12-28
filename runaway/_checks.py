"""在求解前驗證純量。布林值、缺值和無窮大不能充當數值條件。"""
import math
from numbers import Integral, Real


def finite_number(value):
    if isinstance(value, bool) or not isinstance(value, Real):
        return False
    try:
        return math.isfinite(value)
    except OverflowError:
        return False


def require_finite(**values):
    for name, value in values.items():
        if not finite_number(value):
            raise ValueError(f"{name} 必須是有限數值。")


def positive(**values):
    require_finite(**values)
    for name, value in values.items():
        if value <= 0:
            raise ValueError(f"{name} 必須為正。")


def nonnegative(**values):
    require_finite(**values)
    for name, value in values.items():
        if value < 0:
            raise ValueError(f"{name} 不可為負。")


def check_samples(count, minimum=2):
    if not isinstance(count, Integral) or count < minimum:
        raise ValueError(f"取樣數須為至少 {minimum} 的整數。")
