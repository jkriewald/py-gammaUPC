import math
import numpy as np


RTOL = 1e-10
ATOL = 1e-14


def assert_finite_positive(x: float) -> None:
    assert math.isfinite(x), f"value is not finite: {x}"
    assert x >= 0.0, f"value is negative: {x}"


def assert_leq(a: float, b: float, *, rel: float = 1e-10, abs_: float = 1e-14) -> None:
    # allow tiny numerical overshoots
    assert a <= b + max(abs_, rel * max(abs(a), abs(b), 1.0)), f"{a} > {b}"


def assert_close(a: float, b: float, *, rel: float = 1e-10, abs_: float = 1e-14) -> None:
    assert math.isclose(a, b, rel_tol=rel, abs_tol=abs_), f"{a} != {b}"


def explicit_lumi(g, W, *, ignore_survival_suppression=False, nuclear_profile="WS", npts=4000):
    """
    Explicitly integrate flux_x1x2 along x1*x2 = tau using ell = ln(1/x1).
    """
    s = 4.0 * g.beam_config.ebeam1 * g.beam_config.ebeam2
    tau = W * W / s

    if not (0.0 < tau < 1.0):
        return 0.0

    ell_max = math.log(1.0 / tau)
    ell = np.linspace(0.0, ell_max, npts)

    x1 = np.exp(-ell)
    x2 = tau / x1

    vals = g.flux_x1x2(
        x1,
        x2,
        ignore_survival_suppression=ignore_survival_suppression,
        nuclear_profile=nuclear_profile,
    )
    return np.trapz(vals, ell)