"""Certify the distance, remaining cost and projection bounds of the reverse test."""

from fractions import Fraction as Q
from pathlib import Path
from check_axial_bound import axial_boxes, log_lo
from check_coupled_rays import log_hi, run


def midpoint_cap(a):
    """A tighter radius cap obtained by retaining the decrease so far."""
    edge = Q(".904")
    initial = Q(".873")
    slope = edge/((1-edge)*(2-edge))
    lost = max(Q(0), (initial**2-a**2)/(2*(1+initial)))
    return edge-lost/slope


def check_domain():
    bottom, top, cap, second = map(Q, [".873", ".875", ".57", "2.66"])
    table = Path(__file__).resolve().parent / "ray_certificates" / "reverse-cap.txt"
    assert len(table.read_text().splitlines()) == 18
    count = run(table, Q(1), bottom, top, cap, cap, orthogonal=False)
    assert count == 1321
    print("First-step residual cap 0.57:", count, "terminal Bernstein boxes", flush=True)
    assert log_lo(1+second)-second/(1+second)>cap
    assert Q(".5")/(1-Q(".5"))-log_lo(1/(1-Q(".5"))) < Q(".31")
    t = Q(".904")
    R = t/(1-t)
    assert 2*log_lo(1+R/2)-log_hi(1+R)>2*cap
    a0,kappa,upper=map(Q,[".45",".329",".88"])
    assert (1+kappa)*a0/(1-a0)-kappa<upper
    count=axial_boxes(a0,top,Q(".43"),bottom,kappa,upper)
    assert count == 8168
    print("Reverse axial state W < 0.88:", count, "terminal rational boxes", flush=True)


if __name__ == "__main__":
    check_domain()
