"""Full-angle endpoint, large cost and delay checks for the closed class."""

from fractions import Fraction as Q
from pathlib import Path

from check_closed_rays import one
from check_coupled_rays import log_hi, run
from check_failure_cost import transport


def halving(folder):
    start = Q(".825")
    assert start - log_hi(1 + start) > Q(".223")
    q = Q(".223")
    for j, top, hi, mu, v in [
        (7, ".891", ".27", ".72", "-1.36"),
        (8, ".891", ".295", ".55", "-1.81"),
        (1, ".83", ".33", ".46", ".83"),
        (2, ".83", ".35", ".43", "1.10"),
        (3, ".83", ".37", ".415", "1.27"),
        (4, ".83", ".39", ".41", "1.44"),
        (5, ".83", ".44", ".33", "2.65"),
        (6, ".83", ".59", ".42", "1.02"),
    ]:
        top, hi, mu, v = map(Q, [top, hi, mu, v])
        assert start < top < 1 and q < hi
        table = folder / f"half{j}.txt"
        assert len(table.read_text().splitlines()) == (18 if j > 6 else 20)
        count = one(table, top, q, hi, mu, v, bottom=start, orthogonal=False)
        print(table.stem, count, "full-angle boxes certified", flush=True)
        q = hi
        if j == 8:
            assert 2 * q == Q(".59")
    assert q == Q(".59")


def horizon(folder):
    for name, lo, top, cap in [
        ("horizon_h", ".83", ".942", "1.18"),
        ("horizon_t", ".942", ".957", "1.31"),
    ]:
        lo, top, cap = map(Q, [lo, top, cap])
        n = run(folder / (name + ".txt"), Q(1), lo, top, cap, cap, orthogonal=False)
        print(name, n, "full-angle boxes certified", flush=True)
    for a, cap, lower in [
        (".83", ".318", ".225"),
        (".844", ".327", ".232"),
        (".87", ".335", ".243"),
    ]:
        a, cap, lower = map(Q, [a, cap, lower])
        A, B = transport(a, Q(0), Q(".49"), cap, lower)
        assert (cap + B) / A < a
        print("Cost to remain above", float(a), "exceeds", float(cap), flush=True)
    assert Q(".59") + 2 * Q(".318") > Q("1.18")
    r = Q(".62") + Q(".335")
    u = Q(".83")
    assert -u + log_hi(1 / (1 - u)) < r
    assert r + Q(".52") * u**2 > Q("1.31")


if __name__ == "__main__":
    root = Path(__file__).resolve().parent / "ray_certificates"
    horizon(root)
    halving(root)
