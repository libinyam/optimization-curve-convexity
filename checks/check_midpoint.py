"""Closed exact-search comparison with a midpoint distance cap."""

from fractions import Fraction as Q
from pathlib import Path
from check_closed_rays import one
from check_coupled_rays import run, log_hi


def main():
    root = Path(__file__).resolve().parent / "ray_certificates"
    bottom, top, delay, m = map(Q, [".87", ".873", ".875", ".62"])
    assert bottom < top < delay < 1
    total = run(root / "midcap.txt", Q(1), bottom, delay, m, m, orthogonal=False)
    print("Delayed step cap", total, flush=True)
    cap = Q(".92")
    R = cap / (1 - cap)
    # 2 log(1+R/2)-log(1+R) > 2m.
    y = (1 + R / 2) ** 2 / (1 + R)
    assert (
        4 * sum(Q(1, 3) ** (2 * i + 1) / (2 * i + 1) for i in range(16)) - log_hi(4 / y)
        > 2 * m
    )
    trial = tuple(map(Q, [".38", ".42", ".28", ".31773"]))
    assert trial[0] ** 2 + trial[1] ** 2 < Q(".567") ** 2
    q = Q(".31")
    assert 2 * q == m
    rows = [
        (".37", ".666", ".63"),
        (".39", ".654", ".92"),
        (".4", ".63", "1.057"),
        (".41", ".602", "1.185"),
        (".42", ".581", "1.292"),
        (".43", ".565", "1.382"),
        (".44", ".539", "1.518"),
        (".46", ".522", "1.614"),
        (".50", ".474", "1.975"),
        (".62", ".518", "1.53"),
    ]
    for j, (bound, mu, v) in enumerate(rows):
        hi = Q(bound)
        assert q < hi
        path = root / f"mid{j}.txt"
        assert len(path.read_text().splitlines()) == 20
        n = one(path, top, q, hi, Q(mu), Q(v), bottom=bottom, trial=trial, cap=cap)
        total += n
        print(path.stem, n, flush=True)
        q = hi
    assert q == m
    print(total, "terminal boxes including the delay bound.")


if __name__ == "__main__":
    main()
