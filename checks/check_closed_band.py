"""Certify 0.87 using an unrestricted endpoint cap and seven cost bands."""

from fractions import Fraction as Q
from pathlib import Path
from check_closed_rays import one
from check_coupled_rays import run


def main():
    folder = Path(__file__).resolve().parent / "ray_certificates"
    top = Q(".87")
    bottom = Q(".86")
    cap = Q(".61")
    q = Q(".31")
    assert cap < 2 * q
    n = run(folder / "band7.txt", Q(1), bottom, top, cap, cap, orthogonal=False)
    print("cap", n, "boxes certified", flush=True)
    rows = [
        (".36", ".79", ".51"),
        (".39", ".70", ".89"),
        (".41", ".64", "1.15"),
        (".43", ".60", "1.32"),
        (".46", ".57", "1.49"),
        (".50", ".54", "1.68"),
        (".61", ".55", "1.55"),
    ]
    for i, row in enumerate(rows):
        hi, mu, v = map(Q, row)
        assert q < hi
        path = folder / f"band{i}.txt"
        assert len(path.read_text().splitlines()) == 20
        n = one(path, top, q, hi, mu, v, bottom=bottom)
        print(path.stem, n, "boxes certified", flush=True)
        q = hi
    assert q == cap


if __name__ == "__main__":
    main()
