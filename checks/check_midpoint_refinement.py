"""Exact subdivision on the smaller first-comparison domain."""

from fractions import Fraction as Q
from pathlib import Path
from check_closed_rays import one
from check_reverse_domain import check_domain


def main():
    check_domain()
    root = Path(__file__).resolve().parent / "ray_certificates"
    bottom, top, cap, second = map(Q, [".873", ".873125", ".904", "2.66"])
    assert bottom < top <= Q(".875")
    trial = tuple(map(Q, [".38", ".42", ".28", ".31773"]))
    assert trial[0]**2 + trial[1]**2 < Q(".567")**2
    q = Q(".31")
    cases = [
        (".37", ".666", ".63", 4053),
        (".39", ".654", ".92", 5917),
        (".40", ".63", "1.057", 6104),
        (".41", ".602", "1.185", 7712),
        (".42", ".581", "1.292", 9351),
        (".43", ".565", "1.382", 9539),
        (".44", ".539", "1.518", 6867),
        (".46", ".522", "1.614", 6148),
        (".50", ".474", "1.975", 4329),
        (".57", ".518", "1.53", 3861),
    ]
    total = 0
    for j, (bound, mu, v, expected) in enumerate(cases):
        hi = Q(bound)
        assert q < hi
        filename = "mid4-refined.txt" if j == 4 else f"mid{j}.txt"
        path = root / filename
        count = one(path, top, q, hi, Q(mu), Q(v), bottom=bottom, trial=trial,
                    cap=cap, second_length_cap=second)
        assert count == expected
        total += count
        print(path.stem, count, "terminal Bernstein boxes", flush=True)
        q = hi
    assert q == Q(".57")
    print(total, "additional boxes cover the full first-comparison domain.")


if __name__ == "__main__":
    main()
