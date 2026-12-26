"""Rational comparison for nonincreasing decreases after one step."""

from fractions import Fraction as Q
from pathlib import Path
from check_coupled_rays import run
from check_failure_cost import transport


def main():
    folder = Path(__file__).resolve().parent / "ray_certificates"
    for name, bottom, top, cap, intervals, expected in [
        ("delay887", ".875", ".887", ".62", 17, 2242),
        ("delay8885", ".887", ".8885", ".62", 20, 3993),
        ("delay2_932", ".8885", ".932", ".947", 17, 2109),
    ]:
        table = folder / (name + ".txt")
        assert len(table.read_text().splitlines()) == intervals + 2
        lo, hi, m = map(Q, (bottom, top, cap))
        boxes = run(table, Q(1), lo, hi, m, m, orthogonal=False)
        assert boxes == expected
        print(name, boxes, "terminal Bernstein boxes", flush=True)

    a, budget = Q(".844"), Q(".327")
    A, B = transport(a, Q(0), Q(".49"), budget, Q(".232"))
    assert (budget + B) / A < a
    assert Q(".62") == 2 * Q(".31") and Q(".62") + budget == Q(".947")
    print("The 0.327 cost for two decrements above 0.844 is verified.", flush=True)


if __name__ == "__main__":
    main()
