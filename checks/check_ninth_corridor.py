"""Verified extension of the cost bands at decrement 0.874."""

from fractions import Fraction as Q
from check_transport_corridor import verify_band


def main():
    count = verify_band(2,Q(".874"),tuned=True,add=".0013",chord="refined",maximum=".40")
    assert count == 33999
    print("The refined diagonal loss verifies the band [0.39, 0.4] at 0.874.")


if __name__ == "__main__":
    main()
