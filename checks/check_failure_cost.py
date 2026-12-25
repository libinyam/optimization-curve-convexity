"""Rational checkpoint bounds for the cost of one or two successive failures."""

from math import ceil, log
from fractions import Fraction as Q
from itertools import product
from check_exact_checkpoint import S, trial, exp_low, N, verify
from check_exact_transport import above


def transport(start, stop, initial, cap, omega_lower):
    assert start * N % 1 == stop * N % 1 == initial * S % 1 == 0
    assert exp_low(start - omega_lower) > 1 + start
    assert initial**2 * (4 * start**2 + Q(1, 25)) < start**2
    assert initial / 5 + omega_lower > cap
    A = int(initial * S)
    B = 0  # units 1/(N*S)
    for i in range(int(start * N), int(stop * N), -1):
        # Floating point only suggests slopes and an upper bound on z at contact.
        a = i / N
        z = (float(cap) + B / (N * S) - a + log(1 + a)) / (A / S)
        l = round((trial(a, 0, A / S, 1) - trial(a, z, A / S, 1)) / z * S / N) * N
        K = A + l // N
        assert min(A, K) > 0
        upper = ceil((z + 0.002) * S)
        assert upper > 0
        corners = list(product([i, i - 1], [0, upper], [A, K]))
        s = 1 + ceil(
            max(S * trial(ii / N, j / S, k / S, 1) + l * j / S for ii, j, k in corners)
        )
        for ii, j, k in corners:
            verify(ii, j, k, 1, l, s)
        # Check every possible contact via the smallest a and A, largest B.
        u = Q(i - 1, N)
        zup = Q(upper, S)
        val = cap + Q(B + max(s, 0), N * S) - Q(min(A, K), S) * zup
        assert exp_low(u - val) > 1 + u
        A, B = K, B + s
    return Q(A, S), Q(B, N * S)


def main():
    a = Q(".41")
    lower = Q(".06641")
    assert exp_low(a - lower) > 1 + a
    A, B = transport(Q(".891"), a, Q(".35"), Q(".31"), Q(".253"))
    for q in [Q(".253"), Q(".31")]:
        z = (q + B - lower) / A
        assert z > 0
        above(a, z, q + lower)
    print("A failure with decrement at least 0.891 costs more than 0.31.")
    A, B = transport(Q(".84"), Q(0), Q(".49"), Q(".325"), Q(".23"))
    assert (Q(".325") + B) / A < Q(".838")
    print("From decrement >= 0.84, a decrease <= 0.325 implies next decrement < 0.838.")


if __name__ == "__main__":
    main()
