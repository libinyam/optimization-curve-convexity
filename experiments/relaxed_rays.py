"""Exploratory midpoint transcription, no guarantee of feasibility or optimality.

Run with NumPy and CasADi (tested with 3.8.2), using the bundled IPOPT
solver. No number from this experiment is used by the proofs.
"""

import casadi as ca
import numpy as np


def relaxation(n, orthogonal, *, trials=None, cubic=False, dual=False):
    opt = ca.Opti()
    lam = opt.variable()
    opt.minimize(lam)
    opt.set_initial(lam, 0.845)
    opt.subject_to(opt.bounded(0.7, lam, 0.999))
    t = np.linspace(0, 1, n + 1)
    a = lam * (1 - ca.DM(t).T)

    def variable(values):
        row = opt.variable(1, len(values))
        opt.set_initial(row, values)
        return row

    # z is the signed transverse gradient component in the chosen frame.
    z = variable(0.65 * (1 - (1 - t) ** 2))
    D = variable(0.35 * (1 - (1 - t) ** 2))
    U = variable(2.8 * (1 - t))
    V = variable(1 + 0.4 * t)
    u = variable(-0.5 + 1.5 * np.minimum(1, t[:-1] * 1.6))
    b = variable(0.6 + 0 * t[:-1])
    c = variable(0.5 - t[:-1])
    for row in [u, c]:
        opt.subject_to(opt.bounded(-1, row, 1))
    opt.subject_to((1 + c) * (1 + u) >= b * b)
    opt.subject_to((1 - c) * (1 - u) >= b * b)

    if cubic:
        # Finite directional sampling, not the full cubic condition.
        d = variable(-0.6 + 0 * t[:-1])
        for angle in np.linspace(0, np.pi, 42, endpoint=False):
            x, y = np.cos(angle), np.sin(angle)
            test = x**3*u + 3*x*x*y*b + 3*x*y*y*c + y**3*d
            opt.subject_to(opt.bounded(-1, test, 1))

    def mid(x):
        return (x[:, 1:] + x[:, :-1]) / 2

    def ode(x, f):
        opt.subject_to((x[:, 1:] - x[:, :-1]) * n * (1 + mid(a) * u) == lam * f)

    ode(z, 2 * mid(a) * b - c * mid(z))
    ode(D, mid(a))
    ode(U, -1 + u * mid(U) - 2 * b * mid(V))
    ode(V, c * mid(V))
    opt.subject_to(z[0] == 0)
    opt.subject_to(D[0] == 0)
    # Numerical search box only. These cutoffs are not universal bounds.
    for lo, row, hi in [(-12, U, 12), (0.01, V, 12), (0, D, 1.5), (-2, z, 2)]:
        opt.subject_to(opt.bounded(lo, row, hi))
    R = ca.sqrt(U * U + V * V)
    opt.subject_to(a * U + z * V - R + ca.log(1 + R) + D >= 2 * D[-1])
    if orthogonal:
        opt.subject_to(U[-1] == 0)
        opt.subject_to(z[-1] >= V[-1] / (1 + V[-1]))
    if trials is not None:
        # Closedness allows trials on either side. Restrict this experiment
        # to a second Newton endpoint, for which U[-1] is zero.
        assert orthogonal and trials in ("forward", "both")
        for r in [0.0, 0.1, 0.2, 0.3, 0.4, 0.5]:
            k = ca.sqrt(lam**2 + ((z[-1] + r) * V[-1] / V[0]) ** 2)
            opt.subject_to(D[-1] >= k - ca.log(1 + k) + r + np.log1p(-r))
        if trials == "both" or dual:
            rho = variable(0 * t + 1)
            L = variable(t)
            opt.subject_to(rho[0] == 1)
            opt.subject_to(L[0] == 0)
            ode(rho, -mid(rho) * u)
            ode(L, mid(rho))
            if trials == "both":
                x, y = -0.44, 0.51
                norm = np.hypot(x, y)
                S = L[-1] + x * rho[-1] - y * (U[0] - L[-1]) / V[-1]
                T = y * V[0] / V[-1]
                k = ca.sqrt(S * S + T * T)
                opt.subject_to(
                    -D[-1]
                    + z[-1] * y
                    + lam * S
                    - norm
                    - np.log1p(-norm)
                    - k
                    + ca.log(1 + k)
                    >= 0
                )
            if dual:
                # Use the endpoint envelopes on each gradient chord to X1.
                # The strictly positive distance avoids the zero chord at X1.
                for i in range(0, n, max(1, n//20)):
                    length = (L[-1] - L[i]) / rho[i]
                    ratio = V[-1] / V[i]
                    along = a[i] * length
                    M = ca.sqrt(a[i]**2 + (z[-1]*ratio-z[i])**2)
                    N = ca.sqrt((a[i]*rho[-1]/rho[i])**2
                        + (z[-1]-z[i]/ratio+a[i]*(length-U[i])/V[-1])**2)
                    product = M * N
                    opt.subject_to((M+N-along)*(M+N+product) <= 4*product)
                    opt.subject_to((M+N+along)*(M+N-product) <= 4*product)
                    opt.subject_to(M-N <= product)
                    opt.subject_to(N-M <= product)
    opt.solver(
        "ipopt",
        {"print_time": False},
        {"sb": "yes", "print_level": 0, "max_iter": 400, "tol": 1.0e-9},
    )
    solution = opt.solve()
    print(
        n,
        trials or ("two rays" if orthogonal else "free endpoint"),
        *(["dual envelopes"] if dual else []),
        opt.stats()["return_status"],
        f"{solution.value(lam):.8f}",
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--closed", action="store_true")
    parser.add_argument("--cubic", action="store_true")
    parser.add_argument("--dual", action="store_true")
    args = parser.parse_args()
    if args.dual:
        for trial in ["forward", "both"]:
            relaxation(80, True, trials=trial, dual=True, cubic=args.cubic)
    elif args.cubic:
        relaxation(80, True, trials="both", cubic=True)
    elif args.closed:
        for trials in ["forward", "both"]:
            relaxation(80, True, trials=trials)
    else:
        for n in [60, 120, 240]:
            for orthogonal in [False, True]:
                relaxation(n, orthogonal)
