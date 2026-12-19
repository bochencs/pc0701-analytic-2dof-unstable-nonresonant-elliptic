#!/usr/bin/env python3
"""Offline exact checks for the analytic equilibrium construction.

Run with python3 -I -B verify_pc0701.py. The polynomial test data exercise
the coordinate changes and their derivatives. No finite test decides the
instability of the limiting analytic system.
"""

from fractions import Fraction as F


def require(test, description):
    if not test:
        raise ArithmeticError(description)


def check_shears():
    # At a sine extremum the horizontal translation changes the sign.
    for d in (F(1, 8), F(1, 101), F(1, 100003)):
        for steps in (1, 7, 59):
            for direction in (1, -1):
                tau = F(1, 2) - d
                y = F(1, 2) - direction * tau
                sign = direction
                for _ in range(steps):
                    y += sign * tau / (2 * steps)
                    require(d <= y <= 1 - d, "first vertical shear")
                    sign *= -1
                    y -= sign * tau / (2 * steps)
                    require(d <= y <= 1 - d, "second vertical shear")
                    sign *= -1
                require(y == F(1, 2) and sign == direction, "commutator displacement")


def check_estimates():
    # Worst bounds for the linear inverse and Lie series, using exp(1) < 3.
    require(12 * F(2, 48) == F(1, 2), "contraction factor")
    rho, size, radius = F(1, 4800), F(1, 96), F(2)
    for j in range(24):
        loss = F(1, 2 ** (j + 2))
        error = rho * loss
        ratio = 48 * 3 * rho
        remainder = 2 * error * ratio / (1 - ratio)
        require(ratio < F(1, 2), "Lie series ratio")
        require(remainder <= 600 * error**2 / loss, "Lie estimate")
        require(2 * (2 * error + remainder) / loss <= 6 * rho, "gradient change")
        require(48 * error < loss / 2 and 192 * rho < 1, "flow contraction")
        require(1200 * rho**2 <= rho / 4, "convergence rate")
        size += 6 * rho
        rho /= 4
        radius -= 2 * loss
        require(size + 8 * rho <= F(1, 48), "gradient budget")
        require(radius == 1 + F(1, 2 ** (j + 1)), "radius budget")


def exponents(a, b, ell):
    m = (a - b) // 4
    spare = a + b - 2 - abs(m) - 2 * abs(ell)
    require(spare >= 0 and spare % 2 == 0, "polar degree")
    base = spare // 2
    return base + max(m, 0), base + max(-m, 0), 2 * max(ell, 0), 2 * max(-ell, 0)


def check_modes():
    kept = discarded = 0
    for n in range(4, 161):
        for a in range(n + 1):
            b, k = n - a, 2 * a - n
            if k % 8:
                continue
            for ell in range(-n, n + 1):
                j = abs(ell)
                if 8 * j > n:
                    # 32 times the worst divisor allowed by the triangle inequality.
                    require(12 * (32*j - abs(k)) >= 32 * (n + j), "divisor gain")
                    discarded += 1
                    continue
                A, B, C, D = exponents(a, b, ell)
                require(A+B+C+D == n-2 and min(A, B, C, D) >= 0, "total degree")
                require(4 * (A-B) == k and C-D == 2*ell, "angle pullback")
                require(C+D == 2*j and min(C, D) == 0, "graph factor")
                require((B, A, D, C) == exponents(b, a, -ell), "reality")
                kept += 1
    return kept, discarded


def product(u, v):
    """Complex multiplication on pairs of rationals."""
    a, b = u
    c, d = v
    return a*c - b*d, a*d + b*c


def phase(z, power):
    u, v = z
    require(u*u + v*v == 1, "unit phase")
    base = (u, -v) if power < 0 else z
    value = (F(1), F(0))
    for _ in range(abs(power)):
        value = product(value, base)
    return value


def check_graph(J, alpha, phi, theta):
    """Compare both vector fields using off-graph partial derivatives.

    Rational alpha is used solely to test identities valid for all alpha
    in range. Each tuple specifies a cosine term in the normalized K.
    """
    terms = [(2, 2, 0, F(1, 5)), (8, 0, 1, F(-2, 7)),
             (1, 9, -1, F(3, 5)), (16, 0, -2, F(1, 11)),
             (12, 12, 3, F(-7, 5)), (4, 20, 1, F(5, 9))]
    c, x = -8 * alpha, J / 4
    K, K_J, K_phi, K_s = alpha*J, alpha, F(0), F(0)
    for a, b, ell, coeff in terms:
        d, k = (a+b)//2, a-b
        cos, sin = product(phase(phi, k), phase(theta, 2*ell))
        amplitude = coeff * J**d
        K += amplitude * cos
        K_J += d * amplitude * cos / J
        K_phi -= k * amplitude * sin
        K_s -= ell * amplitude * sin

    y = -2*K
    h = y/(c*x)
    require(F(1, 2) < h < 2, "positive action graph")
    G = G_x = G_y = G_h = G_angle = G_clock = F(0)
    for a, b, ell, coeff in terms:
        A, B, C, D = exponents(a, b, ell)
        i, j = (A+B)//2, (C+D)//2
        cos, sin = product(phase(phase(phi, 4), A-B), phase(theta, C-D))
        factor = -(2**(a+b+1)) * coeff / c
        amp = factor * x**i * y**j / (c*h)**abs(ell)
        G += amp * cos
        G_x += i * amp * cos / x
        G_y += j * amp * cos / y
        G_h -= abs(ell) * amp * cos / h
        G_angle -= (A-B) * amp * sin
        G_clock -= (C-D) * amp * sin
    require(h == 1+G and 1-G_h != 0, "implicit graph")
    scale = -c*x / (1-G_h)
    H_x = -c*h + scale * G_x
    speed = 1 + scale * G_y
    H_angle, H_clock = scale * G_angle, scale * G_clock
    require(F(1, 2) < speed < 2, "clock orientation")
    require(4 * (-H_angle) / (2*speed) == -K_phi, "action equation")
    require(H_x / (8*speed) == K_J, "angle equation")
    require(-H_clock / (2*speed) == -2*K_s, "second action equation")


def main():
    check_shears()
    check_estimates()
    kept, discarded = check_modes()
    phases = [(F(3, 5), F(4, 5)), (F(5, 13), F(-12, 13)),
              (F(-7, 25), F(24, 25))]
    count = 0
    for J in (F(1, 256), F(1, 2048), F(1, 3**9)):
        for alpha in (F(-1, 64), F(-3, 100), F(-1, 127)):
            for phi in phases:
                for theta in phases:
                    check_graph(J, alpha, phi, theta)
                    count += 1
    print(f"PASS: shear and Newton bounds, {kept} lifted modes, "
          f"{discarded} divisor tests, {count} exact energy-graph tests")


if __name__ == "__main__":
    main()
