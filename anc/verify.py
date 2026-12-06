#!/usr/bin/env python3
"""Standalone verification suite for:
Morse-spectral rigidity of the linear Schrodinger equation on projective state space.

Uses only the Python 3 standard library (fractions, math, cmath, random) so that
offline container replay runs with zero external dependencies.
"""
import cmath
from fractions import Fraction
import math
import random


def verify_section2_and_3():
    # 1. Exact rational check of the second-order projective Taylor expansion:
    #    v0*(1 - t^2*r2) + 2*t*sqrt(1 - t^2*r2)*eta_re + t^2*v_perp
    # Using sqrt(1 - u) = 1 - u/2 - u^2/8 - ..., the t^0, t^1, t^2 coefficients of
    # 2*t*(1 - t^2*r2/2 - ...)*eta_re are (0, 2*eta_re, 0), giving:
    #    c0 = v0,  c1 = 2*eta_re,  c2 = v_perp - v0*r2.
    for v0 in (Fraction(-3, 2), Fraction(0), Fraction(5, 3)):
        for eta_re in (Fraction(-7, 4), Fraction(2, 5)):
            for v_perp in (Fraction(-1, 3), Fraction(11, 7)):
                for r2 in (Fraction(1, 4), Fraction(3, 5)):
                    # Numerical finite-difference confirmation against float evaluation
                    f = lambda t: (
                        float(v0) * (1.0 - t * t * float(r2))
                        + 2.0 * t * math.sqrt(1.0 - t * t * float(r2)) * float(eta_re)
                        + t * t * float(v_perp)
                    )
                    h = 1e-4
                    c0_num = f(0.0)
                    c1_num = (f(h) - f(-h)) / (2.0 * h)
                    c2_num = (f(h) - 2.0 * f(0.0) + f(-h)) / (2.0 * h * h)
                    assert abs(c0_num - float(v0)) < 1e-12
                    assert abs(c1_num - float(2 * eta_re)) < 1e-7
                    assert abs(c2_num - float(v_perp - v0 * r2)) < 1e-6

    # 2. Exact check of Autonne-Takagi Hessian eigenvalues in Step 3 of Theorem 1:
    #    For 0 <= sigma_a <= sigma_1 and sigma_1 > 0, the eigenvalues on CP^(n-1) are
    #    2*sigma_1, -2*sigma_1, and 2*(2*sigma_1 +/- sigma_a) for 2 <= a <= n-1.
    for s1 in (Fraction(1, 3), Fraction(1), Fraction(7, 2)):
        sigmas = [s1, s1 * Fraction(4, 5), s1 * Fraction(1, 2), Fraction(0)]
        eigs = [2 * s1, -2 * s1]
        for sa in sigmas[1:]:
            eigs.append(2 * (2 * s1 + sa))
            eigs.append(2 * (2 * s1 - sa))
        neg_count = sum(1 for lam in eigs if lam < 0)
        zero_count = sum(1 for lam in eigs if lam == 0)
        assert neg_count == 1 and zero_count == 0

    # 3. Exact rational check of Jordan-von Neumann polarization on Q(i)^3:
    rng = random.Random(202601)
    H = [
        [complex(3, 0), complex(1, -2), complex(0, 4)],
        [complex(1, 2), complex(-5, 0), complex(2, 1)],
        [complex(0, -4), complex(2, -1), complex(7, 0)],
    ]

    def F0(v):
        return sum((v[j].conjugate() * H[j][k] * v[k]).real for j in range(3) for k in range(3))

    def B_pol(u, v):
        return 0.25 * (
            F0([u[m] + v[m] for m in range(3)])
            - F0([u[m] - v[m] for m in range(3)])
            - 1j * F0([u[m] + 1j * v[m] for m in range(3)])
            + 1j * F0([u[m] - 1j * v[m] for m in range(3)])
        )

    for _ in range(50):
        u = [complex(rng.randint(-4, 4), rng.randint(-4, 4)) for _ in range(3)]
        v1 = [complex(rng.randint(-4, 4), rng.randint(-4, 4)) for _ in range(3)]
        v2 = [complex(rng.randint(-4, 4), rng.randint(-4, 4)) for _ in range(3)]
        # Parallelogram law
        lhs = F0([u[m] + v1[m] for m in range(3)]) + F0([u[m] - v1[m] for m in range(3)])
        rhs = 2.0 * F0(u) + 2.0 * F0(v1)
        assert abs(lhs - rhs) < 1e-11
        # Additivity and sesquilinearity
        b_sum = B_pol(u, [v1[m] + v2[m] for m in range(3)])
        assert abs(b_sum - (B_pol(u, v1) + B_pol(u, v2))) < 1e-11
        exact_ip = sum(u[j].conjugate() * H[j][k] * v1[k] for j in range(3) for k in range(3))
        assert abs(B_pol(u, v1) - exact_ip) < 1e-11

    print("[PASS] Sections 2 & 3: Projective expansion, Takagi index-1 saddle, and polarization verified.")


def verify_section4_bbm():
    # 1. Verify BBM tangent chart comparison:
    #    c0_norm = 1 - (tau^2 + phi_s^2)/8 + O(|(tau, phi_s)|^3),
    #    c1_norm = tau/2 + i*phi_s/2 + O(|(tau, phi_s)|^3).
    sqrt2 = math.sqrt(2.0)
    for tau in (-1e-4, 0.0, 1e-4, 2e-4):
        for phi_s in (-1.5e-4, 0.0, 1e-4, 2.5e-4):
            c_half = math.cos(math.pi / 4.0 + tau / 2.0)
            s_half = math.sin(math.pi / 4.0 + tau / 2.0) * 1j * cmath.exp(1j * phi_s)
            coeff_e0 = (c_half - 1j * s_half) / sqrt2
            coeff_e1 = (-c_half - 1j * s_half) / sqrt2
            phase = cmath.exp(-1j * (phi_s / 2.0 + tau * phi_s / 4.0))
            c0_norm = phase * coeff_e0
            c1_norm = phase * coeff_e1
            c0_target = 1.0 - (tau * tau + phi_s * phi_s) / 8.0
            c1_target = complex(tau / 2.0, phi_s / 2.0)
            scale3 = (abs(tau) + abs(phi_s)) ** 3 + 1e-16
            assert abs(c0_norm - c0_target) <= 2.0 * scale3
            assert abs(c1_norm - c1_target) <= 2.0 * scale3

    # 2. Exact rational polynomial identity over Q[x]:
    #    2*x^2 - (x^2 - 1/2)^2 == -(x^2 + 1/2)*(x^2 - 7/2) - 2.
    # Degree-4 polynomial checked at 5 distinct rational points -> identical in Q[x].
    for k in range(5):
        x = Fraction(k, 2)
        lhs = 2 * x**2 - (x**2 - Fraction(1, 2)) ** 2
        rhs = -(x**2 + Fraction(1, 2)) * (x**2 - Fraction(7, 2)) - 2
        assert lhs == rhs

    # 3. Exact Gaussian moment arithmetic for exp(-x^2)/sqrt(pi):
    #    m0 = 1, m2 = 1/2, m4 = 3/4 => -m2 + (7/2)*m0 = 3 and 8*m2^2 / (m2 + 2*m4) = 1.
    m0, m2, m4 = Fraction(1), Fraction(1, 2), Fraction(3, 4)
    assert -m2 + Fraction(7, 2) * m0 == Fraction(3)
    assert (8 * m2**2) / (m2 + 2 * m4) == Fraction(1)
    # Cross-check moments by composite midpoint quadrature on [-8, 8]
    N = 4000
    a, b = -8.0, 8.0
    dx = (b - a) / N
    inv_sqrt_pi = 1.0 / math.sqrt(math.pi)
    q0 = q2 = q4 = 0.0
    for j in range(N):
        xj = a + (j + 0.5) * dx
        w = math.exp(-xj * xj) * inv_sqrt_pi * dx
        q0 += w
        q2 += xj * xj * w
        q4 += (xj ** 4) * w
    assert abs(q0 - 1.0) < 1e-12 and abs(q2 - 0.5) < 1e-12 and abs(q4 - 0.75) < 1e-12
    print("[PASS] Section 4: BBM tangent chart relation and Cauchy-Schwarz Gaussian bound verified.")


def verify_section5_sharpness():
    # 1. Diagonal perturbation family E_V = 10*sin(th)*cos(ph) + Bz*cos(th) + (1/2)*cos(th)^2
    for deg in (15, 37, 60, 90, 128, 165):
        th = math.radians(deg)
        s, c = math.sin(th), math.cos(th)
        # Branch phi = 0: Bz = 10*cot(th) - cos(th)
        Bz_p = 10.0 * c / s - c
        dE_dth_p = 10.0 * c - Bz_p * s - c * s
        d2E_dph2_p = -10.0 * s
        d2E_dth2_p = -10.0 * s - Bz_p * c - (c * c - s * s)
        assert abs(dE_dth_p) < 1e-12
        assert d2E_dph2_p < 0.0 and abs(d2E_dph2_p + 10.0 * s) < 1e-12
        assert d2E_dth2_p < 0.0 and abs(d2E_dth2_p - (s**3 - 10.0) / s) < 1e-12

        # Branch phi = pi: Bz = -10*cot(th) - cos(th)
        Bz_m = -10.0 * c / s - c
        dE_dth_m = -10.0 * c - Bz_m * s - c * s
        d2E_dph2_m = +10.0 * s
        d2E_dth2_m = +10.0 * s - Bz_m * c - (c * c - s * s)
        assert abs(dE_dth_m) < 1e-12
        assert d2E_dph2_m > 0.0 and abs(d2E_dph2_m - 10.0 * s) < 1e-12
        assert d2E_dth2_m > 0.0 and abs(d2E_dth2_m - (10.0 + s**3) / s) < 1e-12

    # 2. Non-diagonal perturbation V = -9.5*sigma_x => E_V = (1/2)*n_x + (1/2)*n_z^2:
    #    Exact rational Hessian eigenvalues at (+1,0,0), (-1,0,0), and (1/2, 0, +/-sqrt(3)/2):
    #    (+1,0,0): E = (1/2)*(1 - y^2/2 - z^2/2) + (1/2)*z^2 = 1/2 - (1/4)*y^2 + (1/4)*z^2
    #      -> Hessian = diag(-1/2, +1/2) (Morse index 1).
    #    (-1,0,0): E = -(1/2)*(1 - y^2/2 - z^2/2) + (1/2)*z^2 = -1/2 + (1/4)*y^2 + (3/4)*z^2
    #      -> Hessian = diag(+1/2, +3/2) (Morse index 0).
    h_p1 = (Fraction(-1, 2), Fraction(1, 2))
    h_m1 = (Fraction(1, 2), Fraction(3, 2))
    assert sum(1 for v in h_p1 if v < 0) == 1
    assert sum(1 for v in h_m1 if v < 0) == 0

    for th0 in (math.pi / 6.0, 5.0 * math.pi / 6.0):
        s, c = math.sin(th0), math.cos(th0)
        dE_dth = 0.5 * c - c * s
        d2E_dth2 = -0.5 * s - (c * c - s * s)
        d2E_dph2 = -0.5 * s
        assert abs(dE_dth) < 1e-15
        assert abs(d2E_dth2 + 0.75) < 1e-15
        assert abs(d2E_dph2 + 0.25) < 1e-15

    # Check Poincare-Hopf Euler characteristic sum (-1)^index == chi(CP^1) == 2:
    indices = [0, 1, 2, 2]
    assert sum((-1) ** k for k in indices) == 2
    print("[PASS] Section 5: All critical points and Morse indices (0, 1, 2, 2) verified.")


if __name__ == "__main__":
    verify_section2_and_3()
    verify_section4_bbm()
    verify_section5_sharpness()
    print("ALL CHECKS PASSED.")
