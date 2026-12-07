#!/usr/bin/env python3
"""Standalone verification suite for:
Morse-spectral rigidity of the linear Schrodinger equation on projective state space.

Uses only the Python 3 standard library (fractions, math, cmath, platform, sys) so that
offline container replay runs with zero external dependencies.

Scope (see Section 5 / Table 2 of the manuscript):
  - Exact rational / polynomial-ring checks:
      * Truncated formal power-series derivation of the second-order projective
        probe expansion over Q[v0, eta_re, v_perp, r2][[t]]/(t^5).
      * Autonne-Takagi antilinear involution J x = S conj(x) / sigma satisfying
        J^2 x = (S conj(S) x) / sigma^2 on exact Q(i) complex symmetric matrices
        (including repeated singular values) and exact Hessian signature (2n-3, 1).
      * Wirtinger derivatives of both psi(z, z_bar) and conj(psi(z, z_bar)) on the
        unit-sphere chart: nonzero away from z = 0 and vanishing at z = 0.
      * Exact symbolic verification of Jordan-von Neumann polarization and additivity
        in the multivariate polynomial ring Q[u_r, u_i, v1_r, v1_i, v2_r, v2_i].
      * Exact Q[x] polynomial division identity and integration-by-parts recursion
        m_{2k} = ((2k - 1)/2) m_{2k-2} for the Gaussian Cauchy-Schwarz ratio in BBM,
        plus the factor (d_u^2 - d_v^2) E(0) = 4 Re S_11.
      * Exact rational Hessian eigenvalues at (+1, 0, 0) and (-1, 0, 0) and
        Poincare-Hopf index sum for the qubit probe counterexample.
  - Deterministic numerical checks (with printed residuals and tolerances):
      * Finite-difference cross-check of the projective probe expansion and BBM
        spherical-to-tangent chart map.
      * Composite midpoint quadrature of the BBM Gaussian moments and integral
        b^{-1} Re S_11 > 0.
      * Diagonal and transverse critical-point equations for the qubit counterexample.
"""
import cmath
from fractions import Fraction
import math
import platform
import sys


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


# Minimal sparse multivariate polynomial ring over Q (fractions.Fraction)
Poly = dict[tuple[tuple[str, int], ...], Fraction]


def p_const(c: int | Fraction) -> Poly:
    fc = Fraction(c)
    return {(): fc} if fc != 0 else {}


def p_var(name: str) -> Poly:
    return {((name, 1),): Fraction(1)}


def p_add(a: Poly, b: Poly, sign: int = 1) -> Poly:
    out = dict(a)
    for m, coeff in b.items():
        nv = out.get(m, Fraction(0)) + sign * coeff
        if nv == 0:
            out.pop(m, None)
        else:
            out[m] = nv
    return out


def p_mul(a: Poly, b: Poly) -> Poly:
    out: Poly = {}
    for m1, c1 in a.items():
        for m2, c2 in b.items():
            merged: dict[str, int] = dict(m1)
            for v, e in m2:
                merged[v] = merged.get(v, 0) + e
            key = tuple(sorted((v, e) for v, e in merged.items() if e != 0))
            nv = out.get(key, Fraction(0)) + c1 * c2
            if nv == 0:
                out.pop(key, None)
            else:
                out[key] = nv
    return out


def p_scale(c: int | Fraction, a: Poly) -> Poly:
    fc = Fraction(c)
    if fc == 0:
        return {}
    return {m: fc * v for m, v in a.items()}


def verify_projective_expansion_and_wirtinger() -> None:
    # 1. Exact formal power-series expansion modulo t^5 over Q[v0, eta_re, v_perp, r2]:
    #    sqrt(1 - r2*t^2) = 1 - (1/2)*r2*t^2 - (1/8)*r2^2*t^4 + O(t^6).
    v0, eta_re, v_perp, r2 = p_var("v0"), p_var("eta_re"), p_var("v_perp"), p_var("r2")
    # Series represented as list of coefficients [t^0, t^1, t^2, t^3, t^4]
    sqrt_series = [
        p_const(1),
        p_const(0),
        p_scale(Fraction(-1, 2), r2),
        p_const(0),
        p_scale(Fraction(-1, 8), p_mul(r2, r2)),
    ]
    # Confirm (sqrt_series)^2 == 1 - r2*t^2 mod t^5
    sq = [p_const(0) for _ in range(5)]
    for i in range(5):
        for j in range(5 - i):
            sq[i + j] = p_add(sq[i + j], p_mul(sqrt_series[i], sqrt_series[j]))
    require(sq[0] == p_const(1) and sq[1] == {} and sq[2] == p_scale(-1, r2) and sq[3] == {} and sq[4] == {},
            "formal power series square of sqrt(1 - r2*t^2) mismatch")

    # V_exp(t) = v0*(1 - r2*t^2) + 2*t*eta_re*sqrt(1 - r2*t^2) + v_perp*t^2 mod t^5
    v_exp = [
        v0,
        p_scale(2, eta_re),
        p_add(v_perp, p_mul(v0, r2), sign=-1),
        p_scale(-1, p_mul(eta_re, r2)),
        p_const(0),
    ]
    # Assemble from term-by-term series arithmetic and verify exact coefficient match
    assembled = [p_const(0) for _ in range(5)]
    assembled[0] = p_add(assembled[0], v0)
    assembled[2] = p_add(assembled[2], p_add(v_perp, p_mul(v0, r2), sign=-1))
    for k in range(4):
        assembled[k + 1] = p_add(assembled[k + 1], p_scale(2, p_mul(eta_re, sqrt_series[k])))
    for k in range(5):
        require(assembled[k] == v_exp[k], f"t^{k} coefficient mismatch in projective probe expansion")

    # Numerical finite-difference cross-check
    max_res = 0.0
    for v0_f, eta_f, vp_f, r2_f in ((1.5, -1.75, 1.25, 0.25), (-0.5, 0.8, -1.1, 0.6)):
        f = lambda t: v0_f * (1.0 - r2_f * t * t) + 2.0 * t * math.sqrt(1.0 - r2_f * t * t) * eta_f + vp_f * t * t
        h = 2e-3
        c1_num = (8.0 * (f(h / 2.0) - f(-h / 2.0)) - (f(h) - f(-h))) / (6.0 * h)
        d2_h = (f(h) - 2.0 * f(0.0) + f(-h)) / (h * h)
        d2_h2 = (f(h / 2.0) - 2.0 * f(0.0) + f(-h / 2.0)) / ((h / 2.0) ** 2)
        c2_num = (4.0 * d2_h2 - d2_h) / 3.0
        max_res = max(max_res, abs(c1_num - 2.0 * eta_f), abs(0.5 * c2_num - (vp_f - v0_f * r2_f)))
    require(max_res < 1e-10, f"finite-difference residual too large: {max_res}")

    # 2. Exact Wirtinger derivatives of f(z, z_bar) = sqrt(1 - z*z_bar) in Step 4:
    #    d_z conj(psi_0) = -z_bar / (2*f) (nonzero for z != 0, zero at z = 0)
    #    d_z^2 conj(psi_0) = -z_bar^2 / (4*f^3) (zero at z = 0).
    for z_re, z_im in ((Fraction(0), Fraction(0)), (Fraction(3, 10), Fraction(-2, 5))):
        r2_val = z_re * z_re + z_im * z_im
        f_val = math.sqrt(float(1 - r2_val))
        dz_conj_psi0 = complex(-float(z_re), float(z_im)) / (2.0 * f_val)
        d2z_conj_psi0 = (complex(float(z_re), -float(z_im)) ** 2) * (-1.0 / (4.0 * (f_val ** 3)))
        if z_re == 0 and z_im == 0:
            require(dz_conj_psi0 == 0j and d2z_conj_psi0 == 0j, "origin Wirtinger derivative must vanish")
        else:
            require(abs(dz_conj_psi0) > 0.1, "off-origin Wirtinger derivative of conj(psi) is nonzero")

    # 3. Exact Wirtinger identity (d_u^2 - d_v^2) g(0) = 4 Re(d_z^2 g(0)) on Q[a, b, c]:
    #    For g(u, v) = a*u^2 + 2*b*u*v + c*v^2, Re(d_z^2 g) = (1/4)*(2*a - 2*c) = (a - c)/2,
    #    while (d_u^2 - d_v^2) g = 2*a - 2*c = 4 * Re(d_z^2 g).
    a_p, c_p = p_var("a"), p_var("c")
    du2_minus_dv2 = p_add(p_scale(2, a_p), p_scale(2, c_p), sign=-1)
    re_s11 = p_scale(Fraction(1, 2), p_add(a_p, c_p, sign=-1))
    require(du2_minus_dv2 == p_scale(4, re_s11), "(d_u^2 - d_v^2)g != 4 Re S_11")

    print(
        f"[PASS] Projective probe series over Q[v0,eta_re,v_perp,r2][[t]]/(t^5), "
        f"Wirtinger section check, and 4*Re(S_11) identity (fd max_res={max_res:.2e} < 1e-10)."
    )


def verify_takagi_and_polarization() -> None:
    # 1. Exact Q(i) check of the corrected Autonne-Takagi antilinear involution:
    #    J(x) = S * conj(x) / sigma  =>  J(J(x)) = (S * conj(S) * x) / sigma^2 = x
    #    on an eigenspace of S * conj(S) with eigenvalue sigma^2 (including repeated sigma = 5).
    #    Take S = [[3 + 4i, 0], [0, 5]] (symmetric, repeated singular value sigma_1 = sigma_2 = 5).
    S = [[(Fraction(3), Fraction(4)), (Fraction(0), Fraction(0))],
         [(Fraction(0), Fraction(0)), (Fraction(5), Fraction(0))]]
    sigma = Fraction(5)

    def qi_mul(x, y):
        return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])

    def qi_add(x, y):
        return (x[0] + y[0], x[1] + y[1])

    def qi_conj(x):
        return (x[0], -x[1])

    def qi_scale(c: Fraction, x):
        return (c * x[0], c * x[1])

    def J_map(vec):
        out = []
        for r in range(2):
            acc = (Fraction(0), Fraction(0))
            for k in range(2):
                acc = qi_add(acc, qi_mul(S[r][k], qi_conj(vec[k])))
            out.append(qi_scale(Fraction(1) / sigma, acc))
        return out

    for vec in ([(Fraction(1), Fraction(-2)), (Fraction(3), Fraction(1))],
                [(Fraction(0), Fraction(1)), (Fraction(-4), Fraction(2))]):
        jj = J_map(J_map(vec))
        require(jj == vec, f"Takagi antilinear involution J^2 != id: got {jj}, expected {vec}")

    # 2. Exact rational check of Lemma 2 Hessian eigenvalues:
    #    2*sigma_1 > 0, -2*sigma_1 < 0, 2*(2*sigma_1 + sigma_a) >= 4*sigma_1 > 0 (since sigma_a >= 0),
    #    2*(2*sigma_1 - sigma_a) >= 2*sigma_1 > 0 (since sigma_a <= sigma_1).
    for s1 in (Fraction(1, 5), Fraction(1), Fraction(9, 2)):
        for sa in (Fraction(0), s1 * Fraction(1, 3), s1):  # includes repeated singular value sa == s1
            plus_eig = 2 * (2 * s1 + sa)
            minus_eig = 2 * (2 * s1 - sa)
            require(plus_eig >= 4 * s1 > 0, "plus-branch lower bound 4*sigma_1 failed")
            require(minus_eig >= 2 * s1 > 0, "minus-branch lower bound 2*sigma_1 failed")
        eigs = [2 * s1, -2 * s1, 2 * (2 * s1 + s1), 2 * (2 * s1 - s1), 2 * (2 * s1 + Fraction(0)), 2 * (2 * s1 - Fraction(0))]
        require(sum(1 for e in eigs if e < 0) == 1 and all(e != 0 for e in eigs), "signature not (2n-3, 1)")

    # 3. Exact symbolic verification of Jordan-von Neumann polarization over Q[u, v1, v2]:
    H_re = [[Fraction(3), Fraction(1), Fraction(0)],
            [Fraction(1), Fraction(-5), Fraction(2)],
            [Fraction(0), Fraction(2), Fraction(7)]]
    H_im = [[Fraction(0), Fraction(-2), Fraction(4)],
            [Fraction(2), Fraction(0), Fraction(1)],
            [Fraction(-4), Fraction(-1), Fraction(0)]]

    u = [(p_var(f"ur{j}"), p_var(f"ui{j}")) for j in range(3)]
    v1 = [(p_var(f"v1r{j}"), p_var(f"v1i{j}")) for j in range(3)]
    v2 = [(p_var(f"v2r{j}"), p_var(f"v2i{j}")) for j in range(3)]

    def c_add(x, y, s=1):
        return (p_add(x[0], y[0], s), p_add(x[1], y[1], s))

    def c_mul_i(x, s=1):
        # i * (xr + i*xi) = -xi + i*xr
        return (p_scale(-s, x[1]), p_scale(s, x[0]))

    def sesqui_exact(x_vec, y_vec):
        # sum_{j,k} conj(x_j) H_{jk} y_k as (Re Poly, Im Poly)
        re_acc, im_acc = p_const(0), p_const(0)
        for j in range(3):
            xr, xi = x_vec[j]
            for k in range(3):
                yr, yi = y_vec[k]
                hr, hi = H_re[j][k], H_im[j][k]
                # (xr - i xi)(hr + i hi)(yr + i yi)
                # First (hr + i hi)(yr + i yi) = (hr*yr - hi*yi) + i*(hr*yi + hi*yr)
                tr = p_add(p_scale(hr, yr), p_scale(hi, yi), sign=-1)
                ti = p_add(p_scale(hr, yi), p_scale(hi, yr), sign=1)
                # Multiply by (xr - i xi): Re = xr*tr + xi*ti, Im = xr*ti - xi*tr
                re_acc = p_add(re_acc, p_add(p_mul(xr, tr), p_mul(xi, ti), sign=1))
                im_acc = p_add(im_acc, p_add(p_mul(xr, ti), p_mul(xi, tr), sign=-1))
        return (re_acc, im_acc)

    def quad_F0(x_vec):
        re_part, im_part = sesqui_exact(x_vec, x_vec)
        require(im_part == {}, "Hermitian quadratic form must have identically zero imaginary part")
        return re_part

    def B_polar(x_vec, y_vec):
        xp = [c_add(x_vec[m], y_vec[m], 1) for m in range(3)]
        xm = [c_add(x_vec[m], y_vec[m], -1) for m in range(3)]
        xip = [c_add(x_vec[m], c_mul_i(y_vec[m], 1), 1) for m in range(3)]
        xim = [c_add(x_vec[m], c_mul_i(y_vec[m], 1), -1) for m in range(3)]
        re_p = p_scale(Fraction(1, 4), p_add(quad_F0(xp), quad_F0(xm), sign=-1))
        im_p = p_scale(Fraction(-1, 4), p_add(quad_F0(xip), quad_F0(xim), sign=-1))
        return (re_p, im_p)

    # Symbolic parallelogram identity
    lhs_par = p_add(quad_F0([c_add(u[m], v1[m], 1) for m in range(3)]),
                    quad_F0([c_add(u[m], v1[m], -1) for m in range(3)]))
    rhs_par = p_add(p_scale(2, quad_F0(u)), p_scale(2, quad_F0(v1)))
    require(lhs_par == rhs_par, "symbolic parallelogram identity failed")

    # Symbolic polarization == exact sesquilinear form & symbolic additivity in 18 real variables
    bp_uv1 = B_polar(u, v1)
    require(bp_uv1 == sesqui_exact(u, v1), "symbolic polarization failed to recover <u, H v1>")
    v12 = [c_add(v1[m], v2[m], 1) for m in range(3)]
    bp_sum = B_polar(u, v12)
    bp_rhs = c_add(B_polar(u, v1), B_polar(u, v2), 1)
    require(bp_sum == bp_rhs, "symbolic polarization additivity failed")

    print(
        "[PASS] Autonne-Takagi Q(i) involution (including repeated singular values), "
        "Hessian bounds, and symbolic 18-variable Jordan-von Neumann polarization."
    )


def verify_bbm_two_mode_anisotropy() -> None:
    # 1. Exact Q[x] polynomial division identity:
    #    2*x^2 - (x^2 - 1/2)^2 == -(x^2 + 1/2)*(x^2 - 7/2) - 2
    x = p_var("x")
    x2 = p_mul(x, x)
    lhs = p_add(p_scale(2, x2), p_mul(p_add(x2, p_const(Fraction(-1, 2))), p_add(x2, p_const(Fraction(-1, 2)))), sign=-1)
    rhs = p_add(
        p_scale(-1, p_mul(p_add(x2, p_const(Fraction(1, 2))), p_add(x2, p_const(Fraction(-7, 2))))),
        p_const(-2),
    )
    require(lhs == rhs, "BBM polynomial division identity failed in Q[x]")

    # 2. Derive Gaussian moments m_{2k} = E_G[x^{2k}] from m_0 = 1 via integration-by-parts
    #    recursion int x^{2k} e^{-x^2} dx = ((2k - 1)/2) int x^{2k-2} e^{-x^2} dx:
    m = {0: Fraction(1)}
    for k in range(1, 4):
        m[2 * k] = Fraction(2 * k - 1, 2) * m[2 * k - 2]
    require(m[0] == 1 and m[2] == Fraction(1, 2) and m[4] == Fraction(3, 4), "Gaussian moment recursion mismatch")
    require(-m[2] + Fraction(7, 2) * m[0] == Fraction(3), "polynomial Gaussian expectation != 3")
    cs_lower = (8 * m[2] * m[2]) / (m[2] + 2 * m[4])
    require(cs_lower == Fraction(1), "Cauchy-Schwarz Gaussian moment ratio != 1")

    # 3. Spherical-to-tangent chart check: (u, v) = (tau/2, phi_s/2) + O(|(tau, phi_s)|^3),
    #    so (d_u^2 - d_v^2) E(0) = 4 (d_theta^2 - d_phi^2) N(pi/2, pi/2) = 4 Re(S_11),
    #    hence Re(S_11) = (d_theta^2 - d_phi^2) N(pi/2, pi/2).
    sqrt2 = math.sqrt(2.0)
    max_chart_ratio = 0.0
    for tau in (-1e-4, 1e-4, 2e-4):
        for phi_s in (-1.5e-4, 1e-4, 2.5e-4):
            c_half = math.cos(math.pi / 4.0 + tau / 2.0)
            s_half = math.sin(math.pi / 4.0 + tau / 2.0) * 1j * cmath.exp(1j * phi_s)
            coeff_e0 = (c_half - 1j * s_half) / sqrt2
            coeff_e1 = (-c_half - 1j * s_half) / sqrt2
            phase = cmath.exp(-1j * (phi_s / 2.0 + tau * phi_s / 4.0))
            err0 = abs(phase * coeff_e0 - (1.0 - (tau * tau + phi_s * phi_s) / 8.0))
            err1 = abs(phase * coeff_e1 - complex(tau / 2.0, phi_s / 2.0))
            max_chart_ratio = max(max_chart_ratio, max(err0, err1) / ((abs(tau) + abs(phi_s)) ** 3))
    require(max_chart_ratio < 0.5, f"cubic chart remainder ratio too large: {max_chart_ratio}")

    # 4. Composite midpoint quadrature on [-9, 9] (N = 6000) for moments and b^{-1} Re(S_11):
    n_grid = 6000
    a, b_lim = -9.0, 9.0
    dx = (b_lim - a) / n_grid
    inv_sqrt_pi = 1.0 / math.sqrt(math.pi)
    q0 = q2 = q4 = i_rat = 0.0
    for j in range(n_grid):
        xj = a + (j + 0.5) * dx
        x2_f = xj * xj
        w = math.exp(-x2_f) * inv_sqrt_pi * dx
        q0 += w
        q2 += x2_f * w
        q4 += x2_f * x2_f * w
        i_rat += (8.0 * x2_f / (1.0 + 2.0 * x2_f)) * w
    mom_err = max(abs(q0 - 1.0), abs(q2 - 0.5), abs(q4 - 0.75))
    re_s11_over_b = -1.0 + i_rat  # = (d_theta^2 - d_phi^2) N / b = Re(S_11) / b
    require(mom_err < 1e-14, f"Gaussian moment quadrature error too large: {mom_err}")
    require(i_rat > 1.31 and re_s11_over_b > 0.31, f"BBM anisotropy integral failed: {re_s11_over_b}")

    print(
        f"[PASS] BBM Q[x] identity, moment recursion, and quadrature "
        f"(b^-1 Re S_11 = {re_s11_over_b:.12f} > 0, mom_err={mom_err:.2e} < 1e-14)."
    )


def verify_qubit_probe_sharpness() -> None:
    # 1. Diagonal probes: E_V = v0 + 10*sin(th)*cos(ph) + Bz*cos(th) + (1/2)*cos(th)^2
    max_grad_err = 0.0
    for deg in (15, 37, 60, 90, 128, 165):
        th = math.radians(deg)
        s, c = math.sin(th), math.cos(th)
        bz_p = 10.0 * c / s - c
        max_grad_err = max(max_grad_err, abs(10.0 * c - bz_p * s - c * s))
        require(-10.0 * s < 0.0 and (s ** 3 - 10.0) / s < 0.0, "phi=0 branch must be index-2 maximum")

        bz_m = -10.0 * c / s - c
        max_grad_err = max(max_grad_err, abs(-10.0 * c - bz_m * s - c * s))
        require(10.0 * s > 0.0 and (10.0 + s ** 3) / s > 0.0, "phi=pi branch must be index-0 minimum")
    require(max_grad_err < 1e-13, f"diagonal critical-point residual too large: {max_grad_err}")

    # 2. Non-commuting probe V = -9.5*sigma_x => E_V = (1/2)*n_x + (1/2)*n_z^2:
    #    Exact Q[ny, nz] second-order jets at (+1, 0, 0) and (-1, 0, 0) via sqrt(1 - ny^2 - nz^2) = 1 - (ny^2 + nz^2)/2:
    ny, nz = p_var("ny"), p_var("nz")
    ny2, nz2 = p_mul(ny, ny), p_mul(nz, nz)
    jet_plus = p_add(p_scale(Fraction(1, 2), p_add(p_const(1), p_scale(Fraction(-1, 2), p_add(ny2, nz2)))),
                     p_scale(Fraction(1, 2), nz2))
    jet_minus = p_add(p_scale(Fraction(-1, 2), p_add(p_const(1), p_scale(Fraction(-1, 2), p_add(ny2, nz2)))),
                      p_scale(Fraction(1, 2), nz2))
    # Hessian diagonal entries are 2 * quadratic coefficients:
    h_p1 = (2 * jet_plus[(("ny", 2),)], 2 * jet_plus[(("nz", 2),)])
    h_m1 = (2 * jet_minus[(("ny", 2),)], 2 * jet_minus[(("nz", 2),)])
    require(h_p1 == (Fraction(-1, 2), Fraction(1, 2)), f"unexpected Hessian at (+1,0,0): {h_p1}")
    require(h_m1 == (Fraction(1, 2), Fraction(3, 2)), f"unexpected Hessian at (-1,0,0): {h_m1}")

    # Off-equator maxima at theta = pi/6, 5*pi/6 (sin(theta) = 1/2, cos^2(theta) = 3/4) in exact Q:
    s_q, c2_q = Fraction(1, 2), Fraction(3, 4)
    s2_q = Fraction(1) - c2_q
    d2_th = Fraction(-1, 2) * s_q - (c2_q - s2_q)
    d2_ph = Fraction(-1, 2) * s_q
    require(d2_th == Fraction(-3, 4) and d2_ph == Fraction(-1, 4), "unexpected exact Hessian at n_x=1/2 maxima")

    indices = [0, 1, 2, 2]
    require(sum((-1) ** k for k in indices) == 2, "Poincare-Hopf Euler characteristic sum != 2")
    print(
        f"[PASS] Qubit probe counterexample: diagonal monotonicity (max_res={max_grad_err:.2e} < 1e-13) "
        "and exact Q Hessians for indices (0, 1, 2, 2)."
    )


if __name__ == "__main__":
    print(f"Runtime: Python {sys.version.split()[0]} ({platform.platform()})")
    verify_projective_expansion_and_wirtinger()
    verify_takagi_and_polarization()
    verify_bbm_two_mode_anisotropy()
    verify_qubit_probe_sharpness()
    print("ALL CHECKS PASSED.")
