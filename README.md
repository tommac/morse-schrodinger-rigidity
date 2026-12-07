# Morse-spectral rigidity of the linear Schr\"odinger equation on projective state space

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24946457.svg)](https://doi.org/10.5281/zenodo.24946457)

## Abstract

Dynamical derivations of the linearity of quantum time evolution typically assume that the flow preserves transition probabilities or the Fubini–Study metric on projective state space (Wigner; Kibble; Ashtekar–Schilling), invoke bipartite entanglement with projective collapse and no-signaling (Gisin; Polchinski), use operational state-effect cones, or rely on identical-particle hierarchies (Svetlichny). Within standard complex projective Hilbert kinematics, however, canonical symplectic mechanics on $\mathbb{CP}^{n-1}$ admits broad $U(1)$-invariant nonlinear flows, including Weinberg's homogeneous nonlinear quantum mechanics, expectation nonlinearities, and the Bia\l{}ynicki-Birula–Mycielski logarithmic Schr\"odinger equation. Taking $\mathbb{C}^n$ ($n\ge2$) with canonical symplectic form $\omega(u,v)=2\hbar\operatorname{Im}\langle u,v\rangle$, the homogeneous lift $F_0(\psi)=\|\psi\|^2\mathcal{E}_0([\psi])$, and additive coupling to all static Hermitian expectation probes $\hat{V}\in\operatorname{Herm}(\mathbb{C}^n)$ as inputs—without assuming dynamical metric preservation, collapse, or composite systems—we prove that $\mathcal{E}_0\in C^2(\mathbb{CP}^{n-1},\mathbb{R})$ generates linear lifted Schr\"odinger dynamics $i\hbar\dot{\psi}=(\hat{H}_0+\hat{V})\psi$ if and only if, on a dense Morse set of probes $\hat{V}$, the perturbed energy admits at most (hence exactly) $n$ stationary rays, or equivalently never admits a non-degenerate saddle of Morse index $1$. Polarization on two-dimensional subspaces yields an algebraic sesquilinear form on pre-Hilbert domains, while a local $2$-jet saddle lemma exposes an index-$1$ saddle of the restricted two-mode logarithmic Schr\"odinger energy on a nodeless Hermite patch. An explicit nonlinear qubit energy retaining two stationary rays under every diagonal probe shows that one commuting probe family does not suffice.

## What was done

- A finite-dimensional characterization (Theorem 1): taking complex projective Hilbert kinematics on C^n (n >= 2) with canonical symplectic form omega(u,v) = 2 hbar Im<u,v>, the degree-(1,1) homogeneous lift F_0(psi) = ||psi||^2 E_0([psi]), and additive coupling to static Hermitian expectation probes V in Herm(C^n) as inputs—without assuming dynamical Fubini-Study metric preservation, wavefunction collapse, or composite systems—F_0 is a Hermitian quadratic form <psi, H_0 psi> (generating linear lifted Schrodinger evolution) if and only if E_0 + <V> admits at most n stationary rays on a dense Morse set of probes (equivalently, never admits a non-degenerate saddle of Morse index 1), with direct hypothesis-level comparisons to Kuiper tight immersions and projective Killing potentials (Remark 2).
- A standalone local 2-jet saddle-exposure lemma (Lemma 2) using the Autonne-Takagi factorization (with antilinear involution J x = S conj(x) / sigma) to turn any nonzero complex-symmetric (2,0) Wirtinger Hessian into a persistent non-degenerate critical point of Morse index 1, paired with a Wirtinger-Euler-Cauchy linearity reduction on C^n \ {0} requiring no smoothness of F_0 at 0.
- Separate treatment of infinite-dimensional and two-mode consequences: algebraic Jordan-von Neumann polarization to a unique Hermitian sesquilinear form B on arbitrary pre-Hilbert domains (Corollary 3 and Remark 4), and local exposure of an index-1 saddle for the two-mode restriction of the Bialynicki-Birula-Mycielski logarithmic Schrodinger energy on a nodeless Hermite patch under projected Herm(W) probes via (d_u^2 - d_v^2) E(0) = 4 Re S_11 != 0 (Theorem 4 and Remark 6).
- Insufficiency of a fixed commuting probe family (Proposition 5): an explicit nonlinear qubit energy on CP^1 retaining exactly two non-degenerate stationary rays under every diagonal probe diag(v_1, v_2) while bifurcating to four critical points of Morse indices (0, 1, 2, 2) under a transverse Pauli probe.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (15 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 regression and algebraic-identity suite (standard library only; under a second) checking the formal power-series probe expansion over Q[v0,eta_re,v_perp,r2][[t]]/(t^5), Autonne-Takagi Q(i) involution (including repeated singular values), 18-variable symbolic Jordan-von Neumann polarization, BBM Q[x] polynomial division and Gaussian moment recursion + quadrature, and exact rational qubit Hessians. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026morseschrodinger,
  author = {Maciejewski, Tom},
  title  = {Morse-spectral rigidity of the linear {Schr}\"odinger equation on projective state space},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.24946457},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
