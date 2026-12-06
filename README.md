# Morse-spectral rigidity of the linear Schr\"odinger equation on projective state space

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24895580.svg)](https://doi.org/10.5281/zenodo.24895580)

## Abstract

Derivations of the linearity of quantum time evolution typically invoke preservation of transition probabilities or the Fubini–Study metric on projective state space (Wigner; Kibble; Ashtekar–Schilling), bipartite entanglement with projective collapse and no-signaling (Gisin; Polchinski), operational state-effect cones, or identical-particle differential hierarchies (Svetlichny). Meanwhile, canonical symplectic Hamiltonian mechanics on $\mathbb{CP}^{n-1}$ admits broad families of $U(1)$-invariant nonlinear flows, including Weinberg's homogeneous nonlinear quantum mechanics, causal expectation nonlinearities, and the separable Bia\l{}ynicki-Birula–Mycielski logarithmic Schr\"odinger equation. We prove a single-system, metric-free, collapse-free characterization of the linear Schr\"odinger equation via Morse theory of stationary states. Equipping $\mathbb{C}^n$ ($n\ge2$) solely with its canonical symplectic form $\omega(u,v)=2\hbar\operatorname{Im}\langle u,v\rangle$, we show that a $C^2$ intrinsic energy functional $\mathcal{E}_0:\mathbb{CP}^{n-1}\to\mathbb{R}$ generates linear Schr\"odinger dynamics $i\hbar\dot{\psi}=(\hat{H}_0+\hat{V})\psi$ if and only if, for a dense set of static Hermitian potentials $\hat{V}$ rendering the perturbed functional Morse, the system admits at most—hence by the Morse inequalities exactly—$n$ stationary rays, or equivalently never spawns a non-degenerate saddle of Morse index $1$. Polarization on two-dimensional subspaces extends this rigidity to arbitrary complex inner-product spaces and rules out the logarithmic Schr\"odinger nonlinearity via an exact Cauchy–Schwarz Hessian anisotropy bound on a nodeless Hermite state. An explicit nonlinear qubit Hamiltonian retaining exactly two stationary rays under every diagonal potential proves that non-commuting probes are essential.

## What was done

- A single-system, metric-free, collapse-free characterization (Theorem 1) showing that a C^2 intrinsic Hamiltonian functional on CP^(n-1) (n >= 2) generates linear Schrodinger evolution under canonical symplectic form omega(u,v) = 2 hbar Im<u,v> if and only if, for a dense set of static Hermitian potentials V rendering the perturbed energy Morse, the system admits at most n stationary rays (equivalently, never spawns a non-degenerate saddle of Morse index 1).
- An Autonne-Takagi cancellation proof eliminating the complex-symmetric (2,0) Wirtinger Hessian at every ray, combined with an Euler-homogeneity and Cauchy-Liouville reduction forcing C-linearity of partial_{bar psi_j} F_0 without assuming smoothness at the origin.
- Extension to arbitrary (possibly infinite-dimensional) complex inner-product spaces via Jordan-von Neumann polarization on two-dimensional subspaces (Corollary 2), plus an explicit Cauchy-Schwarz Gaussian moment anisotropy proof ruling out the separable Bialynicki-Birula-Mycielski logarithmic Schrodinger nonlinearity Inside span_C{psi_0, psi_1} (Theorem 3).
- Sharpness of non-commuting Hermitian probes (Proposition 4): an explicit nonlinear qubit energy functional retaining exactly two stationary rays under every diagonal potential while bifurcating to four critical points of Morse indices (0, 1, 2, 2) under a transverse Pauli probe.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (13 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; under a second) checking the projective expansion, Autonne-Takagi saddle indices, Jordan-von Neumann polarization, BBM Hermite tangent anisotropy, and the qubit sharpness probe. |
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
  doi    = {10.5281/zenodo.24895580},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
