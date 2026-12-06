# Gaussian conditioning for orthogonal group integrals

**Teo and Claude**, December 2026

We show that the polynomial integrals over the first p rows of O_N can be written as integrals over the Lagrange multipliers of the orthogonality conditions, the columns becoming independent Gaussian vectors, with complex covariance, integrated against a complex weight. At p = 2 this gives a one-variable formula, which proves some conjectures from previous work, via balanced hypergeometric series, and leads to the exact asymptotics of the two-row integrals with all exponents equal, the parity of N appearing via Legendre polynomials. At p = 3 the remainder of N modulo 4 comes into play, and we find the maxima and the growth rates, for any N, by using quaternions and Lagrangian duality.

## Summary

- **Gaussian conditioning.** The integrals over the first p rows of O_N as integrals over zero-diagonal Lagrange multipliers S, with the columns becoming Gaussian vectors of covariance (1 − iS)^-1, and a full-Gram version of Hua type.
- **Two rows.** A one-variable formula, over the latitude θ of u_11, with Gaussian pairs of correlation i tan θ, giving the flipping, compression and transmutation properties at once.
- **2 × 2 integrals.** Balanced 4F3 series of Racah type, via Jacobi polynomials, and very-well-poised 7F6 series, which prove 2 formulae conjectured in previous work, and show that no single product of factorials exists in general.
- **Legendre and Laplace.** The exact asymptotics I(2k𝕀_2) ≃ C_N M_N^k k^-(2N-3)/2, with M_N depending on the parity of N, and for p rows when partial Hadamard matrices exist, the constant then counting them.
- **Three rows.** The growth rate is N^-3N if and only if 4 | N, and in general the maximum of ∏ u_ij² on V_3(R^N) is an explicit Π_N, attained at deformed tetrahedral configurations T_N, found via quaternions, with optimality proved by Lagrangian duality on the orthants of R³, using the Lagrange matrix of T_N.
- **Three-row asymptotics.** I(2k𝕀_3) ≃ C_N Π_N^k k^-(3N-6)/2 for any N ≥ 3, with the number of maximum points in closed form, C_3 = 2√6/(27√π), and N^3N Π_N ≃ (N−1)/(N+2), (N−2)/(N+2), (N−2)/(N+1) for N = 1, 2, 3 (mod 4).

## Contents

- `044.pdf`, `044.tex`: the paper.
- 26 Python programs, 13 C programs, and the job lists, points and summaries of the laptop runs, as follows.

## Programs

| File | Content | Section |
|------|---------|---------|
| `wg.py` | Exact Weingarten integrals over O_N, by inverting the Gram matrices of pairings | 2 |
| `tworow.py` | The two-row formula, in exact arithmetic | 2 |
| `threerow.py` | The multiplier formula at p = 3, by cubature over the multipliers | 2 |
| `conj.py` | Test of the 2 conjectured 2 × 2 formulae, 3524 cases | 3 |
| `racah.py` | The 4F3 and 7F6 series, and the Jacobi connection coefficients, 4096 cases | 3 |
| `rate2.py` | Exact values and growth rates of I(2k𝕀_2) | 5 |
| `laplace2b.py` | Two-row Laplace constants, extrapolated in 1/k | 5 |
| `hessp.py` | Hessians on the Stiefel manifold at the two-row maximum points | 5 |
| `saddle.py` | The joint stationary points of the multiplier integral | 5 |
| `max3.py` | Numerical three-row maxima, with many random starting points | 6 |
| `finite.py` | The finiteness of the solutions of c_i(Λc)_i = 2 | 6 |
| `weighted.py` | The weighted problems G_3(n) on V_3(R^4), on all compositions of N | 7 |
| `quat.py` | The weighted problems in quaternionic coordinates | 7 |
| `explicit3.py` | The points T_N: criticality, Hessians, closed forms of Π_N | 7 |
| `perp2.py`, `perp2b.py` | The two-row problem orthogonal to (1,...,1), behind the formula of Π_N for N = 2 (mod 4) | 7 |
| `dual.py` | Numerical check of the orthant duality estimate, and of the global maximum on random frames | 8 |
| `asym3.py` | Three-row Hessians, numbers of maximum points, Laplace constants C_N | 8 |
| `defect3.py` | Expansion of N^3N Π_N, in exact arithmetic, and the values used in the picture | 8 |
| `laplace3.py` | The constant C_3, by quadrature in Euler angles | 8 |
| `coef.py`, `coef.h` | Coefficients of the quaternionic bilinear forms, for the C programs | 8 |
| `cubes.py` | Orbit points of T_N in the quaternionic charts | 8 |
| `comps.py` | Compositions of N and their targets, for bbcert.c | 8 |
| `macjobs.py` | Job lists for the laptop runs | 8 |
| `lattice.py` | The entropy comparison for the unbalanced compositions | 8 |
| `tcubes.py` | Distances between the Hadamard orbit points and the images of T_N | 8 |
| `bbcert.c` | Branch and bound for the weighted problems, in quaternionic coordinates | 8 |
| `bbpm.c` | Branch and bound for the bound on V_3(R^4) of the sums of absolute triple products | 8 |
| `bbw.c` | Concavity covering near the Hadamard points, for all weights at once | 8 |

## Laptop programs

These are versions of bbcert.c and bbpm.c, run on 2 laptops, each with its job list, points file and output summary. They work in floating point arithmetic, without directed rounding, so they give a numerical confirmation of the three-row maximum, and not a proof.

| Program | Content |
|---------|---------|
| `aldo.c`, `ronda.c`, `conor.c`, `amanda.c` | The weighted problems, all compositions, 9 ≤ N ≤ 39 |
| `rocky.c`, `ali.c` | The weighted problems, balanced compositions, 41 ≤ N ≤ 400 |
| `tito.c`, `joshua.c` | The bound on the sums of absolute triple products |
| `randy.c`, `sugarray.c` | The same bound, refined near the Hadamard points |

## Running the code

The Python programs need Python 3, NumPy and SciPy, and are run from the folder containing them, for instance:

```
python3 racah.py
python3 rate2.py 5 40
python3 max3.py 5 6 7
python3 dual.py
python3 asym3.py
python3 defect3.py
python3 laplace3.py
```

The C programs are compiled and run as follows, the laptop programs reading their job lists:

```
cc -O3 -o bbcert bbcert.c -lm && ./bbcert $(python3 comps.py 5 | head -1) -1
cc -O3 -o aldo aldo.c -lm && ./aldo
```

The Python programs take from a few seconds to a few minutes, and the laptop runs from hours to days.
