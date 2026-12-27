# Verification

All theorems, propositions, lemmas and corollaries of the paper are proved in its text. No proof uses a
computation. The programs here check closed forms exactly, and produce the numerical illustrations and the
evidence for the conjecture. All counts, quadratures and searches use floating-point arithmetic and are not
certified enclosures.

Run `make check` here. It needs a C compiler and `uv`, or set `PY` to a Python that has NumPy, SciPy, Numba and
SymPy. `make search SEED=9` repeats one run of the search for a varying ratio.

| Target     | Script                              | Output                                                 | What it supports                                                                                                                                                                       | Kind of evidence                    |
| ---------- | ----------------------------------- | ------------------------------------------------------ | -------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ----------------------------------- |
| `exact`    | `exact_identities.py`               | printed                                                | Speed limit and rank-one case, energy bands, threshold, 27/64 at ratio 1/9, the crossing point of the reversal, the square at the critical speed, the averaged generator of Appendix A | exact, a check of proved statements |
| `slow`     | `slow_aging_counts.py`              | `slow-aging-counts.txt`                                | Counts in a finite window for strong springs with p = 1, Figure 3(a)                                                                                                                   | numerical                           |
| `first`    | `first_return_counts.py`            | `first-return-counts.txt`, `.csv`                      | Fixed-axis counts at r = 0.30, Figure 3(b), and the statements about p = 1/100 and p = 10⁻⁸                                                                                            | numerical                           |
| `local`    | `local_counts.py`, `local_counts.c` | `local-counts.txt`                                     | Direct counts against the formula of Theorem 4.2, and the crossings near r = 0.72 and r = 6.6                                                                                          | numerical                           |
| `log`      | `log_term.py`                       | `log-term.txt`                                         | The coefficient of the logarithm in Proposition A.2, at ratio 1/9                                                                                                                      | numerical                           |
| `quartic`  | `quartic_limit.py`                  | `quartic-limit.txt`                                    | Convergence to the quartic oscillator of Theorem C.2, Figure 7(b)                                                                                                                      | numerical                           |
| `paths`    | `varying_ratio_search.py`           | `varying-ratio-search.txt`, `varying-ratio-paths.json` | Evidence for Conjecture 7.1. Evaluates the stored best path of every run again                                                                                                         | numerical search                    |
| `figures`  | `figure_data.py`                    | `figures/data/*.dat`                                   | The numbers behind every computed curve and marker                                                                                                                                     | numerical                           |
| `manifest` | `check_evidence.py`                 | `evidence.json`                                        | SHA-256 and size of the scripts, outputs and figure data                                                                                                                               | hashes                              |

## Methods

- **Strong springs.** The phase of the matrix solution is integrated with an eighth-order Runge–Kutta method at two
  tolerances. At selected strengths the count is compared with the negative inertia of a finite-difference matrix on
  three meshes, and for fixed axes with zeros of the Bessel function J₀. The window ends where the paper's bound
  gives at most two further returns.
- **First return.** The potential is replaced on each cell by its smaller and its larger endpoint value, with
  Dirichlet and Neumann cuts. The two counts bracket the exact one up to rounding, and they agree at every sampled p.
- **Local count.** The formula is a quadrature of the exact roots of the product of the two bands. The direct counts
  are negative pivots of a block factorization of a three-point discretization, on two meshes.
- **Logarithm.** The slowly varying phase is integrated, since the term is too small to show in whole-number counts.
- **Search.** A covariance-adapting evolution strategy varies the period, the ratio and the turning along
  log-periodic paths. Its result is a lower bound for the best threshold of the discretized problem, up to rounding,
  and says nothing about paths that it did not try. The path that a seed finds depends on the versions of the
  numerical libraries, so the best paths are stored and evaluated again.

## What a certificate would need

Interval arithmetic for the step-potential counts, for the quadrature with exact breakpoints, and an inertia count
with bounds on the discretization error. For the conjecture, an upper bound over all paths is missing, and a search
cannot supply it.
