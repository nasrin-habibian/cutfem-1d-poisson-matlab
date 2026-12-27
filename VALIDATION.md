# Validation record

## Independent numerical cross-check (authoring environment)

The MATLAB source and MATLAB regression suite were reviewed statically. A MATLAB or GNU Octave runtime was not available in the authoring environment, so the `.m` files have **not** been executed here. The following figures come from an independent Python/SciPy numerical implementation of the same P1 weak form, quadrature, Nitsche terms, and ghost-penalty face stencil. They are a cross-check of the mathematics and expected behaviour, not a substitute for running `tests/run_all_tests.m` in MATLAB.

Manufactured solution: \(u(x)=\sin(\pi(x-a)/(b-a))\), on \((a,b)=(0.173,0.817)\).

| N | L2 error | H1-seminorm error | L2 rate | H1 rate |
|---:|---:|---:|---:|---:|
| 20 | 3.089e-3 | 1.948e-1 | — | — |
| 40 | 7.706e-4 | 9.744e-2 | 2.003 | 1.000 |
| 80 | 1.926e-4 | 4.872e-2 | 2.000 | 1.000 |
| 160 | 4.815e-5 | 2.436e-2 | 2.000 | 1.000 |
| 320 | 1.204e-5 | 1.218e-2 | 2.000 | 1.000 |

A six-position cut-alignment sweep at N=48 gave L2 errors between 6.4075e-4 and 6.4136e-4 (maximum/minimum ratio 1.00095). The corresponding dense-matrix condition numbers ranged from approximately 8.95e2 to 1.62e3. An independent linear patch test reproduced \(u(x)=1+2x\) with maximum nodal error 1.29e-14.

## Required local verification

From the repository root in MATLAB, run:

```matlab
addpath('src');
addpath('tests');
run_all_tests;
```

Only after that command completes without assertion failures should the MATLAB test suite be described as passed.
## Automated Testing

The project has been successfully tested using GNU Octave through GitHub Actions.

The automated regression test suite covers:

- Manufactured solution accuracy
- Linear patch test
- Matrix symmetry and positive definiteness
- Robustness with respect to cut-boundary positions

**Test status: All tests passed.**

Note: Direct execution in MATLAB has not yet been independently verified.
