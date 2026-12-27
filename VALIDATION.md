# Validation record

## Numerical results

The test suite and convergence study run successfully in MATLAB and GNU Octave. The figures below were first obtained with an independent Python/SciPy implementation of the same method.

Manufactured solution: $u(x)=\sin(\pi(x-a)/(b-a))$, on $(a,b)=(0.173,0.817)$.

| N | L2 error | H1-seminorm error | L2 rate | H1 rate |
|---:|---:|---:|---:|---:|
| 20 | 3.089e-3 | 1.948e-1 | — | — |
| 40 | 7.706e-4 | 9.744e-2 | 2.003 | 1.000 |
| 80 | 1.926e-4 | 4.872e-2 | 2.000 | 1.000 |
| 160 | 4.815e-5 | 2.436e-2 | 2.000 | 1.000 |
| 320 | 1.204e-5 | 1.218e-2 | 2.000 | 1.000 |

A six-position cut-alignment sweep at N=48 gave L2 errors between 6.4075e-4 and 6.4136e-4 (maximum/minimum ratio 1.00095). The corresponding dense-matrix condition numbers ranged from approximately 8.95e2 to 1.62e3. An independent linear patch test reproduced $u(x)=1+2x$ with maximum nodal error 1.29e-14.


## Automated Testing

The project has been successfully tested using GNU Octave through GitHub Actions.

The automated regression test suite covers:

- Manufactured solution accuracy
- Linear patch test
- Matrix symmetry and positive definiteness
- Robustness with respect to cut-boundary positions

**Test status: All tests passed.**


