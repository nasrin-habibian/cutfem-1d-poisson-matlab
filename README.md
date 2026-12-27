![CutFEM Tests](https://github.com/nasrin-habibian/cutfem-1d-poisson-matlab/actions/workflows/octave-tests.yml/badge.svg)
# A Minimal, Reproducible 1D CutFEM Solver for the Poisson Equation

**MATLAB | GNU Octave | P1 Finite Elements | Symmetric Nitsche Method | Ghost Penalty Stabilization**

This repository implements a compact Cut Finite Element Method (CutFEM) for the one-dimensional Poisson problem on an interval that is *not fitted* to a uniform background mesh. It is designed as a transparent research-learning project: the geometry, weak formulation, stabilization, assembly, and verification are all explicit.

> Scope: this is a 1D educational prototype, not a production CutFEM library and not an implementation of stochastic PDEs or moving domains.

## Problem

Find \(u\) such that

\[
-u''(x)=f(x)\quad x\in\Omega=(a,b),\qquad u(a)=g_a,\quad u(b)=g_b,
\]

where \(0\le a<b\le1\). The background mesh is the uniform partition of \([0,1]\). The physical endpoints may cut through background elements; no node relocation or boundary-fitted remeshing is performed.

## Method

The discrete space consists of continuous, piecewise-linear functions on the **active mesh**, i.e. all background elements intersecting \((a,b)\). Element integrals are evaluated only on the physical part of each active element.

For homogeneous or non-homogeneous Dirichlet data, the symmetric Nitsche bilinear form is used:

\[
a_h(u_h,v_h)=\int_\Omega u_h'v_h'\,dx
-\sum_{x\in\partial\Omega}\partial_nu_h\,v_h
-\sum_{x\in\partial\Omega}\partial_nv_h\,u_h
+\sum_{x\in\partial\Omega}\frac{\beta}{h}u_hv_h
+s_h(u_h,v_h).
\]

The right-hand side includes the corresponding consistent Nitsche terms for the prescribed boundary data. In one dimension, \(\partial_n w=nw'\), with outward normals \(n(a)=-1\) and \(n(b)=+1\).

The ghost penalty is a first-derivative jump stabilization on the interior mesh face adjacent to each cut boundary element:

\[
s_h(u_h,v_h)=\gamma_g h\sum_{F\in\mathcal F_g}[u_h']_F[v_h']_F.
\]

For P1 elements, the derivative jump is constant on each face. This term controls degrees of freedom in small cut cells through their neighboring interior element and improves robustness with respect to the position of the physical boundary. The implementation uses exact integration for the stiffness term and three-point Gauss quadrature for the load term.

## Repository layout

```text
src/
  cutfem1d_poisson.m       Solver and matrix assembly
  cutfem1d_error.m         Physical-domain L2 and H1-seminorm errors
tests/
  run_all_tests.m          Regression and robustness tests
examples/
  run_convergence_study.m  Mesh-refinement table and convergence plot
```

## Requirements

- MATLAB R2019b or later is recommended (the implementation uses an `arguments` block and `table`).
- No toolboxes are required for the solver or test suite; `condest` and `chol` are MATLAB base functionality.

## Quick start

From the repository root:

```matlab
addpath('src');
addpath('tests');
run_all_tests;
```

Run the convergence experiment:

```matlab
addpath('src');
run('examples/run_convergence_study.m');
```

Solve a custom problem:

```matlab
N = 64;
a = 0.173; b = 0.817;
f = @(x) (pi/(b-a))^2 .* sin(pi*(x-a)/(b-a));
opts = struct('penalty',20,'ghost',0.1);
sol = cutfem1d_poisson(N,a,b,f,0,opts);
plot(sol.x,sol.u,'o-'); grid on;
```

For alternative parameters, pass an options structure with fields `penalty` and `ghost`.

## Verification

`tests/run_all_tests.m` checks:

1. A manufactured smooth solution on a non-fitted interval, including decreasing L2 and H1-seminorm errors and expected asymptotic rates (approximately 2 and 1, respectively).
2. Symmetry and positive definiteness of the assembled stabilized matrix.
3. Finite solutions and bounded error variation in a sweep over several boundary-to-mesh alignments.

The test suite is provided for execution in MATLAB. No MATLAB/Octave runtime was available in the authoring environment, so this repository should be treated as **not yet runtime-verified in MATLAB** until `run_all_tests` has been executed there. Do not report the tests as passed before doing so.

## Numerical parameters

- `penalty` (default 20): symmetric Nitsche penalty coefficient.
- `ghost` (default 0.1): derivative-jump ghost-penalty coefficient.

The values are practical defaults for this P1 one-dimensional model. A parameter study is recommended before drawing conclusions about stability for other element orders, PDEs, or geometries.

## Limitations and possible extensions

- P1 elements and a one-dimensional stationary elliptic model only.
- One interval domain with two Dirichlet boundaries.
- Ghost stabilization is applied to the face immediately adjacent to each cut boundary element.
- No stochastic coefficients, SPDE discretization, time-dependent geometry, adaptive mesh, or higher-order elements.
- The current implementation is intended for transparent experimentation and extension, not as a substitute for a full theoretical analysis.

Potential next steps include a systematic penalty-parameter study, higher-order elements, variable diffusion coefficients, a time-dependent interval, and stochastic forcing or coefficients.

## Reference

E. Burman, P. Hansbo, M. G. Larson and S. Zahedi, “Cut finite element methods,” *Acta Numerica*, 34 (2025), 1–121. https://doi.org/10.1017/S0962492925000017.

The implementation is an independent educational realization of standard CutFEM ingredients; it does not reproduce the full scope of the review article.

## License

MIT. See `LICENSE`.
