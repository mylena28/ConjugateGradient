# Conjugate Gradient Solver — Fortran 90

Solves a symmetric positive definite (SPD) linear system **Ax = b** using the Conjugate Gradient (CG) method.

## Files

| File | Description |
|---|---|
| `cg_solver.f90` | Main program + `cg_solve` subroutine |
| `CG_method.md` | Didactic explanation of the CG algorithm |

## Requirements

- `gfortran` (or any Fortran 90-compatible compiler)

## Compile and run

```bash
gfortran -O2 -o cg_solver cg_solver.f90
./cg_solver
```

## How to use with your own problem

Call `cg_solve` directly from your code:

```fortran
call cg_solve(A, b, x, n, tol, max_iter, iter, res_norm)
```

| Argument | Intent | Description |
|---|---|---|
| `A(n,n)` | in | SPD matrix |
| `b(n)` | in | Right-hand side vector |
| `x(n)` | inout | Initial guess on entry, solution on exit |
| `n` | in | System size |
| `tol` | in | Relative residual tolerance `‖r‖/‖b‖ < tol` |
| `max_iter` | in | Maximum number of iterations |
| `iter` | out | Iterations performed |
| `res_norm` | out | Final relative residual norm |

> For large sparse systems, replace `matmul(A, p)` inside `cg_solve` with a sparse matrix-vector product to avoid storing the full dense matrix.

## Test problem

The built-in test uses a tridiagonal diagonally dominant matrix of size `n = 5` with known exact solution `x = [1, 2, 3, 4, 5]`. The solver converges in exactly `n` iterations, as expected for CG on an n-dimensional SPD system.
