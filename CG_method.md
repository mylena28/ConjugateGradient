# The Conjugate Gradient Method — A Didactic Guide

## What problem does it solve?

We want to find the vector **x** that satisfies:

```
A x = b
```

where **A** is a **symmetric positive definite (SPD)** matrix and **b** is a known vector.

**Symmetric** means `A = Aᵀ`.  
**Positive definite** means `xᵀAx > 0` for every non-zero vector **x** — intuitively, **A** has no "negative curvature".

These conditions are common in engineering problems: finite element stiffness matrices, discretized Poisson equations, and normal equations in least squares all produce SPD systems.

---

## Why not just use Gaussian elimination?

Gaussian elimination (LU factorization) works, but it:

- Requires **O(n³)** operations — very slow for large systems.
- Destroys the **sparsity** of the matrix (fill-in), increasing memory use.

The CG method is **iterative**: it builds a sequence of approximations x₀, x₁, x₂, ... that converges to the exact solution. For sparse matrices it only needs a **matrix-vector product** at each step, which preserves sparsity and is much cheaper.

---

## The geometric idea

Solving **Ax = b** is equivalent to minimizing the quadratic function:

```
f(x) = (1/2) xᵀAx − bᵀx
```

The gradient of f is:

```
∇f(x) = Ax − b
```

At the minimum, `∇f = 0`, which gives exactly **Ax = b**. So finding the solution is the same as going downhill on this bowl-shaped surface.

### Why not just follow the gradient (steepest descent)?

Steepest descent moves in the direction of `−∇f = r = b − Ax` at each step. It works, but the steps can **zig-zag**, wasting many iterations when the bowl is elongated (i.e., when **A** has a large condition number).

CG fixes this by choosing **search directions that are mutually conjugate** — they do not interfere with each other, so each step makes permanent progress along one "axis" of the bowl.

---

## Key concept: A-conjugate directions

Two vectors **p** and **q** are **A-conjugate** (or A-orthogonal) if:

```
pᵀ A q = 0
```

This generalizes the idea of orthogonality to the geometry defined by **A**. If we have **n** A-conjugate directions, we can reach the exact solution in at most **n** steps — each step fully minimizes f along one direction, and the A-conjugacy guarantee means we never "undo" previous progress.

---

## The algorithm step by step

**Initialization:**

```
r₀ = b − A x₀       (initial residual)
p₀ = r₀              (first search direction = steepest descent)
```

**At each iteration k:**

1. **Compute the matrix-vector product:**
   ```
   Ap = A pₖ
   ```

2. **Step size** (minimizes f exactly along pₖ):
   ```
   αₖ = (rₖᵀ rₖ) / (pₖᵀ A pₖ)
   ```

3. **Update the solution:**
   ```
   xₖ₊₁ = xₖ + αₖ pₖ
   ```

4. **Update the residual** (cheap recurrence, avoids recomputing `b − Axₖ₊₁`):
   ```
   rₖ₊₁ = rₖ − αₖ A pₖ
   ```

5. **Conjugation coefficient** (makes pₖ₊₁ A-conjugate to all previous directions):
   ```
   βₖ = (rₖ₊₁ᵀ rₖ₊₁) / (rₖᵀ rₖ)
   ```

6. **New search direction:**
   ```
   pₖ₊₁ = rₖ₊₁ + βₖ pₖ
   ```

7. **Check convergence:** stop if `‖rₖ₊₁‖ / ‖b‖ < tolerance`.

---

## Why does this work?

At each iteration, CG maintains two properties automatically:

- **Residuals are mutually orthogonal:** `rᵢᵀ rⱼ = 0` for i ≠ j.
- **Search directions are A-conjugate:** `pᵢᵀ A pⱼ = 0` for i ≠ j.

Because of A-conjugacy, no previous direction is ever "revisited". In exact arithmetic, the method converges in at most **n** iterations (where n is the system size). In practice, for well-conditioned systems it converges in far fewer.

---

## Convergence and condition number

The convergence rate depends on the **condition number** κ(A) = λ_max / λ_min (ratio of largest to smallest eigenvalue):

```
‖eₖ‖_A / ‖e₀‖_A  ≤  2 · [ (√κ − 1)/(√κ + 1) ]ᵏ
```

- If κ ≈ 1 (well-conditioned), the method converges in very few iterations.
- If κ >> 1 (ill-conditioned), convergence is slow — this is where **preconditioning** helps.

---

## Preconditioning (brief note)

A **preconditioner** M ≈ A transforms the system into:

```
M⁻¹A x = M⁻¹b
```

which has a smaller condition number and therefore converges faster. Common choices include incomplete LU (ILU), diagonal (Jacobi), and multigrid preconditioners. The Preconditioned CG (PCG) algorithm follows the same structure as CG but applies M⁻¹ at each step.

---

## Summary table

| Property | Value |
|---|---|
| Matrix requirement | Symmetric positive definite |
| Memory per iteration | O(n) — only vectors needed |
| Cost per iteration | One matrix-vector product |
| Max iterations (exact arithmetic) | n |
| Typical iterations (practice) | << n for well-conditioned A |
| Convergence driver | Condition number κ(A) |

---

## Further reading

- Shewchuk, J. R. — *An Introduction to the Conjugate Gradient Method Without the Agonizing Pain* (1994) — excellent intuitive treatment with figures.
- Trefethen & Bau — *Numerical Linear Algebra*, Chapter 38.
- Saad, Y. — *Iterative Methods for Sparse Linear Systems*, Chapter 6.
