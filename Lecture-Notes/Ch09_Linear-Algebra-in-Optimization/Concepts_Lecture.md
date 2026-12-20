# Chapter 9 — Linear Algebra in Optimization

[Repository Guide](../../README.md) | [English](Concepts_Lecture.md) | [한국어](Concepts_Lecture.ko.md)

> **Last Updated:** 2026-12-20
>
> Introduction to Linear Algebra, Strang, Ch 9

> **Learning Objectives:**
> 1. Compute the gradient, Jacobian matrix, and Hessian matrix of a multivariable function and classify critical points with the second-order approximation
> 2. Derive in matrix notation the gradients of linear functions, quadratic forms, least squares errors, and functions of a matrix variable
> 3. Write the multivariable chain rule as a product of Jacobian matrices and explain why backpropagation multiplies vectors and matrices starting from the output side
> 4. Write the updates of gradient descent, momentum, Newton's method, and stochastic gradient descent, and explain why the convergence speed depends on the condition number of the Hessian
> 5. Find the minimum of a quadratic function under equality constraints with Lagrange multipliers, and connect the minimum norm solution and regularized least squares to the pseudoinverse

---

## Table of Contents

- [1. Derivatives of Multivariable Functions (9.1)](#1-derivatives-of-multivariable-functions-91)
  - [1.1 The Gradient and the First-Order Approximation](#11-the-gradient-and-the-first-order-approximation)
  - [1.2 Gradients in Matrix Notation](#12-gradients-in-matrix-notation)
  - [1.3 The Jacobian Matrix](#13-the-jacobian-matrix)
  - [1.4 The Hessian Matrix and the Second-Order Approximation](#14-the-hessian-matrix-and-the-second-order-approximation)
  - [1.5 Gradients of Functions of a Matrix Variable](#15-gradients-of-functions-of-a-matrix-variable)
- [2. Gradient Descent and Newton's Method (9.1)](#2-gradient-descent-and-newtons-method-91)
  - [2.1 Gradient Descent and Its Convergence Condition](#21-gradient-descent-and-its-convergence-condition)
  - [2.2 Narrow Valleys and the Zig-Zag Path](#22-narrow-valleys-and-the-zig-zag-path)
  - [2.3 Momentum](#23-momentum)
  - [2.4 Newton's Method](#24-newtons-method)
- [3. Backpropagation and Stochastic Gradient Descent (9.2)](#3-backpropagation-and-stochastic-gradient-descent-92)
  - [3.1 The Multivariable Chain Rule](#31-the-multivariable-chain-rule)
  - [3.2 Order of Multiplication and Cost](#32-order-of-multiplication-and-cost)
  - [3.3 Derivatives of a Linear Layer and of ReLU](#33-derivatives-of-a-linear-layer-and-of-relu)
  - [3.4 The Backpropagation Algorithm and an Example](#34-the-backpropagation-algorithm-and-an-example)
  - [3.5 Stochastic Gradient Descent and the Kaczmarz Method](#35-stochastic-gradient-descent-and-the-kaczmarz-method)
- [4. Constraints, Lagrange Multipliers, Minimum Norms (9.3)](#4-constraints-lagrange-multipliers-minimum-norms-93)
  - [4.1 Vector Norms and Minimum Norm Points](#41-vector-norms-and-minimum-norm-points)
  - [4.2 Lagrange Multipliers](#42-lagrange-multipliers)
  - [4.3 Quadratic Programs with Equality Constraints](#43-quadratic-programs-with-equality-constraints)
  - [4.4 The Minimum Norm Solution and Regularized Least Squares](#44-the-minimum-norm-solution-and-regularized-least-squares)
- [Concept Applications](#concept-applications)
- [Summary](#summary)
- [Self-Check Questions](#self-check-questions)
- [References](#references)

---

<br>

## 1. Derivatives of Multivariable Functions (9.1)

### 1.1 The Gradient and the First-Order Approximation

The basic problem of optimization is to find the point $`\mathbf{x}^*`$ that makes a function $`F(\mathbf{x})`$ of several variables $`\mathbf{x} = (x_1, \ldots, x_n)`$ as small as possible. Just as the derivative of a one-variable function is zero at a minimum point, all $`n`$ partial derivatives of a smooth multivariable function are zero at a minimum point. This chapter explains how to handle these $`n`$ equations together with vectors and matrices.

> **[Calculus]** The partial derivative $`\partial F/\partial x_i`$ is the derivative with respect to $`x_i`$ alone while the other variables are held fixed. This chapter assumes that you can compute partial derivatives and know the one-variable Taylor expansion $`F(x + \Delta x) \approx F(x) + \Delta x\,F'(x) + \frac{1}{2}(\Delta x)^2 F''(x)`$, and it organizes them with matrices.

> **Definition:** **Gradient.** The column vector $`\nabla F = (\partial F/\partial x_1, \ldots, \partial F/\partial x_n)^T`$ that collects the partial derivatives of a scalar function $`F(\mathbf{x})`$. In this chapter the gradient is always a column vector.

The one-variable first-order approximation $`F(x + \Delta x) \approx F(x) + \Delta x\,F'(x)`$ becomes the following in $`n`$ dimensions.

```math
F(\mathbf{x} + \Delta\mathbf{x}) \approx F(\mathbf{x}) + (\Delta\mathbf{x})^T\nabla F(\mathbf{x})
```

The right side is a linear function of $`\Delta\mathbf{x}`$, so it describes the tangent plane that touches the graph $`y = F(\mathbf{x})`$ at the point $`\mathbf{x}`$.

**The steepest direction.** Moving a distance $`t`$ in the direction of a unit vector $`\mathbf{u}`$ gives $`F(\mathbf{x} + t\mathbf{u}) \approx F(\mathbf{x}) + t\,\mathbf{u}^T\nabla F`$, so the slope in that direction (the directional derivative) is $`\mathbf{u}^T\nabla F`$. By the Schwarz inequality (Chapter 1, Section 3.6), $`\vert\mathbf{u}^T\nabla F\vert \leq \Vert\mathbf{u}\Vert\,\Vert\nabla F\Vert = \Vert\nabla F\Vert`$, with equality when $`\mathbf{u}`$ is parallel to $`\nabla F`$. Therefore the following hold.

- $`F`$ increases fastest in the direction of $`\nabla F`$ and decreases fastest in the direction of $`-\nabla F`$. The size of the slope in that direction is $`\Vert\nabla F\Vert`$.
- In directions perpendicular to $`\nabla F`$ we have $`\mathbf{u}^T\nabla F = 0`$, so $`F`$ does not change to first order. These are the tangent directions of the level curves.

**Example:** The plane $`F(x, y) = x + 2y`$ has gradient $`\nabla F = (1, 2)`$. The steepest uphill direction is $`(1, 2)`$, and the slope in that direction is $`\Vert\nabla F\Vert = \sqrt{5}`$. The direction $`(2, -1)`$ of the level lines $`x + 2y = c`$ is perpendicular to $`\nabla F`$.

### 1.2 Gradients in Matrix Notation

The gradients of frequently used functions can be found at once in matrix notation, without differentiating component by component. The method is to expand $`F(\mathbf{x} + \mathbf{h}) - F(\mathbf{x})`$ and write the term that is first order in $`\mathbf{h}`$ in the form $`\mathbf{h}^T(\text{some vector})`$. By the first-order approximation of Section 1.1, that vector is the gradient.

**(1) Linear function:** If $`F(\mathbf{x}) = \mathbf{a}^T\mathbf{x}`$, then $`F(\mathbf{x} + \mathbf{h}) - F(\mathbf{x}) = \mathbf{a}^T\mathbf{h} = \mathbf{h}^T\mathbf{a}`$, so $`\nabla F = \mathbf{a}`$.

**(2) Quadratic form:** If $`F(\mathbf{x}) = \mathbf{x}^T A\mathbf{x}`$ ($`A`$ is $`n \times n`$), then

```math
F(\mathbf{x} + \mathbf{h}) - F(\mathbf{x}) = \mathbf{h}^T A\mathbf{x} + \mathbf{x}^T A\mathbf{h} + \mathbf{h}^T A\mathbf{h} = \mathbf{h}^T(A + A^T)\mathbf{x} + \mathbf{h}^T A\mathbf{h}
```

The last term is second order in $`\mathbf{h}`$, so it drops out of the first-order approximation, and $`\nabla F = (A + A^T)\mathbf{x}`$. If $`A`$ is a symmetric matrix $`S`$, then $`\nabla(\mathbf{x}^T S\mathbf{x}) = 2S\mathbf{x}`$ and $`\nabla(\frac{1}{2}\mathbf{x}^T S\mathbf{x}) = S\mathbf{x}`$.

> **Caution:** $`\nabla(\mathbf{x}^T A\mathbf{x}) = 2A\mathbf{x}`$ is correct only when $`A`$ is symmetric. For example, if $`A = \begin{pmatrix} 0 & 1 \\ 0 & 0 \end{pmatrix}`$, then $`\mathbf{x}^T A\mathbf{x} = x_1x_2`$ and the gradient is $`(x_2, x_1) = (A + A^T)\mathbf{x}`$, but $`2A\mathbf{x} = (2x_2, 0)`$.

Applied to the energy $`E = \mathbf{x}^T S\mathbf{x}`$ with $`S = \begin{pmatrix} 5 & 4 \\ 4 & 5 \end{pmatrix}`$ in Chapter 6, Section 3.9, this gives $`\nabla E = 2S\mathbf{x} = (10x + 8y, \; 8x + 10y)`$, the same first derivatives that Chapter 6, Section 3.9 computed component by component.

**(3) Quadratic model function:** For a symmetric positive definite matrix $`S`$,

```math
F(\mathbf{x}) = \frac{1}{2}\mathbf{x}^T S\mathbf{x} - \mathbf{b}^T\mathbf{x}, \qquad \nabla F = S\mathbf{x} - \mathbf{b}
```

The condition $`\nabla F = \mathbf{0}`$ is the linear system $`S\mathbf{x} = \mathbf{b}`$, so the minimum point is $`\mathbf{x}^* = S^{-1}\mathbf{b}`$, and the minimum value is $`F(\mathbf{x}^*) = \frac{1}{2}\mathbf{b}^T S^{-1}\mathbf{b} - \mathbf{b}^T S^{-1}\mathbf{b} = -\frac{1}{2}\mathbf{b}^T S^{-1}\mathbf{b}`$. That solving a linear system and minimizing a quadratic function are the same problem is the starting point of this chapter.

**(4) Least squares error:** $`F(\mathbf{x}) = \frac{1}{2}\Vert A\mathbf{x} - \mathbf{b}\Vert^2 = \frac{1}{2}\mathbf{x}^T A^T A\mathbf{x} - (A^T\mathbf{b})^T\mathbf{x} + \frac{1}{2}\mathbf{b}^T\mathbf{b}`$ has the form of (3) with $`S = A^T A`$ and $`A^T\mathbf{b}`$ in place of $`\mathbf{b}`$, so

```math
\nabla F = A^T A\mathbf{x} - A^T\mathbf{b} = A^T(A\mathbf{x} - \mathbf{b})
```

The condition $`\nabla F = \mathbf{0}`$ is the normal equation $`A^T A\hat{\mathbf{x}} = A^T\mathbf{b}`$; matrix notation gives at once the equations that Chapter 4, Section 3.4 obtained by differentiating with respect to $`a`$ and $`b`$ separately.

### 1.3 The Jacobian Matrix

A function $`\mathbf{f}: \mathbb{R}^n \to \mathbb{R}^m`$ with several outputs has component functions $`f_1, \ldots, f_m`$. Stacking the partial derivatives of each component as rows gives an $`m \times n`$ matrix.

> **Definition:** **Jacobian matrix.** The $`m \times n`$ matrix $`J = \partial\mathbf{f}/\partial\mathbf{x}`$ of $`\mathbf{f}: \mathbb{R}^n \to \mathbb{R}^m`$ whose $`(i, j)`$ entry is $`\partial f_i/\partial x_j`$. It is also called the derivative matrix, and its $`i`$-th row is the transpose of the gradient of $`f_i`$.

Writing the first-order approximation of Section 1.1 for each component and stacking the results gives the following.

```math
\mathbf{f}(\mathbf{x} + \Delta\mathbf{x}) \approx \mathbf{f}(\mathbf{x}) + J(\mathbf{x})\,\Delta\mathbf{x}
```

So the Jacobian matrix is the matrix of the linear transformation (Chapter 8) that best approximates $`\mathbf{f}`$ near the point $`\mathbf{x}`$. The Jacobian matrix of a scalar function ($`m = 1`$) is the $`1 \times n`$ row vector $`(\nabla F)^T`$.

- If $`\mathbf{f}(\mathbf{x}) = A\mathbf{x} + \mathbf{b}`$, then $`\mathbf{f}(\mathbf{x} + \Delta\mathbf{x}) - \mathbf{f}(\mathbf{x}) = A\Delta\mathbf{x}`$, so $`J = A`$. The best linear approximation of a linear transformation is itself.
- If $`\mathbf{f}(x, y) = (xy, \; x^2 + y)`$, then $`J = \begin{pmatrix} y & x \\ 2x & 1 \end{pmatrix}`$. At the point $`(2, 1)`$ we have $`\mathbf{f} = (2, 5)`$ and $`J = \begin{pmatrix} 1 & 2 \\ 4 & 1 \end{pmatrix}`$, so the first-order approximation for $`\Delta\mathbf{x} = (0.01, -0.02)`$ is $`(2, 5) + (0.01 - 0.04, \; 0.04 - 0.02) = (1.97, 5.02)`$. The difference from the true value $`\mathbf{f}(2.01, 0.98) = (1.9698, 5.0201)`$ is second order in $`\Delta\mathbf{x}`$.

### 1.4 The Hessian Matrix and the Second-Order Approximation

> **Definition:** **Hessian matrix.** The $`n \times n`$ matrix $`H`$ of the second partial derivatives of a scalar function $`F(\mathbf{x})`$, with $`H_{ij} = \partial^2 F/\partial x_i\partial x_j`$. When the second partial derivatives are continuous, the order of differentiation does not matter, so $`H`$ is symmetric. $`H`$ is also the Jacobian matrix of the gradient $`\nabla F`$ (Chapter 6, Section 3.9).

The second-order term $`\frac{1}{2}(\Delta x)^2F''`$ of the one-variable Taylor expansion becomes a quadratic form in $`n`$ dimensions.

```math
F(\mathbf{x} + \Delta\mathbf{x}) \approx F(\mathbf{x}) + (\Delta\mathbf{x})^T\nabla F(\mathbf{x}) + \frac{1}{2}(\Delta\mathbf{x})^T H(\mathbf{x})\,\Delta\mathbf{x}
```

**Classifying critical points.** A point $`\mathbf{x}^*`$ with $`\nabla F(\mathbf{x}^*) = \mathbf{0}`$ is called a **critical point**. At a critical point the first-order term vanishes, so the shape near $`\mathbf{x}^*`$ is decided by the quadratic form $`\frac{1}{2}(\Delta\mathbf{x})^T H\Delta\mathbf{x}`$. Applying the positive definiteness tests of Chapter 6, Section 3.6 to $`H(\mathbf{x}^*)`$ gives the following.

| $`H(\mathbf{x}^*)`$ | Eigenvalues | Type of critical point |
|:-----|:-----|:-----|
| Positive definite | All positive | Local minimum (a bowl that rises in every direction) |
| Negative definite | All negative | Local maximum |
| Indefinite | Mixed positive and negative | Saddle point |
| Positive or negative semidefinite and singular | Some zero | The second-order approximation alone cannot decide |

*Table 1. Definiteness of the Hessian matrix at a critical point and the type of the critical point*

**Example:** If $`F(x, y) = x^3 - 3x + y^2`$, then $`\nabla F = (3x^2 - 3, \; 2y)`$, so the critical points are $`(1, 0)`$ and $`(-1, 0)`$. The Hessian matrix is $`H = \begin{pmatrix} 6x & 0 \\ 0 & 2 \end{pmatrix}`$. At $`(1, 0)`$, $`H = \text{diag}(6, 2)`$ is positive definite, so the point is a local minimum; at $`(-1, 0)`$, $`H = \text{diag}(-6, 2)`$ is indefinite, so the point is a saddle point.

If $`H(\mathbf{x})`$ is positive definite at every point, $`F`$ is strictly convex (Chapter 6, Section 3.9), and a critical point, if one exists, is the unique minimum point. The quadratic model function of Section 1.2 is the simplest case, with constant $`H = S`$, and a smooth function behaves like a quadratic model function near a minimum point. That is why the methods of the next section are first analyzed on the quadratic model function.

### 1.5 Gradients of Functions of a Matrix Variable

Some scalar functions $`F(X)`$ have a matrix variable $`X`$ ($`m \times n`$), like the weights of a neural network. The gradient is then defined with the inner product that multiplies and adds the entries of matrices.

> **Definition:** **Frobenius inner product.** The inner product of two matrices of the same size, $`\langle A, B\rangle_F = \sum_{i,j} A_{ij}B_{ij} = \text{trace}(A^T B)`$. $`\langle A, A\rangle_F = \Vert A\Vert_F^2`$ is the square of the Frobenius norm of Chapter 7, Section 3.3.

The gradient $`\nabla F`$ of a function of a matrix variable is a matrix of the same size as $`X`$ that satisfies $`F(X + dX) - F(X) \approx \langle\nabla F, dX\rangle_F`$. In components, $`(\nabla F)_{ij} = \partial F/\partial X_{ij}`$, so it is the same concept as the gradient of a vector [1].

**Example 1:** If $`F(X) = \mathbf{u}^T X\mathbf{v}`$ (with fixed $`\mathbf{u} \in \mathbb{R}^m`$ and $`\mathbf{v} \in \mathbb{R}^n`$), then $`F(X + dX) - F(X) = \mathbf{u}^T dX\,\mathbf{v} = \sum_{i,j} u_i\,dX_{ij}\,v_j`$, so

```math
\nabla F = \mathbf{u}\mathbf{v}^T
```

The gradient is a column times a row as in Chapter 1, Section 5.7, that is, a rank one matrix.

**Example 2:** If $`F(W) = \frac{1}{2}\Vert W\mathbf{v} - \mathbf{w}\Vert^2`$, write $`\mathbf{e} = W\mathbf{v} - \mathbf{w}`$; then $`F(W + dW) - F(W) \approx \mathbf{e}^T dW\,\mathbf{v}`$, which is Example 1 with $`\mathbf{u} = \mathbf{e}`$, so

```math
\nabla_W F = (W\mathbf{v} - \mathbf{w})\,\mathbf{v}^T
```

This formula returns in Section 3.3 as the weight gradient of one layer of a neural network.

**Example 3 (determinant):** In the cofactor expansion $`\det X = \sum_j X_{ij}C_{ij}`$ of Chapter 5, Section 2.8, the cofactor $`C_{ij}`$ is computed from the matrix with row $`i`$ and column $`j`$ removed, so it does not contain $`X_{ij}`$. Therefore $`\partial(\det X)/\partial X_{ij} = C_{ij}`$, that is, $`\nabla\det X`$ is the cofactor matrix $`C`$. When $`\det X > 0`$, the chain rule gives $`\partial(\log\det X)/\partial X_{ij} = C_{ij}/\det X`$, and by $`(X^{-1})_{ji} = C_{ij}/\det X`$ from Chapter 5, Section 2.9, $`\nabla\log\det X = (X^{-1})^T`$.

---

<br>

## 2. Gradient Descent and Newton's Method (9.1)

### 2.1 Gradient Descent and Its Convergence Condition

When there are many variables, $`\nabla F = \mathbf{0}`$ cannot be solved directly, so we move the point a little at a time toward the minimum point. Since $`-\nabla F`$ is the direction of fastest descent by Section 1.1, the following update is natural (Chapter 6, Section 3.12).

```math
\mathbf{x}_{k+1} = \mathbf{x}_k - \eta\,\nabla F(\mathbf{x}_k)
```

$`\eta > 0`$ is the learning rate or step size. If $`\eta`$ is too small, progress is slow; if it is too large, the iteration can overshoot the minimum point and diverge. This balance can be computed exactly for the quadratic model function.

**Analysis on the quadratic model function.** If $`F = \frac{1}{2}\mathbf{x}^T S\mathbf{x} - \mathbf{b}^T\mathbf{x}`$, then $`\nabla F(\mathbf{x}_k) = S\mathbf{x}_k - \mathbf{b} = S(\mathbf{x}_k - \mathbf{x}^*)`$. In terms of the error $`\mathbf{e}_k = \mathbf{x}_k - \mathbf{x}^*`$,

```math
\mathbf{e}_{k+1} = \mathbf{e}_k - \eta S\mathbf{e}_k = (I - \eta S)\,\mathbf{e}_k \qquad \Longrightarrow \qquad \mathbf{e}_k = (I - \eta S)^k\mathbf{e}_0
```

Let the eigenvalues of $`S`$ be $`\lambda_{\min} = \lambda_n \leq \cdots \leq \lambda_1 = \lambda_{\max}`$. The eigenvalues of $`I - \eta S`$ are $`1 - \eta\lambda_i`$, with the same eigenvectors as $`S`$. By the condition of Chapter 6, Section 2.6 ($`A^k \to 0`$ when all $`\vert\lambda\vert < 1`$), the following hold.

- **Convergence condition:** $`\vert 1 - \eta\lambda_i\vert < 1`$ for every $`i`$, that is, $`0 < \eta < 2/\lambda_{\max}`$.
- **Best fixed step:** $`\max_i\vert 1 - \eta\lambda_i\vert`$ is smallest when the two ends $`1 - \eta\lambda_{\min}`$ and $`\eta\lambda_{\max} - 1`$ are equal. Then $`\eta = 2/(\lambda_{\max} + \lambda_{\min})`$, and the factor that multiplies the error at each step is the following.

```math
\rho = \frac{\lambda_{\max} - \lambda_{\min}}{\lambda_{\max} + \lambda_{\min}} = \frac{\kappa - 1}{\kappa + 1}, \qquad \kappa = \frac{\lambda_{\max}}{\lambda_{\min}}
```

> **Definition:** **Condition number.** The condition number of a symmetric positive definite matrix $`S`$ is $`\kappa(S) = \lambda_{\max}/\lambda_{\min}`$. The condition number of an invertible matrix $`A`$ is defined with the singular values of Chapter 7 as $`\sigma_{\max}/\sigma_{\min}`$ (Chapter 10, Section 3); for a symmetric positive definite matrix the singular values equal the eigenvalues, so the two definitions agree.

> **Key Point:** The speed of gradient descent is set by the condition number of the Hessian matrix. If $`\kappa`$ is close to 1 (a round bowl), it converges fast; if $`\kappa`$ is large (a bowl stretched in one direction), $`\rho`$ is close to 1 and convergence is slow.

### 2.2 Narrow Valleys and the Zig-Zag Path

The model the textbook uses is $`F(x, y) = \frac{1}{2}(x^2 + by^2)`$ with $`0 < b \leq 1`$. Since $`S = \text{diag}(1, b)`$, $`\kappa = 1/b`$, and the level curves are ellipses stretched by a factor $`1/\sqrt{b}`$ in the $`y`$ direction.

Instead of a fixed step, choose at each step the $`\eta_k`$ that makes $`F`$ smallest along that direction (exact line search). Starting from $`(x_0, y_0) = (b, 1)`$, the following formulas hold exactly at every step.

```math
x_k = b\left(\frac{b - 1}{b + 1}\right)^k, \qquad y_k = \left(\frac{1 - b}{1 + b}\right)^k, \qquad F(x_k, y_k) = \left(\frac{1 - b}{1 + b}\right)^{2k}F(x_0, y_0)
```

The sign of $`x_k`$ changes at every step, so the path zig-zags across the valley. For $`b = 1/100`$, $`(1 - b)/(1 + b) = 99/101`$, and $`F`$ shrinks only by a factor of about $`0.96`$ per step.

**Why the zig-zag appears.** Line search stops at the point where $`F`$ no longer decreases, that is, where the search direction is tangent to a level curve. The new gradient at that point is perpendicular to the level curve, hence perpendicular to the previous direction. In a round bowl the first direction points straight at the center, but in a stretched bowl $`-\nabla F`$ points toward the nearby wall of the valley rather than the center, so short steps with right-angle turns repeat.

### 2.3 Momentum

A heavy ball rolling down a valley keeps going along the valley because its inertia cancels the motion back and forth between the walls. **Momentum** imitates this inertia by remembering the previous direction of motion.

```math
\mathbf{x}_{k+1} = \mathbf{x}_k - \eta\,\mathbf{z}_k, \qquad \mathbf{z}_k = \nabla F(\mathbf{x}_k) + \beta\,\mathbf{z}_{k-1}
```

$`\beta`$ is the coefficient that decides how much of the previous direction to keep. The update uses both $`\mathbf{x}_k`$ and $`\mathbf{z}_{k-1}`$, so it is a two-step method, but bundling $`(\mathbf{x}_k, \mathbf{z}_{k-1})`$ into one state makes it a one-step method, just as Chapter 6, Section 4.6 turned a second-order differential equation into a first-order system.

On the quadratic model function, following one eigenvector of $`S`$, the two coefficients along that direction are multiplied by the same $`2 \times 2`$ matrix at every step. The textbook finds the coefficients that make the eigenvalues of this matrix smallest over all eigenvalues $`\lambda \in [\lambda_{\min}, \lambda_{\max}]`$ of $`S`$ as follows.

```math
\eta = \left(\frac{2}{\sqrt{\lambda_{\max}} + \sqrt{\lambda_{\min}}}\right)^2, \qquad \beta = \left(\frac{\sqrt{\lambda_{\max}} - \sqrt{\lambda_{\min}}}{\sqrt{\lambda_{\max}} + \sqrt{\lambda_{\min}}}\right)^2
```

For the model of Section 2.2 ($`\lambda_{\max} = 1`$, $`\lambda_{\min} = b`$), the factors by which $`F`$ decreases per step compare as follows.

```math
\text{Gradient descent: } \left(\frac{1 - b}{1 + b}\right)^2, \qquad \text{Momentum: } \left(\frac{1 - \sqrt{b}}{1 + \sqrt{b}}\right)^2
```

The key change is that $`b`$ becomes $`\sqrt{b}`$. For $`b = 1/100`$, gradient descent gives $`(99/101)^2 \approx 0.96`$ and momentum gives $`(0.9/1.1)^2 \approx 0.67`$. While ten steps of gradient descent reduce $`F`$ by $`0.96^{10} \approx 0.67`$, momentum does the same work in one step, and ten steps of momentum reduce $`F`$ by a factor of about $`0.018`$. Here too the condition number $`\kappa = 1/b`$ decides everything.

### 2.4 Newton's Method

Minimizing the second-order approximation of Section 1.4 over $`\Delta\mathbf{x}`$, that is, setting the first-order approximation of the gradient $`\nabla F(\mathbf{x} + \Delta\mathbf{x}) \approx \nabla F(\mathbf{x}) + H(\mathbf{x})\Delta\mathbf{x}`$ to $`\mathbf{0}`$, gives one step of **Newton's method**.

```math
H(\mathbf{x}_k)\,\Delta\mathbf{x} = -\nabla F(\mathbf{x}_k), \qquad \mathbf{x}_{k+1} = \mathbf{x}_k + \Delta\mathbf{x}
```

We write $`\Delta\mathbf{x} = -H^{-1}\nabla F`$, but in practice $`H^{-1}`$ is never formed; the linear system $`H\Delta\mathbf{x} = -\nabla F`$ is solved by elimination (Chapter 2).

- **A quadratic model function is solved in one step.** If $`F = \frac{1}{2}\mathbf{x}^T S\mathbf{x} - \mathbf{b}^T\mathbf{x}`$, then $`H = S`$ and $`\Delta\mathbf{x} = -S^{-1}(S\mathbf{x}_0 - \mathbf{b}) = -\mathbf{x}_0 + S^{-1}\mathbf{b}`$, so $`\mathbf{x}_1 = S^{-1}\mathbf{b} = \mathbf{x}^*`$.
- **Near the minimum point the error is squared.** Solving $`\nabla F = x^2 - 4 = 0`$ (that is, $`\sqrt{4}`$) with $`H = 2x`$ gives $`x_{k+1} = x_k - (x_k^2 - 4)/(2x_k) = \frac{1}{2}(x_k + 4/x_k)`$. From $`x_0 = 4`$: $`x_1 = 2.5`$, $`x_2 = 2.05`$, $`x_3 = 2.00061`$, $`x_4 = 2.00000009`$. The errors $`x_k - 2`$ are $`0.5, 0.05, 6.1 \times 10^{-4}, 9.3 \times 10^{-8}`$, so the number of correct digits roughly doubles at each step. In fact $`x_{k+1} - 2 = (x_k - 2)^2/(2x_k)`$.

> **Caution:** Each step of Newton's method needs $`H`$ built from $`n(n+1)/2`$ distinct second partial derivatives and the solution of an $`n \times n`$ linear system. Elimination costs about $`n^3/3`$ multiplications (Chapter 2, Section 4.4), so the method cannot be used for neural networks with millions of weights. Also, at points where $`H`$ is not positive definite, the Newton step may not be a descent direction. That is why gradient descent and its variants, which use only first derivatives, are the basic methods for large problems.

---

<br>

## 3. Backpropagation and Stochastic Gradient Descent (9.2)

### 3.1 The Multivariable Chain Rule

Consider the composition $`\mathbf{h}(\mathbf{x}) = \mathbf{f}(\mathbf{g}(\mathbf{x}))`$ of functions $`\mathbf{g}: \mathbb{R}^n \to \mathbb{R}^p`$ and $`\mathbf{f}: \mathbb{R}^p \to \mathbb{R}^q`$. Changing $`\mathbf{x}`$ by $`\Delta\mathbf{x}`$ changes $`\mathbf{g}`$ by about $`\frac{\partial\mathbf{g}}{\partial\mathbf{x}}\Delta\mathbf{x}`$, and that change in turn changes $`\mathbf{f}`$ by about $`\frac{\partial\mathbf{f}}{\partial\mathbf{g}}\left(\frac{\partial\mathbf{g}}{\partial\mathbf{x}}\Delta\mathbf{x}\right)`$. The composition of linear approximations is a matrix product (Chapter 8, Section 2.8), so the following holds.

```math
\underbrace{\frac{\partial\mathbf{h}}{\partial\mathbf{x}}}_{q \times n} = \underbrace{\frac{\partial\mathbf{f}}{\partial\mathbf{g}}}_{q \times p}\;\underbrace{\frac{\partial\mathbf{g}}{\partial\mathbf{x}}}_{p \times n}
```

In components, $`\partial h_i/\partial x_k = \sum_j (\partial f_i/\partial g_j)(\partial g_j/\partial x_k)`$, which is the dot product of row $`i`$ of $`\partial\mathbf{f}/\partial\mathbf{g}`$ with column $`k`$ of $`\partial\mathbf{g}/\partial\mathbf{x}`$. The product in the one-variable chain rule has become a matrix product, and since the sizes must match, the order of multiplication cannot be changed.

**Example:** If $`\mathbf{g}(\mathbf{x}) = (x_1 + x_2, \; x_1x_2)`$ and $`\mathbf{f}(\mathbf{g}) = (g_1^2, \; g_1 + g_2)`$, then

```math
\frac{\partial\mathbf{f}}{\partial\mathbf{g}} = \begin{pmatrix} 2g_1 & 0 \\ 1 & 1 \end{pmatrix}, \qquad \frac{\partial\mathbf{g}}{\partial\mathbf{x}} = \begin{pmatrix} 1 & 1 \\ x_2 & x_1 \end{pmatrix}
```

At $`\mathbf{x} = (1, 2)`$ we have $`\mathbf{g} = (3, 2)`$, so

```math
\frac{\partial\mathbf{h}}{\partial\mathbf{x}} = \begin{pmatrix} 6 & 0 \\ 1 & 1 \end{pmatrix}\begin{pmatrix} 1 & 1 \\ 2 & 1 \end{pmatrix} = \begin{pmatrix} 6 & 6 \\ 3 & 2 \end{pmatrix}
```

Computing directly, $`\mathbf{h} = ((x_1 + x_2)^2, \; x_1 + x_2 + x_1x_2)`$, and its partial derivatives $`(2(x_1 + x_2), \; 2(x_1 + x_2))`$ and $`(1 + x_2, \; 1 + x_1)`$ at $`\mathbf{x} = (1, 2)`$ give the same values.

### 3.2 Order of Multiplication and Cost

A neural network is the composition $`F(\mathbf{v}) = F_L(F_{L-1}(\cdots F_1(\mathbf{v})))`$ of functions $`F_1, \ldots, F_L`$, and training reduces a scalar loss $`\ell`$ computed at the output. By the chain rule, the derivative of $`\ell`$ with respect to an intermediate value $`\mathbf{x}`$ is a product of Jacobian matrices.

```math
\frac{\partial\ell}{\partial\mathbf{x}} = \underbrace{\frac{\partial\ell}{\partial F_L}}_{1 \times n}\;\underbrace{\frac{\partial F_L}{\partial F_{L-1}}}_{n \times n}\cdots\underbrace{\frac{\partial F_2}{\partial F_1}}_{n \times n}\;\underbrace{\frac{\partial F_1}{\partial\mathbf{x}}}_{n \times n}
```

Matrix multiplication is associative, so the result is the same whichever end we start from, but the cost differs greatly. Multiplying an $`m \times q`$ matrix by a $`q \times p`$ matrix takes $`mqp`$ multiplications (Chapter 1, Section 5.3).

- **Multiplying from the right (the input side)** multiplies $`n \times n`$ matrices together at every step, so each step costs $`n^3`$.
- **Multiplying from the left (the output side)** starts with a row vector, so every step is a (row vector)(matrix) product and costs $`n^2`$.

For a function with one output and many inputs, multiplying from the left is $`n`$ times faster. In automatic differentiation, multiplying from the left is called reverse mode and multiplying from the right is called forward mode, and reverse mode applied to neural networks is **backpropagation** [1]. When there are many outputs and few inputs, forward mode is the better choice.

Reverse mode has one more advantage. The derivative of $`\ell`$ with respect to the weights of $`F_j`$ and the derivative with respect to the weights of $`F_{j-1}`$ share the left part $`\frac{\partial\ell}{\partial F_L}\cdots\frac{\partial F_{j+1}}{\partial F_j}`$. Computing from the output side, this common part is computed once and reused for every layer.

### 3.3 Derivatives of a Linear Layer and of ReLU

> **[Deep Learning]** One layer of a fully connected neural network multiplies the input $`\mathbf{v}`$ by a weight matrix $`A`$, adds a bias $`\mathbf{b}`$ to get $`\mathbf{w} = A\mathbf{v} + \mathbf{b}`$, and applies a nonlinear activation function to each component. The most common activation function is $`\text{ReLU}(z) = \max(0, z)`$. Training adjusts $`A`$ and $`\mathbf{b}`$ of every layer by gradient descent to reduce the loss.

**Linear layer.** Differentiating the output $`w_i = \sum_k A_{ik}v_k + b_i`$ of $`\mathbf{w} = A\mathbf{v} + \mathbf{b}`$ with respect to each variable gives the following.

- $`\partial w_i/\partial b_j`$ is 1 if $`i = j`$ and 0 otherwise. That is, $`\partial\mathbf{w}/\partial\mathbf{b} = I`$.
- $`\partial w_i/\partial A_{jk}`$ is $`v_k`$ if $`i = j`$ and 0 otherwise. With three indices, this derivative is a three-dimensional array (a tensor).
- $`\partial\mathbf{w}/\partial\mathbf{v} = A`$ (Section 1.3).

There is no need to handle the tensor directly. The loss $`\ell`$ is a scalar, so what arrives at this layer in reverse mode is the column vector $`\mathbf{g} = \partial\ell/\partial\mathbf{w}`$ (a gradient). The same computation as the examples of Section 1.5 gives the following.

```math
\frac{\partial\ell}{\partial\mathbf{b}} = \mathbf{g}, \qquad \frac{\partial\ell}{\partial A} = \mathbf{g}\,\mathbf{v}^T, \qquad \frac{\partial\ell}{\partial\mathbf{v}} = A^T\mathbf{g}
```

The weight gradient $`\mathbf{g}\mathbf{v}^T`$ is a rank one matrix, and the gradient passed to the previous layer, $`A^T\mathbf{g}`$, is obtained by multiplying by the transpose. The second formula comes from $`\delta\ell \approx \mathbf{g}^T(\delta A)\mathbf{v} = \langle\mathbf{g}\mathbf{v}^T, \delta A\rangle_F`$ and the third from $`\mathbf{g}^T A\,\delta\mathbf{v} = (A^T\mathbf{g})^T\delta\mathbf{v}`$.

**ReLU.** $`\mathbf{v} = \text{ReLU}(\mathbf{w})`$ acts on each component, so its Jacobian matrix is the diagonal matrix $`D = \text{diag}(d_1, \ldots, d_n)`$ with $`d_i = 1`$ if $`w_i > 0`$ and $`d_i = 0`$ if $`w_i < 0`$ (at $`w_i = 0`$ the derivative does not exist, and computations usually take 0). Therefore $`\partial\ell/\partial\mathbf{w} = D\,(\partial\ell/\partial\mathbf{v})`$. This diagonal matrix blocks the gradients of the components that were negative and does not pass them to the previous layer.

### 3.4 The Backpropagation Algorithm and an Example

Consider a neural network with one hidden layer.

```math
\mathbf{w}_1 = A_1\mathbf{v}_0 + \mathbf{b}_1, \quad \mathbf{v}_1 = \text{ReLU}(\mathbf{w}_1), \quad F = A_2\mathbf{v}_1 + \mathbf{b}_2, \quad \ell = \Vert F - \mathbf{w}\Vert^2
```

$`\mathbf{w}`$ is the correct output for the input $`\mathbf{v}_0`$. Backpropagation finds the gradients of all weights in the following two passes.

1. **Forward pass:** Compute $`\mathbf{w}_1, \mathbf{v}_1, F, \ell`$ from the input to the output, and store every intermediate value.
2. **Backward pass:** Starting from the output side, apply the three formulas of Section 3.3 layer by layer.

```math
\mathbf{g}_2 = \frac{\partial\ell}{\partial F} = 2(F - \mathbf{w}), \qquad \frac{\partial\ell}{\partial A_2} = \mathbf{g}_2\mathbf{v}_1^T, \qquad \frac{\partial\ell}{\partial\mathbf{b}_2} = \mathbf{g}_2
```

```math
\mathbf{g}_1 = \frac{\partial\ell}{\partial\mathbf{w}_1} = D_1A_2^T\mathbf{g}_2, \qquad \frac{\partial\ell}{\partial A_1} = \mathbf{g}_1\mathbf{v}_0^T, \qquad \frac{\partial\ell}{\partial\mathbf{b}_1} = \mathbf{g}_1
```

$`D_1`$ is the diagonal Jacobian matrix of ReLU evaluated at $`\mathbf{w}_1`$. With $`L`$ layers the same formulas repeat $`L`$ times, and each step is a matrix-vector product.

**Example:** Let $`\mathbf{v}_0 = (1, 2)`$, $`A_1 = \begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix}`$, $`\mathbf{b}_1 = \mathbf{0}`$, $`A_2 = (1 \;\; 2)`$, $`\mathbf{b}_2 = 0.5`$, and the correct output $`\mathbf{w} = 2`$.

- **Forward:** $`\mathbf{w}_1 = (3, -1)`$, $`\mathbf{v}_1 = (3, 0)`$, $`F = 3 + 0 + 0.5 = 3.5`$, $`\ell = (3.5 - 2)^2 = 2.25`$.
- **Output layer:** $`\mathbf{g}_2 = 2(3.5 - 2) = 3`$, so $`\partial\ell/\partial A_2 = 3\,(3 \;\; 0) = (9 \;\; 0)`$ and $`\partial\ell/\partial\mathbf{b}_2 = 3`$.
- **Hidden layer:** $`A_2^T\mathbf{g}_2 = (3, 6)`$ and $`D_1 = \text{diag}(1, 0)`$, so $`\mathbf{g}_1 = (3, 0)`$. Therefore $`\partial\ell/\partial A_1 = \begin{pmatrix} 3 \\ 0 \end{pmatrix}(1 \;\; 2) = \begin{pmatrix} 3 & 6 \\ 0 & 0 \end{pmatrix}`$ and $`\partial\ell/\partial\mathbf{b}_1 = (3, 0)`$.

The second component of $`\mathbf{w}_1`$ is negative, so ReLU output 0, and the second row of $`A_1`$ and the second component of $`\mathbf{b}_1`$ have zero gradient for this input. Chapter 10, Section 7 shows how to check these values by numerical differentiation.

### 3.5 Stochastic Gradient Descent and the Kaczmarz Method

If the training data are $`N`$ samples $`(\mathbf{v}_i, \mathbf{w}_i)`$, the total loss is the average of the per-sample losses, $`L(\mathbf{x}) = \frac{1}{N}\sum_{i=1}^N\ell_i(\mathbf{x})`$, and its gradient is also the average of $`N`$ gradients. When $`N`$ is in the millions, computing the gradient of every sample at every step is too expensive.

**Stochastic gradient descent (SGD)** picks at each step one sample or a small batch (mini-batch) of $`B`$ samples at random and updates with only their gradient.

```math
\mathbf{x}_{k+1} = \mathbf{x}_k - \eta\,\frac{1}{B}\sum_{i \in \text{batch}_k}\nabla\ell_i(\mathbf{x}_k)
```

If the samples are chosen uniformly at random, the expected value of this estimate equals the full gradient $`\nabla L`$. SGD reduces the loss a lot in the first steps, but with a fixed learning rate, near the minimum point the gradients differ from sample to sample, so it oscillates and does not converge exactly. Training does not need high accuracy, so it stops early once the loss is small enough.

**The Kaczmarz method.** In least squares $`A\mathbf{x} = \mathbf{b}`$, one sample is one row $`\mathbf{a}_i^T`$ of $`A`$. At each step the Kaczmarz method picks a row $`i`$ and moves $`\mathbf{x}_k`$ to the nearest point that satisfies that equation $`\mathbf{a}_i^T\mathbf{x} = b_i`$.

```math
\mathbf{x}_{k+1} = \mathbf{x}_k + \frac{b_i - \mathbf{a}_i^T\mathbf{x}_k}{\mathbf{a}_i^T\mathbf{a}_i}\,\mathbf{a}_i
```

This update projects $`\mathbf{x}_k`$ onto the hyperplane $`\mathbf{a}_i^T\mathbf{x} = b_i`$. The direction of motion is the normal $`\mathbf{a}_i`$ of the hyperplane, and the amount is given by the same formula as projection onto a line in Chapter 4, Section 2.2. When the original method, which cycles through the rows in order, is changed to pick rows at random, it has been proved to converge exponentially in expectation for consistent overdetermined systems [2].

**Example:** Solving $`x + 2y = 3`$, $`2x + 3y = 5`$ (solution $`(1, 1)`$) from $`(0, 0)`$ with the two rows in turn gives the following.

| Step $`k`$ | Row used | $`\mathbf{x}_k`$ |
|-----:|:-----:|:-----|
| 1 | 1 | $`(0.6, \; 1.2)`$ |
| 2 | 2 | $`(0.6308, \; 1.2462)`$ |
| 3 | 1 | $`(0.6062, \; 1.1969)`$ |
| 20 | 2 | $`(0.6789, \; 1.2141)`$ |
| 100 | 2 | $`(0.8273, \; 1.1152)`$ |
| 200 | 2 | $`(0.9204, \; 1.0530)`$ |

*Table 2. Iterates of the Kaczmarz method using the two rows in turn*

The first step is $`\frac{3 - 0}{1 + 4}(1, 2) = (0.6, 1.2)`$. The angle between the normals $`(1, 2)`$ and $`(2, 3)`$ of the two lines is only about 7 degrees, so the projections back and forth between the two lines advance toward the intersection only a little at a time. This too is the picture of a problem with a large condition number, as in Section 2.2.

---

<br>

## 4. Constraints, Lagrange Multipliers, Minimum Norms (9.3)

### 4.1 Vector Norms and Minimum Norm Points

Length is not the only way to measure the size of a vector. For $`\mathbf{v} = (v_1, \ldots, v_n)`$, the following three norms are common.

```math
\Vert\mathbf{v}\Vert_1 = \sum_i\vert v_i\vert, \qquad \Vert\mathbf{v}\Vert_2 = \sqrt{\sum_i v_i^2}, \qquad \Vert\mathbf{v}\Vert_\infty = \max_i\vert v_i\vert
```

Every norm must satisfy $`\Vert c\mathbf{v}\Vert = \vert c\vert\,\Vert\mathbf{v}\Vert`$ and the triangle inequality $`\Vert\mathbf{v} + \mathbf{w}\Vert \leq \Vert\mathbf{v}\Vert + \Vert\mathbf{w}\Vert`$. In $`\mathbb{R}^2`$ the unit ball $`\Vert\mathbf{v}\Vert \leq 1`$ is a diamond with corners on the axes for the $`\ell^1`$ norm, a circle for the $`\ell^2`$ norm, and a square for the $`\ell^\infty`$ norm. For $`p \geq 1`$ the unit ball of the $`\ell^p`$ norm $`(\sum_i\vert v_i\vert^p)^{1/p}`$ approaches the square as $`p`$ grows. For $`p < 1`$ it is not a norm. For example, with $`p = 1/2`$, $`\mathbf{v} = (1, 0)`$ and $`\mathbf{w} = (0, 1)`$ have size 1, but $`\mathbf{v} + \mathbf{w}`$ has size $`(1 + 1)^2 = 4`$, which breaks the triangle inequality.

**Minimum norm points on a line.** The point of smallest norm on the line $`3x + 4y = 1`$ depends on the norm. Grow the unit ball until it first touches the line; that point is the answer.

| Norm | Minimum norm point | Minimum norm |
|:-----|:-----|-----:|
| $`\ell^1`$ | $`(0, \; 1/4)`$ | $`1/4`$ |
| $`\ell^2`$ | $`(3/25, \; 4/25)`$ | $`1/5`$ |
| $`\ell^\infty`$ | $`(1/7, \; 1/7)`$ | $`1/7`$ |

*Table 3. Minimum norm points of the three norms on the line 3x + 4y = 1*

- $`\ell^2`$: it is the foot of the perpendicular from the origin to the line, so it is a point $`t(3, 4)`$ along the normal $`(3, 4)`$, and $`25t = 1`$ gives $`t = 1/25`$.
- $`\ell^\infty`$: the corner $`(t, t)`$ of the square touches first, so $`7t = 1`$.
- $`\ell^1`$: the corner $`(0, t)`$ of the diamond touches first. To reduce $`\vert x\vert + \vert y\vert`$ it pays to use only $`y`$, which has the larger coefficient.

> **Key Point:** The solution of $`\ell^1`$ minimization is usually a **sparse** vector with many zero components, because the diamond touches the constraint first at a sharp corner. The $`\ell^2`$ solution instead spreads small components evenly. That is why the $`\ell^1`$ norm is minimized in place of the number of nonzero components when that number is hard to reduce directly.

### 4.2 Lagrange Multipliers

We solve by calculus the problem of minimizing $`F(\mathbf{x}) = x_1^2 + x_2^2`$ under the constraint $`a_1x_1 + a_2x_2 = b`$ (the $`\ell^2`$ problem of Section 4.1). Lagrange's method multiplies the constraint by an unknown number $`\lambda`$ and subtracts it from $`F`$ to form the **Lagrangian**.

```math
L(\mathbf{x}, \lambda) = x_1^2 + x_2^2 - \lambda(a_1x_1 + a_2x_2 - b)
```

> **Definition:** **Lagrange multiplier.** An unknown $`\lambda`$ introduced for each constraint. Solving the system that sets all partial derivatives of the Lagrangian to zero gives the candidates for the constrained minimum together with the value of $`\lambda`$.

Set the three partial derivatives to zero.

```math
\frac{\partial L}{\partial x_1} = 2x_1 - \lambda a_1 = 0, \qquad \frac{\partial L}{\partial x_2} = 2x_2 - \lambda a_2 = 0, \qquad \frac{\partial L}{\partial\lambda} = -(a_1x_1 + a_2x_2 - b) = 0
```

The last equation is the constraint itself. The first two give $`\mathbf{x} = \frac{\lambda}{2}(a_1, a_2)`$, and substituting into the constraint gives $`\frac{\lambda}{2}(a_1^2 + a_2^2) = b`$. Therefore

```math
\lambda^* = \frac{2b}{a_1^2 + a_2^2}, \qquad \mathbf{x}^* = \frac{b}{a_1^2 + a_2^2}(a_1, a_2), \qquad F^* = \frac{b^2}{a_1^2 + a_2^2}
```

With $`(a_1, a_2) = (3, 4)`$ and $`b = 1`$, $`\mathbf{x}^* = (3/25, 4/25)`$, the same as the $`\ell^2`$ point of Table 3.

**Geometric meaning.** The first two equations say $`\nabla F = \lambda\,\nabla(a_1x_1 + a_2x_2)`$, that is, at the minimum point the gradient of $`F`$ is parallel to the normal $`(a_1, a_2)`$ of the constraint line. If the gradient had a component along the line, moving along the line would reduce $`F`$ further. So at the minimum point the level curve (a circle) is tangent to the constraint line.

**Meaning of the multiplier.** Differentiating $`F^* = b^2/(a_1^2 + a_2^2)`$ with respect to $`b`$ gives $`2b/(a_1^2 + a_2^2) = \lambda^*`$. The Lagrange multiplier is the rate at which the minimum value changes when the right side $`b`$ of the constraint changes slightly.

### 4.3 Quadratic Programs with Equality Constraints

Now minimize a quadratic function in $`\mathbb{R}^n`$ under $`m`$ equality constraints. $`S`$ is an $`n \times n`$ symmetric positive definite matrix, and $`A`$ is an $`m \times n`$ matrix of rank $`m`$.

```math
\text{Minimize } F(\mathbf{x}) = \frac{1}{2}\mathbf{x}^T S\mathbf{x} \quad \text{subject to } A\mathbf{x} = \mathbf{b}
```

The textbook writes the constraint as $`A^T\mathbf{x} = \mathbf{b}`$ with an $`n \times m`$ matrix $`A`$, so in the formulas below $`A`$ and $`A^T`$ trade places compared with the textbook. This section writes $`A\mathbf{x} = \mathbf{b}`$, as the earlier chapters do.

With one multiplier per constraint, $`\boldsymbol{\lambda} \in \mathbb{R}^m`$, the Lagrangian is $`L = \frac{1}{2}\mathbf{x}^T S\mathbf{x} - \boldsymbol{\lambda}^T(A\mathbf{x} - \mathbf{b})`$. Setting the derivatives to zero with the gradient formulas of Section 1.2 gives

```math
S\mathbf{x} - A^T\boldsymbol{\lambda} = \mathbf{0}, \qquad A\mathbf{x} = \mathbf{b}
```

The first equation gives $`\mathbf{x} = S^{-1}A^T\boldsymbol{\lambda}`$, and substituting into the second gives $`AS^{-1}A^T\boldsymbol{\lambda} = \mathbf{b}`$. $`S^{-1}`$ is also positive definite, and since $`A`$ has rank $`m`$, $`A^T\mathbf{y} \neq \mathbf{0}`$ whenever $`\mathbf{y} \neq \mathbf{0}`$, so by Chapter 6, Section 3.11, $`AS^{-1}A^T`$ is positive definite and invertible. Therefore

```math
\boldsymbol{\lambda}^* = (AS^{-1}A^T)^{-1}\mathbf{b}, \qquad \mathbf{x}^* = S^{-1}A^T(AS^{-1}A^T)^{-1}\mathbf{b}, \qquad F^* = \frac{1}{2}\mathbf{b}^T(AS^{-1}A^T)^{-1}\mathbf{b}
```

and, as in Section 4.2, $`\partial F^*/\partial\mathbf{b} = \boldsymbol{\lambda}^*`$.

**Example:** Minimize $`F = \frac{1}{2}(x_1^2 + 4x_2^2)`$ subject to $`2x_1 + x_2 = 5`$. Here $`S = \text{diag}(1, 4)`$, $`A = (2 \;\; 1)`$, $`\mathbf{b} = 5`$.

- $`AS^{-1}A^T = 2 \cdot 1 \cdot 2 + 1 \cdot \frac{1}{4} \cdot 1 = \frac{17}{4}`$, so $`\lambda^* = 5 \cdot \frac{4}{17} = \frac{20}{17}`$.
- $`\mathbf{x}^* = S^{-1}A^T\lambda^* = \frac{20}{17}(2, \; \frac{1}{4}) = (\frac{40}{17}, \; \frac{5}{17})`$, and $`2 \cdot \frac{40}{17} + \frac{5}{17} = 5`$.
- $`F^* = \frac{1}{2} \cdot 5 \cdot \frac{20}{17} = \frac{50}{17}`$. Differentiating $`F^* = 2b^2/17`$ with respect to $`b`$ gives $`4b/17 = 20/17 = \lambda^*`$.

**The saddle point matrix.** Writing the two equations as one system (with the sign of the multiplier flipped, taking $`-\boldsymbol{\lambda}`$ as the unknown) gives the following $`(n + m) \times (n + m)`$ symmetric matrix.

```math
K\begin{pmatrix} \mathbf{x} \\ -\boldsymbol{\lambda} \end{pmatrix} = \begin{pmatrix} S & A^T \\ A & 0 \end{pmatrix}\begin{pmatrix} \mathbf{x} \\ -\boldsymbol{\lambda} \end{pmatrix} = \begin{pmatrix} \mathbf{0} \\ \mathbf{b} \end{pmatrix}
```

$`K`$ is called the KKT matrix (Karush-Kuhn-Tucker matrix). Block elimination, subtracting $`AS^{-1}`$ times the first block row from the second, turns the lower right block into $`-AS^{-1}A^T`$ (the Schur complement). So the pivots of $`K`$ are $`n`$ positive ones from $`S`$ and $`m`$ negative ones from $`-AS^{-1}A^T`$. Writing this elimination as $`K = L\,\text{diag}(S, \, -AS^{-1}A^T)\,L^T`$ ($`L`$ invertible) shows that $`K`$ is congruent to a block diagonal matrix, so by Chapter 6, Section 3.11 its eigenvalues are also $`n`$ positive and $`m`$ negative. The $`K = \begin{pmatrix} 1 & 0 & 2 \\ 0 & 4 & 1 \\ 2 & 1 & 0 \end{pmatrix}`$ of the example above has pivots $`1, 4, -17/4`$ and eigenvalues about $`4.32, 2.35, -1.67`$. $`K`$ is neither positive nor negative definite, and $`(\mathbf{x}^*, \boldsymbol{\lambda}^*)`$ is not a minimum of the Lagrangian but a saddle point (convex in $`\mathbf{x}`$, linear in $`\boldsymbol{\lambda}`$).

**Inequality constraints.** If a constraint is an inequality such as $`\mathbf{a}_i^T\mathbf{x} \geq b_i`$, its multiplier in the Lagrangian of this section must satisfy $`\lambda_i \geq 0`$. Only the constraints that hold with equality at the minimum point (active constraints) can have positive multipliers; a constraint that does not hold with equality has $`\lambda_i = 0`$, and the answer is the same without it. Not knowing in advance which constraints are active is what makes problems with inequality constraints hard.

### 4.4 The Minimum Norm Solution and Regularized Least Squares

**The minimum norm solution.** Setting $`S = I`$ in Section 4.3 gives the problem of finding the shortest solution among the solutions of $`A\mathbf{x} = \mathbf{b}`$. The answer is

```math
\mathbf{x}^* = A^T(AA^T)^{-1}\mathbf{b}
```

which is $`A^+\mathbf{b}`$ with the right inverse $`A^+ = A^T(AA^T)^{-1}`$ of Chapter 4, Section 5.3. Chapter 4, Sections 1.7 and 5 showed geometrically that the minimum length solution lies in the row space; here the same answer comes from optimization. $`\mathbf{x}^* = A^T\boldsymbol{\lambda}^*`$ is a combination of the rows of $`A`$, so it lies in the row space.

**Regularized least squares.** Minimize the least squares error plus a penalty on the size of the solution ($`\alpha > 0`$).

```math
F(\mathbf{x}) = \Vert A\mathbf{x} - \mathbf{b}\Vert^2 + \alpha\Vert\mathbf{x}\Vert^2
```

By Section 1.2, $`\nabla F = 2A^T(A\mathbf{x} - \mathbf{b}) + 2\alpha\mathbf{x}`$, so the minimum point solves the following.

```math
(A^T A + \alpha I)\,\mathbf{x}_\alpha = A^T\mathbf{b}
```

$`A^T A`$ is positive semidefinite with eigenvalues $`\sigma_i^2 \geq 0`$, so the eigenvalues of $`A^T A + \alpha I`$ are $`\sigma_i^2 + \alpha > 0`$. Therefore, even if the columns of $`A`$ are dependent, $`A^T A + \alpha I`$ is positive definite and there is exactly one solution $`\mathbf{x}_\alpha`$. Machine learning calls this ridge regression and uses it to prevent overfitting, where the solution grows too large.

**The solution through the SVD.** Substituting $`A = U\Sigma V^T`$ (Chapter 7) gives the following.

```math
\mathbf{x}_\alpha = \sum_{\sigma_i > 0}\frac{\sigma_i}{\sigma_i^2 + \alpha}(\mathbf{u}_i^T\mathbf{b})\,\mathbf{v}_i
```

Regularization replaces the coefficient $`1/\sigma_i`$ in each singular direction by $`\sigma_i/(\sigma_i^2 + \alpha)`$. When $`\sigma_i`$ is much larger than $`\sqrt{\alpha}`$ it barely changes, and when it is much smaller it is cut down sharply. Small singular values are the directions that amplify a small error in $`\mathbf{b}`$ by $`1/\sigma_i`$, so regularization suppresses those directions and stabilizes the solution. As $`\alpha \to 0^+`$, $`\sigma_i/(\sigma_i^2 + \alpha) \to 1/\sigma_i`$, so $`\mathbf{x}_\alpha \to \sum(1/\sigma_i)(\mathbf{u}_i^T\mathbf{b})\mathbf{v}_i = A^+\mathbf{b}`$, the minimum norm least squares solution given by the pseudoinverse.

**Example:** For $`A = \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}`$ and $`\mathbf{b} = (1, 3)`$ from Chapter 4, Section 3.9, $`A^T A = \begin{pmatrix} 2 & 2 \\ 2 & 2 \end{pmatrix}`$ and $`A^T\mathbf{b} = (4, 4)`$. By symmetry put $`\mathbf{x}_\alpha = (t, t)`$; then $`(4 + \alpha)t = 4`$, so $`\mathbf{x}_\alpha = \frac{4}{4 + \alpha}(1, 1)`$. For $`\alpha = 1, 0.1, 0.001`$, $`t = 0.8, 0.9756, 0.99975`$, and as $`\alpha \to 0`$ it approaches $`A^+\mathbf{b} = (1, 1)`$ from Self-Check Question 5 of Chapter 4. Through the SVD, $`\sigma_1 = 2`$, $`\mathbf{u}_1 = \mathbf{v}_1 = (1, 1)/\sqrt{2}`$, and $`\mathbf{u}_1^T\mathbf{b} = 4/\sqrt{2}`$, so $`\mathbf{x}_\alpha = \frac{2}{4 + \alpha}\cdot\frac{4}{\sqrt{2}}\cdot\frac{(1, 1)}{\sqrt{2}}`$, the same answer.

---

<br>

## Concept Applications

**True/False Check:**

| Statement | Judgment and Reason |
|:-----|:-----|
| For every square matrix $`A`$, $`\nabla(\mathbf{x}^T A\mathbf{x}) = 2A\mathbf{x}`$. | **F.** In general it is $`(A + A^T)\mathbf{x}`$, and it is $`2A\mathbf{x}`$ only when $`A`$ is symmetric (Section 1.2). |
| If the Hessian matrix at a critical point is indefinite, the point is a saddle point. | **T.** The function rises along directions with positive eigenvalues and falls along directions with negative eigenvalues (Section 1.4). |
| On the quadratic model function, fixed-step gradient descent converges however large $`\eta`$ is. | **F.** It converges only when $`0 < \eta < 2/\lambda_{\max}`$ (Section 2.1). |
| Backpropagation computes the product of Jacobian matrices from the output side, so each step is only a vector-matrix product. | **T.** The loss is a scalar, so the leftmost factor is a row vector (Section 3.2). |
| If $`\alpha > 0`$, regularized least squares has exactly one solution even when the columns of $`A`$ are dependent. | **T.** The eigenvalues of $`A^T A + \alpha I`$ are $`\sigma_i^2 + \alpha > 0`$, so it is invertible (Section 4.4). |
| A Lagrange multiplier is the rate at which the minimum value changes when the right side of the constraint changes. | **T.** Sections 4.2 and 4.3 show $`\partial F^*/\partial\mathbf{b} = \boldsymbol{\lambda}^*`$. |

---

<br>

## Summary

| Concept | Key Summary |
|:-----|:-----|
| Gradient | The column vector $`\nabla F`$ of partial derivatives, with $`F(\mathbf{x} + \Delta\mathbf{x}) \approx F(\mathbf{x}) + (\Delta\mathbf{x})^T\nabla F`$; $`-\nabla F`$ is the direction of fastest descent. |
| Gradients in matrix notation | $`\nabla(\mathbf{a}^T\mathbf{x}) = \mathbf{a}`$, $`\nabla(\mathbf{x}^T A\mathbf{x}) = (A + A^T)\mathbf{x}`$, and $`\nabla\frac{1}{2}\Vert A\mathbf{x} - \mathbf{b}\Vert^2 = A^T(A\mathbf{x} - \mathbf{b})`$. |
| Quadratic model function | The minimum point of $`F = \frac{1}{2}\mathbf{x}^T S\mathbf{x} - \mathbf{b}^T\mathbf{x}`$ is the solution of $`S\mathbf{x} = \mathbf{b}`$, and the minimum value is $`-\frac{1}{2}\mathbf{b}^T S^{-1}\mathbf{b}`$. |
| Jacobian matrix | The $`m \times n`$ matrix with $`J_{ij} = \partial f_i/\partial x_j`$, with $`\mathbf{f}(\mathbf{x} + \Delta\mathbf{x}) \approx \mathbf{f}(\mathbf{x}) + J\Delta\mathbf{x}`$. |
| Hessian matrix | The symmetric matrix of second partial derivatives; at a critical point, positive definite means a local minimum, negative definite a local maximum, and indefinite a saddle point. |
| Gradient of a matrix variable | Defined with the Frobenius inner product; $`\nabla(\mathbf{u}^T X\mathbf{v}) = \mathbf{u}\mathbf{v}^T`$ and $`\nabla\log\det X = (X^{-1})^T`$. |
| Gradient descent | $`\mathbf{x}_{k+1} = \mathbf{x}_k - \eta\nabla F`$; on the quadratic model it converges when $`0 < \eta < 2/\lambda_{\max}`$, and the best factor is $`(\kappa - 1)/(\kappa + 1)`$. |
| Condition number and zig-zag | A large condition number $`\kappa = \lambda_{\max}/\lambda_{\min}`$ stretches the level curves, so the path zig-zags and converges slowly. |
| Momentum | Adding $`\beta`$ times the previous direction improves, on the model of Section 2.2 ($`\kappa = 1/b`$), the per-step decrease of $`F`$ from $`((1 - b)/(1 + b))^2`$ to $`((1 - \sqrt{b})/(1 + \sqrt{b}))^2`$. |
| Newton's method | Solves $`H\Delta\mathbf{x} = -\nabla F`$; a quadratic function is solved in one step and the error is squared near the solution, but it is expensive for large problems. |
| Multivariable chain rule | The Jacobian matrix of a composition is the product of Jacobian matrices, $`\frac{\partial\mathbf{h}}{\partial\mathbf{x}} = \frac{\partial\mathbf{f}}{\partial\mathbf{g}}\frac{\partial\mathbf{g}}{\partial\mathbf{x}}`$. |
| Backpropagation | Reverse mode, multiplying from the output side, applying $`\partial\ell/\partial A = \mathbf{g}\mathbf{v}^T`$ and $`\partial\ell/\partial\mathbf{v} = A^T\mathbf{g}`$ to each linear layer. |
| Stochastic gradient descent | Updates with the gradient of a randomly chosen sample or mini-batch; fast at first and oscillating at the end. |
| Kaczmarz method | An update that projects onto the hyperplane given by one row's equation; it is SGD for least squares. |
| Norms and sparsity | The minimum norm point on a line is sparse for $`\ell^1`$, the foot of the perpendicular for $`\ell^2`$, and has components of equal size for $`\ell^\infty`$. |
| Lagrange multiplier | At the minimum point $`\nabla F`$ is parallel to the normal of the constraint, and the multiplier is $`\partial F^*/\partial b`$. |
| Equality-constrained quadratic program | $`\mathbf{x}^* = S^{-1}A^T(AS^{-1}A^T)^{-1}\mathbf{b}`$, and the KKT matrix is a saddle point matrix with $`n`$ positive and $`m`$ negative pivots. |
| Minimum norm solution | With $`S = I`$, $`\mathbf{x}^* = A^T(AA^T)^{-1}\mathbf{b} = A^+\mathbf{b}`$, the shortest solution, which lies in the row space. |
| Regularized least squares | $`(A^T A + \alpha I)\mathbf{x} = A^T\mathbf{b}`$ always has exactly one solution, which approaches $`A^+\mathbf{b}`$ as $`\alpha \to 0^+`$. |

---

<br>

## Self-Check Questions

1. **Quadratic model function:** For $`S = \begin{pmatrix} 2 & 1 \\ 1 & 3 \end{pmatrix}`$ and $`\mathbf{b} = (1, 2)`$, find the gradient, the minimum point, and the minimum value of $`F(\mathbf{x}) = \frac{1}{2}\mathbf{x}^T S\mathbf{x} - \mathbf{b}^T\mathbf{x}`$.

   <details>
   <summary>Answer</summary>

   $`\nabla F = S\mathbf{x} - \mathbf{b} = (2x_1 + x_2 - 1, \; x_1 + 3x_2 - 2)`$. $`S`$ is positive definite since $`D_1 = 2 > 0`$ and $`D_2 = 5 > 0`$, and $`S^{-1} = \frac{1}{5}\begin{pmatrix} 3 & -1 \\ -1 & 2 \end{pmatrix}`$ gives $`\mathbf{x}^* = S^{-1}\mathbf{b} = \frac{1}{5}(3 - 2, \; -1 + 4) = (0.2, \; 0.6)`$. The minimum value is $`-\frac{1}{2}\mathbf{b}^T\mathbf{x}^* = -\frac{1}{2}(0.2 + 1.2) = -0.7`$.

   </details>

2. **Classifying a critical point:** Find the critical points of $`F(x, y) = x^2 + 4xy + y^2`$ and classify them.

   <details>
   <summary>Answer</summary>

   $`\nabla F = (2x + 4y, \; 4x + 2y)`$, which is $`\mathbf{0}`$ only at the origin (the determinant of the coefficient matrix is $`4 - 16 = -12 \neq 0`$). $`H = \begin{pmatrix} 2 & 4 \\ 4 & 2 \end{pmatrix}`$ has trace 4 and determinant $`-12`$, so its eigenvalues are $`6`$ and $`-2`$. It is an indefinite matrix with mixed signs, so the origin is a saddle point. For example, along $`(1, 1)`$ the function rises as $`F = 6t^2`$, and along $`(1, -1)`$ it falls as $`F = -2t^2`$.

   </details>

3. **Chain rule:** For $`A = \begin{pmatrix} 1 & 0 & 2 \\ 0 & 1 & 1 \end{pmatrix}`$, $`\mathbf{g}(\mathbf{x}) = A\mathbf{x}`$, and $`f(\mathbf{g}) = \Vert\mathbf{g}\Vert^2`$, find the gradient of $`h(\mathbf{x}) = f(\mathbf{g}(\mathbf{x}))`$ as a product of Jacobian matrices, and give its value at $`\mathbf{x} = (1, 1, 1)`$.

   <details>
   <summary>Answer</summary>

   $`\partial f/\partial\mathbf{g} = 2\mathbf{g}^T`$ ($`1 \times 2`$) and $`\partial\mathbf{g}/\partial\mathbf{x} = A`$ ($`2 \times 3`$), so $`\partial h/\partial\mathbf{x} = 2\mathbf{g}^T A = 2\mathbf{x}^T A^T A`$. The gradient is its transpose, $`\nabla h = 2A^T A\mathbf{x}`$. At $`\mathbf{x} = (1, 1, 1)`$, $`\mathbf{g} = (3, 2)`$ and $`\nabla h = 2A^T(3, 2) = 2(3, \; 2, \; 6 + 2) = (6, \; 4, \; 16)`$.

   </details>

4. **Step size of gradient descent:** For fixed-step gradient descent on $`F = \frac{1}{2}(10x^2 + y^2)`$, find the range of $`\eta`$ that converges, the best fixed step, and the factor that multiplies the error at each step with that step.

   <details>
   <summary>Answer</summary>

   $`S = \text{diag}(10, 1)`$, so $`\lambda_{\max} = 10`$, $`\lambda_{\min} = 1`$, and $`\kappa = 10`$. The convergence condition is $`0 < \eta < 2/10 = 0.2`$. The best fixed step is $`\eta = 2/(10 + 1) = 2/11`$, and the factor is $`(10 - 1)/(10 + 1) = 9/11 \approx 0.82`$. Then the factors $`1 - \eta\lambda`$ in the two eigenvector directions are $`1 - 20/11 = -9/11`$ and $`1 - 2/11 = 9/11`$, equal in size.

   </details>

5. **Lagrange multiplier:** On the line $`x + 2y = 5`$, find the point that minimizes $`x^2 + y^2`$, the minimum value, and the Lagrange multiplier, and check that the derivative of the minimum value with respect to the right side of the constraint equals the multiplier.

   <details>
   <summary>Answer</summary>

   In the formula of Section 4.2, $`(a_1, a_2) = (1, 2)`$ and $`a_1^2 + a_2^2 = 5`$, so $`\mathbf{x}^* = \frac{5}{5}(1, 2) = (1, 2)`$, $`F^* = 25/5 = 5`$, and $`\lambda^* = 2 \cdot 5/5 = 2`$. Differentiating $`F^* = b^2/5`$ with respect to $`b`$ gives $`2b/5`$, which is 2 at $`b = 5`$, equal to $`\lambda^*`$. The gradient $`\nabla F = (2, 4) = 2(1, 2)`$ is also $`\lambda^*`$ times the normal $`(1, 2)`$.

   </details>

6. **Gradient of one layer:** For $`\ell = \Vert W\mathbf{v} - \mathbf{w}\Vert^2`$ with $`W = \begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}`$, $`\mathbf{v} = (1, 2)`$, and $`\mathbf{w} = (0, 0)`$, find $`\partial\ell/\partial W`$ and $`\partial\ell/\partial\mathbf{v}`$.

   <details>
   <summary>Answer</summary>

   $`\mathbf{g} = \partial\ell/\partial(W\mathbf{v}) = 2(W\mathbf{v} - \mathbf{w}) = (2, 4)`$. By the formulas of Section 3.3, $`\partial\ell/\partial W = \mathbf{g}\mathbf{v}^T = \begin{pmatrix} 2 \\ 4 \end{pmatrix}(1 \;\; 2) = \begin{pmatrix} 2 & 4 \\ 4 & 8 \end{pmatrix}`$ and $`\partial\ell/\partial\mathbf{v} = W^T\mathbf{g} = (2, 4)`$. The gradient matrix has rank one.

   </details>

7. **Regularized least squares:** For $`A = \begin{pmatrix} 1 \\ 1 \end{pmatrix}`$ and $`\mathbf{b} = (1, 3)`$, find the regularized least squares solution $`x_\alpha`$ as a formula in $`\alpha`$, and show that its limit as $`\alpha \to 0`$ is the least squares solution.

   <details>
   <summary>Answer</summary>

   $`A^T A = 2`$ and $`A^T\mathbf{b} = 4`$, so $`(2 + \alpha)x_\alpha = 4`$, that is, $`x_\alpha = 4/(2 + \alpha)`$. As $`\alpha \to 0`$, $`x_\alpha \to 2`$, which is the solution of the normal equation $`2\hat{x} = 4`$, the least squares fit to the average of 1 and 3. For $`\alpha > 0`$ the solution shrinks toward 0.

   </details>

---

<br>

## References

1. P. Bright, A. Edelman, and S. G. Johnson, "Matrix calculus (for machine learning and beyond)," arXiv:2501.14787, 2025. [Online]. Available: https://arxiv.org/abs/2501.14787
2. T. Strohmer and R. Vershynin, "A randomized Kaczmarz algorithm with exponential convergence," arXiv:math/0702226, 2007. [Online]. Available: https://arxiv.org/abs/math/0702226
