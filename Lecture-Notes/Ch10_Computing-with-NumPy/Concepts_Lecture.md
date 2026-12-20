# Chapter 10 — Computing Linear Algebra with NumPy

[Repository Guide](../../README.md) | [English](Concepts_Lecture.md) | [한국어](Concepts_Lecture.ko.md)

> **Last Updated:** 2026-12-20

> **Learning Objectives:**
> 1. Compute matrix products, transposes, and outer products with NumPy arrays and compare floating-point results within a tolerance
> 2. Solve linear systems with solve and the LU factorization, and explain why the inverse is not formed and why partial pivoting is used
> 3. Estimate with the condition number how much a small error in the data can grow in the solution, and explain the tolerance of the numerical rank
> 4. Solve least squares problems with the normal equations, the QR factorization, and lstsq, and explain the difference in accuracy among the three
> 5. Compute eigenvalues, the SVD, the matrix exponential, and products with circulant matrices by library calls, and check the hand computations of Chapters 1-9
> 6. Compute gradients numerically with centered differences to check the results of backpropagation

---

## Table of Contents

- [1. NumPy and Floating Point](#1-numpy-and-floating-point)
  - [1.1 Purpose of This Chapter and the Environment](#11-purpose-of-this-chapter-and-the-environment)
  - [1.2 Arrays and Matrix Products](#12-arrays-and-matrix-products)
  - [1.3 Floating Point and Machine Epsilon](#13-floating-point-and-machine-epsilon)
- [2. Linear Systems and the LU Factorization](#2-linear-systems-and-the-lu-factorization)
  - [2.1 solve and inv](#21-solve-and-inv)
  - [2.2 Why Partial Pivoting Is Needed](#22-why-partial-pivoting-is-needed)
  - [2.3 The LU Factorization in SciPy](#23-the-lu-factorization-in-scipy)
- [3. Condition Numbers and Numerical Rank](#3-condition-numbers-and-numerical-rank)
  - [3.1 The Condition Number and Error Amplification](#31-the-condition-number-and-error-amplification)
  - [3.2 The Hilbert Matrix and the Monomial Basis](#32-the-hilbert-matrix-and-the-monomial-basis)
  - [3.3 Numerical Rank](#33-numerical-rank)
- [4. Least Squares](#4-least-squares)
  - [4.1 Three Ways to Solve](#41-three-ways-to-solve)
  - [4.2 Why the Normal Equations Lose Accuracy](#42-why-the-normal-equations-lose-accuracy)
  - [4.3 When the Rank Is Deficient: lstsq and pinv](#43-when-the-rank-is-deficient-lstsq-and-pinv)
- [5. Eigenvalues and Singular Values](#5-eigenvalues-and-singular-values)
  - [5.1 eig and eigh](#51-eig-and-eigh)
  - [5.2 Why the Jordan Form Is Not Computed Numerically](#52-why-the-jordan-form-is-not-computed-numerically)
  - [5.3 The SVD and Low-Rank Approximation](#53-the-svd-and-low-rank-approximation)
- [6. The Matrix Exponential](#6-the-matrix-exponential)
  - [6.1 Computing with expm](#61-computing-with-expm)
  - [6.2 Why the Series and the Eigendecomposition Are Not Used](#62-why-the-series-and-the-eigendecomposition-are-not-used)
- [7. Numerical Differentiation and Gradient Checking](#7-numerical-differentiation-and-gradient-checking)
  - [7.1 Forward and Centered Differences](#71-forward-and-centered-differences)
  - [7.2 Checking Backpropagation Results](#72-checking-backpropagation-results)
- [8. Circulant Matrices and the FFT](#8-circulant-matrices-and-the-fft)
  - [8.1 Circulant Matrices and Their Eigenvectors](#81-circulant-matrices-and-their-eigenvectors)
  - [8.2 Eigenvalues and Products by the FFT](#82-eigenvalues-and-products-by-the-fft)
- [Concept Applications](#concept-applications)
- [Summary](#summary)
- [Self-Check Questions](#self-check-questions)
- [References](#references)

---

<br>

## 1. NumPy and Floating Point

### 1.1 Purpose of This Chapter and the Environment

Chapters 1 through 9 eliminated small matrices by hand, found eigenvalues from the characteristic equation, and computed pseudoinverses through factorizations. Hand computation is essential for understanding the concepts, but real matrices have hundreds to millions of dimensions, and their entries are real numbers with finitely many digits. So the actual computation is left to tested numerical libraries, and people decide which function to call and how far to trust the result. This chapter explains what is needed for those decisions, using NumPy in Python.

NumPy's linear algebra functions call the low-level libraries BLAS and LAPACK [1]. Appendix 4 of the textbook also names LAPACK as the first choice for dense matrix computations. So NumPy's results come from the same algorithms as those of other tools such as MATLAB or Julia. All code in this chapter was run with NumPy 2.3 and SciPy 1.17, and its output was checked. The last digits of the output may differ slightly with the BLAS and LAPACK implementation and the CPU, but the order of magnitude is the same.

Each section recomputes examples from Chapters 1-9, compares them with the hand computations, and shows numerical issues that hand computation does not reveal.

### 1.2 Arrays and Matrix Products

> **[Computer Programming]** In Python, `import numpy as np` imports the NumPy module under the name `np`. For an array made by `np.array`, `A[i, j]` gives an entry, `A[:, k]` the $`k`$-th column, and `A[k, :]` the $`k`$-th row, with indices counted from 0. `print` prints an array row by row.

```python
import numpy as np

A = np.array([[1.0, 2.0], [3.0, 4.0]])
B = np.array([[5.0, 6.0], [7.0, 8.0]])
print(A @ B)        # matrix product AB
print(A * B)        # entrywise product, not AB
print(A.T)          # transpose
# AB as a sum of (column k of A)(row k of B)
S = sum(np.outer(A[:, k], B[k, :]) for k in range(2))
print(np.array_equal(S, A @ B))
```

```text
[[19. 22.]
 [43. 50.]]
[[ 5. 12.]
 [21. 32.]]
[[1. 3.]
 [2. 4.]]
True
```

- `@` is the matrix product. The NumPy documentation recommends the `@` operator for matrix products of 2-D arrays [1].
- `*` multiplies entries in the same position. Writing the $`AB`$ of a formula as `A * B` is a common mistake.
- `np.outer(u, v)` is the column times row $`\mathbf{u}\mathbf{v}^T`$. The last two lines check the statement of Chapter 1, Section 5.7 that "$`AB`$ is the sum of columns of $`A`$ times rows of $`B`$".

A 1-D array `x = np.array([1.0, 2.0])` is neither a row vector nor a column vector. `A @ x` is computed as $`A\mathbf{x}`$, `x @ A` as $`\mathbf{x}^T A`$, and `x @ y` is the dot product.

### 1.3 Floating Point and Machine Epsilon

> **[Computer Architecture]** Computers store real numbers as floating-point numbers. The default real type of Python and NumPy is IEEE 754 double precision (64 bits), with 1 sign bit, 11 exponent bits, and 52 fraction bits. So it carries about 16 significant decimal digits, and a number such as 0.1 whose binary expansion does not terminate is stored rounded to the nearest representable number.

```python
import numpy as np

print(0.1 + 0.2 == 0.3)
print(f"{0.1 + 0.2:.17f}")
eps = np.finfo(float).eps
print(eps)
print(1.0 + eps > 1.0, 1.0 + eps / 2 > 1.0)
print(np.isclose(0.1 + 0.2, 0.3))
```

```text
False
0.30000000000000004
2.220446049250313e-16
True False
True
```

> **Definition:** **Machine epsilon.** The gap between 1 and the next larger floating-point number; in double precision $`\varepsilon = 2^{-52} \approx 2.2 \times 10^{-16}`$. The result of one operation is rounded to within a relative error of about $`\varepsilon`$ of the exact value.

Two habits follow from these results.

- **Do not compare floating-point results with `==`.** Check instead whether they agree within a tolerance with `np.isclose` (one number) or `np.allclose` (arrays).
- **Do not be surprised when a value that should be exactly 0 comes out around $`10^{-16}`$.** Where a pivot or singular value was 0 in hand computation, the computed result holds a very small number. The numerical rank of Section 3.3 deals with this problem.

---

<br>

## 2. Linear Systems and the LU Factorization

### 2.1 solve and inv

A linear system $`A\mathbf{x} = \mathbf{b}`$ with a square invertible matrix is solved by `np.linalg.solve`. According to the NumPy documentation, this function computes the solution with the LAPACK routine `gesv` and raises `LinAlgError` if $`A`$ is singular [2]. As Appendix 4 of the textbook notes, this LAPACK computation is elimination with row exchanges, that is, the $`PA = LU`$ of Chapter 2.

```python
import numpy as np

A = np.array([[2.0, 1.0, 1.0],
              [4.0, -6.0, 0.0],
              [-2.0, 7.0, 2.0]])
b = np.array([5.0, -2.0, 9.0])
x = np.linalg.solve(A, b)       # LU with row exchanges
print(x)
print(np.allclose(A @ x, b))
```

```text
[1. 1. 2.]
True
```

Formulas write the solution as $`\mathbf{x} = A^{-1}\mathbf{b}`$, but code does not compute it as `np.linalg.inv(A) @ b`. The operation counts of Chapter 2, Section 4.4 make the reason clear.

- `solve` uses about $`n^3/3`$ multiplications to reduce $`A`$ to $`U`$ and about $`n^2`$ to handle one right side.
- To form $`A^{-1}`$, all $`n`$ columns of $`I`$ must be solved as right sides, as in the Gauss-Jordan elimination of Chapter 2, Section 4.3, so the right sides alone cost about $`n \cdot n^2 = n^3`$ more. Then $`A^{-1}\mathbf{b}`$ costs another $`n^2`$.

Even with several right sides, the inverse is not needed. Find $`A = LU`$ once, and do only forward and back substitution for each right side. The inverse itself is rarely needed as an answer.

### 2.2 Why Partial Pivoting Is Needed

Chapter 2, Section 5.4 said that partial pivoting, which exchanges rows so that the entry of largest absolute value comes to the pivot position, reduces roundoff error. The effect is visible directly in the following example with a very small pivot.

```math
\begin{pmatrix} 10^{-20} & 1 \\ 1 & 1 \end{pmatrix}\begin{pmatrix} x_1 \\ x_2 \end{pmatrix} = \begin{pmatrix} 1 \\ 2 \end{pmatrix}, \qquad \text{exact solution } x_1 = \frac{1}{1 - 10^{-20}} \approx 1, \;\; x_2 \approx 1
```

The function below implements the elimination and back substitution of Chapter 2 as they are, without row exchanges.

```python
import numpy as np

def solve_no_pivot(A, b):
    # elimination without row exchanges, then back substitution
    A, b = A.astype(float), b.astype(float)
    n = len(b)
    for j in range(n - 1):
        for i in range(j + 1, n):
            m = A[i, j] / A[j, j]     # multiplier l_ij
            A[i, j:] -= m * A[j, j:]
            b[i] -= m * b[j]
    x = np.zeros(n)
    for i in range(n - 1, -1, -1):
        x[i] = (b[i] - A[i, i+1:] @ x[i+1:]) / A[i, i]
    return x

A = np.array([[1e-20, 1.0], [1.0, 1.0]])
b = np.array([1.0, 2.0])
print(solve_no_pivot(A, b))
print(np.linalg.solve(A, b))
```

```text
[0. 1.]
[1. 1.]
```

- The loop over `j` eliminates below the pivot of column $`j`$, and `m` is the multiplier $`l_{ij}`$ of Chapter 2. The last loop does back substitution from the bottom row up.
- Without row exchanges the multiplier is $`l_{21} = 10^{20}`$, and the second row becomes $`(0, \; 1 - 10^{20} \mid 2 - 10^{20})`$. With only 16 significant digits, both $`1 - 10^{20}`$ and $`2 - 10^{20}`$ round to $`-10^{20}`$, and the information carried by the 1 and 2 of the original row is lost. As a result $`x_2 = 1`$ is correct, but $`x_1 = (1 - x_2)/10^{-20} = 0`$ is completely wrong.
- `solve` exchanges the two rows and uses 1 as the pivot, so the multiplier is $`10^{-20}`$ and no information is lost.

Partial pivoting makes every multiplier satisfy $`\vert l_{ij}\vert \leq 1`$, which prevents a large multiplier from wiping out the information in another row. By hand we exchanged rows only when a pivot was 0, but the computer always exchanges rows, even when the pivot is not 0.

### 2.3 The LU Factorization in SciPy

When the factorization itself is needed, use SciPy's `scipy.linalg.lu`. Below is the partial pivoting example of Chapter 2, Section 5.4 with $`a = 1`$, $`b = 3`$, $`c = 2`$.

```python
import numpy as np
from scipy.linalg import lu

A = np.array([[1.0, 2.0, 1.0],
              [2.0, 4.0, 3.0],
              [3.0, 7.0, 2.0]])
P, L, U = lu(A)          # SciPy convention: A = P L U
print(P)
print(L)
print(U)
print(np.allclose(P.T @ A, L @ U))   # textbook form PA = LU
```

```text
[[0. 0. 1.]
 [0. 1. 0.]
 [1. 0. 0.]]
[[1.         0.         0.        ]
 [0.66666667 1.         0.        ]
 [0.33333333 0.5        1.        ]]
[[ 3.          7.          2.        ]
 [ 0.         -0.66666667  1.66666667]
 [ 0.          0.         -0.5       ]]
True
```

$`L`$ is the same as the $`L`$ of Chapter 2, Section 5.4, and every entry satisfies $`\vert l_{ij}\vert \leq 1`$. The entries $`b - \frac{2}{3}c = \frac{5}{3}`$ and $`a - \frac{1}{2}b = -\frac{1}{2}`$ of $`U`$ also match the formulas of Chapter 2, Section 5.4 with these values.

> **Caution:** The SciPy documentation writes the factorization as $`A = PLU`$ [3]. Compared with the textbook's $`PA = LU`$, SciPy's $`P`$ is the transpose (that is, the inverse) of the textbook's $`P`$. The $`P_{321}`$ of this example is symmetric, so the difference does not show, but in general `P.T @ A` is the textbook's $`PA`$, as in the last line of the code.

---

<br>

## 3. Condition Numbers and Numerical Rank

### 3.1 The Condition Number and Error Amplification

The data $`\mathbf{b}`$ contains measurement and roundoff errors. If $`\mathbf{b}`$ changes by $`\Delta\mathbf{b}`$, the solution changes by $`\Delta\mathbf{x} = A^{-1}\Delta\mathbf{b}`$. Appendix 7 of the textbook measures the sensitivity of the problem by the ratio of relative changes.

> **Definition:** **Condition number.** The condition number of an invertible matrix $`A`$ is $`\kappa(A) = \Vert A\Vert\,\Vert A^{-1}\Vert`$. With the spectral norm of Chapter 7, Section 3.3, $`\Vert A\Vert = \sigma_{\max}`$ and $`\Vert A^{-1}\Vert = 1/\sigma_{\min}`$, so $`\kappa(A) = \sigma_{\max}/\sigma_{\min}`$. By default `np.linalg.cond(A)` computes this value through the SVD [4].

Multiplying $`\Vert\mathbf{b}\Vert = \Vert A\mathbf{x}\Vert \leq \Vert A\Vert\,\Vert\mathbf{x}\Vert`$ by $`\Vert\Delta\mathbf{x}\Vert \leq \Vert A^{-1}\Vert\,\Vert\Delta\mathbf{b}\Vert`$ gives the following inequality.

```math
\frac{\Vert\Delta\mathbf{x}\Vert}{\Vert\mathbf{x}\Vert} \leq \kappa(A)\,\frac{\Vert\Delta\mathbf{b}\Vert}{\Vert\mathbf{b}\Vert}
```

The relative error in the data can grow by up to a factor of $`\kappa(A)`$ in the solution. In double precision the data already has a relative error of about $`\varepsilon`$, which gives the following rough estimate.

> **Key Point:** A condition number of $`10^k`$ loses about $`k`$ significant digits of the solution. Double precision has about 16 significant digits, so a matrix whose $`\kappa(A)`$ is near $`10^{16}`$ is effectively singular to the computer.

$`\sigma_{\min}`$ is also the distance from $`A`$ to the nearest singular matrix (Appendix 7 of the textbook). Setting the smallest singular value in the SVD $`A = U\Sigma V^T`$ to 0 gives a singular matrix at exactly that distance. So a large $`\kappa(A) = \sigma_{\max}/\sigma_{\min}`$ means that $`A`$ is close to a singular matrix relative to the size of $`A`$.

```python
import numpy as np

A = np.array([[1.0, 1.0], [1.0, 1.0001]])
b = np.array([2.0, 2.0001])
db = np.array([0.0, 0.0001])        # small change in the data
x = np.linalg.solve(A, b)
dx = np.linalg.solve(A, b + db) - x
rel_b = np.linalg.norm(db) / np.linalg.norm(b)
rel_x = np.linalg.norm(dx) / np.linalg.norm(x)
print(f"{rel_b:.2e} {rel_x:.2e} {rel_x / rel_b:.0f}")
print(f"{np.linalg.cond(A):.0f}")   # sigma_max / sigma_min
```

```text
3.54e-05 1.00e+00 28285
40002
```

The two columns are nearly parallel, so $`\kappa(A) \approx 4 \times 10^4`$. Changing $`\mathbf{b}`$ by a relative $`3.5 \times 10^{-5}`$ moves the solution from $`(1, 1)`$ to $`(0, 2)`$, a relative change of 1. The amplification of about 28,000 is below the bound 40,002 of the inequality.

### 3.2 The Hilbert Matrix and the Monomial Basis

Chapter 8, Section 3.9 said that $`1, x, x^2, \ldots`$ is an ill-conditioned basis on $`[0, 1]`$. The matrix $`H_{ij} = 1/(i + j + 1)`$ ($`i, j = 0, \ldots, n-1`$) of the inner products $`\int_0^1 x^i x^j\,dx = 1/(i + j + 1)`$ of this basis is called the Hilbert matrix. Build $`\mathbf{b} = H\mathbf{x}`$ so that the answer is $`\mathbf{x} = (1, \ldots, 1)`$, and solve.

```python
import numpy as np

for n in (4, 8, 12):
    i = np.arange(n)
    H = 1.0 / (i[:, None] + i[None, :] + 1)   # Hilbert matrix
    x = np.ones(n)
    xh = np.linalg.solve(H, H @ x)
    err = np.max(np.abs(xh - x))
    print(n, f"{np.linalg.cond(H):.1e}", f"{err:.1e}")
```

```text
4 1.6e+04 5.0e-14
8 1.5e+10 1.2e-07
12 1.7e+16 5.2e-01
```

`i[:, None] + i[None, :]` builds the matrix whose $`(i, j)`$ entry is $`i + j`$. The condition number grows by about $`10^6`$ each time $`n`$ increases by 4, and the error grows with it, staying roughly below $`\kappa(H)\,\varepsilon`$. At $`n = 12`$, $`\kappa \approx 10^{16}`$, and not even the first digit of the solution can be trusted. This is what the observation of Chapter 8, that $`x^{10}`$ is nearly a combination of lower powers, looks like in numbers. That is why polynomial approximation uses an orthogonal basis such as the Legendre polynomials of Chapter 8, Sections 3.10 and 3.11.

### 3.3 Numerical Rank

By hand, the rank is the number of pivots, but with roundoff error a pivot that should be 0 remains as a very small number. NumPy's `matrix_rank` computes the singular values by the SVD and counts the singular values larger than a tolerance as the rank. The default tolerance is $`\sigma_{\max}\cdot\max(m, n)\cdot\varepsilon`$ [5].

```python
import numpy as np

A = np.array([[1.0, 2.0, 11.0, 17.0],
              [3.0, 7.0, 37.0, 57.0]])
print(np.linalg.matrix_rank(A))
print(np.linalg.svd(A, compute_uv=False))
B = np.array([[1.0, 2.0], [2.0, 4.0 + 1e-15]])
print(np.linalg.svd(B, compute_uv=False))
print(np.linalg.matrix_rank(B))
print(np.linalg.matrix_rank(B, tol=1e-20))
```

```text
2
[71.3511186   0.13369646]
[5.00000000e+00 5.78649146e-16]
1
2
```

- The first matrix is Example 1 of Chapter 3, Section 3.6, and the rank 2 matches the hand computation.
- In $`B`$ the second row differs from twice the first row by $`10^{-15}`$. Computed exactly, its rank is 2, but the second singular value $`5.8 \times 10^{-16}`$ is below the tolerance $`5 \cdot 2 \cdot \varepsilon \approx 2.2 \times 10^{-15}`$, so the default gives rank 1. Lowering the tolerance to $`10^{-20}`$ gives 2.

The numerical rank is not determined by the matrix alone; it depends on the tolerance. If the entries already carry errors of about $`10^{-6}`$, as with measured data, singular values smaller than that should be treated as noise, so give a tolerance that matches the precision of the data directly through `tol`.

---

<br>

## 4. Least Squares

### 4.1 Three Ways to Solve

Solve the line fit of Chapter 4, Section 3.3 (three points $`(0, 6)`$, $`(1, 0)`$, $`(2, 0)`$, best line $`\hat{y} = -3x + 5`$) with the three methods learned in Chapter 4. The column order in this section is $`(x, 1)`$, as in Chapter 4.

```python
import numpy as np

A = np.array([[0.0, 1.0], [1.0, 1.0], [2.0, 1.0]])
b = np.array([6.0, 0.0, 0.0])
x1 = np.linalg.solve(A.T @ A, A.T @ b)      # normal equations
Q, R = np.linalg.qr(A)                      # A = QR
x2 = np.linalg.solve(R, Q.T @ b)
x3, res, rank, s = np.linalg.lstsq(A, b)    # SVD based
print(x1, x2, x3)
```

```text
[-3.  5.] [-3.  5.] [-3.  5.]
```

- **Normal equations:** Solve $`A^T A\hat{\mathbf{x}} = A^T\mathbf{b}`$ of Chapter 4, Section 3 directly.
- **QR factorization:** As in Chapter 4, Section 4.10, $`A = QR`$ turns the normal equations into $`R\hat{\mathbf{x}} = Q^T\mathbf{b}`$. $`R`$ is upper triangular, so back substitution solves it (the code above simply uses `solve`).
- **lstsq:** Solves with singular values. The return values include the singular values `s` and the rank, and by default singular values smaller than $`\sigma_{\max}\cdot\max(m, n)\cdot\varepsilon`$ are treated as zero [6].

On a small example the three methods give the same answer. The difference appears when the condition number is large.

### 4.2 Why the Normal Equations Lose Accuracy

If $`A = U\Sigma V^T`$, then $`A^T A = V\Sigma^2 V^T`$, so the singular values of $`A^T A`$ are $`\sigma_i^2`$. Therefore the following holds.

```math
\kappa(A^T A) = \frac{\sigma_{\max}^2}{\sigma_{\min}^2} = \kappa(A)^2
```

The normal equations amount to solving a problem with the condition number squared. By the estimate of Section 3.1, the number of digits lost doubles. QR and lstsq factor $`A`$ directly without forming $`A^T A`$, so they avoid this squaring. The difference shows up in polynomial fitting.

```python
import numpy as np

t = np.linspace(0, 1, 50)
A = np.vander(t, 12, increasing=True)   # columns 1, t, ..., t^11
x = np.ones(12)
b = A @ x
print(f"{np.linalg.cond(A):.1e} {np.linalg.cond(A.T @ A):.1e}")
xn = np.linalg.solve(A.T @ A, A.T @ b)      # normal equations
xl = np.linalg.lstsq(A, b)[0]               # SVD based
print(f"{np.max(np.abs(xn - x)):.1e}")
print(f"{np.max(np.abs(xl - x)):.1e}")
```

```text
1.2e+08 1.3e+16
4.7e-02
1.7e-09
```

`np.vander(t, 12, increasing=True)` is the $`50 \times 12`$ matrix with columns $`1, t, t^2, \ldots, t^{11}`$, the parabola fit of Chapter 4, Section 3.10 extended to a polynomial of degree 11. $`\kappa(A) \approx 1.2 \times 10^8`$ and $`\kappa(A^T A) \approx 1.3 \times 10^{16} \approx \kappa(A)^2`$. The error of the normal equations is around $`10^{-2}`$, wrong from the second digit of the coefficients, while the error of lstsq is around $`10^{-9}`$.

> **Key Point:** Use the normal equations for theory and hand computation, and use the QR factorization or `lstsq` when solving least squares on a computer. The moment $`A^T A`$ is formed explicitly, the condition number is squared.

### 4.3 When the Rank Is Deficient: lstsq and pinv

If the columns of $`A`$ are dependent, the normal equations have infinitely many solutions (Chapter 4, Section 3.9). Then `lstsq` returns the shortest of them, that is, $`A^+\mathbf{b}`$ [6]. `np.linalg.pinv` computes the pseudoinverse by the SVD and by default treats singular values at or below $`10^{-15}\,\sigma_{\max}`$ as zero [7].

```python
import numpy as np

A = np.array([[1.0, 1.0], [1.0, 1.0]])
b = np.array([1.0, 3.0])
x, res, rank, s = np.linalg.lstsq(A, b)
print(x, rank)                      # minimum norm solution
print(np.linalg.pinv(A) @ b)

A = np.array([[-1, 1, 0, 0], [-1, 0, 1, 0], [0, -1, 1, 0],
              [-1, 0, 0, 1], [0, -1, 0, 1]], dtype=float)
print(np.linalg.matrix_rank(A))
print(np.round(8 * np.linalg.pinv(A), 10) + 0.0)
```

```text
[1. 1.] 1
[1. 1.]
3
[[-2. -2.  0. -2.  0.]
 [ 2.  0. -2.  0. -2.]
 [ 0.  3.  3. -1. -1.]
 [ 0. -1. -1.  3.  3.]]
```

- The first example is the matrix of Chapter 4, Section 3.9, and it matches $`A^+\mathbf{b} = (1, 1)`$ of Self-Check Question 5 of Chapter 4. The rank 1 also comes out correctly.
- The second example is the $`5 \times 4`$ matrix of Chapter 4, Section 5.11, and $`8A^+`$ equals the matrix that Chapter 4 found through $`A = CR`$. `np.round(..., 10) + 0.0` removes roundoff errors around $`10^{-16}`$ and turns `-0.` into `0.` to make the output easier to read.

---

<br>

## 5. Eigenvalues and Singular Values

### 5.1 eig and eigh

Eigenvalues are the roots of the characteristic equation $`\det(A - \lambda I) = 0`$, but libraries do not form and solve this polynomial. For general matrices `np.linalg.eig` uses the LAPACK routine `geev`, returns the eigenvalues in no particular order, and returns the eigenvectors as columns normalized to length 1 [8]. According to Appendix 4 of the textbook, LAPACK finds eigenvalues by the shifted QR method.

For symmetric matrices use `np.linalg.eigh`. This function uses the LAPACK routine `syevd`, returns the real eigenvalues in ascending order, and reads only the lower triangular part of the matrix [9].

```python
import numpy as np

A = np.array([[0.8, 0.3], [0.2, 0.7]])   # Markov matrix
lam, X = np.linalg.eig(A)
print(lam)
k = np.argmax(lam.real)                  # eigenvalue 1
print(X[:, k] / X[:, k].sum())           # rescale to sum 1
S = np.array([[5.0, 4.0], [4.0, 5.0]])
lam, Q = np.linalg.eigh(S)               # ascending order
print(lam)
print(np.allclose(Q @ np.diag(lam) @ Q.T, S))
```

```text
[1.  0.5]
[0.6 0.4]
[1. 9.]
True
```

- The Markov matrix of Chapter 6, Section 2.6 gives the eigenvalues 1 and 0.5. The eigenvectors of `eig` have length 1 and no fixed sign, so dividing by the sum of the components matches the steady state $`(0.6, 0.4)`$ of Chapter 6. The order is not fixed, so `np.argmax` finds the position of the eigenvalue 1.
- $`S = \begin{pmatrix} 5 & 4 \\ 4 & 5 \end{pmatrix}`$ of Chapter 6, Section 3.9 gives the eigenvalues 1 and 9 in ascending order, and the last line checks the spectral decomposition $`S = Q\Lambda Q^T`$ of Chapter 6, Section 3.2.

Using `eig` on a symmetric matrix still gives correct eigenvalues, but roundoff can attach tiny imaginary parts or leave the eigenvectors not exactly orthogonal. For a matrix known to be symmetric, use `eigh` to be guaranteed real eigenvalues and orthonormal eigenvectors.

### 5.2 Why the Jordan Form Is Not Computed Numerically

The Jordan form of Chapter 8, Sections 3.5-3.8 shows the structure of matrices that cannot be diagonalized, but numerical computation does not use it. A tiny change in the entries changes the form completely.

```python
import numpy as np

for e in (0.0, 1e-10):
    A = np.array([[1.0, 1.0], [e, 1.0]])
    print(e, np.linalg.eigvals(A))
```

```text
0.0 [1. 1.]
1e-10 [1.00001 0.99999]
```

$`\begin{pmatrix} 1 & 1 \\ 0 & 1 \end{pmatrix}`$ is a Jordan block with the repeated eigenvalue 1 and only one eigenvector. Changing the lower left entry to $`\epsilon`$ makes the characteristic equation $`(1 - \lambda)^2 = \epsilon`$, so the eigenvalues are $`1 \pm \sqrt{\epsilon}`$. A change of $`\epsilon = 10^{-10}`$ moves the eigenvalues by $`10^{-5}`$, an amplification of $`10^5`$, and since the two eigenvalues are now distinct, the matrix becomes diagonalizable. Roundoff error alone turns a Jordan block into a diagonalizable matrix, so whether a computed matrix has a Jordan form cannot be decided.

Appendix 7 of the textbook gives the condition number of a simple eigenvalue $`\lambda`$ as $`1/\vert\mathbf{y}^T\mathbf{x}\vert`$. Here $`\mathbf{x}`$ and $`\mathbf{y}`$ are unit vectors with $`A\mathbf{x} = \lambda\mathbf{x}`$ and $`A^T\mathbf{y} = \lambda\mathbf{y}`$. A symmetric matrix has $`\mathbf{y} = \mathbf{x}`$, so its condition number is 1, the best possible, while for a matrix close to a Jordan block, as in the example above, $`\mathbf{y}^T\mathbf{x}`$ is close to 0 and the condition number is very large.

Actual computations use instead factorizations with orthogonal matrices, such as the SVD. Orthogonal matrices do not change lengths, so they do not amplify errors.

### 5.3 The SVD and Low-Rank Approximation

`np.linalg.svd(A)` returns $`U`$, the array of singular values, and $`V^T`$, in that order. Note that the third value is $`V^T`$, not $`V`$. The matrix of Chapter 7, Section 1.5 gives the best rank one approximation of Chapter 7, Section 3.2.

```python
import numpy as np

A = np.array([[5.0, 4.0], [0.0, 3.0]])
U, s, Vt = np.linalg.svd(A)
print(s, s**2)                           # 3*sqrt(5), sqrt(5)
A1 = s[0] * np.outer(U[:, 0], Vt[0])     # best rank one
print(A1)
print(np.linalg.norm(A - A1, 2))         # equals s[1]
```

```text
[6.70820393 2.23606798] [45.  5.]
[[4.5 4.5]
 [1.5 1.5]]
2.23606797749979
```

- The singular values are $`\sigma_1 = 3\sqrt{5}`$ and $`\sigma_2 = \sqrt{5}`$, and their squares are the eigenvalues 45 and 5 of $`A^T A`$, as in the hand computation of Chapter 7, Section 1.5.
- `Vt[0]` is the first row of $`V^T`$, that is, $`\mathbf{v}_1^T`$. $`A_1 = \sigma_1\mathbf{u}_1\mathbf{v}_1^T`$ is the same whatever the signs of $`\mathbf{u}_1`$ and $`\mathbf{v}_1`$.
- That the spectral norm error $`\Vert A - A_1\Vert_2`$ equals $`\sigma_2`$ is the content of the Eckart-Young theorem.

---

<br>

## 6. The Matrix Exponential

### 6.1 Computing with expm

Example 6 of Chapter 6, Section 4.8 found $`e^{At}`$ for the non-diagonalizable $`A = \begin{pmatrix} 2 & -1 \\ 1 & 0 \end{pmatrix}`$ by splitting $`A = I + (A - I)`$. SciPy's `scipy.linalg.expm` checks it at $`t = 0.5`$.

```python
import numpy as np
from scipy.linalg import expm

A = np.array([[2.0, -1.0], [1.0, 0.0]])
t = 0.5
e = np.exp(t)
F = np.array([[e + t * e, -t * e],       # formula of Ch 6, 4.8
              [t * e, e - t * e]])
print(expm(A * t))
print(np.allclose(expm(A * t), F))
```

```text
[[ 2.47308191 -0.82436064]
 [ 0.82436064  0.82436064]]
True
```

Since $`e^{0.5} \approx 1.6487`$, the $`(1, 1)`$ entry is $`1.5\,e^{0.5} \approx 2.4731`$, in agreement with the formula of Chapter 6.

### 6.2 Why the Series and the Eigendecomposition Are Not Used

Chapter 6, Section 4.5 defined $`e^{At}`$ by the series $`I + At + \frac{1}{2}(At)^2 + \cdots`$ and, for diagonalizable matrices, computed $`e^{At} = Xe^{\Lambda t}X^{-1}`$. Both methods have problems when translated directly into code.

- **Series:** When the terms grow very large and then have to cancel, a large roundoff error remains. For example, summing the series for the scalar $`e^{-20}`$, the largest term is $`20^{20}/20! \approx 4.3 \times 10^7`$, and terms of alternating sign must cancel to leave $`2.1 \times 10^{-9}`$. Summed in double precision, the result is $`6.1 \times 10^{-9}`$, wrong from the first digit. The same happens for $`e^{At}`$ when $`A`$ has large negative eigenvalues.
- **Eigendecomposition:** It cannot be used for a non-diagonalizable matrix like that of Example 6, and for a matrix close to a Jordan block, as in Section 5.2, the condition number of $`X`$ is large, so multiplying by $`X^{-1}`$ amplifies errors.

According to the SciPy documentation, `expm` uses a Padé approximation (a rational function approximation) whose order is chosen from the data [10]. In hand computation the methods of Chapter 6 show the structure, and on a computer a tested function such as `expm` is used.

---

<br>

## 7. Numerical Differentiation and Gradient Checking

### 7.1 Forward and Centered Differences

Chapter 2, Section 6.2 approximated derivatives by differences. The error of the forward difference $`(f(x + h) - f(x))/h`$ is proportional to $`h`$, and the error of the centered difference $`(f(x + h) - f(x - h))/(2h)`$ is proportional to $`h^2`$ (because the $`h^2`$ terms of the Taylor expansions cancel). On a computer, however, $`h`$ cannot be made arbitrarily small.

```python
import numpy as np

f, df = np.exp, np.exp          # f(x) = e^x, f'(x) = e^x
x = 1.0
for h in (1e-2, 1e-5, 1e-8, 1e-11):
    fwd = (f(x + h) - f(x)) / h
    cen = (f(x + h) - f(x - h)) / (2 * h)
    print(f"{h:.0e} {abs(fwd - df(x)):.1e}"
          f" {abs(cen - df(x)):.1e}")
```

```text
1e-02 1.4e-02 4.5e-05
1e-05 1.4e-05 5.9e-11
1e-08 6.6e-09 6.6e-09
1e-11 3.3e-05 1.0e-05
```

- When $`h`$ is large, the approximation error dominates. The forward difference error falls with $`h`$, and the centered difference error falls much faster, with $`h^2`$.
- When $`h`$ is small, roundoff error dominates. $`f(x + h)`$ and $`f(x)`$ each carry a relative error of about $`\varepsilon`$; subtracting two nearly equal numbers leaves that error, and dividing by $`h`$ magnifies it. That is why the error grows again at $`h = 10^{-11}`$.
- The best $`h`$ balances the two errors. Among the values tried in this example, the forward difference is most accurate near $`h \approx 10^{-8}`$ and the centered difference near $`h \approx 10^{-5}`$.

### 7.2 Checking Backpropagation Results

Chapter 9, Section 3.4 computed by hand the gradients of a neural network with one hidden layer by backpropagation. When implementing backpropagation yourself, check the implementation by comparing with gradients computed by centered differences in this way. Each parameter needs two loss evaluations, so it is slow, but it is good enough for a one-time check on a small example.

```python
import numpy as np

v0 = np.array([1.0, 2.0]); w = np.array([2.0])
P = {"A1": np.array([[1.0, 1.0], [1.0, -1.0]]),
     "b1": np.zeros(2),
     "A2": np.array([[1.0, 2.0]]),
     "b2": np.array([0.5])}

def loss(P):
    v1 = np.maximum(P["A1"] @ v0 + P["b1"], 0)   # ReLU
    F = P["A2"] @ v1 + P["b2"]
    return np.sum((F - w) ** 2)

def num_grad(P, name, h=1e-6):
    G = np.zeros_like(P[name])
    for idx in np.ndindex(G.shape):
        old = P[name][idx]
        P[name][idx] = old + h; lp = loss(P)
        P[name][idx] = old - h; lm = loss(P)
        P[name][idx] = old
        G[idx] = (lp - lm) / (2 * h)          # centered
    return G

for name in P:
    print(name, np.round(num_grad(P, name), 6) + 0.0)
```

```text
A1 [[3. 6.]
 [0. 0.]]
b1 [3. 0.]
A2 [[9. 0.]]
b2 [3.]
```

- `loss` transcribes the forward pass of Chapter 9, Section 3.4. `np.maximum(..., 0)` is ReLU.
- `num_grad` changes one entry of a parameter array by $`\pm h`$, evaluates the loss twice, and takes the centered difference as the partial derivative for that entry. Afterward it restores the original value.
- The output matches $`\partial\ell/\partial A_1 = \begin{pmatrix} 3 & 6 \\ 0 & 0 \end{pmatrix}`$, $`\partial\ell/\partial\mathbf{b}_1 = (3, 0)`$, $`\partial\ell/\partial A_2 = (9 \;\; 0)`$, and $`\partial\ell/\partial\mathbf{b}_2 = 3`$ of Chapter 9, Section 3.4.

> **Caution:** ReLU has a kink at 0, so if a component of $`\mathbf{w}_1`$ is very close to 0, $`\pm h`$ can cross the kink and the centered difference gives a wrong value. In this example $`\mathbf{w}_1 = (3, -1)`$ is far enough from 0 that there is no problem.

---

<br>

## 8. Circulant Matrices and the FFT

### 8.1 Circulant Matrices and Their Eigenvectors

Chapter 8, Section 3.1 said that the Fourier matrix diagonalizes every circulant matrix. This section checks that fact and shows why it matters for computation.

> **Definition:** **Circulant matrix.** An $`n \times n`$ matrix in which each column is the previous column shifted cyclically down by one position. The first column $`\mathbf{c} = (c_0, c_1, \ldots, c_{n-1})`$ determines the whole matrix.

With the cyclic shift permutation matrix $`P`$ of Chapter 2, Section 5.2 (c) ($`P\mathbf{x} = (x_n, x_1, \ldots, x_{n-1})`$), a circulant matrix is $`C = c_0I + c_1P + c_2P^2 + \cdots + c_{n-1}P^{n-1}`$. Let $`w = e^{2\pi i/n}`$ and $`\mathbf{f}_k = (1, w^k, w^{2k}, \ldots, w^{(n-1)k})`$; then the $`j`$-th component of $`P\mathbf{f}_k`$ is the $`(j-1)`$-th component of $`\mathbf{f}_k`$, $`w^{(j-1)k} = w^{-k}w^{jk}`$ (the first component also works because $`w^n = 1`$). Therefore $`P\mathbf{f}_k = w^{-k}\mathbf{f}_k`$ and

```math
C\mathbf{f}_k = \left(\sum_{m=0}^{n-1}c_m w^{-mk}\right)\mathbf{f}_k, \qquad k = 0, 1, \ldots, n-1
```

Every circulant matrix shares the same eigenvectors $`\mathbf{f}_0, \ldots, \mathbf{f}_{n-1}`$, the columns of the Fourier matrix, and the eigenvalues are determined by the coefficients of the first column $`\mathbf{c}`$.

### 8.2 Eigenvalues and Products by the FFT

The NumPy documentation defines the discrete Fourier transform as $`A_k = \sum_{m=0}^{n-1}a_m\exp(-2\pi i\,mk/n)`$, and the inverse transform `ifft` includes the factor $`1/n`$ [11]. This formula is the eigenvalue formula of Section 8.1, so `np.fft.fft(c)` gives exactly the eigenvalues of $`C`$.

```python
import numpy as np

c = np.array([2.0, -1.0, 0.0, -1.0])     # first column of C
n = len(c)
P = np.roll(np.eye(n), 1, axis=0)        # cyclic shift
C = sum(c[k] * np.linalg.matrix_power(P, k) for k in range(n))
print(C)
print(np.fft.fft(c).real)                # eigenvalues of C
x = np.array([1.0, 2.0, 3.0, 4.0])
y = np.fft.ifft(np.fft.fft(c) * np.fft.fft(x)).real
print(C @ x, np.round(y, 12) + 0.0)
```

```text
[[ 2. -1.  0. -1.]
 [-1.  2. -1.  0.]
 [ 0. -1.  2. -1.]
 [-1.  0. -1.  2.]]
[0. 2. 4. 2.]
[-4.  0.  0.  4.] [-4.  0.  0.  4.]
```

- `np.roll(np.eye(n), 1, axis=0)` shifts the rows of the identity matrix cyclically down by one, building the $`P`$ of Chapter 2, Section 5.2 (c).
- This $`C`$ is the periodic version of the second difference matrix $`K`$ of Chapter 2, Section 6.3, with its two ends joined. The eigenvalues $`0, 2, 4, 2`$ are $`2 - 2\cos(2\pi k/4)`$. This $`C`$ is symmetric, so its eigenvalues are real and only the real parts are printed with `.real`.
- The last two lines compute $`C\mathbf{x}`$ without a matrix product. They change $`\mathbf{x}`$ to the eigenvector basis (`fft`), multiply each coordinate by its eigenvalue (`*`), and change back to the original basis (`ifft`). This has the same structure as the three steps of "multiplication seen in the eigenvector basis" in Chapter 6, Section 2.6.

> **Key Point:** Every circulant matrix is diagonalized by the Fourier matrix, so products and linear systems with circulant matrices can be computed by the FFT. A matrix product takes $`n^2`$ multiplications, but the FFT takes a number of operations proportional to about $`n\log_2 n`$ when $`n`$ is a power of 2, so the gap widens as $`n`$ grows. Computing the convolution of long signals by the FFT in signal processing is an example that uses this property.

---

<br>

## Concept Applications

**True/False Check:**

| Statement | Judgment and Reason |
|:-----|:-----|
| In NumPy, `A * B` is the matrix product $`AB`$. | **F.** `*` is the entrywise product, and the matrix product is `A @ B` (Section 1.2). |
| To solve $`A\mathbf{x} = \mathbf{b}`$, `np.linalg.solve(A, b)` is better than `np.linalg.inv(A) @ b`. | **T.** Forming the inverse amounts to solving $`n`$ more right sides, which costs about $`n^3`$ more multiplications (Section 2.1). |
| With a condition number of $`10^{12}`$, a double precision computation can lose about 12 significant digits of the solution. | **T.** The relative error can grow by up to a factor of $`\kappa(A)`$ (Section 3.1). |
| The normal equations $`A^T A\hat{\mathbf{x}} = A^T\mathbf{b}`$ have the same condition number as $`A`$. | **F.** $`\kappa(A^T A) = \kappa(A)^2`$ (Section 4.2). |
| When the columns of $`A`$ are dependent, `np.linalg.lstsq` returns the shortest least squares solution. | **T.** That solution is $`A^+\mathbf{b}`$ (Section 4.3). |
| The smaller the step $`h`$ of numerical differentiation, the more accurate it always is. | **F.** If it is too small, roundoff error grows (Section 7.1). |

---

<br>

## Summary

| Concept | Key Summary |
|:-----|:-----|
| NumPy and LAPACK | NumPy's linear algebra functions call BLAS and LAPACK, so they compute with the same algorithms as other numerical tools. |
| Array operations | `@` is the matrix product, `*` the entrywise product, `.T` the transpose, and `np.outer` a column times a row. |
| Machine epsilon | Double precision has $`\varepsilon \approx 2.2 \times 10^{-16}`$, and floating-point results are compared with `np.allclose` instead of `==`. |
| solve and inv | Solve linear systems with `solve` (LU with row exchanges), and do not form the inverse, which is more expensive. |
| Partial pivoting | Keeps the multipliers at $`\vert l_{ij}\vert \leq 1`$ so that a small pivot does not wipe out information; the computer always exchanges rows. |
| LU in SciPy | `scipy.linalg.lu` returns $`A = PLU`$, so the textbook's $`P`$ is its transpose. |
| Condition number | $`\kappa(A) = \sigma_{\max}/\sigma_{\min}`$, and the relative error in the data can grow by up to a factor of $`\kappa(A)`$ in the solution. |
| Hilbert matrix | The inner product matrix of the monomial basis, whose condition number grows exponentially with $`n`$. |
| Numerical rank | The number of singular values above a tolerance, and the tolerance is matched to the precision of the data. |
| Solving least squares | The normal equations square the condition number, so a computer uses the QR factorization or the SVD-based `lstsq`. |
| lstsq and pinv | When the rank is deficient they give the minimum norm solution $`A^+\mathbf{b}`$, in agreement with the hand computations of Chapter 4. |
| eig and eigh | Use `eig` for general matrices and `eigh`, which returns real eigenvalues in ascending order, for symmetric matrices. |
| Sensitivity of the Jordan form | A change of size $`\epsilon`$ moves the eigenvalues by $`\sqrt{\epsilon}`$, so the Jordan form is not computed numerically. |
| SVD and low-rank approximation | `svd` returns $`U`$, the singular values, and $`V^T`$, and the error of the rank one approximation is $`\sigma_2`$. |
| Matrix exponential | `expm` computes with a Padé approximation and is more stable than the series or the eigendecomposition. |
| Numerical differentiation | The centered difference error is proportional to $`h^2`$, but roundoff error grows when $`h`$ is too small. |
| Gradient checking | Compare the gradients from backpropagation with centered differences to verify the implementation. |
| Circulant matrices and the FFT | The Fourier matrix diagonalizes every circulant matrix, so the eigenvalues are `fft(c)` and products are computed quickly by the FFT. |

---

<br>

## Self-Check Questions

1. **Machine epsilon:** Predict the result of `1.0 + 1e-17 == 1.0` and explain why.

   <details>
   <summary>Answer</summary>

   `True`. $`10^{-17}`$ is smaller than $`\varepsilon/2 \approx 1.1 \times 10^{-16}`$, so $`1 + 10^{-17}`$ rounds to the nearest floating-point number, 1. This is the same reason that `1.0 + eps / 2 > 1.0` was `False` in the output of Section 1.3.

   </details>

2. **Partial pivoting:** For $`A = \begin{pmatrix} 0.001 & 1 \\ 1 & 1 \end{pmatrix}`$, find the multiplier $`l_{21}`$ for elimination without row exchanges and for elimination with partial pivoting, and explain which is safer.

   <details>
   <summary>Answer</summary>

   Without row exchanges, $`l_{21} = 1/0.001 = 1000`$. Partial pivoting exchanges the two rows so that the larger entry 1 in the first column is the pivot, giving $`l_{21} = 0.001/1 = 0.001`$. With a large multiplier, subtracting 1000 times the first row from the second makes the original values of the second row relatively small, so they are buried in roundoff error; partial pivoting, with $`\vert l_{21}\vert \leq 1`$, is safer.

   </details>

3. **Condition number and error:** Solve $`A\mathbf{x} = \mathbf{b}`$ with a $`2 \times 2`$ matrix $`A`$ whose singular values are $`100`$ and $`0.01`$. If the relative error of $`\mathbf{b}`$ is $`10^{-8}`$, what is the largest possible relative error of the solution?

   <details>
   <summary>Answer</summary>

   $`\kappa(A) = 100/0.01 = 10^4`$, so by the inequality of Section 3.1 the relative error of the solution is at most $`10^4 \times 10^{-8} = 10^{-4}`$. About 4 more significant digits of the solution are lost.

   </details>

4. **Condition number of the normal equations:** If the singular values of $`A`$ are $`10`$ and $`10^{-3}`$, find $`\kappa(A)`$ and $`\kappa(A^T A)`$, and explain why a computer uses the QR factorization instead of the normal equations.

   <details>
   <summary>Answer</summary>

   $`\kappa(A) = 10/10^{-3} = 10^4`$, and the singular values of $`A^T A`$ are $`100`$ and $`10^{-6}`$, so $`\kappa(A^T A) = 10^8 = \kappa(A)^2`$. The normal equations solve a problem with the condition number squared and can lose about 8 significant digits, while the QR factorization works with $`A`$ directly without forming $`A^T A`$ and loses only about 4.

   </details>

5. **Numerical rank:** Find the default `matrix_rank` of a $`3 \times 3`$ matrix with singular values $`3`$, $`10^{-2}`$, and $`10^{-17}`$. If the entries carry measurement errors of about $`10^{-3}`$, what rank is appropriate?

   <details>
   <summary>Answer</summary>

   The default tolerance is $`3 \cdot 3 \cdot \varepsilon \approx 2 \times 10^{-15}`$, so only the larger singular values $`3`$ and $`10^{-2}`$ are counted, and the rank is 2. With measurement errors of about $`10^{-3}`$, $`10^{-2}`$ is larger than the error, so it is treated as meaningful and the rank is 2. Had the errors been about $`10^{-1}`$, giving a matching `tol` and treating the rank as 1 would be appropriate.

   </details>

6. **Eigenvalues of a circulant matrix:** Find the eigenvalues of the $`4 \times 4`$ circulant matrix with first column $`\mathbf{c} = (1, 1, 0, 0)`$ using the formula of Section 8.1.

   <details>
   <summary>Answer</summary>

   $`\lambda_k = c_0 + c_1w^{-k} = 1 + w^{-k}`$ with $`w = e^{2\pi i/4} = i`$. For $`k = 0, 1, 2, 3`$, $`w^{-k} = 1, -i, -1, i`$, so the eigenvalues are $`2, \; 1 - i, \; 0, \; 1 + i`$. The eigenvalue 0 means that this matrix is singular. `np.fft.fft([1, 1, 0, 0])` gives the same values.

   </details>

---

<br>

## References

1. NumPy Developers, "Linear algebra (numpy.linalg)," NumPy Manual. [Online]. Available: https://numpy.org/doc/stable/reference/routines.linalg.html
2. NumPy Developers, "numpy.linalg.solve," NumPy Manual. [Online]. Available: https://numpy.org/doc/stable/reference/generated/numpy.linalg.solve.html
3. SciPy Developers, "scipy.linalg.lu," SciPy Manual. [Online]. Available: https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.lu.html
4. NumPy Developers, "numpy.linalg.cond," NumPy Manual. [Online]. Available: https://numpy.org/doc/stable/reference/generated/numpy.linalg.cond.html
5. NumPy Developers, "numpy.linalg.matrix_rank," NumPy Manual. [Online]. Available: https://numpy.org/doc/stable/reference/generated/numpy.linalg.matrix_rank.html
6. NumPy Developers, "numpy.linalg.lstsq," NumPy Manual. [Online]. Available: https://numpy.org/doc/stable/reference/generated/numpy.linalg.lstsq.html
7. NumPy Developers, "numpy.linalg.pinv," NumPy Manual. [Online]. Available: https://numpy.org/doc/stable/reference/generated/numpy.linalg.pinv.html
8. NumPy Developers, "numpy.linalg.eig," NumPy Manual. [Online]. Available: https://numpy.org/doc/stable/reference/generated/numpy.linalg.eig.html
9. NumPy Developers, "numpy.linalg.eigh," NumPy Manual. [Online]. Available: https://numpy.org/doc/stable/reference/generated/numpy.linalg.eigh.html
10. SciPy Developers, "scipy.linalg.expm," SciPy Manual. [Online]. Available: https://docs.scipy.org/doc/scipy/reference/generated/scipy.linalg.expm.html
11. NumPy Developers, "Discrete Fourier Transform (numpy.fft)," NumPy Manual. [Online]. Available: https://numpy.org/doc/stable/reference/routines.fft.html
