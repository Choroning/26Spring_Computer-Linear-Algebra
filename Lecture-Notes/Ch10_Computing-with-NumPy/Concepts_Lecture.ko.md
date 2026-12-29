# 10장 — NumPy로 하는 선형대수 계산

[레포지토리 안내](../../README.ko.md) | [English](Concepts_Lecture.md) | [한국어](Concepts_Lecture.ko.md)

> **최종 수정일:** 2026-12-29

> **학습 목표:**
> 1. NumPy 배열로 행렬 곱, 전치, 외적을 계산하고 부동소수점 결과를 허용 오차로 비교할 수 있다
> 2. 연립 방정식을 solve와 LU 분해로 풀고, 역행렬을 만들지 않고 부분 피벗팅을 쓰는 이유를 설명할 수 있다
> 3. 조건수로 데이터의 작은 오차가 해에서 얼마나 커지는지 어림하고, 수치 랭크의 허용 오차를 설명할 수 있다
> 4. 최소제곱 문제를 정규 방정식, QR 분해, lstsq로 풀고 세 방법의 정확도 차이를 설명할 수 있다
> 5. 고유값, SVD, 행렬 지수 함수, 순환 행렬의 곱을 라이브러리로 계산해 1\~9장의 손 계산을 확인할 수 있다
> 6. 중심 차분으로 기울기를 수치 계산해 역전파의 결과를 점검할 수 있다

---

## 목차

- [1. NumPy와 부동소수점](#1-numpy와-부동소수점)
  - [1.1 이 장의 목적과 실행 환경](#11-이-장의-목적과-실행-환경)
  - [1.2 배열과 행렬 곱](#12-배열과-행렬-곱)
  - [1.3 부동소수점과 기계 엡실론](#13-부동소수점과-기계-엡실론)
- [2. 연립 방정식과 LU 분해](#2-연립-방정식과-lu-분해)
  - [2.1 solve와 inv](#21-solve와-inv)
  - [2.2 부분 피벗팅이 필요한 이유](#22-부분-피벗팅이-필요한-이유)
  - [2.3 SciPy의 LU 분해](#23-scipy의-lu-분해)
- [3. 조건수와 수치 랭크](#3-조건수와-수치-랭크)
  - [3.1 조건수와 오차의 증폭](#31-조건수와-오차의-증폭)
  - [3.2 Hilbert 행렬과 단항식 기저](#32-hilbert-행렬과-단항식-기저)
  - [3.3 수치 랭크](#33-수치-랭크)
- [4. 최소제곱](#4-최소제곱)
  - [4.1 세 가지 풀이](#41-세-가지-풀이)
  - [4.2 정규 방정식이 정확도를 잃는 이유](#42-정규-방정식이-정확도를-잃는-이유)
  - [4.3 랭크가 부족할 때: lstsq와 pinv](#43-랭크가-부족할-때-lstsq와-pinv)
- [5. 고유값과 특이값](#5-고유값과-특이값)
  - [5.1 eig와 eigh](#51-eig와-eigh)
  - [5.2 Jordan 형식을 수치로 구하지 않는 이유](#52-jordan-형식을-수치로-구하지-않는-이유)
  - [5.3 SVD와 저랭크 근사](#53-svd와-저랭크-근사)
- [6. 행렬 지수 함수](#6-행렬-지수-함수)
  - [6.1 expm으로 계산하기](#61-expm으로-계산하기)
  - [6.2 급수와 고유값 분해를 쓰지 않는 이유](#62-급수와-고유값-분해를-쓰지-않는-이유)
- [7. 수치 미분과 기울기 점검](#7-수치-미분과-기울기-점검)
  - [7.1 전방 차분과 중심 차분](#71-전방-차분과-중심-차분)
  - [7.2 역전파 결과 점검](#72-역전파-결과-점검)
- [8. 순환 행렬과 FFT](#8-순환-행렬과-fft)
  - [8.1 순환 행렬과 그 고유벡터](#81-순환-행렬과-그-고유벡터)
  - [8.2 FFT로 고유값을 구하고 곱하기](#82-fft로-고유값을-구하고-곱하기)
- [개념 적용](#개념-적용)
- [요약](#요약)
- [점검 문제](#점검-문제)
- [참고 문헌](#참고-문헌)

---

<br>

## 1. NumPy와 부동소수점

### 1.1 이 장의 목적과 실행 환경

1장부터 9장까지는 작은 행렬을 손으로 소거하고, 고유값을 특성 방정식으로 구하고, 유사 역행렬을 분해로 계산했다. 손 계산은 개념을 이해하는 데 꼭 필요하지만, 실제 문제의 행렬은 수백에서 수백만 차원이고 원소는 유한한 자릿수의 실수이다. 그래서 실제 계산은 검증된 수치 라이브러리에 맡기고, 사람은 어떤 함수를 부를지, 결과를 얼마나 믿을지를 판단한다. 이 장은 그 판단에 필요한 내용을 Python의 NumPy로 설명한다.

NumPy의 선형대수 함수는 BLAS와 LAPACK이라는 저수준 라이브러리를 부른다 [1]. 교재 부록 4도 밀집 행렬 계산의 첫 선택으로 LAPACK을 든다. 따라서 NumPy의 결과는 MATLAB이나 Julia 같은 다른 도구의 결과와 같은 알고리즘에서 나온다. 이 장의 모든 코드는 NumPy 2.3과 SciPy 1.17에서 실행해 출력을 확인했다. 출력의 마지막 자리는 BLAS와 LAPACK의 구현과 CPU에 따라 조금 다를 수 있지만, 크기의 정도(order)는 같다.

각 절은 1\~9장의 예제를 다시 계산해 손 계산과 비교하고, 손 계산에서는 드러나지 않던 수치 문제를 보인다.

### 1.2 배열과 행렬 곱

> **[컴퓨터프로그래밍]** Python에서 `import numpy as np`는 NumPy 모듈을 `np`라는 이름으로 불러오는 문장이다. `np.array`로 만든 배열은 `A[i, j]`로 원소를, `A[:, k]`로 $`k`$번째 열을, `A[k, :]`로 $`k`$번째 행을 꺼내며, 첨자는 0부터 센다. `print`는 배열을 행 단위로 출력한다.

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

- `@`는 행렬 곱이다. NumPy 문서는 2차원 배열의 행렬 곱에 `@` 연산자를 쓰라고 권한다 [1].
- `*`는 같은 자리의 원소끼리 곱한다. 수식의 $`AB`$를 `A * B`로 쓰는 것은 흔한 실수이다.
- `np.outer(u, v)`는 열과 행의 곱 $`\mathbf{u}\mathbf{v}^T`$이다. 마지막 두 줄은 1장 5.7절의 "$`AB`$는 $`A`$의 열 곱하기 $`B`$의 행의 합"을 확인한다.

1차원 배열 `x = np.array([1.0, 2.0])`은 행벡터도 열벡터도 아니다. `A @ x`는 $`A\mathbf{x}`$로, `x @ A`는 $`\mathbf{x}^T A`$로 계산되고, `x @ y`는 내적이다.

### 1.3 부동소수점과 기계 엡실론

> **[컴퓨터구조]** 컴퓨터는 실수를 부동소수점(floating-point) 수로 저장한다. Python과 NumPy의 기본 실수형은 IEEE 754 배정밀도(64비트)로, 부호 1비트, 지수 11비트, 가수 52비트를 쓴다. 따라서 유효 숫자는 10진수로 약 16자리이고, 0.1처럼 2진수로 끝나지 않는 수는 가장 가까운 표현 가능한 수로 반올림되어 저장된다.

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

> **용어 정의:** **기계 엡실론(machine epsilon).** 1과 그다음으로 큰 부동소수점 수의 차이로, 배정밀도에서 $`\varepsilon = 2^{-52} \approx 2.2 \times 10^{-16}`$이다. 한 번의 연산 결과는 정확한 값과 상대 오차 약 $`\varepsilon`$ 이내로 반올림된다.

이 결과에서 다음 두 가지 습관이 나온다.

- **부동소수점 결과를 `==`로 비교하지 않는다.** 대신 `np.isclose`(수 하나)나 `np.allclose`(배열)로 허용 오차 안에서 같은지 확인한다.
- **정확히 0이 되어야 할 값이 $`10^{-16}`$ 정도로 나와도 놀라지 않는다.** 손 계산에서 피벗이나 특이값이 0이던 자리에 계산 결과는 아주 작은 수가 놓인다. 3.3절의 수치 랭크는 이 문제를 다룬다.

---

<br>

## 2. 연립 방정식과 LU 분해

### 2.1 solve와 inv

정사각 가역 행렬의 연립 방정식 $`A\mathbf{x} = \mathbf{b}`$는 `np.linalg.solve`로 푼다. NumPy 문서에 따르면 이 함수는 LAPACK 루틴 `gesv`로 해를 구하며, $`A`$가 특이이면 `LinAlgError`를 낸다 [2]. 교재 부록 4가 밝히듯 LAPACK의 이 계산은 행 교환이 있는 소거, 곧 2장의 $`PA = LU`$이다.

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

수식에서는 해를 $`\mathbf{x} = A^{-1}\mathbf{b}`$로 쓰지만, 코드에서 `np.linalg.inv(A) @ b`로 계산하지 않는다. 2장 4.4절의 연산 횟수로 비교하면 이유가 분명하다.

- `solve`는 $`A`$를 $`U`$로 줄이는 데 약 $`n^3/3`$번, 우변 하나를 처리하는 데 약 $`n^2`$번의 곱셈을 쓴다.
- $`A^{-1}`$을 만들려면 2장 4.3절의 Gauss-Jordan 소거처럼 $`I`$의 $`n`$개 열을 모두 우변으로 풀어야 하므로, 우변 처리만으로 약 $`n \cdot n^2 = n^3`$번이 더 든다. 그 뒤 $`A^{-1}\mathbf{b}`$에 다시 $`n^2`$번이 든다.

우변이 여럿이어도 역행렬은 필요 없다. $`A = LU`$를 한 번 구해 두고 우변마다 전진 대입과 후진 대입만 하면 된다. 역행렬 자체가 답으로 필요한 경우는 드물다.

### 2.2 부분 피벗팅이 필요한 이유

2장 5.4절은 피벗 자리에 절댓값이 가장 큰 수가 오도록 행을 바꾸는 부분 피벗팅이 반올림 오차를 줄인다고 했다. 피벗이 아주 작은 다음 예에서 그 효과를 직접 볼 수 있다.

```math
\begin{pmatrix} 10^{-20} & 1 \\ 1 & 1 \end{pmatrix}\begin{pmatrix} x_1 \\ x_2 \end{pmatrix} = \begin{pmatrix} 1 \\ 2 \end{pmatrix}, \qquad \text{정확한 해 } x_1 = \frac{1}{1 - 10^{-20}} \approx 1, \;\; x_2 \approx 1
```

아래 함수는 2장의 소거와 후진 대입을 행 교환 없이 그대로 구현한 것이다.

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

- 반복문 `j`는 $`j`$번째 열의 피벗 아래를 소거하고, `m`은 2장의 승수 $`l_{ij}`$이다. 마지막 반복문은 아래 행부터 후진 대입을 한다.
- 행 교환이 없으면 승수가 $`l_{21} = 10^{20}`$이 되고, 둘째 행은 $`(0, \; 1 - 10^{20} \mid 2 - 10^{20})`$이 된다. 유효 숫자가 16자리뿐이므로 $`1 - 10^{20}`$과 $`2 - 10^{20}`$은 모두 $`-10^{20}`$으로 반올림되고, 원래 행의 1과 2라는 정보가 사라진다. 그 결과 $`x_2 = 1`$은 맞지만 $`x_1 = (1 - x_2)/10^{-20} = 0`$으로 완전히 틀린다.
- `solve`는 두 행을 바꾸어 1을 피벗으로 쓰므로 승수가 $`10^{-20}`$이 되어 정보가 사라지지 않는다.

부분 피벗팅은 모든 승수를 $`\vert l_{ij}\vert \leq 1`$로 만들어, 큰 승수가 다른 행의 정보를 지워 버리는 일을 막는다. 손 계산에서는 피벗이 0일 때만 행을 바꾸었지만, 컴퓨터는 피벗이 0이 아니어도 항상 행을 바꾼다.

### 2.3 SciPy의 LU 분해

분해 자체가 필요하면 SciPy의 `scipy.linalg.lu`를 쓴다. 아래는 2장 5.4절의 부분 피벗팅 예제에 $`a = 1`$, $`b = 3`$, $`c = 2`$를 넣은 행렬이다.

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

$`L`$은 2장 5.4절의 $`L`$과 같고 모든 원소가 $`\vert l_{ij}\vert \leq 1`$이다. $`U`$의 원소 $`b - \frac{2}{3}c = \frac{5}{3}`$와 $`a - \frac{1}{2}b = -\frac{1}{2}`$도 2장 5.4절의 식에 값을 넣은 것과 같다.

> **주의:** SciPy 문서는 분해를 $`A = PLU`$로 쓴다 [3]. 교재의 $`PA = LU`$와 비교하면 SciPy의 $`P`$는 교재의 $`P`$의 전치(곧 역행렬)이다. 이 예의 $`P_{321}`$은 대칭이어서 차이가 보이지 않지만, 일반적으로는 코드의 마지막 줄처럼 `P.T @ A`가 교재의 $`PA`$이다.

---

<br>

## 3. 조건수와 수치 랭크

### 3.1 조건수와 오차의 증폭

데이터 $`\mathbf{b}`$에는 측정 오차와 반올림 오차가 있다. $`\mathbf{b}`$가 $`\Delta\mathbf{b}`$만큼 바뀌면 해는 $`\Delta\mathbf{x} = A^{-1}\Delta\mathbf{b}`$만큼 바뀐다. 교재 부록 7은 상대 변화의 비율로 문제의 민감도를 잰다.

> **용어 정의:** **조건수(condition number).** 가역 행렬 $`A`$의 조건수는 $`\kappa(A) = \Vert A\Vert\,\Vert A^{-1}\Vert`$이다. 7장 3.3절의 스펙트럼 노름을 쓰면 $`\Vert A\Vert = \sigma_{\max}`$, $`\Vert A^{-1}\Vert = 1/\sigma_{\min}`$이므로 $`\kappa(A) = \sigma_{\max}/\sigma_{\min}`$이다. `np.linalg.cond(A)`는 기본값으로 이 값을 SVD로 계산한다 [4].

$`\Vert\mathbf{b}\Vert = \Vert A\mathbf{x}\Vert \leq \Vert A\Vert\,\Vert\mathbf{x}\Vert`$와 $`\Vert\Delta\mathbf{x}\Vert \leq \Vert A^{-1}\Vert\,\Vert\Delta\mathbf{b}\Vert`$를 곱하면 다음 부등식을 얻는다.

```math
\frac{\Vert\Delta\mathbf{x}\Vert}{\Vert\mathbf{x}\Vert} \leq \kappa(A)\,\frac{\Vert\Delta\mathbf{b}\Vert}{\Vert\mathbf{b}\Vert}
```

데이터의 상대 오차는 해에서 최대 $`\kappa(A)`$배로 커진다. 배정밀도로 계산하면 데이터에 이미 $`\varepsilon`$ 정도의 상대 오차가 있으므로, 대략 다음과 같이 어림할 수 있다.

> **핵심:** 조건수가 $`10^k`$이면 해의 유효 숫자를 약 $`k`$자리 잃는다. 배정밀도의 유효 숫자가 약 16자리이므로, $`\kappa(A)`$가 $`10^{16}`$에 가까운 행렬은 컴퓨터에게 사실상 특이 행렬이다.

$`\sigma_{\min}`$은 $`A`$에서 가장 가까운 특이 행렬까지의 거리이기도 하다(교재 부록 7). SVD $`A = U\Sigma V^T`$에서 가장 작은 특이값을 0으로 바꾸면 그 거리만큼 떨어진 특이 행렬이 되기 때문이다. 따라서 $`\kappa(A) = \sigma_{\max}/\sigma_{\min}`$이 크다는 것은 $`A`$의 크기에 비해 $`A`$가 특이 행렬에 가깝다는 뜻이다.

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

두 열이 거의 평행해서 $`\kappa(A) \approx 4 \times 10^4`$이다. $`\mathbf{b}`$를 상대적으로 $`3.5 \times 10^{-5}`$만큼 바꾸었을 뿐인데 해는 $`(1, 1)`$에서 $`(0, 2)`$로 바뀌어 상대 변화가 1이다. 증폭 비율 약 28,000은 부등식의 상한 40,002 이하이다.

### 3.2 Hilbert 행렬과 단항식 기저

8장 3.9절은 $`[0, 1]`$에서 $`1, x, x^2, \ldots`$이 나쁜 조건수의 기저라고 했다. 이 기저의 내적 $`\int_0^1 x^i x^j\,dx = 1/(i + j + 1)`$을 모은 행렬 $`H_{ij} = 1/(i + j + 1)`$($`i, j = 0, \ldots, n-1`$)을 Hilbert 행렬이라 한다. 정답이 $`\mathbf{x} = (1, \ldots, 1)`$이 되도록 $`\mathbf{b} = H\mathbf{x}`$를 만들고 풀어 본다.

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

`i[:, None] + i[None, :]`는 $`(i, j)`$ 성분이 $`i + j`$인 행렬을 만든다. 조건수는 $`n`$이 4 늘 때마다 약 $`10^6`$배씩 커지고, 오차도 조건수와 함께 커지며 대략 $`\kappa(H)\,\varepsilon`$을 넘지 않는다. $`n = 12`$에서는 $`\kappa \approx 10^{16}`$이어서 해의 첫 자리도 믿을 수 없다. $`x^{10}`$이 낮은 거듭제곱들의 결합으로 거의 표현된다는 8장의 관찰이 수치로는 이런 모습이다. 그래서 다항식으로 근사할 때는 8장 3.10절과 3.11절의 Legendre 다항식처럼 직교 기저를 쓴다.

### 3.3 수치 랭크

손 계산의 랭크는 피벗의 개수이지만, 반올림 오차가 있으면 0이어야 할 피벗이 아주 작은 수로 남는다. NumPy의 `matrix_rank`는 SVD로 특이값을 구한 뒤 허용 오차보다 큰 특이값의 개수를 랭크로 센다. 허용 오차의 기본값은 $`\sigma_{\max}\cdot\max(m, n)\cdot\varepsilon`$이다 [5].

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

- 첫 행렬은 3장 3.6절의 예 1이고, 랭크 2가 손 계산과 같다.
- $`B`$는 둘째 행이 첫 행의 2배에서 $`10^{-15}`$만큼 벗어난 행렬이다. 정확히 계산하면 랭크가 2이지만, 둘째 특이값 $`5.8 \times 10^{-16}`$은 허용 오차 $`5 \cdot 2 \cdot \varepsilon \approx 2.2 \times 10^{-15}`$보다 작으므로 기본값으로는 랭크 1이다. 허용 오차를 $`10^{-20}`$으로 낮추면 2가 나온다.

수치 랭크는 행렬만으로 정해지지 않고 허용 오차에 따라 달라진다. 측정 데이터처럼 원소에 이미 $`10^{-6}`$ 정도의 오차가 있으면 그보다 작은 특이값은 잡음으로 보는 것이 맞으므로, 허용 오차를 데이터의 정밀도에 맞추어 `tol`로 직접 준다.

---

<br>

## 4. 최소제곱

### 4.1 세 가지 풀이

4장 3.3절의 직선 적합(세 점 $`(0, 6)`$, $`(1, 0)`$, $`(2, 0)`$, 최적 직선 $`\hat{y} = -3x + 5`$)을 4장에서 배운 세 방법으로 푼다. 이 절의 열 순서는 4장과 같이 $`(x, 1)`$이다.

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

- **정규 방정식:** 4장 3절의 $`A^T A\hat{\mathbf{x}} = A^T\mathbf{b}`$를 그대로 푼다.
- **QR 분해:** 4장 4.10절처럼 $`A = QR`$이면 정규 방정식이 $`R\hat{\mathbf{x}} = Q^T\mathbf{b}`$가 된다. $`R`$이 위삼각 행렬이므로 후진 대입으로 풀린다(위 코드는 간단히 `solve`를 썼다).
- **lstsq:** 특이값을 이용해 푼다. 반환값에 특이값 `s`와 랭크가 들어 있고, 기본값으로 $`\sigma_{\max}\cdot\max(m, n)\cdot\varepsilon`$보다 작은 특이값은 0으로 본다 [6].

작은 예에서는 세 방법이 같은 답을 준다. 차이는 조건수가 클 때 드러난다.

### 4.2 정규 방정식이 정확도를 잃는 이유

$`A = U\Sigma V^T`$이면 $`A^T A = V\Sigma^2 V^T`$이므로 $`A^T A`$의 특이값은 $`\sigma_i^2`$이다. 따라서 다음이 성립한다.

```math
\kappa(A^T A) = \frac{\sigma_{\max}^2}{\sigma_{\min}^2} = \kappa(A)^2
```

정규 방정식은 조건수를 제곱한 문제를 푸는 셈이다. 3.1절의 어림에 따르면 잃는 유효 숫자가 두 배가 된다. QR과 lstsq는 $`A^T A`$를 만들지 않고 $`A`$를 직접 분해하므로 이 제곱을 피한다. 다항식 적합에서 차이를 확인할 수 있다.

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

`np.vander(t, 12, increasing=True)`는 열이 $`1, t, t^2, \ldots, t^{11}`$인 $`50 \times 12`$ 행렬로, 4장 3.10절의 포물선 적합을 11차 다항식으로 늘린 것이다. $`\kappa(A) \approx 1.2 \times 10^8`$이고 $`\kappa(A^T A) \approx 1.3 \times 10^{16} \approx \kappa(A)^2`$이다. 정규 방정식의 오차는 $`10^{-2}`$ 정도로 계수의 둘째 자리부터 틀리지만, lstsq의 오차는 $`10^{-9}`$ 정도이다.

> **핵심:** 정규 방정식은 이론과 손 계산에 쓰고, 컴퓨터로 최소제곱을 풀 때는 QR 분해나 `lstsq`를 쓴다. $`A^T A`$를 명시적으로 만드는 순간 조건수가 제곱된다.

### 4.3 랭크가 부족할 때: lstsq와 pinv

$`A`$의 열이 종속이면 정규 방정식의 해가 무수히 많다(4장 3.9절). 이때 `lstsq`는 그 가운데 길이가 가장 짧은 해, 곧 $`A^+\mathbf{b}`$를 돌려준다 [6]. `np.linalg.pinv`는 SVD로 유사 역행렬을 계산하며, 기본값으로 $`10^{-15}\,\sigma_{\max}`$ 이하의 특이값을 0으로 본다 [7].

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

- 첫 예는 4장 3.9절의 행렬로, 4장 점검 문제 5의 $`A^+\mathbf{b} = (1, 1)`$과 같다. 랭크 1도 맞게 나온다.
- 둘째 예는 4장 5.11절의 $`5 \times 4`$ 행렬로, $`8A^+`$가 4장에서 $`A = CR`$로 구한 행렬과 같다. `np.round(..., 10) + 0.0`은 $`10^{-16}`$ 정도의 반올림 오차를 지우고 `-0.`을 `0.`으로 바꾸어 출력을 읽기 쉽게 한다.

---

<br>

## 5. 고유값과 특이값

### 5.1 eig와 eigh

고유값은 특성 방정식 $`\det(A - \lambda I) = 0`$의 근이지만, 라이브러리는 이 다항식을 만들어 풀지 않는다. 일반 행렬의 `np.linalg.eig`는 LAPACK의 `geev` 루틴을 쓰고, 고유값을 정해진 순서로 돌려주지 않으며, 고유벡터를 길이 1로 정규화해 열로 돌려준다 [8]. 교재 부록 4에 따르면 LAPACK은 고유값을 shifted QR 방법으로 구한다.

대칭 행렬에는 `np.linalg.eigh`를 쓴다. 이 함수는 LAPACK의 `syevd` 루틴을 쓰고, 실수 고유값을 오름차순으로 돌려주며, 행렬의 아래 삼각 부분만 읽는다 [9].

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

- 6장 2.6절의 Markov 행렬에서 고유값 1과 0.5가 나온다. `eig`의 고유벡터는 길이가 1이고 부호도 정해져 있지 않으므로, 성분의 합으로 나누어 6장의 정상 상태 $`(0.6, 0.4)`$로 맞추었다. 순서가 정해져 있지 않으므로 `np.argmax`로 고유값 1의 위치를 찾는다.
- 6장 3.9절의 $`S = \begin{pmatrix} 5 & 4 \\ 4 & 5 \end{pmatrix}`$는 고유값 1과 9를 오름차순으로 주고, 마지막 줄은 6장 3.2절의 스펙트럼 분해 $`S = Q\Lambda Q^T`$를 확인한다.

대칭 행렬에 `eig`를 써도 고유값은 맞지만, 반올림 때문에 아주 작은 허수부가 붙거나 고유벡터가 정확히 직교하지 않을 수 있다. 대칭임을 아는 행렬에는 `eigh`를 써서 실수 고유값과 정규직교 고유벡터를 보장받는다.

### 5.2 Jordan 형식을 수치로 구하지 않는 이유

8장 3.5\~3.8절의 Jordan 형식은 대각화할 수 없는 행렬의 구조를 보여 주지만, 수치 계산에서는 쓰지 않는다. 원소를 아주 조금 바꾸어도 형식이 완전히 달라지기 때문이다.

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

$`\begin{pmatrix} 1 & 1 \\ 0 & 1 \end{pmatrix}`$은 고유값 1이 겹치고 고유벡터가 하나뿐인 Jordan 블록이다. 왼쪽 아래를 $`\epsilon`$으로 바꾸면 특성 방정식이 $`(1 - \lambda)^2 = \epsilon`$이 되어 고유값은 $`1 \pm \sqrt{\epsilon}`$이다. $`\epsilon = 10^{-10}`$의 변화가 고유값을 $`10^{-5}`$만큼, 곧 $`10^5`$배로 키워 옮기고, 두 고유값이 서로 달라졌으므로 행렬은 대각화할 수 있게 된다. 반올림 오차만으로도 Jordan 블록은 대각화 가능한 행렬로 바뀌므로, 계산된 행렬이 Jordan 형식을 갖는지는 판정할 수 없다.

교재 부록 7은 단순 고유값 $`\lambda`$의 조건수를 $`1/\vert\mathbf{y}^T\mathbf{x}\vert`$로 준다. 여기서 $`\mathbf{x}`$는 $`A\mathbf{x} = \lambda\mathbf{x}`$, $`\mathbf{y}`$는 $`A^T\mathbf{y} = \lambda\mathbf{y}`$를 만족하는 단위 벡터이다. 대칭 행렬은 $`\mathbf{y} = \mathbf{x}`$이므로 조건수가 1로 가장 좋고, 위의 예처럼 Jordan 블록에 가까운 행렬은 $`\mathbf{y}^T\mathbf{x}`$가 0에 가까워 조건수가 매우 크다.

실제 계산에서는 대신 SVD처럼 직교 행렬을 쓰는 분해를 쓴다. 직교 행렬은 길이를 바꾸지 않으므로 오차를 키우지 않는다.

### 5.3 SVD와 저랭크 근사

`np.linalg.svd(A)`는 $`U`$, 특이값 배열, $`V^T`$를 이 순서로 돌려준다. 셋째 값이 $`V`$가 아니라 $`V^T`$인 점에 주의한다. 7장 1.5절의 행렬로 7장 3.2절의 가장 좋은 랭크 1 근사를 구한다.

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

- 특이값은 $`\sigma_1 = 3\sqrt{5}`$, $`\sigma_2 = \sqrt{5}`$이고 제곱은 $`A^T A`$의 고유값 45와 5로, 7장 1.5절의 손 계산과 같다.
- `Vt[0]`은 $`V^T`$의 첫 행, 곧 $`\mathbf{v}_1^T`$이다. $`A_1 = \sigma_1\mathbf{u}_1\mathbf{v}_1^T`$는 $`\mathbf{u}_1`$과 $`\mathbf{v}_1`$의 부호에 상관없이 같다.
- 스펙트럼 노름의 오차 $`\Vert A - A_1\Vert_2`$가 $`\sigma_2`$와 같다는 것이 Eckart-Young 정리의 내용이다.

---

<br>

## 6. 행렬 지수 함수

### 6.1 expm으로 계산하기

6장 4.8절의 예제 6은 대각화할 수 없는 $`A = \begin{pmatrix} 2 & -1 \\ 1 & 0 \end{pmatrix}`$의 $`e^{At}`$를 $`A = I + (A - I)`$로 나누어 구했다. SciPy의 `scipy.linalg.expm`으로 $`t = 0.5`$에서 확인한다.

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

$`e^{0.5} \approx 1.6487`$이므로 $`(1, 1)`$ 성분은 $`1.5\,e^{0.5} \approx 2.4731`$이고, 6장의 공식과 일치한다.

### 6.2 급수와 고유값 분해를 쓰지 않는 이유

6장 4.5절은 $`e^{At}`$를 급수 $`I + At + \frac{1}{2}(At)^2 + \cdots`$로 정의하고, 대각화 가능하면 $`e^{At} = Xe^{\Lambda t}X^{-1}`$로 계산했다. 두 방법 모두 그대로 코드로 옮기기에는 문제가 있다.

- **급수:** 항들이 매우 커졌다가 서로 상쇄되어야 하면 반올림 오차가 크게 남는다. 예를 들어 스칼라 $`e^{-20}`$을 급수로 더하면 가장 큰 항이 $`20^{20}/20! \approx 4.3 \times 10^7`$이고, 부호가 번갈아 바뀌는 항들이 상쇄되어 $`2.1 \times 10^{-9}`$을 남겨야 한다. 배정밀도로 더하면 $`6.1 \times 10^{-9}`$이 나와 첫 자리부터 틀린다. 음수 고유값이 큰 $`A`$의 $`e^{At}`$에서도 같은 일이 생긴다.
- **고유값 분해:** 예제 6처럼 대각화할 수 없는 행렬에는 쓸 수 없고, 5.2절처럼 Jordan 블록에 가까운 행렬에서는 $`X`$의 조건수가 커서 $`X^{-1}`$을 곱할 때 오차가 커진다.

SciPy 문서에 따르면 `expm`은 데이터에 따라 차수를 정하는 Padé 근사(유리 함수 근사)를 쓴다 [10]. 손 계산에서는 6장의 방법이 구조를 보여 주고, 컴퓨터에서는 `expm`처럼 검증된 함수를 쓴다.

---

<br>

## 7. 수치 미분과 기울기 점검

### 7.1 전방 차분과 중심 차분

2장 6.2절은 도함수를 차분으로 근사했다. 전방 차분 $`(f(x + h) - f(x))/h`$의 오차는 $`h`$에 비례하고, 중심 차분 $`(f(x + h) - f(x - h))/(2h)`$의 오차는 $`h^2`$에 비례한다(Taylor 전개에서 $`h^2`$ 항이 상쇄되기 때문이다). 그런데 컴퓨터에서는 $`h`$를 무작정 줄일 수 없다.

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

- $`h`$가 클 때는 근사 오차가 지배한다. 전방 차분의 오차는 $`h`$를 따라 줄고, 중심 차분의 오차는 $`h^2`$을 따라 훨씬 빨리 준다.
- $`h`$가 작을 때는 반올림 오차가 지배한다. $`f(x + h)`$와 $`f(x)`$는 각각 $`\varepsilon`$ 정도의 상대 오차를 갖는데, 거의 같은 두 수를 빼면 그 오차가 남고 $`h`$로 나누면서 커진다. 그래서 $`h = 10^{-11}`$에서는 오히려 오차가 커진다.
- 두 오차가 균형을 이루는 $`h`$가 가장 좋다. 이 예에서 시험한 값 가운데서는 전방 차분이 $`h \approx 10^{-8}`$, 중심 차분이 $`h \approx 10^{-5}`$ 근처에서 가장 정확하다.

### 7.2 역전파 결과 점검

9장 3.4절은 은닉층 하나인 신경망의 기울기를 역전파로 손 계산했다. 역전파를 직접 구현할 때는 이처럼 중심 차분으로 계산한 기울기와 비교해 구현이 맞는지 점검한다. 매개변수 하나마다 손실을 두 번 계산해야 하므로 느리지만, 작은 예에서 한 번 확인하는 용도로는 충분하다.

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

- `loss`는 9장 3.4절의 순방향 계산을 그대로 옮긴 것이다. `np.maximum(..., 0)`이 ReLU이다.
- `num_grad`는 매개변수 배열의 원소 하나를 $`\pm h`$만큼 바꾸어 손실을 두 번 계산하고, 중심 차분으로 그 원소의 편도함수를 구한다. 계산한 뒤에는 원래 값으로 되돌린다.
- 출력은 9장 3.4절의 $`\partial\ell/\partial A_1 = \begin{pmatrix} 3 & 6 \\ 0 & 0 \end{pmatrix}`$, $`\partial\ell/\partial\mathbf{b}_1 = (3, 0)`$, $`\partial\ell/\partial A_2 = (9 \;\; 0)`$, $`\partial\ell/\partial\mathbf{b}_2 = 3`$과 같다.

> **주의:** ReLU는 0에서 꺾이므로, 어떤 $`\mathbf{w}_1`$의 성분이 0에 아주 가까우면 $`\pm h`$가 꺾인 점을 넘어 중심 차분이 틀린 값을 준다. 이 예에서는 $`\mathbf{w}_1 = (3, -1)`$이 0에서 충분히 멀어 문제가 없다.

---

<br>

## 8. 순환 행렬과 FFT

### 8.1 순환 행렬과 그 고유벡터

8장 3.1절은 Fourier 행렬이 모든 순환 행렬을 대각화한다고 했다. 이 절은 그 사실을 확인하고, 그것이 계산에서 왜 중요한지 보인다.

> **용어 정의:** **순환 행렬(circulant matrix).** 각 열이 앞 열을 한 칸 아래로 순환 이동한 $`n \times n`$ 행렬이다. 첫 열 $`\mathbf{c} = (c_0, c_1, \ldots, c_{n-1})`$이 행렬 전체를 정한다.

2장 5.2절 (c)의 순환 이동 순열 행렬 $`P`$($`P\mathbf{x} = (x_n, x_1, \ldots, x_{n-1})`$)로 쓰면 순환 행렬은 $`C = c_0I + c_1P + c_2P^2 + \cdots + c_{n-1}P^{n-1}`$이다. $`w = e^{2\pi i/n}`$이라 하고 $`\mathbf{f}_k = (1, w^k, w^{2k}, \ldots, w^{(n-1)k})`$로 두면, $`P\mathbf{f}_k`$의 $`j`$번째 성분은 $`\mathbf{f}_k`$의 $`(j-1)`$번째 성분 $`w^{(j-1)k} = w^{-k}w^{jk}`$이다($`w^n = 1`$이므로 첫 성분도 맞는다). 따라서 $`P\mathbf{f}_k = w^{-k}\mathbf{f}_k`$이고

```math
C\mathbf{f}_k = \left(\sum_{m=0}^{n-1}c_m w^{-mk}\right)\mathbf{f}_k, \qquad k = 0, 1, \ldots, n-1
```

이다. 모든 순환 행렬이 같은 고유벡터 $`\mathbf{f}_0, \ldots, \mathbf{f}_{n-1}`$, 곧 Fourier 행렬의 열을 공유하고, 고유값은 첫 열 $`\mathbf{c}`$의 계수로 정해진다.

### 8.2 FFT로 고유값을 구하고 곱하기

NumPy 문서는 이산 Fourier 변환을 $`A_k = \sum_{m=0}^{n-1}a_m\exp(-2\pi i\,mk/n)`$로 정의하고, 역변환 `ifft`에는 $`1/n`$을 곱한다 [11]. 이 식은 8.1절의 고유값 식과 같으므로, `np.fft.fft(c)`가 바로 $`C`$의 고유값이다.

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

- `np.roll(np.eye(n), 1, axis=0)`은 단위 행렬의 행을 한 칸 아래로 순환 이동해 2장 5.2절 (c)의 $`P`$를 만든다.
- 이 $`C`$는 2장 6.3절의 이차 차분 행렬 $`K`$의 양 끝을 이어 붙인 주기적 버전이다. 고유값 $`0, 2, 4, 2`$는 $`2 - 2\cos(2\pi k/4)`$이다. 이 $`C`$는 대칭이어서 고유값이 실수이므로 `.real`로 실수부만 출력했다.
- 마지막 두 줄은 $`C\mathbf{x}`$를 행렬 곱 없이 계산한다. $`\mathbf{x}`$를 고유벡터 기저로 바꾸고(`fft`), 각 좌표에 고유값을 곱하고(`*`), 원래 기저로 되돌린다(`ifft`). 6장 2.6절의 "고유벡터 기저에서 본 곱셈" 세 단계와 같은 구조이다.

> **핵심:** 순환 행렬은 모두 Fourier 행렬로 대각화되므로, 순환 행렬의 곱과 연립 방정식은 FFT로 풀 수 있다. 행렬 곱은 $`n^2`$번의 곱셈이 들지만, FFT는 $`n`$이 2의 거듭제곱일 때 약 $`n\log_2 n`$에 비례하는 연산으로 계산하므로 $`n`$이 클수록 차이가 커진다. 신호 처리에서 긴 신호의 합성곱(convolution)을 FFT로 계산하는 것이 이 성질을 쓴 예이다.

---

<br>

## 개념 적용

**T/F 점검:**

| 문장 | 판단과 근거 |
|:-----|:-----|
| NumPy에서 `A * B`는 행렬 곱 $`AB`$이다. | **F.** `*`는 원소별 곱이고, 행렬 곱은 `A @ B`이다(1.2절). |
| $`A\mathbf{x} = \mathbf{b}`$를 풀 때는 `np.linalg.inv(A) @ b`보다 `np.linalg.solve(A, b)`가 낫다. | **T.** 역행렬을 만들면 우변 $`n`$개를 더 푸는 셈이어서 약 $`n^3`$번의 곱셈이 더 든다(2.1절). |
| 조건수가 $`10^{12}`$이면 배정밀도 계산에서 해의 유효 숫자를 약 12자리 잃을 수 있다. | **T.** 상대 오차가 최대 $`\kappa(A)`$배로 커지기 때문이다(3.1절). |
| 정규 방정식 $`A^T A\hat{\mathbf{x}} = A^T\mathbf{b}`$의 조건수는 $`A`$의 조건수와 같다. | **F.** $`\kappa(A^T A) = \kappa(A)^2`$이다(4.2절). |
| `np.linalg.lstsq`는 $`A`$의 열이 종속이면 길이가 가장 짧은 최소제곱 해를 돌려준다. | **T.** 그 해는 $`A^+\mathbf{b}`$이다(4.3절). |
| 수치 미분의 보폭 $`h`$는 작을수록 항상 더 정확하다. | **F.** 너무 작으면 반올림 오차가 커진다(7.1절). |

---

<br>

## 요약

| 개념 | 핵심 요약 |
|:-----|:-----|
| NumPy와 LAPACK | NumPy의 선형대수 함수는 BLAS와 LAPACK을 부르므로 다른 수치 도구와 같은 알고리즘으로 계산한다. |
| 배열 연산 | `@`는 행렬 곱, `*`는 원소별 곱, `.T`는 전치, `np.outer`는 열과 행의 곱이다. |
| 기계 엡실론 | 배정밀도의 $`\varepsilon \approx 2.2 \times 10^{-16}`$이고, 부동소수점 결과는 `==` 대신 `np.allclose`로 비교한다. |
| solve와 inv | 연립 방정식은 `solve`(행 교환이 있는 LU)로 풀고, 역행렬은 더 비싸므로 만들지 않는다. |
| 부분 피벗팅 | 승수를 $`\vert l_{ij}\vert \leq 1`$로 만들어 작은 피벗이 정보를 지우는 일을 막으며, 컴퓨터는 항상 행을 바꾼다. |
| SciPy의 LU | `scipy.linalg.lu`는 $`A = PLU`$를 돌려주므로 교재의 $`P`$는 그 전치이다. |
| 조건수 | $`\kappa(A) = \sigma_{\max}/\sigma_{\min}`$이고, 데이터의 상대 오차는 해에서 최대 $`\kappa(A)`$배로 커진다. |
| Hilbert 행렬 | 단항식 기저의 내적 행렬로, 조건수가 $`n`$에 따라 지수적으로 커진다. |
| 수치 랭크 | 허용 오차보다 큰 특이값의 개수이며, 허용 오차는 데이터의 정밀도에 맞춘다. |
| 최소제곱의 풀이 | 정규 방정식은 조건수를 제곱하므로, 컴퓨터에서는 QR 분해나 SVD 기반의 `lstsq`를 쓴다. |
| lstsq와 pinv | 랭크가 부족하면 최소 노름 해 $`A^+\mathbf{b}`$를 주며, 4장의 손 계산과 일치한다. |
| eig와 eigh | 일반 행렬은 `eig`, 대칭 행렬은 실수 고유값을 오름차순으로 주는 `eigh`를 쓴다. |
| Jordan 형식의 민감성 | 크기 $`\epsilon`$의 변화가 고유값을 $`\sqrt{\epsilon}`$만큼 옮기므로 Jordan 형식은 수치로 구하지 않는다. |
| SVD와 저랭크 근사 | `svd`는 $`U`$, 특이값, $`V^T`$를 주고, 랭크 1 근사의 오차는 $`\sigma_2`$이다. |
| 행렬 지수 함수 | `expm`은 Padé 근사로 계산하며, 급수나 고유값 분해보다 안정적이다. |
| 수치 미분 | 중심 차분의 오차는 $`h^2`$에 비례하지만, $`h`$가 너무 작으면 반올림 오차가 커진다. |
| 기울기 점검 | 역전파로 구한 기울기를 중심 차분과 비교해 구현을 확인한다. |
| 순환 행렬과 FFT | Fourier 행렬이 모든 순환 행렬을 대각화하므로, 고유값은 `fft(c)`이고 곱은 FFT로 빠르게 계산한다. |

---

<br>

## 점검 문제

1. **기계 엡실론:** `1.0 + 1e-17 == 1.0`의 결과를 예측하고 이유를 설명하라.

   <details>
   <summary>정답</summary>

   `True`이다. $`10^{-17}`$은 $`\varepsilon/2 \approx 1.1 \times 10^{-16}`$보다 작으므로, $`1 + 10^{-17}`$은 가장 가까운 부동소수점 수인 1로 반올림된다. 1.3절의 출력에서 `1.0 + eps / 2 > 1.0`이 `False`였던 것과 같은 이유이다.

   </details>

2. **부분 피벗팅:** $`A = \begin{pmatrix} 0.001 & 1 \\ 1 & 1 \end{pmatrix}`$을 행 교환 없이 소거할 때와 부분 피벗팅으로 소거할 때의 승수 $`l_{21}`$을 각각 구하고, 어느 쪽이 안전한지 설명하라.

   <details>
   <summary>정답</summary>

   행 교환이 없으면 $`l_{21} = 1/0.001 = 1000`$이다. 부분 피벗팅은 첫 열에서 절댓값이 큰 1을 피벗으로 쓰도록 두 행을 바꾸므로 $`l_{21} = 0.001/1 = 0.001`$이다. 승수가 크면 둘째 행에서 첫째 행의 1000배를 빼면서 둘째 행의 원래 값이 상대적으로 작아져 반올림 오차에 묻히므로, $`\vert l_{21}\vert \leq 1`$인 부분 피벗팅 쪽이 안전하다.

   </details>

3. **조건수와 오차:** 특이값이 $`100`$과 $`0.01`$인 $`2 \times 2`$ 행렬 $`A`$로 $`A\mathbf{x} = \mathbf{b}`$를 푼다. $`\mathbf{b}`$의 상대 오차가 $`10^{-8}`$이면 해의 상대 오차는 최대 얼마인가?

   <details>
   <summary>정답</summary>

   $`\kappa(A) = 100/0.01 = 10^4`$이므로 3.1절의 부등식에서 해의 상대 오차는 최대 $`10^4 \times 10^{-8} = 10^{-4}`$이다. 해의 유효 숫자 가운데 약 4자리를 더 잃는다.

   </details>

4. **정규 방정식의 조건수:** $`A`$의 특이값이 $`10`$과 $`10^{-3}`$일 때 $`\kappa(A)`$와 $`\kappa(A^T A)`$를 구하고, 컴퓨터에서 정규 방정식 대신 QR 분해를 쓰는 이유를 설명하라.

   <details>
   <summary>정답</summary>

   $`\kappa(A) = 10/10^{-3} = 10^4`$이고, $`A^T A`$의 특이값은 $`100`$과 $`10^{-6}`$이므로 $`\kappa(A^T A) = 10^8 = \kappa(A)^2`$이다. 정규 방정식은 조건수가 제곱된 문제를 풀어 유효 숫자를 약 8자리 잃을 수 있지만, QR 분해는 $`A^T A`$를 만들지 않고 $`A`$를 직접 다루므로 약 4자리만 잃는다.

   </details>

5. **수치 랭크:** 특이값이 $`3`$, $`10^{-2}`$, $`10^{-17}`$인 $`3 \times 3`$ 행렬의 `matrix_rank` 기본값을 구하라. 원소에 $`10^{-3}`$ 정도의 측정 오차가 있다면 랭크를 얼마로 보는 것이 적절한가?

   <details>
   <summary>정답</summary>

   기본 허용 오차는 $`3 \cdot 3 \cdot \varepsilon \approx 2 \times 10^{-15}`$이므로 이보다 큰 특이값 $`3`$과 $`10^{-2}`$만 세어 랭크는 2이다. 측정 오차가 $`10^{-3}`$ 정도이면 $`10^{-2}`$는 오차보다 크므로 의미 있는 값으로 보고 랭크를 2로 둔다. 오차가 $`10^{-1}`$ 정도였다면 `tol`을 그에 맞게 주어 랭크를 1로 보는 것이 적절하다.

   </details>

6. **순환 행렬의 고유값:** 첫 열이 $`\mathbf{c} = (1, 1, 0, 0)`$인 $`4 \times 4`$ 순환 행렬의 고유값을 8.1절의 식으로 구하라.

   <details>
   <summary>정답</summary>

   $`\lambda_k = c_0 + c_1w^{-k} = 1 + w^{-k}`$이고 $`w = e^{2\pi i/4} = i`$이다. $`k = 0, 1, 2, 3`$에서 $`w^{-k} = 1, -i, -1, i`$이므로 고유값은 $`2, \; 1 - i, \; 0, \; 1 + i`$이다. 고유값 0이 있으므로 이 행렬은 특이이다. `np.fft.fft([1, 1, 0, 0])`도 같은 값을 준다.

   </details>

---

<br>

## 참고 문헌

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
