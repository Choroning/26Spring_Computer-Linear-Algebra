# 9장 — 최적화의 선형대수

[레포지토리 안내](../../README.ko.md) | [English](Concepts_Lecture.md) | [한국어](Concepts_Lecture.ko.md)

> **최종 수정일:** 2026-12-29
>
> Introduction to Linear Algebra, Strang, Ch 9

> **학습 목표:**
> 1. 다변수 함수의 기울기, Jacobian 행렬, Hessian 행렬을 구하고 2차 근사로 임계점의 종류를 판정할 수 있다
> 2. 선형 함수, 이차 형식, 최소제곱 오차, 행렬 변수 함수의 기울기를 행렬 표기로 유도할 수 있다
> 3. 다변수 연쇄 법칙을 Jacobian 행렬의 곱으로 쓰고, 역전파가 출력 쪽부터 벡터와 행렬을 곱하는 이유를 설명할 수 있다
> 4. 경사 하강법, 모멘텀, Newton 방법, 확률적 경사 하강법의 갱신식을 쓰고, 수렴 속도가 Hessian의 조건수에 따라 달라지는 이유를 설명할 수 있다
> 5. Lagrange 승수로 등식 제약이 있는 이차 함수의 최솟값을 구하고, 최소 노름 해와 정칙화 최소제곱을 유사 역행렬과 연결할 수 있다

---

## 목차

- [1. 다변수 함수의 미분 (9.1)](#1-다변수-함수의-미분-91)
  - [1.1 기울기와 1차 근사](#11-기울기와-1차-근사)
  - [1.2 행렬 표기로 구하는 기울기](#12-행렬-표기로-구하는-기울기)
  - [1.3 Jacobian 행렬](#13-jacobian-행렬)
  - [1.4 Hessian 행렬과 2차 근사](#14-hessian-행렬과-2차-근사)
  - [1.5 행렬 변수 함수의 기울기](#15-행렬-변수-함수의-기울기)
- [2. 경사 하강법과 Newton 방법 (9.1)](#2-경사-하강법과-newton-방법-91)
  - [2.1 경사 하강법과 수렴 조건](#21-경사-하강법과-수렴-조건)
  - [2.2 좁은 골짜기와 지그재그 경로](#22-좁은-골짜기와-지그재그-경로)
  - [2.3 모멘텀](#23-모멘텀)
  - [2.4 Newton 방법](#24-newton-방법)
- [3. 역전파와 확률적 경사 하강법 (9.2)](#3-역전파와-확률적-경사-하강법-92)
  - [3.1 다변수 연쇄 법칙](#31-다변수-연쇄-법칙)
  - [3.2 곱하는 순서와 계산 비용](#32-곱하는-순서와-계산-비용)
  - [3.3 선형 계층과 ReLU의 도함수](#33-선형-계층과-relu의-도함수)
  - [3.4 역전파 알고리즘과 예제](#34-역전파-알고리즘과-예제)
  - [3.5 확률적 경사 하강법과 Kaczmarz 방법](#35-확률적-경사-하강법과-kaczmarz-방법)
- [4. 제약, Lagrange 승수, 최소 노름 (9.3)](#4-제약-lagrange-승수-최소-노름-93)
  - [4.1 벡터 노름과 최소 노름 점](#41-벡터-노름과-최소-노름-점)
  - [4.2 Lagrange 승수](#42-lagrange-승수)
  - [4.3 등식 제약이 있는 이차 계획](#43-등식-제약이-있는-이차-계획)
  - [4.4 최소 노름 해와 정칙화 최소제곱](#44-최소-노름-해와-정칙화-최소제곱)
- [개념 적용](#개념-적용)
- [요약](#요약)
- [점검 문제](#점검-문제)
- [참고 문헌](#참고-문헌)

---

<br>

## 1. 다변수 함수의 미분 (9.1)

### 1.1 기울기와 1차 근사

최적화의 기본 문제는 여러 변수 $`\mathbf{x} = (x_1, \ldots, x_n)`$의 함수 $`F(\mathbf{x})`$를 가장 작게 만드는 점 $`\mathbf{x}^*`$를 찾는 것이다. 한 변수 함수에서 최솟값 점의 도함수가 0이듯, 매끄러운 다변수 함수의 최솟값 점에서는 $`n`$개의 편도함수가 모두 0이다. 이 장은 이 $`n`$개의 식을 벡터와 행렬로 묶어 다루는 방법을 설명한다.

> **[미적분학]** 편도함수 $`\partial F/\partial x_i`$는 다른 변수를 고정하고 $`x_i`$ 하나로 미분한 값이다. 이 장은 편도함수의 계산과 한 변수 Taylor 전개 $`F(x + \Delta x) \approx F(x) + \Delta x\,F'(x) + \frac{1}{2}(\Delta x)^2 F''(x)`$를 안다고 보고, 이것들을 행렬로 정리한다.

> **용어 정의:** **기울기(gradient).** 스칼라 함수 $`F(\mathbf{x})`$의 편도함수를 모은 열벡터 $`\nabla F = (\partial F/\partial x_1, \ldots, \partial F/\partial x_n)^T`$이다. 이 장에서 기울기는 항상 열벡터이다.

한 변수의 1차 근사 $`F(x + \Delta x) \approx F(x) + \Delta x\,F'(x)`$는 $`n`$차원에서 다음이 된다.

```math
F(\mathbf{x} + \Delta\mathbf{x}) \approx F(\mathbf{x}) + (\Delta\mathbf{x})^T\nabla F(\mathbf{x})
```

오른쪽은 $`\Delta\mathbf{x}`$의 선형 함수이므로, 그래프 $`y = F(\mathbf{x})`$에 점 $`\mathbf{x}`$에서 닿는 접평면을 나타낸다.

**가장 가파른 방향.** 단위 벡터 $`\mathbf{u}`$ 방향으로 $`t`$만큼 움직이면 $`F(\mathbf{x} + t\mathbf{u}) \approx F(\mathbf{x}) + t\,\mathbf{u}^T\nabla F`$이므로, 그 방향의 기울기(방향 도함수)는 $`\mathbf{u}^T\nabla F`$이다. Schwarz 부등식(1장 3.6절)에 의해 $`\vert\mathbf{u}^T\nabla F\vert \leq \Vert\mathbf{u}\Vert\,\Vert\nabla F\Vert = \Vert\nabla F\Vert`$이고, 등호는 $`\mathbf{u}`$가 $`\nabla F`$와 평행할 때 성립한다. 따라서 다음이 성립한다.

- $`F`$는 $`\nabla F`$ 방향으로 가장 빨리 증가하고, $`-\nabla F`$ 방향으로 가장 빨리 감소한다. 그 방향의 기울기의 크기는 $`\Vert\nabla F\Vert`$이다.
- $`\nabla F`$에 수직인 방향에서는 $`\mathbf{u}^T\nabla F = 0`$이므로 $`F`$가 1차 근사에서 변하지 않는다. 이 방향이 등위선(level curve)의 접선 방향이다.

**예제:** 평면 $`F(x, y) = x + 2y`$의 기울기는 $`\nabla F = (1, 2)`$이다. 가장 가파른 오르막 방향은 $`(1, 2)`$이고 그 방향의 기울기는 $`\Vert\nabla F\Vert = \sqrt{5}`$이다. 등위선 $`x + 2y = c`$의 방향 $`(2, -1)`$은 $`\nabla F`$에 수직이다.

### 1.2 행렬 표기로 구하는 기울기

자주 쓰는 함수의 기울기는 성분마다 편미분하지 않고 행렬 표기로 한 번에 구할 수 있다. 방법은 $`F(\mathbf{x} + \mathbf{h}) - F(\mathbf{x})`$를 전개해 $`\mathbf{h}`$에 대한 1차 항을 $`\mathbf{h}^T(\text{어떤 벡터})`$ 꼴로 쓰는 것이다. 1.1절의 1차 근사에 따라 그 벡터가 기울기이다.

**(1) 선형 함수:** $`F(\mathbf{x}) = \mathbf{a}^T\mathbf{x}`$이면 $`F(\mathbf{x} + \mathbf{h}) - F(\mathbf{x}) = \mathbf{a}^T\mathbf{h} = \mathbf{h}^T\mathbf{a}`$이므로 $`\nabla F = \mathbf{a}`$이다.

**(2) 이차 형식:** $`F(\mathbf{x}) = \mathbf{x}^T A\mathbf{x}`$($`A`$는 $`n \times n`$)이면

```math
F(\mathbf{x} + \mathbf{h}) - F(\mathbf{x}) = \mathbf{h}^T A\mathbf{x} + \mathbf{x}^T A\mathbf{h} + \mathbf{h}^T A\mathbf{h} = \mathbf{h}^T(A + A^T)\mathbf{x} + \mathbf{h}^T A\mathbf{h}
```

이다. 마지막 항은 $`\mathbf{h}`$의 2차이므로 1차 근사에서 빠지고, $`\nabla F = (A + A^T)\mathbf{x}`$이다. $`A`$가 대칭 행렬 $`S`$이면 $`\nabla(\mathbf{x}^T S\mathbf{x}) = 2S\mathbf{x}`$이고, $`\nabla(\frac{1}{2}\mathbf{x}^T S\mathbf{x}) = S\mathbf{x}`$이다.

> **주의:** $`\nabla(\mathbf{x}^T A\mathbf{x}) = 2A\mathbf{x}`$는 $`A`$가 대칭일 때만 맞다. 예를 들어 $`A = \begin{pmatrix} 0 & 1 \\ 0 & 0 \end{pmatrix}`$이면 $`\mathbf{x}^T A\mathbf{x} = x_1x_2`$이고 기울기는 $`(x_2, x_1) = (A + A^T)\mathbf{x}`$이지만 $`2A\mathbf{x} = (2x_2, 0)`$이다.

6장 3.9절의 에너지 $`E = \mathbf{x}^T S\mathbf{x}`$, $`S = \begin{pmatrix} 5 & 4 \\ 4 & 5 \end{pmatrix}`$에 적용하면 $`\nabla E = 2S\mathbf{x} = (10x + 8y, \; 8x + 10y)`$이고, 6장 3.9절에서 성분마다 구한 1차 도함수와 같다.

**(3) 이차 모델 함수:** 대칭 양정치 행렬 $`S`$에 대해

```math
F(\mathbf{x}) = \frac{1}{2}\mathbf{x}^T S\mathbf{x} - \mathbf{b}^T\mathbf{x}, \qquad \nabla F = S\mathbf{x} - \mathbf{b}
```

이다. $`\nabla F = \mathbf{0}`$은 연립 방정식 $`S\mathbf{x} = \mathbf{b}`$이므로 최솟값 점은 $`\mathbf{x}^* = S^{-1}\mathbf{b}`$이고, 최솟값은 $`F(\mathbf{x}^*) = \frac{1}{2}\mathbf{b}^T S^{-1}\mathbf{b} - \mathbf{b}^T S^{-1}\mathbf{b} = -\frac{1}{2}\mathbf{b}^T S^{-1}\mathbf{b}`$이다. 연립 방정식을 푸는 일과 이차 함수를 최소화하는 일이 같은 문제라는 점이 이 장의 출발점이다.

**(4) 최소제곱 오차:** $`F(\mathbf{x}) = \frac{1}{2}\Vert A\mathbf{x} - \mathbf{b}\Vert^2 = \frac{1}{2}\mathbf{x}^T A^T A\mathbf{x} - (A^T\mathbf{b})^T\mathbf{x} + \frac{1}{2}\mathbf{b}^T\mathbf{b}`$는 (3)에서 $`S = A^T A`$, $`\mathbf{b}`$ 대신 $`A^T\mathbf{b}`$를 넣은 꼴이므로

```math
\nabla F = A^T A\mathbf{x} - A^T\mathbf{b} = A^T(A\mathbf{x} - \mathbf{b})
```

이다. $`\nabla F = \mathbf{0}`$은 정규 방정식 $`A^T A\hat{\mathbf{x}} = A^T\mathbf{b}`$이고, 4장 3.4절에서 $`a`$와 $`b`$로 각각 편미분해 얻은 식을 행렬로 한 번에 얻은 것이다.

### 1.3 Jacobian 행렬

출력이 여러 개인 함수 $`\mathbf{f}: \mathbb{R}^n \to \mathbb{R}^m`$은 성분 함수 $`f_1, \ldots, f_m`$을 가진다. 각 성분의 편도함수를 행으로 쌓으면 $`m \times n`$ 행렬이 된다.

> **용어 정의:** **Jacobian 행렬(Jacobian matrix).** $`\mathbf{f}: \mathbb{R}^n \to \mathbb{R}^m`$의 $`(i, j)`$ 성분이 $`\partial f_i/\partial x_j`$인 $`m \times n`$ 행렬 $`J = \partial\mathbf{f}/\partial\mathbf{x}`$이다. 도함수 행렬(derivative matrix)이라고도 하며, $`i`$번째 행은 $`f_i`$의 기울기의 전치이다.

1.1절의 1차 근사를 성분마다 쓰고 쌓으면 다음이 된다.

```math
\mathbf{f}(\mathbf{x} + \Delta\mathbf{x}) \approx \mathbf{f}(\mathbf{x}) + J(\mathbf{x})\,\Delta\mathbf{x}
```

곧 Jacobian 행렬은 점 $`\mathbf{x}`$ 근처에서 $`\mathbf{f}`$를 가장 잘 근사하는 선형 변환(8장)의 행렬이다. 스칼라 함수($`m = 1`$)의 Jacobian 행렬은 $`1 \times n`$ 행벡터 $`(\nabla F)^T`$이다.

- $`\mathbf{f}(\mathbf{x}) = A\mathbf{x} + \mathbf{b}`$이면 $`\mathbf{f}(\mathbf{x} + \Delta\mathbf{x}) - \mathbf{f}(\mathbf{x}) = A\Delta\mathbf{x}`$이므로 $`J = A`$이다. 선형 변환의 가장 좋은 선형 근사는 그 자신이다.
- $`\mathbf{f}(x, y) = (xy, \; x^2 + y)`$이면 $`J = \begin{pmatrix} y & x \\ 2x & 1 \end{pmatrix}`$이다. 점 $`(2, 1)`$에서 $`\mathbf{f} = (2, 5)`$, $`J = \begin{pmatrix} 1 & 2 \\ 4 & 1 \end{pmatrix}`$이므로, $`\Delta\mathbf{x} = (0.01, -0.02)`$에 대한 1차 근사는 $`(2, 5) + (0.01 - 0.04, \; 0.04 - 0.02) = (1.97, 5.02)`$이다. 실제 값 $`\mathbf{f}(2.01, 0.98) = (1.9698, 5.0201)`$과의 차이는 $`\Delta\mathbf{x}`$의 2차 크기이다.

### 1.4 Hessian 행렬과 2차 근사

> **용어 정의:** **Hessian 행렬(Hessian matrix).** 스칼라 함수 $`F(\mathbf{x})`$의 2계 편도함수를 모은 $`n \times n`$ 행렬 $`H`$이고, $`H_{ij} = \partial^2 F/\partial x_i\partial x_j`$이다. 2계 편도함수가 연속이면 미분 순서를 바꾸어도 값이 같으므로 $`H`$는 대칭이다. $`H`$는 기울기 $`\nabla F`$의 Jacobian 행렬이기도 하다(6장 3.9절).

한 변수 Taylor 전개의 2차 항 $`\frac{1}{2}(\Delta x)^2F''`$는 $`n`$차원에서 이차 형식이 된다.

```math
F(\mathbf{x} + \Delta\mathbf{x}) \approx F(\mathbf{x}) + (\Delta\mathbf{x})^T\nabla F(\mathbf{x}) + \frac{1}{2}(\Delta\mathbf{x})^T H(\mathbf{x})\,\Delta\mathbf{x}
```

**임계점의 판정.** $`\nabla F(\mathbf{x}^*) = \mathbf{0}`$인 점 $`\mathbf{x}^*`$를 **임계점(critical point)** 이라 한다. 임계점에서는 1차 항이 사라지므로 $`\mathbf{x}^*`$ 근처의 모양은 이차 형식 $`\frac{1}{2}(\Delta\mathbf{x})^T H\Delta\mathbf{x}`$가 정한다. 6장 3.6절의 양정치 판정을 $`H(\mathbf{x}^*)`$에 적용하면 다음과 같다.

| $`H(\mathbf{x}^*)`$ | 고유값 | 임계점의 종류 |
|:-----|:-----|:-----|
| 양정치 | 모두 양수 | 극소점 (모든 방향으로 올라가는 그릇) |
| 음정치 | 모두 음수 | 극대점 |
| 부정치(indefinite) | 양수와 음수가 섞임 | 안장점(saddle point) |
| 양반정치 또는 음반정치이고 특이 | 0이 있음 | 2차 근사만으로는 판정할 수 없음 |

*표 1. 임계점에서 Hessian 행렬의 정치성과 임계점의 종류*

**예제:** $`F(x, y) = x^3 - 3x + y^2`$이면 $`\nabla F = (3x^2 - 3, \; 2y)`$이므로 임계점은 $`(1, 0)`$과 $`(-1, 0)`$이다. Hessian 행렬은 $`H = \begin{pmatrix} 6x & 0 \\ 0 & 2 \end{pmatrix}`$이다. $`(1, 0)`$에서 $`H = \text{diag}(6, 2)`$는 양정치이므로 극소점이고, $`(-1, 0)`$에서 $`H = \text{diag}(-6, 2)`$는 부정치이므로 안장점이다.

$`H(\mathbf{x})`$가 모든 점에서 양정치이면 $`F`$는 순볼록 함수이고(6장 3.9절), 임계점이 있으면 그 점이 유일한 최솟값 점이다. 1.2절의 이차 모델 함수는 $`H = S`$가 상수인 가장 단순한 경우이며, 매끄러운 함수는 최솟값 점 근처에서 이차 모델 함수처럼 행동한다. 그래서 다음 절의 방법들은 먼저 이차 모델 함수에서 분석한다.

### 1.5 행렬 변수 함수의 기울기

신경망의 가중치처럼 변수가 행렬 $`X`$($`m \times n`$)인 스칼라 함수 $`F(X)`$도 있다. 이때는 행렬의 성분을 곱해 더하는 내적으로 기울기를 정의한다.

> **용어 정의:** **Frobenius 내적(Frobenius inner product).** 같은 크기의 두 행렬의 내적 $`\langle A, B\rangle_F = \sum_{i,j} A_{ij}B_{ij} = \text{trace}(A^T B)`$이다. $`\langle A, A\rangle_F = \Vert A\Vert_F^2`$는 7장 3.3절의 Frobenius 노름의 제곱이다.

행렬 변수 함수의 기울기 $`\nabla F`$는 $`X`$와 같은 크기의 행렬로, $`F(X + dX) - F(X) \approx \langle\nabla F, dX\rangle_F`$를 만족한다. 성분으로 쓰면 $`(\nabla F)_{ij} = \partial F/\partial X_{ij}`$이므로 벡터의 기울기와 같은 개념이다 [1].

**예제 1:** $`F(X) = \mathbf{u}^T X\mathbf{v}`$($`\mathbf{u} \in \mathbb{R}^m`$, $`\mathbf{v} \in \mathbb{R}^n`$ 고정)이면 $`F(X + dX) - F(X) = \mathbf{u}^T dX\,\mathbf{v} = \sum_{i,j} u_i\,dX_{ij}\,v_j`$이므로

```math
\nabla F = \mathbf{u}\mathbf{v}^T
```

이다. 기울기는 1장 5.7절의 열과 행의 곱, 곧 랭크 1 행렬이다.

**예제 2:** $`F(W) = \frac{1}{2}\Vert W\mathbf{v} - \mathbf{w}\Vert^2`$이면 $`\mathbf{e} = W\mathbf{v} - \mathbf{w}`$라 할 때 $`F(W + dW) - F(W) \approx \mathbf{e}^T dW\,\mathbf{v}`$이므로, 예제 1에서 $`\mathbf{u} = \mathbf{e}`$인 경우가 되어

```math
\nabla_W F = (W\mathbf{v} - \mathbf{w})\,\mathbf{v}^T
```

이다. 이 식은 3.3절에서 신경망 한 계층의 가중치 기울기로 다시 쓰인다.

**예제 3 (행렬식):** 5장 2.8절의 여인수 전개 $`\det X = \sum_j X_{ij}C_{ij}`$에서 여인수 $`C_{ij}`$는 $`i`$행과 $`j`$열을 지운 행렬로 계산하므로 $`X_{ij}`$를 포함하지 않는다. 따라서 $`\partial(\det X)/\partial X_{ij} = C_{ij}`$, 곧 $`\nabla\det X`$는 여인수 행렬 $`C`$이다. $`\det X > 0`$일 때 연쇄 법칙을 쓰면 $`\partial(\log\det X)/\partial X_{ij} = C_{ij}/\det X`$이고, 5장 2.9절의 $`(X^{-1})_{ji} = C_{ij}/\det X`$에 의해 $`\nabla\log\det X = (X^{-1})^T`$이다.

---

<br>

## 2. 경사 하강법과 Newton 방법 (9.1)

### 2.1 경사 하강법과 수렴 조건

변수가 많으면 $`\nabla F = \mathbf{0}`$을 직접 풀 수 없으므로, 점을 조금씩 옮겨 최솟값 점에 다가간다. 1.1절에서 $`-\nabla F`$가 가장 빨리 내려가는 방향이므로 다음 갱신이 자연스럽다(6장 3.12절).

```math
\mathbf{x}_{k+1} = \mathbf{x}_k - \eta\,\nabla F(\mathbf{x}_k)
```

$`\eta > 0`$는 학습률(learning rate) 또는 보폭(step size)이다. $`\eta`$가 너무 작으면 진행이 느리고, 너무 크면 최솟값 점을 지나쳐 발산할 수 있다. 이 균형은 이차 모델 함수에서 정확히 계산할 수 있다.

**이차 모델 함수에서의 분석.** $`F = \frac{1}{2}\mathbf{x}^T S\mathbf{x} - \mathbf{b}^T\mathbf{x}`$이면 $`\nabla F(\mathbf{x}_k) = S\mathbf{x}_k - \mathbf{b} = S(\mathbf{x}_k - \mathbf{x}^*)`$이다. 오차 $`\mathbf{e}_k = \mathbf{x}_k - \mathbf{x}^*`$로 쓰면

```math
\mathbf{e}_{k+1} = \mathbf{e}_k - \eta S\mathbf{e}_k = (I - \eta S)\,\mathbf{e}_k \qquad \Longrightarrow \qquad \mathbf{e}_k = (I - \eta S)^k\mathbf{e}_0
```

이다. $`S`$의 고유값을 $`\lambda_{\min} = \lambda_n \leq \cdots \leq \lambda_1 = \lambda_{\max}`$라 하면 $`I - \eta S`$의 고유값은 $`1 - \eta\lambda_i`$이고 고유벡터는 $`S`$와 같다. 6장 2.6절의 조건($`A^k \to 0`$은 모든 $`\vert\lambda\vert < 1`$일 때)에 따라 다음이 성립한다.

- **수렴 조건:** 모든 $`i`$에서 $`\vert 1 - \eta\lambda_i\vert < 1`$, 곧 $`0 < \eta < 2/\lambda_{\max}`$이다.
- **가장 좋은 고정 보폭:** $`\max_i\vert 1 - \eta\lambda_i\vert`$는 양 끝의 $`1 - \eta\lambda_{\min}`$과 $`\eta\lambda_{\max} - 1`$이 같을 때 가장 작다. 이때 $`\eta = 2/(\lambda_{\max} + \lambda_{\min})`$이고, 한 단계마다 오차에 곱해지는 비율은 다음과 같다.

```math
\rho = \frac{\lambda_{\max} - \lambda_{\min}}{\lambda_{\max} + \lambda_{\min}} = \frac{\kappa - 1}{\kappa + 1}, \qquad \kappa = \frac{\lambda_{\max}}{\lambda_{\min}}
```

> **용어 정의:** **조건수(condition number).** 대칭 양정치 행렬 $`S`$의 조건수는 $`\kappa(S) = \lambda_{\max}/\lambda_{\min}`$이다. 가역 행렬 $`A`$의 조건수는 7장의 특이값으로 $`\sigma_{\max}/\sigma_{\min}`$이라 정의하며(10장 3절), 대칭 양정치 행렬에서는 특이값이 고유값과 같으므로 두 정의가 일치한다.

> **핵심:** 경사 하강법의 속도는 Hessian 행렬의 조건수가 정한다. $`\kappa`$가 1에 가까우면(그릇이 둥글면) 빨리 수렴하고, $`\kappa`$가 크면(그릇이 한 방향으로 길쭉하면) $`\rho`$가 1에 가까워져 느리다.

### 2.2 좁은 골짜기와 지그재그 경로

교재가 쓰는 모델은 $`F(x, y) = \frac{1}{2}(x^2 + by^2)`$, $`0 < b \leq 1`$이다. $`S = \text{diag}(1, b)`$이므로 $`\kappa = 1/b`$이고, 등위선은 $`y`$ 방향으로 $`1/\sqrt{b}`$배 길쭉한 타원이다.

보폭을 고정하지 않고 매 단계 그 방향에서 $`F`$를 가장 작게 하는 $`\eta_k`$를 고르는 방법(정확한 직선 탐색, exact line search)을 쓰고 $`(x_0, y_0) = (b, 1)`$에서 출발하면, 단계마다 다음 식이 정확히 성립한다.

```math
x_k = b\left(\frac{b - 1}{b + 1}\right)^k, \qquad y_k = \left(\frac{1 - b}{1 + b}\right)^k, \qquad F(x_k, y_k) = \left(\frac{1 - b}{1 + b}\right)^{2k}F(x_0, y_0)
```

$`x_k`$의 부호가 단계마다 바뀌므로 경로는 골짜기를 가로질러 지그재그로 움직인다. $`b = 1/100`$이면 $`(1 - b)/(1 + b) = 99/101`$이고, $`F`$는 한 단계에 약 $`0.96`$배밖에 줄지 않는다.

**지그재그가 생기는 이유.** 직선 탐색은 $`F`$가 더 이상 줄지 않는 점, 곧 진행 방향이 등위선에 접하는 점에서 멈춘다. 그 점의 새 기울기는 등위선에 수직이므로 직전 방향과 수직이다. 둥근 그릇에서는 첫 방향이 바로 중심을 향하지만, 길쭉한 그릇에서 $`-\nabla F`$는 중심이 아니라 가까운 골짜기 벽 쪽을 가리키므로, 직각으로 꺾이는 짧은 걸음이 반복된다.

### 2.3 모멘텀

무거운 공은 골짜기를 굴러 내려갈 때 관성 때문에 벽 사이를 오가는 움직임이 상쇄되고 골짜기 방향으로 계속 나아간다. **모멘텀(momentum)** 은 이 관성을 흉내 내어 직전 이동 방향을 기억한다.

```math
\mathbf{x}_{k+1} = \mathbf{x}_k - \eta\,\mathbf{z}_k, \qquad \mathbf{z}_k = \nabla F(\mathbf{x}_k) + \beta\,\mathbf{z}_{k-1}
```

$`\beta`$는 직전 방향을 얼마나 남길지 정하는 계수이다. 갱신이 $`\mathbf{x}_k`$와 $`\mathbf{z}_{k-1}`$ 두 개를 쓰므로 2단계 방법이지만, $`(\mathbf{x}_k, \mathbf{z}_{k-1})`$을 한 상태로 묶으면 6장 4.6절에서 2계 미분 방정식을 1계 연립 방정식으로 바꾼 것처럼 1단계 방법이 된다.

이차 모델 함수에서 $`S`$의 고유벡터 하나를 따라가면, 그 방향의 두 계수에 매 단계 같은 $`2 \times 2`$ 행렬이 곱해진다. 교재는 이 행렬의 고유값이 $`S`$의 모든 고유값 $`\lambda \in [\lambda_{\min}, \lambda_{\max}]`$에서 가장 작아지는 계수를 다음과 같이 구한다.

```math
\eta = \left(\frac{2}{\sqrt{\lambda_{\max}} + \sqrt{\lambda_{\min}}}\right)^2, \qquad \beta = \left(\frac{\sqrt{\lambda_{\max}} - \sqrt{\lambda_{\min}}}{\sqrt{\lambda_{\max}} + \sqrt{\lambda_{\min}}}\right)^2
```

2.2절의 모델($`\lambda_{\max} = 1`$, $`\lambda_{\min} = b`$)에 넣으면 한 단계마다 $`F`$가 줄어드는 비율은 다음과 같이 비교된다.

```math
\text{경사 하강법: } \left(\frac{1 - b}{1 + b}\right)^2, \qquad \text{모멘텀: } \left(\frac{1 - \sqrt{b}}{1 + \sqrt{b}}\right)^2
```

$`b`$가 $`\sqrt{b}`$로 바뀐 것이 핵심이다. $`b = 1/100`$이면 경사 하강법은 $`(99/101)^2 \approx 0.96`$, 모멘텀은 $`(0.9/1.1)^2 \approx 0.67`$이다. 경사 하강법 10단계가 $`F`$를 $`0.96^{10} \approx 0.67`$배로 줄이는 동안 모멘텀은 한 단계로 같은 일을 하며, 모멘텀 10단계는 $`F`$를 약 $`0.018`$배로 줄인다. 조건수 $`\kappa = 1/b`$가 여기서도 모든 것을 정한다.

### 2.4 Newton 방법

1.4절의 2차 근사를 $`\Delta\mathbf{x}`$에 대해 최소화하면, 곧 기울기의 1차 근사 $`\nabla F(\mathbf{x} + \Delta\mathbf{x}) \approx \nabla F(\mathbf{x}) + H(\mathbf{x})\Delta\mathbf{x}`$를 $`\mathbf{0}`$으로 놓으면 **Newton 방법(Newton's method)** 의 한 단계를 얻는다.

```math
H(\mathbf{x}_k)\,\Delta\mathbf{x} = -\nabla F(\mathbf{x}_k), \qquad \mathbf{x}_{k+1} = \mathbf{x}_k + \Delta\mathbf{x}
```

$`\Delta\mathbf{x} = -H^{-1}\nabla F`$로 쓰지만, 실제로는 $`H^{-1}`$을 만들지 않고 연립 방정식 $`H\Delta\mathbf{x} = -\nabla F`$를 소거법(2장)으로 푼다.

- **이차 모델 함수는 한 단계에 풀린다.** $`F = \frac{1}{2}\mathbf{x}^T S\mathbf{x} - \mathbf{b}^T\mathbf{x}`$이면 $`H = S`$이고 $`\Delta\mathbf{x} = -S^{-1}(S\mathbf{x}_0 - \mathbf{b}) = -\mathbf{x}_0 + S^{-1}\mathbf{b}`$이므로 $`\mathbf{x}_1 = S^{-1}\mathbf{b} = \mathbf{x}^*`$이다.
- **최솟값 점 근처에서 오차가 제곱된다.** $`\nabla F = x^2 - 4 = 0`$(곧 $`\sqrt{4}`$)을 풀면 $`H = 2x`$이므로 $`x_{k+1} = x_k - (x_k^2 - 4)/(2x_k) = \frac{1}{2}(x_k + 4/x_k)`$이다. $`x_0 = 4`$에서 $`x_1 = 2.5`$, $`x_2 = 2.05`$, $`x_3 = 2.00061`$, $`x_4 = 2.00000009`$이다. 오차 $`x_k - 2`$는 $`0.5, 0.05, 6.1 \times 10^{-4}, 9.3 \times 10^{-8}`$로, 단계마다 정확한 자릿수가 약 두 배가 된다. 실제로 $`x_{k+1} - 2 = (x_k - 2)^2/(2x_k)`$이다.

> **주의:** Newton 방법은 단계마다 $`n(n+1)/2`$개의 서로 다른 2계 편도함수로 $`H`$를 만들고 $`n \times n`$ 연립 방정식을 풀어야 한다. 소거법의 비용은 약 $`n^3/3`$번의 곱셈(2장 4.4절)이므로, 가중치가 수백만 개인 신경망에서는 쓸 수 없다. 또 $`H`$가 양정치가 아닌 점에서는 Newton 단계가 내려가는 방향이 아닐 수 있다. 그래서 큰 문제에서는 1계 도함수만 쓰는 경사 하강법과 그 변형이 기본 방법이다.

---

<br>

## 3. 역전파와 확률적 경사 하강법 (9.2)

### 3.1 다변수 연쇄 법칙

함수 $`\mathbf{g}: \mathbb{R}^n \to \mathbb{R}^p`$와 $`\mathbf{f}: \mathbb{R}^p \to \mathbb{R}^q`$를 합성한 $`\mathbf{h}(\mathbf{x}) = \mathbf{f}(\mathbf{g}(\mathbf{x}))`$를 생각한다. $`\mathbf{x}`$를 $`\Delta\mathbf{x}`$만큼 바꾸면 $`\mathbf{g}`$는 약 $`\frac{\partial\mathbf{g}}{\partial\mathbf{x}}\Delta\mathbf{x}`$만큼 바뀌고, 그 변화가 다시 $`\mathbf{f}`$를 약 $`\frac{\partial\mathbf{f}}{\partial\mathbf{g}}\left(\frac{\partial\mathbf{g}}{\partial\mathbf{x}}\Delta\mathbf{x}\right)`$만큼 바꾼다. 선형 근사의 합성은 행렬의 곱이므로(8장 2.8절) 다음이 성립한다.

```math
\underbrace{\frac{\partial\mathbf{h}}{\partial\mathbf{x}}}_{q \times n} = \underbrace{\frac{\partial\mathbf{f}}{\partial\mathbf{g}}}_{q \times p}\;\underbrace{\frac{\partial\mathbf{g}}{\partial\mathbf{x}}}_{p \times n}
```

성분으로 쓰면 $`\partial h_i/\partial x_k = \sum_j (\partial f_i/\partial g_j)(\partial g_j/\partial x_k)`$이고, 이것은 $`\partial\mathbf{f}/\partial\mathbf{g}`$의 $`i`$행과 $`\partial\mathbf{g}/\partial\mathbf{x}`$의 $`k`$열의 내적이다. 한 변수 연쇄 법칙의 곱이 행렬 곱이 된 것이며, 크기가 맞아야 하므로 곱하는 순서를 바꿀 수 없다.

**예제:** $`\mathbf{g}(\mathbf{x}) = (x_1 + x_2, \; x_1x_2)`$, $`\mathbf{f}(\mathbf{g}) = (g_1^2, \; g_1 + g_2)`$이면

```math
\frac{\partial\mathbf{f}}{\partial\mathbf{g}} = \begin{pmatrix} 2g_1 & 0 \\ 1 & 1 \end{pmatrix}, \qquad \frac{\partial\mathbf{g}}{\partial\mathbf{x}} = \begin{pmatrix} 1 & 1 \\ x_2 & x_1 \end{pmatrix}
```

이다. $`\mathbf{x} = (1, 2)`$에서 $`\mathbf{g} = (3, 2)`$이므로

```math
\frac{\partial\mathbf{h}}{\partial\mathbf{x}} = \begin{pmatrix} 6 & 0 \\ 1 & 1 \end{pmatrix}\begin{pmatrix} 1 & 1 \\ 2 & 1 \end{pmatrix} = \begin{pmatrix} 6 & 6 \\ 3 & 2 \end{pmatrix}
```

이다. 직접 계산하면 $`\mathbf{h} = ((x_1 + x_2)^2, \; x_1 + x_2 + x_1x_2)`$이고, 그 편도함수 $`(2(x_1 + x_2), \; 2(x_1 + x_2))`$와 $`(1 + x_2, \; 1 + x_1)`$에 $`\mathbf{x} = (1, 2)`$를 넣은 값과 같다.

### 3.2 곱하는 순서와 계산 비용

신경망은 함수 $`F_1, \ldots, F_L`$을 차례로 합성한 $`F(\mathbf{v}) = F_L(F_{L-1}(\cdots F_1(\mathbf{v})))`$이고, 학습은 출력에서 계산한 스칼라 손실 $`\ell`$을 줄이는 일이다. 연쇄 법칙에 따라 어떤 중간값 $`\mathbf{x}`$에 대한 $`\ell`$의 도함수는 Jacobian 행렬들의 곱이다.

```math
\frac{\partial\ell}{\partial\mathbf{x}} = \underbrace{\frac{\partial\ell}{\partial F_L}}_{1 \times n}\;\underbrace{\frac{\partial F_L}{\partial F_{L-1}}}_{n \times n}\cdots\underbrace{\frac{\partial F_2}{\partial F_1}}_{n \times n}\;\underbrace{\frac{\partial F_1}{\partial\mathbf{x}}}_{n \times n}
```

행렬 곱은 결합 법칙을 만족하므로 어느 쪽부터 곱해도 결과는 같지만, 비용은 크게 다르다. $`m \times q`$ 행렬과 $`q \times p`$ 행렬의 곱에는 $`mqp`$번의 곱셈이 든다(1장 5.3절).

- **오른쪽부터(입력 쪽부터) 곱하면** 단계마다 $`n \times n`$ 행렬끼리 곱하므로 한 단계에 $`n^3`$번이다.
- **왼쪽부터(출력 쪽부터) 곱하면** 맨 왼쪽이 행벡터이므로 단계마다 (행벡터)(행렬) 곱이 되어 한 단계에 $`n^2`$번이다.

출력이 하나이고 입력이 많은 함수에서는 왼쪽부터 곱하는 쪽이 $`n`$배 빠르다. 자동 미분(automatic differentiation)에서는 왼쪽부터 곱하는 방식을 역방향 모드(reverse mode), 오른쪽부터 곱하는 방식을 순방향 모드(forward mode)라 부르며, 신경망에서 역방향 모드를 쓰는 것이 **역전파(backpropagation)** 이다 [1]. 출력이 많고 입력이 적으면 반대로 순방향 모드가 유리하다.

역방향 모드에는 장점이 하나 더 있다. $`\ell`$을 $`F_j`$의 가중치로 미분한 식과 $`F_{j-1}`$의 가중치로 미분한 식은 왼쪽 부분 $`\frac{\partial\ell}{\partial F_L}\cdots\frac{\partial F_{j+1}}{\partial F_j}`$을 공유한다. 출력 쪽부터 계산하면 이 공통 부분을 한 번 계산해 모든 계층에서 다시 쓸 수 있다.

### 3.3 선형 계층과 ReLU의 도함수

> **[딥러닝]** 완전 연결 신경망의 한 계층은 입력 $`\mathbf{v}`$에 가중치 행렬 $`A`$를 곱하고 편향 $`\mathbf{b}`$를 더한 $`\mathbf{w} = A\mathbf{v} + \mathbf{b}`$에 비선형 활성화 함수를 성분마다 적용한다. 가장 흔한 활성화 함수는 $`\text{ReLU}(z) = \max(0, z)`$이다. 학습은 손실을 줄이도록 모든 계층의 $`A`$와 $`\mathbf{b}`$를 경사 하강법으로 고치는 일이다.

**선형 계층.** $`\mathbf{w} = A\mathbf{v} + \mathbf{b}`$의 출력 $`w_i = \sum_k A_{ik}v_k + b_i`$를 각 변수로 미분하면 다음과 같다.

- $`\partial w_i/\partial b_j`$는 $`i = j`$이면 1, 아니면 0이다. 곧 $`\partial\mathbf{w}/\partial\mathbf{b} = I`$이다.
- $`\partial w_i/\partial A_{jk}`$는 $`i = j`$이면 $`v_k`$, 아니면 0이다. 첨자가 셋이므로 이 도함수는 3차원 배열(텐서)이다.
- $`\partial\mathbf{w}/\partial\mathbf{v} = A`$이다(1.3절).

텐서를 직접 다룰 필요는 없다. 손실 $`\ell`$은 스칼라이므로, 역방향 모드에서 이 계층에 도착하는 것은 열벡터 $`\mathbf{g} = \partial\ell/\partial\mathbf{w}`$(기울기)이다. 1.5절의 예제와 같은 계산으로 다음을 얻는다.

```math
\frac{\partial\ell}{\partial\mathbf{b}} = \mathbf{g}, \qquad \frac{\partial\ell}{\partial A} = \mathbf{g}\,\mathbf{v}^T, \qquad \frac{\partial\ell}{\partial\mathbf{v}} = A^T\mathbf{g}
```

가중치의 기울기 $`\mathbf{g}\mathbf{v}^T`$는 랭크 1 행렬이고, 앞 계층으로 넘기는 기울기 $`A^T\mathbf{g}`$는 전치 행렬을 곱해 얻는다. 둘째 식은 $`\delta\ell \approx \mathbf{g}^T(\delta A)\mathbf{v} = \langle\mathbf{g}\mathbf{v}^T, \delta A\rangle_F`$에서, 셋째 식은 $`\mathbf{g}^T A\,\delta\mathbf{v} = (A^T\mathbf{g})^T\delta\mathbf{v}`$에서 나온다.

**ReLU.** $`\mathbf{v} = \text{ReLU}(\mathbf{w})`$는 성분마다 작용하므로 Jacobian 행렬은 대각 행렬 $`D = \text{diag}(d_1, \ldots, d_n)`$이고, $`w_i > 0`$이면 $`d_i = 1`$, $`w_i < 0`$이면 $`d_i = 0`$이다($`w_i = 0`$에서는 도함수가 없으며, 계산에서는 보통 0으로 둔다). 따라서 $`\partial\ell/\partial\mathbf{w} = D\,(\partial\ell/\partial\mathbf{v})`$이다. 이 대각 행렬은 음수였던 성분의 기울기를 막아 앞 계층으로 전하지 않는다.

### 3.4 역전파 알고리즘과 예제

은닉층이 하나인 신경망을 생각한다.

```math
\mathbf{w}_1 = A_1\mathbf{v}_0 + \mathbf{b}_1, \quad \mathbf{v}_1 = \text{ReLU}(\mathbf{w}_1), \quad F = A_2\mathbf{v}_1 + \mathbf{b}_2, \quad \ell = \Vert F - \mathbf{w}\Vert^2
```

$`\mathbf{w}`$는 입력 $`\mathbf{v}_0`$에 대한 정답 출력이다. 역전파는 다음 두 단계로 모든 가중치의 기울기를 구한다.

1. **순방향 계산:** 입력에서 출력까지 $`\mathbf{w}_1, \mathbf{v}_1, F, \ell`$을 계산하고, 중간값을 모두 저장한다.
2. **역방향 계산:** 출력 쪽부터 3.3절의 세 식을 계층마다 적용한다.

```math
\mathbf{g}_2 = \frac{\partial\ell}{\partial F} = 2(F - \mathbf{w}), \qquad \frac{\partial\ell}{\partial A_2} = \mathbf{g}_2\mathbf{v}_1^T, \qquad \frac{\partial\ell}{\partial\mathbf{b}_2} = \mathbf{g}_2
```

```math
\mathbf{g}_1 = \frac{\partial\ell}{\partial\mathbf{w}_1} = D_1A_2^T\mathbf{g}_2, \qquad \frac{\partial\ell}{\partial A_1} = \mathbf{g}_1\mathbf{v}_0^T, \qquad \frac{\partial\ell}{\partial\mathbf{b}_1} = \mathbf{g}_1
```

$`D_1`$은 $`\mathbf{w}_1`$에서 계산한 ReLU의 대각 Jacobian 행렬이다. 계층이 $`L`$개이면 같은 식을 $`L`$번 되풀이하며, 각 단계는 행렬과 벡터의 곱이다.

**예제:** $`\mathbf{v}_0 = (1, 2)`$, $`A_1 = \begin{pmatrix} 1 & 1 \\ 1 & -1 \end{pmatrix}`$, $`\mathbf{b}_1 = \mathbf{0}`$, $`A_2 = (1 \;\; 2)`$, $`\mathbf{b}_2 = 0.5`$, 정답 $`\mathbf{w} = 2`$라 하자.

- **순방향:** $`\mathbf{w}_1 = (3, -1)`$, $`\mathbf{v}_1 = (3, 0)`$, $`F = 3 + 0 + 0.5 = 3.5`$, $`\ell = (3.5 - 2)^2 = 2.25`$이다.
- **출력 계층:** $`\mathbf{g}_2 = 2(3.5 - 2) = 3`$이므로 $`\partial\ell/\partial A_2 = 3\,(3 \;\; 0) = (9 \;\; 0)`$, $`\partial\ell/\partial\mathbf{b}_2 = 3`$이다.
- **은닉 계층:** $`A_2^T\mathbf{g}_2 = (3, 6)`$이고 $`D_1 = \text{diag}(1, 0)`$이므로 $`\mathbf{g}_1 = (3, 0)`$이다. 따라서 $`\partial\ell/\partial A_1 = \begin{pmatrix} 3 \\ 0 \end{pmatrix}(1 \;\; 2) = \begin{pmatrix} 3 & 6 \\ 0 & 0 \end{pmatrix}`$, $`\partial\ell/\partial\mathbf{b}_1 = (3, 0)`$이다.

$`\mathbf{w}_1`$의 둘째 성분이 음수여서 ReLU가 0을 냈으므로, $`A_1`$의 둘째 행과 $`\mathbf{b}_1`$의 둘째 성분은 이 입력에서 기울기가 0이다. 이 값들을 수치 미분으로 확인하는 방법은 10장 7절에서 다룬다.

### 3.5 확률적 경사 하강법과 Kaczmarz 방법

학습 자료가 $`N`$개의 표본 $`(\mathbf{v}_i, \mathbf{w}_i)`$이면 전체 손실은 표본별 손실의 평균 $`L(\mathbf{x}) = \frac{1}{N}\sum_{i=1}^N\ell_i(\mathbf{x})`$이고, 그 기울기도 $`N`$개 기울기의 평균이다. $`N`$이 수백만이면 한 단계마다 모든 표본의 기울기를 구하는 것은 너무 비싸다.

**확률적 경사 하강법(stochastic gradient descent, SGD)** 은 매 단계 표본 하나나 작은 묶음(미니 배치, mini-batch) $`B`$개를 무작위로 골라 그 기울기만으로 갱신한다.

```math
\mathbf{x}_{k+1} = \mathbf{x}_k - \eta\,\frac{1}{B}\sum_{i \in \text{batch}_k}\nabla\ell_i(\mathbf{x}_k)
```

표본을 고르게 무작위로 고르면 이 추정의 기댓값은 전체 기울기 $`\nabla L`$과 같다. SGD는 처음 몇 단계에서 손실을 크게 줄이지만, 학습률이 고정되어 있으면 최솟값 점 근처에서는 표본마다 기울기가 달라 진동하며 정확히 수렴하지 않는다. 학습에서는 높은 정밀도가 필요하지 않으므로 손실이 충분히 줄면 일찍 멈춘다.

**Kaczmarz 방법.** 최소제곱 $`A\mathbf{x} = \mathbf{b}`$에서 표본 하나는 $`A`$의 행 하나 $`\mathbf{a}_i^T`$이다. Kaczmarz 방법은 매 단계 행 $`i`$를 골라 $`\mathbf{x}_k`$를 그 방정식 $`\mathbf{a}_i^T\mathbf{x} = b_i`$를 만족하는 가장 가까운 점으로 옮긴다.

```math
\mathbf{x}_{k+1} = \mathbf{x}_k + \frac{b_i - \mathbf{a}_i^T\mathbf{x}_k}{\mathbf{a}_i^T\mathbf{a}_i}\,\mathbf{a}_i
```

이 갱신은 $`\mathbf{x}_k`$를 초평면 $`\mathbf{a}_i^T\mathbf{x} = b_i`$ 위로 사영하는 것이다. 이동 방향이 초평면의 법선 $`\mathbf{a}_i`$이고, 이동량은 4장 2.2절의 직선으로의 사영과 같은 공식으로 정해진다. 행을 차례로 돌아가며 고르는 원래 방법을 행을 무작위로 고르는 방법으로 바꾸면, 해가 있는 과잉 결정 시스템에서 기댓값이 지수적으로 수렴함이 증명되었다 [2].

**예제:** $`x + 2y = 3`$, $`2x + 3y = 5`$(해는 $`(1, 1)`$)를 $`(0, 0)`$에서 두 행을 번갈아 쓰며 풀면 다음과 같다.

| 단계 $`k`$ | 사용한 행 | $`\mathbf{x}_k`$ |
|-----:|:-----:|:-----|
| 1 | 1 | $`(0.6, \; 1.2)`$ |
| 2 | 2 | $`(0.6308, \; 1.2462)`$ |
| 3 | 1 | $`(0.6062, \; 1.1969)`$ |
| 20 | 2 | $`(0.6789, \; 1.2141)`$ |
| 100 | 2 | $`(0.8273, \; 1.1152)`$ |
| 200 | 2 | $`(0.9204, \; 1.0530)`$ |

*표 2. 두 행을 번갈아 쓴 Kaczmarz 방법의 반복값*

첫 단계는 $`\frac{3 - 0}{1 + 4}(1, 2) = (0.6, 1.2)`$이다. 두 직선의 법선 $`(1, 2)`$와 $`(2, 3)`$ 사이의 각이 약 7도로 작아서, 두 직선 사이를 오가는 사영이 교점을 향해 조금씩만 나아간다. 이것도 2.2절처럼 조건수가 큰 문제의 모습이다.

---

<br>

## 4. 제약, Lagrange 승수, 최소 노름 (9.3)

### 4.1 벡터 노름과 최소 노름 점

벡터의 크기를 재는 방법은 길이 하나만이 아니다. $`\mathbf{v} = (v_1, \ldots, v_n)`$에 대해 다음 세 노름을 많이 쓴다.

```math
\Vert\mathbf{v}\Vert_1 = \sum_i\vert v_i\vert, \qquad \Vert\mathbf{v}\Vert_2 = \sqrt{\sum_i v_i^2}, \qquad \Vert\mathbf{v}\Vert_\infty = \max_i\vert v_i\vert
```

모든 노름은 $`\Vert c\mathbf{v}\Vert = \vert c\vert\,\Vert\mathbf{v}\Vert`$와 삼각 부등식 $`\Vert\mathbf{v} + \mathbf{w}\Vert \leq \Vert\mathbf{v}\Vert + \Vert\mathbf{w}\Vert`$를 만족해야 한다. $`\mathbb{R}^2`$에서 단위 공 $`\Vert\mathbf{v}\Vert \leq 1`$은 $`\ell^1`$ 노름에서 꼭짓점이 축 위에 있는 마름모, $`\ell^2`$ 노름에서 원, $`\ell^\infty`$ 노름에서 정사각형이다. $`p \geq 1`$인 $`\ell^p`$ 노름 $`(\sum_i\vert v_i\vert^p)^{1/p}`$의 단위 공은 $`p`$가 커질수록 정사각형에 가까워진다. $`p < 1`$이면 노름이 아니다. 예를 들어 $`p = 1/2`$이면 $`\mathbf{v} = (1, 0)`$과 $`\mathbf{w} = (0, 1)`$의 크기는 1이지만 $`\mathbf{v} + \mathbf{w}`$의 크기는 $`(1 + 1)^2 = 4`$여서 삼각 부등식이 깨진다.

**직선 위의 최소 노름 점.** 직선 $`3x + 4y = 1`$ 위에서 노름이 가장 작은 점은 노름에 따라 다르다. 단위 공을 키워 가다가 직선에 처음 닿는 점이 답이다.

| 노름 | 최소 노름 점 | 최소 노름 |
|:-----|:-----|-----:|
| $`\ell^1`$ | $`(0, \; 1/4)`$ | $`1/4`$ |
| $`\ell^2`$ | $`(3/25, \; 4/25)`$ | $`1/5`$ |
| $`\ell^\infty`$ | $`(1/7, \; 1/7)`$ | $`1/7`$ |

*표 3. 직선 3x + 4y = 1 위의 세 노름의 최소 노름 점*

- $`\ell^2`$: 원점에서 직선에 내린 수선의 발이므로 법선 $`(3, 4)`$ 방향의 점 $`t(3, 4)`$이고, $`25t = 1`$에서 $`t = 1/25`$이다.
- $`\ell^\infty`$: 정사각형의 꼭짓점 $`(t, t)`$가 먼저 닿으므로 $`7t = 1`$이다.
- $`\ell^1`$: 마름모의 꼭짓점 $`(0, t)`$가 먼저 닿는다. $`\vert x\vert + \vert y\vert`$를 줄이려면 계수가 큰 $`y`$ 하나만 쓰는 것이 유리하기 때문이다.

> **핵심:** $`\ell^1`$ 최소화의 해는 대개 0인 성분이 많은 **희소(sparse)** 벡터이다. 마름모가 뾰족한 꼭짓점에서 먼저 제약에 닿기 때문이다. 반면 $`\ell^2`$ 해는 작은 성분이 고르게 퍼진다. 그래서 0이 아닌 성분의 개수를 직접 줄이기 어려울 때 $`\ell^1`$ 노름을 대신 최소화한다.

### 4.2 Lagrange 승수

제약 $`a_1x_1 + a_2x_2 = b`$ 아래에서 $`F(\mathbf{x}) = x_1^2 + x_2^2`$를 최소화하는 문제(4.1절의 $`\ell^2`$ 문제)를 미적분으로 풀어 본다. Lagrange의 방법은 제약식에 미지의 수 $`\lambda`$를 곱해 $`F`$에서 뺀 **Lagrangian**을 만든다.

```math
L(\mathbf{x}, \lambda) = x_1^2 + x_2^2 - \lambda(a_1x_1 + a_2x_2 - b)
```

> **용어 정의:** **Lagrange 승수(Lagrange multiplier).** 제약식마다 하나씩 도입하는 미지수 $`\lambda`$이다. Lagrangian의 모든 편도함수를 0으로 놓은 연립 방정식을 풀면 제약 아래의 최솟값 후보와 함께 $`\lambda`$의 값이 정해진다.

세 편도함수를 0으로 놓는다.

```math
\frac{\partial L}{\partial x_1} = 2x_1 - \lambda a_1 = 0, \qquad \frac{\partial L}{\partial x_2} = 2x_2 - \lambda a_2 = 0, \qquad \frac{\partial L}{\partial\lambda} = -(a_1x_1 + a_2x_2 - b) = 0
```

마지막 식은 제약 자체이다. 앞의 두 식에서 $`\mathbf{x} = \frac{\lambda}{2}(a_1, a_2)`$이고, 이것을 제약에 넣으면 $`\frac{\lambda}{2}(a_1^2 + a_2^2) = b`$이다. 따라서

```math
\lambda^* = \frac{2b}{a_1^2 + a_2^2}, \qquad \mathbf{x}^* = \frac{b}{a_1^2 + a_2^2}(a_1, a_2), \qquad F^* = \frac{b^2}{a_1^2 + a_2^2}
```

이다. $`(a_1, a_2) = (3, 4)`$, $`b = 1`$이면 $`\mathbf{x}^* = (3/25, 4/25)`$로 표 3의 $`\ell^2`$ 점과 같다.

**기하학적 의미.** 처음 두 식은 $`\nabla F = \lambda\,\nabla(a_1x_1 + a_2x_2)`$, 곧 최솟값 점에서 $`F`$의 기울기가 제약 직선의 법선 $`(a_1, a_2)`$와 평행하다는 뜻이다. 기울기에 직선 방향의 성분이 있으면 직선을 따라 움직여 $`F`$를 더 줄일 수 있기 때문이다. 그래서 최솟값 점에서 등위선(원)이 제약 직선에 접한다.

**승수의 의미.** $`F^* = b^2/(a_1^2 + a_2^2)`$를 $`b`$로 미분하면 $`2b/(a_1^2 + a_2^2) = \lambda^*`$이다. Lagrange 승수는 제약의 오른쪽 $`b`$를 조금 바꿀 때 최솟값이 변하는 비율이다.

### 4.3 등식 제약이 있는 이차 계획

이제 $`\mathbb{R}^n`$에서 $`m`$개의 등식 제약 아래 이차 함수를 최소화한다. $`S`$는 $`n \times n`$ 대칭 양정치 행렬이고, $`A`$는 랭크가 $`m`$인 $`m \times n`$ 행렬이다.

```math
\text{최소화 } F(\mathbf{x}) = \frac{1}{2}\mathbf{x}^T S\mathbf{x} \quad \text{제약 } A\mathbf{x} = \mathbf{b}
```

교재는 제약을 $`A^T\mathbf{x} = \mathbf{b}`$로 써서 $`A`$가 $`n \times m`$이므로, 아래 식에서 $`A`$와 $`A^T`$의 자리가 교재와 바뀐다. 이 절은 앞 장들처럼 $`A\mathbf{x} = \mathbf{b}`$로 쓴다.

제약마다 승수를 하나씩 두어 $`\boldsymbol{\lambda} \in \mathbb{R}^m`$이라 하면 Lagrangian은 $`L = \frac{1}{2}\mathbf{x}^T S\mathbf{x} - \boldsymbol{\lambda}^T(A\mathbf{x} - \mathbf{b})`$이다. 1.2절의 기울기 공식으로 편도함수를 0으로 놓으면

```math
S\mathbf{x} - A^T\boldsymbol{\lambda} = \mathbf{0}, \qquad A\mathbf{x} = \mathbf{b}
```

이다. 첫 식에서 $`\mathbf{x} = S^{-1}A^T\boldsymbol{\lambda}`$이고, 둘째 식에 넣으면 $`AS^{-1}A^T\boldsymbol{\lambda} = \mathbf{b}`$이다. $`S^{-1}`$도 양정치이고 $`A`$의 랭크가 $`m`$이어서 $`\mathbf{y} \neq \mathbf{0}`$이면 $`A^T\mathbf{y} \neq \mathbf{0}`$이므로, 6장 3.11절에 따라 $`AS^{-1}A^T`$는 양정치이고 가역이다. 따라서

```math
\boldsymbol{\lambda}^* = (AS^{-1}A^T)^{-1}\mathbf{b}, \qquad \mathbf{x}^* = S^{-1}A^T(AS^{-1}A^T)^{-1}\mathbf{b}, \qquad F^* = \frac{1}{2}\mathbf{b}^T(AS^{-1}A^T)^{-1}\mathbf{b}
```

이고, 4.2절처럼 $`\partial F^*/\partial\mathbf{b} = \boldsymbol{\lambda}^*`$이다.

**예제:** $`F = \frac{1}{2}(x_1^2 + 4x_2^2)`$를 $`2x_1 + x_2 = 5`$ 아래에서 최소화한다. $`S = \text{diag}(1, 4)`$, $`A = (2 \;\; 1)`$, $`\mathbf{b} = 5`$이다.

- $`AS^{-1}A^T = 2 \cdot 1 \cdot 2 + 1 \cdot \frac{1}{4} \cdot 1 = \frac{17}{4}`$이므로 $`\lambda^* = 5 \cdot \frac{4}{17} = \frac{20}{17}`$이다.
- $`\mathbf{x}^* = S^{-1}A^T\lambda^* = \frac{20}{17}(2, \; \frac{1}{4}) = (\frac{40}{17}, \; \frac{5}{17})`$이고, $`2 \cdot \frac{40}{17} + \frac{5}{17} = 5`$이다.
- $`F^* = \frac{1}{2} \cdot 5 \cdot \frac{20}{17} = \frac{50}{17}`$이다. $`F^* = 2b^2/17`$을 $`b`$로 미분하면 $`4b/17 = 20/17 = \lambda^*`$이다.

**안장점 행렬.** 두 식을 한 연립 방정식으로 쓰면(승수의 부호를 바꾸어 $`-\boldsymbol{\lambda}`$를 미지수로 두면) 다음 $`(n + m) \times (n + m)`$ 대칭 행렬이 나온다.

```math
K\begin{pmatrix} \mathbf{x} \\ -\boldsymbol{\lambda} \end{pmatrix} = \begin{pmatrix} S & A^T \\ A & 0 \end{pmatrix}\begin{pmatrix} \mathbf{x} \\ -\boldsymbol{\lambda} \end{pmatrix} = \begin{pmatrix} \mathbf{0} \\ \mathbf{b} \end{pmatrix}
```

$`K`$를 KKT 행렬(Karush-Kuhn-Tucker matrix)이라 한다. 블록 소거로 둘째 블록 행에서 첫째 블록 행의 $`AS^{-1}`$배를 빼면 오른쪽 아래 블록이 $`-AS^{-1}A^T`$(Schur 보수)가 된다. 따라서 $`K`$의 피벗은 $`S`$에서 나온 $`n`$개가 양수, $`-AS^{-1}A^T`$에서 나온 $`m`$개가 음수이다. 이 소거를 $`K = L\,\text{diag}(S, \, -AS^{-1}A^T)\,L^T`$($`L`$은 가역)로 쓰면 $`K`$는 블록 대각 행렬과 합동이므로, 6장 3.11절에 따라 고유값도 양수 $`n`$개와 음수 $`m`$개이다. 위 예제의 $`K = \begin{pmatrix} 1 & 0 & 2 \\ 0 & 4 & 1 \\ 2 & 1 & 0 \end{pmatrix}`$는 피벗이 $`1, 4, -17/4`$이고 고유값은 약 $`4.32, 2.35, -1.67`$이다. $`K`$는 양정치도 음정치도 아니며, $`(\mathbf{x}^*, \boldsymbol{\lambda}^*)`$는 Lagrangian의 최솟값이 아니라 안장점이다($`\mathbf{x}`$에 대해 볼록, $`\boldsymbol{\lambda}`$에 대해 선형).

**부등식 제약.** 제약이 $`\mathbf{a}_i^T\mathbf{x} \geq b_i`$처럼 부등식이면 이 절의 Lagrangian에서 승수는 $`\lambda_i \geq 0`$을 만족해야 한다. 최솟값 점에서 등호로 성립하는 제약(활성 제약)만 승수가 양수일 수 있고, 등호가 아닌 제약은 $`\lambda_i = 0`$이어서 없어도 답이 같다. 어느 제약이 활성인지 미리 모르는 것이 부등식 제약 문제를 어렵게 만든다.

### 4.4 최소 노름 해와 정칙화 최소제곱

**최소 노름 해.** 4.3절에서 $`S = I`$로 두면 "$`A\mathbf{x} = \mathbf{b}`$를 만족하는 해 가운데 길이가 가장 짧은 해"를 구하는 문제가 된다. 답은

```math
\mathbf{x}^* = A^T(AA^T)^{-1}\mathbf{b}
```

이고, 이것은 4장 5.3절의 우 역행렬 $`A^+ = A^T(AA^T)^{-1}`$을 곱한 $`A^+\mathbf{b}`$이다. 4장 1.7절과 5절에서 최소 길이 해가 행공간에 있다는 것을 기하학으로 보였다면, 여기서는 같은 답을 최적화로 얻었다. $`\mathbf{x}^* = A^T\boldsymbol{\lambda}^*`$는 $`A`$의 행들의 결합이므로 행공간에 있다.

**정칙화 최소제곱.** 최소제곱 오차에 해의 크기를 벌점으로 더한 함수를 최소화한다($`\alpha > 0`$).

```math
F(\mathbf{x}) = \Vert A\mathbf{x} - \mathbf{b}\Vert^2 + \alpha\Vert\mathbf{x}\Vert^2
```

1.2절에 따라 $`\nabla F = 2A^T(A\mathbf{x} - \mathbf{b}) + 2\alpha\mathbf{x}`$이므로 최솟값 점은 다음을 푼다.

```math
(A^T A + \alpha I)\,\mathbf{x}_\alpha = A^T\mathbf{b}
```

$`A^T A`$는 양반정치이므로 고유값이 $`\sigma_i^2 \geq 0`$이고, $`A^T A + \alpha I`$의 고유값은 $`\sigma_i^2 + \alpha > 0`$이다. 따라서 $`A`$의 열이 종속이어도 $`A^T A + \alpha I`$는 양정치이고 해 $`\mathbf{x}_\alpha`$는 하나뿐이다. 기계학습에서는 이것을 ridge 회귀(ridge regression)라 부르며, 해가 지나치게 커지는 과적합을 막는 데 쓴다.

**SVD로 본 해.** $`A = U\Sigma V^T`$(7장)를 넣으면 다음과 같다.

```math
\mathbf{x}_\alpha = \sum_{\sigma_i > 0}\frac{\sigma_i}{\sigma_i^2 + \alpha}(\mathbf{u}_i^T\mathbf{b})\,\mathbf{v}_i
```

정칙화는 각 특이값 방향의 계수 $`1/\sigma_i`$를 $`\sigma_i/(\sigma_i^2 + \alpha)`$로 바꾼다. $`\sigma_i`$가 $`\sqrt{\alpha}`$보다 훨씬 크면 거의 바뀌지 않고, 훨씬 작으면 크게 줄인다. 작은 특이값은 $`\mathbf{b}`$의 작은 오차를 $`1/\sigma_i`$배로 키우는 방향이므로, 정칙화는 그 방향을 억눌러 해를 안정시킨다. $`\alpha \to 0^+`$이면 $`\sigma_i/(\sigma_i^2 + \alpha) \to 1/\sigma_i`$이므로 $`\mathbf{x}_\alpha \to \sum(1/\sigma_i)(\mathbf{u}_i^T\mathbf{b})\mathbf{v}_i = A^+\mathbf{b}`$, 곧 유사 역행렬이 주는 최소 노름 최소제곱 해이다.

**예제:** 4장 3.9절의 $`A = \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}`$, $`\mathbf{b} = (1, 3)`$이면 $`A^T A = \begin{pmatrix} 2 & 2 \\ 2 & 2 \end{pmatrix}`$, $`A^T\mathbf{b} = (4, 4)`$이다. 대칭성에서 $`\mathbf{x}_\alpha = (t, t)`$로 두면 $`(4 + \alpha)t = 4`$이므로 $`\mathbf{x}_\alpha = \frac{4}{4 + \alpha}(1, 1)`$이다. $`\alpha = 1, 0.1, 0.001`$이면 $`t = 0.8, 0.9756, 0.99975`$이고, $`\alpha \to 0`$이면 4장 점검 문제 5의 $`A^+\mathbf{b} = (1, 1)`$에 다가간다. SVD로 보면 $`\sigma_1 = 2`$, $`\mathbf{u}_1 = \mathbf{v}_1 = (1, 1)/\sqrt{2}`$, $`\mathbf{u}_1^T\mathbf{b} = 4/\sqrt{2}`$이므로 $`\mathbf{x}_\alpha = \frac{2}{4 + \alpha}\cdot\frac{4}{\sqrt{2}}\cdot\frac{(1, 1)}{\sqrt{2}}`$로 같은 답이다.

---

<br>

## 개념 적용

**T/F 점검:**

| 문장 | 판단과 근거 |
|:-----|:-----|
| 모든 정사각 행렬 $`A`$에 대해 $`\nabla(\mathbf{x}^T A\mathbf{x}) = 2A\mathbf{x}`$이다. | **F.** 일반적으로 $`(A + A^T)\mathbf{x}`$이며, $`A`$가 대칭일 때만 $`2A\mathbf{x}`$이다(1.2절). |
| 임계점에서 Hessian 행렬이 부정치이면 그 점은 안장점이다. | **T.** 고유값이 양수인 방향으로는 올라가고 음수인 방향으로는 내려가기 때문이다(1.4절). |
| 이차 모델 함수에서 고정 보폭 경사 하강법은 $`\eta`$가 아무리 커도 수렴한다. | **F.** $`0 < \eta < 2/\lambda_{\max}`$일 때만 수렴한다(2.1절). |
| 역전파는 Jacobian 행렬의 곱을 출력 쪽부터 계산하므로 단계마다 벡터와 행렬의 곱만 한다. | **T.** 손실이 스칼라여서 맨 왼쪽 인수가 행벡터이기 때문이다(3.2절). |
| $`\alpha > 0`$이면 $`A`$의 열이 종속이어도 정칙화 최소제곱의 해는 하나뿐이다. | **T.** $`A^T A + \alpha I`$의 고유값이 $`\sigma_i^2 + \alpha > 0`$이어서 가역이기 때문이다(4.4절). |
| Lagrange 승수는 제약의 오른쪽 값이 바뀔 때 최솟값이 변하는 비율이다. | **T.** 4.2절과 4.3절에서 $`\partial F^*/\partial\mathbf{b} = \boldsymbol{\lambda}^*`$이다. |

---

<br>

## 요약

| 개념 | 핵심 요약 |
|:-----|:-----|
| 기울기 | 편도함수를 모은 열벡터 $`\nabla F`$로, $`F(\mathbf{x} + \Delta\mathbf{x}) \approx F(\mathbf{x}) + (\Delta\mathbf{x})^T\nabla F`$이고 $`-\nabla F`$가 가장 빨리 내려가는 방향이다. |
| 행렬 표기의 기울기 | $`\nabla(\mathbf{a}^T\mathbf{x}) = \mathbf{a}`$, $`\nabla(\mathbf{x}^T A\mathbf{x}) = (A + A^T)\mathbf{x}`$, $`\nabla\frac{1}{2}\Vert A\mathbf{x} - \mathbf{b}\Vert^2 = A^T(A\mathbf{x} - \mathbf{b})`$이다. |
| 이차 모델 함수 | $`F = \frac{1}{2}\mathbf{x}^T S\mathbf{x} - \mathbf{b}^T\mathbf{x}`$의 최솟값 점은 $`S\mathbf{x} = \mathbf{b}`$의 해이고 최솟값은 $`-\frac{1}{2}\mathbf{b}^T S^{-1}\mathbf{b}`$이다. |
| Jacobian 행렬 | $`J_{ij} = \partial f_i/\partial x_j`$인 $`m \times n`$ 행렬로, $`\mathbf{f}(\mathbf{x} + \Delta\mathbf{x}) \approx \mathbf{f}(\mathbf{x}) + J\Delta\mathbf{x}`$이다. |
| Hessian 행렬 | 2계 편도함수의 대칭 행렬로, 임계점에서 양정치이면 극소, 음정치이면 극대, 부정치이면 안장점이다. |
| 행렬 변수의 기울기 | Frobenius 내적으로 정의하며, $`\nabla(\mathbf{u}^T X\mathbf{v}) = \mathbf{u}\mathbf{v}^T`$, $`\nabla\log\det X = (X^{-1})^T`$이다. |
| 경사 하강법 | $`\mathbf{x}_{k+1} = \mathbf{x}_k - \eta\nabla F`$이고, 이차 모델에서 $`0 < \eta < 2/\lambda_{\max}`$일 때 수렴하며 최적 비율은 $`(\kappa - 1)/(\kappa + 1)`$이다. |
| 조건수와 지그재그 | 조건수 $`\kappa = \lambda_{\max}/\lambda_{\min}`$가 크면 등위선이 길쭉해 경로가 지그재그로 느리게 수렴한다. |
| 모멘텀 | 직전 방향을 $`\beta`$배 더해, 2.2절의 모델($`\kappa = 1/b`$)에서 $`F`$의 한 단계 감소율을 $`((1 - b)/(1 + b))^2`$에서 $`((1 - \sqrt{b})/(1 + \sqrt{b}))^2`$로 개선한다. |
| Newton 방법 | $`H\Delta\mathbf{x} = -\nabla F`$를 풀며, 이차 함수는 한 단계에 풀리고 해 근처에서 오차가 제곱되지만 큰 문제에는 비싸다. |
| 다변수 연쇄 법칙 | 합성 함수의 Jacobian 행렬은 Jacobian 행렬들의 곱 $`\frac{\partial\mathbf{h}}{\partial\mathbf{x}} = \frac{\partial\mathbf{f}}{\partial\mathbf{g}}\frac{\partial\mathbf{g}}{\partial\mathbf{x}}`$이다. |
| 역전파 | 출력 쪽부터 곱하는 역방향 모드로, 선형 계층에서 $`\partial\ell/\partial A = \mathbf{g}\mathbf{v}^T`$, $`\partial\ell/\partial\mathbf{v} = A^T\mathbf{g}`$를 계층마다 적용한다. |
| 확률적 경사 하강법 | 무작위로 고른 표본이나 미니 배치의 기울기로 갱신하며, 처음에 빠르고 끝에서 진동한다. |
| Kaczmarz 방법 | 한 행의 방정식이 나타내는 초평면 위로 사영하는 갱신으로, 최소제곱의 SGD에 해당한다. |
| 노름과 희소성 | 직선 위의 최소 노름 점은 $`\ell^1`$에서 희소하고 $`\ell^2`$에서 수선의 발이며 $`\ell^\infty`$에서 성분의 크기가 같다. |
| Lagrange 승수 | 최솟값 점에서 $`\nabla F`$가 제약의 법선과 평행하고, 승수는 $`\partial F^*/\partial b`$이다. |
| 등식 제약 이차 계획 | $`\mathbf{x}^* = S^{-1}A^T(AS^{-1}A^T)^{-1}\mathbf{b}`$이고, KKT 행렬은 양의 피벗 $`n`$개와 음의 피벗 $`m`$개를 가진 안장점 행렬이다. |
| 최소 노름 해 | $`S = I`$이면 $`\mathbf{x}^* = A^T(AA^T)^{-1}\mathbf{b} = A^+\mathbf{b}`$로, 행공간에 있는 가장 짧은 해이다. |
| 정칙화 최소제곱 | $`(A^T A + \alpha I)\mathbf{x} = A^T\mathbf{b}`$는 항상 해가 하나이고, $`\alpha \to 0^+`$이면 $`A^+\mathbf{b}`$로 다가간다. |

---

<br>

## 점검 문제

1. **이차 모델 함수:** $`S = \begin{pmatrix} 2 & 1 \\ 1 & 3 \end{pmatrix}`$, $`\mathbf{b} = (1, 2)`$일 때 $`F(\mathbf{x}) = \frac{1}{2}\mathbf{x}^T S\mathbf{x} - \mathbf{b}^T\mathbf{x}`$의 기울기, 최솟값 점, 최솟값을 구하라.

   <details>
   <summary>정답</summary>

   $`\nabla F = S\mathbf{x} - \mathbf{b} = (2x_1 + x_2 - 1, \; x_1 + 3x_2 - 2)`$이다. $`S`$는 $`D_1 = 2 > 0`$, $`D_2 = 5 > 0`$이므로 양정치이고, $`S^{-1} = \frac{1}{5}\begin{pmatrix} 3 & -1 \\ -1 & 2 \end{pmatrix}`$에서 $`\mathbf{x}^* = S^{-1}\mathbf{b} = \frac{1}{5}(3 - 2, \; -1 + 4) = (0.2, \; 0.6)`$이다. 최솟값은 $`-\frac{1}{2}\mathbf{b}^T\mathbf{x}^* = -\frac{1}{2}(0.2 + 1.2) = -0.7`$이다.

   </details>

2. **임계점의 판정:** $`F(x, y) = x^2 + 4xy + y^2`$의 임계점을 구하고 그 종류를 판정하라.

   <details>
   <summary>정답</summary>

   $`\nabla F = (2x + 4y, \; 4x + 2y)`$이고, 이것이 $`\mathbf{0}`$이 되는 점은 원점뿐이다(계수 행렬의 행렬식이 $`4 - 16 = -12 \neq 0`$). $`H = \begin{pmatrix} 2 & 4 \\ 4 & 2 \end{pmatrix}`$의 대각합은 4, 행렬식은 $`-12`$이므로 고유값은 $`6`$과 $`-2`$이다. 부호가 섞인 부정치 행렬이므로 원점은 안장점이다. 예를 들어 $`(1, 1)`$ 방향으로는 $`F = 6t^2`$으로 올라가고 $`(1, -1)`$ 방향으로는 $`F = -2t^2`$으로 내려간다.

   </details>

3. **연쇄 법칙:** $`A = \begin{pmatrix} 1 & 0 & 2 \\ 0 & 1 & 1 \end{pmatrix}`$, $`\mathbf{g}(\mathbf{x}) = A\mathbf{x}`$, $`f(\mathbf{g}) = \Vert\mathbf{g}\Vert^2`$일 때 $`h(\mathbf{x}) = f(\mathbf{g}(\mathbf{x}))`$의 기울기를 Jacobian 행렬의 곱으로 구하고, $`\mathbf{x} = (1, 1, 1)`$에서의 값을 쓰라.

   <details>
   <summary>정답</summary>

   $`\partial f/\partial\mathbf{g} = 2\mathbf{g}^T`$($`1 \times 2`$)이고 $`\partial\mathbf{g}/\partial\mathbf{x} = A`$($`2 \times 3`$)이므로 $`\partial h/\partial\mathbf{x} = 2\mathbf{g}^T A = 2\mathbf{x}^T A^T A`$이다. 기울기는 그 전치 $`\nabla h = 2A^T A\mathbf{x}`$이다. $`\mathbf{x} = (1, 1, 1)`$이면 $`\mathbf{g} = (3, 2)`$이고 $`\nabla h = 2A^T(3, 2) = 2(3, \; 2, \; 6 + 2) = (6, \; 4, \; 16)`$이다.

   </details>

4. **경사 하강법의 보폭:** $`F = \frac{1}{2}(10x^2 + y^2)`$에 고정 보폭 경사 하강법을 쓸 때 수렴하는 $`\eta`$의 범위, 가장 좋은 고정 보폭, 그때 한 단계마다 오차에 곱해지는 비율을 구하라.

   <details>
   <summary>정답</summary>

   $`S = \text{diag}(10, 1)`$이므로 $`\lambda_{\max} = 10`$, $`\lambda_{\min} = 1`$, $`\kappa = 10`$이다. 수렴 조건은 $`0 < \eta < 2/10 = 0.2`$이다. 가장 좋은 고정 보폭은 $`\eta = 2/(10 + 1) = 2/11`$이고, 비율은 $`(10 - 1)/(10 + 1) = 9/11 \approx 0.82`$이다. 이때 두 고유값 방향의 배율 $`1 - \eta\lambda`$는 $`1 - 20/11 = -9/11`$과 $`1 - 2/11 = 9/11`$로 크기가 같다.

   </details>

5. **Lagrange 승수:** $`x + 2y = 5`$ 위에서 $`x^2 + y^2`$을 최소화하는 점, 최솟값, Lagrange 승수를 구하고, 최솟값을 제약의 오른쪽 값으로 미분한 값이 승수와 같음을 확인하라.

   <details>
   <summary>정답</summary>

   4.2절의 공식에서 $`(a_1, a_2) = (1, 2)`$, $`a_1^2 + a_2^2 = 5`$이므로 $`\mathbf{x}^* = \frac{5}{5}(1, 2) = (1, 2)`$, $`F^* = 25/5 = 5`$, $`\lambda^* = 2 \cdot 5/5 = 2`$이다. $`F^* = b^2/5`$를 $`b`$로 미분하면 $`2b/5`$이고 $`b = 5`$에서 2이므로 $`\lambda^*`$와 같다. 기울기 $`\nabla F = (2, 4) = 2(1, 2)`$도 법선 $`(1, 2)`$의 $`\lambda^*`$배이다.

   </details>

6. **한 계층의 기울기:** $`\ell = \Vert W\mathbf{v} - \mathbf{w}\Vert^2`$, $`W = \begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}`$, $`\mathbf{v} = (1, 2)`$, $`\mathbf{w} = (0, 0)`$일 때 $`\partial\ell/\partial W`$와 $`\partial\ell/\partial\mathbf{v}`$를 구하라.

   <details>
   <summary>정답</summary>

   $`\mathbf{g} = \partial\ell/\partial(W\mathbf{v}) = 2(W\mathbf{v} - \mathbf{w}) = (2, 4)`$이다. 3.3절의 식에서 $`\partial\ell/\partial W = \mathbf{g}\mathbf{v}^T = \begin{pmatrix} 2 \\ 4 \end{pmatrix}(1 \;\; 2) = \begin{pmatrix} 2 & 4 \\ 4 & 8 \end{pmatrix}`$이고, $`\partial\ell/\partial\mathbf{v} = W^T\mathbf{g} = (2, 4)`$이다. 기울기 행렬은 랭크 1이다.

   </details>

7. **정칙화 최소제곱:** $`A = \begin{pmatrix} 1 \\ 1 \end{pmatrix}`$, $`\mathbf{b} = (1, 3)`$일 때 정칙화 최소제곱 해 $`x_\alpha`$를 $`\alpha`$의 식으로 구하고, $`\alpha \to 0`$의 극한이 최소제곱 해와 같음을 보여라.

   <details>
   <summary>정답</summary>

   $`A^T A = 2`$, $`A^T\mathbf{b} = 4`$이므로 $`(2 + \alpha)x_\alpha = 4`$, 곧 $`x_\alpha = 4/(2 + \alpha)`$이다. $`\alpha \to 0`$이면 $`x_\alpha \to 2`$이고, 이것은 정규 방정식 $`2\hat{x} = 4`$의 해, 곧 1과 3의 평균에 맞춘 최소제곱 해이다. $`\alpha > 0`$이면 해가 0 쪽으로 줄어든다.

   </details>

---

<br>

## 참고 문헌

1. P. Bright, A. Edelman, and S. G. Johnson, "Matrix calculus (for machine learning and beyond)," arXiv:2501.14787, 2025. [Online]. Available: https://arxiv.org/abs/2501.14787
2. T. Strohmer and R. Vershynin, "A randomized Kaczmarz algorithm with exponential convergence," arXiv:math/0702226, 2007. [Online]. Available: https://arxiv.org/abs/math/0702226
