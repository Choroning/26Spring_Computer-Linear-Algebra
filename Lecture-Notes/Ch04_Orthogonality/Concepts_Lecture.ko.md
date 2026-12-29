# 4장 — 직교성

[레포지토리 안내](../../README.ko.md) | [English](Concepts_Lecture.md) | [한국어](Concepts_Lecture.ko.md)

> **최종 수정일:** 2026-12-29
>
> Introduction to Linear Algebra, Strang, Ch 4

> **학습 목표:**
> 1. 벡터와 부분 공간의 직교성을 정의할 수 있다
> 2. 직선과 부분 공간으로의 사영을 계산할 수 있다
> 3. Gram-Schmidt 과정을 적용하여 정규직교 기저와 QR 분해를 구할 수 있다
> 4. 사영을 이용하여 최소제곱 문제를 풀 수 있다
> 5. 좌 역행렬, 우 역행렬, 유사 역행렬을 구할 수 있다

---

## 목차

- [1. 벡터와 부분 공간의 직교성 (4.1)](#1-벡터와-부분-공간의-직교성-41)
  - [1.1 직교 벡터](#11-직교-벡터)
  - [1.2 기본 부분 공간은 직교한다](#12-기본-부분-공간은-직교한다)
  - [1.3 사영 미리보기](#13-사영-미리보기)
  - [1.4 직교 부분 공간](#14-직교-부분-공간)
  - [1.5 직교 여공간과 차원](#15-직교-여공간과-차원)
  - [1.6 네 부분 공간의 큰 그림](#16-네-부분-공간의-큰-그림)
  - [1.7 최소 노름 해](#17-최소-노름-해)
  - [1.8 예제: 가역 부분 행렬](#18-예제-가역-부분-행렬)
  - [1.9 부분 공간의 기저 결합](#19-부분-공간의-기저-결합)
  - [1.10 R^n에서의 두 성질](#110-rn에서의-두-성질)
  - [1.11 n x n 행렬 A의 성질](#111-n-x-n-행렬-a의-성질)
  - [1.12 예제 3: 네 부분 공간](#112-예제-3-네-부분-공간)
- [2. 직선과 부분 공간으로의 사영 (4.2)](#2-직선과-부분-공간으로의-사영-42)
  - [2.1 핵심 사실 요약](#21-핵심-사실-요약)
  - [2.2 직선으로의 사영](#22-직선으로의-사영)
  - [2.3 사영 행렬 P (직선으로의 사영)](#23-사영-행렬-p-직선으로의-사영)
  - [2.4 R^3에서의 사영 예제](#24-r3에서의-사영-예제)
  - [2.5 부분 공간으로의 사영](#25-부분-공간으로의-사영)
  - [2.6 n = 2에서의 유도](#26-n--2에서의-유도)
  - [2.7 n차원 부분 공간으로의 확장](#27-n차원-부분-공간으로의-확장)
  - [2.8 예제 2: 부분 공간으로의 사영](#28-예제-2-부분-공간으로의-사영)
  - [2.9 A^T A는 A가 LI 열을 가질 때만 가역](#29-at-a는-a가-li-열을-가질-때만-가역)
  - [2.10 풀이 예제 (4.2A)](#210-풀이-예제-42a)
- [3. 최소제곱 근사 (4.3)](#3-최소제곱-근사-43)
  - [3.1 핵심 사실 요약](#31-핵심-사실-요약)
  - [3.2 과잉 결정 시스템](#32-과잉-결정-시스템)
  - [3.3 예제 1: 직선 적합](#33-예제-1-직선-적합)
  - [3.4 오차 최소화: 미적분 접근](#34-오차-최소화-미적분-접근)
  - [3.5 직선 적합의 일반 정규 방정식](#35-직선-적합의-일반-정규-방정식)
  - [3.6 오차 최소화: 세 가지 접근](#36-오차-최소화-세-가지-접근)
  - [3.7 최소제곱의 큰 그림](#37-최소제곱의-큰-그림)
  - [3.8 예제 2: 또 다른 직선 적합](#38-예제-2-또-다른-직선-적합)
  - [3.9 A에 종속 열이 있을 때의 최소제곱 해](#39-a에-종속-열이-있을-때의-최소제곱-해)
  - [3.10 포물선 적합](#310-포물선-적합)
  - [3.11 예제 3: 포물선 적합](#311-예제-3-포물선-적합)
- [4. 직교 기저와 Gram-Schmidt (4.4)](#4-직교-기저와-gram-schmidt-44)
  - [4.1 핵심 사실 요약](#41-핵심-사실-요약)
  - [4.2 목표: 직교 열](#42-목표-직교-열)
  - [4.3 정규직교 벡터와 행렬](#43-정규직교-벡터와-행렬)
  - [4.4 직교 행렬의 예](#44-직교-행렬의-예)
  - [4.5 정규직교 기저를 이용한 사영](#45-정규직교-기저를-이용한-사영)
  - [4.6 예제 4: 정사각 직교 행렬](#46-예제-4-정사각-직교-행렬)
  - [4.7 Gram-Schmidt 과정](#47-gram-schmidt-과정)
  - [4.8 Gram-Schmidt 예제](#48-gram-schmidt-예제)
  - [4.9 분해 A = QR](#49-분해-a--qr)
  - [4.10 응용: QR을 통한 최소제곱](#410-응용-qr을-통한-최소제곱)
- [5. 행렬의 유사 역행렬 (4.5)](#5-행렬의-유사-역행렬-45)
  - [5.1 양측 역행렬과 편측 역행렬](#51-양측-역행렬과-편측-역행렬)
  - [5.2 항등-유사 행렬의 세 경우](#52-항등-유사-행렬의-세-경우)
  - [5.3 좌 역행렬과 우 역행렬](#53-좌-역행렬과-우-역행렬)
  - [5.4 일반 m x n 행렬 A의 유사 역행렬 A^+](#54-일반-m-x-n-행렬-a의-유사-역행렬-a)
  - [5.5 A^+의 큰 그림](#55-a의-큰-그림)
  - [5.6 예제 1: A^+ 구하기](#56-예제-1-a-구하기)
  - [5.7 대각 행렬의 유사 역행렬](#57-대각-행렬의-유사-역행렬)
  - [5.8 분해를 통한 유사 역행렬](#58-분해를-통한-유사-역행렬)
  - [5.9 A의 중요한 작용: 행공간에서 열공간으로](#59-a의-중요한-작용-행공간에서-열공간으로)
  - [5.10 A = CR의 유사 역행렬 A^+ = R^+C^+](#510-a--cr의-유사-역행렬-a--rc)
  - [5.11 예제: 5x4 행렬의 유사 역행렬](#511-예제-5x4-행렬의-유사-역행렬)
- [요약](#요약)
- [점검 문제](#점검-문제)

---

<br>

## 1. 벡터와 부분 공간의 직교성 (4.1)

### 1.1 직교 벡터

직교 벡터는 다음을 만족한다:

```math
\mathbf{v}^T \mathbf{w} = 0
```

그리고 벡터 형태의 **피타고라스 정리(Pythagorean theorem)**:

```math
\|\mathbf{v}\|^2 + \|\mathbf{w}\|^2 = \|\mathbf{v} + \mathbf{w}\|^2
```

**증명:**

```math
\|\mathbf{v} + \mathbf{w}\|^2 = (\mathbf{v} + \mathbf{w}) \cdot (\mathbf{v} + \mathbf{w})
```

```math
= \mathbf{v} \cdot \mathbf{v} + \mathbf{v} \cdot \mathbf{w} + \mathbf{w} \cdot \mathbf{v} + \mathbf{w} \cdot \mathbf{w}
```

```math
= \|\mathbf{v}\|^2 + 2\mathbf{v} \cdot \mathbf{w} + \|\mathbf{w}\|^2
```

$`\mathbf{v}^T \mathbf{w} = 0`$일 때 교차항 $`2\mathbf{v} \cdot \mathbf{w} = 0`$이 되어 다음이 성립한다:

```math
\|\mathbf{v}\|^2 + \|\mathbf{w}\|^2 = \|\mathbf{v} + \mathbf{w}\|^2
```

이는 $`a^2 + b^2 = c^2`$와 동일한 관계이다.

**1장 복습:** 내적(dot product)은 $`\mathbf{v}`$와 $`\mathbf{w}`$ 사이의 각도와 연결된다:

```math
\mathbf{v}^T \mathbf{w} = \|\mathbf{v}\| \, \|\mathbf{w}\| \cos\theta
```

$`\theta = 90°`$일 때, $`\mathbf{v}^T \mathbf{w} = 0`$이다.

벡터 $`\mathbf{v}`$, $`\mathbf{w}`$, $`\mathbf{v} + \mathbf{w}`$는 직각삼각형을 이룬다. 피타고라스 정리에 의해:

```math
\|\mathbf{v}\|^2 + \|\mathbf{w}\|^2 = \|\mathbf{v} + \mathbf{w}\|^2
```

### 1.2 기본 부분 공간은 직교한다

**(1)** $`A`$의 영공간(nullspace) $`\mathcal{N}(A)`$는 행공간(row space) $`C(A^T)`$에 직교하는 모든 벡터를 포함한다.

```math
A\mathbf{x} = \mathbf{0}
```

```math
\begin{pmatrix} \text{--- } A\text{의 행}_1 \text{ ---} \\ \text{--- } A\text{의 행}_2 \text{ ---} \\ \vdots \\ \text{--- } A\text{의 행}_m \text{ ---} \end{pmatrix} \begin{pmatrix} \\ \mathbf{x} \\ {} \end{pmatrix} = \begin{pmatrix} 0 \\ 0 \\ \vdots \\ 0 \end{pmatrix}
```

$`\mathbf{x}`$는 $`A`$의 각 행에 직교한다. 모든 행은 $`\mathbf{x}`$와의 내적이 0이다.

**(2)** $`A^T`$의 영공간 $`\mathcal{N}(A^T)`$는 열공간(column space) $`C(A)`$에 직교하는 모든 벡터를 포함한다.

```math
A^T \mathbf{y} = \mathbf{0} \quad \Longleftrightarrow \quad \mathbf{y}^T A = \mathbf{0}
```

```math
\mathbf{y}^T \begin{pmatrix} | & | & & | \\ \mathbf{a}_1 & \mathbf{a}_2 & \cdots & \mathbf{a}_n \\ | & | & & | \end{pmatrix} = \mathbf{0}
```

$`\Rightarrow \mathbf{y}^T \mathbf{a}_1 = 0, \quad \mathbf{y}^T \mathbf{a}_2 = 0, \quad \ldots, \quad \mathbf{y}^T \mathbf{a}_n = 0`$

$`\Rightarrow \mathbf{y}^T (c_1 \mathbf{a}_1 + c_2 \mathbf{a}_2 + \cdots + c_n \mathbf{a}_n) = 0`$

$`\mathbf{y}`$는 $`A`$의 각 열에 직교한다.

### 1.3 사영 미리보기

$`\mathbf{b}`$가 $`A`$의 열공간 밖에 있을 때, 열공간 안에서 가장 가까운 점 $`\mathbf{p}`$를 찾는다.

```math
A\mathbf{x} \neq \mathbf{b}
```

오차(error) $`\mathbf{e}`$는 $`C(A)`$에 수직이다.

최소제곱 방정식 (least squares equation):

```math
A^T A \hat{\mathbf{x}} = A^T \mathbf{b}
```

은 가장 가까운 $`\mathbf{p} = A\hat{\mathbf{x}}`$를 만든다. $`A\mathbf{x} = \mathbf{b}`$가 풀 수 없을 때 **최적** 해 $`\hat{\mathbf{x}}`$를 제공한다:

```math
\min \|A\hat{\mathbf{x}} - \mathbf{b}\|^2
```

이것이 **최소제곱(least squares)** 이다. $`A^T A = I`$이면 문제가 쉬워진다. 그러한 행렬 $`A`$를 구성하는 방법은 4절(직교 기저와 Gram-Schmidt)에서 다룬다.

### 1.4 직교 부분 공간

> **용어 정의:** 부분 공간 $`V`$와 $`W`$가 다음을 만족할 때 두 부분 공간은 **직교(orthogonal)** 한다고 한다:
>
> ```math
> \mathbf{v}^T \mathbf{w} = 0 \quad \forall \, \mathbf{v} \in V, \, \mathbf{w} \in W
> ```

예를 들어 원점을 지나는 직선(1차원 부분 공간)과, 원점을 지나며 그 직선에 수직인 평면(2차원 부분 공간)을 생각한다. 직선 위의 모든 벡터는 평면 위의 모든 벡터에 수직이다.

**(3)** $`A`$의 행공간은 $`A`$의 영공간에 직교한다. $`A`$의 열공간은 $`A^T`$의 영공간(= $`A`$의 좌영 공간)에 직교한다.

**$`C(A^T) \perp \mathcal{N}(A)`$ 증명:**

$`A`$의 영공간에 있는 $`\mathbf{x}`$는 $`A`$의 행공간에 있는 $`A^T\mathbf{y}`$에 직교한다:

```math
\mathbf{x} \cdot (A^T \mathbf{y}) = (A^T \mathbf{y}) \cdot \mathbf{x} = (A^T \mathbf{y})^T \mathbf{x} = \mathbf{y}^T A \mathbf{x} = \mathbf{y}^T (A\mathbf{x}) = \mathbf{y}^T \mathbf{0} = 0
```

또한, $`A\mathbf{x} = \mathbf{0}`$으로부터:

```math
(\text{행}_1) \cdot \mathbf{x} = 0, \quad (\text{행}_2) \cdot \mathbf{x} = 0, \quad \ldots, \quad (\text{행}_m) \cdot \mathbf{x} = 0
```

```math
\Rightarrow [c_1(\text{행}_1) + c_2(\text{행}_2) + \cdots + c_m(\text{행}_m)] \cdot \mathbf{x} = 0
```

따라서 $`C(A^T)`$는 $`\mathcal{N}(A)`$에 수직이다.

**$`C(A) \perp \mathcal{N}(A^T)`$ 증명:**

마찬가지로, $`A^T`$의 영공간에 있는 $`\mathbf{y}`$는 $`A`$의 열공간에 있는 $`A\mathbf{x}`$에 직교한다:

```math
\mathbf{y} \cdot (A\mathbf{x}) = (A\mathbf{x}) \cdot \mathbf{y} = (A\mathbf{x})^T \mathbf{y} = \mathbf{x}^T A^T \mathbf{y} = \mathbf{x}^T (A^T \mathbf{y}) = \mathbf{x}^T \mathbf{0} = 0
```

### 1.5 직교 여공간과 차원

**(4)** 차원의 합:

```math
r + (n - r) = n \quad \text{그리고} \quad r + (m - r) = m
```

이 차원 관계를 이루는 두 쌍, 곧 행공간과 영공간, 열공간과 좌영 공간이 **직교 여공간(orthogonal complements)** 이다.

**예제 1:**

```math
A = \begin{pmatrix} 1 & -2 & 1 \\ 1 & 0 & -1 \end{pmatrix}
```

행 축소: $`R_2 - R_1`$, 그 다음 $`R_2/2`$, 그 다음 $`R_1 + 2R_2`$:

```math
R = \begin{pmatrix} 1 & 0 & -1 \\ 0 & 1 & -1 \end{pmatrix}
```

$`\text{rank}(A) = \text{rank}(R) = 2`$, $`n - r = 3 - 2 = 1`$ (자유 변수 1개).

```math
\mathcal{N}(A) = \left\lbrace c\begin{pmatrix} 1 \\ 1 \\ 1 \end{pmatrix} \right\rbrace, \quad C(A) = \mathbb{R}^2
```

$`A^T`$에 대해:

```math
A^T = \begin{pmatrix} 1 & 1 \\ -2 & 0 \\ 1 & -1 \end{pmatrix}
```

행 축소: $`R_2 + 2R_1`$, $`R_3 - R_1`$, 그 다음 $`R_3 + R_2`$, $`R_2/2`$, 그 다음 $`R_1 - R_2`$:

```math
R_0 = \begin{pmatrix} 1 & 0 \\ 0 & 1 \\ 0 & 0 \end{pmatrix}
```

$`\text{rank}(A^T) = \text{rank}(R_0) = 2`$, $`m - r = 2 - 2 = 0`$ (자유 변수 없음).

```math
\mathcal{N}(A^T) = \left\lbrace \begin{pmatrix} 0 \\ 0 \end{pmatrix} \right\rbrace, \quad C(A^T) \text{는 } \mathbb{R}^3\text{의 평면}
```

검증:

```math
\dim C(A^T) + \dim \mathcal{N}(A) = 2 + 1 = 3 = n
```

```math
\dim C(A) + \dim \mathcal{N}(A^T) = 2 + 0 = 2 = m
```

**중요한 제약:** $`V`$와 $`W`$가 $`\mathbb{R}^n`$의 직교 부분 공간이면:

```math
\dim V + \dim W \leq n
```

차원의 합이 전체 공간의 차원과 같은 두 직교 부분 공간은 특별한 이름을 갖는데, 이를 **직교 여공간(orthogonal complements)** 이라 한다. $`V`$의 직교 여공간 $`V^\perp`$는 $`V`$에 직교하는 모든 벡터를 포함한다.

**직교 여공간 쌍:**

| 쌍 | 차원 | 공간 |
|:-----|:-----------|:------|
| 행공간과 영공간 | $`r + (n-r) = n`$ | $`\mathbb{R}^n`$ |
| 열공간과 좌영 공간 | $`r + (m-r) = m`$ | $`\mathbb{R}^m`$ |

*표 1. 기본 부분 공간의 직교 여공간 쌍과 차원*

```math
\mathcal{N}(A) \text{는 } \mathbb{R}^n\text{에서 행공간 } C(A^T)\text{의 직교 여공간이다}
```

```math
\mathcal{N}(A^T) \text{는 } \mathbb{R}^m\text{에서 열공간 } C(A)\text{의 직교 여공간이다}
```

모든 $`\mathbf{x}`$는 행공간 성분 $`\mathbf{x}_r`$과 영공간 성분 $`\mathbf{x}_n`$으로 분리할 수 있다:

```math
\mathbb{R}^n \ni \mathbf{x} = \mathbf{x}_r + \mathbf{x}_n
```

```math
\mathbb{R}^m \ni \mathbf{y} = \mathbf{y}_{\text{col}} + \mathbf{y}_{\text{left null}}
```

### 1.6 네 부분 공간의 큰 그림

$`A`$를 $`\mathbf{x}`$에 곱하면:

```math
A\mathbf{x} = A(\mathbf{x}_r + \mathbf{x}_n) = A\mathbf{x}_r + A\mathbf{x}_n = \mathbf{b}
```

여기서 $`A\mathbf{x}_n = \mathbf{0}`$이므로 $`A\mathbf{x} = A\mathbf{x}_r`$이다.

- 행공간 성분은 $`A\mathbf{x}_r = \mathbf{b}`$로 보내지며, $`\mathbf{b}`$는 $`A`$의 열공간에 있다.
- 영공간 성분은 $`A\mathbf{x}_n = \mathbf{0}`$으로 보내진다.

$`A\mathbf{x} = \mathbf{b}`$의 완전해(complete solution)는:

```math
\mathbf{x} = \mathbf{x}_r + \mathbf{x}_n
```

여기서 $`\mathbf{x}_r`$은 **유일한** 행공간 성분이다.

```mermaid
flowchart LR
    subgraph Rn["ℝⁿ"]
        direction TB
        row["행공간 C(Aᵀ)<br>차원 r<br>x_r"]
        nul["영공간 N(A)<br>차원 n - r<br>x_n"]
    end
    subgraph Rm["ℝᵐ"]
        direction TB
        col["열공간 C(A)<br>차원 r<br>b = Ax_r"]
        lnul["좌영공간 N(Aᵀ)<br>차원 m - r"]
        zero(("0"))
    end
    row -- "Ax_r = b" --> col
    nul -- "Ax_n = 0" --> zero
```

*그림 1. 네 기본 부분 공간과 A에 의한 사상*

### 1.7 최소 노름 해

```math
\|\mathbf{x}\|^2 = \mathbf{x} \cdot \mathbf{x} = (\mathbf{x}_r + \mathbf{x}_n) \cdot (\mathbf{x}_r + \mathbf{x}_n)
```

```math
= \mathbf{x}_r \cdot \mathbf{x}_r + \mathbf{x}_r \cdot \mathbf{x}_n + \mathbf{x}_n \cdot \mathbf{x}_r + \mathbf{x}_n \cdot \mathbf{x}_n
```

```math
= \|\mathbf{x}_r\|^2 + \|\mathbf{x}_n\|^2
```

($`\mathbf{x}_r \perp \mathbf{x}_n`$이므로 교차항이 0이다.)

따라서 $`A\mathbf{x} = \mathbf{b}`$의 **최소 노름 해**는 $`\mathbf{x} = \mathbf{x}_r`$이고 $`\mathbf{x}_n = \mathbf{0}`$이다.

**유일성:** 모든 벡터 $`\mathbf{b} \in C(A)`$는 행공간의 정확히 **하나의** 벡터 $`\mathbf{x}_r`$에서 온다.

**증명:** $`A\mathbf{x}_r = A\mathbf{x}_r' = \mathbf{b}`$라 하자. 그러면 $`A\mathbf{x}_r - A\mathbf{x}_r' = A(\mathbf{x}_r - \mathbf{x}_r') = \mathbf{0}`$이므로 $`\mathbf{x}_r - \mathbf{x}_r' \in \mathcal{N}(A)`$이다. $`\mathbf{x}_r`$과 $`\mathbf{x}_r'`$ 모두 $`C(A^T)`$에서 오므로 $`\mathbf{x}_r - \mathbf{x}_r' \in C(A^T)`$이다. $`C(A^T)`$와 $`\mathcal{N}(A)`$는 직교하므로 두 공간에 모두 속하는 벡터 $`\mathbf{v}`$는 자기 자신과 직교하여 $`\mathbf{v}^T\mathbf{v} = \|\mathbf{v}\|^2 = 0`$, 곧 $`\mathbf{v} = \mathbf{0}`$이다. 두 공간의 공통 원소는 $`\mathbf{0}`$뿐이므로 $`\mathbf{x}_r - \mathbf{x}_r' = \mathbf{0}`$, 즉 $`\mathbf{x}_r = \mathbf{x}_r'`$이다. $`\square`$

### 1.8 예제: 가역 부분 행렬

**예제 2:** 랭크 $`r`$인 모든 행렬은 $`r \times r`$ 가역 부분 행렬을 갖는다.

```math
A = \begin{pmatrix} 1 & 2 & 3 & 4 & 5 \\ 1 & 2 & 4 & 5 & 6 \\ 1 & 2 & 4 & 5 & 6 \end{pmatrix}
```

행 축소: $`R_2 - R_1`$, $`R_3 - R_1`$:

```math
\begin{pmatrix} 1 & 2 & 3 & 4 & 5 \\ 0 & 0 & 1 & 1 & 1 \\ 0 & 0 & 1 & 1 & 1 \end{pmatrix}
```

$`R_3 - R_2`$:

```math
\begin{pmatrix} 1 & 2 & 3 & 4 & 5 \\ 0 & 0 & 1 & 1 & 1 \\ 0 & 0 & 0 & 0 & 0 \end{pmatrix}
```

$`R_1 - 3R_2`$:

```math
\begin{pmatrix} 1 & 2 & 0 & 1 & 2 \\ 0 & 0 & 1 & 1 & 1 \\ 0 & 0 & 0 & 0 & 0 \end{pmatrix}, \quad \text{rank}(A) = 2
```

$`A`$는 행 1, 2와 피벗 열 1, 3이 만나는 곳에 $`2 \times 2`$ 가역 부분 행렬 $`\begin{pmatrix} 1 & 3 \\ 1 & 4 \end{pmatrix}`$를 포함한다(행렬식 $`4 - 3 = 1 \neq 0`$).

### 1.9 부분 공간의 기저 결합

**기저(basis)** 는 공간을 생성하는 선형독립 벡터들을 포함한다.

$`\mathbb{R}^n`$의 **표준 기저(standard basis)** 는 $`\lbrace\mathbf{e}_1, \mathbf{e}_2, \ldots, \mathbf{e}_n\rbrace`$이며:

```math
\mathbb{R}^n \ni \mathbf{e}_i = \begin{pmatrix} 0 \\ \vdots \\ 0 \\ 1 \\ 0 \\ \vdots \\ 0 \end{pmatrix} \leftarrow i\text{번째 행}
```

이는 $`i`$번째 성분이 1이고 나머지가 0인 $`\mathbb{R}^n`$의 벡터이다. 즉 $`I \in \mathbb{R}^{n \times n}`$의 $`i`$번째 열이다.

$`\mathbb{R}^n`$의 차원은 $`n`$이다. $`\mathbb{R}^n`$의 기저 벡터 수가 $`n`$개이기 때문이며, 표준 기저 $`\lbrace\mathbf{e}_1, \mathbf{e}_2, \ldots, \mathbf{e}_n\rbrace`$이 그 예이다.

### 1.10 R^n에서의 두 성질

**i)** $`\lbrace\mathbf{u}_1, \mathbf{u}_2, \ldots, \mathbf{u}_n\rbrace`$이 선형독립(LI)이라고 가정하자. 그러면 $`\lbrace\mathbf{u}_1, \mathbf{u}_2, \ldots, \mathbf{u}_n\rbrace`$은 $`\mathbb{R}^n`$의 기저이다.

**ii)** $`\lbrace\mathbf{u}_1, \mathbf{u}_2, \ldots, \mathbf{u}_m\rbrace`$이 $`\mathbb{R}^n`$을 생성한다고 가정하자. 그러면 $`m \geq n`$. 만약 $`\lbrace\mathbf{u}_1, \mathbf{u}_2, \ldots, \mathbf{u}_n\rbrace`$이 $`\mathbb{R}^n`$을 생성하면, $`\lbrace\mathbf{u}_1, \mathbf{u}_2, \ldots, \mathbf{u}_n\rbrace`$은 LI이다.

```math
\lbrace\mathbf{u}_1, \mathbf{u}_2, \ldots, \mathbf{u}_n\rbrace \text{이 LI} \iff \lbrace\mathbf{u}_1, \mathbf{u}_2, \ldots, \mathbf{u}_n\rbrace \text{이 } \mathbb{R}^n\text{을 생성}
```

따라서 $`\lbrace\mathbf{u}_1, \mathbf{u}_2, \ldots, \mathbf{u}_n\rbrace`$은 $`\mathbb{R}^n`$의 기저이다.

**증명:**

**i)** $`\lbrace\mathbf{u}_1, \mathbf{u}_2, \ldots, \mathbf{u}_n\rbrace`$은 LI이다. 이 집합이 $`\mathbb{R}^n`$을 생성함을 보여야 한다.

$`A = (\mathbf{u}_1 \; \mathbf{u}_2 \; \cdots \; \mathbf{u}_n) \in \mathbb{R}^{n \times n}`$으로 둔다. 목표는 임의의 $`\mathbf{v} \in \mathbb{R}^n`$에 대해 $`A\mathbf{x} = \mathbf{v}`$를 만족하는 유일한 $`\mathbf{x}`$를 찾는 것이다. 정사각 행렬 $`A`$의 열이 LI이므로 $`A`$는 완전 랭크이고 역행렬이 존재한다: $`A^{-1}A\mathbf{x} = A^{-1}\mathbf{v}`$, 따라서 $`\mathbf{x} = A^{-1}\mathbf{v}`$이다. 그러므로 $`\mathbf{v} = A\mathbf{x}`$는 $`\mathbf{u}_i`$의 선형 결합이다.

**ii)** $`\lbrace\mathbf{u}_1, \mathbf{u}_2, \ldots, \mathbf{u}_m\rbrace`$이 $`\mathbb{R}^n`$을 생성하므로 임의의 $`\mathbf{v} \in \mathbb{R}^n`$은 $`\mathbf{v} = c_1\mathbf{u}_1 + c_2\mathbf{u}_2 + \cdots + c_m\mathbf{u}_m`$으로 쓸 수 있다. $`A = (\mathbf{u}_1 \; \mathbf{u}_2 \; \cdots \; \mathbf{u}_m)`$이라 하면 이는 $`n \times m`$ 행렬이다. $`A`$의 기약행사다리꼴은 $`r \leq m`$개의 독립 열벡터를 보여 주며, 이 열들(번호를 다시 매겨 $`\lbrace\mathbf{u}_1, \mathbf{u}_2, \ldots, \mathbf{u}_r\rbrace`$이라 한다)은 나머지 열을 모두 표현하므로 여전히 $`\mathbb{R}^n`$을 생성한다. $`m < n`$이라고 가정하면 $`r \leq m < n`$이고 $`\lbrace\mathbf{u}_1, \mathbf{u}_2, \ldots, \mathbf{u}_r\rbrace`$이 $`\mathbb{R}^n`$의 기저가 되는데, 이는 $`\dim \mathbb{R}^n = n`$에 모순이다. 따라서 $`m \geq n`$이다.

마지막으로 $`\lbrace\mathbf{u}_1, \mathbf{u}_2, \ldots, \mathbf{u}_n\rbrace`$이 LI가 아니라고 가정하자. 그러면 그중 독립인 $`r < n`$개의 벡터(번호를 다시 매겨 $`\lbrace\mathbf{u}_1, \mathbf{u}_2, \ldots, \mathbf{u}_r\rbrace`$)가 여전히 $`\mathbb{R}^n`$을 생성하여 기저가 되는데, 이는 $`\dim \mathbb{R}^n = n`$에 모순이다. 따라서 $`\lbrace\mathbf{u}_1, \mathbf{u}_2, \ldots, \mathbf{u}_n\rbrace`$은 LI이다. $`\square`$

### 1.11 n x n 행렬 A의 성질

**i)** $`A`$의 $`n`$개 열이 LI이면, $`\mathbb{R}^n`$을 생성한다.

**ii)** $`n`$개 열이 $`\mathbb{R}^n`$을 생성하면, LI이다 (위 증명 참고).

완전 랭크 정사각 행렬 $`A \in \mathbb{R}^{n \times n}`$에 대해:
- 모든 $`\mathbf{b}`$에 대해 $`A\mathbf{x} = \mathbf{b}`$는 풀 수 있다(존재성).
- 해 $`\mathbf{x} = A^{-1}\mathbf{b}`$는 유일하다(유일성).

**iii)** 완전 랭크 $`A, B \in \mathbb{R}^{n \times n}`$에 대해 $`AB = I`$이면, $`BA = I`$이다.

**증명:** $`AB = I`$이면 $`B(AB) = BI = B`$이다. 결합 법칙에 의해 $`(BA)B = B(AB) = B = IB`$이고, 분배 법칙에 의해 $`(BA - I)B = 0`$이다. $`B`$는 완전 랭크 정사각 행렬이므로 가역이며, 양변의 오른쪽에 $`B^{-1}`$을 곱하면 $`BA - I = 0`$, 곧 $`BA = I`$이다.

### 1.12 예제 3: 네 부분 공간

```math
A = \begin{pmatrix} 1 & 2 \\ 3 & 6 \end{pmatrix}
```

$`R_2 - 3R_1`$:

```math
\begin{pmatrix} 1 & 2 \\ 0 & 0 \end{pmatrix} = R_0, \quad \text{rank}(A) = \text{rank}(R_0) = 1 = r
```

$`n = 2`$, $`n - r = 2 - 1 = 1`$ (자유 변수 1개).

```math
C(A^T) = \text{span}\lbrace(1, 2)\rbrace, \quad C(A) = \text{span}\left\lbrace\begin{pmatrix} 1 \\ 3 \end{pmatrix}\right\rbrace
```

$`A\mathbf{x} = \mathbf{0}`$: $`x_2 = 1`$로 선택, $`x_1 + 2 = 0`$, $`x_1 = -2`$.

```math
\mathcal{N}(A) = \text{span}\left\lbrace\begin{pmatrix} -2 \\ 1 \end{pmatrix}\right\rbrace
```

$`A^T\mathbf{y} = \mathbf{0}`$: $`\begin{pmatrix} 1 & 3 \\ 2 & 6 \end{pmatrix}\begin{pmatrix} y_1 \\ y_2 \end{pmatrix} = \begin{pmatrix} 0 \\ 0 \end{pmatrix}`$. 축소 후: $`\begin{pmatrix} 1 & 3 \\ 0 & 0 \end{pmatrix}`$. $`y_2 = 1`$로 취하면, $`y_1 = -3`$.

```math
\mathcal{N}(A^T) = \text{span}\left\lbrace\begin{pmatrix} -3 \\ 1 \end{pmatrix}\right\rbrace
```

$`\mathbf{b} = \begin{pmatrix} 10 \\ 30 \end{pmatrix}`$라 하자. $`A\mathbf{x} = \mathbf{b}`$의 해 $`\mathbf{x}`$는:

```math
\mathbf{x} = \mathbf{x}_p + c\,\mathbf{x}_n
```

```math
\begin{pmatrix} 1 & 2 \\ 3 & 6 \end{pmatrix}\begin{pmatrix} x_1 \\ x_2 \end{pmatrix} = \begin{pmatrix} 10 \\ 30 \end{pmatrix}
```

$`x_2 = 0`$으로 취하면, $`x_1 = 10`$. 따라서 $`\mathbf{x}_p = \begin{pmatrix} 10 \\ 0 \end{pmatrix}`$.

```math
\mathbf{x} = \begin{pmatrix} 10 \\ 0 \end{pmatrix} + c\begin{pmatrix} -2 \\ 1 \end{pmatrix}
```

$`c = 1`$일 때: $`\begin{pmatrix} 1 & 2 \\ 3 & 6 \end{pmatrix}\begin{pmatrix} 8 \\ 1 \end{pmatrix} = \begin{pmatrix} 10 \\ 30 \end{pmatrix}`$.

> **참고:** $`\mathbf{x}_p`$는 $`\mathbf{x}_n`$에 직교하지 **않는다**: $`(10 \quad 0)\begin{pmatrix} -2 \\ 1 \end{pmatrix} = -20 \neq 0`$.

$`\mathbf{x}_p`$를 $`\mathbf{x}_r`$과 $`\mathbf{x}_n`$으로 더 분해할 수 있다:

```math
\begin{pmatrix} 10 \\ 0 \end{pmatrix} = \begin{pmatrix} 2 \\ 4 \end{pmatrix} - 4\begin{pmatrix} -2 \\ 1 \end{pmatrix}
```

여기서 $`\mathbf{x}_r = \begin{pmatrix} 2 \\ 4 \end{pmatrix}`$이고 영공간 성분은 $`-4\begin{pmatrix} -2 \\ 1 \end{pmatrix}`$이다.

그러면 $`\mathbf{x} = \mathbf{x}_r + (c - 4)\mathbf{x}_n = \mathbf{x}_r + c'\mathbf{x}_n`$.

검증: $`(2 \quad 4)\begin{pmatrix} -2 \\ 1 \end{pmatrix} = -4 + 4 = 0`$이므로 $`\mathbf{x}_r \perp \mathbf{x}_n`$.

---

<br>

## 2. 직선과 부분 공간으로의 사영 (4.2)

### 2.1 핵심 사실 요약

**(1)** $`\mathbf{a}`$를 지나는 직선 위로의 $`\mathbf{b}`$의 사영(projection)은 $`\mathbf{b}`$에 가장 가까운 점이다:

```math
\mathbf{p} = \mathbf{a}\frac{\mathbf{a}^T\mathbf{b}}{\mathbf{a}^T\mathbf{a}}
```

**(2)** 오차 $`\mathbf{e} = \mathbf{b} - \mathbf{p}`$는 $`\mathbf{a}`$에 수직이다. 직각삼각형 $`\mathbf{b}`$, $`\mathbf{p}`$, $`\mathbf{e}`$에 대해:

```math
\|\mathbf{p}\|^2 + \|\mathbf{e}\|^2 = \|\mathbf{b}\|^2
```

**(3)** 부분 공간 $`S`$로의 $`\mathbf{b}`$의 사영은 $`S`$에서 가장 가까운 벡터 $`\mathbf{p}`$이고, $`\mathbf{b} - \mathbf{p}`$는 $`S`$에 직교한다.

**(4)** $`A`$가 독립인 열을 가질 때 $`A^T A`$는 가역(invertible)이고 대칭이다: $`\mathcal{N}(A^T A) = \mathcal{N}(A)`$.

**(5)** 열공간 $`C(A)`$로의 $`\mathbf{b}`$의 사영:

```math
\mathbf{p} = A(A^T A)^{-1} A^T \mathbf{b}
```

**(6)** $`C(A)`$로의 사영 행렬:

```math
P = A(A^T A)^{-1} A^T
```

$`\mathbf{p} = P\mathbf{b}`$이고 $`P^2 = P = P^T`$이다.

### 2.2 직선으로의 사영

직선이 $`\mathbf{a}`$ 방향으로 원점을 지난다. $`\mathbf{b}`$를 직선 위로 사영한다. $`\mathbf{b}`$에서 $`\mathbf{p}`$까지의 직선은 벡터 $`\mathbf{a}`$에 수직이다:

```math
\mathbf{e} = \mathbf{b} - \mathbf{p} \perp \mathbf{a}
```

사영 $`\mathbf{p}`$는 $`\mathbf{a}`$의 배수이다: $`\mathbf{p} = \alpha \mathbf{a}`$.

**유도:**

```math
\mathbf{e} = \mathbf{b} - \mathbf{p} = \mathbf{b} - \alpha\mathbf{a}
```

```math
\mathbf{e} \cdot \mathbf{a} = (\mathbf{b} - \alpha\mathbf{a}) \cdot \mathbf{a} = \mathbf{b} \cdot \mathbf{a} - \alpha\,\mathbf{a} \cdot \mathbf{a} = \mathbf{a}^T\mathbf{b} - \alpha\,\mathbf{a}^T\mathbf{a} = 0
```

```math
\therefore \alpha = \frac{\mathbf{a}^T\mathbf{b}}{\mathbf{a}^T\mathbf{a}}
```

```math
\mathbf{p} = \alpha\mathbf{a} = \frac{\mathbf{a}^T\mathbf{b}}{\mathbf{a}^T\mathbf{a}}\,\mathbf{a}
```

**특수한 경우:**
- $`\mathbf{b} = \mathbf{a}`$이면 $`\alpha = 1`$이고 $`\mathbf{p} = \mathbf{a}`$이다.
- $`\mathbf{b} \perp \mathbf{a}`$(즉, $`\mathbf{a} \cdot \mathbf{b} = 0`$)이면 $`\alpha = 0`$이고 $`\mathbf{p} = \mathbf{0}`$이다.

**예제 1:** $`\mathbf{b} = \begin{pmatrix} 1 \\ 1 \\ 1 \end{pmatrix}`$을 $`\mathbf{a} = \begin{pmatrix} 1 \\ 2 \\ 2 \end{pmatrix}`$ 위로 사영하여 $`\mathbf{p} = \alpha\mathbf{a}`$를 구한다.

```math
\mathbf{a}^T\mathbf{a} = (1\;2\;2)\begin{pmatrix} 1 \\ 2 \\ 2 \end{pmatrix} = 1 + 4 + 4 = 9
```

```math
\mathbf{a}^T\mathbf{b} = (1\;2\;2)\begin{pmatrix} 1 \\ 1 \\ 1 \end{pmatrix} = 1 + 2 + 2 = 5
```

```math
\alpha = \frac{5}{9}
```

```math
\mathbf{p} = \frac{5}{9}\mathbf{a} = \begin{pmatrix} 5/9 \\ 10/9 \\ 10/9 \end{pmatrix}, \quad \mathbf{e} = \mathbf{b} - \mathbf{p} = \begin{pmatrix} 4/9 \\ -1/9 \\ -1/9 \end{pmatrix}
```

$`\mathbf{b}`$는 두 부분으로 분리된다: $`\mathbf{b} = \mathbf{p} + \mathbf{e}`$, 여기서 $`\mathbf{p} \perp \mathbf{e}`$이다. $`\mathbf{a}`$와 $`\mathbf{b}`$ 사이의 각을 $`\theta`$라 하면 다음이 성립한다:

```math
\|\mathbf{p}\| = \|\mathbf{b}\|\cos\theta, \quad \|\mathbf{e}\| = \|\mathbf{b}\|\sin\theta
```

### 2.3 사영 행렬 P (직선으로의 사영)

```math
\mathbf{p} = \alpha\mathbf{a} = \frac{\mathbf{a}^T\mathbf{b}}{\mathbf{a}^T\mathbf{a}}\,\mathbf{a} = \mathbf{a}\frac{\mathbf{a}^T\mathbf{b}}{\mathbf{a}^T\mathbf{a}} = \left(\frac{\mathbf{a}\mathbf{a}^T}{\mathbf{a}^T\mathbf{a}}\right)\mathbf{b}
```

```math
P = \frac{\mathbf{a}\mathbf{a}^T}{\mathbf{a}^T\mathbf{a}}
```

> **참고:** $`\mathbf{a}\mathbf{a}^T`$는 **랭크 1** 행렬이다(열 곱하기 행). $`P`$는 $`\mathbf{a}`$를 지나는 직선인 1차원 부분 공간으로 사영하며, 이 직선이 $`C(P)`$이다.

**예제:** $`\mathbf{a} = \begin{pmatrix} 1 \\ 2 \\ 2 \end{pmatrix}`$를 지나는 직선으로의 사영 행렬 $`P = \frac{\mathbf{a}\mathbf{a}^T}{\mathbf{a}^T\mathbf{a}}`$를 구하라.

```math
\mathbf{a}^T\mathbf{a} = 9
```

```math
\mathbf{a}\mathbf{a}^T = \begin{pmatrix} 1 \\ 2 \\ 2 \end{pmatrix}(1\;2\;2) = \begin{pmatrix} 1 & 2 & 2 \\ 2 & 4 & 4 \\ 2 & 4 & 4 \end{pmatrix}
```

```math
P = \frac{1}{9}\begin{pmatrix} 1 & 2 & 2 \\ 2 & 4 & 4 \\ 2 & 4 & 4 \end{pmatrix}
```

$`\mathbf{a} = \begin{pmatrix} 2 \\ 4 \\ 4 \end{pmatrix}`$이면? $`\mathbf{a}^T\mathbf{a} = 4(1\;2\;2)\begin{pmatrix} 1 \\ 2 \\ 2 \end{pmatrix} = 36`$이고, $`\mathbf{a}\mathbf{a}^T = 4\begin{pmatrix} 1 & 2 & 2 \\ 2 & 4 & 4 \\ 2 & 4 & 4 \end{pmatrix}`$. 따라서 $`P = \frac{1}{4 \cdot 9} \cdot 4\begin{pmatrix} 1 & 2 & 2 \\ 2 & 4 & 4 \\ 2 & 4 & 4 \end{pmatrix} = \frac{1}{9}\begin{pmatrix} 1 & 2 & 2 \\ 2 & 4 & 4 \\ 2 & 4 & 4 \end{pmatrix}`$. $`\mathbf{a}`$의 길이를 바꾸어도 $`P`$는 **동일하다**.

**$`P^2 = P`$ 검증:**

```math
P^2 = \frac{1}{9}\begin{pmatrix} 1 & 2 & 2 \\ 2 & 4 & 4 \\ 2 & 4 & 4 \end{pmatrix}\frac{1}{9}\begin{pmatrix} 1 & 2 & 2 \\ 2 & 4 & 4 \\ 2 & 4 & 4 \end{pmatrix} = \frac{1}{81}\begin{pmatrix} 9 & 18 & 18 \\ 18 & 36 & 36 \\ 18 & 36 & 36 \end{pmatrix} = \frac{1}{9}\begin{pmatrix} 1 & 2 & 2 \\ 2 & 4 & 4 \\ 2 & 4 & 4 \end{pmatrix} = P
```

**대각합(trace):** $`\text{diag}(P) \cdot \begin{pmatrix} 1 \\ 1 \\ 1 \end{pmatrix} = \frac{1}{9}(1\;4\;4)\begin{pmatrix} 1 \\ 1 \\ 1 \end{pmatrix} = \frac{1}{9} \cdot 9 = 1`$.

**여사영 (complementary projection):** $`P`$가 한 부분 공간으로 사영하면, $`I - P`$는 수직 부분 공간(직교 여공간)으로 사영한다. $`I - P`$는 $`\mathbf{a}`$에 수직인 평면으로 사영한다.

### 2.4 R^3에서의 사영 예제

$`\mathbf{b} = \begin{pmatrix} 2 \\ 3 \\ 4 \end{pmatrix} \in \mathbb{R}^3`$을 생각한다.

- $`\mathbf{p}_1 = P_1\mathbf{b} = \begin{pmatrix} 0 \\ 0 \\ 4 \end{pmatrix}`$는 $`\mathbf{b}`$의 $`z`$축으로의 사영이다.
- $`\mathbf{p}_2 = P_2\mathbf{b} = \begin{pmatrix} 2 \\ 3 \\ 0 \end{pmatrix}`$는 $`\mathbf{b}`$의 $`xy`$평면으로의 사영이다.

```math
P_1 = \begin{pmatrix} 0 & 0 & 0 \\ 0 & 0 & 0 \\ 0 & 0 & 1 \end{pmatrix}, \quad P_2 = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \\ 0 & 0 & 0 \end{pmatrix}
```

**관찰 사항:**
- $`P_1 + P_2 = I_{3 \times 3}`$이다.
- $`P_1 P_2 = \begin{pmatrix} 0 & 0 & 0 \\ 0 & 0 & 0 \\ 0 & 0 & 0 \end{pmatrix}`$, 곧 영 행렬이다.
- $`P_1`$과 $`P_2`$가 사영하는 $`z`$축과 $`xy`$평면은 서로 직교하는 부분 공간이다.
- 직선과 평면은 $`\dim(\text{직선}) + \dim(\text{평면}) = 1 + 2 = 3`$이므로 직교 여공간이다.
- 모든 벡터 $`\mathbf{b}`$는 두 부분 공간에서의 부분의 합이다:

```math
\begin{pmatrix} x \\ y \\ z \end{pmatrix} = \begin{pmatrix} x \\ y \\ 0 \end{pmatrix} + \begin{pmatrix} 0 \\ 0 \\ z \end{pmatrix} = \mathbf{p}_2 + \mathbf{p}_1
```

### 2.5 부분 공간으로의 사영

$`\mathbb{R}^m`$의 모든 부분 공간은 자체의 $`m \times m`$ 사영 행렬 $`P`$를 갖는다. 사영 행렬 $`P`$는 해당 부분을 만든다: $`\mathbf{p} = P\mathbf{b}`$.

부분 공간은 기저 벡터를 열로 갖는 행렬의 열공간으로 나타낼 수 있다. 예를 들어:

```math
A_1 = \begin{pmatrix} 0 \\ 0 \\ 1 \end{pmatrix}, \quad A_2 = \begin{pmatrix} 1 & 0 \\ 0 & 1 \\ 0 & 0 \end{pmatrix}, \quad A_3 = \begin{pmatrix} 2 & 3 \\ 2 & 3 \\ 0 & 0 \end{pmatrix}
```

$`C(A_1)`$은 $`z`$축이고 $`C(A_2)`$는 $`xy`$평면이다. $`A_3`$의 두 열 $`(2, 2, 0)`$과 $`(3, 3, 0)`$은 모두 $`(1, 1, 0)`$의 배수이므로 종속이고 기저가 아니다. 따라서 $`C(A_3)`$는 $`xy`$평면 전체가 아니라 그 안의 직선 $`\text{span}\lbrace(1, 1, 0)\rbrace`$이다.

LI인 $`n`$개의 벡터 $`\mathbf{a}_1, \mathbf{a}_2, \mathbf{a}_3, \ldots, \mathbf{a}_n \in \mathbb{R}^m`$으로 시작한다. 다음 결합을 찾는다:

```math
\mathbf{p} = \alpha_1\mathbf{a}_1 + \alpha_2\mathbf{a}_2 + \cdots + \alpha_n\mathbf{a}_n
```

이것이 주어진 벡터 $`\mathbf{b}`$에 가장 가깝도록 한다. 각 $`\mathbf{b} \in \mathbb{R}^m`$을 $`\mathbf{a}`$들이 생성하는 $`n`$차원 부분 공간으로 사영하는 것이다:

```math
A = (\mathbf{a}_1 \; \mathbf{a}_2 \; \cdots \; \mathbf{a}_n)
```

$`C(A)`$는 $`\mathbb{R}^m`$의 부분 공간이다. $`A\mathbf{x} = x_1\mathbf{a}_1 + x_2\mathbf{a}_2 + \cdots + x_n\mathbf{a}_n \in C(A)`$.

$`\mathbf{b}`$에 가장 가까운 특정 결합 $`\mathbf{p} = A\hat{\boldsymbol{\alpha}}`$를 찾는다. $`\hat{\boldsymbol{\alpha}}`$는 그 결합의 계수 벡터이고, $`\mathbf{p} = A\hat{\boldsymbol{\alpha}}`$가 $`C(A)`$에서의 최적 벡터이다.

$`n = 1`$일 때: $`\alpha = \frac{\mathbf{a}^T\mathbf{b}}{\mathbf{a}^T\mathbf{a}}`$.

$`n > 1`$일 때: $`\hat{\boldsymbol{\alpha}} = \begin{pmatrix} \alpha_1 \\ \alpha_2 \\ \vdots \\ \alpha_n \end{pmatrix}`$를 구해야 한다.

### 2.6 n = 2에서의 유도

$`n = 2`$, $`A = (\mathbf{a}_1 \; \mathbf{a}_2)`$로 하자.

부분 공간 $`S`$는 $`\mathbf{a}_1, \mathbf{a}_2`$로 생성된다:

```math
\mathbf{p} = \alpha_1\mathbf{a}_1 + \alpha_2\mathbf{a}_2 = A\hat{\boldsymbol{\alpha}} \in C(A)
```

오차 벡터 $`\mathbf{e} = \mathbf{b} - \mathbf{p}`$는 부분 공간 $`S`$에 수직이다:

```math
\mathbf{a}_1 \cdot \mathbf{e} = 0, \quad \mathbf{a}_2 \cdot \mathbf{e} = 0
```

```math
\mathbf{a}_1^T(\mathbf{b} - A\hat{\boldsymbol{\alpha}}) = 0, \quad \mathbf{a}_2^T(\mathbf{b} - A\hat{\boldsymbol{\alpha}}) = 0
```

```math
\begin{pmatrix} \text{---} \; \mathbf{a}_1^T \; \text{---} \\ \text{---} \; \mathbf{a}_2^T \; \text{---} \end{pmatrix}(\mathbf{b} - A\hat{\boldsymbol{\alpha}}) = \begin{pmatrix} 0 \\ 0 \end{pmatrix}
```

```math
A^T(\mathbf{b} - A\hat{\boldsymbol{\alpha}}) = \mathbf{0}
```

```math
A^T\mathbf{b} = A^T A\hat{\boldsymbol{\alpha}}
```

$`A^T A`$가 가역이면:

```math
\hat{\boldsymbol{\alpha}} = (A^T A)^{-1} A^T \mathbf{b}
```

($`n = 1`$일 때: $`\alpha = (\mathbf{a}^T\mathbf{a})^{-1}\mathbf{a}^T\mathbf{b}`$.)

```math
\mathbf{p} = A\hat{\boldsymbol{\alpha}} = A(A^T A)^{-1} A^T \mathbf{b}
```

```math
P = A(A^T A)^{-1} A^T
```

### 2.7 n차원 부분 공간으로의 확장

$`n`$차원 부분 공간으로 쉽게 확장할 수 있으며, $`n`$개의 방정식을 갖는다:

```math
\mathbf{a}_1^T(\mathbf{b} - A\hat{\boldsymbol{\alpha}}) = 0, \quad \mathbf{a}_2^T(\mathbf{b} - A\hat{\boldsymbol{\alpha}}) = 0, \quad \ldots, \quad \mathbf{a}_n^T(\mathbf{b} - A\hat{\boldsymbol{\alpha}}) = 0
```

```math
A^T(\mathbf{b} - A\hat{\boldsymbol{\alpha}}) = \mathbf{0}
```

**비고:**
- $`\mathbf{e} = \mathbf{b} - A\hat{\boldsymbol{\alpha}}`$는 $`\mathcal{N}(A^T)`$에 있으며, 이는 $`C(A)`$에 수직이다.
- $`A`$의 좌영 공간(left nullspace)이 오차 벡터를 포함한다.
- $`\mathbf{b}`$는 사영 $`\mathbf{p}`$와 오차 $`\mathbf{e}`$로 분리된다.

### 2.8 예제 2: 부분 공간으로의 사영

```math
A = \begin{pmatrix} 1 & 0 \\ 1 & 1 \\ 1 & 2 \end{pmatrix}, \quad \mathbf{b} = \begin{pmatrix} 6 \\ 0 \\ 0 \end{pmatrix}
```

$`\hat{\boldsymbol{\alpha}}`$, $`\mathbf{p}`$, $`P`$를 구하라.

```math
A^T A = \begin{pmatrix} 1 & 1 & 1 \\ 0 & 1 & 2 \end{pmatrix}\begin{pmatrix} 1 & 0 \\ 1 & 1 \\ 1 & 2 \end{pmatrix} = \begin{pmatrix} 3 & 3 \\ 3 & 5 \end{pmatrix}
```

```math
A^T\mathbf{b} = \begin{pmatrix} 1 & 1 & 1 \\ 0 & 1 & 2 \end{pmatrix}\begin{pmatrix} 6 \\ 0 \\ 0 \end{pmatrix} = \begin{pmatrix} 6 \\ 0 \end{pmatrix}
```

```math
\hat{\boldsymbol{\alpha}} = (A^T A)^{-1} A^T\mathbf{b} = \frac{1}{15 - 9}\begin{pmatrix} 5 & -3 \\ -3 & 3 \end{pmatrix}\begin{pmatrix} 6 \\ 0 \end{pmatrix} = \begin{pmatrix} 5 & -3 \\ -3 & 3 \end{pmatrix}\begin{pmatrix} 1 \\ 0 \end{pmatrix} = \begin{pmatrix} 5 \\ -3 \end{pmatrix}
```

```math
\mathbf{p} = A\hat{\boldsymbol{\alpha}} = \begin{pmatrix} 1 & 0 \\ 1 & 1 \\ 1 & 2 \end{pmatrix}\begin{pmatrix} 5 \\ -3 \end{pmatrix} = 5\begin{pmatrix} 1 \\ 1 \\ 1 \end{pmatrix} - 3\begin{pmatrix} 0 \\ 1 \\ 2 \end{pmatrix} = \begin{pmatrix} 5 \\ 2 \\ -1 \end{pmatrix}
```

```math
P = A(A^T A)^{-1} A^T = \begin{pmatrix} 1 & 0 \\ 1 & 1 \\ 1 & 2 \end{pmatrix}\frac{1}{6}\begin{pmatrix} 5 & -3 \\ -3 & 3 \end{pmatrix}\begin{pmatrix} 1 & 1 & 1 \\ 0 & 1 & 2 \end{pmatrix} = \frac{1}{6}\begin{pmatrix} 5 & 2 & -1 \\ 2 & 2 & 2 \\ -1 & 2 & 5 \end{pmatrix}
```

### 2.9 A^T A는 A가 LI 열을 가질 때만 가역

> **주의:** $`(A^T A)^{-1} \neq A^{-1}(A^T)^{-1}`$이다. $`A`$가 정사각이 아니면 $`A^{-1}`$이 존재하지 않기 때문이다.

**정리:** $`A^T A`$가 가역일 필요충분조건은 $`A`$가 선형독립인 열을 갖는 것이다.

**증명:**

$`A \in \mathbb{R}^{m \times n}`$이라 하자.

($`\mathcal{N}(A) \subseteq \mathcal{N}(A^T A)`$) $`A\mathbf{x} = \mathbf{0}`$이면 $`\mathbf{x} \in \mathcal{N}(A)`$이다. $`A^T`$를 곱하면 $`A^T A\mathbf{x} = \mathbf{0}`$이고, 이는 $`\mathbf{x} \in \mathcal{N}(A^T A)`$를 의미한다. 즉, $`\mathcal{N}(A) \ni \mathbf{x} \longrightarrow \mathbf{x} \in \mathcal{N}(A^T A)`$.

($`\mathcal{N}(A^T A) \subseteq \mathcal{N}(A)`$) $`A^T A\mathbf{x} = \mathbf{0}`$에서 $`\mathbf{x}^T`$를 곱하면:

```math
\mathbf{x}^T(A^T A\mathbf{x}) = \mathbf{x}^T\mathbf{0}
```

```math
(\mathbf{x}^T A^T)(A\mathbf{x}) = 0
```

```math
(A\mathbf{x})^T(A\mathbf{x}) = 0 \iff \|A\mathbf{x}\|^2 = 0
```

```math
\therefore A\mathbf{x} = \mathbf{0} \longrightarrow \mathbf{x} \in \mathcal{N}(A)
```

따라서 $`\mathcal{N}(A) = \mathcal{N}(A^T A)`$이고, $`\mathcal{N}(A) = \lbrace\mathbf{0}\rbrace \iff \mathcal{N}(A^T A) = \lbrace\mathbf{0}\rbrace`$이다.

$`\mathcal{N}(A) = \lbrace\mathbf{0}\rbrace`$은 $`A`$의 열이 선형독립이라는 뜻이고, 정사각 행렬 $`A^T A`$에 대해 $`\mathcal{N}(A^T A) = \lbrace\mathbf{0}\rbrace`$은 $`A^T A`$가 가역이라는 뜻이다. 따라서 $`A`$의 열이 선형독립 $`\iff`$ $`A^T A`$가 가역이다. $`\square`$

**크기 고려:** $`A \in \mathbb{R}^{m \times n}`$, $`A^T \in \mathbb{R}^{n \times m}`$, $`A^T A \in \mathbb{R}^{n \times n}`$.

$`A^T A`$는 $`(A^T A)^T = A^T A`$이므로 항상 **대칭(symmetric)** 이다.

**반례:** $`A = \begin{pmatrix} 1 & 2 \\ 1 & 2 \\ 0 & 0 \end{pmatrix}`$는 종속인 열을 갖는다.

```math
A^T A = \begin{pmatrix} 1 & 1 & 0 \\ 2 & 2 & 0 \end{pmatrix}\begin{pmatrix} 1 & 2 \\ 1 & 2 \\ 0 & 0 \end{pmatrix} = \begin{pmatrix} 2 & 4 \\ 4 & 8 \end{pmatrix}
```

$`\det(A^T A) = 2 \cdot 8 - 4 \cdot 4 = 0`$. $`A^T A`$는 가역이 **아니며**, $`A^T A`$는 특이(singular)행렬이다.

### 2.10 풀이 예제 (4.2A)

**문제:** 벡터 $`\mathbf{b} = (3, 4, 4)`$를 $`\mathbf{a} = (2, 2, 1)`$을 지나는 직선 위로, 그 다음 $`\mathbf{a}^* = (1, 0, 0)`$도 포함하는 평면 위로 사영하라. 첫 번째 오차 벡터 $`\mathbf{b} - \mathbf{p}`$가 $`\mathbf{a}`$에 수직인지, 두 번째 오차 벡터 $`\mathbf{e}^* = \mathbf{b} - \mathbf{p}^*`$가 $`\mathbf{a}`$와 $`\mathbf{a}^*`$에도 수직인지 확인하라. $`\mathbf{a}`$와 $`\mathbf{a}^*`$의 평면으로의 $`3 \times 3`$ 사영 행렬 $`P`$를 구하라. 평면으로의 사영이 $`\mathbf{p} = 0`$인 벡터를 찾아라. $`P^2 = P = P^T`$에 주목하라.

**풀이:**

**직선으로의 사영:**

```math
\mathbf{p} = \frac{\mathbf{a}^T\mathbf{b}}{\mathbf{a}^T\mathbf{a}}\mathbf{a} = \frac{18}{9}(2, 2, 1) = (4, 4, 2) = 2\mathbf{a}
```

오차 벡터 $`\mathbf{e} = \mathbf{b} - \mathbf{p} = (-1, 0, 2)`$는 $`\mathbf{a} = (2, 2, 1)`$에 수직이다. 확인: $`\mathbf{e}^T\mathbf{a} = -2 + 0 + 2 = 0`$. 따라서 $`\mathbf{p}`$가 맞다.

**평면으로의 사영:** $`\mathbf{a} = (2, 2, 1)`$과 $`\mathbf{a}^* = (1, 0, 0)`$의 평면은 $`A = [\mathbf{a} \;\; \mathbf{a}^*]`$의 열공간이다:

```math
A = \begin{pmatrix} 2 & 1 \\ 2 & 0 \\ 1 & 0 \end{pmatrix}, \quad A^T A = \begin{pmatrix} 9 & 2 \\ 2 & 1 \end{pmatrix}, \quad (A^T A)^{-1} = \frac{1}{5}\begin{pmatrix} 1 & -2 \\ -2 & 9 \end{pmatrix}
```

```math
P = A(A^T A)^{-1}A^T = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 0.8 & 0.4 \\ 0 & 0.4 & 0.2 \end{pmatrix}
```

이제 $`\mathbf{p}^* = P\mathbf{b} = (3, 4.8, 2.4)`$. 오차 $`\mathbf{e}^* = \mathbf{b} - \mathbf{p}^* = (0, -0.8, 1.6)`$은 $`\mathbf{a}`$와 $`\mathbf{a}^*`$에 수직이다.

**검증:**

```math
(\mathbf{e}^*)^T\mathbf{a} = \begin{pmatrix} 0 \\ -0.8 \\ 1.6 \end{pmatrix}^T\begin{pmatrix} 2 \\ 2 \\ 1 \end{pmatrix} = -1.6 + 1.6 = 0
```

```math
(\mathbf{e}^*)^T\mathbf{a}^* = \begin{pmatrix} 0 \\ -0.8 \\ 1.6 \end{pmatrix}^T\begin{pmatrix} 1 \\ 0 \\ 0 \end{pmatrix} = 0 + 0 + 0 = 0
```

$`A^T\mathbf{e}^* = \mathbf{0}`$이므로, $`A(A^T A)^{-1}A^T\mathbf{e}^* = \mathbf{0}`$, 즉 $`P\mathbf{e}^* = \mathbf{0}`$이고, $`\mathbf{e}^* \in \mathcal{N}(P)`$이다. 따라서 평면으로의 사영이 $`\mathbf{0}`$인 벡터로 $`\mathbf{e}^* = (0, -0.8, 1.6)`$과 그 배수를 들 수 있다.

---

<br>

## 3. 최소제곱 근사 (4.3)

### 3.1 핵심 사실 요약

**(1)** $`A^T A\hat{\boldsymbol{\alpha}} = A^T\mathbf{b}`$를 풀면 $`\mathbf{b}`$의 $`A`$의 열공간으로의 사영 $`\mathbf{p} = A\hat{\boldsymbol{\alpha}}`$를 얻는다.

**(2)** $`A\mathbf{x} = \mathbf{b}`$에 해가 없을 때, $`\hat{\boldsymbol{\alpha}}`$는 **최소제곱 해(least squares solution)** 이다: $`\|A\hat{\boldsymbol{\alpha}} - \mathbf{b}\|^2 = \text{최솟값}`$.

**(3)** $`E = \|A\hat{\boldsymbol{\alpha}} - \mathbf{b}\|^2`$의 편미분을 0으로 놓으면 ($`\frac{\partial E}{\partial \alpha_i} = 0`$) 역시 $`A^T A\hat{\boldsymbol{\alpha}} = A^T\mathbf{b}`$를 만든다.

**(4)** 점 $`(t_1, b_1), (t_2, b_2), \ldots, (t_m, b_m)`$을 직선으로 적합할 때, $`A`$는 열 $`(1, 1, \ldots, 1)`$과 $`(t_1, t_2, \ldots, t_m)`$을 갖는다.

**(5)** 이 경우 $`A^T A`$는 $`2 \times 2`$ 행렬 $`\begin{pmatrix} m & \sum t_i \\ \sum t_i & \sum t_i^2 \end{pmatrix}`$이고 $`A^T\mathbf{b}`$는 $`\begin{pmatrix} \sum b_i \\ \sum t_i b_i \end{pmatrix}`$이다.

### 3.2 과잉 결정 시스템

$`A\mathbf{x} = \mathbf{b}`$에 해가 없는 경우가 자주 발생한다. 행렬 $`A`$는 열보다 행이 더 많다 ($`m > n`$). 방정식 수가 미지수 수보다 많다. $`n`$개의 열은 $`m`$차원 공간의 작은 부분만 생성한다.

$`\mathbf{b}`$는 $`C(A)`$ 밖에 있을 수 있다. 이 경우에도 $`A^T A\hat{\boldsymbol{\alpha}} = A^T\mathbf{b}`$를 풀어 $`A\mathbf{x} = \mathbf{b}`$의 근사를 찾을 수 있다.

$`\hat{\boldsymbol{\alpha}}`$는 다음을 최소화하므로 **최소제곱 해**이다:

```math
E = \|A\hat{\boldsymbol{\alpha}} - \mathbf{b}\|^2
```

### 3.3 예제 1: 직선 적합

점 $`\begin{pmatrix} 0 \\ 6 \end{pmatrix}`$, $`\begin{pmatrix} 1 \\ 0 \end{pmatrix}`$, $`\begin{pmatrix} 2 \\ 0 \end{pmatrix}`$에 가장 가까운 직선을 찾아라.

```math
y = ax + b
```

```math
y_1 = ax_1 + b \Rightarrow 6 = a \cdot 0 + b
```

```math
y_2 = ax_2 + b \Rightarrow 0 = a \cdot 1 + b
```

```math
y_3 = ax_3 + b \Rightarrow 0 = a \cdot 2 + b
```

```math
\begin{pmatrix} 6 \\ 0 \\ 0 \end{pmatrix} = \begin{pmatrix} 0 & 1 \\ 1 & 1 \\ 2 & 1 \end{pmatrix}\begin{pmatrix} a \\ b \end{pmatrix}
```

그러나 $`\mathbf{b} \notin C(A)`$이므로 $`A\mathbf{x} = \mathbf{b}`$는 풀 수 없다.

대신 $`A^T A\hat{\boldsymbol{\alpha}} = A^T\mathbf{b}`$를 풀어 근사 해 $`\hat{\boldsymbol{\alpha}}`$를 찾는다($`\hat{\boldsymbol{\alpha}}`$는 1.3절의 $`\hat{\mathbf{x}}`$와 같은 대상이다). 실제로 $`\hat{\boldsymbol{\alpha}}`$는 $`E`$를 최소화한다.

### 3.4 오차 최소화: 미적분 접근

```math
E = \|\mathbf{y} - \hat{\mathbf{y}}\|^2 = (y_1 - \hat{y}_1)^2 + (y_2 - \hat{y}_2)^2 + (y_3 - \hat{y}_3)^2 = \sum_{i=1}^{3}(y_i - \hat{y}_i)^2
```

여기서 $`\hat{y} = ax + b`$.

> **[미적분학]** 여러 변수의 함수가 최솟값을 갖는 점에서는 각 변수에 대한 편미분이 모두 0이다. 오차 제곱합 $`E(a, b)`$를 $`a`$와 $`b`$로 각각 편미분해 0으로 놓은 아래의 두 식이 곧 최소제곱의 정규 방정식이 된다.

```math
\frac{\partial E}{\partial a} = -2\sum_{i=1}^{3}(y_i - \hat{y}_i)x_i = 0
```

```math
\frac{\partial E}{\partial b} = -2\sum_{i=1}^{3}(y_i - \hat{y}_i) \cdot 1 = 0
```

$`\sum(y_i - ax_i - b)x_i = 0`$으로부터: $`\sum y_i x_i = a\sum x_i^2 + b\sum x_i`$

$`\sum(y_i - \hat{y}_i) = 0`$으로부터: $`\sum y_i = a\sum x_i + b\sum 1`$

```math
\begin{pmatrix} \sum x_i y_i \\ \sum y_i \end{pmatrix} = \begin{pmatrix} \sum x_i^2 & \sum x_i \\ \sum x_i & \sum 1 \end{pmatrix}\begin{pmatrix} a \\ b \end{pmatrix}
```

계산:
- $`\sum x_i = 0 + 1 + 2 = 3`$
- $`\sum x_i^2 = 0 + 1 + 4 = 5`$
- $`\sum y_i = 6 + 0 + 0 = 6`$
- $`\sum x_i y_i = 6 \cdot 0 + 0 \cdot 1 + 0 \cdot 2 = 0`$

```math
\begin{pmatrix} 0 \\ 6 \end{pmatrix} = \begin{pmatrix} 5 & 3 \\ 3 & 3 \end{pmatrix}\begin{pmatrix} a \\ b \end{pmatrix}
```

```math
\begin{pmatrix} a \\ b \end{pmatrix} = \frac{1}{6}\begin{pmatrix} 3 & -3 \\ -3 & 5 \end{pmatrix}\begin{pmatrix} 0 \\ 6 \end{pmatrix} = \begin{pmatrix} -3 \\ 5 \end{pmatrix}
```

따라서 최적 직선은 $`\hat{y} = -3x + 5`$이다.

### 3.5 직선 적합의 일반 정규 방정식

```math
A^T A = \begin{pmatrix} \sum x_i^2 & \sum x_i \\ \sum x_i & \sum 1 \end{pmatrix}, \quad A^T\mathbf{b} = \begin{pmatrix} \sum x_i y_i \\ \sum y_i \end{pmatrix}
```

정규 방정식 $`A^T A\hat{\boldsymbol{\alpha}} = A^T\mathbf{b}`$:

```math
\begin{pmatrix} \sum x_i^2 & \sum x_i \\ \sum x_i & \sum 1 \end{pmatrix}\begin{pmatrix} \alpha_1 \\ \alpha_2 \end{pmatrix} = \begin{pmatrix} \sum x_i y_i \\ \sum y_i \end{pmatrix}
```

### 3.6 오차 최소화: 세 가지 접근

**오차 $`\mathbf{e} = \mathbf{b} - A\hat{\boldsymbol{\alpha}}`$를 가능한 한 작게 만드는 방법**

**(1) 기하학적:** $`\mathbf{b}`$에 가장 가까운 점을 찾는다. $`\|\mathbf{e}\|`$는 $`\mathbf{e}`$가 $`A`$의 모든 열 $`\mathbf{a}_i`$에 수직일 때, 즉 $`\mathbf{e} \perp C(A)`$일 때 최솟값이 된다.

**(2) 대수적:** $`A\mathbf{x} = \mathbf{b} = \mathbf{p} + \mathbf{e}`$는 풀 수 없지만 $`A\hat{\boldsymbol{\alpha}} = \mathbf{p}`$는 풀 수 있다. $`A^T A\hat{\boldsymbol{\alpha}} = A^T\mathbf{p}`$이므로 $`\hat{\boldsymbol{\alpha}} = (A^T A)^{-1}A^T\mathbf{p}`$이며, $`A^T\mathbf{e} = \mathbf{0}`$이므로 $`A^T\mathbf{p} = A^T\mathbf{b}`$이다.

**대수적 방법의 계속, 임의의 $`\mathbf{x}`$에 대한 제곱 오차:**

```math
\|A\mathbf{x} - \mathbf{b}\|^2 = \|A\mathbf{x} - \mathbf{p} - \mathbf{e}\|^2
```

```math
= (A\mathbf{x} - \mathbf{p} - \mathbf{e})^T(A\mathbf{x} - \mathbf{p} - \mathbf{e})
```

$`A\mathbf{x} - \mathbf{p} \in C(A)`$이고 $`\mathbf{e} \in \mathcal{N}(A^T)`$이므로, 교차항이 사라진다:

```math
= \|A\mathbf{x} - \mathbf{p}\|^2 + \|\mathbf{e}\|^2
```

$`\mathbf{x} = \hat{\boldsymbol{\alpha}}`$로 택해 $`A\hat{\boldsymbol{\alpha}} - \mathbf{p} = \mathbf{0}`$이 되게 하면 $`A\mathbf{x} - \mathbf{b}`$의 제곱 길이가 최소가 된다:

```math
\|A\mathbf{x} - \mathbf{b}\|^2 = \|\mathbf{e}\|^2
```

최소제곱 해 $`\hat{\boldsymbol{\alpha}}`$는 $`E = \|A\mathbf{x} - \mathbf{b}\|^2`$를 가능한 한 작게 만든다.

**(3) 미적분:**

```math
E = \|A\mathbf{x} - \mathbf{b}\|^2 = (A\mathbf{x} - \mathbf{b})^T(A\mathbf{x} - \mathbf{b})
```

```math
= (A\mathbf{x})^T A\mathbf{x} - (A\mathbf{x})^T\mathbf{b} - \mathbf{b}^T(A\mathbf{x}) + \mathbf{b}^T\mathbf{b}
```

```math
= \mathbf{x}^T A^T A\mathbf{x} - 2\mathbf{x}^T A^T\mathbf{b} + \mathbf{b}^T\mathbf{b}
```

반복되는 첨자에 대해 합하는 첨자 표기법을 쓰면 $`E = x_i(A^T A)_{ij}x_j - 2x_i(A^T\mathbf{b})_i + b_ib_i`$이다.

```math
\frac{\partial E}{\partial x_i} = 2(A^T A)_{ij}x_j - 2(A^T\mathbf{b})_i = 0
```

이 미분은 $`A^T A`$가 대칭이라는 사실을 이용한 것이며, $`A^T A\mathbf{x} = A^T\mathbf{b}`$를 준다.

$`E = \|A\mathbf{x} - \mathbf{b}\|^2`$의 편미분은 $`A^T A\mathbf{x} = A^T\mathbf{b}`$일 때 0이다.

### 3.7 최소제곱의 큰 그림

$`\mathbf{b}`$를 $`\mathbf{p}`$와 $`\mathbf{e}`$로 분리하면 다음이 성립한다:

- $`\hat{\boldsymbol{\alpha}}`$는 행공간 $`C(A^T)`$에 있고, $`A\hat{\boldsymbol{\alpha}} = \mathbf{p}`$는 풀 수 있다.
- $`\mathbf{p} = P\mathbf{b}`$는 $`C(A)`$에서 $`\mathbf{b}`$에 가장 가까운 점이다.
- $`\mathbf{e}`$는 $`\mathcal{N}(A^T)`$에 있는 최소 오차이다.
- $`\mathbf{b} \notin C(A)`$이면 $`A\mathbf{x} = \mathbf{b}`$는 풀 수 없다.

```mermaid
flowchart LR
    subgraph Rn["ℝⁿ"]
        row["행공간 C(Aᵀ)<br>α̂"]
    end
    subgraph Rm["ℝᵐ"]
        bv["b = p + e"]
        col["열공간 C(A)<br>p = Pb = Aα̂"]
        lnul["좌영공간 N(Aᵀ)<br>e = b - p"]
    end
    row -- "A" --> col
    bv -- "P" --> col
    bv -- "I - P" --> lnul
```

*그림 2. 최소제곱에서 b의 사영과 오차로의 분해*

### 3.8 예제 2: 또 다른 직선 적합

점 $`(-2, 1)`$, $`(0, 2)`$, $`(2, 4)`$가 주어졌다. 최소제곱 오차를 최소화하는 직선을 찾아라.

```math
\hat{y} = ax + b
```

```math
1 = a(-2) + b, \quad 2 = a(0) + b, \quad 4 = a(2) + b
```

```math
\begin{pmatrix} 1 \\ 2 \\ 4 \end{pmatrix} = \begin{pmatrix} 1 & -2 \\ 1 & 0 \\ 1 & 2 \end{pmatrix}\begin{pmatrix} b \\ a \end{pmatrix}
```

```math
A^T A = \begin{pmatrix} 1 & 1 & 1 \\ -2 & 0 & 2 \end{pmatrix}\begin{pmatrix} 1 & -2 \\ 1 & 0 \\ 1 & 2 \end{pmatrix} = \begin{pmatrix} 3 & 0 \\ 0 & 8 \end{pmatrix}
```

```math
A^T\mathbf{b} = \begin{pmatrix} 1 & 1 & 1 \\ -2 & 0 & 2 \end{pmatrix}\begin{pmatrix} 1 \\ 2 \\ 4 \end{pmatrix} = \begin{pmatrix} 7 \\ 6 \end{pmatrix}
```

```math
\begin{pmatrix} 3 & 0 \\ 0 & 8 \end{pmatrix}\begin{pmatrix} \alpha_1 \\ \alpha_2 \end{pmatrix} = \begin{pmatrix} 7 \\ 6 \end{pmatrix}
```

```math
\alpha_1 = 7/3, \quad \alpha_2 = 3/4
```

따라서 $`b = \alpha_1 = 7/3`$, $`a = \alpha_2 = 3/4`$이고 최적 직선은 $`\hat{y} = \frac{3}{4}x + \frac{7}{3}`$이다.

> **참고:** $`\mathbf{a}_2 \perp \mathbf{a}_1`$(직교 열벡터)이므로 $`A^T A`$가 대각 행렬이 된다.

### 3.9 A에 종속 열이 있을 때의 최소제곱 해

$`A`$에 종속 열이 있으면 어떤 $`\hat{\boldsymbol{\alpha}}`$가 최적인가?

```math
A\mathbf{x} = \mathbf{b}: \quad \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}\begin{pmatrix} x_1 \\ x_2 \end{pmatrix} = \begin{pmatrix} 1 \\ 3 \end{pmatrix}, \quad \mathbf{b} \notin C(A)
```

$`C(A)`$는 $`(1, 1)`$ 방향의 직선이므로, 사영은 $`\mathbf{b}`$의 성분 평균 $`(1 + 3)/2 = 2`$를 모든 성분으로 갖는다:

```math
\mathbf{p} = \begin{pmatrix} 2 \\ 2 \end{pmatrix} \in C(A)
```

$`A\hat{\boldsymbol{\alpha}} = \mathbf{p}`$는 **많은 해**를 갖는다: $`\begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}\begin{pmatrix} \alpha_1 \\ \alpha_2 \end{pmatrix} = \begin{pmatrix} 2 \\ 2 \end{pmatrix}`$.

문제는 $`A`$가 종속 열을 가지고 $`\mathcal{N}(A) \ni \begin{pmatrix} 1 \\ -1 \end{pmatrix}`$이라는 것이다.

최적 해를 어떻게 찾을 수 있는가? 이 문제는 5절에서 다루는 $`A`$의 **유사 역행렬(pseudoinverse)** 로 해결한다.

> **참고:** **정규 방정식의 해의 존재.** 정규 방정식 $`A^T A\hat{\boldsymbol{\alpha}} = A^T\mathbf{b}`$는 $`A`$의 열이 종속이어도 항상 해를 갖는다. $`\mathbf{b} = \mathbf{p} + \mathbf{e}`$($`\mathbf{p} \in C(A)`$, $`\mathbf{e} \in \mathcal{N}(A^T)`$)로 나누면 $`A\hat{\boldsymbol{\alpha}} = \mathbf{p}`$는 반드시 풀리고, 양변에 $`A^T`$를 곱하면 $`A^T\mathbf{e} = \mathbf{0}`$이므로 $`A^T A\hat{\boldsymbol{\alpha}} = A^T\mathbf{p} = A^T\mathbf{b}`$가 되기 때문이다. $`A^T A`$가 가역이 아니면(2.9절) 이러한 해가 무수히 많지만, 어느 해를 택해도 $`A\hat{\boldsymbol{\alpha}}`$는 같은 사영 $`\mathbf{p}`$이다. 실제 데이터 적합에서는 열보다 행이 훨씬 많고, 같은 양을 단위만 바꿔 두 번 기록한 경우처럼 열 사이에 정확한 선형 관계가 있지 않은 한 열이 독립이므로 보통 $`A^T A`$는 가역이다.

### 3.10 포물선 적합

높이 $`b_1, b_2, \ldots, b_m`$을 시간 $`t_1, t_2, \ldots, t_m`$에서 포물선으로 적합하려 한다:

```math
\hat{b} = \alpha_1 + \alpha_2 t + \alpha_3 t^2
```

$`m > 3`$일 때:

```math
b_1 = \alpha_1 + \alpha_2 t_1 + \alpha_3 t_1^2, \quad b_2 = \alpha_1 + \alpha_2 t_2 + \alpha_3 t_2^2, \quad \ldots, \quad b_m = \alpha_1 + \alpha_2 t_m + \alpha_3 t_m^2
```

```math
\begin{pmatrix} b_1 \\ b_2 \\ \vdots \\ b_m \end{pmatrix} = \begin{pmatrix} 1 & t_1 & t_1^2 \\ 1 & t_2 & t_2^2 \\ \vdots & \vdots & \vdots \\ 1 & t_m & t_m^2 \end{pmatrix}\begin{pmatrix} \alpha_1 \\ \alpha_2 \\ \alpha_3 \end{pmatrix}
```

최소제곱을 사용하여 $`\hat{\boldsymbol{\alpha}}`$를 찾을 수 있다: $`A^T A\hat{\boldsymbol{\alpha}} = A^T\mathbf{b}`$.

### 3.11 예제 3: 포물선 적합

$`\hat{b}(t) = \alpha_1 + \alpha_2 t + \alpha_3 t^2`$. $`t = 0, 1, 2`$에서 세 높이 $`b_1, b_2, b_3`$이 측정되었으며, $`b_1 = 6`$, $`b_2 = 0`$, $`b_3 = 0`$이다.

```math
A = \begin{pmatrix} 1 & 0 & 0 \\ 1 & 1 & 1 \\ 1 & 2 & 4 \end{pmatrix}, \quad \mathbf{b} = \begin{pmatrix} 6 \\ 0 \\ 0 \end{pmatrix}
```

$`A\hat{\boldsymbol{\alpha}} = \mathbf{b}`$. $`\text{rank}(A) = 3`$이므로, $`\hat{\boldsymbol{\alpha}} = A^{-1}\mathbf{b}`$.

$`(A|\mathbf{b})`$의 행 축소:

```math
\begin{pmatrix} 1 & 0 & 0 & | & 6 \\ 1 & 1 & 1 & | & 0 \\ 1 & 2 & 4 & | & 0 \end{pmatrix} \xrightarrow{R_2 - R_1, \, R_3 - R_1} \begin{pmatrix} 1 & 0 & 0 & | & 6 \\ 0 & 1 & 1 & | & -6 \\ 0 & 2 & 4 & | & -6 \end{pmatrix}
```

```math
\xrightarrow{R_3/2} \begin{pmatrix} 1 & 0 & 0 & | & 6 \\ 0 & 1 & 1 & | & -6 \\ 0 & 1 & 2 & | & -3 \end{pmatrix} \xrightarrow{R_3 - R_2} \begin{pmatrix} 1 & 0 & 0 & | & 6 \\ 0 & 1 & 1 & | & -6 \\ 0 & 0 & 1 & | & 3 \end{pmatrix}
```

```math
\xrightarrow{R_2 - R_3} \begin{pmatrix} 1 & 0 & 0 & | & 6 \\ 0 & 1 & 0 & | & -9 \\ 0 & 0 & 1 & | & 3 \end{pmatrix} = (I | A^{-1}\mathbf{b})
```

```math
\therefore \hat{b}(t) = 6 - 9t + 3t^2
```

$`m = 3`$이므로 포물선이 세 점을 정확히 지나고 오차는 $`\mathbf{0}`$이다.

---

<br>

## 4. 직교 기저와 Gram-Schmidt (4.4)

### 4.1 핵심 사실 요약

**(1)** 열 $`\mathbf{q}_1, \mathbf{q}_2, \ldots, \mathbf{q}_n`$이 **정규직교(orthonormal)** 일 조건:

```math
\mathbf{q}_i^T\mathbf{q}_j = \begin{cases} 0 & i \neq j\text{일 때 (직교 벡터)} \\ 1 & i = j\text{일 때 (단위벡터: } \|\mathbf{q}_i\| = 1) \end{cases}
```

이때 $`Q^T Q = I_{n \times n}`$.

**(2)** $`Q`$가 정사각이면, $`QQ^T = I`$이고 $`Q^T = Q^{-1}`$이다. 이때 $`Q`$는 **직교 행렬(orthogonal matrix)** 이다.

**(3)** $`Q\mathbf{x} = \mathbf{b}`$의 최소제곱 해는 $`\hat{\boldsymbol{\alpha}} = Q^T\mathbf{b}`$이다. $`d_i = \mathbf{q}_i^T\mathbf{b}`$라 하면 $`\mathbf{b}`$의 사영은 다음과 같다:

```math
\mathbf{p} = QQ^T\mathbf{b} = P\mathbf{b} = \mathbf{q}_1 d_1 + \mathbf{q}_2 d_2 + \cdots + \mathbf{q}_n d_n
```

**(4)** Gram-Schmidt 과정은 독립인 $`\mathbf{a}_i`$를 정규직교 $`\mathbf{q}_i`$로 변환한다. $`\mathbf{r}_1 = \mathbf{a}_1`$로 두고 $`\mathbf{q}_1 = \mathbf{r}_1/\|\mathbf{r}_1\|`$로 시작한다.

**(5)** $`\mathbf{q}_i`$는 $`(\mathbf{a}_i - \text{사영 } \mathbf{p}_i) / \|\mathbf{a}_i - \mathbf{p}_i\|`$이며, 사영 $`\mathbf{p}_i = (\mathbf{a}_i^T\mathbf{q}_1)\mathbf{q}_1 + \cdots + (\mathbf{a}_i^T\mathbf{q}_{i-1})\mathbf{q}_{i-1}`$이다.

**(6)** 각 $`\mathbf{a}_i`$는 $`\mathbf{q}_1`$에서 $`\mathbf{q}_n`$까지의 결합이 된다. 그러면 $`A = QR`$이며, $`Q`$는 정규직교 열을 갖고 $`R`$은 상삼각 행렬이다.

### 4.2 목표: 직교 열

**i)** $`A`$의 열이 서로 직교하면, 곧 모든 $`i \neq j`$에 대해 $`\mathbf{a}_i^T\mathbf{a}_j = 0`$이면 계산이 쉬워진다.

```math
A = (\mathbf{a}_1 \; \mathbf{a}_2 \; \cdots \; \mathbf{a}_n)
```

```math
\mathbf{a}_1^T\mathbf{a}_2 = 0, \quad \ldots, \quad \mathbf{a}_1^T\mathbf{a}_n = 0
```

```math
A^T A = \begin{pmatrix} \mathbf{a}_1^T\mathbf{a}_1 & 0 & \cdots & 0 \\ 0 & \mathbf{a}_2^T\mathbf{a}_2 & \cdots & 0 \\ \vdots & \vdots & \ddots & \vdots \\ 0 & 0 & \cdots & \mathbf{a}_n^T\mathbf{a}_n \end{pmatrix}
```

이는 **대각 행렬**이다.

**ii)** Gram-Schmidt 과정을 통해 정규직교 벡터 $`\mathbf{q}_i`$를 구성한다.

### 4.3 정규직교 벡터와 행렬

> **용어 정의:** $`n`$개의 벡터 $`\mathbf{q}_1, \ldots, \mathbf{q}_n`$이 다음을 만족하면 이 벡터들을 **정규직교(orthonormal)** 라고 한다:
>
> ```math
> \mathbf{q}_i^T\mathbf{q}_j = \begin{cases} 0 & i \neq j\text{일 때} \\ 1 & i = j\text{일 때} \end{cases}
> ```

정규직교 열을 가진 행렬 $`Q`$는 $`Q^T Q = I`$를 만족한다. $`Q`$가 $`m \times n`$ 행렬이면 $`\mathbb{R}^m`$에 정규직교 벡터가 $`n`$개 있으므로 $`m \geq n`$이며, 보통 $`m > n`$인 경우를 다룬다.

> **주의:** $`Q`$는 정사각일 필요가 없다. $`Q`$가 정사각이 아니면($`m > n`$) $`QQ^T`$의 랭크가 $`n < m`$이므로 $`QQ^T \neq I`$이다.

**예제:** $`Q \in \mathbb{R}^{3 \times 2}`$ 정규직교 행렬:

```math
Q = \frac{1}{\sqrt{2}}\begin{pmatrix} 1 & 1 \\ -1 & 1 \\ 0 & 0 \end{pmatrix}
```

```math
Q^T Q = \frac{1}{2}\begin{pmatrix} 1 & -1 & 0 \\ 1 & 1 & 0 \end{pmatrix}\begin{pmatrix} 1 & 1 \\ -1 & 1 \\ 0 & 0 \end{pmatrix} = \frac{1}{2}\begin{pmatrix} 2 & 0 \\ 0 & 2 \end{pmatrix} = I_{2 \times 2}
```

```math
QQ^T = \frac{1}{2}\begin{pmatrix} 1 & 1 \\ -1 & 1 \\ 0 & 0 \end{pmatrix}\begin{pmatrix} 1 & -1 & 0 \\ 1 & 1 & 0 \end{pmatrix} = \frac{1}{2}\begin{pmatrix} 2 & 0 & 0 \\ 0 & 2 & 0 \\ 0 & 0 & 0 \end{pmatrix} \neq I_{3 \times 3}
```

$`Q`$가 정사각일 때, $`Q^T Q = I \Longrightarrow Q^T = Q^{-1}`$ (역행렬의 정의에 의해).

### 4.4 직교 행렬의 예

**예제 1: 회전 (Rotation).** $`Q`$는 평면의 모든 벡터를 각도 $`\theta`$만큼 회전시킨다.

```math
Q = \begin{pmatrix} \cos\theta & -\sin\theta \\ \sin\theta & \cos\theta \end{pmatrix}, \quad Q^T = \begin{pmatrix} \cos\theta & \sin\theta \\ -\sin\theta & \cos\theta \end{pmatrix}
```

```math
Q^T Q = \begin{pmatrix} \cos\theta & \sin\theta \\ -\sin\theta & \cos\theta \end{pmatrix}\begin{pmatrix} \cos\theta & -\sin\theta \\ \sin\theta & \cos\theta \end{pmatrix} = \begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}
```

$`Q`$의 두 열 $`\mathbf{q}_1`$과 $`\mathbf{q}_2`$는 평면 $`\mathbb{R}^2`$의 정규직교 기저이다. 표준 기저 벡터 $`\mathbf{i}, \mathbf{j}`$는 $`\theta`$만큼 회전된다. $`Q^{-1}`$는 벡터를 $`-\theta`$만큼 역회전시킨다.

```math
Q^{-1} = \begin{pmatrix} \cos(-\theta) & -\sin(-\theta) \\ \sin(-\theta) & \cos(-\theta) \end{pmatrix}
```

**예제 2: 순열 (Permutation).**

```math
\begin{pmatrix} 0 & 1 & 0 \\ 0 & 0 & 1 \\ 1 & 0 & 0 \end{pmatrix}\begin{pmatrix} x \\ y \\ z \end{pmatrix} = \begin{pmatrix} y \\ z \\ x \end{pmatrix}, \quad \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}\begin{pmatrix} x \\ y \end{pmatrix} = \begin{pmatrix} y \\ x \end{pmatrix}
```

모든 열은 단위벡터이다. 또한 직교이다. 순열 행렬의 역은 전치이다: $`Q^{-1} = Q^T`$. **모든 순열 행렬은 직교 행렬이다.**

**예제 3: 반사 (Reflection).**

단위 법선 벡터 $`\mathbf{n}`$ ($`\|\mathbf{n}\| = 1`$)이 주어지면, $`\mathbf{u}`$를 분해한다:

```math
\mathbf{u} = \mathbf{u}_{\text{normal}} + \mathbf{u}_{\text{tangential}} = \mathbf{u}_\perp + \mathbf{u}_\parallel
```

```math
\mathbf{u}_\perp = (\mathbf{u} \cdot \mathbf{n})\mathbf{n} = \mathbf{n}(\mathbf{n}^T\mathbf{u}) = (\mathbf{n}\mathbf{n}^T)\mathbf{u}
```

```math
\mathbf{u}_\parallel = \mathbf{u} - \mathbf{u}_\perp = I\mathbf{u} - (\mathbf{n}\mathbf{n}^T)\mathbf{u} = (I - \mathbf{n}\mathbf{n}^T)\mathbf{u}
```

반사 $`\mathbf{v}`$:

```math
\mathbf{v} = \mathbf{u}_\parallel - \mathbf{u}_\perp = (I - \mathbf{n}\mathbf{n}^T)\mathbf{u} - (\mathbf{n}\mathbf{n}^T)\mathbf{u} = (I - 2\mathbf{n}\mathbf{n}^T)\mathbf{u}
```

```math
Q = I - 2\mathbf{n}\mathbf{n}^T
```

**$`Q`$가 직교임을 검증:**

```math
Q^T Q = (I - 2\mathbf{n}\mathbf{n}^T)^T(I - 2\mathbf{n}\mathbf{n}^T) = (I - 2\mathbf{n}\mathbf{n}^T)(I - 2\mathbf{n}\mathbf{n}^T)
```

```math
= I - 4\mathbf{n}\mathbf{n}^T + 4(\mathbf{n}\mathbf{n}^T)(\mathbf{n}\mathbf{n}^T) = I - 4\mathbf{n}\mathbf{n}^T + 4\mathbf{n}\mathbf{n}^T = I
```

($`\mathbf{n}^T\mathbf{n} = \|\mathbf{n}\|^2 = 1`$이므로.)

**핵심 성질:** 회전, 순열, 반사 행렬은 모든 벡터의 **길이와 각도를 보존**한다:

```math
\|Q\mathbf{x}\|^2 = (Q\mathbf{x})^T(Q\mathbf{x}) = \mathbf{x}^T Q^T Q\mathbf{x} = \mathbf{x}^T I\mathbf{x} = \|\mathbf{x}\|^2
```

$`Q`$가 정규직교 열을 가지면($`Q^T Q = I`$) 길이가 변하지 않는다. 같은 방법으로 $`(Q\mathbf{x})^T(Q\mathbf{y}) = \mathbf{x}^T Q^T Q\mathbf{y} = \mathbf{x}^T\mathbf{y}`$이므로 내적이 보존되고, 따라서 각도도 보존된다.

### 4.5 정규직교 기저를 이용한 사영

$`A`$ 대신 정규직교 열을 가진 $`Q`$를 쓴다.

$`C(A)`$로의 $`\mathbf{b}`$의 사영은 $`\mathbf{p} = A(A^T A)^{-1}A^T\mathbf{b}`$였다(2.6절).

$`A = Q`$이고 $`A^T A = Q^T Q = I`$이면:

```math
\mathbf{p} = QQ^T\mathbf{b}
```

```math
\hat{\boldsymbol{\alpha}} = Q^T\mathbf{b}
```

```math
\mathbf{p} = Q\hat{\boldsymbol{\alpha}} = \mathbf{q}_1 d_1 + \mathbf{q}_2 d_2 + \cdots + \mathbf{q}_n d_n
```

```math
= \mathbf{q}_1(\mathbf{q}_1^T\mathbf{b}) + \mathbf{q}_2(\mathbf{q}_2^T\mathbf{b}) + \cdots + \mathbf{q}_n(\mathbf{q}_n^T\mathbf{b})
```

**비고:** $`Q \in \mathbb{R}^{n \times n}`$ (정사각)이면, $`Q^T = Q^{-1}`$이므로, $`\hat{\boldsymbol{\alpha}} = Q^{-1}\mathbf{b}`$이고 $`\mathbf{p} = QQ^{-1}\mathbf{b} = \mathbf{b}`$, $`P = I`$.

```math
\mathbf{b} = \mathbf{q}_1(\mathbf{q}_1^T\mathbf{b}) + \mathbf{q}_2(\mathbf{q}_2^T\mathbf{b}) + \cdots + \mathbf{q}_n(\mathbf{q}_n^T\mathbf{b}) = QQ^T\mathbf{b}
```

$`QQ^T = I`$는 **Fourier 급수(Fourier series)** 의 기초이다. Fourier 급수는 $`\mathbf{b}`$를 서로 수직인 조각으로 분해한 뒤 기저 벡터의 선형 결합으로 $`\mathbf{b}`$를 다시 합친다.

### 4.6 예제 4: 정사각 직교 행렬

```math
Q = \frac{1}{3}\begin{pmatrix} -1 & 2 & 2 \\ 2 & -1 & 2 \\ 2 & 2 & -1 \end{pmatrix}, \quad Q^T = Q
```

```math
Q^T Q = \frac{1}{9}\begin{pmatrix} -1 & 2 & 2 \\ 2 & -1 & 2 \\ 2 & 2 & -1 \end{pmatrix}\begin{pmatrix} -1 & 2 & 2 \\ 2 & -1 & 2 \\ 2 & 2 & -1 \end{pmatrix} = \frac{1}{9}\begin{pmatrix} 9 & 0 & 0 \\ 0 & 9 & 0 \\ 0 & 0 & 9 \end{pmatrix} = I = QQ^T
```

$`\mathbf{b} = \begin{pmatrix} 0 \\ 0 \\ 1 \end{pmatrix}`$로 하면:

```math
QQ^T\mathbf{b} = I\mathbf{b} = \mathbf{b}
```

$`\mathbf{q}_1^T\mathbf{b} = \mathbf{q}_2^T\mathbf{b} = 2/3`$, $`\mathbf{q}_3^T\mathbf{b} = -1/3`$이므로 $`\mathbf{b}`$를 $`\mathbf{q}_i`$ 방향의 성분으로 전개하면 다음과 같다:

```math
\mathbf{q}_1(\mathbf{q}_1^T\mathbf{b}) + \mathbf{q}_2(\mathbf{q}_2^T\mathbf{b}) + \mathbf{q}_3(\mathbf{q}_3^T\mathbf{b})
```

```math
= \frac{1}{9}\begin{pmatrix} -1 \\ 2 \\ 2 \end{pmatrix} \cdot 2 + \frac{1}{9}\begin{pmatrix} 2 \\ -1 \\ 2 \end{pmatrix} \cdot 2 + \frac{1}{9}\begin{pmatrix} 2 \\ 2 \\ -1 \end{pmatrix} \cdot (-1) = \begin{pmatrix} 0 \\ 0 \\ 1 \end{pmatrix}
```

### 4.7 Gram-Schmidt 과정

벡터 $`\mathbf{a}, \mathbf{b}, \mathbf{c}`$가 주어지면, 세 직교 벡터 $`\mathbf{r}_1, \mathbf{r}_2, \mathbf{r}_3`$를 만들고, 이로부터 세 정규직교 벡터를 생성한다:

```math
\mathbf{q}_1 = \frac{\mathbf{r}_1}{\|\mathbf{r}_1\|}, \quad \mathbf{q}_2 = \frac{\mathbf{r}_2}{\|\mathbf{r}_2\|}, \quad \mathbf{q}_3 = \frac{\mathbf{r}_3}{\|\mathbf{r}_3\|}
```

**i)** $`\mathbf{r}_1 = \mathbf{a}`$이므로, $`\mathbf{q}_1 = \mathbf{r}_1/\|\mathbf{r}_1\|`$.

모든 벡터 $`\mathbf{a}`$, $`\mathbf{r}_1`$, $`\mathbf{q}_1`$은 한 직선 위에 있다.

**ii)** $`\mathbf{r}_2`$는 $`\mathbf{r}_1`$에 수직이어야 한다.

$`\mathbf{b}`$를 $`\mathbf{q}_1`$에 대해 $`\mathbf{b}_\parallel`$과 $`\mathbf{b}_\perp`$로 분리:

```math
\mathbf{b}_\parallel = (\mathbf{b} \cdot \mathbf{q}_1)\mathbf{q}_1 = \left(\mathbf{b} \cdot \frac{\mathbf{r}_1}{\|\mathbf{r}_1\|}\right)\frac{\mathbf{r}_1}{\|\mathbf{r}_1\|} = \frac{1}{\|\mathbf{r}_1\|^2}(\mathbf{r}_1^T\mathbf{b})\,\mathbf{r}_1 = \left(\frac{\mathbf{r}_1^T\mathbf{b}}{\mathbf{r}_1^T\mathbf{r}_1}\right)\mathbf{r}_1
```

```math
\mathbf{b}_\perp = \mathbf{b} - \mathbf{b}_\parallel = \mathbf{b} - \left(\frac{\mathbf{r}_1^T\mathbf{b}}{\mathbf{r}_1^T\mathbf{r}_1}\right)\mathbf{r}_1 = \mathbf{r}_2
```

```math
\mathbf{q}_2 = \frac{\mathbf{r}_2}{\|\mathbf{r}_2\|}
```

**iii)** $`\mathbf{r}_3`$는 $`\mathbf{r}_1, \mathbf{r}_2`$에 수직이어야 한다.

모든 새 벡터에서 이미 설정된 방향으로의 사영을 뺀다:

```math
\mathbf{r}_3 = \mathbf{c} - (\mathbf{c} \cdot \mathbf{q}_1)\mathbf{q}_1 - (\mathbf{c} \cdot \mathbf{q}_2)\mathbf{q}_2
```

```math
= \mathbf{c} - \left(\frac{\mathbf{r}_1^T\mathbf{c}}{\mathbf{r}_1^T\mathbf{r}_1}\right)\mathbf{r}_1 - \left(\frac{\mathbf{r}_2^T\mathbf{c}}{\mathbf{r}_2^T\mathbf{r}_2}\right)\mathbf{r}_2
```

```math
\mathbf{q}_3 = \frac{\mathbf{r}_3}{\|\mathbf{r}_3\|}
```

모든 벡터 $`\mathbf{a}, \mathbf{b}, \mathbf{c}, \mathbf{r}_1, \mathbf{r}_2, \mathbf{r}_3, \mathbf{q}_1, \mathbf{q}_2, \mathbf{q}_3`$는 하나의 부분 공간 ($`\mathbb{R}^3`$)에 있다.

### 4.8 Gram-Schmidt 예제

```math
\mathbf{a} = \begin{pmatrix} 1 \\ -1 \\ 0 \end{pmatrix}, \quad \mathbf{b} = \begin{pmatrix} 2 \\ 0 \\ -2 \end{pmatrix}, \quad \mathbf{c} = \begin{pmatrix} 3 \\ -3 \\ 3 \end{pmatrix}
```

**i)** $`\mathbf{r}_1 = \mathbf{a} = \begin{pmatrix} 1 \\ -1 \\ 0 \end{pmatrix}`$, $`\|\mathbf{r}_1\| = \sqrt{2}`$:

```math
\mathbf{q}_1 = \frac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ -1 \\ 0 \end{pmatrix}
```

**ii)** $`\mathbf{r}_2 = \mathbf{b} - (\mathbf{b} \cdot \mathbf{q}_1)\mathbf{q}_1`$:

```math
= \begin{pmatrix} 2 \\ 0 \\ -2 \end{pmatrix} - \frac{1}{\sqrt{2}} \cdot 2 \cdot \frac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ -1 \\ 0 \end{pmatrix} = \begin{pmatrix} 2 \\ 0 \\ -2 \end{pmatrix} - \begin{pmatrix} 1 \\ -1 \\ 0 \end{pmatrix} = \begin{pmatrix} 1 \\ 1 \\ -2 \end{pmatrix}
```

```math
\mathbf{q}_2 = \frac{1}{\sqrt{6}}\begin{pmatrix} 1 \\ 1 \\ -2 \end{pmatrix}
```

**iii)** $`\mathbf{r}_3 = \mathbf{c} - (\mathbf{c} \cdot \mathbf{q}_1)\mathbf{q}_1 - (\mathbf{c} \cdot \mathbf{q}_2)\mathbf{q}_2`$:

```math
= \begin{pmatrix} 3 \\ -3 \\ 3 \end{pmatrix} - \frac{6}{\sqrt{2}} \cdot \frac{1}{\sqrt{2}}\begin{pmatrix} 1 \\ -1 \\ 0 \end{pmatrix} - \frac{-6}{\sqrt{6}} \cdot \frac{1}{\sqrt{6}}\begin{pmatrix} 1 \\ 1 \\ -2 \end{pmatrix}
```

```math
= \begin{pmatrix} 3 \\ -3 \\ 3 \end{pmatrix} - 3\begin{pmatrix} 1 \\ -1 \\ 0 \end{pmatrix} + \begin{pmatrix} 1 \\ 1 \\ -2 \end{pmatrix} = \begin{pmatrix} 1 \\ 1 \\ 1 \end{pmatrix}
```

```math
\mathbf{q}_3 = \frac{1}{\sqrt{3}}\begin{pmatrix} 1 \\ 1 \\ 1 \end{pmatrix}
```

### 4.9 분해 A = QR

```math
(\mathbf{a} \;\; \mathbf{b} \;\; \mathbf{c}) = (\mathbf{q}_1 \;\; \mathbf{q}_2 \;\; \mathbf{q}_3)\,R
```

벡터 $`\mathbf{a}, \mathbf{b}, \mathbf{c}`$는 $`\mathbf{q}_1, \mathbf{q}_2, \mathbf{q}_3`$의 결합이다:

```math
\mathbf{a} = (\mathbf{q}_1 \cdot \mathbf{a})\mathbf{q}_1 + (\mathbf{q}_2 \cdot \mathbf{a})\mathbf{q}_2 + (\mathbf{q}_3 \cdot \mathbf{a})\mathbf{q}_3
```

```math
\mathbf{b} = (\mathbf{q}_1 \cdot \mathbf{b})\mathbf{q}_1 + (\mathbf{q}_2 \cdot \mathbf{b})\mathbf{q}_2 + (\mathbf{q}_3 \cdot \mathbf{b})\mathbf{q}_3
```

```math
\mathbf{c} = (\mathbf{q}_1 \cdot \mathbf{c})\mathbf{q}_1 + (\mathbf{q}_2 \cdot \mathbf{c})\mathbf{q}_2 + (\mathbf{q}_3 \cdot \mathbf{c})\mathbf{q}_3
```

나중의 $`\mathbf{q}`$들은 이전의 $`\mathbf{a}`$들에 직교하므로 $`R`$의 대각선 아래 항은 모두 0이다:

```math
(\mathbf{a} \;\; \mathbf{b} \;\; \mathbf{c}) = (\mathbf{q}_1 \;\; \mathbf{q}_2 \;\; \mathbf{q}_3)\begin{pmatrix} \mathbf{q}_1^T\mathbf{a} & \mathbf{q}_1^T\mathbf{b} & \mathbf{q}_1^T\mathbf{c} \\ 0 & \mathbf{q}_2^T\mathbf{b} & \mathbf{q}_2^T\mathbf{c} \\ 0 & 0 & \mathbf{q}_3^T\mathbf{c} \end{pmatrix}
```

```math
A = QR
```

$`Q^T A = Q^T Q R = IR = R`$.

LI인 $`\mathbf{a}_1, \mathbf{a}_2, \ldots, \mathbf{a}_n`$으로부터 Gram-Schmidt가 정규직교 벡터 $`\mathbf{q}_1, \mathbf{q}_2, \ldots, \mathbf{q}_n`$을 만든다. 이들을 열로 하는 행렬 $`Q`$는 $`A = QR`$을 만족한다. $`R = Q^T A`$는 나중의 $`\mathbf{q}`$들이 이전의 $`\mathbf{a}`$들에 직교하므로 **상삼각 행렬**이다.

**예제로부터:**

```math
A = (\mathbf{a} \;\; \mathbf{b} \;\; \mathbf{c}) = \begin{pmatrix} 1 & 2 & 3 \\ -1 & 0 & -3 \\ 0 & -2 & 3 \end{pmatrix}
```

```math
= \frac{1}{\sqrt{6}}\begin{pmatrix} \sqrt{3} & 1 & \sqrt{2} \\ -\sqrt{3} & 1 & \sqrt{2} \\ 0 & -2 & \sqrt{2} \end{pmatrix} \begin{pmatrix} \sqrt{2} & \sqrt{2} & \sqrt{18} \\ 0 & \sqrt{6} & -\sqrt{6} \\ 0 & 0 & \sqrt{3} \end{pmatrix}
```

```math
Q \qquad \qquad R
```

$`\mathbf{r}_1, \mathbf{r}_2, \mathbf{r}_3`$의 **길이**는 $`R`$의 대각선이며, 양수이다. 대각선 위의 성분은 내적으로 구하며, 예를 들어 (2, 3) 성분은 $`\mathbf{q}_2^T\mathbf{c} = (3 - 3 - 6)/\sqrt{6} = -\sqrt{6}`$이다.

독립 열을 가진 임의의 $`m \times n`$ 행렬 $`A`$는 $`A = QR`$로 분해할 수 있다. $`Q \in \mathbb{R}^{m \times n}`$은 정규직교 열을 갖고, $`R \in \mathbb{R}^{n \times n}`$은 양의 대각선을 가진 상삼각 행렬이다.

### 4.10 응용: QR을 통한 최소제곱

```math
A^T A\hat{\boldsymbol{\alpha}} = A^T\mathbf{b}
```

$`A = QR`$를 대입: $`A^T A = (QR)^T QR = R^T Q^T QR = R^T R`$.

```math
R^T R\hat{\boldsymbol{\alpha}} = R^T Q^T\mathbf{b}
```

$`R`$은 대각선이 양수인 상삼각 행렬이므로 가역이고 $`R^T`$도 가역이다. 양변의 왼쪽에서 $`R^T`$를 소거하면:

```math
R\hat{\boldsymbol{\alpha}} = Q^T\mathbf{b} \quad \text{(매우 빠르다)}
```

```math
\hat{\boldsymbol{\alpha}} = R^{-1}Q^T\mathbf{b}
```

$`R`$이 상삼각 행렬이므로 $`R\hat{\boldsymbol{\alpha}} = Q^T\mathbf{b}`$는 후진 대입(back substitution)으로 빠르게 풀린다. 다만 $`Q`$와 $`R`$을 만드는 Gram-Schmidt 과정에 약 $`mn^2`$번의 곱셈이 들며, 이것이 주된 계산 비용이다.

---

<br>

## 5. 행렬의 유사 역행렬 (4.5)

### 5.1 양측 역행렬과 편측 역행렬

**(1)** **양측 역행렬 (two-sided inverse):**

```math
A^{-1}A = AA^{-1} = I
```

**(2)** **편측 역행렬 (one-sided inverse):**

```math
A^+ A = I \quad (A^+ \text{는 } A\text{의 좌역행렬})
```

```math
AA^+ = I \quad (A^+ \text{는 } A\text{의 우역행렬})
```

모든 행렬 $`A`$는 유사 역행렬(pseudoinverse) $`A^+`$를 갖는다.

### 5.2 항등-유사 행렬의 세 경우

**(1)** $`I = \begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}_{2 \times 2}`$, $`m = n = 2`$, $`\text{rank}(I) = 2 = r`$.

$`\dim C(I) = 2`$, $`\dim \mathcal{N}(I^T) = 0`$, $`\dim C(I^T) = 2`$, $`\dim \mathcal{N}(I) = 0`$.

네 부분 공간 모두 전체이거나 자명하다.

**(2)** $`I_L = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \end{pmatrix}_{2 \times 3}`$, $`m = 2`$, $`n = 3`$, $`\text{rank}(I_L) = 2 = r = m`$.

모든 행이 LI이지만, $`r = m < n`$. 영공간은 비자명 원소를 갖는다.

$`\dim C(I_L) = 2`$, $`\dim \mathcal{N}(I_L^T) = 0`$, $`\dim C(I_L^T) = 2`$, $`\dim \mathcal{N}(I_L) = 1`$.

$`I_L I_R = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \end{pmatrix}\begin{pmatrix} 1 & 0 \\ 0 & 1 \\ 0 & 0 \end{pmatrix} = \begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix} = I_{2 \times 2}`$

$`I_L`$은 $`I_R`$의 좌 역행렬이고, $`I_R`$은 $`I_L`$의 우 역행렬이다.

**(3)** $`I_R = \begin{pmatrix} 1 & 0 \\ 0 & 1 \\ 0 & 0 \end{pmatrix}_{3 \times 2}`$, $`m = 3`$, $`n = 2`$, $`\text{rank}(I_R) = 2 = r = n`$.

모든 열이 LI이지만, $`r < m`$.

$`\dim C(I_R) = 2`$, $`\dim \mathcal{N}(I_R^T) = 1`$, $`\dim C(I_R^T) = 2`$, $`\dim \mathcal{N}(I_R) = 0`$.

### 5.3 좌 역행렬과 우 역행렬

| | $`A^+A = I_{n \times n}`$ (좌 역행렬) | $`AA^+ = I_{m \times m}`$ (우 역행렬) |
|:---|:---|:---|
| **조건** | 열 완전 랭크: $`r = n < m`$ | 행 완전 랭크: $`r = m < n`$ |
| **해석** | 미지수 수 < 방정식 수 | 방정식 수 < 미지수 수 |
| **$`A\mathbf{x} = \mathbf{b}`$의 해** | 0개 또는 1개 | 무한히 많은 해 |
| **영공간** | $`\mathcal{N}(A) = \lbrace\mathbf{0}\rbrace`$ | $`\mathcal{N}(A^T) = \lbrace\mathbf{0}\rbrace`$ |
| **$`A^T A`$ 또는 $`AA^T`$** | $`A^T A`$는 $`n \times n`$이고 가역 | $`AA^T`$는 $`m \times m`$이고 가역 |
| **공식** | $`A^+ = (A^T A)^{-1}A^T`$ | $`A^+ = A^T(AA^T)^{-1}`$ |

*표 2. 좌 역행렬과 우 역행렬이 존재하는 조건과 성질*

**좌 역행렬의 경우:** $`A^+A = I`$는 최소제곱에서의 행렬을 설명한다. $`\hat{\boldsymbol{\alpha}} = A^+\mathbf{b}`$는 $`A^T A\hat{\boldsymbol{\alpha}} = A^T\mathbf{b}`$의 해이며, $`\mathbf{b}`$는 $`C(A)`$에 없을 수 있고 $`\hat{\boldsymbol{\alpha}}`$는 $`C(A^T)`$에 있다.

**우 역행렬의 경우:** $`AA^+ = I`$. $`\mathbf{x}^+ = A^+\mathbf{b}`$는 $`A\mathbf{x} = \mathbf{b}`$의 최소 길이 해이며, $`\mathbf{b}`$는 $`C(A)`$에 있고 $`\mathbf{x}^+`$는 $`C(A^T)`$에 있다.

### 5.4 일반 m x n 행렬 A의 유사 역행렬 A^+

**단계 1:** 모든 벡터 $`\mathbf{b} \in \mathbb{R}^m`$은 두 수직 부분 $`\mathbf{p}`$와 $`\mathbf{z}`$를 가지며, $`\mathbf{b} = \mathbf{p} + \mathbf{z}`$이다.

**단계 2:** $`\mathbf{p} \in C(A)`$이고 $`\mathbf{z} \in \mathcal{N}(A^T)`$, 곧 $`A^T\mathbf{z} = \mathbf{0}`$이다. $`A^+`$는 $`A^T`$와 같은 영공간을 가지므로(5.5절) $`A^+\mathbf{z} = \mathbf{0}`$이다.

**단계 3:** $`C(A^T) \ni \mathbf{x}^+ \longrightarrow A\mathbf{x}^+ = \mathbf{p}`$. 이 부분을 역전: $`\mathbf{x}^+ = A^+\mathbf{p}`$.

**단계 4:** $`A^+\mathbf{b} = A^+(\mathbf{p} + \mathbf{z}) = A^+\mathbf{p} + A^+\mathbf{z} = \mathbf{x}^+`$.

### 5.5 A^+의 큰 그림

- $`A^+`$는 $`A^T`$와 동일한 네 부분 공간을 공유한다.
- $`A^+`$는 가능할 때 $`A`$를 역전한다: 열공간에서 행공간으로.

```math
C(A^T) \xrightarrow{A} C(A) \xrightarrow{A^+} C(A^T)
```

- $`A^+A`$는 $`\mathbf{x}^+ \in C(A^T)`$를 같은 $`\mathbf{x}^+`$로 되돌린다.
- $`A^+A`$는 $`A`$의 행공간 $`C(A^T)`$로의 $`n \times n`$ 사영 행렬 $`P_{\text{row}}`$이다.

```math
P_{\text{row}} = A^+A = (A^+A)^2 = (A^+A)^T
```

- $`AA^+`$는 $`A`$의 열공간 $`C(A)`$로의 $`m \times m`$ 사영 행렬 $`P_{\text{col}}`$이다.

```math
P_{\text{col}} = AA^+ = (AA^+)^2 = (AA^+)^T
```

```mermaid
flowchart LR
    subgraph Rn["ℝⁿ"]
        row["행공간 C(Aᵀ)<br>x⁺"]
        nul["영공간 N(A)"]
        zero(("0"))
    end
    subgraph Rm["ℝᵐ"]
        col["열공간 C(A)<br>p = Ax⁺"]
        lnul["좌영공간 N(Aᵀ)<br>z"]
    end
    row -- "A" --> col
    col -- "A⁺" --> row
    lnul -- "A⁺z = 0" --> zero
```

*그림 3. 유사 역행렬 A⁺에 의한 사상*

### 5.6 예제 1: A^+ 구하기

```math
A = \begin{pmatrix} 2 & 0 \\ 0 & 0 \end{pmatrix}, \quad \mathbf{b} = \begin{pmatrix} b_1 \\ b_2 \end{pmatrix} = \begin{pmatrix} b_1 \\ 0 \end{pmatrix} + \begin{pmatrix} 0 \\ b_2 \end{pmatrix} = \mathbf{p} + \mathbf{z}
```

$`r = 1`$.

**i)** $`\mathbf{p} \in C(A)`$: $`A\mathbf{x} = \mathbf{p}`$: $`\begin{pmatrix} 2 & 0 \\ 0 & 0 \end{pmatrix}\begin{pmatrix} x_1 \\ x_2 \end{pmatrix} = \begin{pmatrix} b_1 \\ 0 \end{pmatrix}`$

$`2x_1 = b_1`$, $`x_1 = b_1/2`$.

```math
\mathbf{x} = \begin{pmatrix} b_1/2 \\ x_2 \end{pmatrix} = \underbrace{\begin{pmatrix} b_1/2 \\ 0 \end{pmatrix}}_{\mathbf{x}^+} + \underbrace{\begin{pmatrix} 0 \\ x_2 \end{pmatrix}}_{\mathbf{x}_n}
```

**ii)** $`\mathbf{z} \in \mathcal{N}(A^T)`$: $`A^T\mathbf{z} = \mathbf{0}`$: $`\begin{pmatrix} 2 & 0 \\ 0 & 0 \end{pmatrix}\begin{pmatrix} z_1 \\ z_2 \end{pmatrix} = \begin{pmatrix} 0 \\ 0 \end{pmatrix}`$이므로 $`z_1 = 0`$, $`\mathbf{z} = \begin{pmatrix} 0 \\ z_2 \end{pmatrix}`$.

**iii)** $`A^+\mathbf{b} = A^+(\mathbf{p} + \mathbf{z}) = A^+\mathbf{p} + A^+\mathbf{z} = \mathbf{x}^+ = \begin{pmatrix} b_1/2 \\ 0 \end{pmatrix}`$

```math
= \begin{pmatrix} 1/2 & 0 \\ 0 & 0 \end{pmatrix}\begin{pmatrix} b_1 \\ b_2 \end{pmatrix}
```

```math
A^+ = \begin{pmatrix} 1/2 & 0 \\ 0 & 0 \end{pmatrix}
```

**iv)** 검증:

```math
AA^+ = \begin{pmatrix} 2 & 0 \\ 0 & 0 \end{pmatrix}\begin{pmatrix} 1/2 & 0 \\ 0 & 0 \end{pmatrix} = \begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix} = P_{\text{col}}
```

```math
A^+A = \begin{pmatrix} 1/2 & 0 \\ 0 & 0 \end{pmatrix}\begin{pmatrix} 2 & 0 \\ 0 & 0 \end{pmatrix} = \begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix} = P_{\text{row}}
```

### 5.7 대각 행렬의 유사 역행렬

```math
D = \begin{pmatrix} 2 & & \\ & 3 & \\ & & 0 \end{pmatrix}, \quad D^+ = \begin{pmatrix} 1/2 & & \\ & 1/3 & \\ & & 0 \end{pmatrix}
```

0이 아닌 대각 성분은 역수로 바꾸고, 0은 0으로 둔다.

### 5.8 분해를 통한 유사 역행렬

$`U, V`$를 직교 행렬이라 하자. $`A = UDV^T`$이면 $`V^{-T} = V`$, $`U^{-1} = U^T`$이고 다음이 성립한다:

```math
A^+ = (UDV^T)^+ = V^{-T}D^+U^{-1}
```

> **주의:** $`U, V`$가 직교 행렬이 아닌 일반 가역 행렬이면 이 공식은 $`D`$가 가역인 경우($`A^{-1} = V^{-T}D^{-1}U^{-1}`$)를 제외하고 일반적으로 성립하지 않는다. 예를 들어 $`U = I`$, $`D = \text{diag}(1, 0)`$, $`V^T = \begin{pmatrix} 1 & 1 \\ 0 & 1 \end{pmatrix}`$이면 $`A = \begin{pmatrix} 1 & 1 \\ 0 & 0 \end{pmatrix}`$, $`A^+ = \frac{1}{2}\begin{pmatrix} 1 & 0 \\ 1 & 0 \end{pmatrix}`$이지만 $`V^{-T}D^+U^{-1} = \begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix}`$이다.

**예제 (열 완전 랭크):** $`A = \begin{pmatrix} 1 \\ 1 \end{pmatrix}`$, $`\text{rank}(A) = 1 = r = n < m`$. 열 완전 랭크, 좌 역행렬이 존재한다.

$`A^+A = 1`$. $`A^+ = (A^T A)^{-1}A^T = ((1\;1)\begin{pmatrix} 1 \\ 1 \end{pmatrix})^{-1}(1\;1) = \frac{1}{2}(1\;1)`$.

**예제 (행 완전 랭크):** $`A = (1\;1)`$, $`\text{rank}(A) = 1 = m < n`$. 행 완전 랭크, 우 역행렬이 존재한다.

$`AA^+ = 1`$. $`A^+ = A^T(AA^T)^{-1} = \begin{pmatrix} 1 \\ 1 \end{pmatrix}((1\;1)\begin{pmatrix} 1 \\ 1 \end{pmatrix})^{-1} = \frac{1}{2}\begin{pmatrix} 1 \\ 1 \end{pmatrix}`$.

### 5.9 A의 중요한 작용: 행공간에서 열공간으로

```math
C(A^T) \xrightarrow{A} C(A)
```

```math
C(A) \xrightarrow{A^+} C(A^T)
```

**i)** $`\mathbf{x}_1, \mathbf{x}_2 \in C(A^T)`$, $`\mathbf{x}_1 \neq \mathbf{x}_2 \Rightarrow A\mathbf{x}_1 \neq A\mathbf{x}_2`$.

**증명:** $`A\mathbf{x}_1 = \mathbf{b}`$이고 $`A\mathbf{x}_2 = \mathbf{b}`$라 가정하자. 빼면: $`A(\mathbf{x}_1 - \mathbf{x}_2) = \mathbf{0}`$. 영공간의 정의에 의해, $`\mathbf{x}_1 - \mathbf{x}_2 \in \mathcal{N}(A)`$. 그런데 $`\mathbf{x}_1 - \mathbf{x}_2 \in C(A^T)`$. $`\mathcal{N}(A)`$와 $`C(A^T)`$는 직교하여 공통 원소가 $`\mathbf{0}`$뿐이므로(1.7절) $`\mathbf{x}_1 - \mathbf{x}_2 = \mathbf{0}`$이다. 이는 $`\mathbf{x}_1 \neq \mathbf{x}_2`$에 모순이다. 따라서 $`A\mathbf{x}_1 \neq A\mathbf{x}_2`$. $`\square`$

**ii)** $`\forall\,\mathbf{b} \in C(A)`$, $`\exists!\,\mathbf{x}^+ \in C(A^T)`$: $`A^+\mathbf{b} = \mathbf{x}^+`$. 즉 $`\mathbf{b} \in C(A)`$마다 $`A\mathbf{x}^+ = \mathbf{b}`$를 만족하는 $`\mathbf{x}^+ \in C(A^T)`$가 i)에 의해 유일하게 정해지고, $`A^+`$는 $`\mathbf{b}`$를 이 $`\mathbf{x}^+`$로 보낸다.

### 5.10 A = CR의 유사 역행렬 A^+ = R^+C^+

$`A = CR`$이 주어지고, $`C`$는 $`r`$개의 독립 열(열 완전 랭크), $`R`$는 $`r`$개의 독립 행(행 완전 랭크)을 가지면:

- $`C`$ 열 완전 랭크: $`\exists (C^T C)^{-1}`$, $`C`$의 좌 역행렬 존재: $`C^+C = I`$, $`C^+ = (C^T C)^{-1}C^T`$.
- $`R`$ 행 완전 랭크: $`\exists (RR^T)^{-1}`$, $`R`$의 우 역행렬 존재: $`RR^+ = I`$, $`R^+ = R^T(RR^T)^{-1}`$.

```math
A^+ = R^+C^+ = R^T(RR^T)^{-1}(C^T C)^{-1}C^T
```

```math
= R^T(C^T A R^T)^{-1}C^T
```

($`C^T C R R^T = C^T(CR)R^T = C^T A R^T`$이므로.)

### 5.11 예제: 5x4 행렬의 유사 역행렬

```math
A = \begin{pmatrix} -1 & 1 & 0 & 0 \\ -1 & 0 & 1 & 0 \\ 0 & -1 & 1 & 0 \\ -1 & 0 & 0 & 1 \\ 0 & -1 & 0 & 1 \end{pmatrix}_{5 \times 4}
```

행 축소 단계: $`R_2 - R_1`$, $`R_4 - R_1`$, 그 다음 $`R_3 - R_2`$, $`R_4 - R_2`$, $`R_5 - R_2`$, $`R_3`$와 $`R_5`$ 교환, $`R_4 - R_3`$, 그 다음 $`R_2 + R_3`$, $`R_1 + R_2`$, $`\times(-1)`$:

```math
R_0 = \begin{pmatrix} 1 & 0 & 0 & -1 \\ 0 & 1 & 0 & -1 \\ 0 & 0 & 1 & -1 \\ 0 & 0 & 0 & 0 \\ 0 & 0 & 0 & 0 \end{pmatrix}
```

열 1, 2, 3이 LI이다. $`\text{rank}(A) = 3`$.

```math
R = \begin{pmatrix} 1 & 0 & 0 & -1 \\ 0 & 1 & 0 & -1 \\ 0 & 0 & 1 & -1 \end{pmatrix}
```

```math
A = CR = \begin{pmatrix} -1 & 1 & 0 \\ -1 & 0 & 1 \\ 0 & -1 & 1 \\ -1 & 0 & 0 \\ 0 & -1 & 0 \end{pmatrix}\begin{pmatrix} 1 & 0 & 0 & -1 \\ 0 & 1 & 0 & -1 \\ 0 & 0 & 1 & -1 \end{pmatrix}
```

$`A^+ = (CR)^+ = R^+C^+ = R^T(C^T AR^T)^{-1}C^T`$.

계산하면 $`C^T AR^T = \begin{pmatrix} 4 & 0 & 0 \\ 0 & 4 & 0 \\ -1 & -1 & 2 \end{pmatrix}`$이다.

```math
A^+ = \frac{1}{8}\begin{pmatrix} -2 & -2 & 0 & -2 & 0 \\ 2 & 0 & -2 & 0 & -2 \\ 0 & 3 & 3 & -1 & -1 \\ 0 & -1 & -1 & 3 & 3 \end{pmatrix}
```

$`A = CR`$를 통한 사상:

```math
C(A^T) \ni \mathbf{x} \xrightarrow{R} R\mathbf{x} \xrightarrow{C} CR\mathbf{x} = A\mathbf{x} \in C(A)
```

$`R`$은 행 완전 랭크: $`\mathcal{N}(R^T) = \lbrace\mathbf{0}\rbrace`$. $`C`$는 열 완전 랭크: $`\mathcal{N}(C) = \lbrace\mathbf{0}\rbrace`$.

---

<br>

## 요약

| 개념 | 핵심 요약 |
|:-----|:-----|
| 직교 벡터 (orthogonal vectors) | $`\mathbf{v}^T\mathbf{w} = 0`$이면 피타고라스 정리 $`\Vert\mathbf{v}\Vert^2 + \Vert\mathbf{w}\Vert^2 = \Vert\mathbf{v} + \mathbf{w}\Vert^2`$이 성립한다. |
| 기본 부분 공간의 직교성 | $`\mathbb{R}^n`$에서 $`C(A^T) \perp \mathcal{N}(A)`$이고, $`\mathbb{R}^m`$에서 $`C(A) \perp \mathcal{N}(A^T)`$이다. |
| 직교 여공간 (orthogonal complement) | $`\mathbb{R}^n`$의 부분 공간 $`V`$에 대해 $`\dim V + \dim V^\perp = n`$이고, 모든 $`\mathbf{x}`$는 $`\mathbf{x} = \mathbf{x}_r + \mathbf{x}_n`$으로 분해된다. |
| 직선으로의 사영 | 사영은 $`\mathbf{p} = \frac{\mathbf{a}^T\mathbf{b}}{\mathbf{a}^T\mathbf{a}}\mathbf{a}`$이고, 사영 행렬은 $`P = \frac{\mathbf{a}\mathbf{a}^T}{\mathbf{a}^T\mathbf{a}}`$이다. |
| 부분 공간으로의 사영 | 사영은 $`\mathbf{p} = A(A^T A)^{-1}A^T\mathbf{b}`$이고, 사영 행렬 $`P = A(A^T A)^{-1}A^T`$는 $`P^2 = P = P^T`$를 만족한다. |
| $`A^T A`$ 가역성 | $`A^T A`$가 가역인 것은 $`A`$의 열이 LI인 것, 곧 $`\mathcal{N}(A) = \lbrace\mathbf{0}\rbrace`$인 것과 동치이다. |
| 최소제곱 해 | $`\hat{\boldsymbol{\alpha}} = (A^T A)^{-1}A^T\mathbf{b}`$는 $`E = \Vert A\mathbf{x} - \mathbf{b}\Vert^2`$를 최소화한다. |
| 정규 방정식 (normal equations) | $`A^T A\hat{\boldsymbol{\alpha}} = A^T\mathbf{b}`$이며, 기하, 대수, 미적분의 세 방법으로 유도된다. |
| 직선 적합 (line fitting) | $`A = \begin{pmatrix} x_1 & 1 \\ \vdots & \vdots \\ x_m & 1 \end{pmatrix}`$이면 $`A^T A = \begin{pmatrix} \sum x_i^2 & \sum x_i \\ \sum x_i & m \end{pmatrix}`$이다. |
| 포물선 적합 (parabola fitting) | $`A`$의 열은 $`(1, 1, \ldots)`$, $`(t_1, t_2, \ldots)`$, $`(t_1^2, t_2^2, \ldots)`$이다. |
| 정규직교 벡터 (orthonormal vectors) | $`\mathbf{q}_i^T\mathbf{q}_j = \delta_{ij}`$이고, 이들을 열로 하는 $`Q`$는 $`Q^T Q = I`$를 만족한다. |
| 직교 행렬 (정사각 $`Q`$) | $`Q^T Q = QQ^T = I`$, 곧 $`Q^T = Q^{-1}`$이며, 길이와 각도를 보존한다. |
| 직교 행렬의 예 | 회전, 순열, 반사($`Q = I - 2\mathbf{n}\mathbf{n}^T`$) 행렬은 직교 행렬이다. |
| 정규직교 기저로의 사영 | $`\hat{\boldsymbol{\alpha}} = Q^T\mathbf{b}`$, $`\mathbf{p} = QQ^T\mathbf{b}`$이며, $`Q`$가 정사각이면 $`P = I`$이다. |
| Gram-Schmidt 과정 | $`\mathbf{r}_1 = \mathbf{a}`$, $`\mathbf{r}_2 = \mathbf{b} - (\mathbf{b} \cdot \mathbf{q}_1)\mathbf{q}_1`$, $`\mathbf{r}_3 = \mathbf{c} - (\mathbf{c} \cdot \mathbf{q}_1)\mathbf{q}_1 - (\mathbf{c} \cdot \mathbf{q}_2)\mathbf{q}_2`$로 직교 벡터를 만들고 각각 정규화한다. |
| QR 분해 (QR factorization) | $`A = QR`$에서 $`Q`$는 정규직교 열을 갖고, $`R`$은 대각선이 양수인 상삼각 행렬이다. |
| QR을 통한 최소제곱 | $`R\hat{\boldsymbol{\alpha}} = Q^T\mathbf{b}`$는 $`R`$이 상삼각 행렬이므로 후진 대입으로 빠르게 풀린다. |
| 유사 역행렬 $`A^+`$ (pseudoinverse) | $`A^+`$는 $`C(A)`$에서 $`C(A^T)`$로 $`A`$를 역전하며, $`\mathbf{z} \in \mathcal{N}(A^T)`$이면 $`A^+\mathbf{z} = \mathbf{0}`$이다. |
| 좌 역행렬 ($`r = n < m`$) | $`A^+ = (A^T A)^{-1}A^T`$이고 $`A^+A = I`$이며, $`A^+\mathbf{b}`$는 최소제곱 해이다. |
| 우 역행렬 ($`r = m < n`$) | $`A^+ = A^T(AA^T)^{-1}`$이고 $`AA^+ = I`$이며, $`A^+\mathbf{b}`$는 최소 길이 해이다. |
| $`A^+A`$와 $`AA^+`$ | $`A^+A = P_{\text{row}}`$는 행공간으로의 사영이고, $`AA^+ = P_{\text{col}}`$은 열공간으로의 사영이다. |
| $`A = CR`$을 통한 유사 역행렬 | $`A^+ = R^+C^+ = R^T(C^T AR^T)^{-1}C^T`$이다. |

---

<br>

## 점검 문제

1. **직선으로의 사영:** $`\mathbf{b} = (2, 1, 3)`$을 $`\mathbf{a} = (1, 1, 1)`$을 지나는 직선 위로 사영할 때 $`\mathbf{p}`$, $`\mathbf{e}`$, 사영 행렬 $`P`$를 구하고, $`\mathbf{e} \perp \mathbf{a}`$임을 확인하라.

   <details>
   <summary>정답</summary>

   $`\mathbf{a}^T\mathbf{b} = 2 + 1 + 3 = 6`$, $`\mathbf{a}^T\mathbf{a} = 3`$이므로 $`\mathbf{p} = \frac{6}{3}\mathbf{a} = (2, 2, 2)`$이고 $`\mathbf{e} = \mathbf{b} - \mathbf{p} = (0, -1, 1)`$이다. $`\mathbf{e}^T\mathbf{a} = 0 - 1 + 1 = 0`$이므로 $`\mathbf{e} \perp \mathbf{a}`$이다. 사영 행렬은 $`P = \frac{\mathbf{a}\mathbf{a}^T}{\mathbf{a}^T\mathbf{a}} = \frac{1}{3}\begin{pmatrix} 1 & 1 & 1 \\ 1 & 1 & 1 \\ 1 & 1 & 1 \end{pmatrix}`$이다.

   </details>

2. **네 부분 공간의 차원:** $`A`$가 랭크 2인 $`3 \times 5`$ 행렬일 때 네 기본 부분 공간의 차원을 구하고, 어느 두 부분 공간이 어느 공간에서 직교 여공간을 이루는지 쓰라.

   <details>
   <summary>정답</summary>

   $`m = 3`$, $`n = 5`$, $`r = 2`$이다. 행공간 $`C(A^T)`$와 열공간 $`C(A)`$의 차원은 2이고, 영공간 $`\mathcal{N}(A)`$의 차원은 $`n - r = 3`$, 좌영 공간 $`\mathcal{N}(A^T)`$의 차원은 $`m - r = 1`$이다. $`C(A^T)`$와 $`\mathcal{N}(A)`$는 $`\mathbb{R}^5`$에서 직교 여공간이고($`2 + 3 = 5`$), $`C(A)`$와 $`\mathcal{N}(A^T)`$는 $`\mathbb{R}^3`$에서 직교 여공간이다($`2 + 1 = 3`$).

   </details>

3. **최소제곱 직선:** 점 $`(0, 1)`$, $`(1, 1)`$, $`(2, 4)`$에 가장 가까운 직선 $`\hat{y} = \alpha_1 + \alpha_2 x`$를 정규 방정식으로 구하고, 오차 벡터 $`\mathbf{e}`$가 $`A`$의 두 열에 수직임을 확인하라.

   <details>
   <summary>정답</summary>

   $`A = \begin{pmatrix} 1 & 0 \\ 1 & 1 \\ 1 & 2 \end{pmatrix}`$, $`\mathbf{b} = (1, 1, 4)`$이다. $`A^T A = \begin{pmatrix} 3 & 3 \\ 3 & 5 \end{pmatrix}`$, $`A^T\mathbf{b} = (6, 9)`$이므로 $`\hat{\boldsymbol{\alpha}} = \frac{1}{6}\begin{pmatrix} 5 & -3 \\ -3 & 3 \end{pmatrix}\begin{pmatrix} 6 \\ 9 \end{pmatrix} = \begin{pmatrix} 1/2 \\ 3/2 \end{pmatrix}`$이고, 최적 직선은 $`\hat{y} = \frac{1}{2} + \frac{3}{2}x`$이다. $`\mathbf{p} = A\hat{\boldsymbol{\alpha}} = (0.5, 2, 3.5)`$, $`\mathbf{e} = \mathbf{b} - \mathbf{p} = (0.5, -1, 0.5)`$이며, $`A^T\mathbf{e} = (0.5 - 1 + 0.5, \; 0 - 1 + 1) = (0, 0)`$이므로 $`\mathbf{e}`$는 두 열에 수직이다.

   </details>

4. **Gram-Schmidt와 QR:** $`\mathbf{a}_1 = (1, 1, 0)`$, $`\mathbf{a}_2 = (1, 0, 1)`$에 Gram-Schmidt 과정을 적용하여 $`\mathbf{q}_1, \mathbf{q}_2`$를 구하고, $`A = (\mathbf{a}_1 \; \mathbf{a}_2) = QR`$의 $`R`$을 쓰라.

   <details>
   <summary>정답</summary>

   $`\mathbf{r}_1 = \mathbf{a}_1`$, $`\|\mathbf{r}_1\| = \sqrt{2}`$이므로 $`\mathbf{q}_1 = \frac{1}{\sqrt{2}}(1, 1, 0)`$이다. $`\mathbf{a}_2^T\mathbf{q}_1 = 1/\sqrt{2}`$이므로 $`\mathbf{r}_2 = \mathbf{a}_2 - \frac{1}{\sqrt{2}}\mathbf{q}_1 = (1, 0, 1) - (1/2, 1/2, 0) = (1/2, -1/2, 1)`$이고, $`\|\mathbf{r}_2\| = \sqrt{3/2} = \sqrt{6}/2`$이므로 $`\mathbf{q}_2 = \frac{1}{\sqrt{6}}(1, -1, 2)`$이다. $`R = Q^T A = \begin{pmatrix} \mathbf{q}_1^T\mathbf{a}_1 & \mathbf{q}_1^T\mathbf{a}_2 \\ 0 & \mathbf{q}_2^T\mathbf{a}_2 \end{pmatrix} = \begin{pmatrix} \sqrt{2} & 1/\sqrt{2} \\ 0 & \sqrt{6}/2 \end{pmatrix}`$이다.

   </details>

5. **종속 열과 유사 역행렬:** 3.9절의 $`A = \begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}`$와 $`\mathbf{b} = (1, 3)`$에 대해 $`A = CR`$을 이용하여 $`A^+`$를 구하고, $`\hat{\boldsymbol{\alpha}} = A^+\mathbf{b}`$와 $`A\hat{\boldsymbol{\alpha}}`$를 구하라.

   <details>
   <summary>정답</summary>

   $`C = (1, 1)^T`$, $`R = (1 \;\; 1)`$이다. $`C^+ = (C^T C)^{-1}C^T = \frac{1}{2}(1 \;\; 1)`$, $`R^+ = R^T(RR^T)^{-1} = \frac{1}{2}(1, 1)^T`$이므로 $`A^+ = R^+C^+ = \frac{1}{4}\begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix}`$이다. $`\hat{\boldsymbol{\alpha}} = A^+\mathbf{b} = \frac{1}{4}(4, 4) = (1, 1)`$이고 $`A\hat{\boldsymbol{\alpha}} = (2, 2) = \mathbf{p}`$이다. $`\hat{\boldsymbol{\alpha}}`$는 행공간 $`\text{span}\lbrace(1, 1)\rbrace`$에 있으므로 $`\alpha_1 + \alpha_2 = 2`$를 만족하는 해 가운데 길이가 가장 짧다.

   </details>
