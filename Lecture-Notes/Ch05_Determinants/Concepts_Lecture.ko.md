# 5장 — 행렬식

[레포지토리 안내](../../README.ko.md) | [English](Concepts_Lecture.md) | [한국어](Concepts_Lecture.ko.md)

> **최종 수정일:** 2026-12-29
>
> Introduction to Linear Algebra, Strang, Ch 5

> **학습 목표:**
> 1. 여인수 전개와 성질을 이용하여 행렬식을 계산할 수 있다
> 2. 행렬식의 세 가지 핵심 성질을 적용할 수 있다
> 3. Cramer 법칙을 사용하여 연립 방정식을 풀 수 있다

---

<br>

## 목차

- [1. 행렬식 (개요)](#1-행렬식-개요)
  - [1.1 장 구성](#11-장-구성)
  - [1.2 핵심 개념](#12-핵심-개념)
  - [1.3 유용한 공식 (미리보기)](#13-유용한-공식-미리보기)
- [2. 3x3 행렬식과 여인수](#2-3x3-행렬식과-여인수)
  - [2.1 행렬식의 정의](#21-행렬식의-정의)
  - [2.2 2x2 행렬식](#22-2x2-행렬식)
  - [2.3 행 교환은 부호를 바꾼다](#23-행-교환은-부호를-바꾼다)
  - [2.4 각 행에 대한 행렬식의 선형성](#24-각-행에-대한-행렬식의-선형성)
  - [2.5 3x3 행렬식](#25-3x3-행렬식)
  - [2.6 3x3 행렬식의 6개 항 (순열 접근법)](#26-3x3-행렬식의-6개-항-순열-접근법)
  - [2.7 여인수와 역행렬 공식](#27-여인수와-역행렬-공식)
  - [2.8 행 i를 따른 여인수 전개 공식](#28-행-i를-따른-여인수-전개-공식)
  - [2.9 여인수를 이용한 역행렬 공식](#29-여인수를-이용한-역행렬-공식)
  - [2.10 예제: 여인수를 이용한 3x3 역행렬](#210-예제-여인수를-이용한-3x3-역행렬)
  - [2.11 4x4 행렬식](#211-4x4-행렬식)
  - [2.12 스칼라 곱과 행렬식](#212-스칼라-곱과-행렬식)
- [3. 행렬식의 계산과 활용](#3-행렬식의-계산과-활용)
  - [3.1 유용한 성질들](#31-유용한-성질들)
  - [3.2 삼각 행렬과 대각 행렬의 행렬식](#32-삼각-행렬과-대각-행렬의-행렬식)
  - [3.3 det(A^T) = det(A)](#33-detat--deta)
  - [3.4 소거 행렬과 행렬식](#34-소거-행렬과-행렬식)
  - [3.5 스케일링 행렬](#35-스케일링-행렬)
  - [3.6 기본 행렬](#36-기본-행렬)
  - [3.7 곱의 법칙: det(AB) = det(A) det(B)](#37-곱의-법칙-detab--deta-detb)
  - [3.8 직교 행렬](#38-직교-행렬)
  - [3.9 피벗을 이용한 행렬식](#39-피벗을-이용한-행렬식)
  - [3.10 역행렬의 행렬식](#310-역행렬의-행렬식)
  - [3.11 det(A+B)는 det(A) + det(B)가 아니다](#311-detab는-deta--detb가-아니다)
  - [3.12 단일 행에 대한 선형성](#312-단일-행에-대한-선형성)
  - [3.13 det(A) = det(A^T)의 증명](#313-deta--detat의-증명)
  - [3.14 Cramer 법칙](#314-cramer-법칙)
- [4. 행렬식에 의한 넓이와 부피](#4-행렬식에-의한-넓이와-부피)
  - [4.1 2D에서의 평행사변형](#41-2d에서의-평행사변형)
  - [4.2 평행사변형의 넓이](#42-평행사변형의-넓이)
  - [4.3 3D에서의 기울어진 상자](#43-3d에서의-기울어진-상자)
  - [4.4 삼각형의 넓이](#44-삼각형의-넓이)
  - [4.5 외적 (Cross Product)](#45-외적-cross-product)
  - [4.6 평행사변형 넓이의 기하학적 증명](#46-평행사변형-넓이의-기하학적-증명)
  - [4.7 상자의 부피](#47-상자의-부피)
  - [4.8 예제: 단위 정육면체와 축 정렬 상자](#48-예제-단위-정육면체와-축-정렬-상자)
- [요약](#요약)
- [점검 문제](#점검-문제)

---

<br>

## 1. 행렬식 (개요)

### 1.1 장 구성

- 교재 5.1절의 $`3 \times 3`$ 행렬식과 여인수(cofactor)는 2절에서 다룬다.
- 교재 5.2절의 행렬식의 계산과 활용은 3절에서 다룬다.
- 교재 5.3절의 행렬식에 의한 넓이와 부피는 4절에서 다루며, 기하학과 선형대수를 연결한다.

### 1.2 핵심 개념

$`A`$를 정사각 행렬이라 하자.

- $`\det(A) = 0`$이면 $`A`$는 **역행렬이 존재하지 않는다(not invertible)**. 역도 성립한다.
  - $`\Longleftrightarrow`$ $`A`$는 **특이 행렬(singular)** 이다.
  - $`\Longleftrightarrow`$ $`A`$는 **종속인 열(dependent columns)** 을 가진다.

### 1.3 유용한 공식 (미리보기)

1. $`PA = LU`$

```math
\det(PA) = \det(P)\det(A) = \pm\det(A)
```

```math
\det(LU) = \underbrace{\det(L)}_{=1}\det(U) = \text{U에서 피벗들의 곱}
```

2. 여인수를 이용한 역행렬 공식:

```math
A^{-1} = \frac{1}{\det(A)}\,C^T, \qquad (A^{-1})_{ij} = \frac{C_{ji}}{\det(A)} \quad (C_{ji}\text{는 } A_{ji}\text{의 여인수})
```

---

<br>

## 2. 3x3 행렬식과 여인수

### 2.1 행렬식의 정의

**행렬식(determinant)** 은 정사각 행렬에 대응하는 스칼라 값으로, $`\det(A)`$ 또는 $`|A|`$로 표기한다.

### 2.2 2x2 행렬식

**공식:** $`A = \begin{pmatrix} a & b \\ c & d \end{pmatrix}`$의 행렬식은:

```math
\det(A) = ad - bc
```

**예제:**

```math
\det\begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix} = 1, \qquad \det\begin{pmatrix} a & b \\ c & d \end{pmatrix} = ad - bc
```

```math
\det\begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix} = -1, \qquad \det\begin{pmatrix} c & d \\ a & b \end{pmatrix} = bc - ad
```

```math
\det\begin{pmatrix} b & a \\ d & c \end{pmatrix} = bc - ad
```

**관찰:** 두 행을 교환하면 행렬식의 부호가 바뀐다 (두 열을 교환하는 경우에도 마찬가지).

**특이 행렬의 경우:**

```math
\det\begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix} = 0
```

```math
\det\begin{pmatrix} a & b \\ 2a & 2b \end{pmatrix} = 2ab - 2ab = 0
```

$`b \neq 0`$이면 $`ax + by = e`$와 $`2ax + 2by = f`$의 기울기는 모두 $`-a/b`$로 같다($`b = 0`$이면 둘 다 수직선이다). 따라서 두 직선은 평행하거나($`f \neq 2e`$) 일치한다($`f = 2e`$).

$`\det A = 0`$은 $`A`$의 열들이 **선형독립이 아님(not linearly independent)** 을 뜻한다. 즉 $`N(A) \neq \lbrace\mathbf{0}\rbrace`$이다.

**특이 행렬 예제:**

```math
\text{특이 행렬 } \begin{pmatrix} a & 2a \\ c & 2c \end{pmatrix} \text{의 행렬식} = 0
```

### 2.3 행 교환은 부호를 바꾼다

**성질:** 행 (또는 열) 교환은 행렬식의 부호를 바꾼다.

```math
PA = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}\begin{pmatrix} a & b \\ c & d \end{pmatrix} = \begin{pmatrix} c & d \\ a & b \end{pmatrix}
```

```math
\det(PA) = bc - ad = -\det(A)
```

### 2.4 각 행에 대한 행렬식의 선형성

$`\begin{pmatrix} xa + ye & xb + yf \\ c & d \end{pmatrix}`$의 행렬식은:

```math
d(xa + ye) - c(xb + yf) = x(ad - bc) + y(de - cf)
```

이는 첫째 행에 대한 선형성을 보여준다.

> **참고:** $`3 \times 3`$ 행렬식의 $`3! = 6`$개 항은 1행 원소에 따라 3개의 묶음으로 나뉘며, 각 묶음은 1행 원소와 그 여인수의 곱이다(2.7절). 모든 여인수를 모은 행렬을 전치하여 $`\det(A)`$로 나누면 $`A^{-1}`$을 얻는다(2.9절).

> **핵심:** 행렬식의 세 가지 핵심 성질은 $`\det(I) = 1`$, 행 교환에 따른 부호 반전(2.3절), 각 행에 대한 선형성(이 절과 3.12절)이다. 행렬식의 다른 성질은 모두 이 세 가지에서 유도된다.

### 2.5 3x3 행렬식

$`3 \times 3`$ 행렬의 행렬식은 $`3! = 6`$개의 항을 가진다. 각 항은 각 행(과 각 열)에서 원소를 하나씩 고른 곱이며, 1행에서 3가지, 2행에서 2가지, 3행에서 1가지를 고를 수 있으므로 $`3 \times 2 \times 1 = 6`$개의 항이 생긴다.

**순열 행렬(permutation matrix)과 그 행렬식:**

$`I_{3 \times 3}`$에서 시작:

```math
\det\begin{pmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \\ 0 & 0 & 1 \end{pmatrix} = 1 \xrightarrow{C_1 \leftrightarrow C_2} \det\begin{pmatrix} 0 & 1 & 0 \\ 1 & 0 & 0 \\ 0 & 0 & 1 \end{pmatrix} = -1
```

```math
\xrightarrow{R_2 \leftrightarrow R_3} \det\begin{pmatrix} 0 & 1 & 0 \\ 0 & 0 & 1 \\ 1 & 0 & 0 \end{pmatrix} = 1 \xrightarrow{C_2 \leftrightarrow C_3} \det\begin{pmatrix} 0 & 0 & 1 \\ 0 & 1 & 0 \\ 1 & 0 & 0 \end{pmatrix} = -1
```

```math
\xrightarrow{R_2 \leftrightarrow R_3} \det\begin{pmatrix} 0 & 0 & 1 \\ 1 & 0 & 0 \\ 0 & 1 & 0 \end{pmatrix} = 1 \xrightarrow{R_1 \leftrightarrow R_2} \det\begin{pmatrix} 1 & 0 & 0 \\ 0 & 0 & 1 \\ 0 & 1 & 0 \end{pmatrix} = -1
```

**핵심 성질:** 행 (또는 열) 교환은 $`\det(A)`$에 $`-1`$을 곱한다.

### 2.6 3x3 행렬식의 6개 항 (순열 접근법)

$`A = \begin{pmatrix} a & b & c \\ p & q & r \\ x & y & z \end{pmatrix}`$에서, 6개의 순열 행렬이 각각 하나의 항을 선택한다:

| 순열 행렬 | $`\det(P)`$ | 선택된 원소 | 항 |
|:---|:---:|:---|:---:|
| $`\begin{pmatrix} 1&0&0\\0&1&0\\0&0&1 \end{pmatrix}`$ | $`+1`$ | $`a, q, z`$ | $`+aqz`$ |
| $`\begin{pmatrix} 0&1&0\\1&0&0\\0&0&1 \end{pmatrix}`$ | $`-1`$ | $`b, p, z`$ | $`-bpz`$ |
| $`\begin{pmatrix} 0&1&0\\0&0&1\\1&0&0 \end{pmatrix}`$ | $`+1`$ | $`b, r, x`$ | $`+brx`$ |
| $`\begin{pmatrix} 0&0&1\\0&1&0\\1&0&0 \end{pmatrix}`$ | $`-1`$ | $`c, q, x`$ | $`-cqx`$ |
| $`\begin{pmatrix} 0&0&1\\1&0&0\\0&1&0 \end{pmatrix}`$ | $`+1`$ | $`c, p, y`$ | $`+cpy`$ |
| $`\begin{pmatrix} 1&0&0\\0&0&1\\0&1&0 \end{pmatrix}`$ | $`-1`$ | $`a, r, y`$ | $`-ary`$ |

*표 1. 여섯 순열 행렬이 고르는 원소와 행렬식의 항*

**대각선 방법 (사뤼스 법칙, Sarrus' Rule):** 행렬 옆에 처음 두 열을 다시 적고, 대각선을 따라 곱을 취한다(아래로 = 양, 위로 = 음). 이 방법은 $`3 \times 3`$ 행렬에만 성립하며, $`4 \times 4`$ 이상에는 쓸 수 없다.

**6개 항의 결합:**

```math
\det A = aqz - bpz + brx - cqx + cpy - ary
```

**첫째 행 원소 $`a, b, c`$로 모으기:**

```math
\det A = a(qz - ry) - b(pz - rx) + c(py - qx)
```

**부분 행렬의 행렬식 (2.11절의 $`4 \times 4`$ 예제에서 사용):**

```math
A_1 = (2), \quad \det(A_1) = 2
```

```math
A_2 = \begin{pmatrix} 2 & -1 \\ -1 & 2 \end{pmatrix}, \quad \det(A_2) = 4 - 1 = 3
```

```math
A_3 = \begin{pmatrix} 2 & -1 & 0 \\ -1 & 2 & -1 \\ 0 & -1 & 2 \end{pmatrix}, \quad \det(A_3) = 8 - 2 - 2 = 4
```

### 2.7 여인수와 역행렬 공식

$`3 \times 3`$ 행렬 $`A = \begin{pmatrix} a & b & c \\ p & q & r \\ x & y & z \end{pmatrix}`$에 대해:

```math
\det(A) = a(qz - ry) - b(pz - rx) + c(py - qx)
```

$`\det(A)`$는 $`2 \times 2`$ 행렬식을 이용하여 계산됨을 관찰할 수 있다:

```math
\det\begin{pmatrix} q & r \\ y & z \end{pmatrix}, \quad \det\begin{pmatrix} p & r \\ x & z \end{pmatrix}, \quad \det\begin{pmatrix} p & q \\ x & y \end{pmatrix}
```

따라서 행렬식은 다음과 같이 쓸 수 있다:

```math
\det(A) = a \det\begin{pmatrix} q & r \\ y & z \end{pmatrix} + b\left(-\det\begin{pmatrix} p & r \\ x & z \end{pmatrix}\right) + c \det\begin{pmatrix} p & q \\ x & y \end{pmatrix}
```

여기서 $`a, b, c`$는 **인수** (1행의 원소)이고, 부호를 붙인 $`2 \times 2`$ 행렬식은 $`a, b, c`$에 대한 **여인수(cofactor)** 이다:

| 원소 | 여인수 |
|:------|:---------|
| $`A_{11} = a`$ | $`C_{11} = +\det\begin{pmatrix} q & r \\ y & z \end{pmatrix}`$ |
| $`A_{12} = b`$ | $`C_{12} = -\det\begin{pmatrix} p & r \\ x & z \end{pmatrix}`$ |
| $`A_{13} = c`$ | $`C_{13} = +\det\begin{pmatrix} p & q \\ x & y \end{pmatrix}`$ |

*표 2. 1행 원소와 그 여인수*

### 2.8 행 i를 따른 여인수 전개 공식

$`(i,j)`$ 여인수 $`C_{ij}`$를 구하려면 **$`A`$에서 행 $`i`$와 열 $`j`$를 제거**하고, 남은 행렬의 행렬식에 부호 $`(-1)^{i+j}`$를 곱한다:

```math
C_{ij} = (-1)^{i+j} \det\bigl(\text{남은 } (n{-}1) \times (n{-}1) \text{ 행렬}\bigr)
```

**행 $`i`$를 따른 여인수 전개 공식:**

```math
\det A = A_{i1}C_{i1} + A_{i2}C_{i2} + \cdots + A_{in}C_{in}
```

$`C_{ij}`$는 $`\det(A)`$에서 $`A_{ij}`$를 포함하는 모든 항을 모은 뒤 $`A_{ij}`$로 묶어 냈을 때 남는 계수이다.

**예제: $`2 \times 2`$ 행렬의 여인수**

$`A = \begin{pmatrix} a & b \\ c & d \end{pmatrix}`$가 주어지면, 여인수는:

```math
A_{11} = a \to C_{11} = d, \quad A_{12} = b \to C_{12} = -c
```

```math
A_{21} = c \to C_{21} = -b, \quad A_{22} = d \to C_{22} = a
```

$`A`$의 **여인수 행렬(cofactor matrix)** 은:

```math
C = \begin{pmatrix} d & -c \\ -b & a \end{pmatrix}
```

### 2.9 여인수를 이용한 역행렬 공식

$`2 \times 2`$ 경우의 검증:

```math
AC^T = \begin{pmatrix} a & b \\ c & d \end{pmatrix}\begin{pmatrix} d & -b \\ -c & a \end{pmatrix} = \begin{pmatrix} ad - bc & 0 \\ 0 & ad - bc \end{pmatrix} = (ad - bc)\begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix} = \det(A) \cdot I
```

따라서:

```math
A \cdot \frac{C^T}{\det(A)} = I
```

```math
\boxed{A^{-1} = \frac{1}{\det(A)} C^T}
```

**중요 사항:**

- $`A^{-1}`$이 존재하려면, $`\det(A)`$는 **0이 아니어야** 한다.
- $`A^{-1}`$의 모든 원소는 두 행렬식의 비(ratio)이다:

```math
(A^{-1})_{ij} = \frac{(C^T)_{ij}}{\det(A)} = \frac{C_{ji}}{\det(A)}
```

- $`C^T = \text{adj}(A)`$는 $`A`$의 **수반 행렬(adjugate matrix)** 이다.

**일반 공식:**

```math
AC^T = \begin{pmatrix} \det(A) & & \\ & \ddots & \\ & & \det(A) \end{pmatrix} = \det(A) \cdot I
```

### 2.10 예제: 여인수를 이용한 3x3 역행렬

```math
A = \begin{pmatrix} 1 & 1 & 1 \\ 0 & 1 & 1 \\ 0 & 0 & 1 \end{pmatrix}, \quad \det(A) = 1
```

**행 축소** $`(A | I) \to (I | A^{-1})`$ 사용:

```math
\begin{pmatrix} 1 & 1 & 1 & | & 1 & 0 & 0 \\ 0 & 1 & 1 & | & 0 & 1 & 0 \\ 0 & 0 & 1 & | & 0 & 0 & 1 \end{pmatrix} \xrightarrow{R_1 - R_2,\; R_2 - R_3} \begin{pmatrix} 1 & 0 & 0 & | & 1 & -1 & 0 \\ 0 & 1 & 0 & | & 0 & 1 & -1 \\ 0 & 0 & 1 & | & 0 & 0 & 1 \end{pmatrix}
```

```math
A^{-1} = \begin{pmatrix} 1 & -1 & 0 \\ 0 & 1 & -1 \\ 0 & 0 & 1 \end{pmatrix}
```

**여인수 공식 사용:**

```math
A^{-1} = \frac{1}{\det(A)} C^T = \begin{pmatrix} 1 & 0 & 0 \\ -1 & 1 & 0 \\ 0 & -1 & 1 \end{pmatrix}^T
```

모든 여인수 계산:

```math
C_{11} = \det\begin{pmatrix} 1 & 1 \\ 0 & 1 \end{pmatrix} = 1, \quad C_{12} = -\det\begin{pmatrix} 0 & 1 \\ 0 & 1 \end{pmatrix} = 0, \quad C_{13} = \det\begin{pmatrix} 0 & 1 \\ 0 & 0 \end{pmatrix} = 0
```

```math
C_{21} = -\det\begin{pmatrix} 1 & 1 \\ 0 & 1 \end{pmatrix} = -1, \quad C_{22} = \det\begin{pmatrix} 1 & 1 \\ 0 & 1 \end{pmatrix} = 1, \quad C_{23} = -\det\begin{pmatrix} 1 & 1 \\ 0 & 0 \end{pmatrix} = 0
```

```math
C_{31} = \det\begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix} = 0, \quad C_{32} = -\det\begin{pmatrix} 1 & 1 \\ 0 & 1 \end{pmatrix} = -1, \quad C_{33} = \det\begin{pmatrix} 1 & 1 \\ 0 & 1 \end{pmatrix} = 1
```

### 2.11 4x4 행렬식

$`A_4 \in \mathbb{R}^{4 \times 4}`$의 행렬식은 $`4! = 4 \cdot 3 \cdot 2 \cdot 1 = 24`$개의 항을 가진다.

**예제:**

```math
A_4 = \begin{pmatrix} 2 & -1 & 0 & 0 \\ -1 & 2 & -1 & 0 \\ 0 & -1 & 2 & -1 \\ 0 & 0 & -1 & 2 \end{pmatrix}
```

1행을 따른 여인수 전개:

```math
\det(A_4) = 2 \det\begin{pmatrix} 2 & -1 & 0 \\ -1 & 2 & -1 \\ 0 & -1 & 2 \end{pmatrix} + (-1)(-1)\det\begin{pmatrix} -1 & -1 & 0 \\ 0 & 2 & -1 \\ 0 & -1 & 2 \end{pmatrix}
```

```math
= 2 \cdot 4 + 1 \cdot (-3) = 5
```

- 첫 항의 값 $`2`$는 $`(A_4)_{11}`$에서 나온다.
- 둘째 항의 첫 번째 $`-1`$은 $`(A_4)_{12}`$에서 나오고, 두 번째 $`-1`$은 부호 $`(-1)^{1+2}`$이다.

**부호 규칙:** 여인수에는 $`(-1)^{i+j}`$를 곱하므로, 원소 $`A_{ij}`$의 $`i + j`$가 홀수이면 음부호가 붙는다.

**$`2 \times 2`$ 경우:**

```math
\det\begin{pmatrix} a & b \\ c & d \end{pmatrix} = \det\begin{pmatrix} a & \\ & d \end{pmatrix} + \det\begin{pmatrix} & b \\ c & \end{pmatrix} = ad - bc
```

### 2.12 스칼라 곱과 행렬식

**$`2 \times 2`$ 경우:**

```math
A = \begin{pmatrix} a & b \\ c & d \end{pmatrix}, \quad \det(A) = ad - bc
```

```math
2A = \begin{pmatrix} 2a & 2b \\ 2c & 2d \end{pmatrix}, \quad \det(2A) = (2a)(2d) - (2b)(2c) = 2^2(ad - bc) = 4\det(A)
```

```math
3A = \begin{pmatrix} 3a & 3b \\ 3c & 3d \end{pmatrix}, \quad \det(3A) = 3^2(ad - bc) = 9\det(A)
```

```math
\alpha A = \begin{pmatrix} \alpha a & \alpha b \\ \alpha c & \alpha d \end{pmatrix}, \quad \det(\alpha A) = \alpha^2 \det(A)
```

**$`3 \times 3`$ 경우:**

```math
A = \begin{pmatrix} a & b & c \\ p & q & r \\ x & y & z \end{pmatrix}, \quad \det(A) = a(qz - ry) - b(pz - rx) + c(py - qx)
```

```math
\det(2A) = 2a(2q \cdot 2z - 2r \cdot 2y) - 2b(2p \cdot 2z - 2r \cdot 2x) + 2c(2p \cdot 2y - 2q \cdot 2x) = 2^3 \det(A)
```

```math
\det(\alpha A) = \alpha^3 \det(A)
```

**$`A \in \mathbb{R}^{n \times n}`$에 대한 일반 공식:**

```math
\boxed{\det(\alpha A) = \alpha^n \det(A)}
```

---

<br>

## 3. 행렬식의 계산과 활용

### 3.1 유용한 성질들

1. $`\det(A^T) = \det(A)`$이다.
2. $`\det(AB) = \det(A)\det(B)`$이다.
3. 직교 행렬 $`Q`$는 $`|\det(Q)| = 1`$이다.
4. 소거 행렬은 $`\det(E) = 1`$이므로 $`\det(EA) = \det(E)\det(A) = \det(A)`$이다.

   예: $`E = \begin{pmatrix} 1 & & \\ a & 1 & \\ b & c & 1 \end{pmatrix}`$이면 $`|E| = 1`$이다.

5. **Cramer 법칙(Cramer's rule)** 은 행렬식의 비를 이용하여 $`\mathbf{x} = A^{-1}\mathbf{b}`$를 구하며, 느린 방법이다.
6. $`\det(A) = \pm(\text{피벗들의 곱})`$이며, 피벗은 $`PA = LU`$의 $`U`$에서 얻는다.
7. **큰 공식(big formula)** 은 $`n!`$개의 순열에서 나온 $`n!`$개의 항을 가지며, $`n > 3`$이면 매우 느리다.

#### 행렬식이 알려주는 것

1. 가역 행렬은 $`\det(A) \neq 0`$이다.
2. 특이 행렬은 $`\det(A) = 0`$이다.
3. $`\lambda`$를 고유값 (eigenvalue), $`\mathbf{x}`$를 고유벡터 (eigenvector)라 하면 $`A\mathbf{x} = \lambda \mathbf{x}`$이므로 다음이 성립한다:

```math
\Rightarrow (A - \lambda I)\mathbf{x} = \mathbf{0}
```

$`\mathbf{x}`$가 영벡터가 아니므로, $`A - \lambda I`$는 특이 행렬이고:

```math
\det(A - \lambda I) = 0
```

이것이 $`\lambda`$에 대한 방정식이 된다.

### 3.2 삼각 행렬과 대각 행렬의 행렬식

**상삼각 행렬 (upper triangular):**

```math
\det\begin{pmatrix} a & b & c \\ 0 & q & r \\ 0 & 0 & z \end{pmatrix} = aqz
```

**대각 행렬 (diagonal):**

```math
\det\begin{pmatrix} a & & \\ & q & \\ & & z \end{pmatrix} = aqz
```

대각 원소들을 곱하기만 하면 행렬식을 구할 수 있다.

### 3.3 det(A^T) = det(A)

$`A`$를 전치하면, 행렬식 공식은 같은 결과를 준다.

**예제:** $`A \in \mathbb{R}^{3 \times 3}`$

```math
A = \begin{pmatrix} a & b & c \\ p & q & r \\ x & y & z \end{pmatrix} \Rightarrow \det(A) = aqz + brx + cpy - cqx - ary - bpz
```

```math
= a(qz - ry) - b(pz - rx) + c(py - qx)
```

```math
A^T = \begin{pmatrix} a & p & x \\ b & q & y \\ c & r & z \end{pmatrix} \Rightarrow \det(A^T) = aqz + pyc + xbr - xqc - ayr - pbz
```

```math
= a(qz - yr) - b(pz - xr) + c(py - xq)
```

두 식이 동일하므로, $`\det(A^T) = \det(A)`$가 확인된다.

### 3.4 소거 행렬과 행렬식

**예제:**

```math
A = \begin{pmatrix} 1 & 1 & 1 \\ 2 & 4 & 5 \\ 0 & 4 & 0 \end{pmatrix}
```

$`R_2 - 2R_1`$ 적용:

```math
\begin{pmatrix} 1 & 1 & 1 \\ 0 & 2 & 3 \\ 0 & 4 & 0 \end{pmatrix} = \underbrace{\begin{pmatrix} 1 & 0 & 0 \\ -2 & 1 & 0 \\ 0 & 0 & 1 \end{pmatrix}}_{E_{21}} \underbrace{\begin{pmatrix} 1 & 1 & 1 \\ 2 & 4 & 5 \\ 0 & 4 & 0 \end{pmatrix}}_{A}
```

행렬식 계산:

```math
\det(A) = 8 - 20 = -12
```

```math
\det(E_{21}A) = -12
```

```math
\det(E_{21}) = 1
```

$`\det(E_{21}A) = \det(E_{21})\det(A) = \det(A) = -12`$임을 관찰할 수 있다.

**$`U`$까지의 완전 소거:**

```math
A = \begin{pmatrix} 1 & 1 & 1 \\ 2 & 4 & 5 \\ 0 & 4 & 0 \end{pmatrix} \xrightarrow{R_2 - 2R_1} \begin{pmatrix} 1 & 1 & 1 \\ 0 & 2 & 3 \\ 0 & 4 & 0 \end{pmatrix} \xrightarrow{R_3 - 2R_2} \begin{pmatrix} 1 & 1 & 1 \\ 0 & 2 & 3 \\ 0 & 0 & -6 \end{pmatrix} = U
```

```math
E_{21} = \begin{pmatrix} 1 & 0 & 0 \\ -2 & 1 & 0 \\ 0 & 0 & 1 \end{pmatrix}, \quad E_{32} = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \\ 0 & -2 & 1 \end{pmatrix}
```

```math
\det(E_{21}) = 1, \quad \det(E_{32}) = 1, \quad \det(U) = -12
```

```math
\det(U) = \det(E_{32}E_{21}A) = \det(E_{32})\det(E_{21}A) = \det(E_{32})\det(E_{21})\det(A) = \det(A)
```

**$`U^{-1}`$를 구하기 위한 후진 대입:**

$`(U|I)`$에서 시작:

```math
\begin{pmatrix} 1 & 1 & 1 & | & 1 & 0 & 0 \\ 0 & 2 & 3 & | & 0 & 1 & 0 \\ 0 & 0 & -6 & | & 0 & 0 & 1 \end{pmatrix}
```

1단계: $`R_2' = R_2/2`$, $`S_2 = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 1/2 & 0 \\ 0 & 0 & 1 \end{pmatrix}`$ 사용

```math
\begin{pmatrix} 1 & 1 & 1 & | & 1 & 0 & 0 \\ 0 & 1 & 3/2 & | & 0 & 1/2 & 0 \\ 0 & 0 & -6 & | & 0 & 0 & 1 \end{pmatrix}
```

2단계: $`R_1 - R_2`$, $`E_{12} = \begin{pmatrix} 1 & -1 & 0 \\ 0 & 1 & 0 \\ 0 & 0 & 1 \end{pmatrix}`$ 사용

```math
\begin{pmatrix} 1 & 0 & -1/2 & | & 1 & -1/2 & 0 \\ 0 & 1 & 3/2 & | & 0 & 1/2 & 0 \\ 0 & 0 & -6 & | & 0 & 0 & 1 \end{pmatrix}
```

3단계: $`R_3' = -R_3/6`$, $`S_3 = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 1 & 0 \\ 0 & 0 & -1/6 \end{pmatrix}`$ 사용

```math
\begin{pmatrix} 1 & 0 & -1/2 & | & 1 & -1/2 & 0 \\ 0 & 1 & 3/2 & | & 0 & 1/2 & 0 \\ 0 & 0 & 1 & | & 0 & 0 & -1/6 \end{pmatrix}
```

4단계: $`R_1' = R_1 + \frac{1}{2}R_3`$ 및 $`R_2' = R_2 - \frac{3}{2}R_3`$, $`E_{13}`$과 $`E_{23}`$ 사용:

```math
E_{13} = \begin{pmatrix} 1 & 0 & 1/2 \\ 0 & 1 & 0 \\ 0 & 0 & 1 \end{pmatrix}, \quad E_{23} = \begin{pmatrix} 1 & 0 & 0 \\ 0 & 1 & -3/2 \\ 0 & 0 & 1 \end{pmatrix}
```

```math
\begin{pmatrix} 1 & 0 & 0 & | & 1 & -1/2 & -1/12 \\ 0 & 1 & 0 & | & 0 & 1/2 & +1/4 \\ 0 & 0 & 1 & | & 0 & 0 & -1/6 \end{pmatrix} = (I | U^{-1})
```

따라서: $`E_{23}E_{13}S_3E_{12}S_2 \cdot U = I`$

```math
U = S_2^{-1}E_{12}^{-1}S_3^{-1}E_{13}^{-1}E_{23}^{-1} \cdot I
```

여기서 $`S_2^{-1} = \begin{pmatrix} 1 & \\ & 2 \\ & & 1 \end{pmatrix}`$, $`S_3^{-1} = \begin{pmatrix} 1 & \\ & 1 \\ & & -6 \end{pmatrix}`$, $`E_{12}^{-1} = \begin{pmatrix} 1 & 1 \\ & 1 \\ & & 1 \end{pmatrix}`$, $`E_{13}^{-1} = \begin{pmatrix} 1 & & -1/2 \\ & 1 & \\ & & 1 \end{pmatrix}`$, $`E_{23}^{-1} = \begin{pmatrix} 1 & & \\ & 1 & 3/2 \\ & & 1 \end{pmatrix}`$

**$`\det(U)`$ 계산:**

```math
\det(U) = \det(S_2^{-1})\det(E_{12}^{-1})\det(S_3^{-1})\det(E_{13}^{-1})\det(E_{23}^{-1}) = 2 \cdot 1 \cdot (-6) \cdot 1 \cdot 1 = -12
```

**핵심 결과:**

```math
\det(A) = \det(E_{21}^{-1}E_{32}^{-1} U) = \det(E_{21}^{-1}E_{32}^{-1} \cdot S_2^{-1}E_{12}^{-1}S_3^{-1}E_{13}^{-1}E_{23}^{-1} I)
```

```math
= 2 \cdot (-6) \det(\cdots) = -12
```

### 3.5 스케일링 행렬

```math
I = \begin{pmatrix} 1 & \\ & 1 \end{pmatrix}, \quad \det(I) = 1
```

**$`x`$-방향 스케일링:**

```math
S_x = \begin{pmatrix} 2 & \\ & 1 \end{pmatrix}, \quad \det(S_x) = 2 = 2\det(I)
```

```math
\begin{pmatrix} 2 & \\ & 1 \end{pmatrix}\begin{pmatrix} x \\ y \end{pmatrix} = \begin{pmatrix} 2x \\ y \end{pmatrix}
```

단위 정사각형이 $`x`$-방향으로 폭 2로 늘어난다.

**$`y`$-방향 스케일링:**

```math
S_y = \begin{pmatrix} 1 & \\ & 2 \end{pmatrix}, \quad \det(S_y) = 2 = 2\det(I)
```

```math
\begin{pmatrix} 1 & \\ & 2 \end{pmatrix}\begin{pmatrix} x \\ y \end{pmatrix} = \begin{pmatrix} x \\ 2y \end{pmatrix}
```

단위 정사각형이 $`y`$-방향으로 높이 2로 늘어난다.

**일반 스케일링 행렬:**

```math
S = \begin{pmatrix} a & & \\ & b & \\ & & c \end{pmatrix} \Rightarrow \det(S) = abc = abc \cdot \det(I)
```

### 3.6 기본 행렬

$`A`$가 역행렬 $`A^{-1}`$을 가질 때, $`A`$는 **기본 행렬(elementary matrix)** 들의 곱으로 분해된다 (소거 행렬, 순열 행렬, 스케일링 행렬).

> **용어 정의:** **기본 행렬**이란 항등 행렬에 하나의 기본 행 연산을 수행하여 얻은 정사각 행렬이다. 소거 행렬, 순열 행렬, 스케일링 행렬 등이 이에 해당한다.

### 3.7 곱의 법칙: det(AB) = det(A) det(B)

```math
\det(AB) = \det(A)\det(B)
```

**증명.** $`A, B \in \mathbb{R}^{n \times n}`$이라 하자.

**경우 i)** $`A`$ 또는 $`B`$가 가역이 아닌 경우.

- $`B`$가 가역이 아니라 하자. 그러면 $`B\mathbf{x} = \mathbf{0}`$을 만족하는 영이 아닌 벡터 $`\mathbf{x}`$가 존재한다.
- 양변에 $`A`$를 곱하면 $`AB\mathbf{x} = \mathbf{0}`$이다.
- 이는 $`AB`$가 가역이 아님을 의미한다.
- $`B`$가 가역이고 $`A`$가 가역이 아니면, $`A\mathbf{y} = \mathbf{0}`$인 영이 아닌 벡터 $`\mathbf{y}`$가 있다. $`\mathbf{x} = B^{-1}\mathbf{y} \neq \mathbf{0}`$으로 두면 $`AB\mathbf{x} = A\mathbf{y} = \mathbf{0}`$이므로 이때도 $`AB`$는 가역이 아니다.
- 따라서 어느 경우든 $`\det(AB) = 0`$이고 $`\det(A)\det(B) = 0`$이므로 두 값이 같다.

**경우 ii)** $`A, B`$ 모두 가역인 경우.

```math
\text{rref}(A) = I \Rightarrow A = E_p E_{p-1} \cdots E_2 E_1 I
```

```math
AB = E_p E_{p-1} \cdots E_2 E_1 B
```

```math
\det(AB) = \det(E_p)\det(E_{p-1} \cdots E_2 E_1 B)
```

```math
= \det(E_p)\det(E_{p-1})\det(E_{p-2} \cdots E_2 E_1 B)
```

```math
= \cdots
```

```math
= \det(E_p)\det(E_{p-1}) \cdots \det(E_2)\det(E_1)\det(B)
```

```math
= \underbrace{\det(E_p E_{p-1} \cdots E_2 E_1)}_{\det(A)} \det(B)
```

```math
= \det(A)\det(B) \qquad \square
```

### 3.8 직교 행렬

직교 행렬 $`Q`$는 행렬식이 $`\pm 1`$이다.

```math
Q^T Q = I
```

```math
\det(Q^T Q) = \det(I) = 1
```

```math
\det(Q^T)\det(Q) = 1
```

```math
(\det Q)^2 = 1
```

```math
\therefore \det(Q) = \pm 1
```

### 3.9 피벗을 이용한 행렬식

가역 행렬의 경우:

```math
\det(A) = \pm (\text{피벗들의 곱})
```

**유도:**

```math
\det(A) = \det(LU) = \underbrace{\det(L)}_{= 1}\det(U) = \begin{vmatrix} * & * & * \\ & * & * \\ & & * \end{vmatrix} = \text{피벗들의 곱}
```

순열이 있는 경우:

```math
\det(A) = \det(PLU) = \underbrace{\det(P)}_{\pm 1} \underbrace{\det(L)}_{1} \det(U) = \pm \text{피벗들의 곱}
```

### 3.10 역행렬의 행렬식

$`A`$가 가역이면:

```math
AA^{-1} = I
```

```math
\det(AA^{-1}) = \det(I) = 1
```

```math
\det(A) \cdot \det(A^{-1}) = 1
```

```math
\boxed{\det(A^{-1}) = \frac{1}{\det(A)}}
```

또한 다음이 성립한다:

```math
\det(AB) = \det(A)\det(B) = \det(B)\det(A) = \det(BA)
```

### 3.11 det(A+B)는 det(A) + det(B)가 아니다

```math
\det(A + B) \stackrel{?}{=} \det(A) + \det(B) \quad \text{(일반적으로 거짓!)}
```

**반례:**

```math
A = \begin{pmatrix} 5 & -6 \\ 0 & -12 \end{pmatrix}, \quad B = \begin{pmatrix} -3 & 0 \\ 1 & 9 \end{pmatrix}
```

```math
A + B = \begin{pmatrix} 2 & -6 \\ 1 & -3 \end{pmatrix}
```

```math
\det(A) = -60, \quad \det(B) = -27, \quad \det(A+B) = -6 + 6 = 0
```

```math
0 \neq -60 + (-27) = -87
```

### 3.12 단일 행에 대한 선형성

행렬식은 다른 행이 고정되어 있을 때, 단일 행에 대해 **선형**이다.

**$`2 \times 2`$ 경우, 1행에 대한 선형성:**

```math
A = \begin{pmatrix} a_1 + a_2 & b_1 + b_2 \\ c & d \end{pmatrix}
```

```math
\det(A) = (a_1 + a_2)d - c(b_1 + b_2) = (a_1 d - cb_1) + (a_2 d - cb_2)
```

```math
= \begin{vmatrix} a_1 & b_1 \\ c & d \end{vmatrix} + \begin{vmatrix} a_2 & b_2 \\ c & d \end{vmatrix}
```

**$`2 \times 2`$ 경우, 2행에 대한 선형성 (2행 원소 분리):**

```math
A = \begin{pmatrix} a & b \\ c_1 + c_2 & d_1 + d_2 \end{pmatrix}
```

```math
\det(A) = a(d_1 + d_2) - b(c_1 + c_2) = (ad_1 - bc_1) + (ad_2 - bc_2)
```

```math
= \begin{vmatrix} a & b \\ c_1 & d_1 \end{vmatrix} + \begin{vmatrix} a & b \\ c_2 & d_2 \end{vmatrix}
```

**일반 $`n \times n`$ 경우:** $`A`$의 행 $`i`$의 원소가 $`a_{ij} = \alpha_{ij} + \beta_{ij}`$이면:

```math
\det(A) = a_{i1}C_{i1} + \cdots + a_{in}C_{in}
```

```math
= (\alpha_{i1} + \beta_{i1})C_{i1} + \cdots + (\alpha_{in} + \beta_{in})C_{in}
```

```math
= (\alpha_{i1}C_{i1} + \alpha_{i2}C_{i2} + \cdots + \alpha_{in}C_{in}) + (\beta_{i1}C_{i1} + \beta_{i2}C_{i2} + \cdots + \beta_{in}C_{in})
```

```math
= \det(A_\alpha) + \det(A_\beta)
```

여기서 $`A_\alpha`$는 행 $`i`$를 $`(\alpha_{i1}, \ldots, \alpha_{in})`$으로 대체한 행렬, $`A_\beta`$는 행 $`i`$를 $`(\beta_{i1}, \ldots, \beta_{in})`$으로 대체한 행렬이다.

### 3.13 det(A) = det(A^T)의 증명

```math
\det(A) = \det(A^T)
```

**증명.** $`R = \text{rref}(A)`$를 $`A`$의 **기약행사다리꼴(reduced row-echelon form)** 이라 하자.

그러면 $`A = E_p E_{p-1} \cdots E_2 E_1 R`$로 쓸 수 있다(여기서 $`E_i`$는 기본 행렬이다).

전치하면 $`A^T = R^T E_1^T E_2^T \cdots E_{p-1}^T E_p^T`$이다.

```math
\det(A^T) = \det(R^T)\det(E_1^T) \cdots \det(E_p^T)
```

**$`R`$에 대한 고찰:**
- $`A`$가 가역이면 $`R = I`$이므로 $`\det(R) = 1 = \det(R^T)`$이다.
- 그렇지 않으면 $`R`$은 영행을 가지므로 $`\det(R) = 0 = \det(R^T)`$이다.
- 따라서 모든 경우에 $`\det(R) = \det(R^T)`$이다.

임의의 기본 행렬에 대해 $`\det(E_i^T) = \det(E_i)`$이므로:

```math
\det(A^T) = \det(R)\det(E_1) \cdots \det(E_p) = \det(A) \qquad \square
```

### 3.14 Cramer 법칙

**$`A\mathbf{x} = \mathbf{b}`$를 풀기 위한 Cramer 법칙:**

$`A = (\mathbf{a}_1 \; \mathbf{a}_2 \; \mathbf{a}_3)`$으로, 열벡터가 $`\mathbf{a}_1, \mathbf{a}_2, \mathbf{a}_3`$이라 하자.

**$`x_1`$ 구하기:** $`I`$의 1열을 $`\mathbf{x}`$로 대체:

```math
M_1 = \begin{pmatrix} x_1 & 0 & 0 \\ x_2 & 1 & 0 \\ x_3 & 0 & 1 \end{pmatrix}
```

$`M_1`$에 $`A`$를 적용:

```math
AM_1 = \bigl(A\mathbf{x} \;\; A\begin{pmatrix}0\\1\\0\end{pmatrix} \;\; A\begin{pmatrix}0\\0\\1\end{pmatrix}\bigr) = (\mathbf{b} \;\; \mathbf{a}_2 \;\; \mathbf{a}_3) = B_1
```

행렬식을 취하면:

```math
\det(AM_1) = \det(B_1)
```

```math
\det(A)\det(M_1) = \det(B_1)
```

```math
\det(A) \cdot x_1 = \det(B_1)
```

```math
\therefore x_1 = \frac{\det(B_1)}{\det(A)}
```

**$`x_2`$ 구하기:** $`M_2`$를 도입:

```math
AM_2 = A\begin{pmatrix} 1 & x_1 & 0 \\ 0 & x_2 & 0 \\ 0 & x_3 & 1 \end{pmatrix} = (\mathbf{a}_1 \;\; \mathbf{b} \;\; \mathbf{a}_3) = B_2
```

```math
\therefore x_2 = \frac{\det(B_2)}{\det(A)}
```

**$`x_3`$ 구하기:** $`M_3`$를 도입:

```math
AM_3 = A\begin{pmatrix} 1 & 0 & x_1 \\ 0 & 1 & x_2 \\ 0 & 0 & x_3 \end{pmatrix} = (\mathbf{a}_1 \;\; \mathbf{a}_2 \;\; \mathbf{b}) = B_3
```

```math
\therefore x_3 = \frac{\det(B_3)}{\det(A)}
```

**일반 Cramer 법칙:** $`\det(A) \neq 0`$이면, $`A\mathbf{x} = \mathbf{b}`$의 해는:

```math
\boxed{x_j = \frac{\det(B_j)}{\det(A)}}
```

여기서 $`B_j`$는 $`A`$의 $`j`$번째 열을 벡터 $`\mathbf{b}`$로 대체한 행렬이다.

**예제 1:**

```math
3x_1 + 4x_2 = 2, \quad 5x_1 + 6x_2 = 4
```

```math
A = \begin{pmatrix} 3 & 4 \\ 5 & 6 \end{pmatrix}, \quad \mathbf{b} = \begin{pmatrix} 2 \\ 4 \end{pmatrix}
```

```math
\det(A) = 18 - 20 = -2
```

```math
B_1 = \begin{pmatrix} 2 & 4 \\ 4 & 6 \end{pmatrix}, \quad \det(B_1) = 12 - 16 = -4
```

```math
B_2 = \begin{pmatrix} 3 & 2 \\ 5 & 4 \end{pmatrix}, \quad \det(B_2) = 12 - 10 = 2
```

```math
x_1 = \frac{-4}{-2} = 2, \quad x_2 = \frac{2}{-2} = -1
```

**검증:**

```math
\begin{pmatrix} 3 & 4 \\ 5 & 6 \end{pmatrix}\begin{pmatrix} 2 \\ -1 \end{pmatrix} = \begin{pmatrix} 6 - 4 \\ 10 - 6 \end{pmatrix} = \begin{pmatrix} 2 \\ 4 \end{pmatrix} \checkmark
```

**예제 2: Cramer 법칙을 이용한 $`A^{-1}`$ 유도**

```math
A = \begin{pmatrix} a & b \\ c & d \end{pmatrix} \in \mathbb{R}^{2 \times 2}, \quad A^{-1} = (\mathbf{x} \;\; \mathbf{y})
```

```math
AA^{-1} = A(\mathbf{x} \;\; \mathbf{y}) = \begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}
```

**i)** $`A\mathbf{x} = \begin{pmatrix} 1 \\ 0 \end{pmatrix}`$

```math
A\begin{pmatrix} x_1 & 0 \\ x_2 & 1 \end{pmatrix} = \bigl(A\mathbf{x} \;\; A\begin{pmatrix}0\\1\end{pmatrix}\bigr) = \begin{pmatrix} 1 & b \\ 0 & d \end{pmatrix} = B_1
```

```math
x_1 = \frac{\det(B_1)}{\det(A)} = \frac{d}{ad - bc}
```

```math
A\begin{pmatrix} 1 & x_1 \\ 0 & x_2 \end{pmatrix} = \bigl(A\begin{pmatrix}1\\0\end{pmatrix} \;\; A\mathbf{x}\bigr) = \begin{pmatrix} a & 1 \\ c & 0 \end{pmatrix} = B_2
```

```math
x_2 = \frac{\det(B_2)}{\det(A)} = \frac{-c}{ad - bc}
```

같은 방법으로 **ii)** $`A\mathbf{y} = \begin{pmatrix} 0 \\ 1 \end{pmatrix}`$을 풀면 $`y_1 = \frac{-b}{ad - bc}`$, $`y_2 = \frac{a}{ad - bc}`$를 얻는다. 두 열을 합치면 표준 역행렬 공식 $`A^{-1} = \frac{1}{ad - bc}\begin{pmatrix} d & -b \\ -c & a \end{pmatrix}`$가 복원된다.

---

<br>

## 4. 행렬식에 의한 넓이와 부피

### 4.1 2D에서의 평행사변형

2D에서 평행사변형은 $`(0, 0)`$에서 시작하며, 변이 다음과 같다:

```math
\mathbf{e}_1 = (a, b), \quad \mathbf{e}_2 = (c, d)
```

네 꼭짓점은 $`(0,0)`$, $`(a,b)`$, $`(c,d)`$, $`(a+c, b+d)`$이다.

### 4.2 평행사변형의 넓이

```math
\text{평행사변형의 넓이} = |ad - bc|
```

```math
= \left|\,\begin{vmatrix} a & b \\ c & d \end{vmatrix}\,\right| = \left|\det\begin{pmatrix} a & b \\ c & d \end{pmatrix}\right| = \left|\det\begin{pmatrix} a & c \\ b & d \end{pmatrix}\right| = |\det(\mathbf{e}_1 \;\; \mathbf{e}_2)|
```

### 4.3 3D에서의 기울어진 상자

3D에서 기울어진 상자는 세 변 $`\mathbf{e}_1, \mathbf{e}_2, \mathbf{e}_3`$이 $`(0, 0, 0)`$에서 출발한다.

```math
\text{기울어진 상자의 부피} = \left|\det\begin{pmatrix} \mathbf{e}_1 & \mathbf{e}_2 & \mathbf{e}_3 \end{pmatrix}\right|
```

### 4.4 삼각형의 넓이

```math
\text{삼각형의 넓이} = \triangle = \frac{1}{2} b \cdot h
```

여기서 $`b = \|\mathbf{a}\|`$는 밑변, $`h = \|\mathbf{b}\| \sin\theta`$는 높이이며, $`\theta`$는 두 벡터 $`\mathbf{a}`$, $`\mathbf{b}`$ 사이의 각이다.

```math
\triangle = \frac{1}{2}\|\mathbf{a}\| \|\mathbf{b}\| \sin\theta
```

**방법 i)** 외적 사용:

```math
\triangle = \frac{1}{2}\|\mathbf{a} \times \mathbf{b}\|
```

**방법 ii)** 2D 벡터 $`\mathbf{a} = (x_1, y_1)`$, $`\mathbf{b} = (x_2, y_2)`$이면 행렬식을 써서 $`\triangle = \frac{1}{2}|x_1 y_2 - x_2 y_1|`$로 구한다(4.5절).

### 4.5 외적 (Cross Product)

3D에서 **외적(cross product)** 은:

```math
\mathbf{a} \times \mathbf{b} = \|\mathbf{a}\| \|\mathbf{b}\| \sin\theta \; \hat{n}
```

여기서 $`\hat{n}`$은 $`\mathbf{a}`$와 $`\mathbf{b}`$ 모두에 수직인 단위 법선벡터 (unit normal vector)이며(즉, $`\hat{n} \cdot \mathbf{a} = 0`$이고 $`\hat{n} \cdot \mathbf{b} = 0`$), 두 방향 중 어느 쪽인지는 오른손 법칙으로 정한다.

**2D 벡터 (3D에 $`z = 0`$으로 포함)의 경우:**

```math
\mathbf{a} = \begin{pmatrix} x_1 \\ y_1 \\ 0 \end{pmatrix}, \quad \mathbf{b} = \begin{pmatrix} x_2 \\ y_2 \\ 0 \end{pmatrix}, \quad \hat{n} = \begin{pmatrix} 0 \\ 0 \\ 1 \end{pmatrix}
```

단위벡터: $`\hat{i} = \begin{pmatrix}1\\0\\0\end{pmatrix}`$, $`\hat{j} = \begin{pmatrix}0\\1\\0\end{pmatrix}`$, $`\hat{k} = \begin{pmatrix}0\\0\\1\end{pmatrix}`$

```math
\mathbf{a} \times \mathbf{b} = \begin{vmatrix} \hat{i} & \hat{j} & \hat{k} \\ x_1 & y_1 & 0 \\ x_2 & y_2 & 0 \end{vmatrix} = \hat{k}\begin{vmatrix} x_1 & y_1 \\ x_2 & y_2 \end{vmatrix} = \hat{k}(x_1 y_2 - x_2 y_1)
```

```math
\|\mathbf{a} \times \mathbf{b}\| = |x_1 y_2 - x_2 y_1|
```

위의 $`\hat{n} = (0, 0, 1)`$은 $`x_1 y_2 - x_2 y_1 > 0`$인 경우이며, 이 값이 음수이면 $`\mathbf{a} \times \mathbf{b}`$는 $`-\hat{k}`$ 방향을 향한다.

**변 벡터의 경우:**

$`\mathbf{e}_1 = \begin{pmatrix} a \\ b \\ 0 \end{pmatrix}`$, $`\mathbf{e}_2 = \begin{pmatrix} c \\ d \\ 0 \end{pmatrix}`$이면:

```math
\mathbf{e}_1 \times \mathbf{e}_2 = \begin{vmatrix} \hat{i} & \hat{j} & \hat{k} \\ a & b & 0 \\ c & d & 0 \end{vmatrix}
```

```math
\boxed{\|\mathbf{e}_1 \times \mathbf{e}_2\| = |ad - bc| = 2\triangle = \text{평행사변형의 넓이}}
```

### 4.6 평행사변형 넓이의 기하학적 증명

꼭짓점이 $`O = (0,0)`$, $`P = (a,b)`$, $`Q = (c,d)`$, $`R = (a+c, b+d)`$인 평행사변형을 생각한다. 아래 그림은 $`a, b, c, d > 0`$이고 $`ad > bc`$인 경우이다.

이것을 $`(a+c) \times (b+d)`$ 크기의 직사각형으로 둘러싸면, 직사각형에서 평행사변형을 뺀 부분은 여섯 개의 모서리 영역으로 나뉜다.

```text
+--------+----------------------....R
|  bc    |  ab/2       .........   /|
|        |    .........           / |
+--------Q....                   /  |
|       /                       /   |
|      /                       /    |
|cd/2 /      ad - bc          /     |
|    /                       / cd/2 |
|   /                       /       |
|  /                   ....P--------+
| /           .........    |        |
|/   .........   ab/2      |  bc    |
O....----------------------+--------+
```

*그림 1. 직사각형 안의 평행사변형과 여섯 모서리 영역*

직사각형의 넓이는 다음과 같다:

```math
\text{직사각형 넓이} = (a+c)(b+d) = ab + ad + bc + cd
```

모서리 영역을 빼면:
- 아래쪽과 위쪽의 삼각형 2개(직각을 낀 두 변 $`a`$, $`b`$): $`2 \times \frac{1}{2}ab = ab`$
- 왼쪽 위와 오른쪽 아래의 직사각형 2개(가로 $`c`$, 세로 $`b`$): $`2 \times bc = 2bc`$
- 왼쪽과 오른쪽의 삼각형 2개(직각을 낀 두 변 $`c`$, $`d`$): $`2 \times \frac{1}{2}cd = cd`$

```math
\text{평행사변형 넓이} = (ab + ad + bc + cd) - ab - 2bc - cd = ad - bc
```

$`ad < bc`$인 경우(두 변의 위치가 바뀐 경우)에는 같은 계산이 $`bc - ad`$를 주므로, 일반적으로 $`\text{넓이} = |ad - bc|`$이다.

### 4.7 상자의 부피

**부피 = 밑면 넓이 $`\times`$ 높이**

```math
\|\mathbf{e}_1 \times \mathbf{e}_2\| = \text{밑면 넓이 (평행사변형)}
```

```math
h = |\mathbf{e}_3 \cdot \hat{n}| = \text{높이 (법선 방향으로의 사영)}
```

```math
\text{부피} = h \cdot \|\mathbf{e}_1 \times \mathbf{e}_2\| = |\mathbf{e}_3 \cdot (\mathbf{e}_1 \times \mathbf{e}_2)|
```

**$`\mathbf{e}_1 \times \mathbf{e}_2`$ 계산:**

$`\mathbf{e}_1 = \begin{pmatrix} a \\ b \\ c \end{pmatrix}`$, $`\mathbf{e}_2 = \begin{pmatrix} p \\ q \\ r \end{pmatrix}`$, $`\mathbf{e}_3 = \begin{pmatrix} x \\ y \\ z \end{pmatrix}`$으로 놓으면

```math
\mathbf{e}_1 \times \mathbf{e}_2 = \begin{vmatrix} \hat{i} & \hat{j} & \hat{k} \\ a & b & c \\ p & q & r \end{vmatrix} = \hat{i}\begin{vmatrix}b&c\\q&r\end{vmatrix} - \hat{j}\begin{vmatrix}a&c\\p&r\end{vmatrix} + \hat{k}\begin{vmatrix}a&b\\p&q\end{vmatrix} = \begin{pmatrix} br - cq \\ cp - ar \\ aq - bp \end{pmatrix}
```

**스칼라 삼중곱 (triple scalar product):**

```math
\mathbf{e}_3 \cdot (\mathbf{e}_1 \times \mathbf{e}_2) = x(br - cq) + y(cp - ar) + z(aq - bp)
```

```math
= \begin{vmatrix} a & b & c \\ p & q & r \\ x & y & z \end{vmatrix}
```

따라서:

```math
\boxed{\text{부피} = \left|\mathbf{e}_3 \cdot (\mathbf{e}_1 \times \mathbf{e}_2)\right| = \left|\det\begin{pmatrix} a & b & c \\ p & q & r \\ x & y & z \end{pmatrix}\right|}
```

### 4.8 예제: 단위 정육면체와 축 정렬 상자

**단위 정육면체:** 변이 표준 기저 벡터 방향을 따른다.

```math
\text{부피} = \det\begin{pmatrix} 1 & & \\ & 1 & \\ & & 1 \end{pmatrix} = 1
```

**축 정렬 상자**, 변의 길이 $`a, b, c`$:

```math
\text{부피} = \det\begin{pmatrix} a & & \\ & b & \\ & & c \end{pmatrix} = abc
```

---

<br>

## 요약

| 개념 | 핵심 요약 |
|:--------|:---------|
| 행렬식 정의 | 행렬식은 정사각 행렬에 대응하는 스칼라 값이며, $`\det(A)`$ 또는 $`\vert A \vert`$로 표기한다. |
| $`2 \times 2`$ 행렬식 | $`\det\begin{pmatrix}a&b\\c&d\end{pmatrix} = ad - bc`$이다. |
| $`3 \times 3`$ 행렬식 | $`3! = 6`$개의 순열에서 나온 6개의 항으로 이루어지며, $`a(qz-ry) - b(pz-rx) + c(py-qx)`$와 같다. |
| 행/열 교환 | 두 행이나 두 열을 교환하면 행렬식의 부호가 바뀐다($`\det \to -\det`$). |
| 특이 행렬 | $`\det(A) = 0`$인 것은 $`A`$가 가역이 아닌 것과 동치이며, 열이 종속인 것과도 동치이다. |
| 여인수 $`C_{ij}`$ | 행 $`i`$와 열 $`j`$를 제거한 행렬의 행렬식에 $`(-1)^{i+j}`$를 곱한 값이다. |
| 여인수 전개 | 임의의 행 $`i`$를 따라 $`\det A = \sum_j A_{ij}C_{ij}`$로 전개한다. |
| 여인수를 이용한 역행렬 | $`A^{-1} = \frac{1}{\det(A)}C^T`$이며, $`C^T = \text{adj}(A)`$는 수반 행렬이다. |
| 스칼라 곱 | $`A \in \mathbb{R}^{n \times n}`$이면 $`\det(\alpha A) = \alpha^n \det(A)`$이다. |
| 전치 | $`\det(A^T) = \det(A)`$이므로 전치해도 행렬식은 변하지 않는다. |
| 곱의 법칙 | $`\det(AB) = \det(A)\det(B)`$이므로 곱의 행렬식은 각 행렬식의 곱이다. |
| 소거 행렬 | $`\det(E) = 1`$이므로 $`\det(EA) = \det(A)`$이다. |
| 직교 행렬 | 직교 행렬 $`Q`$의 행렬식은 $`\pm 1`$이다. |
| 삼각/대각 행렬 | 삼각 행렬과 대각 행렬의 행렬식은 대각 원소들의 곱이다. |
| 피벗 공식 | $`PA = LU`$를 이용하면 $`\det(A) = \pm(\text{피벗들의 곱})`$이다. |
| 역행렬의 행렬식 | 가역 행렬 $`A`$에 대해 $`\det(A^{-1}) = 1/\det(A)`$이다. |
| $`\det(A+B)`$ | 일반적으로 $`\det(A+B)`$는 $`\det(A) + \det(B)`$와 같지 않다. |
| 행의 선형성 | 행렬식은 다른 행을 고정할 때 각 행에 대해 개별적으로 선형이다. |
| 기본 행렬 | 가역 행렬 $`A`$는 소거, 순열, 스케일링 행렬의 곱으로 분해된다. |
| Cramer 법칙 | $`\det(A) \neq 0`$이면 $`x_j = \det(B_j)/\det(A)`$이며, $`B_j`$는 $`A`$의 열 $`j`$를 $`\mathbf{b}`$로 바꾼 행렬이다. |
| 평행사변형 넓이 (2D) | 넓이는 $`\vert ad - bc \vert = \vert \det(\mathbf{e}_1\;\mathbf{e}_2) \vert`$이다. |
| 삼각형 넓이 | 넓이는 $`\frac{1}{2}\Vert\mathbf{a} \times \mathbf{b}\Vert`$이다. |
| 외적 (Cross product) | $`\mathbf{a} \times \mathbf{b} = \Vert\mathbf{a}\Vert\Vert\mathbf{b}\Vert\sin\theta\;\hat{n}`$이며, $`3 \times 3`$ 행렬식으로 계산한다. |
| 상자 부피 (3D) | 부피는 스칼라 삼중곱의 절댓값 $`\vert\mathbf{e}_3 \cdot (\mathbf{e}_1 \times \mathbf{e}_2)\vert = \vert\det(\mathbf{e}_1\;\mathbf{e}_2\;\mathbf{e}_3)\vert`$이다. |

---

<br>

## 점검 문제

1. **여인수 전개:** $`A = \begin{pmatrix} 2 & 1 & 0 \\ 1 & 3 & 1 \\ 0 & 1 & 2 \end{pmatrix}`$의 행렬식을 1행을 따른 여인수 전개로 구하고, $`A`$가 가역인지 판단하라.

   <details>
   <summary>정답</summary>

   1행의 여인수는 $`C_{11} = +\det\begin{pmatrix} 3 & 1 \\ 1 & 2 \end{pmatrix} = 5`$, $`C_{12} = -\det\begin{pmatrix} 1 & 1 \\ 0 & 2 \end{pmatrix} = -2`$, $`C_{13} = +\det\begin{pmatrix} 1 & 3 \\ 0 & 1 \end{pmatrix} = 1`$이다. 따라서 $`\det A = 2 \cdot 5 + 1 \cdot (-2) + 0 \cdot 1 = 8`$이고, $`\det A \neq 0`$이므로 $`A`$는 가역이다.

   </details>

2. **행렬식의 성질:** $`A`$가 $`3 \times 3`$ 행렬이고 $`\det(A) = 2`$일 때 $`\det(3A)`$, $`\det(A^{-1})`$, $`\det(A^T A)`$, 그리고 $`A`$의 두 행을 교환한 행렬의 행렬식을 구하라.

   <details>
   <summary>정답</summary>

   $`\det(3A) = 3^3 \det(A) = 54`$이다. $`\det(A^{-1}) = 1/\det(A) = 1/2`$이다. $`\det(A^T A) = \det(A^T)\det(A) = 2 \cdot 2 = 4`$이다. 두 행을 교환하면 부호가 바뀌므로 그 행렬식은 $`-2`$이다.

   </details>

3. **Cramer 법칙:** 연립 방정식 $`2x_1 + x_2 = 5`$, $`x_1 + 3x_2 = 5`$를 Cramer 법칙으로 풀어라.

   <details>
   <summary>정답</summary>

   $`A = \begin{pmatrix} 2 & 1 \\ 1 & 3 \end{pmatrix}`$이므로 $`\det A = 6 - 1 = 5`$이다. $`B_1 = \begin{pmatrix} 5 & 1 \\ 5 & 3 \end{pmatrix}`$의 행렬식은 $`15 - 5 = 10`$이고, $`B_2 = \begin{pmatrix} 2 & 5 \\ 1 & 5 \end{pmatrix}`$의 행렬식은 $`10 - 5 = 5`$이다. 따라서 $`x_1 = 10/5 = 2`$, $`x_2 = 5/5 = 1`$이며, $`2 \cdot 2 + 1 = 5`$, $`2 + 3 \cdot 1 = 5`$로 검증된다.

   </details>

4. **피벗을 이용한 행렬식:** 행 교환을 한 번 포함한 소거로 $`PA = LU`$를 얻었고, $`U`$의 대각 원소가 $`1, 2, -6`$이다. $`\det(A)`$를 구하라.

   <details>
   <summary>정답</summary>

   행 교환이 한 번이므로 $`\det(P) = -1`$이고, $`\det(L) = 1`$, $`\det(U) = 1 \cdot 2 \cdot (-6) = -12`$이다. $`\det(P)\det(A) = \det(L)\det(U)`$에서 $`-\det(A) = -12`$이므로 $`\det(A) = 12`$이다.

   </details>

5. **넓이와 부피:** 변 벡터가 $`\mathbf{e}_1 = (3, 1)`$, $`\mathbf{e}_2 = (1, 2)`$인 평행사변형의 넓이와 두 벡터가 이루는 삼각형의 넓이를 구하라. 또 세 변이 $`(1, 0, 0)`$, $`(1, 2, 0)`$, $`(1, 1, 3)`$인 상자의 부피를 구하라.

   <details>
   <summary>정답</summary>

   평행사변형의 넓이는 $`|3 \cdot 2 - 1 \cdot 1| = 5`$이고, 삼각형의 넓이는 그 절반인 $`5/2`$이다. 상자의 부피는 세 변을 행으로 놓은 행렬 $`\begin{pmatrix} 1 & 0 & 0 \\ 1 & 2 & 0 \\ 1 & 1 & 3 \end{pmatrix}`$의 행렬식의 절댓값이며, 이 행렬은 하삼각 행렬이므로 $`1 \cdot 2 \cdot 3 = 6`$이다.

   </details>
