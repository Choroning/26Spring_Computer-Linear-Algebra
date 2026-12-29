# 강의 노트

[레포지토리 안내](../README.ko.md) | [English](README.md) | [한국어](README.ko.md)

> **최종 수정일:** 2026-12-29

## 교재 단원

| 단원 | 주제 | 문서 |
|:-----|:-----|:-----|
| [1장 벡터와 행렬](Ch01_Introduction-to-Vectors/) | 벡터와 선형 결합, 내적으로 구하는 길이와 각도, Schwarz 부등식과 삼각 부등식, 행렬과 열공간, 랭크와 기저, 행렬 곱셈과 A = CR | [강의 노트](Ch01_Introduction-to-Vectors/Concepts_Lecture.ko.md) |
| [2장 연립 일차 방정식 풀기](Ch02_Solving-Linear-Equations/) | 소거법과 후진 대입, 소거 행렬과 역행렬, Gauss-Jordan 소거법, A = LU 분해, 순열 행렬과 PA = LU, 전치와 대칭 행렬, 유한 차분 행렬 | [강의 노트](Ch02_Solving-Linear-Equations/Concepts_Lecture.ko.md) |
| [3장 벡터 공간과 부분 공간](Ch03_Vector-Spaces-and-Subspaces/) | 벡터 공간과 부분 공간, 소거법을 이용한 영공간 계산, Ax = b의 완전해, 선형독립과 기저, 차원, 네 기본 부분 공간의 차원과 직교성, 선형대수학의 기본 정리 | [강의 노트](Ch03_Vector-Spaces-and-Subspaces/Concepts_Lecture.ko.md) |
| [4장 직교성](Ch04_Orthogonality/) | 벡터와 부분 공간의 직교성, 직교 여공간, 직선과 부분 공간으로의 사영, 최소제곱 근사, 정규직교 기저와 Gram-Schmidt 과정, A = QR 분해, 유사 역행렬 | [강의 노트](Ch04_Orthogonality/Concepts_Lecture.ko.md) |
| [5장 행렬식](Ch05_Determinants/) | 2x2와 3x3 행렬식, 여인수 전개와 역행렬 공식, 행렬식의 성질과 곱의 법칙, 피벗을 이용한 행렬식, Cramer 법칙, 행렬식에 의한 넓이와 부피, 외적 | [강의 노트](Ch05_Determinants/Concepts_Lecture.ko.md) |
| [6장 고유값과 고유벡터](Ch06_Eigenvalues-and-Eigenvectors/) | 고유값과 고유벡터, 행렬식과 대각합, 행렬의 대각화, 닮은 행렬, 대칭 행렬과 스펙트럼 정리, 스펙트럼 분해, 양정치 행렬과 판별법, 선형 미분 방정식과 행렬의 지수 함수 | [강의 노트](Ch06_Eigenvalues-and-Eigenvectors/Concepts_Lecture.ko.md) |
| [7장 특이값 분해](Ch07_Singular-Value-Decomposition/) | 특이값 분해(SVD)와 네 기본 부분 공간, SVD의 기하학적 의미와 증명, SVD를 이용한 이미지 압축, 주성분 분석(PCA), 저랭크 근사와 행렬의 노름 | [강의 노트](Ch07_Singular-Value-Decomposition/Concepts_Lecture.ko.md) |
| [8장 선형 변환](Ch08_Linear-Transformations/) | 선형 변환의 정의와 예, 미분과 적분의 선형성, 단사 변환과 전사 변환, 선형 변환의 행렬, 기저 변환, 좋은 기저 찾기(고유벡터, 특이벡터, Jordan 형식), 함수 공간의 기저 | [강의 노트](Ch08_Linear-Transformations/Concepts_Lecture.ko.md) |

## 보충 단원

수업에서 다루지 않은 주제를 보충한 단원입니다. 9장은 강의계획서의 15주차 주제였던 교재 9장의 최적화를, 10장은 NumPy를 이용한 선형대수의 수치 계산을 다룹니다.

| 단원 | 주제 | 문서 |
|:-----|:-----|:-----|
| [9장 최적화의 선형대수](Ch09_Linear-Algebra-in-Optimization/) | 기울기와 1차 근사, 행렬 표기로 구하는 기울기, Jacobian 행렬, Hessian 행렬과 임계점의 판정, 행렬 변수 함수의 기울기, 경사 하강법과 조건수, 지그재그 경로와 모멘텀, Newton 방법, 다변수 연쇄 법칙과 역전파, 확률적 경사 하강법과 Kaczmarz 방법, 벡터 노름과 최소 노름 점, Lagrange 승수, 등식 제약 이차 계획과 KKT 행렬, 최소 노름 해와 정칙화 최소제곱 | [강의 노트](Ch09_Linear-Algebra-in-Optimization/Concepts_Lecture.ko.md) |
| [10장 NumPy로 하는 선형대수 계산](Ch10_Computing-with-NumPy/) | NumPy 배열과 행렬 곱, 부동소수점과 기계 엡실론, solve와 LU 분해, 부분 피벗팅, 조건수와 오차의 증폭, Hilbert 행렬, 수치 랭크, 최소제곱의 세 가지 풀이와 정규 방정식의 조건수, lstsq와 pinv, eig와 eigh, Jordan 형식의 민감성, SVD와 저랭크 근사, 행렬 지수 함수, 수치 미분과 기울기 점검, 순환 행렬과 FFT | [강의 노트](Ch10_Computing-with-NumPy/Concepts_Lecture.ko.md) |
