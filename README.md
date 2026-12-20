# [Spring 2026] Computer Linear Algebra

![Last Commit](https://img.shields.io/github/last-commit/Choroning/26Spring_Computer-Linear-Algebra)
![Languages](https://img.shields.io/github/languages/top/Choroning/26Spring_Computer-Linear-Algebra)

This repository archives lecture notes for the Computer Linear Algebra course.

*Author: Cheolwon Park (Korea University Sejong, CSE) - Year 3 (Junior) as of 2026*
<br><br>

## 📑 Table of Contents

- [About This Repository](#about-this-repository)
- [Course Information](#course-information)
- [Prerequisites](#prerequisites)
- [Repository Structure](#repository-structure)
- [License](#license)

---


<br><a name="about-this-repository"></a>
## 📝 About This Repository

- `Lecture-Notes/` holds lecture notes that follow the textbook's chapter numbers (`Ch01`-`Ch08`).
- `Ch09` is a supplementary unit on the planned topic of week 15 in the syllabus (Linear Algebra in Optimization), which the course did not reach.
- `Ch10` is a supplementary unit on numerical computation with NumPy, which the course did not cover, so it does not correspond to any week of the progress table.
- Every lecture note comes as an English (`.md`) and Korean (`.ko.md`) pair.
- Homework solutions are not included.

> **🤖 Use of Generative AI Tools**
> This course encourages the use of generative AI tools; this repository uses [Claude Code](https://claude.ai/download) and [Gemini CLI](https://github.com/google-gemini/gemini-cli) for code implementation.

<br><a name="course-information"></a>
## 📚 Course Information

- **Semester:** Spring 2026 (March - June)
- **Affiliation:** Korea University Sejong

| Course&nbsp;Code| Course            | Type          | Instructor      | Department                              |
|:----------:|:------------------|:-------------:|:---------------:|:----------------------------------------|
|`DCSS321-01`|COMPUTER LINEAR ALGEBRA (English)|Major Elective|Prof. Shinhoo&nbsp;Kang|Department of Computer Science and Software Engineering|

### Course Overview

A course taught in English on the basic concepts of linear algebra, such as vector spaces, linear transformations, matrices, systems of linear equations, and eigenvalues, following Gilbert Strang's textbook. The instructor, schedule, assessment, course policies, and progress are in the [course information document](Course-Information.md).

<br><a name="prerequisites"></a>
## ✅ Prerequisites

- Understanding of Discrete Mathematics
- Python interpreter installed
- Familiarity with scientific computing libraries

- **💻 Development Environment**

| Tool | Company |  OS  | Notes |
|:-----|:-------:|:----:|:------|
|Python 3|Python Software Foundation|macOS|    |
|NumPy|NumFOCUS|macOS|Numerical computing|
|SciPy|NumFOCUS|macOS|Scientific computing (LU factorization, matrix exponential)|
|Matplotlib|NumFOCUS|macOS|Visualization|
|JupyterLab|Project Jupyter|macOS|Interactive notebooks|

<br><a name="repository-structure"></a>
## 🗂 Repository Structure

```plaintext
26Spring_Computer-Linear-Algebra
├── Lecture-Notes               Lecture notes by textbook chapter
├── Course-Information.ko.md    Course operations
├── Course-Information.md
├── LICENSE                     Documentation license (CC BY-NC-SA 4.0)
├── LICENSE-CODE                Code license (PolyForm Noncommercial 1.0.0)
├── README.ko.md
└── README.md
```

The units are listed in the [`Lecture-Notes` index](Lecture-Notes/README.md).

<br><a name="license"></a>
## 🤝 License

The documents in this repository (lecture notes, explanations, and summary sheets) are licensed under [CC BY-NC-SA 4.0](LICENSE), and the code under [PolyForm Noncommercial 1.0.0](LICENSE-CODE). Figures and example code taken from lecture slides and textbooks, as well as assignment handouts and template code distributed by the course, belong to their original authors and are not covered by these licenses.

---
