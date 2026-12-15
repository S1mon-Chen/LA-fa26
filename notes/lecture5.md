# Lecture 5：矩阵的相似对角化

> MATH1205 · 线性代数 · 第五章 §5.1–§5.3
>
> 本章依据 [LA5.1-5.2（1）](../lectures/LA5.1-5.2（1）.pdf)、[LA5.1-5.2（2）](../lectures/LA5.1-5.2（2）.pdf) 和 [LA5.3](../lectures/LA5.3.pdf) 整理。下文页码均为各文件的 PDF 页码。课件加星的内容单独标明，补充证明与自测供复习使用。
>
> 一般方阵默认在 $\mathbb C$ 上讨论。指定数域 $F$ 时，特征值、特征向量和换基矩阵都要在 $F$ 上取。实对称矩阵部分选用实特征向量。
>
> $E_n$ 为 $n$ 阶单位矩阵，阶数明确时简写为 $E$。$O$ 为零矩阵，$r(A)$ 为矩阵的秩，$A^*$ 表示**伴随矩阵**。$L(\alpha_1,\ldots,\alpha_k)$ 表示这些列向量生成的子空间。

## 1. 本章主线与阅读导航

[第四章](lecture4.md)第 19 节说明，同一个线性变换在两组基下的矩阵满足 $B=P^{-1}AP$。现在反过来问，**能否选一组基，让变换只需把每个坐标分别乘上一个数？**

若能选到这样的基 $\alpha_1,\ldots,\alpha_n$，就有 $A\alpha_j=\lambda_j\alpha_j$。因此对任意正整数 $k$，

$$
x=\sum_{j=1}^n c_j\alpha_j
\quad\Longrightarrow\quad
Ax=\sum_{j=1}^n \lambda_jc_j\alpha_j
\quad\Longrightarrow\quad
A^kx=\sum_{j=1}^n \lambda_j^k c_j\alpha_j.
$$

把这些基向量按列排成 $P$，上面的想法就变成了本章的核心等式

$$
\boxed{P^{-1}AP=\Lambda
\iff AP=P\Lambda
\iff A\alpha_j=\lambda_j\alpha_j\quad (j=1,\ldots,n)}.
$$

这里 $P$ 必须可逆，$\Lambda=\operatorname{diag}(\lambda_1,\ldots,\lambda_n)$。对角元允许重复。

| 课件与页码 | 要解决的问题 | 对应笔记 |
| --- | --- | --- |
| §5.1–§5.2（1）第 2–6 页 | 相似和换基有什么关系？怎样从对角化得到特征向量？ | 第 2–3 节 |
| §5.1–§5.2（1）第 7–23 页 | 如何求特征值与特征子空间？怎样利用迹、行列式和多项式？ | 第 4–5 节 |
| §5.1–§5.2（2）第 2–10 页 | 不同特征子空间能提供多少个线性无关的向量？ | 第 6–7 节 |
| §5.1–§5.2（2）第 11–18 页 | 怎样处理含参矩阵、矩阵幂、秩一矩阵和幂等矩阵？ | 第 8–10 节 |
| §5.1–§5.2（2）第 19–21 页 | 零化多项式、上三角化和 Jordan 标准型能告诉我们什么？ | 第 11 节 |
| §5.3 第 2–9 页 | 实对称矩阵为什么一定有标准正交特征向量基？ | 第 12–13 节 |
| §5.3 第 10–14 页 | 怎样求正交矩阵、反求原矩阵、计算行列式？ | 第 14 节 |
| 综合复习 | 方法选择、易错点、复习清单与自测 | 第 15–16 节 |

计算时会反复用到[第三章](lecture3.md)第 9–10 节的基础解系，以及[第四章](lecture4.md)第 14–16 节的 Schmidt 正交化和正交矩阵。

## 2. 相似矩阵与换基

见 [§5.1–§5.2（1）第 2–4 页](../lectures/LA5.1-5.2（1）.pdf#page=2)。

### 2.1 为什么换基矩阵在左右各出现一次？

设 $A,B\in F^{n\times n}$。若存在可逆矩阵 $P\in F^{n\times n}$，使

$$
\boxed{B=P^{-1}AP},
$$

则称 $A$ 与 $B$ **相似**，记作 $A\sim B$。

设 $T:V\to V$ 在旧基 $\mathcal B$ 下的矩阵为 $A$，新基为 $\mathcal B'=\mathcal B P$。给定输入的新坐标 $Y$，依次计算

$$
\underbrace{Y}_{\text{新坐标}}
\xrightarrow{\ P\ }
\underbrace{PY}_{\text{旧坐标}}
\xrightarrow{\ A\ }
\underbrace{APY}_{\text{像的旧坐标}}
\xrightarrow{\ P^{-1}\ }
\underbrace{P^{-1}APY}_{\text{像的新坐标}}.
$$

因此 $B$ 就是 $T$ 在新基下的矩阵。反过来，任意可逆矩阵 $P$ 的列都能给出一组新基在旧基下的坐标。

**与相抵的区别。** 定义域和目标空间各自换基时，第四章的公式是 $Q^{-1}AP$。相似要求同一个空间的输入和输出同步换基，即 $Q=P$。只对 $A$ 做初等行变换，一般会改变它的特征值。

### 2.2 相似是等价关系

- **自反性。** 取 $P=E$，有 $A=E^{-1}AE$。
- **对称性。** 若 $B=P^{-1}AP$，则 $A=PBP^{-1}=(P^{-1})^{-1}BP^{-1}$。
- **传递性。** 若再有 $C=Q^{-1}BQ$，则 $C=Q^{-1}P^{-1}APQ=(PQ)^{-1}A(PQ)$。

实际证明相似时，可以先找满足 $AP=PB$ 的矩阵 $P$，再证明它可逆。少了后一步，连 $P=O$ 都满足等式。

### 2.3 同一个换基矩阵也适用于矩阵多项式

若 $B=P^{-1}AP$，连乘时每一对相邻的 $PP^{-1}$ 都等于 $E$，所以

$$
B^k=P^{-1}A^kP\qquad(k=0,1,2,\ldots).
$$

对 $g(t)=a_0+a_1t+\cdots+a_mt^m$，约定 $g(A)=a_0E+a_1A+\cdots+a_mA^m$。逐项代入得

$$
\boxed{g(B)=P^{-1}g(A)P}.
$$

若能使 $B$ 成为对角矩阵 $\Lambda$，就可以先对每个对角元计算 $g$，再用 $g(A)=Pg(\Lambda)P^{-1}$ 换回原基。这是**相似对角化**的一个直接用途。

## 3. 特征值、特征向量与对角化

见 [§5.1–§5.2（1）第 5–6 页](../lectures/LA5.1-5.2（1）.pdf#page=5)。

### 3.1 哪些向量适合作为新基向量？

设 $A\in F^{n\times n}$。若存在 $\lambda\in F$ 和 $\alpha\in F^n$，使得

$$
\boxed{A\alpha=\lambda\alpha,\qquad\alpha\ne0},
$$

则称 $\lambda$ 是 $A$ 的**特征值**，$\alpha$ 是对应于 $\lambda$ 的**特征向量**。

- $E_n\alpha=\alpha$，所以任意非零向量都是 $E_n$ 对应于 $1$ 的特征向量。
- 若 $A\alpha=0$ 且 $\alpha\ne0$，则 $\alpha$ 对应的特征值为 $0$。此时整个 $L(\alpha)$ 都被映到零向量。
- 必须排除零向量，因为 $A0=\lambda 0$ 对任意 $\lambda$ 都成立，无法由此确定特征值。

### 3.2 按列比较得到第一个判据

令 $P=(\alpha_1,\ldots,\alpha_n)$，$\Lambda=\operatorname{diag}(\lambda_1,\ldots,\lambda_n)$。比较两边的列，

$$
\begin{aligned}
AP&=(A\alpha_1,\ldots,A\alpha_n),\\
P\Lambda&=(\lambda_1\alpha_1,\ldots,\lambda_n\alpha_n).
\end{aligned}
$$

若 $P^{-1}AP=\Lambda$，则 $AP=P\Lambda$，故 $P$ 的每一列都是相应的特征向量。又因 $P$ 可逆，这 $n$ 列线性无关。

反过来，若找到 $n$ 个线性无关的特征向量，按列组成的 $P$ 自动可逆。把每一列对应的特征值按相同顺序放到 $\Lambda$ 的对角线上，就得到 $AP=P\Lambda$。因此

$$
\boxed{A\text{ 在 }F\text{ 上可对角化}
\iff F^n\text{ 有一组由 }A\text{ 的特征向量构成的基}}.
$$

### 3.3 二阶例子中，列的顺序决定对角元的顺序

取

$$
A=\begin{bmatrix}3&-2\\1&0\end{bmatrix},\qquad
\alpha_1=\begin{bmatrix}2\\1\end{bmatrix},\qquad
\alpha_2=\begin{bmatrix}1\\1\end{bmatrix}.
$$

直接算得 $A\alpha_1=(4,2)^T=2\alpha_1$，$A\alpha_2=(1,1)^T=\alpha_2$。于是

$$
P=\begin{bmatrix}2&1\\1&1\end{bmatrix},\qquad
\det P=1,\qquad
P^{-1}AP=\begin{bmatrix}2&0\\0&1\end{bmatrix}.
$$

若把 $P$ 的两列交换，对角阵也要改为 $\operatorname{diag}(1,2)$。若只把第一列乘以非零常数，对应的特征值仍为 $2$。

**补充。** $x=(3,2)^T=\alpha_1+\alpha_2$，故 $A^kx=2^k\alpha_1+\alpha_2=(2^{k+1}+1,2^k+1)^T$。只求某个向量的像时，把它在特征向量基下展开就够了。

## 4. 特征多项式与特征子空间

见 [§5.1–§5.2（1）第 7–15 页](../lectures/LA5.1-5.2（1）.pdf#page=7)。

### 4.1 先解一个多项式方程，再解几个齐次方程组

给定 $A$，如何同时求未知的 $\lambda$ 和 $\alpha$？先固定 $\lambda$，把 $A\alpha=\lambda\alpha$ 改写成齐次方程组。由非零解的判别条件，

$$
\begin{aligned}
\lambda\text{ 是 }A\text{ 的特征值}
&\iff(\lambda E-A)x=0\text{ 有非零解}\\
&\iff r(\lambda E-A)<n\\
&\iff\det(\lambda E-A)=0.
\end{aligned}
$$

称 $f_A(\lambda)=\det(\lambda E-A)$ 为 $A$ 的**特征多项式**，$f_A(\lambda)=0$ 为**特征方程**。按课件的符号顺序，$f_A$ 是 $n$ 次首一多项式。若用 $\det(A-\lambda E)$，会多出因子 $(-1)^n$，根不变。

在复数域上，按根的重数计，共有 $n$ 个特征值。求出根后，对每个**不同的**特征值 $\lambda_0$ 只解一次方程组，得到**特征子空间**

$$
\boxed{V_{\lambda_0}=\ker(\lambda_0E-A),\qquad
\dim V_{\lambda_0}=n-r(\lambda_0E-A)}.
$$

若基础解系为 $\xi_1,\ldots,\xi_g$，则对应的全部特征向量为

$$
\alpha=c_1\xi_1+\cdots+c_g\xi_g,\qquad
(c_1,\ldots,c_g)\ne(0,\ldots,0).
$$

**零向量属于 $V_{\lambda_0}$。** 写解空间时保留它，写全部特征向量时把它去掉。条件是系数不全为零，允许其中某些系数为零。

### 4.2 三角矩阵与转置矩阵

若 $A$ 是对角、上三角或下三角矩阵，则 $\lambda E-A$ 仍是三角矩阵，故

$$
f_A(\lambda)=\prod_{j=1}^n(\lambda-a_{jj}).
$$

所以三角矩阵的特征值就是它的对角元。至于标准基向量 $e_j$ 是否为特征向量，还得看 $A$ 的第 $j$ 列是否为 $e_j$ 的倍数。

转置不改变行列式，因此

$$
f_{A^T}(\lambda)=\det\big((\lambda E-A)^T\big)=f_A(\lambda).
$$

**补充。** $A$ 与 $A^T$ 的特征向量未必相同。例如 $N=\begin{bmatrix}0&1\\0&0\end{bmatrix}$ 满足 $\ker N=L(e_1)$，而 $\ker N^T=L(e_2)$。两者唯一的特征值都是 $0$。

### 4.3 平面旋转在实数域与复数域上的区别

课件中的矩阵

$$
R=\begin{bmatrix}0&-1\\1&0\end{bmatrix}
$$

把实平面中的向量逆时针旋转 $90^\circ$。任何非零实向量旋转后都与自身垂直，因而没有实特征向量。计算也得到

$$
f_R(\lambda)=
\begin{vmatrix}\lambda&1\\-1&\lambda\end{vmatrix}
=\lambda^2+1.
$$

在 $\mathbb C$ 上，根为 $i,-i$。由方程的第二行 $x_1=\lambda x_2$，分别得到

$$
V_i=L\big((i,1)^T\big),\qquad
V_{-i}=L\big((1,i)^T\big).
$$

取 $P=\begin{bmatrix}i&1\\1&i\end{bmatrix}$，则 $\det P=-2\ne0$，且 $P^{-1}RP=\operatorname{diag}(i,-i)$。所以 $R$ 在 $\mathbb C$ 上可对角化，在 $\mathbb R$ 上不可对角化。

### 4.4 同一个三重根，能找到几个线性无关的特征向量？

比较课件中的三个上三角矩阵

$$
A_1=E_3,\qquad
A_2=\begin{bmatrix}1&1&0\\0&1&0\\0&0&1\end{bmatrix},\qquad
A_3=\begin{bmatrix}1&1&0\\0&1&1\\0&0&1\end{bmatrix}.
$$

三个特征多项式都是 $(\lambda-1)^3$。分别看 $(E-A_j)x=0$ 对分量施加了几个独立约束。

| 矩阵 | 方程的约束 | 特征子空间 $V_1$ | 维数 | 能否对角化 |
| --- | --- | --- | --- | --- |
| $A_1$ | 无 | $L(e_1,e_2,e_3)$ | $3$ | 能 |
| $A_2$ | $x_2=0$ | $L(e_1,e_3)$ | $2$ | 不能 |
| $A_3$ | $x_2=x_3=0$ | $L(e_1)$ | $1$ | 不能 |

这里 $1$ 作为多项式的根都出现了三次，但能从 $V_1$ 中取出的线性无关向量最多分别有 $3,2,1$ 个。只有第一组能组成整个空间的基。第 6 节将这两个数分别称为代数重数和几何重数。

## 5. 特征值与迹、行列式、矩阵多项式

见 [§5.1–§5.2（1）第 16–23 页](../lectures/LA5.1-5.2（1）.pdf#page=16)。

### 5.1 为什么特征值的和与积可以直接读出？

设 $\lambda_1,\ldots,\lambda_n$ 为 $A$ 的全部特征值，**按代数重数计**。则

$$
\boxed{\sum_{j=1}^n\lambda_j=\operatorname{tr}(A)=\sum_{j=1}^n a_{jj},
\qquad
\prod_{j=1}^n\lambda_j=\det A}.
$$

**证明。** 比较 $f_A(\lambda)=\det(\lambda E-A)$ 与 $\prod_j(\lambda-\lambda_j)$ 的系数。

1. 在行列式的排列展开中，非恒等置换至少移动两个指标，对应的项至多含 $n-2$ 个 $\lambda$。因此 $\lambda^{n-1}$ 的系数只来自 $\prod_j(\lambda-a_{jj})$，等于 $-\sum_j a_{jj}$。用根展开则为 $-\sum_j\lambda_j$。
2. 令 $\lambda=0$，常数项为 $\det(-A)=(-1)^n\det A$，也等于 $(-1)^n\prod_j\lambda_j$。

这两个等式对不可对角化的矩阵也成立。特别地，

$$
A\text{ 可逆}\iff\det A\ne0\iff 0\text{ 不是 }A\text{ 的特征值}.
$$

二阶矩阵可直接写成 $f_A(\lambda)=\lambda^2-\operatorname{tr}(A)\lambda+\det A$。例如第 3.3 节中 $\operatorname{tr}(A)=3$、$\det A=2$，所以两根为 $2,1$。

### 5.2 相似保持哪些量？

若 $B=P^{-1}AP$，则

$$
\lambda E-B=P^{-1}(\lambda E-A)P.
$$

两边取行列式得到 $f_B=f_A$。因此相似矩阵的特征值及其代数重数、迹和行列式都相同。两边取秩还得到 $r(\lambda E-B)=r(\lambda E-A)$，特别地 $r(B)=r(A)$。

**特征向量如何对应（补充）。** 由 $A\alpha=\lambda\alpha$，

$$
B(P^{-1}\alpha)=P^{-1}A\alpha=\lambda(P^{-1}\alpha).
$$

所以 $V_\lambda(B)=P^{-1}V_\lambda(A)$，两个特征子空间的维数相同。第 4.4 节的三个矩阵虽有相同的特征多项式，却因 $V_1$ 维数不同而两两不相似。

### 5.3 已知一个特征向量，怎样得到新矩阵的特征值？

设 $A\alpha=\lambda\alpha$，$\alpha\ne0$。反复作用得 $A^k\alpha=\lambda^k\alpha$，逐项相加即得

$$
\boxed{g(A)\alpha=g(\lambda)\alpha}.
$$

下表每一行都沿用同一个特征向量 $\alpha$。

| 矩阵 | 对应的特征值 | 条件或理由 |
| --- | --- | --- |
| $cA+dE$ | $c\lambda+d$ | 数乘与平移 |
| $A^k$ | $\lambda^k$ | $k$ 为正整数 |
| $g(A)$ | $g(\lambda)$ | $g$ 为多项式 |
| $A^{-1}$ | $1/\lambda$ | $A$ 可逆，左乘 $A^{-1}$ 得 $\alpha=\lambda A^{-1}\alpha$ |
| $A^*$ | $\det(A)/\lambda$ | $A$ 可逆时，$A^*=(\det A)A^{-1}$ |

**条件说明。** 当不同的 $\lambda$ 得到相同的 $g(\lambda)$ 时，$g(A)$ 可能有更多特征向量。例如 $A=\operatorname{diag}(1,-1)$ 时，$(1,1)^T$ 是 $A^2=E$ 的特征向量，但它在 $A$ 作用下变成 $(1,-1)^T$。如何按重数列出 $g(A)$ 的全部特征值，见第 11.2 节。

### 5.4 两道可以避开行列式展开的题

**已知 $A^2=E$，限制特征值。** 取任一特征向量 $\alpha$，有

$$
\alpha=A^2\alpha=\lambda^2\alpha.
$$

因 $\alpha\ne0$，得 $\lambda^2=1$，所以每个特征值都属于 $\{1,-1\}$。两者未必同时出现，例如 $A=E$。

同理，若 $g(A)=O$，则 $0=g(A)\alpha=g(\lambda)\alpha$，故 $g(\lambda)=0$。这给出所有特征值的候选范围。

**已知 $A$ 的特征值为 $0,1,\ldots,n-1$，求 $\det(A+2E)$。** 直接平移特征多项式，

$$
f_{A+2E}(t)=\det((t-2)E-A)=f_A(t-2).
$$

因此 $A+2E$ 的特征值为 $2,3,\ldots,n+1$，从而

$$
\boxed{\det(A+2E)=2\cdot3\cdots(n+1)=(n+1)!}.
$$

## 6. 线性无关性、代数重数与几何重数

见 [§5.1–§5.2（2）第 2–8 页](../lectures/LA5.1-5.2（2）.pdf#page=2)。

### 6.1 不同特征值各取一个特征向量

**定理。** 设 $\lambda_1,\ldots,\lambda_s$ 是 $A$ 的两两不同的特征值，$\alpha_1,\ldots,\alpha_s$ 分别为对应的特征向量。则 $\alpha_1,\ldots,\alpha_s$ 线性无关。

**证明。** 对 $s$ 归纳。$s=1$ 时由 $\alpha_1\ne0$ 即得。设结论对 $s-1$ 个不同特征值成立，考虑

$$
c_1\alpha_1+\cdots+c_{s-1}\alpha_{s-1}+c_s\alpha_s=0.
$$

希望消去最后一项。注意到 $(A-\lambda_sE)\alpha_s=0$，而对 $j<s$ 有 $(A-\lambda_sE)\alpha_j=(\lambda_j-\lambda_s)\alpha_j$。因此左乘 $A-\lambda_sE$ 得

$$
\sum_{j=1}^{s-1}c_j(\lambda_j-\lambda_s)\alpha_j=0.
$$

由归纳假设，每个 $c_j(\lambda_j-\lambda_s)=0$。根互异，所以 $c_1=\cdots=c_{s-1}=0$。回到原式，$c_s\alpha_s=0$ 又给出 $c_s=0$。

**这个证明的关键**在于选择了恰好能消去最后一项、同时保留其余方向的矩阵 $A-\lambda_sE$。

### 6.2 不同特征值各取一组线性无关的特征向量

对每个 $\lambda_i$，在 $V_{\lambda_i}$ 内取一组线性无关的向量 $\alpha_{i1},\ldots,\alpha_{im_i}$。把各组合起来，所得向量组仍然线性无关。

**证明。** 假设合并后有一个线性组合等于零，先按特征值分组，记

$$
v_i=\sum_{j=1}^{m_i}c_{ij}\alpha_{ij}\in V_{\lambda_i},
\qquad v_1+\cdots+v_s=0.
$$

若存在非零的 $v_i$，去掉所有零项，剩下的就是属于不同特征值的特征向量。它们的和为零，与第 6.1 节的线性无关性矛盾。故每个 $v_i$ 都是零向量。再用各组内部的线性无关性，得所有 $c_{ij}=0$。

因此，解出各个 $(\lambda_iE-A)x=0$ 的基础解系后，可以直接合并，无需再对合并后的矩阵做一次消元来检查线性无关性。

### 6.3 两种重数分别在数什么？

将相同的根合并，写成

$$
f_A(\lambda)=\prod_{i=1}^s(\lambda-\lambda_i)^{n_i},
\qquad \lambda_i\ne\lambda_j\ (i\ne j).
$$

| 名称 | 记号与计算方法 | 含义 |
| --- | --- | --- |
| 代数重数 | $n_i$，从特征多项式的因式分解中读出 | $\lambda_i$ 作为根出现的次数 |
| 几何重数 | $g_i=\dim V_{\lambda_i}=n-r(\lambda_iE-A)$ | 属于 $\lambda_i$ 的线性无关特征向量的最大个数 |

在 $\mathbb C$ 上有 $\sum_i n_i=n$。由第 6.2 节，各个特征子空间的基合并后恰含 $\sum_i g_i$ 个线性无关的特征向量。这也是从 $A$ 的全部特征向量中最多能选出的线性无关向量个数。

### 6.4 为什么几何重数不超过代数重数？

对任意特征值 $\lambda_0$，有

$$
\boxed{1\le g_0\le n_0}.
$$

由于 $\lambda_0$ 是特征值，齐次方程组 $(\lambda_0E-A)x=0$ 至少有一个非零解，所以 $g_0\ge1$。证明上界要把解空间的维数转化为特征多项式的因子次数。

取 $V_{\lambda_0}$ 的一组基 $\alpha_1,\ldots,\alpha_{g_0}$。若它们尚未张成整个空间，就不断选取当前生成空间之外的向量，直至扩充成 $\mathbb C^n$ 的基。按列组成可逆矩阵 $P$。

因为前 $g_0$ 个基向量都满足 $A\alpha_j=\lambda_0\alpha_j$，所以新矩阵的前 $g_0$ 列已经确定，

$$
B=P^{-1}AP=
\begin{bmatrix}
\lambda_0 E_{g_0}&B_{12}\\
O&B_{22}
\end{bmatrix}.
$$

相似保持特征多项式，再按分块上三角矩阵计算行列式，

$$
\begin{aligned}
f_A(\lambda)
&=f_B(\lambda)\\
&=\det\begin{bmatrix}
(\lambda-\lambda_0)E_{g_0}&-B_{12}\\
O&\lambda E_{n-g_0}-B_{22}
\end{bmatrix}\\
&=(\lambda-\lambda_0)^{g_0}\det(\lambda E_{n-g_0}-B_{22}).
\end{aligned}
$$

可见 $(\lambda-\lambda_0)^{g_0}$ 整除 $f_A(\lambda)$，故 $g_0\le n_0$。若 $g_0=n$，已有 $B=\lambda_0E_n$，此时 $n_0=n$。

## 7. 可对角化的判据与计算步骤

见 [§5.1–§5.2（2）第 9–10 页](../lectures/LA5.1-5.2（2）.pdf#page=9)。

### 7.1 为什么只需重点检查重根？

当 $f_A$ 在所讨论的数域上能分解为一次因式的乘积时，

$$
\boxed{
\begin{aligned}
A\text{ 可对角化}
&\iff A\text{ 有 }n\text{ 个线性无关的特征向量}\\
&\iff \sum_{i=1}^s g_i=n\\
&\iff g_i=n_i\quad(i=1,\ldots,s).
\end{aligned}}
$$

最后一步用到了 $\sum_i n_i=n$ 和 $g_i\le n_i$。只要某个 $g_i<n_i$，其他特征子空间就无法补足缺少的维数。

- **单根**满足 $1\le g_i\le n_i=1$，所以自动有 $g_i=1$。
- **重根**需要检查 $r(\lambda_iE-A)=n-n_i$。例如三阶矩阵有一个二重根时，该根对应的矩阵秩必须等于 $1$。
- 若只问能否对角化，遇到 $n$ 个互异的特征值即可肯定。若题目还要求 $P$，则仍需求各个特征子空间的基。

**条件说明。** 若要求实对角化，先检查 $f_A$ 是否有非实根。有非实根时，实对角矩阵不可能具有相同的特征多项式。

### 7.2 两个快速判断

1. 四阶上三角矩阵的对角元依次为 $1,2,3,4$。无论严格上三角部分怎样取值，四个特征值都互异，所以它相似于 $\operatorname{diag}(1,2,3,4)$。
2. $J=\begin{bmatrix}1&1\\0&1\end{bmatrix}$ 的特征值 $1$ 是二重根，但 $(E-J)x=0$ 要求 $x_2=0$。故 $g_1=1<2$，不能对角化。作为对照，$E_2$ 也只有特征值 $1$，却已有两个线性无关的特征向量。

**补充。** 若 $A$ 只有一个特征值 $\mu$，且特征多项式为 $(\lambda-\mu)^n$，则 $A$ 可对角化当且仅当 $A=\mu E$。因为可能的对角阵只有 $\mu E$，而 $P(\mu E)P^{-1}=\mu E$。

### 7.3 构造并检查换基矩阵

1. 分解 $f_A$，列出所有不同的 $\lambda_i$ 和代数重数 $n_i$。
2. 对每个 $\lambda_i$ 求 $(\lambda_iE-A)x=0$ 的基础解系，按列组成 $P_i$，列数即 $g_i$。
3. 若某个 $g_i<n_i$，立即判定不可对角化。若各组均满足 $g_i=n_i$，取

$$
P=(P_1,\ldots,P_s),\qquad
\Lambda=\operatorname{diag}(\lambda_1E_{n_1},\ldots,\lambda_sE_{n_s}).
$$

此时 $P$ 可逆，且 $AP=P\Lambda$。验算时逐列检查这个等式，通常可以省去求逆。

**答案的自由度。** 同一个特征子空间内可以换任意一组基。在不同特征子空间之间调整列的顺序时，必须同步调整对角元的顺序。

## 8. 含参例题中的两种重根

见 [§5.1–§5.2（2）第 11–12 页](../lectures/LA5.1-5.2（2）.pdf#page=11)。

已知

$$
A=\begin{bmatrix}
1&a&-3\\
-1&4&-3\\
1&-2&5
\end{bmatrix}
$$

有重特征值，判断 $A$ 能否对角化。

### 8.1 先把所有可能的参数找全

在特征行列式中作 $R_3\leftarrow R_3+R_2$，第三行出现公因子 $\lambda-2$，

$$
\begin{aligned}
f_A(\lambda)
&=\begin{vmatrix}
\lambda-1&-a&3\\
1&\lambda-4&3\\
-1&2&\lambda-5
\end{vmatrix}\\
&=\begin{vmatrix}
\lambda-1&-a&3\\
1&\lambda-4&3\\
0&\lambda-2&\lambda-2
\end{vmatrix}\\
&=(\lambda-2)(\lambda^2-8\lambda+10+a).
\end{aligned}
$$

记第二个因式为 $h(\lambda)$。乘积出现重根有两种可能。

- 两个因式有公共根。此时 $h(2)=a-2=0$，得 $a=2$。
- 二次因式自身有重根。此时判别式 $64-4(10+a)=0$，得 $a=6$。

只令二次因式的判别式为零会漏掉第一种情况。

### 8.2 当 $a=2$ 时，二重根能提供两个独立方向

此时 $f_A(\lambda)=(\lambda-2)^2(\lambda-6)$，而

$$
2E-A=\begin{bmatrix}1&-2&3\\1&-2&3\\-1&2&-3\end{bmatrix}.
$$

三行互为倍数，秩为 $1$。因此 $\dim V_2=3-1=2$，单根 $6$ 另给一个方向，故 $A$ 可对角化。

**补充构造。** 由 $x_1=2x_2-3x_3$，取 $V_2$ 的一组基 $(2,1,0)^T,(-3,0,1)^T$。又 $A(1,1,-1)^T=6(1,1,-1)^T$，可取

$$
P=\begin{bmatrix}2&-3&1\\1&0&1\\0&1&-1\end{bmatrix},
\qquad
P^{-1}AP=\operatorname{diag}(2,2,6).
$$

### 8.3 当 $a=6$ 时，二重根只提供一个独立方向

此时 $f_A(\lambda)=(\lambda-2)(\lambda-4)^2$，而

$$
4E-A=\begin{bmatrix}3&-6&3\\1&0&3\\-1&2&-1\end{bmatrix}.
$$

第一行是第三行的 $-3$ 倍，第二行与第三行无关，所以秩为 $2$。故 $\dim V_4=3-2=1<2$，$A$ 不可对角化。

在题设给定的重根条件下，结论为

$$
\boxed{a=2\text{ 时可对角化},\qquad a=6\text{ 时不可对角化}}.
$$

## 9. 利用对角化计算矩阵幂与多项式

见 [§5.1–§5.2（1）第 3–4 页](../lectures/LA5.1-5.2（1）.pdf#page=3)及[（2）第 13–14 页](../lectures/LA5.1-5.2（2）.pdf#page=13)。

### 9.1 从对角矩阵换回原矩阵

若 $P^{-1}AP=\Lambda=\operatorname{diag}(\lambda_1,\ldots,\lambda_n)$，先解出 $A=P\Lambda P^{-1}$。因此对正整数 $k$ 与多项式 $g$，

$$
\begin{aligned}
A^k&=P\operatorname{diag}(\lambda_1^k,\ldots,\lambda_n^k)P^{-1},\\
g(A)&=P\operatorname{diag}\big(g(\lambda_1),\ldots,g(\lambda_n)\big)P^{-1}.
\end{aligned}
$$

从右向左读，$P^{-1}$ 把输入变成特征向量基下的坐标，中间的对角阵负责按坐标计算，最后 $P$ 把结果送回原坐标。

### 9.2 已知三个向量的像，直接求矩阵的任意正整数次幂

设三阶矩阵 $A$ 满足

$$
\begin{aligned}
\alpha_1&=(1,2,2)^T,  & A\alpha_1&=\alpha_1,\\
\alpha_2&=(0,-1,1)^T, & A\alpha_2&=0,\\
\alpha_3&=(0,0,1)^T,  & A\alpha_3&=-\alpha_3.
\end{aligned}
$$

三个向量非零，分别对应互异的特征值 $1,0,-1$，所以一定线性无关。题目已经给出了特征向量基，直接取

$$
P=\begin{bmatrix}1&0&0\\2&-1&0\\2&1&1\end{bmatrix},
\qquad \Lambda=\operatorname{diag}(1,0,-1).
$$

解 $Pc=x$，依次得 $c_1=x_1$，$c_2=2x_1-x_2$，$c_3=-4x_1+x_2+x_3$。因此

$$
P^{-1}=\begin{bmatrix}1&0&0\\2&-1&0\\-4&1&1\end{bmatrix}.
$$

令 $s=(-1)^k$。当 $k\ge1$ 时，$\Lambda^k=\operatorname{diag}(1,0,s)$，于是

$$
\begin{aligned}
A^k
&=\begin{bmatrix}1&0&0\\2&0&0\\2&0&s\end{bmatrix}
  \begin{bmatrix}1&0&0\\2&-1&0\\-4&1&1\end{bmatrix}\\
&=\boxed{\begin{bmatrix}
1&0&0\\
2&0&0\\
2-4s&s&s
\end{bmatrix}},\qquad s=(-1)^k.
\end{aligned}
$$

**验算。** 将结果分别乘以 $\alpha_1,\alpha_2,\alpha_3$，得到 $\alpha_1,0,s\alpha_3$。可见所有正奇数次幂都等于 $A$，所有正偶数次幂都等于 $A^2$。$k=0$ 时应单独取 $A^0=E$。

## 10. 秩一矩阵与幂等矩阵

见 [§5.1–§5.2（2）第 15–18 页](../lectures/LA5.1-5.2（2）.pdf#page=15)。

### 10.1 秩一矩阵的像与核（课件加星例题）

设 $n>2$，$\alpha=(a_1,\ldots,a_n)^T$、$\beta=(b_1,\ldots,b_n)^T$ 是两个非零实向量。矩阵 $A$ 的第 $(i,j)$ 个元素为 $a_i b_j$。按矩阵乘法，

$$
A=\alpha\beta^T,\qquad
Ax=(\beta^Tx)\alpha,\qquad
A^2=(\beta^T\alpha)A.
$$

对任意 $x$，先求一个数 $\beta^Tx$，再乘以固定向量 $\alpha$。从这个过程可直接读出

$$
\operatorname{Im}A=L(\alpha),\qquad
\ker A=\{x:\beta^Tx=0\}=\beta^\perp.
$$

确实，$A$ 的第 $j$ 列是 $b_j\alpha$，且至少有一个 $b_j\ne0$，故 $r(A)=1$，$\dim\ker A=n-1$。由于 $n-1\ge2$，全部 $n-1$ 阶子式为零，伴随矩阵 $A^*=O$。这里用到了题设 $n>2$。

### 10.2 正交条件与课件追问

**当 $\beta^T\alpha=0$ 时**，$A^2=O$，所以每个特征值满足 $\lambda^2=0$。又因 $r(A)=1<n$，$0$ 确实是特征值，且为唯一的特征值。

此时 $V_0=\beta^\perp$，全部特征向量就是该超平面中的非零向量。若取其一组基 $\xi_1,\ldots,\xi_{n-1}$，则可写为 $\sum_{j=1}^{n-1}k_j\xi_j$，其中实数 $k_j$ 不全为零。几何重数为 $n-1$，小于代数重数 $n$，所以 $A$ 不可对角化。

还可以直接观察到 $A\ne O$，而唯一可能的对角阵是 $O$，与 $O$ 相似的矩阵只有 $O$。

**若改为 $\beta^T\alpha=1$**，则 $A^2=A$ 且 $A\alpha=\alpha$。此时 $\alpha\notin\ker A$，所以在 $\beta^\perp$ 的一组基之外再添上 $\alpha$，就得到 $n$ 个线性无关的特征向量。

| 结论 | $\beta^T\alpha=0$ | $\beta^T\alpha=1$ |
| --- | --- | --- |
| 秩与伴随矩阵 | $r(A)=1$，$A^*=O$ | $r(A)=1$，$A^*=O$ |
| 平方 | $A^2=O$ | $A^2=A$ |
| 特征多项式 | $\lambda^n$ | $\lambda^{n-1}(\lambda-1)$ |
| 特征子空间 | $V_0=\beta^\perp$ | $V_0=\beta^\perp$，$V_1=L(\alpha)$ |
| 对角化 | 缺少一个独立方向 | $A\sim\operatorname{diag}(1,0,\ldots,0)$ |

区别在于 $A$ 的像直线 $L(\alpha)$ 在第一种情形中落在核内，在第二种情形中恰好补足核所缺的一个方向。

### 10.3 一般的幂等矩阵为什么可对角化？

满足 $A^2=A$ 的矩阵称为**幂等矩阵**。由 $\lambda^2=\lambda$，特征值只能取 $0$ 或 $1$。还要证明能找到足够多的特征向量。

**课件证法。** 由 $A(E-A)=O$，用乘积的秩不等式得

$$
r(A)+r(E-A)\le n.
$$

另一方面，$A+(E-A)=E$，故

$$
n=r(E)\le r(A)+r(E-A).
$$

于是两秩之和为 $n$。根据秩与零度公式，

$$
\dim\ker A+\dim\ker(E-A)=2n-r(A)-r(E-A)=n.
$$

同时满足 $Ax=0$ 和 $Ax=x$ 的向量只有 $0$，所以两个核的基合起来就是一组特征向量基。

**直接分解（补充）。** 任意 $x$ 都能写成

$$
\boxed{x=\underbrace{(x-Ax)}_{\in\ker A}
+\underbrace{Ax}_{\in\ker(E-A)}}.
$$

这是因为 $A(x-Ax)=Ax-A^2x=0$，而 $A(Ax)=Ax$。由此还可看出 $\operatorname{Im}A=\ker(E-A)$。若 $r(A)=r$，先取像的基，再取核的基，就得到

$$
A\sim\operatorname{diag}(E_r,O_{n-r}),\qquad
\operatorname{tr}(A)=r.
$$

这里 $O_{n-r}$ 表示 $n-r$ 阶零矩阵。$A=O$ 或 $A=E$ 时，省去大小为零的块即可。

## 11. 零化多项式、上三角化与 Jordan 标准型（课件拓展）

见 [§5.1–§5.2（2）第 19–21 页](../lectures/LA5.1-5.2（2）.pdf#page=19)。

### 11.1 零化多项式与极小多项式（加星）

若 $p(A)=O$，称 $p(t)$ 为 $A$ 的一个**零化多项式**。在所有非零零化多项式中，次数最低的首一多项式称为 $A$ 的**极小多项式**。

**判据。** $A$ 在数域 $F$ 上可对角化，当且仅当它有一个非零零化多项式，能在 $F$ 上分解为互异一次因式的乘积。等价地，存在两两不同的 $\mu_1,\ldots,\mu_s\in F$ 使

$$
(A-\mu_1E)\cdots(A-\mu_sE)=O.
$$

- $A^2+2A-3E=O$ 时，取 $p(t)=(t-1)(t+3)$。
- $A^2=E$ 时，取 $p(t)=(t-1)(t+1)$。
- $A^2=A$ 时，取 $p(t)=t(t-1)$。

这三种矩阵在实数域或复数域上都可对角化。找到一个有重根的零化多项式时，单凭这个多项式还不能判断。例如 $O$ 与第 10.2 节中平方为零的非零矩阵都满足 $A^2=O$，前者可对角化，后者不可。

**判据的证明思路（补充）。** 必要性可取 $A$ 的全部不同特征值 $\mu_j$，令 $p(t)=\prod_j(t-\mu_j)$，则 $p(\Lambda)=O$，从而 $p(A)=O$。

反过来，设上述 $p(A)=O$。为每个根构造多项式

$$
p_i(t)=\prod_{j\ne i}\frac{t-\mu_j}{\mu_i-\mu_j}.
$$

它在 $\mu_i$ 处等于 $1$，在其余根处等于 $0$。故 $\sum_i p_i(t)-1$ 的次数至多为 $s-1$，却有 $s$ 个不同的根，只能恒为零。又 $(t-\mu_i)p_i(t)$ 是 $p(t)$ 的常数倍。因此对任意 $x$，

$$
x=\sum_i p_i(A)x,\qquad (A-\mu_iE)p_i(A)x=0.
$$

每个非零的 $p_i(A)x$ 都是属于 $\mu_i$ 的特征向量。由于任意 $x$ 都能这样分解，全部特征向量张成整个空间，从中选出一组基便可对角化。第 10.3 节的 $x=(x-Ax)+Ax$ 正是取根 $0,1$ 时的分解。

### 11.2 上三角化与矩阵多项式的全部特征值（加星）

**每个复方阵都相似于一个上三角矩阵。** 证明思路与第 6.4 节相同。先取一个特征向量扩充为基，得到左下角为零的分块矩阵，再对右下角的低一阶复方阵重复此过程。

设 $T=P^{-1}AP$ 为上三角矩阵，对角元依次为 $\lambda_1,\ldots,\lambda_n$。由于上三角矩阵的乘积仍为上三角矩阵，且对角元按位置相乘，$P^{-1}g(A)P=g(T)$ 的对角元就是 $g(\lambda_1),\ldots,g(\lambda_n)$。

这给出了 $g(A)$ 的**全部特征值及其重数**。即使 $A$ 不可对角化，仍有

$$
\boxed{\det g(A)=\prod_{j=1}^n g(\lambda_j),\qquad
\operatorname{tr}g(A)=\sum_{j=1}^n g(\lambda_j)}.
$$

第 5.3 节从 $A\alpha=\lambda\alpha$ 出发能跟踪一个特征向量。这里通过上三角化，还能保证重根没有漏计。例如 $g(1)=g(-1)=1$ 时，原来 $1$ 与 $-1$ 的代数重数都要计入新特征值 $1$ 的重数。

### 11.3 Jordan 标准型（双星）

每个复方阵都相似于分块对角矩阵

$$
\operatorname{diag}\big(J_{d_1}(\mu_1),\ldots,J_{d_s}(\mu_s)\big),
\qquad \sum_{i=1}^s d_i=n.
$$

这里的 $\mu_i$ 可以重复。每个 **Jordan 块**的主对角元都等于 $\mu$，紧挨主对角线上方的元素都等于 $1$，其余元素为 $0$。例如

$$
J_1(\mu)=[\mu],\quad
J_2(\mu)=\begin{bmatrix}\mu&1\\0&\mu\end{bmatrix},\quad
J_3(\mu)=\begin{bmatrix}\mu&1&0\\0&\mu&1\\0&0&\mu\end{bmatrix}.
$$

**回看第 4.4 节（补充）。** 三个矩阵的块大小分别为 $1+1+1$、$2+1$、$3$。每个 $J_d(1)$ 都只给 $\ker(E-A)$ 贡献一个独立方向，故三个几何重数恰好为 $3,2,1$。一般地，同一特征值的块大小之和是其代数重数，块的个数是其几何重数。所有块均为一阶时恰好可以对角化。

## 12. 实对称矩阵的特征值与特征向量

见 [§5.3 第 2–3 页](../lectures/LA5.3.pdf#page=2)及[第 8 页](../lectures/LA5.3.pdf#page=8)。

设 $A\in\mathbb R^{n\times n}$ 且 $A^T=A$。本节要用到对称性的一个直接后果。对任意实列向量 $x,y$，

$$
(Ax)^Ty=x^TA^Ty=x^TAy.
$$

也就是说，在内积中，可以把 $A$ 从一个向量移到另一个向量上。

### 12.1 实对称矩阵的特征值一定是实数

**证明。** 先允许特征值 $\lambda$ 和非零特征向量 $z$ 为复数。由 $Az=\lambda z$ 以及 $A$ 为实对称矩阵，取共轭转置得

$$
\overline z^{\,T} A=\overline\lambda\,\overline z^{\,T}.
$$

从左、右两个方向计算同一个数，

$$
\overline\lambda\,\overline z^{\,T}z
=\overline z^{\,T}Az
=\lambda\,\overline z^{\,T}z.
$$

因为 $\overline z^{\,T}z=\sum_j |z_j|^2>0$，所以 $\overline\lambda=\lambda$，即 $\lambda\in\mathbb R$。

**为什么要取共轭？** 对非零复向量 $z=(1,i)^T$，$z^Tz=1+i^2=0$，直接转置无法保证可以消去这个因子。

现在 $A$ 与 $\lambda$ 均为实的。若 $z=u+iv$，其中 $u,v$ 为实向量，则 $Au=\lambda u$、$Av=\lambda v$，且 $u,v$ 至少有一个非零。因此后面可以选用实特征向量。

### 12.2 不同特征值对应的特征向量正交

设 $A\alpha=\lambda\alpha$，$A\beta=\mu\beta$，其中 $\lambda\ne\mu$，$\alpha,\beta$ 为实特征向量。利用对称性，

$$
\lambda\alpha^T\beta
=(A\alpha)^T\beta
=\alpha^TA\beta
=\mu\alpha^T\beta.
$$

因此 $(\lambda-\mu)\alpha^T\beta=0$，从而 $\alpha^T\beta=0$。这就证明了

$$
\boxed{\lambda\ne\mu\ \Longrightarrow\ V_\lambda\perp V_\mu
\quad\text{（实对称矩阵）}}.
$$

当 $\lambda=\mu$ 时，上述等式只给出 $0=0$，同一特征子空间内选出的两个基向量仍可能不正交。对一般实矩阵，第 6.1 节保证的是线性无关。例如第 3.3 节的两个特征向量内积为 $3$。

## 13. 实对称矩阵的正交相似对角化

见 [§5.3 第 2 页](../lectures/LA5.3.pdf#page=2)及[第 4–9 页](../lectures/LA5.3.pdf#page=4)。

### 13.1 正交对角化定理

实方阵 $Q$ 的列组成标准正交基，当且仅当 $Q^TQ=E$，也即 $Q^{-1}=Q^T$。这样的 $Q$ 称为**正交矩阵**。

**定理。** 对每个实对称矩阵 $A$，存在实正交矩阵 $Q$ 和实对角矩阵 $\Lambda$，使得

$$
\boxed{Q^TAQ=\Lambda,\qquad A=Q\Lambda Q^T}.
$$

等价地，$\mathbb R^n$ 中存在一组由 $A$ 的特征向量组成的标准正交基。于是每个特征值的几何重数都等于代数重数。

**逆命题（补充）。** 若实方阵 $A$ 满足 $A=Q\Lambda Q^T$，则 $A^T=Q\Lambda^TQ^T=A$。因此实方阵能用实正交矩阵对角化的充要条件是 $A$ 对称。

### 13.2 证明中怎样把阶数降一？

对阶数 $n$ 归纳。$n=1$ 时结论显然。设结论对 $n-1$ 阶实对称矩阵成立。

**第一步，固定一个方向。** 由第 12.1 节可取实特征值 $\lambda_1$ 和实单位特征向量 $q_1$。将 $q_1$ 扩充成基，再以它为第一个向量做 Schmidt 正交单位化，得正交矩阵 $U=(q_1,q_2,\ldots,q_n)$。

**第二步，利用对称性。** 因为 $Aq_1=\lambda_1q_1$，$U^TAU$ 的第一列为 $(\lambda_1,0,\ldots,0)^T$，所以

$$
U^TAU=\begin{bmatrix}\lambda_1&b^T\\0&B\end{bmatrix}.
$$

又 $(U^TAU)^T=U^TA^TU=U^TAU$，故第一行也只有首项可能非零，即 $b=0$，同时 $B^T=B$。于是右下角仍是实对称矩阵，可用归纳假设。

**第三步，对余下的空间换基。** 取 $n-1$ 阶正交矩阵 $R$，使 $R^TBR=\Lambda_1$ 为对角矩阵。令

$$
Q=U\begin{bmatrix}1&0\\0&R\end{bmatrix}.
$$

$Q$ 是两个正交矩阵的乘积，仍然正交，且

$$
Q^TAQ=
\begin{bmatrix}1&0\\0&R^T\end{bmatrix}
\begin{bmatrix}\lambda_1&0\\0&B\end{bmatrix}
\begin{bmatrix}1&0\\0&R\end{bmatrix}
=\begin{bmatrix}\lambda_1&0\\0&\Lambda_1\end{bmatrix}.
$$

归纳完成。这里的关键是对称性使第一行剩余的元素同时消失。对一般复方阵，类似的逐次降阶只能保证得到上三角矩阵。

### 13.3 实际计算时只需在各个特征子空间内部正交化

1. 检查 $A$ 是实对称矩阵。解 $f_A(\lambda)=0$，记录不同的特征值和重数。
2. 分别求 $(\lambda_iE-A)x=0$ 的基础解系。若 $\lambda_i$ 是 $n_i$ 重根，就应得到 $n_i$ 个基向量。
3. 对每组基单独进行 Schmidt 正交化，再逐个单位化。对于单根，直接将一个非零特征向量单位化即可。
4. 将所得单位向量按列组成 $Q$，按相同顺序写出 $\Lambda$。检查 $Q^TQ=E$ 和 $AQ=Q\Lambda$。

为什么可以这样处理？一方面，不同特征子空间之间已经正交。另一方面，同一特征子空间里的线性组合仍在原空间中，减去投影后保留了特征向量所对应的特征值。

对一般可对角化矩阵，若不同特征值的向量并不正交，强行做 Schmidt 正交化可能破坏特征向量条件。以第 3.3 节为例，$\alpha_2$ 减去在 $\alpha_1$ 上的投影后为 $\frac15(-1,2)^T$，而 $A(-1,2)^T=(-7,-1)^T$，两者不共线。

## 14. 正交对角化与实对称矩阵的典型例题

见 [§5.3 第 10–14 页](../lectures/LA5.3.pdf#page=10)。

### 14.1 二重特征值对应的两个向量怎样正交单位化？

求正交矩阵 $Q$，使 $Q^TAQ$ 为对角矩阵，其中

$$
A=\begin{bmatrix}6&1&1\\1&6&1\\1&1&6\end{bmatrix}.
$$

**求特征值。** 在 $\det(\lambda E-A)$ 中将第二、三行加到第一行，提出 $\lambda-8$。再从第二、三列分别减去第一列，得到

$$
f_A(\lambda)=(\lambda-8)
\begin{vmatrix}
1&0&0\\
-1&\lambda-5&0\\
-1&0&\lambda-5
\end{vmatrix}
=(\lambda-8)(\lambda-5)^2.
$$

**求特征子空间。** 记 $u=(1,1,1)^T$。观察 $A=5E+uu^T$，则

$$
Ax=5x+(x_1+x_2+x_3)u.
$$

因此 $Au=8u$，当 $x_1+x_2+x_3=0$ 时 $Ax=5x$。两组维数恰为 $1$ 与 $2$，可取

$$
V_8=L(u),\qquad
V_5=L(\alpha_2,\alpha_3),\quad
\alpha_2=(-1,1,0)^T,\quad \alpha_3=(-1,0,1)^T.
$$

**在 $V_5$ 内正交化。** $\alpha_2^T\alpha_3=1$，所以只把两列分别除以长度仍然不正交。保留 $\alpha_2$，从 $\alpha_3$ 中减去投影，

$$
\begin{aligned}
\beta_3
&=\alpha_3-\frac{\alpha_2^T\alpha_3}{\alpha_2^T\alpha_2}\alpha_2\\
&=(-1,0,1)^T-\frac12(-1,1,0)^T
=\frac12(-1,-1,2)^T.
\end{aligned}
$$

将 $u,\alpha_2,\beta_3$ 分别单位化，得到

$$
q_1=\frac{(1,1,1)^T}{\sqrt3},\qquad
q_2=\frac{(-1,1,0)^T}{\sqrt2},\qquad
q_3=\frac{(-1,-1,2)^T}{\sqrt6}.
$$

故可以取

$$
\boxed{
Q=\begin{bmatrix}
1/\sqrt3&-1/\sqrt2&-1/\sqrt6\\
1/\sqrt3& 1/\sqrt2&-1/\sqrt6\\
1/\sqrt3&0&2/\sqrt6
\end{bmatrix},
\qquad Q^TAQ=\operatorname{diag}(8,5,5)}.
$$

**验算。** 后两列的分量和为零，两列内积也为零。结合每列长为 $1$ 得 $Q^TQ=E$。再由 $Ax$ 的表达式，立即得到 $AQ=(8q_1,5q_2,5q_3)$。

### 14.2 已知特征值和一个特征向量，反求实对称矩阵

求三阶实对称矩阵 $A$，已知特征值为 $6,3,3$，且 $u=(1,1,1)^T$ 是特征值 $6$ 对应的特征向量。

特征值 $3$ 是二重根。实对称性保证 $\dim V_3=2$，又有 $V_3\subseteq u^\perp$。由于 $u^\perp$ 也为二维，必有

$$
V_3=u^\perp=\{x:x_1+x_2+x_3=0\}.
$$

**课件解法。** 沿用上一题的 $\alpha_2,\alpha_3$，令

$$
P=(u,\alpha_2,\alpha_3)
=\begin{bmatrix}1&-1&-1\\1&1&0\\1&0&1\end{bmatrix}.
$$

题目只要求 $A$，这组基已经够用。因为 $P$ 的列没有正交单位化，换回原矩阵时使用 $P^{-1}$，

$$
\boxed{A=P\operatorname{diag}(6,3,3)P^{-1}
=\begin{bmatrix}4&1&1\\1&4&1\\1&1&4\end{bmatrix}}.
$$

**利用投影直接计算（补充）。** $A$ 把 $u$ 方向上的分量乘以 $6$，把 $u^\perp$ 内的分量乘以 $3$。因此先算 $3x$，再加上 $x$ 在 $u$ 方向上的正交投影的 $3$ 倍，

$$
Ax=3x+(6-3)\frac{u^Tx}{u^Tu}u
\quad\Longrightarrow\quad A=3E+uu^T.
$$

这也解释了为什么题目只给出一个特征向量就能唯一确定 $A$。另外两个方向虽然选法很多，但它们张成的平面已经确定，$A$ 在整个平面上都按同一倍数作用。

### 14.3 既对称又正交的矩阵

设 $A$ 为 $n$ 阶实对称正交矩阵，$1$ 是它的 $r$ 重特征值。求相似对角阵及 $\det(3E+2A+A^2)$。

因 $A^T=A$ 且 $A^TA=E$，所以 $A^2=E$，全部特征值只能为 $\pm1$。由实对称矩阵的正交对角化定理，存在正交矩阵 $Q$ 使

$$
Q^TAQ=\operatorname{diag}(E_r,-E_{n-r}).
$$

令 $g(t)=3+2t+t^2$，则 $g(1)=6$、$g(-1)=2$。计入重数，得到

$$
\boxed{\det(3E+2A+A^2)=6^r\,2^{n-r}=2^n3^r}.
$$

此题同时用到了对称性与正交性。若只知道 $A$ 正交，第 4.3 节的旋转矩阵就说明特征值还可能是非实数。

## 15. 做题方法与易错点

### 15.1 根据问题选择工具

| 题目给出的信息或要求 | 建议的第一步 | 对应笔记 |
| --- | --- | --- |
| 判断 $A$ 与 $B$ 是否相似 | 先比较特征多项式、秩、各特征子空间维数。若都可对角化且特征多项式相同，可排成同一个对角阵 | 第 5、7 节 |
| 求全部特征向量 | 对每个不同的根求一个基础解系，写出非零线性组合 | 第 4 节 |
| 只判断能否对角化 | 看数域，再对每个重根检查 $r(\lambda_iE-A)=n-n_i$ | 第 6–7 节 |
| 已知含参矩阵有重根 | 既要查不同因式的公共根，也要查单个因式的重根 | 第 8 节 |
| 已知若干 $A\alpha_j$，求 $A^k$ | 辨认特征向量，若已成基就直接构造 $P,\Lambda$ | 第 9 节 |
| 只求 $A^kx$ | 先把 $x$ 表示为特征向量的线性组合，再对每项乘上相应的 $\lambda_j^k$ | 第 3、9 节 |
| 元素形如 $a_i b_j$ | 写成 $\alpha\beta^T$，先算 $\beta^T\alpha$ 和 $Ax$ | 第 10 节 |
| 已知 $p(A)=O$ | 分解 $p$，先限制特征值，再看能否用互异一次因式判据 | 第 11 节 |
| 求 $\det g(A)$ 或 $\operatorname{tr}g(A)$ | 把全部特征值按重数代入 $g$，再求积或求和 | 第 11、14 节 |
| 求实对称矩阵的正交对角化 | 分组求基础解系，组内正交单位化，最后核对 $Q^TQ$ 与 $AQ$ | 第 12–14 节 |
| 已知部分特征向量，反求实对称矩阵 | 用正交性和维数确定其余特征子空间，再换回原基 | 第 14 节 |

### 15.2 易错点速查

| 容易混淆的地方 | 检查方法 |
| --- | --- |
| 特征值能否为零 | 可以。$0$ 是特征值当且仅当 $\ker A$ 含有非零向量 |
| 特征向量能否为零 | 不能。$V_\lambda$ 中去掉零向量才得到对应的全部特征向量 |
| 有 $n$ 个特征值就可对角化 | 复方阵按重数总有 $n$ 个特征值。要检查能否选出 $n$ 个线性无关的特征向量 |
| 重根一定妨碍对角化 | 比较 $g_i$ 与 $n_i$。实对称矩阵即使有重根也能正交对角化 |
| 特征多项式相同就相似 | 第 4.4 节的三个矩阵有不同的特征子空间维数 |
| 证明 $AP=P\Lambda$ 就足够 | 还要说明 $P$ 的列线性无关 |
| 已知 $P^{-1}AP=\Lambda$，求幂时仍把 $P^{-1}$ 放左边 | 先还原 $A=P\Lambda P^{-1}$，再写 $A^k=P\Lambda^kP^{-1}$ |
| $g(\lambda)=0$ 对每个特征值都成立，就能推出 $g(A)=O$ | 一般不能。第 7.2 节的 $J$ 只有特征值 $1$，但 $J-E\ne O$。若 $A$ 可对角化则可以推出 |
| 任意矩阵都能用 $\det(A)/\lambda$ 求伴随矩阵的特征值 | 套用第 5.3 节的公式前先检查 $A$ 可逆 |
| 不同特征值的特征向量总是正交 | 一般只保证线性无关。实对称性保证不同特征子空间正交 |
| 同一重根的两个无关向量各自单位化后就能放入 $Q$ | 先验内积是否为 $0$，必要时做 Schmidt 正交化 |
| $P^TAP$ 总是相似变换 | 只有 $P$ 正交时，才能直接用 $P^T$ 代替 $P^{-1}$ |

## 16. 复习清单与自测

### 复习清单

- [ ] 能从新旧坐标关系推导 $B=P^{-1}AP$，解释 $AP=P\Lambda$ 中每一列的含义。
- [ ] 会计算特征多项式、解出各个特征子空间，并用迹和行列式验算。
- [ ] 能说明相似保持哪些量，能举出特征多项式相同但不相似的矩阵。
- [ ] 会用 $A-\lambda_sE$ 消去一项，证明不同特征值对应的特征向量线性无关。
- [ ] 能说明为什么不同特征子空间的基可以合并，并用扩充基证明 $g_i\le n_i$。
- [ ] 会判断重根情形的可对角化性，能配对写出 $P$ 与 $\Lambda$。
- [ ] 会根据已知特征向量求 $A^k$、$A^kx$，知道何时只需求出特征值。
- [ ] 会从 $Ax=\alpha(\beta^Tx)$ 分析秩一矩阵，能证明幂等矩阵可对角化。
- [ ] 能区分特征多项式与零化多项式，并说明上三角化如何给出 $g(A)$ 的全部特征值。
- [ ] 能证明实对称矩阵的特征值为实数、不同特征子空间互相正交。
- [ ] 能指出正交对角化的归纳证明中，用到对称性的是哪一步。
- [ ] 会在重根的特征子空间内正交单位化，并能由特征值、特征方向反求实对称矩阵。

### 自测（补充）

1. 设 $u=(1,1)^T$、$v=(1,2)^T$，$Au=3u$、$Av=-v$。写出 $P,\Lambda$ 使 $P^{-1}AP=\Lambda$。不求 $A$，计算 $A^4(2,3)^T$。
2. $R=\begin{bmatrix}0&-2\\2&0\end{bmatrix}$ 在 $\mathbb R$ 和 $\mathbb C$ 上分别能否对角化？求出对应的特征子空间。
3. 对 $B=\begin{bmatrix}2&b&0\\0&2&0\\0&0&5\end{bmatrix}$，求使 $B$ 可对角化的全部 $b$。当 $b\ne0$ 时，列出所有特征向量。
4. 已知 $A$ 的全部特征值为 $1,-2,-2,3$，求 $\operatorname{tr}(A)$、$\det A$、$\det(A^2+E)$。若 $A\alpha=-2\alpha$ 且 $\alpha\ne0$，求 $A^*\alpha$。
5. 设三阶矩阵 $A,B$ 的特征多项式都为 $(\lambda-4)^2(\lambda+1)$。若 $r(4E-A)=1$、$r(4E-B)=2$，二者相似吗？若两个秩都为 $1$ 呢？
6. 设五阶矩阵 $A$ 满足 $A^2-5A+6E=O$ 且 $\operatorname{tr}(A)=12$。判断能否对角化，并求 $\det A$。
7. 设 $\alpha=(1,1,0)^T$、$\beta=(1,-1,0)^T$，$A=\alpha\beta^T$。求 $A^2$、$A^*$ 和 $\ker A$ 的一组基。$A$ 能否对角化？
8. 设四阶矩阵 $A$ 满足 $A^2=A$ 且 $r(A)=2$。求相似对角阵、$\det(E+2A)$ 和 $\operatorname{tr}(A^5)$。
9. 若 $A$ 只有一个特征值 $2$，能否断言 $A=2E$？若再知道 $A$ 是实对称矩阵呢？
10. 求一个正交矩阵 $Q$，使 $Q^T\begin{bmatrix}2&-1\\-1&2\end{bmatrix}Q=\operatorname{diag}(1,3)$。若只交换 $Q$ 的两列，右端如何改变？
11. 已知三阶实对称矩阵 $A$ 的特征值是 $5,1,1$，且 $(1,1,0)^T$ 对应于 $5$。求 $A$，并用迹验算。
12. 设 $A$ 是五阶实对称正交矩阵，$\operatorname{tr}(A)=1$。求 $1,-1$ 的代数重数以及 $\det(3E+2A+A^2)$。
13. 拓展题。设 $A=\operatorname{diag}(J_2(3),J_1(3),J_2(-1))$。求两个特征值的代数重数与几何重数，判断能否对角化，并计算 $\det(A^2+E)$。

### 答案简要

1. $P=(u,v)$，$\det P=1$，$\Lambda=\operatorname{diag}(3,-1)$。因为 $(2,3)^T=u+v$，所以 $A^4(2,3)^T=81u+v=(82,83)^T$。
2. $f_R(\lambda)=\lambda^2+4$，在实数域无根，故不能实对角化。在复数域有两个单根，$V_{2i}=L((i,1)^T)$，$V_{-2i}=L((1,i)^T)$，可以对角化。
3. $(2E-B)x=0$ 等价于 $bx_2=0$、$x_3=0$。只有 $b=0$ 时 $\dim V_2=2$，此时可对角化。$b\ne0$ 时，全部特征向量为 $ce_1$ 或 $de_3$，分别对应 $2$ 和 $5$，其中 $c,d\ne0$。
4. $\operatorname{tr}(A)=0$，$\det A=12$，$\det(A^2+E)=2\cdot5^2\cdot10=500$。$A$ 可逆，故 $A^*\alpha=(12/(-2))\alpha=-6\alpha$。
5. 第一种情形中两个 $V_4$ 的维数分别为 $2,1$，不相似。若两个秩都为 $1$，则二者都相似于 $\operatorname{diag}(4,4,-1)$，所以相似。
6. $(A-2E)(A-3E)=O$，因式互异，故可对角化。设 $3$ 出现 $m$ 次，则 $3m+2(5-m)=12$，解得 $m=2$。所以 $\det A=3^2\cdot2^3=72$。
7. $\beta^T\alpha=0$，故 $A^2=O$。秩为 $1$，所有二阶子式为零，故 $A^*=O$。$\ker A$ 由 $x_1=x_2$ 给出，基可取 $(1,1,0)^T,(0,0,1)^T$。唯一特征值 $0$ 的几何重数为 $2<3$，不可对角化。
8. 像和核的维数都为 $2$，故 $A\sim\operatorname{diag}(1,1,0,0)$。于是 $\det(E+2A)=3^2=9$，$\operatorname{tr}(A^5)=\operatorname{tr}(A)=2$。
9. 一般不能，例如 $J_2(2)=\begin{bmatrix}2&1\\0&2\end{bmatrix}$。若 $A$ 实对称，则可正交对角化，故 $A=Q(2E)Q^T=2E$。
10. 可取 $Q=\frac1{\sqrt2}\begin{bmatrix}1&1\\1&-1\end{bmatrix}$。第一列分量相同，对应 $1$，第二列分量互为相反数，对应 $3$。交换两列后右端为 $\operatorname{diag}(3,1)$。
11. 令 $u=(1,1,0)^T$，则 $A=E+4uu^T/(u^Tu)=\begin{bmatrix}3&2&0\\2&3&0\\0&0&1\end{bmatrix}$。迹为 $7=5+1+1$。
12. 设 $1$ 的重数为 $r$，则 $r-(5-r)=1$，得 $r=3$，$-1$ 的重数为 $2$。所求行列式为 $6^3\cdot2^2=864$。
13. $3$ 的代数重数为 $3$、几何重数为 $2$。$-1$ 的代数重数为 $2$、几何重数为 $1$。矩阵不可对角化，但它已经是上三角矩阵，故 $\det(A^2+E)=10^3\cdot2^2=4000$。

与本章相关的作业可对照[第十六次作业学习笔记](../assignments/assignment16/assignment16-study.md)中的第 3、5、11、17、18、19 题。
