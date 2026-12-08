# Lecture 4：线性空间与线性变换

> 课程：MATH1205 · 线性代数
>
> 本笔记覆盖 §4.1–§4.5。课件《线性变换与矩阵》合讲 §4.4 和 §4.5。
>
> 下文页码均为各课件的 PDF 页码。课件依次为 [LA4.1.pdf](../lectures/LA4.1.pdf)、[LA4.2.1.pdf](../lectures/LA4.2.1.pdf)、[LA4.2.2.pdf](../lectures/LA4.2.2.pdf)、[LA4.3.pdf](../lectures/LA4.3.pdf)、[LA4.4_VW.pdf](../lectures/LA4.4_VW.pdf)。
>
> 整理方式：按知识主线重组课件，保留核心证明与典型例题；标为「补充」或「条件说明」的内容用于解释推导、澄清适用范围。
>
> 记号：$F$ 为数域；$E_n$ 为 $n$ 阶单位矩阵，$E_{ij}$ 为只有第 $(i,j)$ 个元素为 $1$ 的矩阵；$r(A)=\operatorname{rank}(A)$。$F_n[x]$ 表示次数**小于** $n$ 的多项式连同零多项式。坐标均写成列向量；$\|v\|$ 表示课件中记作 $|v|$ 的长度。欧氏空间部分讨论实数域；$A^*$ 仍表示**伴随矩阵**。

## 1. 本章主线与阅读导航

第三章研究列向量的线性组合、线性无关与基础解系。本章把这些概念推广到矩阵、多项式和函数组成的空间。选定基，可以用坐标描述向量，用矩阵描述空间之间的线性变换。在实线性空间上指定内积，还可以讨论长度、角度和正交。

$$
\begin{aligned}
\text{基与坐标}&\longrightarrow\text{线性变换的矩阵表示}
\longrightarrow\text{像、核与维数},\\
\text{实线性空间与内积}&\longrightarrow\text{正交化}
\longrightarrow\text{标准正交基}.
\end{aligned}
$$

| 课件 | 内容 | 对应笔记 |
| --- | --- | --- |
| §4.1 | 线性空间、特殊运算、子空间及其运算 | 第 2–5 节 |
| §4.2（1） | 基、维数、坐标、同构 | 第 6–8 节 |
| §4.2（2） | 过渡矩阵、坐标变换及例题 | 第 9–10 节 |
| §4.3 前半部分 | 内积、长度、Cauchy-Schwarz 不等式、正交基 | 第 11–13 节 |
| §4.3 后半部分 | Schmidt 正交化、正交矩阵 | 第 14–16 节 |
| §4.4–§4.5，第 2–14 页 | 线性变换、表示矩阵、用坐标求像 | 第 17–18 节 |
| §4.4–§4.5，第 15–26 页 | 换基、变换的运算、像与核、秩与零度 | 第 19–20 节 |
| 综合复习 | 方法选择、易错点、复习清单与自测 | 第 21–22 节 |

阅读时可以围绕四个问题展开。

1. **哪些对象可以一起做线性运算？** 由集合、数域、加法和数乘共同决定。
2. **怎样用一组数描述抽象向量？** 先选基，再取坐标。
3. **怎样度量长度和角度？** 先指定内积；标准正交基使计算最简便。
4. **知道基向量的像，怎样求任意向量的像？** 把基向量的像按坐标排成矩阵，再乘以输入向量的坐标列。

## 2. 线性空间的定义与基本性质

来源：LA4.1，第 2–3、11–12 页。

### 2.1 一个线性空间包含哪些信息？

设 $V$ 是非空集合，$F$ 是数域。定义两种运算：

$$
+:V\times V\to V,\qquad (\alpha,\beta)\mapsto\alpha+\beta,
$$

$$
\text{数乘}:F\times V\to V,\qquad(k,\alpha)\mapsto k\alpha.
$$

运算结果仍在 $V$ 中，这就是**封闭性**。若对任意 $\alpha,\beta,\gamma\in V$ 和 $k,l\in F$，满足下列八条规则，就称 $V$ 为 $F$ 上的**线性空间**或**向量空间**。

| 加法的四条规则 | 数乘的四条规则 |
| --- | --- |
| $\alpha+\beta=\beta+\alpha$ | $1\alpha=\alpha$ |
| $(\alpha+\beta)+\gamma=\alpha+(\beta+\gamma)$ | $k(\alpha+\beta)=k\alpha+k\beta$ |
| 存在 $0_V$，使 $\alpha+0_V=\alpha$ | $(k+l)\alpha=k\alpha+l\alpha$ |
| 每个 $\alpha$ 都有负向量，使 $\alpha+(-\alpha)=0_V$ | $k(l\alpha)=(kl)\alpha$ |

**向量是空间中的元素，不一定是有序数组。** 一个多项式、一张矩阵、一个连续函数，都可以是某个线性空间中的向量。

讨论线性空间时要同时说明：**集合、数域、加法、数乘**。其中任意一项改变，都可能改变所讨论的线性空间。

### 2.2 基本性质及证明思路

在任意线性空间中：

$$
\begin{gathered}
\text{零向量唯一，每个向量的负向量唯一},\\
\alpha+\beta=\alpha+\gamma\Longrightarrow\beta=\gamma,\\
0\alpha=0_V,\qquad k0_V=0_V,\qquad(-1)\alpha=-\alpha,\\
k\alpha=0_V\Longrightarrow k=0\text{ 或 }\alpha=0_V.
\end{gathered}
$$

几个典型推导：

- 若 $0_1,0_2$ 都是零向量，则 $0_1=0_1+0_2=0_2$。
- 等式两边加上 $-\alpha$，就得到加法消去律。
- $0\alpha=(0+0)\alpha=0\alpha+0\alpha$，消去一项得 $0\alpha=0_V$。
- $\alpha+(-1)\alpha=(1-1)\alpha=0_V$，所以 $(-1)\alpha$ 就是负向量。
- 若 $k\ne0$ 且 $k\alpha=0_V$，则 $\alpha=k^{-1}(k\alpha)=0_V$。

这里 $0\alpha$ 左边的 $0$ 是**标量**，右边的 $0_V$ 是**空间中的零元素**；二者的角色不同。没有歧义时通常都简写成 $0$。

## 3. 线性空间的典型例子与特殊运算

来源：LA4.1，第 4–10 页。

### 3.1 熟悉对象组成的线性空间

| 空间 | 元素 | 运算与说明 |
| --- | --- | --- |
| $F^n$ | $n$ 维列向量 | 按分量相加、数乘 |
| $F^{m\times n}$ | $m\times n$ 矩阵 | 矩阵加法与数乘 |
| $F[x]$ | 一元多项式 | 通常的多项式加法与数乘 |
| $F_n[x]$ | 次数小于 $n$ 的多项式及零多项式 | 如 $F_3[x]=\{a+bx+cx^2\}$ |
| $C[a,b]$ | $[a,b]$ 上的实值连续函数 | $(f+g)(x)=f(x)+g(x)$，$(kf)(x)=kf(x)$ |
| $S_A=\{x\in F^n:Ax=0\}$ | 齐次方程组的解 | 因为 $A(kx+y)=kAx+Ay=0$ |
| $\mathbb C$，数域取 $\mathbb R$ | 复数 | 复数加法、实数与复数相乘 |

**次数限制要看清：**“次数小于 $n$，包含零多项式”形成空间；“次数恰好为 $n$”不形成空间，因为不包含零多项式，且最高次项可能相消。

### 3.2 正实数也能成为实线性空间

在 $\mathbb R^+=\{a>0\}$ 上定义

$$
a\oplus b=ab,\qquad k\otimes a=a^k\quad(k\in\mathbb R).
$$

两种运算都封闭，八条公理由实数乘法和指数运算法则得到。例如

$$
k\otimes(a\oplus b)=(ab)^k=a^kb^k
=(k\otimes a)\oplus(k\otimes b),
$$

$$
(k+l)\otimes a=a^{k+l}=a^ka^l
=(k\otimes a)\oplus(l\otimes a).
$$

这个空间的零向量和负向量分别是

$$
\boxed{0_V=1,\qquad\text{$a$ 的负向量为 }a^{-1}}.
$$

因为 $a\oplus1=a$，$a\oplus a^{-1}=1$。还应有 $0\otimes a=a^0=1=0_V$。

**关键：**判断零向量，要看谁是当前加法的单位元，不能仅凭元素的外观判断。

### 3.3 同样的二元数组，可以配上不同运算

课件在集合 $V=\{(x,y):x,y\in\mathbb R\}$ 上定义

$$
(x_1,y_1)\oplus(x_2,y_2)
=(x_1+x_2,\ y_1+y_2+x_1x_2),
$$

$$
k\otimes(x,y)=\left(kx,\ ky+\frac{k(k-1)}2x^2\right).
$$

这同样构成实线性空间，但运算不同于通常的 $\mathbb R^2$。直接检查可得

$$
0_V=(0,0),\qquad
\text{$(x,y)$ 的负向量为 }(-x,x^2-y).
$$

例如

$$
(1,0)\oplus(1,0)=(2,1)=2\otimes(1,0).
$$

**补充理解：**令

$$
T(x,y)=\left(x,y-\frac{x^2}{2}\right),\qquad
T^{-1}(u,v)=\left(u,v+\frac{u^2}{2}\right).
$$

直接展开得到

$$
T(\alpha\oplus\beta)=T(\alpha)+T(\beta),\qquad
T(k\otimes\alpha)=kT(\alpha).
$$

因此新运算经 $T$ 对应到普通的向量运算；这也给出了验证八条公理的一种整体思路。第 8 节将把这样的对应称为**同构**。

## 4. 子空间：在原运算下保持封闭

来源：LA4.1，第 13–17、21 页。

### 4.1 定义与判别定理

设 $V$ 是 $F$ 上的线性空间，$W\subseteq V$。若 $W$ 在**继承自 $V$ 的加法、数乘**下也是 $F$ 上的线性空间，就称 $W$ 为 $V$ 的子空间。

$$
\boxed{
W\text{ 是子空间}
\iff
\begin{cases}
W\ne\varnothing,\\
\alpha+\beta\in W&\forall\alpha,\beta\in W,\\
k\alpha\in W&\forall\alpha\in W,\ k\in F.
\end{cases}}
$$

也可以将封闭性合并为

$$
\boxed{W\ne\varnothing,\qquad k\alpha+\beta\in W
\quad(\alpha,\beta\in W,\ k\in F)}.
$$

**为什么不用重证八条公理？** 交换律、结合律、分配律等从 $V$ 继承。再从非空的 $W$ 中取一个 $\alpha$，数乘封闭保证

$$
0_V=0\alpha\in W,\qquad -\alpha=(-1)\alpha\in W.
$$

于是零向量和负向量也都在 $W$ 中。

**非空条件不能遗漏。** 空集形式上不会违反“对所有元素封闭”的叙述，但它不是线性空间。

### 4.2 常见子空间与反例

- $\{0_V\}$ 和 $V$ 称为平凡子空间；不等于 $V$ 的子空间称为真子空间。零空间本身的两个平凡子空间重合。
- 齐次解空间 $S_A$ 是 $F^n$ 的子空间。
- $F_n[x]$ 是 $F[x]$ 的子空间。
- 上三角、下三角、对角矩阵各自组成 $F^{n\times n}$ 的子空间。
- 对称矩阵也组成子空间，因为 $(kA+B)^T=kA+B$。

证明“不是子空间”时，优先检查零向量；若零向量在集合内，再找封闭性反例。

| 集合 | 判断与理由 |
| --- | --- |
| $\{x:Ax=b\}$，$b\ne0$ | 不含零向量，不是子空间，即使方程组有解也如此 |
| 次数恰为 $n$ 的多项式 | 不含零多项式；也可能发生最高次项相消 |
| $\mathbb R^+$ 配通常加法、数乘 | 不含 $0$，也不对负标量数乘封闭 |
| $\mathbb R^+(\oplus,\otimes)$ | 自身是实线性空间，但不是通常 $\mathbb R$ 的子空间，因为运算未继承 |

**联系第三章（补充）：**若 $Ax=b\ne0$ 有解，解集是

$$
x_0+S_A=\{x_0+z:z\in S_A\},
$$

即齐次解空间的平移，称为仿射子空间；它在通常运算下不是线性子空间。

### 4.3 课件例题：矩阵集合的判断

在 $\mathbb R^{2\times3}$ 中，考虑

$$
W_1=\left\{\begin{bmatrix}1&b&0\\0&c&d\end{bmatrix}:b,c,d\in\mathbb R\right\},
$$

$$
W_2=\left\{\begin{bmatrix}a&b&0\\0&0&c\end{bmatrix}:a+b+c=0\right\}.
$$

$W_1$ 不含零矩阵，所以不是子空间。$W_2$ 包含零矩阵，而且约束 $a+b+c=0$ 在任意线性组合下仍成立，所以是子空间。

还可以令 $c=-a-b$，直接写成

$$
\begin{bmatrix}a&b&0\\0&0&-a-b\end{bmatrix}
=a\begin{bmatrix}1&0&0\\0&0&-1\end{bmatrix}
+b\begin{bmatrix}0&1&0\\0&0&-1\end{bmatrix}.
$$

两个固定矩阵线性无关，因此它们也是 $W_2$ 的一组基，$\dim W_2=2$（结合第 6 节）。

## 5. 生成子空间、交、并与和

来源：LA4.1，第 15、18–20 页。

### 5.1 生成子空间

$$
L(\alpha_1,\ldots,\alpha_s)
=\operatorname{span}(\alpha_1,\ldots,\alpha_s)
=\left\{\sum_{i=1}^s k_i\alpha_i:k_i\in F\right\}.
$$

它是包含 $\alpha_1,\ldots,\alpha_s$ 的**最小子空间**，这里“最小”指集合包含关系。

证明分两步：全部线性组合的集合对加法、数乘封闭，所以是子空间；任何包含这些向量的子空间，都必须包含它们的全部线性组合。

因此，第三章中“两组向量等价”也可以说成“它们生成同一个子空间”。

### 5.2 交一定是子空间，并不一定是

若 $U,W$ 是 $V$ 的子空间，则

$$
\boxed{U\cap W\text{ 是子空间}}.
$$

因为 $0\in U\cap W$；若 $\alpha,\beta$ 同时属于两者，则 $k\alpha+\beta$ 也同时属于两者。

但

$$
\boxed{U\cup W\text{ 是子空间}\iff U\subseteq W\text{ 或 }W\subseteq U}.
$$

若互不包含，可选 $u\in U\setminus W$、$w\in W\setminus U$。假如 $u+w\in U$，就有 $w=(u+w)-u\in U$，矛盾；假如 $u+w\in W$，同样矛盾。所以并集对加法不封闭。

例如在 $\mathbb R^2$ 中，两条坐标轴都是子空间，但它们的并集不包含 $(1,0)^T+(0,1)^T=(1,1)^T$。

**推论：**两个真子空间的并不可能等于整个空间。

### 5.3 和子空间

定义

$$
\boxed{U+W=\{u+w:u\in U,\ w\in W\}}.
$$

它始终是子空间，因为

$$
k(u_1+w_1)+(u_2+w_2)=(ku_1+u_2)+(kw_1+w_2)\in U+W.
$$

$U+W$ 是同时包含 $U,W$ 的最小子空间，且

$$
U\cup W\subseteq U+W.
$$

若 $U=L(u_1,\ldots,u_s)$、$W=L(w_1,\ldots,w_t)$，则

$$
U+W=L(u_1,\ldots,u_s,w_1,\ldots,w_t).
$$

**并集与和的区别：**并集只要求向量属于其中一个空间；和允许把两个空间中的向量相加。两条坐标轴的并只是两条轴，它们的和则是整个 $\mathbb R^2$。

**补充：求基的计算方法。** 求 $U+W$ 的基，可以合并两组生成向量再取极大无关组。求 $U\cap W$ 的基，则令同一向量分别由两组生成向量表示，解

$$
[u_1\ \cdots\ u_s]a=[w_1\ \cdots\ w_t]b,
$$

再将参数解还原成空间中的向量，并从这些向量中选出一组基。

## 6. 基与维数：描述空间需要几个独立方向？

来源：LA4.2.1，第 2–5 页。

### 6.1 抽象空间中的线性关系

第三章的定义原样适用：

$$
\beta=\sum_{i=1}^s k_i\alpha_i
\quad\Longleftrightarrow\quad
\beta\text{ 可由 }\alpha_1,\ldots,\alpha_s\text{ 线性表示},
$$

$$
\sum_{i=1}^s k_i\alpha_i=0_V
\Longrightarrow k_1=\cdots=k_s=0
\quad\Longleftrightarrow\quad
\alpha_1,\ldots,\alpha_s\text{ 线性无关}.
$$

这里的运算必须采用所在空间的运算；在线性相关的定义中，系数取自指定数域 $F$。

### 6.2 基的两个条件

若 $\alpha_1,\ldots,\alpha_n$ 满足

1. 线性无关；
2. 生成整个空间：$V=L(\alpha_1,\ldots,\alpha_n)$；

则称它们为 $V$ 的一组**基**，称 $V$ 为 $n$ 维线性空间，记作

$$
\boxed{\dim_F V=n}.
$$

基就是整个空间的极大无关组。由第三章关于极大无关组的结论，**基可以不唯一，但同一个空间的基所含向量数相同**，所以维数定义良好。

**条件说明：**基必须生成题目指定的空间。两个无关的三维向量可以构成某个平面的基，但不能构成 $\mathbb R^3$ 的基。

### 6.3 常见空间的基与维数

| 空间 | 一组基 | 维数 |
| --- | --- | --- |
| $F^n$ | $e_1,\ldots,e_n$ | $n$ |
| $F^{m\times n}$ | $E_{ij}$，$1\le i\le m,1\le j\le n$ | $mn$ |
| $F_n[x]$ | $1,x,\ldots,x^{n-1}$ | $n$ |
| $S_A=\{x:Ax=0\}$，$A\in F^{m\times n}$ | 一组基础解系 | $n-r(A)$ |
| 三阶实对称矩阵空间 | $E_{11},E_{22},E_{33},E_{12}+E_{21},E_{13}+E_{31},E_{23}+E_{32}$ | $6$ |
| 零空间 $\{0_V\}$ | 空组（约定） | $0$ |

例如任意三阶实对称矩阵都可唯一写成

$$
\begin{bmatrix}a&d&e\\d&b&f\\e&f&c\end{bmatrix}
=aE_{11}+bE_{22}+cE_{33}
+d(E_{12}+E_{21})+e(E_{13}+E_{31})+f(E_{23}+E_{32}).
$$

**补充推广：**$n$ 阶实对称矩阵有 $n$ 个独立对角元素和 $n(n-1)/2$ 个独立的非对角元素，因此维数为 $n(n+1)/2$。上三角矩阵空间维数也为 $n(n+1)/2$，对角矩阵空间维数为 $n$。

**务必区分：**$S_A\subseteq F^n$ 的元素有 $n$ 个分量，但空间的维数是 $n-r(A)$。矩阵空间中的元素是 $m\times n$ 矩阵，空间维数则为 $mn$。

### 6.4 维数依赖数域

同一个集合 $\mathbb C$ 配通常运算，有

$$
\boxed{\dim_{\mathbb C}\mathbb C=1,\qquad
\dim_{\mathbb R}\mathbb C=2}.
$$

- 在复数域上，单个向量 $1$ 就是一组基，因为任意 $z=z\cdot1$。
- 在实数域上，$(1,i)$ 是一组基，因为 $a+bi=a\cdot1+b\cdot i$，其中 $a,b\in\mathbb R$。
- 同一组 $(1,i)$ 在复数域上线性相关，因为 $i\cdot1-1\cdot i=0$。

课件还指出 $\mathbb C$ 在 $\mathbb Q$ 上是无限维的。**补充理由：**有限个复数的有理线性组合至多形成可数集合，无法覆盖不可数的 $\mathbb C$。

$F[x]$ 也不是有限维空间：任意 $N$ 都有无关组 $1,x,\ldots,x^N$。后文用有限矩阵处理基和坐标时，默认讨论有限维空间。

### 6.5 有限维空间中的实用结论（补充）

设 $\dim V=n$，由第三章关于生成、线性无关和秩的定理可得：

- 任意超过 $n$ 个向量必相关。
- 任意 $n$ 个无关向量都是一组基。
- 任意能生成 $V$ 的 $n$ 个向量都是一组基。
- 无关组可以扩充成基；有限生成组可以删去多余向量得到基。
- 若 $W\subseteq V$ 是子空间，则 $\dim W\le\dim V$；等号成立当且仅当 $W=V$。

最后一个结论需要**包含关系和有限维条件**。两个同维子空间可以不同，例如 $\mathbb R^2$ 的两条不同直线。

## 7. 坐标：向量在一组有序基下的表示系数

来源：LA4.2.1，第 6–10 页。

### 7.1 定义与唯一性

固定有序基 $\mathcal B=(\alpha_1,\ldots,\alpha_n)$。任意 $v\in V$ 都可以唯一写成

$$
v=x_1\alpha_1+\cdots+x_n\alpha_n.
$$

称

$$
\boxed{[v]_{\mathcal B}=\begin{bmatrix}x_1\\\vdots\\x_n\end{bmatrix}}
$$

为 $v$ 在基 $\mathcal B$ 下的坐标。

存在性来自基能生成全空间；唯一性来自基线性无关：两个表示相减，得到 $\sum_i(x_i-y_i)\alpha_i=0$，从而 $x_i=y_i$。

**基的顺序必须固定。** 把基向量的顺序调换，坐标分量也要相应调换。

形式上写

$$
v=(\alpha_1,\ldots,\alpha_n)[v]_{\mathcal B}.
$$

若 $\alpha_i$ 是多项式或矩阵，左边的括号表示“有序的一组基向量”，乘积表示线性组合，不能擅自把它当成普通数值矩阵。

### 7.2 三种坐标例子

**复数。** $\mathbb C$ 作为实空间时，

$$
[a+bi]_{(1,i)}=(a,b)^T.
$$

**矩阵。** 在基 $\mathcal B=(E_{11},E_{12},E_{21},E_{22})$ 下，

$$
\left[\begin{bmatrix}a&b\\c&d\end{bmatrix}\right]_{\mathcal B}
=(a,b,c,d)^T.
$$

**列向量。** 设

$$
\alpha_1=(1,2)^T,\qquad\alpha_2=(3,4)^T,\qquad v=(5,6)^T.
$$

在标准基下 $[v]_{(e_1,e_2)}=(5,6)^T$；因为

$$
v=-\alpha_1+2\alpha_2,
$$

所以 $[v]_{(\alpha_1,\alpha_2)}=(-1,2)^T$。

**向量本身没有改变，改变的是表示系数。** 只有在标准基下，$F^n$ 中向量的原始分量才与其坐标直接一致。

### 7.3 坐标保持线性运算

同一组基下，

$$
\boxed{[u+v]_{\mathcal B}=[u]_{\mathcal B}+[v]_{\mathcal B},\qquad
[ku]_{\mathcal B}=k[u]_{\mathcal B}}.
$$

因此抽象向量之间的线性表示、相关性和秩，都可以转成其坐标列向量之间的对应问题。

## 8. 同构：保留线性结构的一一对应

来源：LA4.2.1，第 11–13 页。

### 8.1 定义

设 $V,V'$ 都是**同一数域 $F$** 上的线性空间。若 $\sigma:V\to V'$ 是双射，并满足

$$
\sigma(u+v)=\sigma(u)+\sigma(v),\qquad
\sigma(ku)=k\sigma(u),
$$

则称 $\sigma$ 为同构映射，记 $V\cong V'$。

要点有两个：**双射**保证元素一一对应且覆盖目标空间；**保持线性运算**保证这种对应保留了线性结构。仅有双射或仅有线性性，都不足以成为同构。

同构满足

$$
\sigma(0_V)=0_{V'},\qquad
\sigma\left(\sum_i k_i\alpha_i\right)=\sum_i k_i\sigma(\alpha_i),
$$

并且保持线性相关与无关、生成关系及基。

### 8.2 坐标映射是同构

若 $\dim_F V=n$，固定一组基 $\mathcal B$，定义

$$
\sigma:V\to F^n,\qquad v\mapsto[v]_{\mathcal B}.
$$

- 不同向量不会具有相同坐标，所以是单射。
- 任意 $X=(x_1,\ldots,x_n)^T$ 都是 $\sum_i x_i\alpha_i$ 的坐标，所以是满射。
- 第 7.3 节表明它保持加法和数乘。

于是

$$
\boxed{\dim_F V=n\Longrightarrow V\cong F^n}.
$$

例如 $\mathbb R^{2\times2}\cong\mathbb R^4$，同构可取第 7.2 节的矩阵坐标映射。

### 8.3 有限维空间的同构判据

$$
\boxed{V\cong V'\iff\dim_F V=\dim_F V'}
\qquad\text{（同一数域，有限维）}.
$$

**必要性：**同构把一组基映成目标空间的一组基，所以维数相同。

**充分性：**若两组基分别为 $\alpha_1,\ldots,\alpha_n$ 和 $\beta_1,\ldots,\beta_n$，定义

$$
\sigma\left(\sum_i x_i\alpha_i\right)=\sum_i x_i\beta_i.
$$

由坐标唯一性，这个定义良好且为双射，并显然保持线性运算。

**补充例子：**第 3.2 节的空间与通常的 $\mathbb R$ 同构，映射可取

$$
\sigma(a)=\ln a,
$$

因为 $\ln(ab)=\ln a+\ln b$，$\ln(a^k)=k\ln a$。所以该空间的维数为 $1$，可取单个元素 $e$ 为基，$a$ 的坐标是 $\ln a$。

**条件说明：**线性同构只要求保持加法和数乘。即使空间后来配上内积，也不能据此断言任意同构都保持长度和角度。

## 9. 基变换与坐标变换

来源：LA4.2.2，第 2–7 页。

### 9.1 过渡矩阵：按列放入新基在旧基下的坐标

设两组有序基为

$$
\mathcal B=(\varepsilon_1,\ldots,\varepsilon_n),\qquad
\mathcal B'=(\eta_1,\ldots,\eta_n).
$$

将每个新基向量用旧基表示：

$$
\eta_j=\sum_{i=1}^n c_{ij}\varepsilon_i.
$$

合起来得到**基变换公式**

$$
\boxed{(\eta_1,\ldots,\eta_n)=(\varepsilon_1,\ldots,\varepsilon_n)C}.
$$

课件将 $C$ 称为“**从基 $\mathcal B$ 到基 $\mathcal B'$ 的过渡矩阵**”。其第 $j$ 列为

$$
\boxed{C_{\cdot j}=[\eta_j]_{\mathcal B}}.
$$

两组都是基，所以 $C$ 一定可逆。反过来，用任意可逆矩阵 $C$ 对一组基作上述线性组合，就会得到另一组基。

### 9.2 坐标变换：旧坐标 = 过渡矩阵 × 新坐标

设同一个向量 $v$ 的两组坐标为

$$
X=[v]_{\mathcal B},\qquad Y=[v]_{\mathcal B'}.
$$

因为

$$
v=(\varepsilon_1,\ldots,\varepsilon_n)X
=(\eta_1,\ldots,\eta_n)Y
=(\varepsilon_1,\ldots,\varepsilon_n)CY,
$$

由坐标唯一性得到

$$
\boxed{X=CY,\qquad Y=C^{-1}X}.
$$

**最容易写反的地方：**按课件的命名，“从旧基到新基”的 $C$，左乘的是**新坐标**，得到的是**旧坐标**。需要从旧坐标求新坐标时，应解 $CY=X$。

不要只靠“从哪到哪”的文字记忆；先写清“新基 = 旧基 $\times C$”，再代入向量展开式。

### 9.3 如何计算过渡矩阵？

若 $V=F^n$，两组基按列排成

$$
A=[\varepsilon_1\ \cdots\ \varepsilon_n],\qquad
B=[\eta_1\ \cdots\ \eta_n],
$$

则

$$
\boxed{B=AC,\qquad C=A^{-1}B}.
$$

计算时可直接同时消元：

$$
[A\mid B]\longrightarrow[E_n\mid C].
$$

若是多项式、矩阵等抽象空间，可先将两组基都写成**同一参考基下的坐标列**，再使用同样的方法。

**条件说明：**若 $V$ 是 $F^m$ 的 $n$ 维子空间且 $n<m$，直接把基向量排成的 $A$ 是 $m\times n$ 矩阵，没有普通逆矩阵。此时仍可解 $AC=B$，但不能写 $A^{-1}B$。

### 9.4 逆向与连续变换

若

$$
\mathcal B'=\mathcal B C,\qquad
\mathcal B''=\mathcal B'D,
$$

则

$$
\boxed{\mathcal B''=\mathcal B(CD)}.
$$

所以逆向过渡矩阵为 $C^{-1}$，连续两次过渡的矩阵为 $CD$，乘法顺序来自逐步代入。

课件二维例子取标准基 $\mathcal E$，以及

$$
\mathcal A=((1,2)^T,(3,4)^T),\qquad
\mathcal B=((5,6)^T,(7,8)^T).
$$

则

$$
C_{\mathcal E\to\mathcal A}=\begin{bmatrix}1&3\\2&4\end{bmatrix},\qquad
C_{\mathcal E\to\mathcal B}=\begin{bmatrix}5&7\\6&8\end{bmatrix},
$$

$$
C_{\mathcal A\to\mathcal B}
=\begin{bmatrix}1&3\\2&4\end{bmatrix}^{-1}
\begin{bmatrix}5&7\\6&8\end{bmatrix}
=\begin{bmatrix}-1&-2\\2&3\end{bmatrix}.
$$

例如第一列表示 $(5,6)^T=-(1,2)^T+2(3,4)^T$。

## 10. 坐标变换的典型例题

来源：LA4.2.2，第 8–13 页。

### 10.1 三维向量：分别处理两个方向

两组基的列矩阵为

$$
A=[\eta_1\ \eta_2\ \eta_3]
=\begin{bmatrix}1&2&1\\0&1&1\\-1&1&1\end{bmatrix},\qquad
B=[\gamma_1\ \gamma_2\ \gamma_3]
=\begin{bmatrix}0&-1&1\\1&1&2\\1&0&1\end{bmatrix}.
$$

从 $\eta$ 基到 $\gamma$ 基的过渡矩阵为

$$
\boxed{C=A^{-1}B=\begin{bmatrix}0&1&1\\-1&-3&-2\\2&4&4\end{bmatrix}}.
$$

**已知新坐标，求旧坐标。** 若 $[\alpha]_{\gamma}=(1,1,1)^T$，则

$$
[\alpha]_{\eta}=C[\alpha]_{\gamma}=(2,-6,10)^T.
$$

**已知旧坐标，求新坐标。** 若 $[\beta]_{\eta}=(1,1,1)^T$，则

$$
[\beta]_{\gamma}=C^{-1}[\beta]_{\eta}
=\frac12(-3,-3,5)^T.
$$

可以用原向量作核对：

$$
A(2,-6,10)^T=B(1,1,1)^T=(0,4,2)^T,
$$

$$
B\left(-\frac32,-\frac32,\frac52\right)^T
=A(1,1,1)^T=(4,2,1)^T.
$$

**课件勘误：**LA4.2.2 第 10 页第 (3) 问的最后一个展开式，将坐标 $\frac12(-3,-3,5)^T$ 前的基误写成了 $\eta$ 基，应为 $\gamma$ 基；该页文字结论中的坐标值正确。

### 10.2 两组基下坐标相同的向量

若 $\rho$ 在上述两组基下的坐标都为 $X$，则

$$
AX=BX\iff(A-B)X=0.
$$

本例 $\det(A-B)=7\ne0$，所以 $X=0$，只有零向量具有相同坐标。

**补充通法：**由 $X=CY$，令 $X=Y$ 得到

$$
\boxed{(C-E_n)X=0}.
$$

先解出公共坐标，再用旧基或新基还原实际向量。一般情形可能存在非零解，不能把本例结论推广成“不同基下只有零向量坐标相同”。

### 10.3 多项式换基

在 $\mathbb R_3[x]$ 中，取

$$
\mathcal F=(1,x-1,(x-1)^2),\qquad
\mathcal G=(1,x+1,x^2+x+1).
$$

将新基逐个写成旧基的组合：

$$
\begin{aligned}
1&=1,\\
x+1&=2\cdot1+(x-1),\\
x^2+x+1&=3\cdot1+3(x-1)+(x-1)^2.
\end{aligned}
$$

所以

$$
\mathcal G=\mathcal F C,\qquad
\boxed{C=\begin{bmatrix}1&2&3\\0&1&3\\0&0&1\end{bmatrix}}.
$$

对 $h(x)=3x^2+2x-1$，令 $t=x-1$，则

$$
h(x)=3(t+1)^2+2(t+1)-1=4+8t+3t^2,
$$

故

$$
[h]_{\mathcal F}=(4,8,3)^T.
$$

再由 $C[h]_{\mathcal G}=[h]_{\mathcal F}$，回代得到

$$
\boxed{[h]_{\mathcal G}=(-3,-1,3)^T}.
$$

检查：$-3-(x+1)+3(x^2+x+1)=3x^2+2x-1$。

## 11. 内积、长度与距离

来源：LA4.3，第 2–7 页。

### 11.1 实内积的三条要求

在实线性空间 $V$ 上，内积是映射

$$
(\cdot,\cdot):V\times V\to\mathbb R,
$$

满足

$$
\begin{aligned}
\text{对称性：}&\quad(u,v)=(v,u),\\
\text{线性性：}&\quad(ku+v,w)=k(u,w)+(v,w),\\
\text{正定性：}&\quad(u,u)\ge0,\quad(u,u)=0\iff u=0.
\end{aligned}
$$

对称性与第一个变量的线性性，一起保证第二个变量也线性。因此

$$
\left(\sum_i a_i u_i,\sum_j b_j v_j\right)
=\sum_i\sum_j a_ib_j(u_i,v_j).
$$

课件将配有内积的实线性空间称为**欧氏空间**或**内积空间**。

**条件说明：**本节使用实内积；复数空间上的内积需要引入共轭，不能把这里所有转置与双线性公式直接照搬。

### 11.2 常见内积及正定性的检查

**标准内积：**在 $\mathbb R^n$ 上，

$$
(X,Y)=X^TY=\sum_{i=1}^n x_i y_i.
$$

**加权内积：**若 $w_i>0$，则

$$
(X,Y)_w=\sum_{i=1}^n w_i x_i y_i.
$$

因为 $\sum_i w_ix_i^2\ge0$，且等于零时各 $x_i$ 都为零。若某个权重为 $0$ 或负数，就不满足正定性。

**由可逆矩阵得到的内积：**若 $M$ 为可逆实方阵，则

$$
(X,Y)_M=X^TM^TMY=(MX)^T(MY).
$$

对称性、线性性显然；正定性来自

$$
(X,X)_M=\|MX\|_2^2,\qquad MX=0\iff X=0.
$$

若 $M$ 不可逆，就有非零 $X$ 使 $MX=0$，正定性失败。这里下标 $2$ 表示通常的欧氏长度。

**连续函数内积：**对 $a<b$，在实值连续函数空间 $C[a,b]$ 上，

$$
(f,g)=\int_a^b f(x)g(x)\,dx.
$$

**补充说明：**若连续函数 $f$ 在某点非零，则在附近一段区间内 $f^2$ 严格为正，所以 $\int_a^b f(x)^2\,dx>0$。连续性使“积分为零”能够推出 $f$ 处处为零。

### 11.3 内积决定长度和距离

$$
\boxed{\|v\|=\sqrt{(v,v)},\qquad d(u,v)=\|u-v\|}.
$$

长度为 $1$ 的向量称为单位向量。若 $v\ne0$，则 $v/\|v\|$ 是与 $v$ 同方向的单位向量。

基本性质为

$$
(0,v)=0,\qquad
\|v\|\ge0,\qquad
\|v\|=0\iff v=0,\qquad
\|kv\|=|k|\|v\|.
$$

最后一个式子中的绝对值不能遗漏，因为

$$
\|kv\|=\sqrt{k^2(v,v)}=|k|\|v\|.
$$

**内积变了，长度与角度也可能改变。** 例如 $v=(1,1)^T$ 的标准长度为 $\sqrt2$；若内积为 $x_1y_1+4x_2y_2$，长度则为 $\sqrt5$。

## 12. Cauchy-Schwarz 不等式与夹角

来源：LA4.3，第 8–11 页。

### 12.1 不等式及等号条件

$$
\boxed{|(u,v)|\le\|u\|\|v\|}.
$$

等号成立当且仅当 $u,v$ **线性相关**，其中也包含某个向量为零的情形。

**证明：**若某个向量为零，结论直接成立。否则构造

$$
f(t)=(tu+v,tu+v)
=t^2\|u\|^2+2t(u,v)+\|v\|^2\ge0.
$$

这个二次函数对一切实数 $t$ 都非负，因此判别式

$$
\Delta=4(u,v)^2-4\|u\|^2\|v\|^2\le0.
$$

得到所需不等式。等号成立当且仅当 $\Delta=0$，即存在实数 $t$ 使 $\|tu+v\|^2=0$，也就是 $tu+v=0$。

代入不同内积，可得到两个常用形式：

$$
\left(\sum_{i=1}^n x_i y_i\right)^2
\le\left(\sum_{i=1}^n x_i^2\right)
\left(\sum_{i=1}^n y_i^2\right),
$$

$$
\left(\int_a^b f(x)g(x)\,dx\right)^2
\le\left(\int_a^b f(x)^2\,dx\right)
\left(\int_a^b g(x)^2\,dx\right).
$$

### 12.2 非零向量的夹角

对 $u,v\ne0$，定义

$$
\boxed{\theta=\arccos\frac{(u,v)}{\|u\|\|v\|},\qquad0\le\theta\le\pi}.
$$

Cauchy-Schwarz 不等式保证比值落在 $[-1,1]$ 内，因此定义有意义。

**零向量与其他向量的夹角没有按此公式定义**，因为分母为零；但零向量仍然可以与其他向量正交，见第 13 节。

### 12.3 课件例题：长度、角度与距离

设

$$
\alpha_1=(1,1,1,1)^T,\quad
\alpha_2=(1,-1,1,1)^T,\quad
\alpha_3=(1,1,1,-1)^T.
$$

在标准内积下，

$$
\|\alpha_1\|=\|\alpha_2\|=2,\qquad
(\alpha_1,\alpha_2)=2,
$$

所以 $\alpha_1,\alpha_2$ 的夹角为 $\arccos(1/2)=\pi/3$。又

$$
\alpha_1+\alpha_2-\alpha_3=(1,-1,1,3)^T,
$$

故 $\alpha_1+\alpha_2$ 与 $\alpha_3$ 的距离为 $\sqrt{12}=2\sqrt3$。

### 12.4 三角不等式与勾股定理（补充）

由 Cauchy-Schwarz 不等式，

$$
\|u+v\|^2
=\|u\|^2+2(u,v)+\|v\|^2
\le(\|u\|+\|v\|)^2,
$$

所以

$$
\boxed{\|u+v\|\le\|u\|+\|v\|}.
$$

若 $(u,v)=0$，中间的交叉项消失，得到

$$
\boxed{\|u+v\|^2=\|u\|^2+\|v\|^2}.
$$

这些平面几何中的结论，在任何实内积空间中都成立。

## 13. 正交向量组与标准正交基

来源：LA4.3，第 12–15 页。

### 13.1 正交与线性无关

$$
\boxed{u\perp v\iff(u,v)=0}.
$$

一组向量中任意两个不同向量都正交，就称为**正交向量组**。零向量与任何向量正交，因此单凭“正交向量组”不能保证线性无关。

$$
\boxed{\text{由非零向量组成的正交向量组一定线性无关}}.
$$

**证明：**若 $\sum_i k_i v_i=0$，与任意 $v_j$ 作内积，得到

$$
0=\left(\sum_i k_i v_i,v_j\right)=k_j\|v_j\|^2.
$$

由 $v_j\ne0$ 得 $k_j=0$，对每个 $j$ 都成立。

反过来，线性无关不要求正交，例如 $(1,0)^T,(1,1)^T$ 无关，但内积为 $1$。

### 13.2 标准正交基的定义

若基 $\mathcal E=(\varepsilon_1,\ldots,\varepsilon_n)$ 满足

$$
\boxed{(\varepsilon_i,\varepsilon_j)=\delta_{ij}
=\begin{cases}1,&i=j,\\0,&i\ne j,\end{cases}}
$$

则称为**标准正交基**，也称单位正交基。

“正交”要求彼此垂直，“标准”还要求每个向量长度为 $1$。在 $n$ 维空间中，只要找到 $n$ 个两两正交的单位向量，就已得到一组标准正交基。

标准单位向量 $e_1,\ldots,e_n$ 是通常 $\mathbb R^n$ 的标准正交基，但标准正交基不唯一。例如

$$
\frac1{\sqrt2}(1,1)^T,\qquad
\frac1{\sqrt2}(1,-1)^T
$$

也是通常 $\mathbb R^2$ 的一组标准正交基。

### 13.3 标准正交基下，内积变成坐标点积

设 $[u]_{\mathcal E}=X$、$[v]_{\mathcal E}=Y$，则

$$
(u,v)=\sum_i\sum_j x_i y_j(\varepsilon_i,\varepsilon_j)
=\sum_i x_i y_i.
$$

因此

$$
\boxed{(u,v)=X^TY,\qquad\|u\|^2=X^TX}.
$$

**补充：用内积直接读出坐标。** 若 $u=\sum_i x_i\varepsilon_i$，则

$$
(u,\varepsilon_j)=x_j,
\qquad
\boxed{u=\sum_{i=1}^n(u,\varepsilon_i)\varepsilon_i}.
$$

若基 $b_1,\ldots,b_n$ 仅正交而未单位化，则坐标改为

$$
x_i=\frac{(u,b_i)}{(b_i,b_i)}.
$$

### 13.4 普通基下不能直接对坐标求点积（补充）

在一般基 $\mathcal B=(b_1,\ldots,b_n)$ 下，定义 Gram 矩阵

$$
G=((b_i,b_j))_{n\times n}.
$$

则对 $X=[u]_{\mathcal B}$、$Y=[v]_{\mathcal B}$，有

$$
\boxed{(u,v)=X^TGY,\qquad\|u\|^2=X^TGX}.
$$

只有基是标准正交基时，才有 $G=E_n$，从而直接使用 $X^TY$。

例如在通常 $\mathbb R^2$ 中取基 $\mathcal B=((1,0)^T,(1,1)^T)$。两个基向量的坐标分别为 $(1,0)^T,(0,1)^T$，坐标点积为 $0$，但原向量的内积为 $1$；此时

$$
G=\begin{bmatrix}1&1\\1&2\end{bmatrix}.
$$

## 14. Schmidt 正交化：逐步减去已有方向上的投影

来源：LA4.3，第 16–20 页。

### 14.1 为什么需要正交化？

给定子空间 $V\subseteq\mathbb R^n$，标准单位向量未必属于 $V$。我们希望从 $V$ 的一组普通基出发，构造同一空间的一组标准正交基。

过程分两步：先得到非零且两两正交的向量，再逐个单位化。

### 14.2 投影系数从哪里来？

给定 $b\ne0$，希望 $a-cb$ 与 $b$ 正交。由

$$
(a-cb,b)=0
$$

得到

$$
c=\frac{(a,b)}{(b,b)}.
$$

因此 $a$ 在 $b$ 方向上的投影向量为

$$
\boxed{\operatorname{proj}_b a=\frac{(a,b)}{(b,b)}b}.
$$

分母是 $\|b\|^2$，不是 $\|b\|$。若 $b$ 已经单位化，分母才等于 $1$。

### 14.3 完整公式

从无关组 $\alpha_1,\ldots,\alpha_m$ 出发，令

$$
\begin{aligned}
\beta_1&=\alpha_1,\\
\beta_2&=\alpha_2-\frac{(\alpha_2,\beta_1)}{(\beta_1,\beta_1)}\beta_1,\\
\beta_k&=\alpha_k-\sum_{j=1}^{k-1}
\frac{(\alpha_k,\beta_j)}{(\beta_j,\beta_j)}\beta_j
\quad(2\le k\le m).
\end{aligned}
$$

再取

$$
\boxed{\varepsilon_k=\frac{\beta_k}{\|\beta_k\|},\qquad1\le k\le m}.
$$

所得 $\varepsilon_1,\ldots,\varepsilon_m$ 是原向量组生成空间的标准正交基。

**每一步都使用已经得到的正交向量 $\beta_j$。** 一般不能直接把所有原向量 $\alpha_j$ 放进投影公式，因为它们未必两两正交。

### 14.4 为什么算法正确？

**正交性。** 假设 $\beta_1,\ldots,\beta_{k-1}$ 已两两正交，则对 $i<k$，

$$
(\beta_k,\beta_i)
=(\alpha_k,\beta_i)
-\frac{(\alpha_k,\beta_i)}{(\beta_i,\beta_i)}(\beta_i,\beta_i)=0.
$$

其余投影项与 $\beta_i$ 的内积均为零。

**生成空间保持不变。** 每个 $\beta_k$ 都由 $\alpha_k$ 和先前的 $\beta_j$ 线性组合得到；将公式移项，也能用 $\beta_k$ 和先前的 $\beta_j$ 表示 $\alpha_k$。归纳得到

$$
\boxed{L(\beta_1,\ldots,\beta_k)=L(\alpha_1,\ldots,\alpha_k)}.
$$

**不会出现零向量。** 若 $\beta_k=0$，则 $\alpha_k$ 属于先前 $\beta_j$ 的生成空间，也就能由 $\alpha_1,\ldots,\alpha_{k-1}$ 表示，与原组无关矛盾。

因此每步分母都非零。最后单位化只改变长度，保留正交性与生成空间。

**条件说明：**若输入组相关，某步可能得到零向量，不能再除以其长度。可先选极大无关组；也可在处理生成组时跳过得到的零向量。

## 15. Schmidt 正交化的典型计算

来源：LA4.3，第 21–25 页；第 15.3 节为补充。

### 15.1 将三个四维向量正交单位化

设

$$
\alpha_1=(1,1,1,1)^T,\quad
\alpha_2=(1,-1,0,4)^T,\quad
\alpha_3=(3,5,1,-1)^T.
$$

先取 $\beta_1=\alpha_1$，有 $(\beta_1,\beta_1)=4$。

由于 $(\alpha_2,\beta_1)=4$，

$$
\beta_2=\alpha_2-\frac44\beta_1=(0,-2,-1,3)^T,
\qquad(\beta_2,\beta_2)=14.
$$

又 $(\alpha_3,\beta_1)=8$，$(\alpha_3,\beta_2)=-14$，因此

$$
\beta_3=\alpha_3-\frac84\beta_1-\frac{-14}{14}\beta_2
=(1,1,-2,0)^T,
\qquad(\beta_3,\beta_3)=6.
$$

单位化后得到

$$
\boxed{
\varepsilon_1=\frac12\begin{bmatrix}1\\1\\1\\1\end{bmatrix},\quad
\varepsilon_2=\frac1{\sqrt{14}}\begin{bmatrix}0\\-2\\-1\\3\end{bmatrix},\quad
\varepsilon_3=\frac1{\sqrt6}\begin{bmatrix}1\\1\\-2\\0\end{bmatrix}}.
$$

**检查：**三个未单位化向量的内积两两为零，长度平方分别为 $4,14,6$。这三个向量给出的是原组生成的三维子空间的标准正交基，并不是整个 $\mathbb R^4$ 的基。

### 15.2 求齐次解空间的标准正交基

设

$$
W=\{x\in\mathbb R^4:x_1+x_2+x_3+x_4=0\}.
$$

系数矩阵的秩为 $1$，所以 $\dim W=4-1=3$。可先取基础解系

$$
\alpha_1=(1,-1,0,0)^T,\quad
\alpha_2=(1,0,-1,0)^T,\quad
\alpha_3=(1,0,0,-1)^T.
$$

Schmidt 正交化给出

$$
\beta_1=\alpha_1,
$$

$$
\beta_2=\alpha_2-\frac12\beta_1
=\frac12(1,1,-2,0)^T,
$$

$$
\beta_3=\alpha_3-\frac12\beta_1-\frac13\beta_2
=\frac13(1,1,1,-3)^T.
$$

单位化得到

$$
\boxed{
\varepsilon_1=\frac1{\sqrt2}\begin{bmatrix}1\\-1\\0\\0\end{bmatrix},\quad
\varepsilon_2=\frac1{\sqrt6}\begin{bmatrix}1\\1\\-2\\0\end{bmatrix},\quad
\varepsilon_3=\frac1{\sqrt{12}}\begin{bmatrix}1\\1\\1\\-3\end{bmatrix}}.
$$

验证答案要检查三个方面：每个向量都满足方程、内积两两为零且长度为 $1$、个数等于解空间维数 $3$。

### 15.3 多项式也可以正交化（补充）

在 $\mathbb R_3[x]$ 上取内积

$$
(f,g)=\int_{-1}^1 f(x)g(x)\,dx.
$$

从基 $(1,x,x^2)$ 出发，因为奇函数在对称区间上的积分为零，得到

$$
\beta_1=1,\qquad\beta_2=x,\qquad
\beta_3=x^2-\frac{(x^2,1)}{(1,1)}=x^2-\frac13.
$$

长度平方分别为

$$
\|\beta_1\|^2=2,\qquad
\|\beta_2\|^2=\frac23,\qquad
\|\beta_3\|^2=\frac8{45}.
$$

所以一组标准正交基为

$$
\boxed{\frac1{\sqrt2},\quad
\sqrt{\frac32}\,x,\quad
\sqrt{\frac{45}{8}}\left(x^2-\frac13\right)}.
$$

这里正交指函数内积为零；单项式的系数列向量在普通点积下正交，并不能替代积分内积的计算。

## 16. 正交矩阵

来源：LA4.3，第 26–28 页。

### 16.1 定义与等价判据

设 $Q\in\mathbb R^{n\times n}$。如果它的列向量构成标准正交向量组，就称 $Q$ 为**正交矩阵**。

写成 $Q=[q_1\ \cdots\ q_n]$，因为

$$
(Q^TQ)_{ij}=q_i^Tq_j,
$$

所以

$$
\boxed{
Q\text{ 正交}
\iff Q^TQ=E_n
\iff Q^{-1}=Q^T
\iff QQ^T=E_n}.
$$

最后一个条件又说明行向量也构成标准正交向量组。因此检查行或列均可。

**条件说明：**正交矩阵必须是实方阵。一个 $m\times n$ 矩阵也可能满足 $Q^TQ=E_n$，但当 $m>n$ 时，不能据此得到 $QQ^T=E_m$ 或普通逆矩阵。

### 16.2 典型例子与判断

单位矩阵是正交矩阵，旋转形式的矩阵

$$
Q=\begin{bmatrix}\cos\theta&\sin\theta\\-\sin\theta&\cos\theta\end{bmatrix}
$$

也是正交矩阵，因为每列长度为 $1$，两列内积为 $0$。

课件中的

$$
Q=\frac19\begin{bmatrix}1&-8&-4\\-8&1&-4\\-4&-4&7\end{bmatrix}
$$

同样正交。例如第一列的长度平方为 $(1+64+16)/81=1$，前两列的内积为 $(-8-8+16)/81=0$；其余列同样检查。

证明不是正交矩阵时，只需发现一列长度不为 $1$，或两列内积不为零。证明是正交矩阵时，要检查完整条件。

### 16.3 行列式与运算性质

由 $Q^TQ=E_n$，

$$
\det(Q)^2=1,
\qquad\boxed{\det Q=\pm1}.
$$

**逆命题不成立。** 如 $\operatorname{diag}(2,1/2)$ 的行列式为 $1$，但不是正交矩阵。

若 $Q,R$ 都正交，则

$$
Q^T,\quad Q^{-1},\quad Q^k\ (k\in\mathbb Z),\quad QR,\quad Q^*
$$

也都正交。其中

$$
(QR)^T(QR)=R^TQ^TQR=R^TR=E_n,
$$

而伴随矩阵满足

$$
Q^*=(\det Q)Q^{-1}=\pm Q^T,
$$

所以也正交。注意这里的 $Q^*$ 不是共轭转置。

### 16.4 正交矩阵保持几何量（补充）

对标准内积，

$$
(Qx,Qy)=x^TQ^TQy=x^Ty=(x,y).
$$

因此 $Q$ 保持内积、长度、距离，以及非零向量之间的夹角。

同一个欧氏空间的两组标准正交基之间的过渡矩阵也一定正交。若新基 = 旧基 $\times C$，新基向量的内积组成矩阵 $C^TC$，又因新基标准正交，故 $C^TC=E_n$。此时坐标变换可以写为

$$
X=CY,\qquad Y=C^TX.
$$

### 16.5 使 $E_n+t\alpha\alpha^T$ 正交的参数

设 $\alpha\ne0$ 为实列向量，求非零实数 $t$，使

$$
Q=E_n+t\alpha\alpha^T
$$

为正交矩阵。这里用 $t$ 表示课件题目中的未知实数 $x$。

令 $s=\alpha^T\alpha=\|\alpha\|^2>0$。利用

$$
(\alpha\alpha^T)^2
=\alpha(\alpha^T\alpha)\alpha^T
=s\alpha\alpha^T,
$$

以及 $Q^T=Q$，得到

$$
Q^TQ=Q^2=E_n+(2t+st^2)\alpha\alpha^T.
$$

因为 $\alpha\alpha^T\ne O$，正交条件等价于

$$
2t+st^2=0
\iff t(2+st)=0.
$$

题目要求 $t\ne0$，因此唯一答案为

$$
\boxed{t=-\frac2{\alpha^T\alpha},\qquad
Q=E_n-2\frac{\alpha\alpha^T}{\alpha^T\alpha}}.
$$

**几何解释（补充）：**$Q\alpha=-\alpha$，而对任意 $v\perp\alpha$，有 $Qv=v$。所以它把 $\alpha$ 方向反向，保持垂直于 $\alpha$ 的超平面不变，是关于该超平面的反射矩阵，也称 Householder 矩阵。

## 17. 线性变换及其判别

见 LA4.4_VW 第 2–6 页。

### 17.1 保持线性组合

设 $V,U$ 是同一数域 $F$ 上的线性空间。映射 $T:V\to U$ 给每个 $v\in V$ 指定唯一的像 $T(v)$，称 $v$ 为 $T(v)$ 的一个原像。若 $T(u+v)=T(u)+T(v)$ 且 $T(ku)=kT(u)$ 对所有 $u,v\in V$、$k\in F$ 成立，就称 $T$ 为**线性映射**或**线性变换**。两条要求可以合写为

$$
\boxed{T(su+tv)=sT(u)+tT(v)\qquad(u,v\in V,\ s,t\in F)}.
$$

当 $U=V$ 时，称 $T$ 为 $V$ 上的线性变换。若 $T:V\to U$ 还是双射，就得到第 8 节的同构。

取标量 $0$、$-1$，分别得到 $T(0_V)=0_U$ 和 $T(-v)=-T(v)$。反复使用线性性可得

$$
T\left(\sum_{j=1}^r k_jv_j\right)=\sum_{j=1}^r k_jT(v_j).
$$

因此，若 $\sum_j k_jv_j=0_V$ 且系数不全为零，则同一组系数也给出 $\sum_j k_jT(v_j)=0_U$。**线性相关组的像仍然相关。** 无关组的像也可能相关，例如零变换将每个向量都映到零。

检验线性性时可先看零向量。例如 $b\in U$ 非零，$S(v)=T(v)+b$ 满足 $S(0_V)=b$，据此就能排除线性性。对一般映射，零向量被映到零只是线性性的必要条件。

### 17.2 矩阵、几何与函数空间中的例子

- 固定 $c\in F$，$v\mapsto cv$ 是 $V$ 上的数乘变换。$c=0$ 给出零变换，$c=1$ 给出恒等变换 $\operatorname{id}_V$。
- 每个 $A\in F^{m\times n}$ 都给出线性变换 $T:F^n\to F^m$，$T(x)=Ax$，因为 $A(su+tv)=sAu+tAv$。例如 $\begin{bmatrix}1&-1&0\\0&1&0\end{bmatrix}$ 把 $(x_1,x_2,x_3)^T$ 送到 $(x_1-x_2,x_2)^T$。
- 在平面标准基下，$\operatorname{diag}(2,1)$ 将横坐标加倍，$\operatorname{diag}(1,2)$ 将纵坐标加倍。绕原点逆时针旋转 $\theta$ 的矩阵为 $\begin{bmatrix}\cos\theta&-\sin\theta\\\sin\theta&\cos\theta\end{bmatrix}$，其两列分别是旋转后的 $e_1,e_2$。

函数也可以作为输入和输出。记 $C^1[a,b]$ 为 $[a,b]$ 上连续可导的实函数空间。求导和变上限积分分别给出线性映射

$$
\begin{aligned}
D:C^1[a,b]&\to C[a,b], & (Df)(x)&=f'(x),\\
I:C[a,b]&\to C^1[a,b], & (If)(x)&=\int_a^x f(t)\,dt.
\end{aligned}
$$

求导和积分都保持线性组合。微积分基本定理给出 $(If)'=f$，所以 $If$ 确实属于指定的目标空间 $C^1[a,b]$。

## 18. 用表示矩阵求向量的像

见 LA4.4_VW 第 7–14 页。

### 18.1 每一列记录一个基向量的像

设 $T:V\to U$ 线性。给定义域选有序基 $\mathcal B=(\alpha_1,\ldots,\alpha_n)$，给目标空间选有序基 $\mathcal C=(\beta_1,\ldots,\beta_m)$。逐个计算 $T(\alpha_j)$，再用 $\mathcal C$ 展开它。若 $T(\alpha_j)=\sum_{i=1}^m a_{ij}\beta_i$，则 $T$ 的**表示矩阵**为

$$
\boxed{A=[T]_{\mathcal C\leftarrow\mathcal B}
=\bigl[\, [T(\alpha_1)]_{\mathcal C}\ \cdots\ [T(\alpha_n)]_{\mathcal C}\,\bigr]
\in F^{m\times n}}.
$$

定义域的 $n$ 个基向量各给出一列，每一列有 $m$ 个目标基坐标。把这些展开式并排写，就是 $(T(\alpha_1),\ldots,T(\alpha_n))=\mathcal C A$。对坐标为 $X=[v]_{\mathcal B}=(x_1,\ldots,x_n)^T$ 的向量 $v$，线性性给出

$$
T(v)=\sum_{j=1}^n x_j T(\alpha_j)
=\mathcal C AX,\qquad
\boxed{Y=[T(v)]_{\mathcal C}=A[v]_{\mathcal B}=AX}.
$$

反过来，固定这两组基后，任给 $m\times n$ 矩阵 $A$，公式 $T(\mathcal B X)=\mathcal C AX$ 就唯一确定一个线性变换。每个输入向量都恰有一个坐标列 $X$，而左乘 $A$ 保持坐标列的线性组合。当 $U=V$ 且输入、输出都用 $\mathcal B$ 时，将表示矩阵简记为 $[T]_{\mathcal B}$。

### 18.2 多项式求导的矩阵

把求导视为 $D:\mathbb R_4[x]\to\mathbb R_4[x]$，输入和输出都取基 $\mathcal B=(1,x,x^2,x^3)$。这四个基向量的导数依次为 $0,1,2x,3x^2$。按列写出它们在 $\mathcal B$ 下的坐标，得到

$$
[D]_{\mathcal B}=
\begin{bmatrix}0&1&0&0\\0&0&2&0\\0&0&0&3\\0&0&0&0\end{bmatrix}.
$$

例如 $p(x)=a+bx+cx^2+dx^3$ 的坐标为 $(a,b,c,d)^T$。左乘上式得到 $(b,2c,3d,0)^T$，还原为 $p'(x)=b+2cx+3dx^2$。

### 18.3 在非标准基下写像的坐标

设 $\mathbb R^3$ 的基为 $\mathcal B=(\alpha_1,\alpha_2,\alpha_3)$，其中 $\alpha_1=(1,0,1)^T$、$\alpha_2=(0,1,0)^T$、$\alpha_3=(0,0,1)^T$。课件给出 $\sigma$ 作用于各基向量后的标准坐标。为求 $[\sigma]_{\mathcal B}$，将每个像用 $\mathcal B$ 展开，得到

$$
\begin{aligned}
\sigma(\alpha_1)&=(1,0,2)^T=\alpha_1+\alpha_3,\\
\sigma(\alpha_2)&=(-1,2,-1)^T=-\alpha_1+2\alpha_2,\\
\sigma(\alpha_3)&=(1,0,0)^T=\alpha_1-\alpha_3.
\end{aligned}
$$

取右端三个展开式的系数作列，得到

$$
[\sigma]_{\mathcal B}=\begin{bmatrix}1&-1&1\\0&2&0\\1&0&-1\end{bmatrix}.
$$

## 19. 表示矩阵的换基与线性变换的运算

见 LA4.4_VW 第 15–20 页。

### 19.1 定义域和目标空间分别换基

设 $A=[T]_{\mathcal C\leftarrow\mathcal B}$。沿用第 9 节的约定，新基满足 $\mathcal B'=\mathcal B P$、$\mathcal C'=\mathcal C Q$。其中 $P$ 是定义域的 $n$ 阶过渡矩阵，$Q$ 是目标空间的 $m$ 阶过渡矩阵。

若 $X',Y'$ 分别是 $v,T(v)$ 的新坐标，则二者的旧坐标分别是 $PX',QY'$。把旧坐标代入 $Y=AX$，得到 $QY'=APX'$。这个等式对任意 $X'$ 都成立，因此新表示矩阵为

$$
\boxed{B=[T]_{\mathcal C'\leftarrow\mathcal B'}=Q^{-1}AP}.
$$

从右向左读，先用 $P$ 把输入换回旧坐标，用 $A$ 算出像的旧坐标，再用 $Q^{-1}$ 得到像的新坐标。左右两侧的过渡矩阵均可逆，因此 $r(B)=r(A)$。

若 $T:V\to V$，而且输入和输出同时从同一组旧基换到同一组新基，则 $Q=P$。此时

$$
\boxed{B=P^{-1}AP}.
$$

这两个方阵称为**相似矩阵**。同一空间上的线性变换在不同基下的表示矩阵彼此相似。

### 19.2 和、数乘与线性变换空间

若 $S,T:V\to U$ 都线性，定义 $(S+T)(v)=S(v)+T(v)$、$(kT)(v)=kT(v)$。右端使用 $U$ 的运算，所得变换仍保持线性组合。从 $V$ 到 $U$ 的全体线性变换在这两种运算下构成线性空间 $\operatorname{Hom}_F(V,U)$。当 $U=V$ 时也记作 $\operatorname{End}(V)$。

固定两端的基，记 $[T]$ 为 $T$ 的表示矩阵。对每个基向量取像的坐标，就有 $[S+T]=[S]+[T]$、$[kT]=k[T]$。因此第 18.1 节的一一对应 $T\mapsto[T]$ 也是线性同构，进而得到

$$
\boxed{\operatorname{Hom}_F(V,U)\cong F^{m\times n}},\qquad
\dim_F\operatorname{Hom}_F(V,U)=mn.
$$

### 19.3 乘积是映射的复合

设 $T:V\to U$、$R:U\to W$ 都线性。课件把复合 $R\circ T$ 写成乘积 $RT$，即 $(RT)(v)=R(T(v))$。先后两次保持线性组合，故 $RT:V\to W$ 也线性。

给 $W$ 选基 $\mathcal D$，并在中间空间 $U$ 统一使用基 $\mathcal C$。依次计算像的坐标可得

$$
\boxed{[RT]_{\mathcal D\leftarrow\mathcal B}
=[R]_{\mathcal D\leftarrow\mathcal C}\,[T]_{\mathcal C\leftarrow\mathcal B}}.
$$

先作用的 $T$ 对应右边的因子。即使 $R,T$ 都是 $V$ 上的变换，$RT$ 与 $TR$ 的结果也可能不同。

## 20. 像、核、秩与零度

见 LA4.4_VW 第 21–26 页。

### 20.1 哪些向量能得到，哪些向量被映到零？

线性变换 $T:V\to U$ 的**像**（值域）和**核**分别为

$$
\operatorname{Im}T=\{T(v):v\in V\}\subseteq U,\qquad
\ker T=\{v\in V:T(v)=0_U\}\subseteq V.
$$

像含 $0_U$，且 $sT(u)+tT(v)=T(su+tv)$ 仍属于像。核含 $0_V$，且当 $T(u)=T(v)=0_U$ 时，$T(su+tv)=0_U$。由第 4 节的判别法，两者分别是 $U$ 和 $V$ 的子空间。像的维数 $r(T)=\dim(\operatorname{Im}T)$ 称为**秩**，核的维数 $\dim(\ker T)$ 称为**零度**。

**单射与满射（补充）。** 由 $T(u)=T(v)\iff u-v\in\ker T$，可知 $T$ 为单射当且仅当 $\ker T=\{0_V\}$。由像的定义，$T$ 为满射当且仅当 $\operatorname{Im}T=U$。

### 20.2 从表示矩阵求像与核

设 $\dim V=n$、$\dim U=m$，沿用第 18 节的表示矩阵 $A=[T]_{\mathcal C\leftarrow\mathcal B}$。因为 $T(v)=\sum_j x_jT(\alpha_j)$，基向量的像生成整个像空间。由坐标公式 $Y=AX$ 得

$$
\begin{aligned}
\operatorname{Im}T
&=L(T(\alpha_1),\ldots,T(\alpha_n))
=\{\mathcal C Y:Y\in\operatorname{Col}(A)\},\\
\ker T
&=\{\mathcal B X:X\in S_A\},\qquad S_A=\{X\in F^n:AX=0\}.
\end{aligned}
$$

求像的一组基时，先对 $A$ 行化简找出主元列的位置，再取**原矩阵**对应的列，用目标基 $\mathcal C$ 还原。求核的一组基时，解 $AX=0$ 得到基础解系，用定义域的基 $\mathcal B$ 还原。对于标准基下的矩阵映射 $x\mapsto Ax$，像和核就分别是列空间 $\operatorname{Col}(A)$ 与齐次解空间 $S_A$。

坐标映射保持维数，故 $r(T)=r(A)$，$\dim(\ker T)=n-r(A)$。两式相加即得**秩–零度定理**

$$
\boxed{r(T)+\dim(\ker T)=\dim V}.
$$

### 20.3 三维空间中的像平面与核直线

设 $\tau:\mathbb R^3\to\mathbb R^3$ 把 $(x_1,x_2,x_3)^T$ 送到 $(x_1-x_2,x_2,0)^T$。各输出分量都是输入分量的线性组合，所以 $\tau$ 线性。标准基的像依次为 $e_1,-e_1+e_2,0$，前两个向量张成整个 $x_3=0$ 平面。令输出为零，得到 $x_2=0$、$x_1=0$，而 $x_3$ 任意。因此

$$
\operatorname{Im}\tau=L(e_1,e_2),\qquad \ker\tau=L(e_3).
$$

秩为 $2$，零度为 $1$，两者之和等于定义域维数 $3$。

### 20.4 四阶矩阵给出的变换

设 $T:\mathbb R^4\to\mathbb R^4$，$T(x)=Ax$。课件给出的矩阵经初等行变换得到

$$
A=\begin{bmatrix}
1&-1&5&-1\\1&1&-2&3\\3&-1&8&1\\1&3&-9&7
\end{bmatrix}
\ \longrightarrow\
\begin{bmatrix}
1&0&3/2&1\\0&1&-7/2&2\\0&0&0&0\\0&0&0&0
\end{bmatrix}.
$$

前两列是主元列，故 $r(T)=2$。解 $AX=0$ 时 $x_3,x_4$ 是自由变量，所以零度为 $4-2=2$。

## 21. 做题方法与易错点

### 21.1 根据问题选择工具

| 问题 | 优先方法 |
| --- | --- |
| 给定特殊加法、数乘，判断是否为线性空间 | 先查封闭性，再查八条公理；零元、负元按新运算求 |
| 判断已有空间的子集是否为子空间 | 非空与两种封闭性；否定时先查零向量 |
| 求矩阵或多项式空间的一组基 | 写出一般元素，整理成自由参数乘固定元素，再检验无关性 |
| 求齐次解空间的维数与基 | $\dim S_A=n-r(A)$，求基础解系 |
| 求两个子空间的和 | 合并生成向量，再取极大无关组 |
| 求某向量的坐标 | 列出基的线性组合，比较分量或多项式系数 |
| 求从旧基到新基的过渡矩阵 | 各列放入新基向量在旧基下的坐标；方阵情形为 $A^{-1}B$ |
| 已知旧坐标，求新坐标 | 解 $CY=X$；需要显式公式时写 $Y=C^{-1}X$ |
| 求两组基下坐标相同的向量 | 解 $(C-E_n)X=0$，再还原向量 |
| 判断映射是否为同构 | 验证双射与保持加法、数乘；有限维时可先比较维数 |
| 验证给定公式是内积 | 检查对称、线性、正定，尤其注意非零向量自内积严格为正 |
| 求长度、距离与角度 | 先看题目指定的内积，再代入定义 |
| 求标准正交基 | 先求普通基，再 Schmidt 正交化，最后单位化 |
| 判断实方阵是否正交 | 检查 $Q^TQ=E_n$，或检查列向量标准正交 |
| 带参数矩阵的正交性 | 展开 $Q^TQ$；若含 $\alpha\alpha^T$，先化简其平方 |
| 判断映射是否线性 | 若 $T(0_V)\ne0_U$ 即可排除。证明时对任意 $u,v,s,t$ 检验 $T(su+tv)=sT(u)+tT(v)$ |
| 求表示矩阵并计算像 | 按列写出 $[T(\alpha_j)]_{\mathcal C}$ 得到 $A$，再算 $[T(v)]_{\mathcal C}=A[v]_{\mathcal B}$ |
| 求变换在新基下的矩阵 | 写出两端的新基 $\mathcal B'=\mathcal B P$、$\mathcal C'=\mathcal C Q$，再计算 $Q^{-1}AP$ |
| 求复合的矩阵 | 中间空间使用同一组基，先作用的变换对应右因子 |
| 求像与核的基 | 取原矩阵的主元列，用目标基还原像的基。解 $AX=0$，用定义域的基还原核的基 |

### 21.2 易错点速查

| 容易写错的说法 | 正确理解 |
| --- | --- |
| 向量必须是列向量 | 矩阵、多项式、函数也可以是向量 |
| 只给集合，就确定了线性空间 | 还需数域、加法与数乘 |
| 零向量一定是数字 $0$ 或全零数组 | 要由当前加法决定，例如正实数例中的零向量是 $1$ |
| 子集本身能配成线性空间，就是子空间 | 子空间必须继承母空间的运算，并使用同一数域 |
| 对加法、数乘封闭就够了 | 还要确认非空 |
| 含零向量就一定是子空间 | 含零只是必要条件，还需封闭性 |
| 两个子空间的并一定是子空间 | 只有一方包含另一方时才成立 |
| $U\cup W$ 与 $U+W$ 是同一回事 | 和允许从两个空间各取向量相加 |
| $F_n[x]$ 的维数是 $n+1$ | 本课程要求次数小于 $n$，维数为 $n$ |
| 维数等于向量的分量数 | 子空间维数看基的大小；$S_A$ 的维数为 $n-r(A)$ |
| 集合相同，维数就相同 | 维数依赖数域，例如 $\mathbb C$ 在 $\mathbb R$ 上为二维 |
| 同维空间就是同一个空间 | 同一数域上的有限维空间同维只保证同构 |
| 过渡矩阵的行是新基坐标 | 应按列放置 |
| 新基 = 旧基 $\times C$，所以新坐标 = $C\times$ 旧坐标 | 应为旧坐标 = $C\times$ 新坐标 |
| 任意基下都能用坐标点积算内积 | 标准正交基下才能直接这样算 |
| $(u,u)\ge0$ 就足以成为内积 | 还要求只有 $u=0$ 时自内积才为零 |
| 零向量与任何向量的夹角都是 $\pi/2$ | 零向量与任何向量正交，但夹角未定义 |
| 正交向量组一定无关 | 还要每个向量都非零 |
| 无关组逐个单位化后就标准正交 | 单位化不消除不同向量之间的非零内积 |
| 投影系数分母是向量长度 | 应是长度平方 $(b,b)$ |
| Schmidt 每步减去在原向量上的投影 | 应使用先前得到的正交方向 |
| 算出零向量也继续单位化 | 零向量不可单位化；检查输入相关性或计算错误 |
| 列向量两两正交就叫正交矩阵 | 还要都是单位向量，并且是实方阵 |
| $\det Q=\pm1$ 足以推出正交 | 这是必要条件，不是充分条件 |
| 把基向量的像按标准坐标排成列，就得到任何目标基下的矩阵 | 第 $j$ 列必须是 $T(\alpha_j)$ 在题目指定的目标基下的坐标 |
| 两端换基都用 $P^{-1}AP$ | 一般公式是 $Q^{-1}AP$。同一空间的输入和输出同步换基时，$Q=P$ |
| 秩与零度之和等于目标空间的维数 | 两者之和等于定义域维数，即表示矩阵的列数 |

## 22. 复习清单与自测

### 复习清单

- [ ] 能说清线性空间由哪些数据构成，并列出八条公理。
- [ ] 会在特殊运算下求零向量与负向量。
- [ ] 能使用子空间判别法，说明为何非空条件不可遗漏。
- [ ] 能区分子空间的交、并与和，并证明并集的判别条件。
- [ ] 理解基的无关性与生成性分别保证什么。
- [ ] 会求矩阵空间、多项式空间与齐次解空间的基及维数。
- [ ] 能区分向量分量数、空间维数和数域的作用。
- [ ] 能解释坐标的唯一性，区分向量和坐标。
- [ ] 能验证坐标映射是同构，并说明有限维同构的判据。
- [ ] 会按列构造过渡矩阵，能推导 $X=CY$。
- [ ] 会处理逆向换基、连续换基和公共坐标问题。
- [ ] 能验证内积的三条性质，尤其是正定性。
- [ ] 能证明 Cauchy-Schwarz 不等式，并写出等号条件。
- [ ] 能证明非零正交组无关，并说明标准正交基的计算优势。
- [ ] 会推导投影系数，熟练完成 Schmidt 正交化和单位化。
- [ ] 能说明 Schmidt 为什么不改变生成空间。
- [ ] 会检验正交矩阵，理解转置等于逆矩阵及行列式为 $\pm1$。
- [ ] 能化简 $(\alpha\alpha^T)^2$，求出使 $E_n+t\alpha\alpha^T$ 正交的参数。
- [ ] 能用保持线性组合的条件判别线性变换，并说明为什么基向量的像决定整个变换。
- [ ] 会写出不同定义域基和目标基下的表示矩阵，用 $Y=AX$ 求像的坐标。
- [ ] 能从新旧坐标的关系推导 $B=Q^{-1}AP$，并说明何时有 $B=P^{-1}AP$。
- [ ] 会写出和、数乘、复合对应的矩阵，并根据输入、输出维数确定矩阵的大小。
- [ ] 会求像与核的一组基，用秩–零度定理核对维数。

### 自测（补充）

1. 在 $\mathbb R^+(\oplus,\otimes)$ 中，$a\oplus b=ab$、$k\otimes a=a^k$。零向量是什么？$4$ 的负向量是什么？$2\otimes4$ 是多少？
2. 判断 $W_0=\{(x,y,z)^T:x+y+z=0\}$ 与 $W_1=\{(x,y,z)^T:x+y+z=1\}$ 是否为 $\mathbb R^3$ 的子空间。若是，给出基和维数。
3. $\dim\mathbb R_4[x]$ 是多少？$x^4$ 是否属于它？二阶实对称矩阵空间的维数是多少？
4. 向量组 $(1,i)$ 在 $\mathbb C$ 作为实空间、作为复空间时，分别是否线性无关？
5. 两个二维子空间是否一定相等？若它们都在实数域上，是否一定同构？
6. 设旧基为标准基，新基为 $((1,1)^T,(1,-1)^T)$。求过渡矩阵，并求 $v=(3,1)^T$ 在新基下的坐标。
7. 旧基为 $((1,0)^T,(0,1)^T)$，新基为 $((1,0)^T,(0,2)^T)$。哪些向量在两组基下坐标相同？
8. $B(X,Y)=x_1y_1$ 是否是 $\mathbb R^2$ 上的内积？若改为 $x_1y_1+4x_2y_2$，向量 $(1,1)^T$ 的长度是多少？
9. Cauchy-Schwarz 不等式何时取等号？$u=(1,2)^T$、$v=(-2,-4)^T$ 是否取等号？二者夹角是多少？
10. 正交向量组 $(e_1,e_2,0)$ 是否线性无关？$\mathbb R^3$ 中能否有四个非零向量两两正交？
11. 将 $\alpha_1=(1,1)^T$、$\alpha_2=(1,0)^T$ 按此顺序正交单位化。
12. 对 $W=\{x\in\mathbb R^3:x_1+x_2+x_3=0\}$，验证 $\frac1{\sqrt2}(1,-1,0)^T$、$\frac1{\sqrt6}(1,1,-2)^T$ 是否为标准正交基。
13. 若 $Q=\operatorname{diag}(2,1/2)$，是否正交？若实方阵满足 $Q^TQ=E_n$，它的逆矩阵和行列式分别满足什么条件？
14. 设 $\alpha=(1,2)^T$，求非零 $t$ 使 $E_2+t\alpha\alpha^T$ 正交，并写出矩阵。
15. 在 $\mathbb R_3[x]$ 上取 $(f,g)=\int_{-1}^1f(x)g(x)\,dx$。$1$ 与 $x$ 是否正交？$1$ 与 $x^2$ 呢？$x$ 是否为单位向量？
16. 映射 $H:\mathbb R\to\mathbb R$，$H(t)=t^2$，满足 $H(0)=0$。它是否线性？用加法检验。
17. 求导 $D:\mathbb R_3[x]\to\mathbb R_2[x]$ 在单项式基下的矩阵是什么？若定义域改取 $(1,x+1,(x+1)^2)$，目标空间改取 $(1,x-1)$，用换基公式求新矩阵，再用最后一列验算。
18. 对第 17.2 节的求导 $D$ 和积分 $I$，分别求 $(DI)f$ 与 $(ID)g$，其中 $f\in C[a,b]$、$g\in C^1[a,b]$。哪些 $g$ 满足 $(ID)g=g$？
19. 若 $T:\mathbb R^3\to\mathbb R^2$ 把 $(x,y,z)^T$ 送到 $(x-y,y-z)^T$，求它的像、核、秩与零度，并分别判断它是否为单射、满射。

### 答案简要

1. 零向量是 $1$；$4$ 的负向量为 $1/4$；$2\otimes4=4^2=16$。
2. $W_0$ 是子空间，基可取 $(1,-1,0)^T,(1,0,-1)^T$，维数为 $2$。$W_1$ 不含零向量，不是子空间。
3. $\dim\mathbb R_4[x]=4$，基可取 $1,x,x^2,x^3$，所以 $x^4$ 不属于它。二阶实对称矩阵空间维数为 $3$，基可取 $E_{11},E_{22},E_{12}+E_{21}$。
4. 在实数域上无关；在复数域上相关，因为 $i\cdot1-1\cdot i=0$。
5. 不一定相等，例如 $\mathbb R^3$ 中的 $xy$ 平面与 $xz$ 平面；但作为二维实线性空间一定同构。
6. $C=\begin{bmatrix}1&1\\1&-1\end{bmatrix}$，解 $CY=(3,1)^T$ 得 $Y=(2,1)^T$。检查 $2(1,1)^T+(1,-1)^T=(3,1)^T$。
7. $C=\operatorname{diag}(1,2)$，$(C-E_2)X=0$ 给出 $X=(s,0)^T$。实际向量是全部 $(s,0)^T$，即 $x$ 轴。
8. 不是内积，因为非零向量 $(0,1)^T$ 的自内积为 $0$。改后的式子是内积，所求长度为 $\sqrt5$。
9. 当且仅当两向量线性相关；本例 $v=-2u$，取等号，夹角为 $\pi$。
10. 含零向量，所以相关。不能有四个非零向量两两正交，否则得到 $\mathbb R^3$ 中的四个无关向量，与维数矛盾。
11. $\beta_1=(1,1)^T$，$\beta_2=(1,0)^T-\frac12(1,1)^T=\frac12(1,-1)^T$；单位化得 $\frac1{\sqrt2}(1,1)^T,\frac1{\sqrt2}(1,-1)^T$。
12. 是。两向量分量和均为 $0$、内积为 $0$、长度为 $1$；又 $\dim W=3-1=2$，所以它们构成标准正交基。
13. 不正交，因为 $Q^TQ=\operatorname{diag}(4,1/4)\ne E_2$。满足 $Q^TQ=E_n$ 的实方阵有 $Q^{-1}=Q^T$、$\det Q=\pm1$。
14. $\alpha^T\alpha=5$，所以 $t=-2/5$，$Q=\begin{bmatrix}3/5&-4/5\\-4/5&-3/5\end{bmatrix}$。
15. $(1,x)=0$，所以正交；$(1,x^2)=2/3\ne0$，所以不正交。$\|x\|^2=2/3$，所以 $x$ 不是单位向量，单位化后为 $\sqrt{3/2}\,x$。
16. $H(1+1)=4$，而 $H(1)+H(1)=2$，故 $H$ 不满足加法条件。
17. 单项式基下 $A=\begin{bmatrix}0&1&0\\0&0&2\end{bmatrix}$。两端的过渡矩阵为 $P=\begin{bmatrix}1&1&1\\0&1&2\\0&0&1\end{bmatrix}$、$Q=\begin{bmatrix}1&-1\\0&1\end{bmatrix}$，故 $Q^{-1}AP=\begin{bmatrix}0&1&4\\0&0&2\end{bmatrix}$。最后一个基向量的导数为 $2(x+1)=4+2(x-1)$，新目标基下的坐标正是 $(4,2)^T$。
18. $(DI)f=f$，$(ID)g$ 在 $x$ 处的值为 $\int_a^x g'(t)\,dt=g(x)-g(a)$。所以 $(ID)g=g$ 当且仅当 $g(a)=0$。
19. 标准基的前两个像 $(1,0)^T,(-1,1)^T$ 已张成 $\mathbb R^2$，所以像为 $\mathbb R^2$，秩为 $2$，$T$ 是满射。输出为零等价于 $x=y=z$，所以 $\ker T=L((1,1,1)^T)$，零度为 $1$，$T$ 不是单射。
