# 第十五次作业学习笔记 · 线性变换与换基

[原题](assignment15.pdf) · [提交版 PDF](assignment15-sol.pdf) · [LaTeX 源码](assignment15-sol.tex) · [第四章课程笔记（第 9 节讲坐标变换，第 11 节讲内积）](../../notes/lecture4.md)

## 第 35 题　哪些运算保持线性组合？

判断前先认清输入是什么。第（1）问的输入是向量 $\alpha$，第（3）问的输入是整个多项式 $p$。对任意两个输入 $u,v$ 和任意标量 $s,t$，线性要求

$$
T(su+tv)=sT(u)+tT(v).
$$

| 小问 | 变换 | 判断 | 怎样检验 |
| --- | --- | --- | --- |
| （1） | $\alpha\mapsto\alpha+\alpha_0$ | 非线性 | 零向量被送到非零的 $\alpha_0$。 |
| （2） | $\alpha\mapsto(\alpha,\alpha_0)\alpha_0$ | 线性 | 固定 $\alpha_0$ 后，实内积 $(\alpha,\alpha_0)$ 随 $\alpha$ 线性变化，再用这个标量乘固定向量。 |
| （3） | $p(x)\mapsto p(x+1)$ | 线性 | 在 $sp+tq$ 中代入 $x+1$，得到 $s\,p(x+1)+t\,q(x+1)$。 |
| （4） | $p(x)\mapsto p(x_0)$ | 线性 | 在同一个 $x_0$ 取值，得到 $s\,p(x_0)+t\,q(x_0)$。取值属于 $F$，也可以看成 $F[x]$ 中的常数多项式。 |
| （5） | $p(x)\mapsto xp(x)$ | 线性 | 由分配律，$x(sp+tq)=s(xp)+t(xq)$。这里 $x$ 是固定的多项式因子。 |
| （6） | $A\mapsto A^2$ | 非线性 | 输入由 $I_n$ 加倍为 $2I_n$，输出却由 $I_n$ 变为 $4I_n$，违反齐次性。 |
| （7） | $(x_1,x_2,x_3)^{\mathsf T}\mapsto(x_1,x_2,0)^{\mathsf T}$ | 线性 | 左乘固定矩阵 $\operatorname{diag}(1,1,0)$ 就能实现这一投影。 |

**为什么第（3）问里可以出现加法常数？** 把零多项式代进去就能看出 $p(x+1)$ 和 $p(x)+1$ 的区别。前者在新的自变量处读取 $p$ 的值，仍得到零多项式。后者给输出加上 $1$，得到常数多项式 $1$，和第（1）问的平移一样。要证明前者线性，还要用到表中对 $sp+tq$ 的计算。第（6）问说明，单凭 $T(0)=0$ 无法判定线性。

## 第 37 题　同一组像向量怎样给出两个矩阵？

记 $\mathcal B=(\alpha_1,\alpha_2,\alpha_3)$，$e$ 为标准基。题目给出的六个列向量都是标准坐标。把前三个基向量排成 $P$，把对应的像排成 $Q$，则

$$
P=\begin{pmatrix}-1&0&-3\\0&1&-1\\2&1&0\end{pmatrix},
\qquad
Q=\begin{pmatrix}-5&0&-5\\0&-1&-1\\3&6&9\end{pmatrix}.
$$

对任意向量 $v$，$P[v]_{\mathcal B}=[v]_e$。把这个等式用于每一列，就能决定乘法的顺序。

- **求 $B=[T]_{\mathcal B}$。** 第 $j$ 列要填像向量的坐标 $[\alpha'_j]_{\mathcal B}$。把这一列左乘 $P$，便恢复题给的 $\alpha'_j$。三列合起来是 $PB=Q$。计算时也可以同时对三个右端做消元，将 $(P\mid Q)$ 行化简为 $(I\mid B)$。
- **求 $A=[T]_e$。** 输入与输出都用标准坐标，所以必须有 $A\alpha_j=\alpha'_j$。把三个输入并排，得到 $AP=Q$。此时要在等式两边右乘 $P^{-1}$。

$$
B=P^{-1}Q=\frac15
\begin{pmatrix}4&21&25\\7&-12&-5\\7&-7&0\end{pmatrix},
\qquad
A=QP^{-1}=\frac15
\begin{pmatrix}5&10&-10\\4&-7&2\\-27&36&-6\end{pmatrix}.
$$

第（3）问的 $x=(x_1,x_2,x_3)^{\mathsf T}$ 使用标准坐标，故取 $T(x)=Ax$。例如，$A$ 的第一行直接给出输出的第一分量 $x_1+2x_2-2x_3$。

**用同一个向量验算两个矩阵。** 取 $v=\alpha_1+\alpha_2$。从表的第一行到第二行，在 $\mathcal B$ 坐标这一列左乘 $B$，在标准坐标这一列左乘 $A$。从表的中列到右列，两行都左乘 $P$。

| 向量 | $\mathcal B$ 坐标 | 标准坐标 |
| --- | --- | --- |
| $v$ | $(1,1,0)^{\mathsf T}$ | $(-1,1,3)^{\mathsf T}$ |
| $T(v)$ | $(5,-1,0)^{\mathsf T}$ | $(-5,-1,9)^{\mathsf T}$ |

表中 $(5,-1,0)^{\mathsf T}$ 表示 $5\alpha_1-\alpha_2$，展开正是 $(-5,-1,9)^{\mathsf T}$。也可直接把题给的两个像相加，$\alpha'_1+\alpha'_2=(-5,-1,9)^{\mathsf T}$。

## 第 40、41 题　为什么换基矩阵左右各出现一次？

设 $A$ 是 $T$ 在旧基下的矩阵，$S$ 的各列是新基向量在旧基下的坐标。若输入的新坐标是 $y$，则 $Sy$ 是它的旧坐标，$ASy$ 是输出的旧坐标。最后乘 $S^{-1}$，就把输出写回新基。因此新矩阵 $B$ 满足

$$
By=S^{-1}ASy,\qquad B=S^{-1}AS,\qquad AS=SB.
$$

最后一个等式可以逐列验算。两边的第 $j$ 列都应该是第 $j$ 个新基向量的像在旧基下的坐标。第 37 题里的 $AP=PB=Q$ 正是这个等式。

### 第 40 题与第 41（1）题　把基的顺序倒过来

先看二维情形。新基的第一个向量是 $\alpha_2$，所以第一列要描述 $T(\alpha_2)=a_{12}\alpha_1+a_{22}\alpha_2$。按新顺序 $(\alpha_2,\alpha_1)$ 读系数，第一列便是 $(a_{22},a_{12})^{\mathsf T}$。同理，第二列为 $(a_{21},a_{11})^{\mathsf T}$，得到

$$
B=\begin{pmatrix}a_{22}&a_{21}\\a_{12}&a_{11}\end{pmatrix}.
$$

输入基的次序决定**列**的顺序，输出坐标的次序决定**行**的顺序。三维的第 41（1）题同样把行、列分别倒序。原来的 $a_{33}$ 移到左上角，$a_{11}$ 移到右下角，中间的 $a_{22}$ 留在原位。任意位置都可用 $b_{ij}=a_{4-i,\,4-j}$ 核对。

### 第 41（2）题　把第一个基向量乘以 $k$

输入端有 $T(k\varepsilon_1)=kT(\varepsilon_1)$，所以先把第一列乘以 $k$。输出端要把 $\varepsilon_1$ 的系数换成 $k\varepsilon_1$ 的系数，因此第一行再除以 $k$。这说明 $b_{21}=ka_{21}$、$b_{12}=a_{12}/k$，两次操作在左上角相抵，$b_{11}=a_{11}$。

更一般地，若第 $i$ 个基向量乘以非零数 $s_i$，则 $S=\operatorname{diag}(s_1,s_2,s_3)$，逐项计算得到 $b_{ij}=(s_j/s_i)a_{ij}$。本题取 $(s_1,s_2,s_3)=(k,1,1)$，所以令 $k=1$ 应恢复 $A$。

### 第 41（3）题　把第二个基向量改成 $\varepsilon_1+\varepsilon_2$

把任一向量按新基展开，就能看出第一坐标为什么要减去第二坐标。

$$
u\varepsilon_1+v\varepsilon_2+w\varepsilon_3
=(u-v)\varepsilon_1+v(\varepsilon_1+\varepsilon_2)+w\varepsilon_3.
$$

因此旧坐标 $(u,v,w)^{\mathsf T}$ 变成新坐标 $(u-v,v,w)^{\mathsf T}$。只用这条规则，就能独立算出最容易出错的第二列。其输入为 $\varepsilon_1+\varepsilon_2$，所以先把 $A$ 的前两列相加，得到像的旧坐标。再换成新坐标，得到

$$
\begin{pmatrix}a_{11}+a_{12}\\a_{21}+a_{22}\\a_{31}+a_{32}\end{pmatrix}
\quad\longmapsto\quad
\begin{pmatrix}a_{11}+a_{12}-a_{21}-a_{22}\\a_{21}+a_{22}\\a_{31}+a_{32}\end{pmatrix}.
$$

对第一、三列，输入基向量沿用 $\varepsilon_1,\varepsilon_3$，只需各自改写输出坐标。因此新矩阵的第一列为 $(a_{11}-a_{21},a_{21},a_{31})^{\mathsf T}$，第三列为 $(a_{13}-a_{23},a_{23},a_{33})^{\mathsf T}$。

## 自测

1. 在第 35（2）题中再作用一次 $T$，结果是 $T(\alpha)$ 的多少倍？什么条件下有 $T^2=T$？
2. 第 37 题给出的像满足 $\alpha'_1+\alpha'_2=\alpha'_3$。能否由此找出一个被 $T$ 映为零的非零向量？用标准坐标验算。
3. 在第 41（3）题中，取 $A=\operatorname{diag}(0,1,0)$。直接写出 $T(\varepsilon_1+\varepsilon_2)$ 在新基下的坐标，再与第二列的通式核对。

### 参考答案

1. $T^2(\alpha)=(\alpha,\alpha_0)(\alpha_0,\alpha_0)\alpha_0=\lVert\alpha_0\rVert^2T(\alpha)$。由于 $\alpha_0\ne0$，有 $T(\alpha_0)\ne0$，故 $T^2=T$ 当且仅当 $\lVert\alpha_0\rVert=1$。这时它就是到 $\alpha_0$ 所在直线的正交投影。
2. 取 $v=\alpha_1+\alpha_2-\alpha_3=(2,2,3)^{\mathsf T}$。由线性性，$T(v)=\alpha'_1+\alpha'_2-\alpha'_3=0$。用 $A$ 验算，三行的分子依次为 $10+20-30$、$8-14+6$、$-54+72-18$，都为零。
3. 此时 $T(\varepsilon_1+\varepsilon_2)=\varepsilon_2=-\varepsilon_1+(\varepsilon_1+\varepsilon_2)$。因此第二列为 $(-1,1,0)^{\mathsf T}$。在通式中代入 $a_{22}=1$、其余元素为 $0$，得到同一列。
