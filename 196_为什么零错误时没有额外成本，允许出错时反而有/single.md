# 从哪一次查询开始，多一类例外会改变最优错误率

## 1　有限长度的分界

沿用[一般模型](theorem.md)。$b=\min S$，$L=\max S$，令 $E_q(S)$ 为 $q$ 次查询的最小最坏错误率，所有允许输入同样受保护。$E_q(b)$ 表示仅要求处理 $0,b$ 两个少数位数的情况。令
$$
 q_0(b)=\frac{\pi}{4\arcsin\sqrt{b/(2m)}},\qquad
 q_c(b,L)=\frac{\pi}{4\arcsin\sqrt{(b+L)/(4m)}}.
$$

**定理 2。** 若 $L/b\le 2+\sqrt2$，在 $1\le q<m$ 且 $q<q_0(b)$ 时，
$$
 \boxed{\quad E_q(S)=E_q(b)\quad\Longleftrightarrow\quad q\le q_c(b,L).\quad}      \tag{1}
$$
中间可以有任意多个指定重量。只比较最小、最大例外数，就能确定什么时候最简单的单层最优方案开始失效。$q=0$ 时两者同为 $1/2$。当 $q\ge q_0(b)$ 且 $q<m$，单层已能零错误，多层是否也能零错误需另行判断。

例如 $m=307,b=1,L=3$ 时，$13<q_c<14$，$19<q_0<20$。到第 13 次为止两个问题有相同的最优错误率。在 14 至 19 次时 (1) 给出严格分离。在 20 至 27 次时，单层已没有错误，双层仍然不行。第 28 次双层也能保证正确。详见[全预算的整数证书](example/proof.md)。

## 2　单层的完整答案

令 $T_q(\cos x)=\cos(qx)$，$r=m-b$。若 $1\le q<m$，置
$$
 u=\frac{\pi}{2q},\qquad
 v=\max\left\{0,\arctan\!\left(\frac{r/m-\cos u}{\sin u}\right)\right\}.
$$
那么
$$
                       \boxed{E_q(b)=\sin^2(qv).}                   \tag{2}
$$
若 $q<q_0$，则 $0<v<u/2$。令 $\rho=m/\cos v$。因为 $r/\rho=\cos(u-v)$，多项式 $F(z)=T_q(z/\rho)$ 在 $m$ 处取 $\cos(qv)$、在 $r$ 处取 $\sin(qv)$。它在整个区间 $[-m,m]$ 有界，奇偶性与次数一致，故可实现。另一方面，在 $\pm r$ 和 $q-1$ 个内点 $\rho\cos(j\pi/q)$，$1\le j<q$，它取得交替值。内部取值模为 1。把这 $q+1$ 个点用于[一般证明](theorem.md)第 2、3 节的插值，任何更小的错误都将要求端点更大、而插值上界更小，矛盾。即使只要求相同错误，达到上限也迫使每个插值点都取到指定符号和模长，故投影多项式在此约束下唯一。

若 $q\ge q_0$，有 $q\ge2$，且 $r/m\le\cos u$。在 $[-r,r]$ 上取 $T_q(z\cos u/r)$，在两个端点为零。对 $z\ge r$，其绝对值在 $[r,m]$ 上从零增至至少 1，因为 $T_q$ 自最右零点起单调递增。除以其在 $m$ 的值后即可精确实现。

两个方向的上限不同时，若 $0\le B<A\le1$ 分别要求漏报概率至多 $B^2$ 和常值输入成功概率至少 $A^2$，记 $\theta=\arccos A,\ \phi=\arccos B$。相同论证给出
$$
        \boxed{\quad r/m\le\cos(\phi/q)/\cos(\theta/q).\quad}       \tag{3}
$$
具体地，取 $T_q(z\cos(\phi/q)/r)$，在 $r$ 的值为 $B$。在 $m$ 的值为所有符合单层截断约束的投影的最大值，依据仍是两端及内部交替点。若大于 1，除以该值后实现。例外情形 $q=1,B=0$ 时，投影在 $\pm r$ 为零，只能恒零，与 (3) 一致。

## 3　重用交替点，证明严格失效

设 $1\le q<q_0(b)$。写 $\lambda=L/b$，则
$$
 \frac{m-L}{\rho}
        =\lambda\cos(u-v)-(\lambda-1)\cos v.                        \tag{4}
$$
对于 $q\ge2$，最大内部插值点在双层的中央截断区间内。确实，(4) 右边随 $v$ 增加而增加，且
$$
 1-\lambda(1-\cos u)\ge\cos(2u)
 \quad\Longleftrightarrow\quad
 \lambda\le2(1+\cos u),
$$
最后条件由 $q\ge2,\lambda\le2+\sqrt2$ 保证。$q=1$ 时没有内部点。因而若在全部指定层上达到单层错误，按第 2 节同样的插值，**截断至 $L$ 的投影也必须等于 $F$**。这一步不能直接使用只保留到 $b$ 的截断，因为较高例外层的值可能已被改动。

在 $[m-L,m-b]$ 上，$F$ 随 $z$ 增加而增加，最右值已是 $\sin(qv)$。因此只需检查最左值是否至少为 $-\sin(qv)$。若通过，所有中间层均合格，可直接实现。若失败，唯一性排除了全部达到单层错误的算法。有限维紧致性见[前期证明](prior/cut.md)第 2 节，所以误差严格变大。

最左值条件等价于 $(m-L)/\rho\ge\cos(u+v)$，对 $q=1$ 也成立。代入 (4) 得
$$
 \tan v\ge\frac{\lambda-1}{\lambda+1}\tan(u/2)
 \quad\Longleftrightarrow\quad
                  1-\cos u\ge\frac{b+L}{2m}.
$$
这就是 (1)。

## 4　为什么会出现 14.64%

在分界等号处，单层最优错误为
$$
 \sin^2\left(q\arctan\left(\frac{\lambda-1}{\lambda+1}
                          \tan\frac{\pi}{4q}\right)\right).
$$
即使某个实分界点不对应整数长度，此式仍能给出极限。固定 $\lambda$ 让 $q$ 增长，它趋于
$$
        \sin^2\left(\frac{\pi}{4}\frac{\lambda-1}{\lambda+1}\right).
$$
$\lambda=3$ 时就是 $\sin^2(\pi/8)=(2-\sqrt2)/4$。[整函数证明](limit/proof.md)进一步解出分界两侧的最少查询次数首项，均含有界的加法误差。本节从有限长度交替插值独立推出分界，未使用整函数极值解。
