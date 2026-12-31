# 第 7 层和第 16 层的两次下降

## 1　模型和归一化

令 $B$ 为非空有限正整数集，$0<c\le 2/5$，取 $N>\max B$，记
$$
       K_N=\lfloor(1+c)N\rfloor,\qquad
       Y_N=B\cup\{N,N+1,\ldots,K_N\}.
$$
实际标记数 $u\in\{0\}\cup Y_N$。在[层模型](base/base/height.md)中，状态从第 0 层的一个固定单位向量出发。每层有任意有限个坐标。第 $j$ 层与第 $j+1$ 层的一对坐标，每轮查询可以按角度 $2\arcsin\sqrt{(u-j)/(n-2j)}$ 旋转。不同配对不能共用坐标，允许同时旋转。只在 $j<u$ 时跨这条边。每层内部可作免费正交变换。操作清单对各个重量相同，算法只能使用编号不超过 $h$ 的层。

判别要求所有正重量的末态与全零末态正交。搜索要求正重量末态在第 0 层的全部坐标上为零，随后至多再查询一次即可确定一个标记地址。记最少轮数为 $Q_\nu^h(n,Y_N)$，其中 $\nu=\mathrm{dec}$ 或 $\mathrm{find}$。本稿允许输入无关的精确操作，只计算查询成本。定义
$$
           \Lambda_\nu^h(Y_N)=\lim_{n\to\infty}
                      \frac{2Q_\nu^h(n,Y_N)}{\sqrt n}.
$$
对不限层数的情形，以 $\Lambda_\nu^\infty$ 表示一般量子算法相应的极限，见[固定承诺极限](base/base/base/base/limit.md)。下文关于有限层的分离都在上述模型内比较。

## 2　用加权多项式表达修正系数

采用[前稿的记号](base/input.md)，定义
$$
      S_N=\max_{v>K_N}\frac2{\sqrt v}
               \sum_{i\in Y_N}\operatorname{arcosh}\sqrt{v/i},
      \qquad A_N=\text{最大值点}.
$$
这里 $S_N\asymp\sqrt N$，$A_N/N\to a>1+c$。所需参数 $a$ 和 $\gamma$ 由
$$
 \begin{aligned}
 &\int_1^{1+c}\left(\frac1{\sqrt{1-x/a}}-
           \operatorname{atanh}\sqrt{1-x/a}\right)dx=0,\\
 &\gamma=\gamma(c)=\int_1^{1+c}\frac{dx}{x\sqrt{1-x/a}}
 \end{aligned}                                                       \tag{1}
$$
确定。记
$$
    P_B(x)=\prod_{b\in B}(1-x/b),\quad
    X_h=\mathbb Z_{\ge0}\cup[h-1,\infty),\quad X_\infty=\mathbb Z_{\ge0}.
$$
对有限 $h$ 或 $\infty$，$d_h(B,\gamma)$ 是满足下列约束的实多项式 $q$ 的最低次数，
$$
        q(0)=1,\qquad |P_B(x)q(x)|e^{-\gamma x}\le1\quad(x\in X_h).
$$
随 $h$ 增加，约束放宽，$d_h$ 不增。由[端点定理](base/endpoint.md)和[不限层数的公式](base/base/height.md)式 (5)，对各个固定层号及两种任务，
$$
      \Lambda_\nu^h(Y_N)
             = S_N+\frac{d_h(B,\gamma(c))\log N+O_{B,c,h}(1)}{\sqrt{A_N}} .
                                                                    \tag{2}
$$
这个公式的两次极限依次为 $n\to\infty$ 和 $N\to\infty$。两种任务在式 (2) 中的有界余项可能不同。

## 3　同一组参数的全部层号

**具体实例。** 取 $B=\{1,2\}$。在整个闭区间
$$
         0.00170646\le c\le0.00170650
$$
内，包括 $c=1/586$，都有
$$
            d_h=\begin{cases}
              362,&1\le h\le6,\\
              361,&7\le h\le15,\\
              360,&16\le h\le\infty .
            \end{cases}                                             \tag{3}
$$
证明只需要六条不等式。[下一章](certificate.md)给出
$$
    d_1\le362,\quad d_6>361,\quad
    d_7\le361,\quad d_{15}>360,\quad
    d_{16}\le360,\quad d_\infty>359 .
$$
由单调性和整数性得到 (3)。这些界对同一段参数同时成立。没有必要对无穷多个 $h$ 逐个计算。

对 $H=7,16$ 及任意两项任务 $\nu,\mu$，式 (2)、(3) 给出
$$
        \lim_{N\to\infty}\frac{\sqrt{A_N}}{\log N}
          \big(\Lambda_\nu^{H-1}(Y_N)-\Lambda_\mu^H(Y_N)\big)=1 .
                                                                    \tag{4}
$$
例如固定 $c=1/586$，由 (4) 可选一个下界，使每个超过它的 $N$ 都同时满足两处严格不等式。再固定这样的 $N$，由 $\Lambda$ 的定义可取足够大的 $n$ 让两处整数查询轮数也严格分离。输出时如需再核验一次地址，其代价被随 $\sqrt n$ 增长的差额吸收。

最高到第 16 层与不限层数的对数修正系数相同。由此只能得到相应 $\Lambda$ 相差 $O(N^{-1/2})$，不能断定第 16 层在每一个固定承诺上完全达到不限层数的最优值。
