# 哪些情形只用一个多项式就能达到同一首项

## 1　标量问题

沿用[主定理](general.md)的非平凡数据，删掉 $B_k=1$ 的位置。令 $x_k=\sqrt{2k}$。在[整函数问题](support.md)中取这些节点与对应上限，把最小增长型记为 $\sigma_* >0$。取 $P_m$ 为满足下列要求的最小非负整数 $q$，其中 $P$ 为实多项式
$$
 \begin{gathered}
  \deg P\le q,\quad P(-z)=(-1)^qP(z),\qquad
  |P(z)|\le1\quad(-1\le z\le1),\\
  P(1)=A,\qquad |P(1-k/m)|\le B_k\quad(k\in S).
 \end{gathered}
$$
由[两反射实现](prior/prior/prior/prior/prior/earlier/README.md)第 4 节，$P(1-w/m)^2$ 是可实现的双端通过概率。

**定理 D。** 对任意固定的上述数据，存在 $C$ 使对充分大的 $m$，
$$
   \left\lceil \sigma_*\sqrt m-C/\sqrt m\right\rceil
     \le P_m\le \left\lceil\sigma_*\sqrt m+C/\sqrt m\right\rceil .
                                                                    \tag{1}
$$
因此 $T/\sqrt2\le\sigma_*$。第 3、4 节给出取等的充分条件。一般情形不预设两者相等。

## 2　整函数与多项式的双向逼近

对 $q/\sqrt m$ 落在固定有界区间的情形，设 $t=q/\sqrt m$。以下两个集合的 Hausdorff 距离为 $O(1/m)$。

- 全部满足第 1 节第一行和 $P(1)=A$ 的多项式在 $1-k/m$ 的取值向量。
- [整函数定理](support.md)中增长型至多 $t$ 的实偶整函数的节点值集合 $K_t$。

正向只需令 $F(z)=P(\cos(z/\sqrt m))$。它是频率至多 $t$ 的三角和，实轴上有界，且
$$
             \theta_k=\arccos(1-k/m),\qquad
             \sqrt m\,\theta_k=x_k+O(1/m).
$$
给定型上界时，实轴上的一阶导数有统一界，故得到所需误差。

反向给定 $F$，按[周期化证明](prior/integer.md)第 3 节令
$$
     P(\cos z)=\sum_{l\in\mathbb Z}(-1)^{lq}
         \operatorname{sinc}^2(z+l\pi)F(\sqrt m(z+l\pi)).
$$
这里 $\operatorname{sinc}z=\sin z/z$，在 0 取 1。原证明表明频率恰为 $q+2$ 时系数也消失，所以只需 $q$ 次。各权重非负且和为 1，原点精确保留。在 $\theta_k$ 处主权重为 $1-O(1/m)$，其余总权重 $O(1/m)$，故得到同一误差界。

两集合均紧且凸。取 $q=\lceil\sigma_*\sqrt m+C/\sqrt m\rceil$，由[整函数定理 1](support.md)，$K_t-D$ 包含半径至少 $c C/m$ 的原点球，$D$ 为各振幅区间之积。取足够大的 $C$，支撑函数比较即保证多项式取值集合与 $D$ 相交，包括所有要求为零的值。反向当 $q/\sqrt m<\sigma_*$ 时，同一定理的距离下界给出 $\sigma_*-q/\sqrt m\le C/m$，若时间与 $\sigma_*$ 相隔固定距离则由紧性直接排除。这就得到 (1)。

## 3　允许最后一个数量任意远

设 $S=\{a_1<\cdots<a_s\}$，$s\ge2$，令 $b=a_{s-1}$，$c=a_s$。若
$$
           \prod_{i=1}^j\frac{b-a_i}{a_i}
                 \le 1+\sum_{i=1}^j\frac b{b-a_i},
                              \qquad 1\le j\le s-2,                 \tag{2}
$$
则 $T/\sqrt2=\sigma_*$。例如 $b\le2a_1$ 就足够，对最后的 $c$ 没有额外限制。特别地，两层总满足条件。

由[额外保留一个重量的引理](prior/prior/lifting.md)第 1 节，任一 $q<m$ 次的单端算法，都产生同一个重量变量多项式 $H$，次数至多 $q$，且
$$
  H(0)\ge A,\quad |H(a_i)|\le B_{a_i},\qquad
  |H(w)|\le1\quad (b\le w\le2m-b).                                 \tag{3}
$$
这里取充分大的 $m$ 使 $c<2m-b$。只须使 $H(0)=A$ 并把有界区间向左补到 0，即可求下界。

先令各上限均为正。按[交替证明](prior/prior/prior/theorem.md)第 3 节，在 $[b,2m-b]\cup\{a_i\}$ 上对首一 $q$ 次多项式最小化带权最大模，特殊位置用其上限，其他位置用 1。归一到最大比值为 1 后有 $q+1$ 个符号交替的接触点。在 0 的插值系数也交替，故选定整体符号后，该多项式在 0 达到所有可行多项式中的最大值。取其缩小倍数使 0 处恰为 $A$。于是得到
$$
              H(w)=A\prod_{i=1}^q(1-w/t_i),\quad 0<t_1<\cdots<t_q .
$$
交替点之间各有一根。每个严格小于 $b$ 的根前有一个不同的孤立交替点，所以对这些根有 $t_i\ge a_i$，且最多 $s-2$ 个。

任取 $0\le w\le b$，若为根则无需处理。设有 $j$ 个根小于 $w$。若 $j=0$ 结论显然。否则写 $U(v)=\prod_{i\le j}(v/t_i-1),\ V(v)=\prod_{i>j}(1-v/t_i)$，令 $B=U(b)>0$。$V$ 在从 0 到下一根或 $b$ 中较小者之间凸且非负。若下一根在 $b$ 以内，用该根处零值作弦线界。否则用 $AV(b)\le1/B$。这两种情形都给出
$$
               |H(w)|\le U(w)(1-w/b+w/(bB)).
$$
右边在 $b$ 处为 1，在 $(t_j,b]$ 上的对数为凹函数，末端导数为
$$
              \sum_{i=1}^j\frac1{b-t_i}+\frac{1-B}b\ge0 ,
$$
最后用了 (2)。故全段不超过 1。若部分上限为零，先改成小正数，再按固定 $m,q$ 取极限，中央区间的有界性保证系数有收敛子列。于是相同结论仍成立。

令 $R=\sqrt{m-b/2}$，则 $F(z)=H(R^2(1-\cos(z/R)))$ 在整个实轴模不超过 1，型至多 $q/R$，且 $F(0)=A$。精确命中 $k$ 的最小正自变量为 $x_k+O(1/m)$。对最优算法已有 $q=O(\sqrt m)$，故按整函数定理的距离下界，$q/R\ge\sigma_*-O(1/m)$。结合 (1) 与定理 B 得取等。

## 4　前面各点要求精确为零

(2) 并非必需。若所有 $i<s$ 都有 $B_{a_i}=0$，只需
$$
                  \prod_{i<s}|1-w/a_i|\le1\quad (0\le w\le b).      \tag{4}
$$
最后一项 $B_c$ 任意。特别地，若前 $s-1$ 项等距、间距至多为首项的两倍，则由[等距乘积界](prior/prior/prior/prior/cut.md)第 5 节满足 (4)。

将 (3) 中的多项式缩小到 $H(0)=A$。提出因子 $\prod_{i<s}(1-w/a_i)$，把剩余部分除以 $A$ 后写成 $\prod_j(1-\lambda_j w)$。将每个 $\lambda_j$ 在复平面中正交投影到实区间 $[1/(2m-b),1/b]$。对 $w\in[b,2m-b]$，$1/w$ 在此区间内，故每个 $|1-\lambda_jw|$ 只能减小，$c$ 处上限也保留。对 $0\le w\le b$，投影后的这些因子全在 $[0,1]$ 内，再用 (4) 即得补段。余下证明与第 3 节相同。

例如取 $\{1,3,5,7,9,c\}$、$c>9$，前五个位置要求零错误，最后一个可以单独规定容错率。此时 (2) 在第一项就失效，但 (4) 成立。
