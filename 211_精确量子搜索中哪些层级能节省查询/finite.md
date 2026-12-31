# 给定带宽时的有限次数界

## 1　剩余各层合计还能节省多少

固定非空有限正整数集 $B$，令 $\gamma>0$ 充分小。写 $d_h=d_h(B,\gamma)$，$m=d_\infty+|B|$。由[格点次数极限](base/grid.md)，$m\asymp_B 1/\gamma$。对所有正整数 $h$ 有同一个常数 $C_B$，使
$$
  0\le d_h-d_\infty\le\left\lceil C_B\,m/h\right\rceil,\qquad
            d_h=d_\infty\quad(h>C_Bm^2).                           \tag{1}
$$
取 $\gamma=\gamma(c)$ 时，这立即给出
$$
 \begin{aligned}
   \sum_{H>h}\Delta_H(B,c)&=O_B(1+1/(ch)),\\
   \#\{H\ge2:\Delta_H(B,c)>0\}&=O_B(c^{-1/2}).
 \end{aligned}                                                       \tag{2}
$$
第一式由望远镜求和得到。第二式取 $h=\lceil\sqrt m\rceil$，到 $h$ 为止至多 $h-1$ 次变化，其后每次至少下降 1。特别地，一旦 $h\ge C_B m$，后面至多还有一次系数下降，且若发生只降 1。这里讨论前面两次查询极限之后的差，不要求查询公式的余项随 $h$ 一致。

## 2　在实数点控制加权多项式

设 $\deg p\le m$，且 $|p(j)|e^{-\gamma j}\le1$ 对所有非负整数成立。只需 $m\gamma$ 有固定上界且 $m$ 充分大。令
$$
           f(s)=p(s^2)e^{-\gamma s^2}\qquad(s\in\mathbb R).
$$
有常数 $C,D$ 仅依赖 $m\gamma$ 的上界，使
$$
 \begin{aligned}
         |f(s)|+|f'(s)|&\le C\qquad(s\in\mathbb R),\\
         |f(\sqrt x)|&\le 1+D/x\qquad(x\ge1).
 \end{aligned}                                                       \tag{3}
$$
首先由[前稿第 12 章](base/grid.md)第 1 节的切线多项式 $Q_t$ 的证明，$|p(x)|e^{-\gamma x}$ 在整个非负轴上有一致常数界。该证明仅用格点条件和 $m\gamma$ 有界。对每个实数 $s$，设
$$
      V_s(y)=p(y^2)e^{-\gamma s^2}
            \left(1-\frac{\gamma(y^2-s^2)}m\right)^m,\qquad
            L=s^2+m/\gamma.
$$
在 $|y|\le\sqrt L$ 上括号非负，故 $|V_s(y)|\le |f(y)|$，而 $V_s(s)=f(s)$、$V_s'(s)=f'(s)$。多项式 $V_s$ 的次数不超过 $4m$。

在 $[-a,a]$ 上，次数不超过 $l$ 的多项式 $V$ 满足
$$
            |V'(y)|\le e\,l\,\|V\|_{[-a,a]}/\sqrt{a^2-y^2}
                              \qquad (|y|<a).
$$
对 $l\ge1$，将 $V(a\cos z)$ 写成次数不超过 $l$ 的三角多项式。与[格点采样界](base/base/base/base/sampling.md)式 (10) 相同，复平面上其模至多为实轴上界乘 $e^{l|\operatorname{Im}z|}$。在实轴各点用半径 $1/l$ 的 Cauchy 估计再取链式法则即得。

取 $a^2=L$，得 $|V_s'|\le C_1\sqrt{m\gamma}$ 在 $y^2\le s^2+m/(2\gamma)$ 上成立。这已经给出 $f'$ 的界。然后令 $a^2=s^2+m/(2\gamma)$ 并对 $V_s'$ 用同一估计，得到 $|V_s''|\le C_2m\gamma$ 在 $y^2\le s^2+m/(4\gamma)$ 上成立。

对每个整数 $j\ge1$，若 $|f|$ 在 $[\sqrt j,\sqrt{j+1}]$ 的最大值超过 1，则取一个内部最大点 $s$。由 $V_s'(s)=0$ 及 $|V_s(\sqrt j)|\le1$，在两点间使用 Taylor 公式，得
$$
                |f(s)|\le1+\tfrac12 C_2 m\gamma
                                    (\sqrt{j+1}-\sqrt j)^2 .
$$
这就证明了 (3)。

## 3　用少量附加根压低连续尾段

现在取 $p=P_Bq$ 为纯格点最低次数的一个可行解。令 $J=h-1$ 和 $R=32m/\gamma$。先看 $J$ 超过一个固定正常数而 $J<R$ 的情形。取 $2A^2>D$，记
$$
    k=\left\lceil A\sqrt R/J\right\rceil,\qquad
    W(x)=\frac{T_k((R+J-2x)/(R-J))}{T_k((R+J)/(R-J))},
$$
其中 $T_k$ 是第一类 Chebyshev 多项式。这里 $\sqrt R=O_B(m)$，所以把 $J$ 的固定下限取得足够大就有 $k\le m$。在 $[0,J]$ 上 $0<W\le1$，且 $W(0)=1$。在 $[J,R]$ 上，
$$
              |W|\le (1+2k^2J/R)^{-1}\le(1+D/J)^{-1}.
$$
这是因为 $T_k(1+t)\ge1+k^2t$ 对 $t\ge0$ 成立，可写 $1+t=\cosh v$，用 $\sinh(kv/2)\ge k\sinh(v/2)$。结合 (3) 可知 $pW$ 在 $X_h\cap[0,R]$ 加权后满足所需模界。

还需核查 $x\ge R$。在 $[0,R/2]$ 上 $|pW|\le C e^{\gamma R/2}$。次数至多 $2m$ 的多项式在此区间外的值可由实轴界乘 $T_{2m}(4x/R-1)$ 控制。事实上若在某个区间外点违反，将多项式缩小到恰在该点等于相应 Chebyshev 多项式。两者之差在区间内的 $2m+1$ 个交替点上交替变号，连同区间外零点就超过次数限制。故
$$
               |p(x)W(x)|e^{-\gamma x}
             \le C e^{\gamma R/2-\gamma x}(8x/R)^{2m}<1 .
$$
最后一式因右端在 $x\ge R$ 上递减，在 $R$ 处为 $C\exp((-16+2\log8)m)$。若 $J\ge R$，直接取 $W=1$，同样的外推已经足够。

于是除了有限多个小 $J$，所需新增次数至多 $\lceil C_B m/h\rceil$。对剩余层号，$d_1=O_B(m)$ 可由第 5 章的次数极限得到，增大常数即可。由 $R=O_B(m^2)$，式 (1) 全部得证。

## 4　固定次数时的间距

若固定次数 $d$，让阈值 $\theta_{d,h}$ 随层号变化，记
$$
      I_d=\{H\ge2:\theta_{d,H-1}>\theta_{d,H}\}.
$$
则存在仅依赖 $B$ 的正常数 $\rho$，使每对 $H<K$ 属于 $I_d$ 时，
$$
                \sqrt{K-1}-\sqrt{H-2}\ge\rho.                     \tag{4}
$$
只需证明相邻两项。取 $\theta=\theta_{d,H}=\theta_{d,K-1}$。由[交替点和唯一性](base/degree.md)，在这一参数下两个层号有共同的唯一可行解 $q$。加权函数 $P_Bq e^{-\theta x}$ 在 $(H-2,H-1)$ 必有越界点，在 $(K-2,K-1)$ 必有接触点。否则前者可行于第 $H-1$ 层，或后者的交替点全部保留到第 $K$ 层，均与严格落差矛盾。

因为全部根均为正实数，两个点之间若没有根，对数模严格凹，就会在中间的整数 $H-1$ 越界。令 $p=P_B q$，在平方根坐标中从越界点到根再到接触点，函数值变化的绝对量合计超过 2。此时 $m=d+|B|$，$m\theta$ 有一致上界，因为 $\theta\le\theta_{d,1}$，可用[阈值极限](base/hermite.md)。用 (3) 的导数界就得 (4)。有限多个小 $d$ 由每个 $I_d$ 有限并入常数。

固定次数的结果说明 $\#(I_d\cap[2,R])=O_B(\sqrt R)$ 对次数一致。固定 $c$ 时不同层级下降可能涉及不同次数，不能直接把这个间隔推广到式 (2) 中的全部层号。
