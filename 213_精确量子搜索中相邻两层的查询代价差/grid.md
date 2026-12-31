# 从有限层到纯整数格点

## 1　纯格点的次数极限

固定非空有限正整数集 $B$，$b=|B|$。以 $\mathcal T_\infty(B)$ 表示[格点采样定理](base/base/base/sampling.md)式 (2) 的 $T_{\rm lat}(\sqrt B)$。即令 $F(z)=g(z^2)$ 为实偶整函数，要求 $g(0)=1,\ g|_B=0,\ |g(j)|\le1$ 对非负整数成立，且
$$
              |F(z)|\le C e^{\tau|\operatorname{Im}z|}.
$$
$\mathcal T_\infty$ 是最小的 $\tau$，常数 $C$ 可依赖函数。这里的无穷下标表示只在整数点约束模。对于任意固定的 $B$，这个解析问题可能低估量子算法的代价。

把[阈值极限定理](hermite.md)推广到 $h=\infty$，有
$$
 \lim_{d\to\infty}8(d+b)\theta_{d,\infty}
 =\lim_{\gamma\downarrow0}8\gamma d_\infty(B,\gamma)
 =\mathcal T_\infty(B)^2 .                                         \tag{1}
$$
上界沿用该章第 3 至 5 节。取格点最优函数，与正弦商的偶次幂相乘。该章式 (6) 的增长界允许常数 $C$，严格余量仅需在正整数上成立。其余正交展开、尾项和指定值修正全部不变。

下界需要控制整数之间的值。令 $m=d+b$，$\gamma=\theta_{d,\infty}$，$p_m=P_B q_{d,\infty}$。只考虑 $8m\gamma\to\lambda^2<\infty$ 的子列。对任意 $t\ge0$，令
$$
 Q_t(x)=p_m(x)e^{-\gamma t}
            \left(1-\frac{\gamma(x-t)}m\right)^m,\qquad
             n_t=\lfloor t+m/\gamma\rfloor .
$$
在 $0\le x\le n_t$ 上括号非负，故 $|Q_t(x)|\le |p_m(x)|e^{-\gamma x}$，在 $x=t$ 取等。于是整数点处 $|Q_t|\le1$，而 $\deg Q_t\le 2m\le D\sqrt{n_t}$，这里 $D$ 不依赖 $t,m$。充分大的 $m$ 下 $t\le n_t$。由[有限区间格点界](base/base/base/sampling.md)式 (9) 得
$$
                  |p_m(t)|e^{-\gamma t}=|Q_t(t)|\le C_D
                              \qquad(t\ge0).
$$
对 $p_m/C_D$ 使用第 9 章式 (3) 的证明，取 $J=0$。提取子列后得到 $p_m(z^2)$ 的局部一致极限 $F(z)$，满足 $|F(z)|\le C_D e^{\lambda|\operatorname{Im}z|}$ 和全部指定值。各个固定的格点仍有模界 1。由此得下界，再用第 2 章式 (5) 得 (1)。

## 2　实尾段右移的误差界

有
$$
  0\le\mathcal T_h(B)-\mathcal T_\infty(B)\le C_B/h
                      \qquad(h\ge1).                               \tag{2}
$$
此外 $\mathcal T_h$ 随 $h$ 不增。事实上第 9 章式 (1) 的移位界给出格点增长界，因为
$|\operatorname{Im}\sqrt{z^2-J}|\le|\operatorname{Im}z|+\sqrt J$。反向把 $z^2$ 换成 $J+z^2$ 时，$|\operatorname{Im}\sqrt{J+z^2}|\le|\operatorname{Im}z|$。若已有实尾段模界 1，用[半平面最大模原理](base/base/roots.md)第 2 节去掉常数即可。因此对有限 $h$，问题也可表述为在格点条件上增补 $[h-1,\infty)$ 的模界，单调性随即成立。

取一个格点最优 $F$。实轴上二阶导数由单位圆上的 Cauchy 估计一致有界。在 $[\sqrt j,\sqrt{j+1}]$ 上将 $F$ 与两个端点间的直线比较，误差至多为
$\|F''\|_{\infty,\mathbb R}(\sqrt{j+1}-\sqrt j)^2/8$。故存在固定 $D>0$，使
$$
                        |F(\sqrt x)|\le 1+D/x\qquad(x\ge1).
$$
存在绝对常数 $a_0>0$ 使 $|\sin v/v|\le1-a_0\min(v^2,1)$ 对全部实数成立。这由原点的二次展开、非零点处的严格界及无穷远衰减得到。

记 $J=h-1$，取 $L>0$ 使 $a_0 L^2\ge D$。对充分大的 $J$ 及全部 $x\ge J$，
$$
                  a_0\min(L^2 x/J^2,1)\ge D/x .
$$
因此 $F(z)\sin(Lz/J)/(Lz/J)$ 在所需实尾段模至多为 1，保留格点条件与指定值，类型至多增大 $L/J$。这证明 (2)，有限多个小层号可以并入常数。

## 3　何时仍会有更高的层起作用

写 $k=\min B$。若每个 $i\in B$ 都满足 $i/k$ 为正奇数的平方，则所有 $\mathcal T_h$ 均等于 $\pi/(2\sqrt k)$。这是[采样定理](base/base/base/sampling.md)与余弦函数的直接结论。

在其他一切情形，对每个有限的 $h$ 都有
$$
                        \mathcal T_h(B)>\mathcal T_\infty(B).        \tag{3}
$$
为证明严格性，由第 9 章第 2 节，取阈值多项式子列的极限 $g$ 作为 $\mathcal T_h$ 的最优解。这些多项式的根全是正实数。局部一致收敛、$g(0)=1$ 和零点稳定性保证 $g$ 也只有正实根。由增长界，其阶至多为 $1/2$。Hadamard 分解给出
$$
                 g(u)=\prod_\nu(1-u/a_\nu),\qquad
                 a_\nu>0,\qquad\sum_\nu 1/a_\nu<\infty .
$$
根必为无穷多个，否则实尾段有界的多项式只能是常数，与指定根矛盾。

假如两种类型相等，$F(z)=g(z^2)$ 也是格点最优函数，同时在 $u\ge h-1$ 有 $|g(u)|\le1$。这些条件恰好足以应用[前稿格点刚性证明](base/base/base/gap.md)第 3 至 5 节。该证明在建立正根乘积后只使用格点最优性、指定值、增长界和一条有界的实尾段，不再依赖算法。具体地，若充分远的两个相邻根之间没有饱和整数点，可用该文式 (6) 的有理扰动及缩放降低格点类型。故每一处这样的根间隙都有饱和整数点。尾段的连续模界使其导数为零。该文式 (8) 的零点计数继而给出 $F'^2/(1-F^2)$ 为有理函数。饱和点的整数二阶差分迫使 $F(z)=\cos(\pi z/(2\sqrt k))$。这要求每个 $i/k$ 都是正奇数的平方，矛盾。

由 (2)、(3)，在后一种情形必有无穷多个不同的 $H$ 使 $\mathcal T_{H-1}>\mathcal T_H$。否则序列最终为常数，与严格不等式及极限冲突。

## 4　两次严格下降之间的距离

记
$$
          \mathcal I_B=\{H\ge2:\mathcal T_{H-1}(B)>\mathcal T_H(B)\}.
$$
由第 9 章极限和前五层的次数等式，$\mathcal I_B$ 中的整数均至少为 6。存在 $\rho_B>0$，使任意 $H<K$ 属于 $\mathcal I_B$ 时，
$$
           \sqrt{K-1}-\sqrt{H-2}\ge\rho_B,\qquad
          \#(\mathcal I_B\cap[2,R])=O_B(\sqrt R).                  \tag{4}
$$
先证明一条一致导数界。对第 3 节选出的所有 $F_h(z)=g_h(z^2)$，实轴上的上确界 $M_h$ 有限。按第 2 节半平面原理，
$$
                |F_h(z)|\le M_h e^{\mathcal T_1|\operatorname{Im}z|}.
$$
若沿某列 $M_h\to\infty$，令 $U_h=F_h/M_h$。其在实轴上的导数由半径 1 的 Cauchy 估计一致有界。取实点 $t_h\ge0$ 使 $|U_h(t_h)|\ge1/2$。因为相邻的 $\sqrt j$ 间距趋于零，且在这些点 $|U_h|\le 1/M_h$，故 $t_h$ 必有界。于是存在子列局部一致收敛到非零整函数，其全部 $\sqrt j$ 都是零点。这与[采样定理证明](base/base/base/sampling.md)第 4 节末尾的 Jensen 计数矛盾。因此 $M_h$ 一致有界，再由 Cauchy 估计得到 $|F_h'(t)|\le D_B$ 对所有实数 $t$ 和所有 $h$ 成立。

只需考虑 $\mathcal I_B$ 中连续出现的两个元素 $H<K$。取第 3 节的正根最优解 $g_H$。它在某个 $u\in(H-2,H-1)$ 满足 $|g_H(u)|>1$，否则按第 2 节的等价表述可行于 $H-1$，矛盾。又因 $\mathcal T_H=\mathcal T_{K-1}$，它也是 $K-1$ 的最优解。

**必须接触。** 存在 $v\in(K-2,K-1)$ 使 $|g_H(v)|=1$。否则，取 $\mathcal T_K$ 的最优解，乘以 $\sin(\epsilon\sqrt x)/(\epsilon\sqrt x)$ 得 $p(x)$，其中 $\mathcal T_K+\epsilon<\mathcal T_H$。它在 $X_K$ 的正点有一致严格余量，包括该开区间的两个端点。因此在端点的小邻域内也有严格余量。在区间剩余的紧集上，按反设 $g_H$ 已有严格余量。故对充分小的 $\delta>0$，
$$
                       G=(1-\delta)g_H+\delta p
$$
在 $X_{K-1}$ 的所有正点有一致严格余量，原点和全部指定根不变。把它换成
$P_B(x)(G/P_B)(\lambda x)$，其中 $\lambda<1$ 充分接近 1。紧集上一致逼近，充分远处 $P_B(x)/P_B(\lambda x)$ 一致趋于 1，缩放后仍保模。增长类型至多为 $\sqrt\lambda\,\mathcal T_H$，因为无穷远的有理因子有界，且所有极点可去。由第 2 节，这与 $K-1$ 的最优性矛盾。

最后，由 $u<H-1<v$ 和 $|g_H(H-1)|\le1$，在 $u,v$ 之间必有根。否则由正根乘积，$\log|g_H|$ 在该段为凹函数，两个端点的函数值一正一零，内点必严格为正。用实轴导数界从 $\sqrt u$ 积到相应的根，再从根积到 $\sqrt v$，得到
$$
        D_B(\sqrt v-\sqrt u)\ge |g_H(u)|+|g_H(v)|>2 .
$$
这给出 (4) 的第一式。因 $\sqrt{H-1}-\sqrt{H-2}\to0$，充分大的相邻元素在平方根尺度上至少相距 $\rho_B/2$，得第二式。

此处的稀疏性描述的是类型有严格落差的层号。对某个固定的权参数，两层最低次数不同，尚不足以断言其类型也严格不同。
