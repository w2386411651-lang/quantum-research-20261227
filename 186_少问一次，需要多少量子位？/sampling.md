# 接触点插值与低层算法的下界

## 1　从离散查询到型为 π 的整函数

设 $d_h=d-h,\ A_h=\cos(\pi d_h),\ B_h=\sin(\pi d_h)$，归一化时间预算为 $\lambda>0$。若无穷多个长度上存在末态层上次数至多 $R-1$、查询数 $q\le\lambda T_0\sqrt n/2$ 的可行方案，由[层上分解](machine.md)得到次数至多 $q$ 的 $p_n(w)$，在实区间 $[l,n-l]$ 上模不超过 1，其中 $l=R-2$。令
$$
      F_n(y)=p_n\!\left(l+\tfrac{n-2l}2(1-\cos(2y/\sqrt n))\right).
$$
它是实偶三角和，$|F_n(y)|\le e^{\lambda T_0|\Im y|}$。事实上用变量 $e^{2iy/\sqrt n}$ 乘去负幂后由单位盘最大模原理即得，另一半由偶性。由柯西估计和对角子列，取紧集上一致收敛的极限 $F$。令 $p(w)=F(\sqrt{w-l})$，这是整函数。$p_n$ 在任何固定 $w$ 上趋于 $p$，因为
$$
     y_n=\sqrt n\,\arcsin\sqrt{(w-l)/(n-2l)}
               \longrightarrow\sqrt{w-l},\qquad F_n(y_n)=p_n(w).
$$
特别地 $p(0)=A_h,\ |p(k_i)|\le B_h$，且 $|p(w)|\le1$ 在实数 $w\ge l$ 成立。

引入
$$
        H(z)=p\!\left(M(z^2-d_h^2)/\lambda^2\right),\qquad
        t_i=d_h^2+\lambda^2 k_i/M,\qquad \zeta_i=\sqrt{t_i}.
$$
这是实偶整函数，$|H(z)|\le C e^{\pi|\Im z|}$，因为对 $c\ge0$ 有 $|\Im\sqrt{z^2-c}|\le|\Im z|+\sqrt c$。当 $h$ 充分小、$\lambda$ 充分接近 1 时，
$$
    H(d_h)=A_h,\quad |H(\zeta_i)|\le B_h,\quad
    |H(j)|\le1\quad(j=1,2,\ldots).                                 \tag{1}
$$
最后一条只要求 $M(1-d_h^2)/\lambda^2\ge l$，这在基准点有严格余量。

## 2　精确求和

设 $S_0(z)=\sin(\pi z)/(\pi z)$，在零点取 1。任一具有上述增长界的偶整函数均有
$$
 \frac{H(z)}{S_0(z)}
     =H(0)+2\sum_{j=1}^\infty(-1)^j H(j)\frac{z^2}{z^2-j^2}
                      \qquad(z\notin\mathbb Z).
$$
证明可对 $H(v)/((v^2-z^2)\sin(\pi v))$ 在实部和虚部绝对值不超过 $m+1/2$ 的方形边界积分。边界上 $|H(v)/\sin(\pi v)|$ 一致有界，积分为 $O(1/m)$。取 $0,\pm j,\pm z$ 的留数得式，级数在避开极点的紧集上一致绝对收敛。

对 $H(z)-\cos(\pi z)$ 应用此式，再减去 $z=d_h$ 的等式。定义
$$
     D_i(H)=\frac{H(\zeta_i)-\cos(\pi\zeta_i)}
                      {\pi^2 S_0(\zeta_i)(t_i-d_h^2)} .
$$
由 $H(d_h)=A_h$ 得
$$
 D_i(H)=\frac{2}{\pi^2}\sum_{j\ge1}
    \frac{j^2}{j^2-d_h^2}
        \frac{(-1)^j H(j)-1}{t_i-j^2}.                            \tag{2}
$$
令 $W_h(t)=\prod_{j=2}^N(t-j^2)/\prod_i(t-t_i)=\sum_i c_i(h)/(t_i-t)$，这里也依赖 $\lambda$。由交错位置 $0<t_1<1$ 及 $(i-1)^2<t_i<i^2$ 对 $i\ge2$，有
$$
 c_1(h)<0,\quad c_i(h)>0\ (i\ge2),\quad\sum_i c_i(h)=-1.
$$
$W_h(1)>0$，$W_h(j^2)=0$ 对 $2\le j\le N$，而 $W_h(j^2)>0$ 对 $j>N$。给 (2) 加权即得必要条件
$$
  \sum_i c_i(h)D_i(H)
    =\frac{2}{\pi^2}\sum_{j\ge1}\frac{j^2 W_h(j^2)}{j^2-d_h^2}
                         [(-1)^jH(j)-1]\le0 .                      \tag{3}
$$
等式只需要增长界及 $H(d_h)=A_h$。不等式才用到所有整数 $j$ 的界。

## 3　把同一容错率收紧一点

取 $\lambda=1+u h$，$u$ 固定，$h\downarrow0$。记 $s_1=1,\ s_i=(-1)^i$ 对 $i\ge2$，这是各 $\cos(\pi z_i)$ 的符号。令 $Y_i$ 为 $D_i$ 中用 $s_iB_h$ 代替 $H(\zeta_i)$ 的值。定义
$$
          r_1=-1/(\beta-d),\qquad r_i=1/(z_i+d)\quad (i\ge2).
$$
由 $\zeta_i'=(-d+u(z_i^2-d^2))/z_i$ 在 $h=0$ 处成立，逐项求导得到
$$
                 Y_i=h(u+r_i)+O(h^2).                             \tag{4}
$$
具体地，第一项的目标是 $\cos(\pi(\beta+h))$，其余是 $\cos(\pi(z_i-h))$，导数符号恰相反。第一项要求 $D_1\le Y_1$，其余各项要求 $D_i\ge Y_i$，因为对应的 $S_0$ 与目标同号或异号。这里各取了一侧必要条件。结合 $c_i(h)$ 的符号，
$$
             0\ge\sum_i c_i(h)D_i
               \ge\sum_i c_i(h)Y_i=h(u_*-u)+O(h^2).
$$
若 $u<u_*$，对一切充分小的固定 $h>0$ 矛盾。这证明[定理 1](theorem.md)中所需的全部低层下界。若输出在 $h=0$ 与基准重合且对小正 $h$ 严格满足上述各个单侧要求，则由于 $B_0>0$，另一侧也自动满足，后面的构造会用到这一点。

临界点 $h=0$ 时，若 $\lambda<1$ 且接近 1，只用 $k_1=b$ 及[单重量投影](machine.md)第 4 节，取 $l=0$，$N=1$。此时 $d<\zeta_1<\beta$，(2) 给出 $D_1\ge0$，于是 $H(\zeta_1)\ge\cos(\pi\zeta_1)>B_0$。由预算单调性，这给出不限制层数的首项下界。
