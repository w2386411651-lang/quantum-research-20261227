# 用前两个正节点筛掉整段整数长度

2026 年 12 月 27 日整合前稿 · 本地研究稿 · 

## 一　节点比值的单调性

取整数 $d,v\ge2,\ T=d+v-1$。置 $a=(d-1)/2,\ H=m-a$，$h=H+j$ 取 $j=-a,-a+1,\ldots,a$。本篇把 $H>a$ 当作连续参数，需要整数解时再要求 $m$ 为整数且 $m\ge T+1$。设 $W(x)=\prod_h(h^2-x^2)$。由[等高交替的存在唯一性](prior/previous/base/prior/monotone.md)，实极小元给出 $v$ 个峰和 $v-1$ 个内根。两组各自关于零对称，在 $(-H+a,H-a)$ 内严格交替。以 $D,Q$ 分别记峰和内根的首一多项式。记全部正节点（两组混排）为
$$
 0<x_1(H)<\cdots<x_{v-1}(H)<H-a .
$$
对应的外参数全部等于 1 时记正节点为 $\lambda_i$。逐参数单调性和齐次性给
$$
             H-a < x_i/\lambda_i < H+a,\qquad
                  x_i/H\longrightarrow\lambda_i .
$$
令 $\rho_h=hQ(h)/D(h)$。按[运动公式](prior/previous/base/gap.md)第 2 节，峰与内根都满足
$$
 \frac{x_i'}{x_i}=g(x_i^2),\quad
 g(y)=\frac{\sum_h\rho_h/[h(h^2-y)]}{\sum_h\rho_h/(h^2-y)}
 \qquad(0\le y<(H-a)^2).                                         \tag{1}
$$
以 $w_h\propto\rho_h/(h^2-y)$ 为和等于 1 的正权。$g$ 为 $1/h$ 的带权平均。因权重和 $1/h$ 同向严格递减，$g$ 大于等权平均，后者又大于 $1/H$。对 $y$ 求导，
$$
  g'(y)=\operatorname{Cov}_w(1/h,1/(h^2-y))>0 .
$$
严格正可由两两差的乘积展开。于是 $x_i/H$ 随 $H$ 严格增大，$x_i/x_j$ 在 $i>j$ 时也严格增大。取极限得
$$
        H>x_1/\lambda_1>x_2/\lambda_2>\cdots>x_{v-1}/\lambda_{v-1}>H-a .
                                                                  \tag{2}
$$

## 二　两个正节点之比的显式误差

固定 $i\ge2$，取 $H\ge H_0>a$，令 $q=a/H_0$。当 $q+\lambda_i<1$ 时，置
$$
 B_i=(1-q^2)((1-q)^2-\lambda_i^2)(1-\lambda_i^2),\qquad
 C_i=\frac{a^2\lambda_1\lambda_i^3}{B_i}.
$$
若 $k=x_1$，则有
$$
             k\frac{\lambda_i}{\lambda_1}-\frac{C_i}{k}
            <x_i< k\frac{\lambda_i}{\lambda_1}.                   \tag{3}
$$
右侧已由 (2) 给出。为证左侧，在 $u\ge H$ 处把外参数换成 $u+j$。两个变量的协方差不超过各自取值极差之积的四分之一，这是因为分别减去区间中点后方差至多为半极差的平方，再用柯西不等式。对 $0\le y\le x_i(u)^2<\lambda_i^2u^2$ 有
$$
 g'(y)\le\frac14\frac{2a}{u^2-a^2}\,
  \frac{4au}{((u-a)^2-y)((u+a)^2-y)}
 \le\frac{2a^2}{u^5 B_i}.
$$
由 (1) 得 $(\log(x_i/x_1))'\le 2a^2\lambda_i^2/(u^3 B_i)$。积分至无穷，使用 $e^{-t}\ge1-t$ 和 $H>k/\lambda_1$ 即得 (3)。若分母条件不满足，仅使用 (2)。

一旦 $x_1$ 为整数，第二个正节点必须位于长度 $C_2/k$ 的短区间内。即使待搜的 $k$ 上限很大，也只需找齐有整数落入的那些区间。
