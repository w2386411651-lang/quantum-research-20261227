# 远段零点给出的函数及其局部导数

## 1　可以预先指定尾部精度

固定有限正整数集 $B$、实数 $0<c\le2/5$ 和最高层号 $h\ge3$。令
$$
 \begin{aligned}
  J&=h-1,\quad X_h=\mathbb Z_{\ge0}\cup[J,\infty),\\
  K_N&=\lfloor(1+c)N\rfloor,\quad I_N=\{N,\ldots,K_N\},\quad
                      Y_N=B\cup I_N,\quad P_B(u)=\prod_{b\in B}(1-u/b).
 \end{aligned}
$$
沿用[前稿的半平面参数](base/base/degree.md)，
$$
 \begin{aligned}
    S_N&=\max_{v>K_N}\frac2{\sqrt v}\sum_{i\in Y_N}
                             \operatorname{arcosh}\sqrt{v/i},
       \qquad A_N=\text{取得最大值的点},\\
    a&=\lim_{N\to\infty}A_N/N>1+c,\qquad
                 \gamma=\int_1^{1+c}\frac{dx}{x\sqrt{1-x/a}} .
 \end{aligned}                                                       \tag{1}
$$
极大点、极限的存在及 $S_N\asymp\sqrt N$ 见该文第 2 节及[参数方程](base/base/lattice.md)。只需考虑充分大的 $N$。

设 $q$ 是满足 $q(0)=1$ 和 $|P_Bq|e^{-\gamma u}\le1$ 于 $X_h$ 的最低次数多项式。记 $d_h=\deg q$。可选其全部根大于 1，见[交替点证明](degree.md)。把 $q$ 的根按重数加入 $B$ 得多重集 $E_0$。写
$$
   m=|E_0|=|B|+d_h,\qquad \kappa=\frac{m}{2a},\qquad
                           f(u)=P_B(u)q(u)e^{-\gamma u}.
$$
以下假设 $m>0$。

**输入引理。** 给定任意固定 $\delta>0$，对充分大的 $N$ 有实整函数 $g_N$，满足
$$
 \begin{aligned}
    &g_N(0)=1,\qquad g_N|_{Y_N}=0,\qquad G_N(z)=g_N(z^2),\\
    &|G_N(z)|\le C e^{\sigma_N|\operatorname{Im}z|},\qquad
           \sigma_N=S_N+\frac{d_h\log N+O(1)}{\sqrt{A_N}},\\
    &\sup_{u\ge0}|g_N(u)-f(u)|\le\delta+o(1),\\
    &\sup_{x\in\mathbb R,\ |x|\le N^{1/8}} |G_N^{(j)}(x)|=O_j(1)
                                   \quad(j=0,1,\ldots).
 \end{aligned}                                                       \tag{2}
$$
在每个固定复紧集上，
$$
           g_N(u)=f(u)-\kappa u f(u)\frac{\log N}{N}+O(N^{-1}).     \tag{3}
$$
所有固定阶的导数都保留同阶的余项，常数可依赖 $\delta,B,c,h$。尤其当 $|f(v)|=1$ 且 $v>0$ 时，(3) 给出向模小于 1 的方向移动的确定符号。

## 2　前稿构造中需要改变的常数

把 (1) 中的 $B$ 换成 $E_0$，记对应量为 $S',A'$。按[前稿构造](base/base/degree.md)第 5 节取
$$
                   \sigma_N=S'+D/\sqrt{A'},
$$
把原来的常数 4000 换成充分大的固定 $D$，使 $D/2>802+\max(0,\log(2/\delta))$。具体地，[对数势与离散化估计](base/base/blaschke.md)式 (10) 给出原点和远段右边的对数势差在辅助区间长度趋于无穷时大于 $D/2$，而离散化增加的对数误差至多为 800。因此极限前的归一化多项式 $p_l$ 在 $K_N<u\le l$ 上模至多为 $\delta/2$。这些多项式的指定根为 $E_0\cup I_N$，其余根全大于 $K_N$。$l$ 在这里仅为构造 $g_N$ 的辅助长度，先固定 $N$ 再令 $l\to\infty$。

因 $D$ 固定，[前稿的半平面分解](base/base/degree.md)式 (4) 至 (7) 对 $E_0$ 原样成立。其解析余因子在固定复圆盘上为 $1+O(e^D |u|/N)$。低重量乘积只需根列表固定，所以下界约束集合换成 $X_h$ 不改变这一步。沿局部一致收敛的子列取 $p_l\to g_N$，得到 (2) 前两行及 (3)。固定正整数重量集下关于物理输入长度的极限不参与这里的子列选择。

当 $N\le u\le K_N$ 时每个远段因子模至多为 $c$，故 $|g_N(u)|\le C(1+K_N)^m c^{|I_N|}$。在 $0\le u\le N$ 上，
$$
         |g_N(u)|\le C(1+u)^m\exp\left(-u\sum_{i\in I_N}1/i\right)
                         \le C(1+u)^m e^{-c' u}
$$
其中 $c'>0$ 固定。两式均由极限前的乘积逐因子得到。结合 $f$ 的指数衰减与紧集收敛，得 $\sup_{[0,K_N]}|g_N-f|=o(1)$。在其余区间用 $\delta/2$ 的模界即得 (2) 第三行。

## 3　随参数扩大的区间上的导数

固定充分大的 $N$，以 $p_l$ 的所有远段指定根和自由根组成多重集 $Z_l$，均不小于 $N$。对充分大的 $l$，
$$
         c'\le\sum_{r\in Z_l}\frac1r\le C_1 .
$$
下界只需远段，另一侧用 $\sum_{r\in Z_l}1/r\le-p_l'(0)$ 及导数收敛，再由 (3) 使 $C_1$ 不依赖 $N$。

令 $z=x+w$，$x\in\mathbb R$、$|x|\le N^{1/8}$、$|w|\le1$。此时 $|z^2/r|\le1/2$ 对大 $N$ 成立。由对数展开，
$$
 \begin{aligned}
   \log\left|\prod_{r\in Z_l}(1-z^2/r)\right|
      &\le -\operatorname{Re}(z^2)\sum_{r\in Z_l}1/r
                              +2|z|^4\sum_{r\in Z_l}1/r^2\\
      &\le -c' x^2/2+2C_1+2C_1|z|^4/N .
 \end{aligned}
$$
第二行用到 $\operatorname{Re}(z^2)\ge x^2/2-2$。最后一项一致有界，低重量因子只贡献固定次多项式增长。因此 $p_l(z^2)$ 在这些圆盘上一致有界。对每个 $N$ 取极限得到 $G_N$ 的同一界，用半径 1 的 Cauchy 估计即得 (2) 最后一行。
