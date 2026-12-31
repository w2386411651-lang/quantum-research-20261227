# 首矩偏差的共同极限

2026 年 12 月 27 日 · 

## 1　断言

采用[降次公式](degree.md)的 $n,d,T,b,a,L$。下文 $b$ 留在 $(0,1)$ 的任意固定紧子区间。令
$$
 L_\infty=(b^{-2}-1)/2,\quad h=T^{-2/3},\quad
 \delta=\frac2T\sum_{g(\beta)=0}(1-\beta^2)-a^2,\quad
 Y(n,d)=T^3/d^2+2T(d^2-1)(L_\infty-L).
$$
**候选定理。** 有一个与 $b$ 无关的常数 $C>0$ 和可依赖于紧区间的 $\eta>0$，使
$$
 \boxed{\quad
 \mathcal A(n,d):=\frac{T^{4/3}\delta}{b^{2/3}(1-b^2)^{2/3}}
     =C+O(T^{-\eta}),\qquad
 \mathcal Y(n,d):=\frac{Y(n,d)}{T^{5/3}((1-b^2)/b^2)^{2/3}}
     =C+O(T^{-\eta}) .\quad}                                          \tag{1}
$$
本稿证明常数存在，不给出闭式。两参数先取正整数。[前稿](prior/base/count.md)已经给出固定 $n$ 时随 $d/n$ 变化的极限形状。现在需要控制 $n$ 本身的变化。

## 2　相位数据的定量展开

引用[首矩稿](prior/base/prior/moment/proof.md)第 2 至 5 节的记号和已证估计。将该稿中的 $s$ 改记为 $\sigma$，它是最外峰处的 $1-x^2$。有
$$
 \delta\asymp h^2,\quad c=c_1=b^2-\delta,\quad
 \Delta=c^2-c_2=O(h^2),\quad \sigma=b^2+O(h),\quad e=1-c/\sigma\asymp h .
$$
以下补足两项余量估计，以便跨越多个次数时能把误差求和。

先将首矩稿式 (20) 求和。令 $u_j=c_j/\sigma^j$，$v_j=u_j-2u_{j-1}+u_{j-2}$，$j\ge2$，$j\ge d$ 时 $c_j=0$。首矩稿第 5.1 节给出 $v_j$ 非负对数凹、总和为 $e$、相邻比至多 $1+O(h)$。在下文所需的 $j\le J=\lceil K\log T\rceil$ 上，各项均正，因为去掉两个最大因子后仍有正的级数系数。由 $v_2=e^2-\Delta/\sigma^2=O(h^2)$ 得 $v_j=O(h^2)$，故 $\sum_{i\ge j}v_i\gg h$。若相邻比小于 1，用公比为该比值的几何级数控制尾和，得比值也至少为 $1-O(h)$。所以
$$
 v_j=v_2+O(jh^3),\quad
 u_j=1-je+\binom j2 v_2+O(j^3h^3),\quad
 c_j=c^j-\binom j2 \sigma^{j-2}\Delta+O(\sigma^j j^3h^3).
$$
对 $j=0,1$ 直接用定义。取 $\epsilon>0$ 小使 $\sigma(1+\epsilon)$ 一致小于 1。由 $0\le c_j\le c^j$，取固定的 $K$ 充分大，$J$ 后的几何尾项连同固定次的多项式因子都为 $O(h^3)$。于是对 $|t|\le1+\epsilon$，有
$$
 B(t)=\frac1{1-b^2t}
       -\frac{\delta t}{(1-b^2t)^2}
       -\frac{\Delta t^2}{(1-b^2t)^3}+O(h^3).                       \tag{2}
$$
到这里已证明[降次稿](degree.md)需要的 $B-B_0=O(h^2)$，完全不需要该稿的降次结论。

记 $E$ 为参考积分减去真实根求和，两者都除以 $T$，具体定义见[首矩稿](prior/base/prior/moment/proof.md)第 5.2 节。置
$$
 \mathcal F_T(r)=E((1-rx^2)^{-1})/\delta,\qquad \kappa=\Delta/\delta .
$$
在一个固定的 $|r|<1+\epsilon_1$ 圆盘上 $\mathcal F_T$ 一致有界。以下都可缩小圆盘。用首矩稿第 2 节的无穷远恒等式
$$
 B(t)=\frac1{1-t}\left(1+\frac1T\sum_i\frac{q_i t}{1-q_i t}\right)^{-2}
         +O_T(t^T),\qquad q_i=1-\beta_i^2 .
$$
右边显式项在固定小圆盘一致有界，因为 $q_i\in[0,1]$。两边到 $T-1$ 阶系数相同，故在半径再减半的圆盘内误差为 $O(2^{-T})$。将 (2) 代入并按首矩稿第 5.2 节置 $t=-r/(1-r)$，在原点的固定小圆盘上得到
$$
 D(r):=(1-r)\mathcal F_T(r)-
 \frac{r(1-a^2r)-\kappa r^2}{2(1-a^2r)^{3/2}}=O(h^3/\delta)=O(h).
$$
$D$ 在半径稍超 1 的圆盘一致有界。用三圆定理在两者之间取半径仍超过 1 的圆盘，得 $D=O(T^{-\eta})$，具体地，可取三个固定半径 $0<r_0<1<r_1<r_2$，在最小圆盘用 $O(h)$，在最大圆盘用 $O(1)$，则中间圆盘可取 $\eta=(2/3)\log(r_2/r_1)/\log(r_2/r_0)>0$。在 $r=1$ 代入，得到 $\kappa=b^2+O(T^{-\eta})$。再在一个稍小的圆盘上用最大模原理除去 $1-r$。因此
$$
 \mathcal F_T(r)=\frac{r}{2(1-a^2r)^{3/2}}+O(T^{-\eta}),\qquad
 L_\infty-L=\frac{\delta}{2b^4}+O(\delta T^{-\eta}).                \tag{3}
$$
各处 $\eta$ 可统一缩小且取为小于 $2/3$。由 (2) 还有
$$
 B(t)=B_0(t)-\delta\,\frac{t}{(1-b^2t)^3}+O(\delta T^{-\eta}).        \tag{4}
$$
特别地 $\mathcal A\asymp1$ 且 $\mathcal Y=\mathcal A+O(T^{-\eta})$。

## 3　固定次数时消去比例变化

写 $s=d/n$，先将 $s$ 看作实变量。根据[前稿](prior/base/count.md)第 4 节式 (8)，在紧区间上 $\delta$ 各固定阶 $s$ 导数均为 $O(n^{-4/3})$，并且 $\delta\asymp n^{-4/3}$。所以 $\log\mathcal A$ 的一阶、二阶导数有界。这里只在 $ns$ 为整数的点计算一阶导数的主项。

具体地，取 $D_1=(1+s)\delta/2$，$A=a^2$。前稿式 (9)、(10) 给出
$$
 \frac{2D_1'}{\delta}
 =\int_0^1\frac{(3A/2-1)+(A/2-A^2)r}{(1-Ar)^{5/2}}\,dr
          +O(T^{-\eta})
 =\frac{2-b-7b^2}{3b(1+b)}+O(T^{-\eta}).
$$
这里用 (3) 将前稿中的 $o(1)$ 具体化。式 (10) 的组合在 $r=0$ 消去常数项，(3) 在复邻域成立，故除以 $r$ 不放大误差阶。记
$$
 Z=(1+s)^3\delta/b^2,\qquad f=(1+s)^{5/3}(1+2s)^{2/3}s^{-4/3}.
$$
用 $db/ds=(1-b)^2$ 得
$$
 \frac{d\log Z}{db}=\frac{2+2D_1'/\delta}{1-b}-\frac2b
 =\frac{d\log f}{db}+O(T^{-\eta}).
$$
又 $\mathcal A=n^{4/3}Z/f$，故 $\partial_s\log\mathcal A=O(n^{-\eta})$ 在这些网格点成立。由二阶导数界，网格间只需多付 $O(1/n)$。取含 $s=1$ 的稍大紧区间并积分，写 $C_n=\mathcal A(n,n)$，得到
$$
                     \mathcal A(n,d)=C_n+O(n^{-\eta}).               \tag{5}
$$
到此仍不能断定 $C_n$ 收敛。

## 4　固定指数时比较不同次数

把[降次公式](degree.md)式 (2) 右侧减去 $1/4$ 记为 $\mathcal D(B,L,\lambda)$。这里的 $B$ 是相位数据，$L$ 是实数。记 $L_0(b)=(b^{-2}-1)/2$，$b'=b/(1-\lambda)$。对一切充分小的 $0\le\lambda\le\lambda_1$，有
$$
               \mathcal D(B_0,L_0(b),\lambda)=L_0(b').               \tag{6}
$$
事实上先取正整数 $d,n$ 使 $d/T$ 逼近给定的 $b$，再取整数 $\ell$ 使 $\ell/T$ 逼近 $\lambda$。由精确降次等式及 (3)、(4)，原参数和新参数均有极限，连续性给出 (6)。全过程只需次数保持为 $T$ 的正比例。

由解析依赖及 (3)、(4)、(6)，有关于 $\lambda$ 的展开
$$
 L_0(b')-\mathcal D(B,L,\lambda)
        =\delta\,H(b,\lambda)+O(\delta T^{-\eta}),                  \tag{7}
$$
其中 $H$ 是 $\mathcal D$ 在 $(B_0,L_0(b),\lambda)$ 处对前两个变量沿
$$
              \left(\frac{t}{(1-b^2t)^3},\ \frac1{2b^4}\right)
$$
的方向导数。余项估计对任意固定阶 $\lambda$ 导数也成立。$H(b,0)=1/(2b^4)$。无需显式求解边界方程。

现在取 $d=n$，$b=1/2$，$n'=n-\ell$，$q=n'/n$，$\lambda=(1-q)/2$。由 (3)、(7)，在固定的 $q_0\le q\le1$ 上，$q_0<1$ 充分接近 1，
$$
 \frac{\delta(n',n)}{\delta(n,n)}
       =2(b')^4H(1/2,(1-q)/2)+O(n^{-\eta}).
$$
归一化，再用 (5)，便有
$$
       C_{n'}/C_n=G(q)+O(n^{-\eta}),                                \tag{8}
$$
其中 $G(q)$ 为上式主项乘以
$$
 (1-\lambda)^{4/3}
 \left(\frac{b(1-b^2)}{b'(1-(b')^2)}\right)^{2/3}.
$$
它是连续函数，$G(1)=1$。缩小区间可令 $G>0$。

**为何 $G$ 只能恒为 1。** 固定 $q\in(q_0,1)$ 和任意整数 $j>0$，从 $n_0=n$ 开始令 $n_{i+1}=\lfloor q n_i\rfloor$。固定 $j$ 后使 $n\to\infty$，(8) 连乘给出 $C_{n_j}/C_n\to G(q)^j$。但 $C_n$ 上下都受固定正常数控制，且这些常数不依赖 $j$。故 $G(q)=1$，两端用连续性。

对 $n\le m\le2n$，从 $m$ 降到 $n$ 可分成有界步，每步的比值至少为 $q_0$，例如先按等比分段再取整。由 (8)，$|C_m-C_n|\ll n^{-\eta}$。对 $m>2n$ 逐段经过 $2n,4n,\ldots$，误差是收敛的几何和，仍有同一估计。因此 $C_n$ 趋于一个正的有限常数，且有幂次误差。由 (5) 及第 2 节，(1) 得证。

## 5　沿两种坐标方向的导数界

下篇需要以下结论。若 $n,d$ 与大参数 $X$ 都同阶，则 $X^{-5/3}Y(n,d)$ 在整数网格的每一行和每一列，都有局部光滑延拓。以 $n/X,d/X$ 作坐标，在固定大小的局部区间内，延拓有任意固定阶的一致导数界。

固定 $n$ 时直接用[前稿式 (8)](prior/base/count.md)和 $L_\infty-L=E((1-x^2)^{-1})/b$。固定 $d$ 时，在目标区间的右端选整数 $n_0$，令 $T_0=n_0+d$。取 $\lambda=(n_0-n)/T_0$。在 $0\le\lambda\le\lambda_1$ 内用 (7) 的左侧延拓 $L_\infty-L$，其各固定阶导数为 $O(X^{-4/3})$。乘以式 (1) 前定义 $Y$ 所需的因子并缩放，便得结论。对更大的紧区间可用有界个重叠小区间。这里没有假定两个方向的延拓自动给出混合导数。
