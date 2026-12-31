# 从加权次数阈值到整函数

## 1　阈值的衰减常数

固定非空有限正整数集 $B$，令 $b=|B|$。固定整数 $h\ge1$，$J=h-1$，沿用[加权阈值一章](degree.md)的记号。定义 $\mathcal T_h(B)$ 为满足下列条件的最小 $\tau\ge0$，其中 $g$ 是取实系数的整函数，
$$
 \begin{aligned}
    &g(0)=1,\qquad g|_B=0,\qquad |g(x)|\le1\quad(x\in X_h),\\
    &|g(J+z^2)|\le e^{\tau|\operatorname{Im}z|}\quad(z\in\mathbb C).
 \end{aligned}                                                       \tag{1}
$$
取 $g(u)=\prod_{i\in B}\cos(\pi\sqrt u/(2\sqrt i))$ 可见有有限可行值。这里 $|\operatorname{Im}\sqrt{J+z^2}|\le|\operatorname{Im}z|$，由 $|J+z^2|\le J+|z|^2$ 得到。对趋于下确界的可行序列，$g(J+z^2)$ 在每个复紧集上一致有界，故可取局部一致收敛子列。极限是偶整函数，按偶次幂级数写回 $g(J+z^2)$ 即得最优解。若最小值为 0，则该偶函数为有界整函数，只能为常数，矛盾。所以
$$
                    0<\mathcal T_h(B)\le\mathcal T_1(B)=T_B .
$$
最右端是[前稿的完整实轴类型](base/base/roots.md)。对较大的 $h$，(1) 只要求一个标量函数满足必要的界，定义中没有加入可实现性条件。

**阈值极限定理。** 对每个这样的 $B,h$，
$$
              \lim_{d\to\infty}8(d+b)\theta_{d,h}
                            =\mathcal T_h(B)^2 .                    \tag{2}
$$
结合[全部次数跳变公式](degree.md)式 (5)，还得到
$$
              \lim_{\gamma\downarrow0}8\gamma\, d_h(\gamma)
                            =\mathcal T_h(B)^2 .
$$
事实上此时 $d=d_h(\gamma)\to\infty$，将 $\gamma$ 夹在相邻两个阈值之间即可。下文中 $d$ 和 $m=d+b$ 都表示次数，与查询输入长度无关。

## 2　下界及极小多项式的子列极限

置 $\gamma=\theta_{d,h}$，取阈值解 $q_{d,h}$ 并令 $p_m=P_B q_{d,h}$。于是 $p_m(0)=1$，$p_m|_B=0$，并且 $|p_m(x)|\le e^{\gamma x}$ 在 $X_h$ 上成立。下界只须考察 $\sqrt{8m\gamma}\to\lambda<\infty$ 的子列。取 $L=2m/\gamma$，令
$$
       x(w)=J+\frac L2-\frac L4(w+w^{-1}).
$$
单位圆上 $x(w)=J+L(1-\operatorname{Re}w)/2$ 落在 $[J,J+L]$ 中，故
$$
        w^m p_m(x(w))\exp\left(-\gamma(J+L/2)+\gamma Lw/2\right)
$$
在该圆上模至多为 1。次数限制消去原点处的极点，所以闭单位盘内也有此界。

在任意固定的 $z$ 圆盘上，充分大的 $m$ 下取原点附近的反正弦分支，令 $w=\exp(\pm2\mathrm i\arcsin(z/\sqrt L))$，选取使 $|w|\le1$ 的符号。此时 $x(w)=J+z^2$，而且一致地有
$$
 \begin{aligned}
   -\log|w|&=2|\operatorname{Im}z|/\sqrt L+O(L^{-3/2}),\\
   1-\operatorname{Re}w&=2|\operatorname{Im}z|/\sqrt L+O(L^{-1}) .
 \end{aligned}
$$
因此
$$
 \begin{aligned}
     \log|p_m(J+z^2)|
       &\le -m\log|w|+\gamma J+\tfrac12\gamma L(1-\operatorname{Re}w)\\
       &\le \sqrt{8m\gamma}\,|\operatorname{Im}z|+o(1).
 \end{aligned}                                                       \tag{3}
$$
误差用到了 $\gamma=O(1/m)$ 和固定的 $J$。如第 1 节取收敛子列，得 $p_m(x)\to g(x)$ 在每个复紧集上一致。任意固定 $x\in X_h$ 均有 $e^{\gamma x}\to1$，故极限满足 (1) 中的全部条件，$\tau=\lambda$。这证明下界。结合稍后证明的上界，每个趋于无穷的次数序列都有子列给出 (1) 的最优解。

## 3　Hermite 函数的归一化

上界需要在整条实轴上逼近带有少量衰减的整函数。先给出用到的基底和估计。令
$$
    e^{2yt-t^2}=\sum_{k=0}^{\infty}H_k(y)t^k/k!,\qquad
    \phi_k(y)=\frac{H_k(y)e^{-y^2/2}}{(2^k k!\sqrt\pi)^{1/2}} .
$$
$H_k$ 的次数为 $k$，首项系数为 $2^k$，奇偶性与 $k$ 相同。将两个生成函数相乘后乘 $e^{-y^2}$ 对 $y$ 积分，得
$$
      \int_{\mathbb R}e^{-y^2}e^{2yt-t^2}e^{2ys-s^2}\,dy
                         =\sqrt\pi\,e^{2ts}.
$$
比较系数得 $\phi_k$ 两两正交且范数为 1。对生成函数求导并比较系数，得到 $H_k''-2yH_k'+2kH_k=0$，即
$$
               -\phi_k''+y^2\phi_k=(2k+1)\phi_k .
$$
乘 $\phi_k$ 后分部积分，得到 $\|\phi_k'\|_2^2\le 2k+1$。再把 $(\phi_k^2)'$ 从负无穷积到任一点，得
$$
       \|\phi_k\|_\infty^2\le 2\|\phi_k\|_2\|\phi_k'\|_2
                          \le 2\sqrt{2k+1}.                         \tag{4}
$$

采用 $\widehat u(\xi)=(2\pi)^{-1/2}\int e^{-\mathrm i y\xi}u(y)\,dy$。对 $e^{-y^2/2}e^{2yt-t^2}$ 作此变换，完成平方得 $e^{-\xi^2/2}e^{-2\mathrm i \xi t+t^2}$。因此
$$
                         \widehat\phi_k=(-\mathrm i)^k\phi_k .       \tag{5}
$$
以上生成函数积分都可以在参数紧集上一致求导，因为固定阶导数有高斯函数乘多项式的可积上界。

为验证完备性，若 $u\in L^2(\mathbb R)$ 与全部 $\phi_k$ 正交，则 $v(y)=u(y)e^{-y^2/2}$ 的全部多项式矩为零。由 Cauchy–Schwarz 不等式，$\int v(y)e^{zy}dy$ 为整函数，且在原点全部导数为零，故恒零。取纯虚参数得到 $\widehat v=0$。此时 $v\in L^1$，把 $\widehat v$ 乘以 $e^{-\delta\xi^2/2}$ 再作逆积分，由高斯积分与 Fubini 定理，得到 $v$ 与方差 $\delta$ 的归一化高斯密度的卷积为零。该卷积在 $\delta\downarrow0$ 时于 $L^1$ 中趋于 $v$，可由平移连续性和高斯尾质量趋零得到。因此 $u=0$ 几乎处处。这证明所用正交系完备。

## 4　留出严格频率余量

任取 $\tau>\mathcal T_h(B)$，取 (1) 的最优 $g$。固定整数 $r>b+2$ 和偶数 $l\ge 2r+2$。选择 $\epsilon>0$ 使 $\tau'=\mathcal T_h(B)+l\epsilon<\tau$。定义
$$
                    F(z)=g(z^2)
                           \left(\frac{\sin(\epsilon z)}{\epsilon z}\right)^l .
$$
在 0 作连续延拓。由于 $|\operatorname{Im}\sqrt{z^2-J}|\le|\operatorname{Im}z|+\sqrt J$，有
$$
 \begin{aligned}
     |F(z)|&\le C(1+|z|)^{-l}e^{\tau'|\operatorname{Im}z|},\\
     F(0)&=1,\qquad F(\sqrt i)=0\quad(i\in B),\qquad
                          \sup_{x\in Z_h}|F(\sqrt x)|<1 .
 \end{aligned}                                                      \tag{6}
$$
最后的严格余量成立，因为 $x\ge1$ 时绝对值正弦商逐点严格小于 1 且在无穷远趋零。

实轴衰减给出 $\widehat F\in C^{2r}$。当 $\xi>\tau'$ 时，把 Fourier 积分向下平移距离 $V$。由 (6)，两侧竖边的积分在固定 $V$、宽度趋于无穷时消失，而平移后的积分为 $O(e^{-(\xi-\tau')V})$。令 $V\to\infty$，再对 $\xi<-\tau'$ 向上平移，得 $\widehat F$ 支撑在 $[-\tau',\tau']$。

## 5　截断估计与指定根的恢复

置 $\gamma=\tau^2/(8m)$，$a=\sqrt{2\gamma}$。用正交基 $a^{1/2}\phi_k(ay)$ 展开 $F(y)$，系数记为 $c_k$。由 (5) 及逆变换公式，$c_k$ 是下式乘以模为 1 的常数，
$$
       \int_{\mathbb R}\widehat F(\xi)G_k(\xi)\,d\xi,\qquad
                 G_k(\xi)=a^{-1/2}\phi_k(\xi/a).
$$
这个等式也可仅把基函数的高斯逆变换代入原积分后交换积分得到，利用了 $G_k$ 的奇偶性。对 $k>2m$ 定义
$$
                D_k(\xi)=2k+1-\xi^2/a^2,\qquad
                  G_k''=-D_kG_k/a^2 .
$$
固定 $\tau'<\tau''<\tau$。在 $[-\tau'',\tau'']$ 内，因 $a^2=\tau^2/(4m)$ 且 $k>2m$，
$$
           D_k\ge 2k(1-(\tau''/\tau)^2),\qquad
                    \|\partial_\xi^j(1/D_k)\|_\infty\le C_j/k .
$$
后一项可将 $D_k$ 除以 $k$，用其正下界及各阶导数的统一界得到。

在系数积分中代入 $G_k=-a^2G_k''/D_k$，分部积分两次，这相当于将乘在 $G_k$ 前的函数 $v$ 换为 $-a^2(v/D_k)''$。从 $v=\widehat F$ 开始重复 $r$ 轮。支撑始终在上述积分区间内部，不产生边界项。每轮从 $C^s$ 到 $C^{s-2}$ 的范数至多为 $C_s a^2/k$。因 $\|G_k\|_2=1$，Cauchy–Schwarz 不等式给出
$$
                             |c_k|\le C_r a^{2r} k^{-r}.
$$
于是由 (4) 得实轴上的一致尾界
$$
    \sum_{k>2m}|c_k|\|a^{1/2}\phi_k(a\,\cdot)\|_\infty
              \le C a^{2r+1/2}m^{5/4-r}=O(m^{1-2r}).             \tag{7}
$$
由于完备性，级数在 $L^2$ 中收敛到 $F$。尾界给出的连续一致极限必处处等于 $F$。奇项系数为零，所以截到 $2m$ 的部分和可写成 $e^{-\gamma y^2}p_m(y^2)$，其中 $p_m$ 是次数至多 $m$ 的实多项式。

最后在固定的 $b+1$ 个点 $\{0\}\cup B$ 上加拉格朗日插值修正，强制多项式在原点取 1，在 $B$ 上取零。由 (6)、(7)，每个修正数据为 $O(m^{1-2r})$。各固定基多项式次数为 $b$，在非负实轴上乘 $e^{-\gamma x}$ 后模至多为 $O(m^b)$，故修正的带权一致误差趋于零。在 $Z_h$ 上用 (6) 的严格余量即可保模。将修正后的多项式除以 $P_B$，得到原点取 1、次数至多 $d$ 的实多项式。由[加权阈值一章](degree.md)式 (2)，$\theta_{d,h}\le\tau^2/(8m)$ 对充分大的 $m$ 成立。令 $\tau$ 下降到 $\mathcal T_h(B)$，与下界合并得到 (2)。
