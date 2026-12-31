# 把最高频率移入两条较短的通道

## 1　移频引理

固定 $t>0$，写 $\sigma=\sigma_N\asymp\sqrt N$。设 $G_N(z)=g_N(z^2)$ 是实偶整函数，存在与 $N$ 无关的 $C$，使
$$
 \begin{aligned}
       |G_N(z)|&\le C e^{\sigma|\operatorname{Im}z|},\\
       \sup_{x\in\mathbb R}|G_N(x)-f(x^2)|&\le\delta+o(1),\\
       \sup_{|x|\le N^{1/8},\ x\in\mathbb R}
                  |G_N^{(j)}(x)|&=O_j(1)\qquad(j=0,1,\ldots).
 \end{aligned}                                                       \tag{1}
$$
这里 $f(u)$ 为固定实多项式乘 $e^{-\gamma u}$，$\gamma>0$，且 $\delta\ge0$ 固定。对充分大的 $N$，存在实偶整函数 $D_{\rm hi}$，使
$$
          D_{\rm hi}(z),\qquad
          R(z)=G_N(z)-\cos(2tz)D_{\rm hi}(z)                        \tag{2}
$$
都满足 $|F(z)|\le C' e^{(\sigma-2t)|\operatorname{Im}z|}$，其中 $C'$ 与 $N$ 无关。并且
$$
 \begin{aligned}
    \sup_{x\in\mathbb R}|D_{\rm hi}(x)|&\le C_t\delta+o(1),\\
    \sup_{\substack{|\operatorname{Re}z|\le M\\
                     |\operatorname{Im}z|\le A\log N/\sqrt N}}
                  |D_{\rm hi}^{(j)}(z)|&=O_{M,A,j,K}(N^{-K})
 \end{aligned}                                                       \tag{3}
$$
对任意固定 $M,A,K>0$ 和非负整数 $j$ 成立。$C_t$ 只由所选的截断函数和 $t$ 决定。下文的渐近误差可依赖 (1) 中的固定数据。

记 $S=\sin(tz)$，$C_0=\cos(tz)$。直接由倍角公式，
$$
     G_N+2S^2D_{\rm hi}=R+D_{\rm hi},\qquad
     G_N-2C_0^2D_{\rm hi}=R-D_{\rm hi}.                            \tag{4}
$$
因而两式的增长指数同时减少 $2t$，分别乘 $C_0^2$ 和 $S^2$ 再相加又恰好还原 $G_N$。这为两次各长 $t$ 的首尾旋转留出了时间。

## 2　实轴上的卷积恒等式

对任意光滑紧支撑函数 $b$ 定义
$$
      K_b(z)=\frac1{2\pi}\int_{\mathbb R}b(\xi)e^{i\xi z}\,d\xi,
       \qquad P_b(z)=\int_{\mathbb R} K_b(z-x)G_N(x)\,dx .
$$
若支撑在 $[l,r]$ 中，对任意固定非负整数 $j,p$，有
$$
    |K_b^{(j)}(z)|\le C_{b,j,p}(1+|z|)^{-p}
       \begin{cases}e^{-l y},&y\ge0,\\e^{-r y},&y<0,\end{cases}
                \qquad y=\operatorname{Im}z .                     \tag{5}
$$
在 $|z|\ge1$ 时对 $(i\xi)^j b(\xi)$ 分部积分 $p$ 次即可，其他点直接估计。因此 $P_b$ 是整函数，且将 (5) 中 $p=2$ 的估计对平移变量积分，可得同样的指数界，前面的常数此时允许依赖 $N$。

若 $b=1$ 在 $[-\sigma,\sigma]$ 的一个开邻域上，则 $P_b=G_N$。为此固定 $N$，取充分大的 $L$，在实轴考虑
$$
              F_L(z)=G_N(z)\left(\frac{\sin(z/L)}{z/L}\right)^2 .
$$
它在原点按连续性定义，且在复平面有模界
$$
     C_L(1+|z|^2)^{-1} e^{(\sigma+2/L)|\operatorname{Im}z|}.
$$
故 Fourier 变换 $\widehat F_L(\xi)=\int F_L(x)e^{-i\xi x}\,dx$ 在 $|\xi|>\sigma+2/L$ 时为零。确实，$\xi>0$ 时将积分线向下平移，$\xi<0$ 时向上平移。对每个固定平移高度，矩形的竖边由二次衰减趋于零，继而让高度趋于无穷。

在实轴上由积分换序，$K_b*F_L$ 是 $b\widehat F_L$ 的逆变换，后者因 $L$ 充分大而等于 $\widehat F_L$ 的逆变换。此处逆变换可直接验证。先在积分内乘 $e^{-\epsilon\xi^2}$，交换积分所得为 $F_L$ 与核 $(4\pi\epsilon)^{-1/2}e^{-x^2/(4\epsilon)}$ 的卷积。令 $\epsilon\downarrow0$，一侧由 $\widehat F_L$ 的连续性和紧支撑收敛，另一侧由 $F_L$ 有界连续而逐点趋于 $F_L$。故 $K_b*F_L=F_L$。最后在实轴令 $L\to\infty$，由 $|F_L|\le C$ 和 $K_b$ 可积得 $P_b=G_N$，整函数恒等定理将等式推广到全平面。

## 3　截取两端频带后向内平移

取实光滑函数 $\chi$，支撑于 $[-3t,t]$，在 $[-2t,t/2]$ 上恒为 1。令
$$
   b_+(\xi)=\chi(\xi-\sigma),\qquad b_-(\xi)=b_+(-\xi),
         \qquad P_\pm=P_{b_\pm}.
$$
取 $\sigma>8t$。再令 $b(\xi)$ 在 $|\xi|\le\sigma$ 上为 1，其他处为 $\chi(|\xi|-\sigma)$。此 $b$ 满足上节卷积恒等式，且 $b-b_+-b_-$ 支撑于 $[-\sigma+2t,\sigma-2t]$。于是
$$
       G_N-P_+-P_-=P_{b-b_+-b_-}
$$
满足所需的增长指数界。定义
$$
       D_{\rm hi}(z)=2\left(e^{-2itz}P_+(z)+e^{2itz}P_-(z)\right).
$$
由于 $G_N$ 实偶，$P_-(z)=P_+(-z)$，而在实轴上 $P_-(x)=\overline{P_+(x)}$。这给出 $D_{\rm hi}$ 的实偶性。展开 (2)，
$$
         R=G_N-P_+-P_--e^{-4itz}P_+-e^{4itz}P_- .                 \tag{6}
$$

为避免截断函数在 $\sigma$ 右边的部分多引入一个 $t$，再用一次 (1)。对 $P_+$，先在实轴换元，再按整函数延拓，
$$
       P_+(z)=\int_{\mathbb R}K_{b_+}(x)G_N(z-x)\,dx .
$$
这里 $K_{b_+}(x)=e^{i\sigma x}K_\chi(x)$，因而
$|P_+(z)|\le C\|K_\chi\|_1 e^{\sigma|y|}$。当 $y\le0$ 时，乘以 $e^{-2itz}$ 或 $e^{-4itz}$ 就分别把指数降到 $\sigma-2t$ 或 $\sigma-4t$。当 $y\ge0$ 时，用 $K_{b_+}(z-x)=e^{i\sigma(z-x)}K_\chi(z-x)$ 和 (5) 得 $|P_+(z)|\le C_t' C e^{-(\sigma-3t)y}$。乘上任一移频因子后仍有界。对 $P_-$ 用反射即可。这样证明了 (2) 的指数界，暂时允许系数依赖 $N$。

若整函数 $F$ 满足 $|F(z)|\le C_N e^{a|y|}$，则可将 $C_N$ 换成 $\|F\|_{\mathbb R,\infty}$。在上半圆盘对 $F(z)e^{iaz}/(1-i\epsilon z)$ 使用最大模原理，先固定 $\epsilon>0$ 令半径趋于无穷，再令 $\epsilon$ 趋于零。下半平面的证明对称。因实轴上 $|P_\pm|\le C\|K_\chi\|_1$，对 $R,D_{\rm hi}$ 使用此结果即得与 $N$ 无关的 $C'$。

## 4　实轴小量与窄条估计

在实轴上，将 $G_N(x)$ 换为 $f(x^2)$ 所造成的 $P_+$ 误差至多为 $\|K_\chi\|_1(\delta+o(1))$。换入后的函数及其任一固定阶导数在全实轴有界。在积分
$$
         e^{i\sigma z}\int_{\mathbb R}e^{-i\sigma x}
                           K_\chi(z-x) f(x^2)\,dx
$$
中对 $x$ 分部积分任意固定次数，用 $K_\chi$ 及其导数可积，可知该式在实 $z$ 上一致为 $O_p(\sigma^{-p})$。这证明 (3) 第一行，可取 $C_t=4\|K_\chi\|_1$。

对 (3) 第二行须直接处理 $G_N$。令 $R_0=N^{1/8}$，取固定光滑截断 $\theta$，在 $[-1/2,1/2]$ 上为 1，在 $[-1,1]$ 之外为 0。将
$$
         P_+(z)= e^{i\sigma z}\int_{\mathbb R} e^{-i\sigma x}
                             K_\chi(z-x)G_N(x)\,dx
$$
分成带 $\theta(x/R_0)$ 和带 $1-\theta(x/R_0)$ 的两项。对第一项，先对 $z$ 求 $j$ 阶导数，再在 $x$ 上分部积分 $p$ 次。由 (1) 的导数界、(5) 和 $|y|\le1$，每个 $K_\chi$ 导数对 $x$ 的绝对积分一致有界，故所得模至多为
$$
                    C_{p,j}(1+\sigma)^j e^{\sigma|y|}\sigma^{-p}.
$$
第二项只对 $z$ 求导。由 $|x|\ge R_0/2$、$|\operatorname{Re}z|\le M$ 和 (5) 的任意次衰减，其模至多为
$$
                    C_{p,j,M}(1+\sigma)^j e^{\sigma|y|}R_0^{-p}.
$$
在 (3) 指定的窄条上 $e^{\sigma|y|}$ 至多为 $N$ 的固定幂，故取 $p$ 充分大即可得到任意的 $O(N^{-K})$。对 $P_-$ 同理。两个移频因子及其固定阶导数在该条带内一致有界，证明完毕。

特别地，写 $D_{\rm hi}(z)=d_{\rm hi}(z^2)$。在任意固定区间 $[r,R]$（$0<r<R$）上，$d_{\rm hi}$ 及其任意固定阶导数也是 $O_{r,R,j,K}(N^{-K})$。若需将正半轴上的估计延伸到原点，可反复使用实偶函数 $F$ 的恒等式 $F'(x)/x=\int_0^1 F''(sx)\,ds$，将 $\partial_{x^2}$ 在原点按连续性理解。
