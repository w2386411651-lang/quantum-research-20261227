# 只检查有限个稀疏重量层的空间下界

沿用[主定理](theorem.md)的 $M,b,d,R,N,h,T_0,u_*,\rho$。在每个完整重量层 $\Omega_w$ 上，对测量前的纯末态 $\psi_n(x)$ 作[层上正交分解](machine.md)。记其第 $r$ 级分量在该层的平均平方范数为 $E_{n,r}(w)$。定义
$$
      E_{n,\ge R}(w)=\sum_{r\ge R}E_{n,r}(w).
$$
这是用次数至多 $R-1$ 的向量多项式在该层逼近末态的最小均方误差。下文的重量层包括任务未规定答案的层。

**结论。** 固定定理 1 中充分小的 $h>0$。所有满足任务且
$$
       q_n\le [1+(u_*-\rho)h]\, T_0\sqrt n/2
$$
的算法，对充分大的 $n$ 都满足
$$
       \max_{R\le w\le K} E_{n,\ge R}(w)\ge \eta                  \tag{1}
$$
其中整数 $K$ 和 $\eta>0$ 可依赖固定任务与 $h$，与算法及 $n$ 无关。这里可把主定理中的 $h_0$ 缩小。若在这些层内，归一化末态 Gram 矩阵 $G$ 与其置换平均 $\bar G$ 满足 $\|G-\bar G\|_1=o(1)$，则总空间维数至少为
$$
      (1-o(1))\left[\binom nR-\binom n{R-1}\right].
$$
因此定理 2 的空间下界只需固定有限个稀疏层上的近似对称性。结论不要求中间状态有任何对称性或层上次数限制。

## 1　整数网格到实区间

固定 $C$。次数至多 $C\sqrt L$ 的多项式 $P$ 在整数 $0,\ldots,L$ 上模至多 1，则在整个 $[0,L]$ 上模至多某个 $C_1(C)$，其中 $L$ 为充分大的整数。平移区间也成立。对向量多项式，在待估点取一个达到范数的单位投影，常数与维数无关。

反设有 $L\to\infty$ 使区间最大模 $B_L\to\infty$。按 $B_L$ 归一化后，最大点 $t_L$ 距最近端点有界。否则在它与最近整数之间，Bernstein 不等式给出的导数界 $C\sqrt L/\sqrt{t(L-t)}$ 趋于零，而归一化后整数上的值趋于零。按需反射，取子列使 $t_L\to t_0\ge0$。函数
$$
      B_L^{-1}P\left(\frac L2(1-\cos(2z/\sqrt L))\right)
$$
在复平面上模至多 $e^{2C|\operatorname{Im} z|}$。这是实轴上模至多 1 的三角多项式的标准界，把 Laurent 多项式乘最高频率对应的幂，在单位圆内外分别用最大模原理即可。取局部一致收敛子列，极限在 $\sqrt{t_0}$ 处模为 1，在每个 $\sqrt j$ 处为零，因为实数 $t$ 的最近原点非负原像 $\sqrt L\arcsin\sqrt{t/L}$ 在有界区间上一致趋于 $\sqrt t$。这与 Jensen 公式矛盾。非零且模为 $O(e^{C'|z|})$ 的整函数在半径 $s$ 内至多有 $O(s)$ 个零点，可取非零值处作圆心并在半径 $2s$ 上用公式。

另记一条外推界。若 $\|P\|\le B$ 于 $[0,L]$，则对固定复数 $t$ 有
$$
      \|P(t)\|\le B\exp\!\big(2\deg P\,|\operatorname{Im}\arcsin\sqrt{t/L}|\big).      \tag{2}
$$
这由同一三角多项式界得到，取原点附近的反正弦分支即可。特别是向左外推实距离 $s\ge0$，指数至多 $2\deg P\sqrt{s/L}$。

## 2　固定稀疏层决定极限中的有界区间

先对任意有界正参数 $\lambda$ 考虑 $q_n\le\lambda T_0\sqrt n/2$ 的序列。按[层上分解](machine.md)，存在次数至多 $q_n-r$ 的向量多项式 $F_{n,r}$，使
$$
 \begin{split}
      W_r(t)&=t^{\underline r}(n-t)^{\underline r},\\
      E_{n,r}(t)&=W_r(t)\|F_{n,r}(t)\|^2,\qquad
      \sum_{r=0}^{q_n}E_{n,r}(t)=1 \quad(t\in\mathbb R).
 \end{split}                                                       \tag{3}
$$
下划线表示下降阶乘。平方范数在实变量上按实、虚部平方和计算。在整数重量上各项非负，等式由归一化得到。其余实数上的等式由 $2q_n<n$ 及多项式恒等推出，此时个别项可以为负。用第零级向量按全零输入的接受方向取实投影，必要时缩小到 $p_n(0)=\cos(\pi(d-h))$，得到
$$
    |p_n(k_i)|\le\sin(\pi(d-h)),\qquad 
    |p_n(t)|^2\le E_{n,0}(t)\quad(t\in\mathbb R).
$$

假设对每个固定非负整数 $w$ 都有 $E_{n,\ge R}(w)\to0$。下面证明对每个固定实数 $t\ge R-2$，
$$
            \sum_{r=R}^{q_n}|E_{n,r}(t)|\longrightarrow0 .          \tag{4}
$$
不能直接把整数上的小量逐级求和到实数上，需要一个对所有 $r$ 一致的尾界。

令 $V_{n,r}=n^{r/2}F_{n,r}$。当 $1\le r\le q_n$ 时，在 $[2r,n-2r]$ 内的整数 $w$ 上，
$$
          \|V_{n,r}(w)\|^2\le \frac{C_2}{(2r)^{\underline r}}.
$$
确实，$W_r(w)$ 关于 $n/2$ 对称，在该区间端点最小，而 $(n-2r)^{\underline r}/n^r\ge(1-3r/n)^r$ 有统一正下界，因为 $q_n^2/n$ 有界。区间长 $n-4r\sim n$ 对上述 $r$ 一致成立。用第 1 节网格界，再向左外推至多 $2r$，对固定 $t\ge0$ 和充分大的 $n$ 得
$$
 \|V_{n,r}(t)\|^2\le \frac{C_3 e^{C_4\sqrt r}}{(2r)^{\underline r}},\qquad
 |E_{n,r}(t)|\le C_t e^{C_4\sqrt r}\frac{(r!)^2}{(2r)!}.
$$
最后一步用了 $|t^{\underline r}|\le C_t r!$。右端关于 $r$ 可和。

固定 $r\ge R$。每个固定整数 $w\ge 2r$ 上，因 $W_r(w)/n^r\to w^{\underline r}>0$，有 $\|V_{n,r}(w)\|\to0$。若 $\|V_{n,r}(t)\|$ 不趋零，沿子列取其在 $t$ 处的单位投影。对所得标量多项式在 $[2r,n-2r]$ 上重复第 1 节的余弦变换，极限在全部 $\sqrt j$ 处为零，因而恒为零。但 $t$ 的原像趋于 $\sqrt{t-2r}$，允许纯虚数，这与投影值沿子列远离零矛盾。若 $r>q_n$ 就把该项置零。固定项收敛和可和尾界给出 (4)。

对于 $0\le r<R$、固定 $t\ge R-2$，充分大 $n$ 时 $W_r(t)\ge0$。故由 (3)、(4) 得 $\limsup_n |p_n(t)|\le1$。又因 $p_n$ 在整数 $0,\ldots,n$ 上模至多 1，由网格界和 (2) 可取子列使 $p_n$ 在复平面局部一致收敛到实整函数 $p$，并有
$$
    |p(t)|\le C_1\exp\left(\frac{\lambda\pi}{\sqrt M}
                        |\operatorname{Im}\sqrt t|\right),
    \qquad |p(t)|\le1\quad (t\in[R-2,\infty)).
$$
若 $\lambda$ 随 $n$ 变化，可在极限式中使用其正极限。

## 3　接到插值下界

令 $\lambda=1+u h$，$u$ 在固定有界区间，$h>0$ 充分小。对 $\alpha=d$ 或 $\alpha=d_h=d-h$，函数
$$
       f_\alpha(z)=p\big(M(z^2-\alpha^2)/\lambda^2\big)
$$
是偶实整函数，满足
$$
 \begin{gathered}
    |f_\alpha(z)|\le C_1 e^{\pi d+\pi|\operatorname{Im}z|},\qquad
    f_\alpha(\alpha)=\cos(\pi(d-h)),\\
    |f_\alpha(\sqrt{\alpha^2+\lambda^2 k_i/M})|\le\sin(\pi(d-h)),\qquad
    |f_\alpha(j)|\le1\quad (j=1,2,\ldots).
 \end{gathered}
$$
第一项来自 $|\operatorname{Im}\sqrt{z^2-\alpha^2}|^2\le(\operatorname{Im}z)^2+\alpha^2$。最后一项只需 $M(1-\alpha^2)/\lambda^2\ge a_1/\lambda^2>R-2$，这在 $\lambda$ 充分接近 1 时由 $a_1$ 非整数保证。整个半轴的界避免了对远处接触点所在整数区间奇偶性的假设。

取 $u=u_*-\rho$。由[插值下界](sampling.md)第 2、3 节，充分小的 $h>0$ 下不存在这样的 $f_{d_h}$。若 (1) 不成立，可以对 $l=R,R+1,\ldots$ 选严格递增的输入长度及相应算法，使 $w\le l$ 各层的高阶能量都小于 $1/l$。这给出前两节排除的序列，故 (1) 成立。同一证明适用于任意固定 $u<u_*$，充分小的 $h$ 的范围可依赖 $u$。

## 4　近似对称 Gram 矩阵的秩

在 $\Omega_w$ 上定义迹为 1 的矩阵
$$
      G[x,y]=\frac{\langle\psi_n(x),\psi_n(y)\rangle}{\binom nw}.
$$
其秩不超过算法总空间维数 $D_n$。记 $\bar G$ 为同时置换行列地址的平均，$\Pi_r$ 为第 $r$ 级正交投影。因 $\Pi_r$ 为实矩阵且与所有置换交换，
$$
     E_{n,r}(w)=\operatorname{tr}(\Pi_rG)
               =\operatorname{tr}(\Pi_r\bar G).
$$
对固定 $w$、$n>2w$，置换平均在第 $r$ 级是标量，且
$$
     \bar G=\sum_{r=0}^w \frac{E_{n,r}(w)}{H_r(n)}\Pi_r,\qquad
     H_r(n)=\binom nr-\binom n{r-1},\quad \binom n{-1}=0.
$$
确实，对 $r$ 个不交地址对的差乘积施加 $\bar G$，所得函数仍对各对交换反对称，对未配对地址的置换不变。在该层上这迫使它是原差乘积的倍数，倍数由置换不变性对所有这样的乘积相同。它们张成第 $r$ 级。维数公式也可直接看出。令 $U_s$ 把 $s$ 元子集上的函数送到每个 $(s+1)$ 元子集内的求和，取计数内积。按两子集的交核对可得 $U_s^*U_s-U_{s-1}U_{s-1}^*=(n-2s)I$，在 $s=0$ 时第二项为零。故 $s<n/2$ 时上升映射单射。迭代至第 $w$ 层可知齐次 $r$ 次单项式的限制线性无关，它们也张成所有低次限制，作维数差即得 $H_r(n)$。

取 (1) 中的一个见证重量 $w$，令 $\Pi=\sum_{r=R}^w\Pi_r$、$E=E_{n,\ge R}(w)$。设 $P$ 为 $\Pi G\Pi$ 的像空间投影。它的秩至多 $D_n$，且 $\operatorname{tr}(PG)=E$。当 $n$ 充分大且 $R\le r\le w\le K$，有 $H_r(n)\ge H_R(n)$，于是
$$
      E\le \operatorname{tr}(P\bar G)+\|G-\bar G\|_1
        \le D_n E/H_R(n)+\|G-\bar G\|_1.                          \tag{5}
$$
这里 $\|\cdot\|_1$ 表示奇异值之和。若每个固定 $w\le K$ 都有 $\|G-\bar G\|_1=o(1)$，有限个重量上的误差一致趋零，代入 $E\ge\eta$ 即得所述下界。若只知道 $G$ 在迹范数下距某个置换不变矩阵为 $o(1)$，平均的收缩性与三角不等式给出同样结论。精确对称时直接有 $D_n\ge H_R(n)$。

## 5　用地址交换表述同一个限制

对固定 $R\le w\le K$，均匀选重量 $w$ 的串，再均匀选 $R$ 对互不相交的地址，每对由一个 0 和一个 1 组成。令 $\tau_i$ 表示交换第 $i$ 对地址，作用在末态的输入变量上。则
$$
 \mathbb E\left\|2^{-R}\prod_{i=1}^R(I-\tau_i)\psi_n(x)\right\|^2
    =\sum_{r=R}^w
       \frac{r^{\underline R}(n-r+1)^{\underline R}}
            {2^R w^{\underline R}(n-w)^{\underline R}}\,E_{n,r}(w).    \tag{6}
$$
这只涉及同一组地址交换得到的 $2^R$ 个输入。各系数在固定 $w,r$ 时趋于正数，故 (1) 也强制某个有限稀疏层上的平均交换响应不消失。

为证 (6)，先不对位值作条件限制。固定这些对后，左侧范数内的算子是正交投影。其像中的函数都等于配对差乘积乘余下 $n-2R$ 位上的函数。在次数至多 $r$ 的空间内该投影的像恰好对应余位上次数至多 $r-R$ 的函数。对单项式作用时，每对必须恰选一个变量才能幸存，反向直接乘差乘积即可。投影保持各级，所以它在第 $r$ 级的秩为 $H_{r-R}(n-2R)$，低于 $R$ 时为零。对地址对取均值后，由第 4 节同一标量性论证，特征值为该秩除以 $H_r(n)$。若任一对位值相同，交替和为零，故条件均值还应除以所有对均异的概率 $2^Rw^{\underline R}(n-w)^{\underline R}/n^{\underline{2R}}$。化简即得 (6)。
