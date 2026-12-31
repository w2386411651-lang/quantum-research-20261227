# 只多指定一个数量，最优错误会增加多少

## 1　统一的有限长度结论

共 $2m$ 位，$m$ 可以是半整数。少数位数是 0 和 1 中出现较少者的个数。要求在全 0 或全 1 时回答“相同”，在少数位数属于指定集合时回答“有例外”，其余输入不限制。记 $E_q(S)$ 为使用至多 $q$ 次标准量子位查询时，在全部受限输入上的最低最坏错误概率。允许精确的输入无关酉门和任意有限辅助空间，只计查询。模型和单层解见[前期证明](prior/rigid.md)。

取正整数 $b<k\le m$，比较 $\{b\}$ 与 $\{b,k\}$。令
$$
 q_0=\frac{\pi}{2\arccos(1-b/m)},\quad
 2\le q<m,\quad q\le q_0,\qquad
 u=\frac{\pi}{2q},\quad
 v=\arctan\left(\frac{1-b/m-\cos u}{\sin u}\right).
$$
取 $\alpha=qv\in[0,\pi/4)$，$A=\cos\alpha$，$B=\sin\alpha$。单层最优错误为 $e_q=B^2$。令
$$
 \theta=\arccos\big((1-k/m)\cos v\big),\quad
 H=q\sin\theta,\quad \lambda=k/b,\quad
 V=(|\cos(q\theta)|-B)_+ .
$$
$V$ 是单层最优多项式在新增位置上超出原振幅上限的量。令 $\delta=\sqrt{E_q(\{b,k\})}-B$，故实际错误概率之差为 $2B\delta+\delta^2$。

**定理 1。** 若 $V=0$，则 $\delta=0$。若 $V>0$，则
$$
 \boxed{\quad
 \frac{V}{12\lambda}\ \le\ \delta\
       \le\ \min\left\{V,\frac{256\,V}{(B+V)H^2}\right\}.
 \quad}                                                            \tag{1}
$$
另有适用于整个范围的概率上界
$$
  \boxed{\quad E_q(\{b,k\})-e_q
       \le\frac{104\, V}{(B+V)H^2}. \quad}                          \tag{2}
$$
这些数值常数留有余量。没有对同一个未知算法在多个额外层同时作截断的假设。

**推论。** 取 $0<c_1<c_2<\pi/\sqrt8$，在 $b/m\to0$、$c_1\le q\sqrt{b/m}\le c_2$ 的整个范围，存在只依赖 $c_1,c_2$ 的常数 $C_1,C_2>0$，使
$$
       C_1\,\frac{bV}{k}\le E_q(\{b,k\})-e_q
                             \le C_2\,\frac{bV}{k}.                 \tag{3}
$$
因为此时 $\alpha=\pi/4-2q^2 b/(\pi m)+O(b/m)$ 一致成立，$B$ 有正下界，且 $H^2\ge q^2 k/m\ge c_1^2\lambda$。这包括 $V$ 趋向 0 的情形。若 $B$ 可以趋于零而 $V$ 有正下界，在 $q\sqrt{b/m}\ge c_1$ 且 $q\le q_0$ 下，(1) 给出错误概率差的量级为 $B/\lambda+1/\lambda^2$。这里没有把上限放到 $q>q_0$ 的区域。

## 2　下界，控制插值系数的增长

设 $r=m-b,\ y=m-k$，$T_q$ 和 $U_{q-1}$ 为第一、第二类切比雪夫多项式。定义
$$
 t(z)=z\cos v/m,\quad
 F(z)=T_q(t(z)),\quad S(z)=U_{q-1}(t(z))/q .
$$
有 $t(r)=\cos(u-v)$，$F(r)=B,\ F(m)=A$。设加入额外数量后的最优错误为 $(B+\delta)^2$。以随机猜测为上界可知 $B+\delta\le 1/\sqrt2$。有限输入的最优值可达，或取误差递减趋于最优。由[多保留一层的引理](prior/lifting.md)，存在实多项式 $P$，次数至多 $q$，满足
$$
  P(m)\ge A'=\sqrt{1-(B+\delta)^2},\quad
  |P(\pm r)|,\ |P(y)|\le B+\delta,\qquad |P(z)|\le1\quad(|z|\le r).
$$
这一步在 $k=m$ 时仍成立。置
$$
       G(z)=F(z)+\delta\,\frac zr\frac{S(z)}{S(r)} .
$$
在 $r,-r$ 以及 $x_i=m\cos(i\pi/q)/\cos v,\ 1\le i<q$ 上，$G$ 按从右至左的顺序交替达到端点上限 $B+\delta$ 和内部上限 1，符号从正开始。令 $\ell_i$ 为这些节点的拉格朗日系数，端点编号 $0,q$。由于 $\ell_i(m)$ 的符号也按同样方式交替，
$$
 |P(y)-G(y)|\le (G(m)-A')\max_i\left|\frac{\ell_i(y)}{\ell_i(m)}\right| .
                                                                    \tag{4}
$$
这里每一项在 $m$ 处的插值亏损都非负。

关键是把[前期上界](prior/stability/proof.md)中随 $\lambda$ 可能二次增长的系数压到一次。节点消失多项式正比于 $(z^2-r^2)S(z)$，内部节点系数比为
$$
 \frac{(k-b)(y+r)}{b(m+r)S(m)}
       |S(y)|\frac{|t(m)-t(x_i)|}{|t(y)-t(x_i)|}.
$$
两端系数比分别为 $|S(y)|/S(m)$ 乘 $(y+r)/(m+r)$ 或 $(k-b)/b$。若 $y=x_i$，约掉零因子，以下估计由连续性仍成立。记 $\theta_i=i\pi/q$，有
$$
 \begin{aligned}
 \frac{|S(y)|}{|t(y)-t(x_i)|}
 &=\frac{|\sin(q(\theta-\theta_i))|}
          {q\sin\theta\,|\cos\theta-\cos\theta_i|}\\
 &\le \frac{1}{\sin\theta\,\sin((\theta+\theta_i)/2)}
 \le \frac{1}{\sin\theta\,\sin(\theta/2)}.
 \end{aligned}
$$
第一步用 $|\sin(qs)|\le q|\sin s|$，第二步用 $\theta\le\pi/2$。把分子差拆为经过 $t(y)$ 的两段，由 $|S(y)|\le1$ 和 $t(m)-t(y)\le1-\cos\theta$，得最后两个因子的乘积不超过 $1+1/\cos(\theta/2)\le1+\sqrt2$。又
$$
      S(m)\ge\frac{2\sqrt2}{\pi},\qquad S(r)\ge\frac2\pi,
      \qquad \frac mr\le\frac1{\cos u}\le\sqrt2 .
$$
这些由正弦商及 $q\ge2$ 得出。因此 (4) 中的最大值至多 $2.69\lambda$。因 $A-A'\le\delta$，
$$
     V\le(1+\pi/2)\delta+2.69\lambda(1+\pi/\sqrt2)\delta
        \le12\lambda\delta .
$$
这证明了 (1) 的下界。只要多项式 $F$ 本身就通过，原算法给出 $\delta=0$。即使不通过，沿用它仍给出 $\delta\le V$。

## 3　上界的想法，让特定位置变成零点

设 $f$ 为次数至多 $\lfloor q/2\rfloor$ 的复多项式，单位圆上 $|f|\le1$ 且 $f(1)=0$。记 $f^\#(w)=\overline{f(\bar w)}$，
$$
        G_0(w)=f(e^{-2i\theta}w) f^\#(e^{2i\theta}w).
$$
它有实系数，次数至多 $q$，单位圆上模不超过 1。令
$$
      J(\cos\tau)=\Re\big(e^{-iq\tau}G_0(e^{2i\tau})\big).
$$
右边是频率为 $2j-q$ 的实余弦之和，故 $J$ 是次数至多 $q$、与 $q$ 同奇偶、有界于 1 的实多项式。$J(\cos\theta)=0$。将它与单层最优解按比例混合
$$
        L(z)=(1-p)F(z)+p J(t(z)),\qquad p=\frac{V}{B+V}.
$$
只在 $V>0$ 时需要这步。$|L(y)|=B$，且 $L$ 在 $[-m,m]$ 上模至多 1，具有所需次数和奇偶性。[两反射构造](prior/prior/prior/prior/earlier/README.md)因而实现以 $L(z)^2$ 为通过概率的真实 $q$ 次查询算法。这里混合的是多项式振幅。

剩下只要控制 $\tau=v$ 与 $\tau=u-v$ 时的 $|G_0(e^{2i\tau})-1|$。这两个点分别对应常值输入和 $b$ 层。以下两种构造均在单位圆上用二维酉矩阵，记 $e_0=(1,0)^\top,e_1=(0,1)^\top$，
$$
 D(w)=\operatorname{diag}(1,w),\quad
 R(a)=\begin{pmatrix}\cos a&-\sin a\\ \sin a&\cos a\end{pmatrix},
 \qquad U(w)=D(w)R(a).
$$
给定正整数 $l$，取 $a=\pi/(2l)$。则 $U(1)^l e_0=e_1$。对 $w=e^{2is}$，矩阵 $e^{-is}U(w)$ 的行列式为 1，半迹为 $\cos a\cos s=\cos\omega$。由二阶特征方程，第 $j$ 次幂的任一非对角元的模为
$$
           \sin a\,\frac{|\sin(j\omega)|}{\sin\omega}
                   \le\frac{\sin a}{|\sin s|}.                   \tag{5}
$$
以下只在 $\sin s\ne0$ 时使用。对 $U(e^{2is})$ 求导相当于在输出侧乘 $2i e_1e_1^*$。所以一个乘积的左上角求导，每项的模为 2 乘切开处左右两段非对角元模的乘积。这使两段的误差相乘。

## 4　先证概率界 (2)

取 $l=\lfloor q/2\rfloor+1$，
$$
           f(w)=e_0^* U(w)^l e_0 .
$$
最左的 $D$ 对第一个坐标无效，故次数至多 $l-1$。由 (5) 和酉性，
$$
  1-G_0(1)\le\frac{\sin^2 a}{\sin^2\theta},\qquad
  \left|\frac{d f(e^{2is})}{ds}\right|
               \le\frac{2l\sin^2 a}{\sin^2 s}.
$$
若 $H<\pi$，由 $\delta\le V$ 已得 (2)，因为概率差至多 $2V$ 且 $B+V\le1$。否则 $0\le\tau\le\pi/(2q)$ 时 $\sin\tau\le\sin\theta/2$。对两个因子的导数界积分，得到
$$
 \begin{aligned}
 |G_0(e^{2i\tau})-1|
 &\le \frac{\sin^2 a}{\sin^2\theta}
     +2l\sin^2a\,\frac{\sin(2\tau)}{\sin^2\theta-\sin^2\tau}\\
 &\le \frac{\pi^2+4\pi^3/3}{H^2}<\frac{52}{H^2}.
 \end{aligned}
$$
所用积分就是 $\cot(\theta-\tau)-\cot(\theta+\tau)$。故在两种旧输入上的振幅都至多改变 $52p/H^2$，概率改变至多两倍，得到 (2)。

## 5　把零错误附近的损耗也压下来

若 $H<16$，(1) 上界由 $\delta\le V$ 即得。以下设 $H\ge16$。对上节的 $f$ 直接估计会在常值输入处留下固定的振幅损耗。这里精确消去它。取
$$
 h=\left\lceil\frac{\pi}{4\theta}\right\rceil,\qquad
 l=\lfloor q/2\rfloor-h,\qquad \eta=\frac{\sin a}{\sin\theta},
 \qquad a=\frac{\pi}{2l}.
$$
有 $\pi/4\le h\theta\le3\pi/4$，$l\ge q/3$，因为 $h\le \pi q/(4H)+1$ 且 $q\ge16$。于是 $\eta\le3\pi/(2H)<0.30$。

设 $w_0=e^{-2i\theta}$，$u_*=U(w_0)^l e_0$。由 (5)，$|(u_*)_1|\le\eta$，下标从 0 起。可选酉矩阵
$$
 R_*=\begin{pmatrix}
 \cos\gamma&-e^{-i\chi}\sin\gamma\\ e^{i\chi}\sin\gamma&\cos\gamma
 \end{pmatrix},\qquad
 C(w)=R_*^* D(w)^h R_*,
$$
使得 $C(w_0)u_*$ 的第二个分量为零。事实上 $C(w_0)^*e_0$ 的第二个分量模为 $\sin(2\gamma)|\sin(h\theta)|$，取 $\gamma\in[0,\pi/4]$ 使它等于 $|(u_*)_1|$。此时 $\sin\gamma\le\eta$，第一个分量与 $\chi$ 无关，第二个分量带因子 $e^{i\chi}$，故可调到与 $u_*$ 只差一个公共相位。

改取
$$
           f(w)=e_0^* C(w) U(w)^l e_0 .
$$
次数至多 $h+l$，在单位圆上模至多 1。由于 $C(1)=I$，原有零点 $f(1)=0$ 保留。同时 $|f(w_0)|=1$，所以 $G_0(1)=1$。

当 $|s+\theta|\le\pi/(2q)$ 时，$|\sin s|\ge(1-\pi/32)\sin\theta>0.90\sin\theta$。式 (5) 给出任意 $U$ 幂的非对角元模不超过 $1.12\eta$。两个二维酉矩阵乘积的非对角元模不超过各自非对角元模之和。因而对 $U^l$ 中任一 $D$ 求导，切开处两侧的界分别为 $1.12\eta$ 和 $3.12\eta$。对 $C$ 中的任一 $D$ 求导，两侧的界分别为 $\eta$ 和 $2.12\eta$。因为 $1.12\cdot3.12<3.5$，
$$
 \left|\frac{df(e^{2is})}{ds}\right|
       \le 7(h+l)\eta^2,\qquad
 |G_0(e^{2i\tau})-1|\le 7q\tau\eta^2
       \le\frac{160q\tau}{H^2},\quad 0\le\tau\le\pi/(2q).
$$
第二个因子用共轭后在 $s=-\theta-\tau$ 的相同估计。

在 $b$ 层，新的通过振幅模至多 $B+80\pi p/H^2$。在常值端，失败概率至多 $B^2+320\alpha p/H^2$。若 $B=0$ 则常值端精确通过。若 $B>0$，开平方后增加至多 $160(\alpha/B)p/H^2$，且 $\alpha/B\le\pi/(2\sqrt2)$。两端都满足 (1)。证毕。
