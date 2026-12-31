# 起点的统一估计

2026 年 12 月 27 日 · 

## 1　一个隐式方程

沿用[问题定义](threshold.md)。令 $c=1-2a/m$，$\delta=1-c$，$\ell(x)=x\log x$，$\ell(0)=0$。定义
$$
\begin{aligned}
2F(t,c)={}&\ell(1+c+t)+\ell(1-c+t)+\ell(1+c-t)\\
          &-\ell(t+c-1)-\ell(2)-\ell(1+c)-\ell(1-c).
\end{aligned}                                                        \tag{1}
$$
$c\le1/3$ 时取 $\tau(c)=1-c$。$1/3<c<1$ 时，令 $\tau(c)$ 为开区间 $(1-c,\sqrt{1-c^2})$ 中 $F(t,c)=0$ 的唯一解。

**候选定理。** 存在绝对常数 $C$，对所有整数 $m\ge3,\ 1\le a<m/2$ 都有
$$
           \boxed{\big|q_*(m,a)-m\tau(1-2a/m)\big|\le C\sqrt{m/a}.}   \tag{2}
$$
当 $m\le3a$ 时等式左端恰为零。固定 $a/m$ 为正比例时，误差不随规模增大。没有给 $C$ 赋数值。$(m,a)=(298,50)$ 时的 134 次由[有限证明](earlier/README.md)给出，不能仅靠这个误差界推出。

## 2　建立平衡的对数积分

下文 $1/3<c<1$。将坐标缩放为 $x=(m-w)/m$。尾层根在 $[c,1]$ 与 $[-1,-c]$ 上以 $2/m$ 等距出现，恰是单位质量小格的中点。记
$$
 \nu(dy)=\tfrac12\mathbf1_{\{c<|y|<1\}}\,dy,\qquad
 U_\sigma(x)=\int\log|x-y|\,d\sigma(y).
$$
对 $0<b<c$ 写
$$
 A=\sqrt{1-b^2},\quad B=\sqrt{c^2-b^2},\quad t=A-B,\qquad
 h(y)=\frac1\pi\int_B^A\frac{\sqrt{b^2-y^2}}{b^2-y^2+u^2}\,du
                  \quad(|y|<b).
$$
区间外 $h$ 取零。写 $\mu(dy)=h(y)dy$，$U=U_{\nu+\mu}$。下面计算 $U$。关键是将 $\nu+\mu$ 写成反正弦分布的混合。

对 $0<s<b$，令 $\omega_s$ 为 $[-s,s]$ 上密度 $1/(\pi\sqrt{s^2-y^2})$ 的概率测度。把 $t$ 暂写成 $t(s)=\sqrt{1-s^2}-\sqrt{c^2-s^2}$。则
$$
                 \mu=\int_0^b\omega_s t'(s)\,ds .                   \tag{3}
$$
确实，密度为
$$
 \frac1\pi\int_{|y|}^{b}\left(\frac1{\sqrt{c^2-s^2}}-
                           \frac1{\sqrt{1-s^2}}\right)
                         \frac{s\,ds}{\sqrt{s^2-y^2}} .
$$
以 $\sqrt{s^2-y^2}$ 为变量积分得 $\pi^{-1}(\arctan(\sqrt{b^2-y^2}/B)-\arctan(\sqrt{b^2-y^2}/A))$，正是 $h$。因此 $\mu$ 的总量为 $S=t-\delta$。

直接令 $y=s\cos\theta$ 有
$$
 U_{\omega_s}(x)=\log(s/2)+
 \begin{cases}0,& |x|\le s,\\ \operatorname{arcosh}(|x|/s),& |x|>s.\end{cases}       \tag{4}
$$
例如对 $\log|x-s\cos\theta|$ 在单位圆取平均，把 $z^2-2xz/s+1$ 分成两个根因子。每个 $\log|z-\alpha|$ 在圆周的平均为 $\log\max(1,|\alpha|)$，可由对数幂级数积分，模为 1 时由可积对数奇点取极限。

现证 $U(x)=U(0)$ 在 $|x|\le b$ 成立，且在 $b\le x\le c$ 不增。先取 $0<x<c$。外根的导数为
$$
 U_\nu'(x)=\frac12\log\frac{(1+x)(c-x)}{(1-x)(c+x)}
             =\operatorname{artanh}(x)-\operatorname{artanh}(x/c).
$$
由 (3)、(4)，中央部分的导数为
$$
 U_\mu'(x)=\int_0^{\min(x,b)}\frac{t'(s)}{\sqrt{x^2-s^2}}\,ds .
$$
这一步也可把 $\operatorname{arcosh}(x/s)$ 写成从 $s$ 到 $x$ 的积分，交换非负积分后得到。若取上限 $x$，换元 $u=\sqrt{x^2-s^2}$ 得 $\operatorname{artanh}(x/c)-\operatorname{artanh}(x)$。当 $b<x$ 时积分严格较小。由偶性与连续性即得所述结论。

## 3　为什么方程只剩一个变量

由 (3)、(4)，端点与中央的势差满足
$$
 U(1)-U(0)=\frac12\int_c^1\log\frac{1-y^2}{y^2}\,dy
         +\int_0^b\operatorname{arcosh}(1/s)t'(s)\,ds .              \tag{5}
$$
$b=0$ 时第一项恰为 $F(1-c,c)$。在开区间把 $b$ 写成 $t$ 的函数，则
$$
 \partial_t F(t,c)
 =\tfrac12\log\frac{(1+c+t)(1-c+t)}{(1+c-t)(t+c-1)}
 =\operatorname{artanh}(A)=\operatorname{arcosh}(1/b),
$$
其中 $A=(t^2+1-c^2)/(2t)$。故 (5) 等于 (1) 的 $F(t,c)$，并随 $b$ 严格增加。

起点值 $F(1-c,c)$ 在 $c=1/3$ 及 $c=1$ 为零，中间严格为负。这由积分下端求导，符号只在 $c=1/\sqrt2$ 处从负变正。终点 $b=c$ 时，势在 $[0,c]$ 恒定，在 $(c,1)$ 严格增加。具体地，外根势导数为 $\operatorname{artanh}(x)-\operatorname{artanh}(c/x)$，而 (3) 给
$$
 U_\mu'(x)=\operatorname{artanh}(c/x)-
    \int_0^c\frac{s\,ds}{\sqrt{1-s^2}\sqrt{x^2-s^2}}.
$$
最后一项的积分若延至 $x$ 才是 $\operatorname{artanh}(x)$。这里对外根势使用直接积分后的初等表达式，避免在奇点形式求导。由此终点势差严格为正，唯一解存在。

以下固定这个解，故 $t=\tau(c)$。特别地，
$$
          U(x)=U(1)\quad(|x|\le b),\qquad
          U(x)\le U(1)\quad(|x|\le c).                             \tag{6}
$$

## 4　取整时的准备

对外根作首一式 $K_m(x)=\prod_{i=1}^a(x^2-(r_i/m)^2)$，其中 $r_i=m-2i+1$。在 $|x|\le c$ 和 $x=1$ 有
$$
                 0\le \log|K_m(x)|-mU_\nu(x)\le C_0 .               \tag{7}
$$
下界由逐格对数凹性。上界将两侧区间按格宽缩至单位步长，对数的中点误差离奇点最近的一格不超过 $1-\log2$，其他各格总和至多 $\sum_{j\ge1}1/(24j^2)$。首格结论由误差随奇点远离而减小，或直接积分得到。$C_0$ 为绝对常数。

给定正整数 $r$，令 $\lambda_r=(r/S)\mu$，$V_r=U_{\lambda_r}$。按此测度的单位质量区间 $I_i$ 分割 $[-b,b]$，长度 $\ell_i$，质心 $u_i$。由[分位引理](central/proof.md)式 (2)、(5)、(6)，一致地有
$$
 \begin{aligned}
 \log\left|\prod_i(x-u_i)\right|&\le V_r(x)+O(1),\\
 \log\prod_i(1-u_i)&\ge V_r(1),\\
 V_r(x)-mU_\mu(x)&=(r-mS)\big(\log(b+|x|)+O(1)\big).
 \end{aligned}                                                       \tag{8}
$$
不需要假设 $b$ 离 0 或 1 有固定距离，因所用 $h$ 的比较常数为 1。后面只在 $|r-mS|\le1$ 时使用第三式，$\log b$ 可能很大，取整方向至关重要。

## 5　构造连续有界的振幅

取 $r=\lceil mS\rceil$。令 $P=K_m\prod_{i=1}^r(x-u_i)$。它有确定奇偶性。由 (6) 至 (8)，在 $|x|\le c$ 有
$$
 \log|P(x)/P(1)|
 \le m(U(x)-U(1))+(r-mS)\log\frac{b+|x|}{b+1}+O(1)\le O(1).
$$
而当 $c\le|x|\le1$，外根部分由[外侧乘积界](threshold.md)不超过端点。内根关于 0 对称，皆在 $(-c,c)$，所以其乘积的绝对值也不超过端点。再乘以下面的多项式
$$
                      \frac{T_k(x/c)}{T_k(1/c)},                     \tag{9}
$$
其中 $T_k(\cos\theta)=\cos(k\theta)$。在外侧绝对值仍至多为 1，在中央绝对值至多为 $1/\cosh(k\operatorname{arcosh}(1/c))$。因 $\operatorname{arcosh}(1/c)\ge\sqrt{1-c}$，取 $k=\lceil C_1/\sqrt\delta\rceil$，$C_1$ 足够大即可抵消上一式的常数。该不等式也从 $\cosh\sqrt\delta\le\sum_{i\ge0}\delta^i=1/c$ 得到。

将 $P/P(1)$ 乘 (9) 后，在整个连续区间上绝对值至多 1、端点模长为 1，并保持全部指定根和确定奇偶性。由充分条件得到
$$
                    q_*\le 2a+r+k\le mt+1+k .
$$
若构造次数已达到 $m$，直接用 $q_*<m$ 即可。

## 6　只用离散必要条件给出反方向

令 $r=\lfloor mS\rfloor$。若 $r=0$，直接用 $q_*\ge2a$ 即可。否则 $\lambda_r$ 的密度至多 $m/2$，由[分位引理](central/proof.md)式 (3) 取互异网格点 $x_i\in(-b,b)$，$|x_i-u_i|\le1/m$。写 $Q(x)=\prod_i(x-x_i)$，则
$$
 \log|Q(1)|\le V_r(1)+O(1),\qquad
 \log|Q'(x_i)|=V_r(x_i)-\log\ell_i+O(1).
$$
因 $r-mS\le0$，由 (6) 至 (8) 得
$$
 \frac{|K_m(1)Q(1)|}{|K_m(x_i)Q'(x_i)|}
 \le C_2\ell_i
      \left(\frac{b+1}{b+|x_i|}\right)^{r-mS}\le C_2\ell_i .          \tag{10}
$$
这里用到 $x_i$ 在支撑区间内，所以两个势值完全相等。

**靠近端点时要避免额外的对数损失。** 只把 (10) 用于普通插值会遇到 $1/(1-x_i)$。先乘一个次数 $l-1$ 的多项式
$$
              G_l(x)=\frac{1-T_l(x)}{l^2(1-x)},\qquad G_l(1)=1.
$$
这是端点的可去奇点，因 $T_l'(1)=l^2$。若可行算法给出的必要多项式为 $p$，即 $\deg p\le q_*$，$p(1)=1$，$K_m\mid p$，且在 $1/m$ 网格上绝对值至多 1，假设 $q_*\le2a+r-l$。则 $G_l p/K_m$ 次数至多 $r-1$，在 $x_i$ 插值给出
$$
 1\le \sum_i\frac{|K_m(1)Q(1)|\,|G_l(x_i)|}
                   {|K_m(x_i)Q'(x_i)|(1-x_i)}
    \le\frac{2C_2}{l^2}\sum_i\frac{\ell_i}{(1-x_i)^2}.                \tag{11}
$$
对于 $y\in I_i$，有 $1-y\le C_3(1-x_i)$。确实，质心到两端距离都至少为固定正数乘 $\ell_i$，见分位引理第 4 节。又 $1-u_i\ge1-b>1-c=2a/m\ge2/m$，所以舍入后 $1-x_i\ge(1-u_i)/2$。故
$$
             \sum_i\frac{\ell_i}{(1-x_i)^2}
             \le C_3^2\int_{-b}^b\frac{dy}{(1-y)^2}
             \le C_3^2/\delta .
$$
令 $l=\lceil C_4/\sqrt{\delta}\rceil$，$C_4$ 足够大，即与 (11) 矛盾。于是 $q_*>2a+r-l$。与第 5 节合并即得 (2)。本节完全没有假定任意量子算法的振幅在非整数重量处有界。

## 7　稀疏尾层的常数

若 $a\to\infty$ 且 $a/m\to0$，则
$$
 \boxed{\displaystyle q_*=
   2\sqrt{\omega ma}\left(1+O\left(\frac am+\frac1a\right)\right),\qquad
                \omega+\log\omega=-1,\quad\omega>0 .}                 \tag{12}
$$
因此 $q_*/\sqrt{ma}$ 趋于约 $1.0554$。这里 $a$ 是**每一端**的奇数尾层数，输入长度是 $2m$。

推导如下。置 $t=\lambda\sqrt{\delta}$，让 $\lambda$ 在 $(0,\sqrt2)$ 的紧子区间内变化。在 (1) 中先合并以 $2-\delta$ 为中心、间隔 $\pm t$ 的两项，再用
$\ell(t+\delta)-\ell(t-\delta)=2\delta(1+\log t)+O(\delta^3/t^2)$，得到
$$
 \frac{2F(t,1-\delta)}{\delta}
     =1-\log2+2\log\lambda+\frac{\lambda^2}2+O(\delta).
$$
右端主项在正半轴严格增加，分别取 $\lambda=1/2,1$ 可以夹住零点，且主项导数有正下界。故 $\tau(1-\delta)=\sqrt{\delta}(\sqrt{2\omega}+O(\delta))$。代入 (2) 即得 (12)。若 $a$ 固定，(2) 的误差可与主项同阶，因而不能把 (12) 的常数直接套过去。

## 8　不用浮点对数判断起点公式

给定整数 $m,a,q$，取 $s=m-2a$。式 (1) 在 $t=q/m$ 上的符号就是正整数乘积
$$
 (m+s+q)^{m+s+q}(m-s+q)^{m-s+q}(m+s-q)^{m+s-q}
$$
与
$$
 (q+s-m)^{q+s-m}(2m)^{2m}(m+s)^{m+s}(m-s)^{m-s}
$$
之差的符号。取 $0^0=1$，这是 $2mF$ 指数化后清分母的结果。由单调性可二分定位 $m\tau(c)$。将 $m,s$ 同乘正整数还能给出更细的有理数包围。[程序](law_check.py)在若干参数上核对这些区间。解析估计中的未知常数没有用样本拟合。
