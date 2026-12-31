# 有序二次型估计的最佳维数阶

2026 年 12 月 27 日。RuoyuLiu，独立研究附记，待同行复核。本附记改进《Exact quantum search and decision under Hamming weight promises》第 11 至 12 页引理 9 的常数。下述证明自足。

## 1　结论

设 $v_1,\ldots,v_r\in\mathbb R^d$，$\Omega^\top=-\Omega$，$\omega(x,y)=x^\top\Omega y$。记

$$
 s_k(a)=\sum_{i\le k}a_i v_i,\qquad
 A(a)=\sum_{i<j}a_i a_j\omega(v_i,v_j).
$$

假设对任意实系数 $u$，当 $s_r(u)=0$ 时总有 $A(u)\le0$。令 $C_d$ 为在所有这类数据和任意实系数 $a$ 上使下式成立的最小非负常数，矩阵使用欧氏算子范数。

$$
 |A(a)|\le C_d\|\Omega\|\max_{0\le k\le r}\|s_k(a)\|^2 .
$$

**定理。** 对 $d\ge2$ 有

$$
 \lfloor d/2\rfloor\le C_d\le 1+\pi d.
$$

若只要求在 $s_r(a)=0$ 的系数上估计，仍有相同下界，上界可以改为 $\pi d$。所以常数随维数线性增长。这里没有确定精确的最佳常数。

## 2　下界

取 $m=\lfloor d/2\rfloor$ 个互相正交的二维平面。每个平面有基 $e,f$，取 $\omega(e,f)=1$，不同平面之间的配对为零，剩余维度也为零。此时 $\|\Omega\|=1$。每个平面依次放入三个向量

$$
 e,\quad -e-f,\quad f .
$$

将各平面的三元组顺次拼接。全局闭合当且仅当每组三个系数相等，记其共同值为 $b_j$。二次型此时为 $-\sum_j b_j^2$，满足假设。令所有系数都等于 1，每组内的前缀依次为 $e,-f,0$，最大范数为 1，绝对值达到 $m$。该例本身闭合。

## 3　用惩罚项处理没有张满空间的前缀

零形式显然。通过正比例缩放先令 $\|\Omega\|=2$。记第 $i$ 个前缀的端点映射为 $S_i u=\sum_{j\le i}u_jv_j$，前缀二次型为 $u^\top K_i u$，其中 $K_i$ 对称。因为结尾可以补零，$K_i$ 在 $\ker S_i$ 上半负定。

给定 $0<\epsilon\le1$，取一个对所有前缀通用的 $L=L(\epsilon)\ge1/\epsilon$，使每个 $K_i-\epsilon I-LS_i^\top S_i$ 负定。这总能做到。若对任意大的 $L$ 都有单位向量违反负定性，取收敛子列可得一个单位向量落在核中，且其 $K_i-\epsilon I$ 二次型非负，与核上的严格负定性矛盾。前缀只有有限个。

定义对称矩阵 $P_i$ 使

$$
 x^\top P_i x=
 \max_{u\in\mathbb R^i}
 \left\{u^\top(K_i-\epsilon I)u-L\|x-S_i u\|^2\right\}.
$$

严格凹性给出唯一且关于 $x$ 线性的极大点。补一个零系数说明 $P_i\preceq P_{i+1}$。写 $p=P_i x$，$S=S_i$，$H=K_i-\epsilon I$，$u$ 为极大点。分别对 $x,u$ 求导得到

$$
 p=L(Su-x),\qquad Hu=S^\top p .
$$

设 $\|(x,p)\|\le1$，故 $\|Su\|\le2$。对固定前缀，取 $S$ 在像空间上的一个线性右逆，把 $Su$ 提升为 $b$，有 $\|b\|\le c_i$，这里 $c_i$ 与 $\epsilon,L$ 无关。令 $h=u-b\in\ker S$，则 $h^\top Hu=0$。因此

$$
 \epsilon\|h\|^2
 \le -h^\top Hh
 =p^\top Su-b^\top Hb
 \le 2+(\|K_i\|+1)c_i^2.
$$

于是 $\epsilon\|u\|=O_i(\sqrt{\epsilon})$。每个前缀的这个局部常数只在取极限时使用，最终估计与它无关。

## 4　取极限得到整列图空间

令 $J=\left(\begin{smallmatrix}0&I\\-I&0\end{smallmatrix}\right)$、$w_i=(v_i,\Omega v_i/2)$。矩阵 $K_i$ 的最后一行给出 $(K_i u)_i=\omega(Su,v_i)/2$，所以对第 3 节的所有单位图向量 $(x,p)$ 有

$$
 (x,p)^\top J w_i
 =\tfrac12\omega(x-Su,v_i)+\epsilon u_i
 \longrightarrow0
$$

且收敛对该图内的单位向量一致。每个对称矩阵的图空间 $G$ 满足 $JG=G^\perp$。因此 $w_i$ 到 $P_i$ 的图空间的距离趋向零。

记图空间的正交投影为 $\Pi_i^{(\epsilon)}$。先固定 $\epsilon$，在相邻的 $P_i$ 之间作分段仿射插值 $P(t)$，则 $\dot P\succeq0$。令 $R=(I+P^2)^{-1/2}$，取图空间及正交补的标准正交标架

$$
 F=\binom{I}{P}R,\qquad G=\binom{-P}{I}R.
$$

投影 $\Pi=FF^\top$ 的导数在这组标架下对角块为零，由 $\Pi^2=\Pi$ 求导即得。非对角块为 $G^\top\dot F=R\dot P R$。所以

$$
 \|\dot\Pi\|\le\operatorname{tr}(R\dot P R)
             =\frac{d}{dt}\operatorname{tr}(\arctan P).
$$

最后一个等式也可对 $\log\det(I+\mathrm iP)$ 的局部分支取虚部求导。对所有插值段积分相加，右侧总增量至多为 $\pi d$。通过有限个投影的紧性，令 $\epsilon$ 沿共同子列趋于零，得到投影 $\Pi_i$ 满足

$$
 \Pi_i w_i=w_i,\qquad
 \Pi_i J\Pi_i=0,\qquad
 \sum_{i=1}^{r-1}\|\Pi_{i+1}-\Pi_i\|\le\pi d.
$$

这个极限允许秩亏前缀，完全不需要按前后缀是否张满空间递归分段。

## 5　一次分部求和

记 $B=\max_k\|s_k(a)\|$、$z_i=\sum_{j\le i}a_j w_j$、$z_0=0$。由于 $\|\Omega\|=2$，有 $\|z_i\|\le\sqrt2 B$。又有 $w_i^\top J w_j=\omega(v_i,v_j)$。定义 $b_i=(I-\Pi_i)z_{i-1}$。由增量 $\Delta z_i=a_iw_i$ 落在相应投影的像里，

$$
 \begin{aligned}
 A(a)&=\sum_i z_{i-1}^\top J\Delta z_i
      =\sum_i b_i^\top J\Delta z_i\\
     &=b_r^\top Jz_r-\sum_{i<r}(b_{i+1}-b_i)^\top Jz_i,\\
 b_{i+1}-b_i&=(\Pi_i-\Pi_{i+1})z_i .
 \end{aligned}
$$

故 $|A(a)|\le 2 B^2(1+\pi d)$。恢复任意的 $\|\Omega\|$ 就得到所述上界。闭合时末端项为零，可以去掉常数 1。

这个估计只改进有序二次型引理的维数依赖。完整量子查询上界还包括联合取整、插值和其他参数，尚不能由此推断整个查询差距对候选数目也只有线性依赖。

## 6　可复算的有限检查

在本目录运行以下命令，使用 Python 3.10 或更新版本，无需其他依赖。

```sh
python -I -S -B -X utf8 check.py
```

[检查程序](check.py)核对维数 2 到 10 的三角形下界数据。在维数 2 到 6 的三角形序列和另一组退化数据上，使用 $\epsilon=1/4,1/16,1/64$、$L=100d^2/\epsilon^2$，逐个前缀验证严格凹性、驻点方程、半正定增量和图空间距离。退化序列为 $(e,f,e)$。此时系数 $(1,0,-1)$ 的路径闭合且面积为零，给中间系数加 1 后端点固定、面积可无界增长。这说明需要考虑原始前缀最大值可能无穷的情形。所有判定均采用有理数，小数只用于打印。三组惩罚参数的结果只用于检查公式，一般收敛性依赖第 3 至 4 节的证明。

图空间方法可与 [Agrachev 和 Beschastnyi 关于二阶变分的论文](https://arxiv.org/abs/1810.02960)对照阅读。本文不作首创声明。
