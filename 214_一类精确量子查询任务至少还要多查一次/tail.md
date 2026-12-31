# 从一个必须为整数的量推出长度上界

沿用[整数峰方程](prior/previous/base/gap.md)中的 $d,v\ge2,\ T=d+v-1,\ m\ge T+1$。将外参数全部置为 1，从中心向右依次列出全部 $v-1$ 个正节点 $\lambda_l$，其中包含内根和峰。使用[节点证明](nodes.md)给出的有理区间，求出正整数 $M$，使所有 $m\ge M$ 均不可能有普通整数交替解。若程序不能把极限矩区间与整数格分开，这一方法就无法给出结论。

## 1　整矩与差商

设 $h=m-d+1,\ldots,m$，$H=m-(d-1)/2$，$z_h=h^2/H^2$，$i=h-H$。记峰和内根的首一式分别为 $D,Q$，$W(x)=\prod_h(h^2-x^2)$。定义
$$
 R(x^2/H^2)=xQ(x)/D(x).
$$
以 $A$ 遍历正峰除以 $H$ 后的平方、$B$ 遍历正内根除以 $H$ 后的平方，则
$$
 R(z)=\prod_B(z-B)/\prod_A(z-A).
$$
当 $v$ 为偶数时须在 $B$ 中**额外计一次 0**，因为此时 $Q$ 在零点有单根，奇数时 $D$ 的零根同分子中的 $x$ 约去。分子分母的次数均是 $\lfloor v/2\rfloor$。

若解为整数，则驻点条件使 $E=(W'Q/2+WQ')/D$ 成为整系数偶式，因为 $D$ 首一且峰不是根。$E/W$ 是关于 $x^2$ 的真分式，在 $h^2$ 的留数为 $R(z_h)$。比较无穷远展开，其首项系数为 $T$，且下一项系数是整数，故
$$
 \sum_h R(z_h)=T,\qquad
 J=\sum_h h^2R(z_h)-T(m^2-m(d-1))\in\mathbb Z .
$$
同样在外参数全为 1 时，$W$ 有因子 $(1-x^2)^d$，$E$ 仍为多项式且有因子 $(1-x^2)^{d-1}$，故 $E/W=T/(x^2-1)$。记此时的有理函数为 $R_*$，直接取留数得 $dR_*(1)=T$。

对两个序列用去均值的乘积和恒等式，得
$$
 J=J_0-\frac4d\sum_{i<j}(i-j)^2 G_{ij}
 \frac{R(z_h)-R(z_{h'})}{z_{h'}-z_h},
 \quad
 G_{ij}=\left(1+\frac{i+j}{2H}\right)^2,\quad
 J_0=T\left(\frac{(d-1)^2}4+\frac{d^2-1}{12}\right),
$$
其中 $h=H+i,h'=H+j$。因 $\sum_{i<j}(i-j)^2=d^2(d^2-1)/12$，若记
$$
 L(z)=-R'(z)/R(z)=\sum_A\frac1{z-A}-\sum_B\frac1{z-B},\quad
 C=T(d^2-1)/3,\quad J_*=J_0-C L_*(1),
$$
则只需估计 $G_{ij} R(z)L(z)/R_*(1)$ 与 $L_*(1)$ 的误差，$z$ 取两节点 $z_h,z_{h'}$ 间的任意数。这里用的是实中值定理，下一节将保证区间上没有极点。

## 2　误差估计

记 $s_*$ 遍历极限的 $A,B$ 两组平方坐标，包括可能额外的 0。取
$$
 S\ge\sum_{s_*}(1-s_*)^{-1},\quad
 \delta=\frac{d-1}{2m-d+1},\qquad 12\delta S<1 .
$$
则 $S\ge1$，且 $z,G_{ij}$ 均在 $[(1-\delta)^2,(1+\delta)^2]$。由[外根单调性](prior/previous/base/prior/monotone.md)和齐次性，实际平方节点 $s$ 在同一区间的 $s_*$ 倍内。故
$$
 |(z-s)-(1-s_*)|\le6\delta,\qquad
 z-s\ge (1-s_*)/2>0 .
$$
令 $\epsilon_s=6\delta/(1-s_*)$，总和至多 $6\delta S<1/2$。各乘积因子或倒数的相对比值均在 $[1-\epsilon_s,1/(1-\epsilon_s)]$ 内。利用 $\prod(1-\epsilon_s)\ge1-\sum\epsilon_s$，得到
$$
 |R(z)/R_*(1)-1|\le12\delta S,\qquad R(z)/R_*(1)\le2 .
$$
逐项比较倒数还得
$$
 |L(z)|\le2S,\qquad |L(z)-L_*(1)|\le12\delta S^2 .
$$
结合 $|G_{ij}-1|\le3\delta$，总误差至多
$$
 (6\delta+12\delta S)\,2S+12\delta S^2\le48\delta S^2 .
$$
代回差商公式即 $|J-J_*|\le48 C\delta S^2$。

## 3　向外取整

程序对每个 $(1-\lambda_l^2)^{-1}$ 在输入区间端点处精确计算，并向外舍入。全取上界相加得到 $S$。可按峰加根减，也可采用[主计算](finite.md)的内根公式得到 $L_*(1)$ 的上下界，进而夹住 $J_*$。若 $J_*$ 的包围区间严格位于两个相邻整数间，记该区间到整数格的最短距离为 $\gamma>0$。取
$$
 M=1+\left\lfloor\frac{d-1}{2}
 \left(1+\max\{12S,48CS^2/\gamma\}\right)\right\rfloor .
$$
则 $m\ge M$ 时有 $12\delta S<1$ 及 $|J-J_*|<\gamma$，与 $J$ 为整数矛盾。

## 4　消去一阶误差的可选界

[连分数复核](second/proof.md)用到下述更强的界。设 $48\delta S<1$。把归一化的外参数沿 $u_j=1+\tau r_j$ 变化，$0\le\tau\le1$，其中 $r_j=j/H$，$|r_j|\le\delta$，$\sum_j r_j=0$。以下 $s$ 和 $R$ 取当前路径上的值。先证明
$$
 |s-s_*|\le E_0=320\delta^2 S .
$$

具体地，令 $\rho_j=R(u_j^2)$，取归一化带权多项式 $P=\sqrt W Q/\|\sqrt W Q\|_\infty$，其中使用当前参数 $u$。由[运动公式的推导](prior/previous/base/gap.md)第 2 节及第 1 节的留数展开，
$$
 \partial_{u_j} P=-x\,\frac{\rho_j/[u_j(u_j^2-x^2)]}
                  {\sum_l \rho_l/(u_l^2-x^2)}P_x .
$$
确实，左侧是 $\sqrt W xD(x)\rho_j/[u_j(u_j^2-x^2)\|\sqrt W Q\|_\infty]$，而 $P_x$ 中相应分式换成 $-\sum_l\rho_l/(u_l^2-x^2)$，且去掉前因子中的 $x$。外参重合时由连续性成立。对非零内根用 $P=0$，对峰先对 $x$ 求导再用 $P_x=0$ 和 $P_{xx}\ne0$，得到每个正平方节点的导数
$$
 \frac{d\log s}{d\tau}=
 2\frac{\sum_j r_j w_j}{\sum_j u_j w_j},
 \qquad w_j=\frac{\rho_j}{R_*(1)}\frac{1-s_*}{u_j^2-s}\frac1{u_j}.
$$
由第 2 节每个乘积比界及 $6\delta S<1/8$，$w_j$ 的三个因子均在 $[7/8,8/7]$，距 1 分别不超过 $12\delta S,12\delta S,2\delta$。逐个替换成 1 可得 $|w_j-1|\le40\delta S$，且 $u_jw_j>1/2$。因 $\sum_jr_j=0$，故 $|d\log s/d\tau|\le160\delta^2 S$。用 $s\le (1+\delta)^2<2$ 积分即得所说的 $E_0$ 界，固定零点也满足。

现在只取终点的参数，令 $F(z)=R(z)L(z)/R_*(1)$。在 $z=1$ 处以 $E_0$ 替代第 2 节中 $6\delta$ 的因子偏差，因 $E_0 S<1/2$，有
$$
 |F(1)-L_*(1)|\le (2E_0 S)2S+2E_0 S^2=6E_0 S^2.
$$
在整个 $[(1-\delta)^2,(1+\delta)^2]$ 上，$|L'|\le4S^2$，$|L''|\le16 S^3$，对 $F$ 求导并用第 2 节得到
$$
 |F|\le4S,\qquad |F'|\le16 S^2,\qquad |F''|\le96 S^3 .
$$

对各 $(i,j)$ 以 $(i-j)^2$ 为权作归一化平均，再令 $z$ 在 $[z_h,z_{h'}]$ 上均匀平均，合记为 $\mathbb E$。差商的积分表示给出 $J=J_0-C\mathbb E[G_{ij}F(z)]$。由于配对反射 $(i,j)\mapsto(-j,-i)$ 不改权重，$|\mathbb E[G_{ij}-1]|,|\mathbb E[z-1]|\le\delta^2$。故 $|\mathbb E[G_{ij}(z-1)]|\le10\delta^2$。在 1 处将 $F$ 展开到一次，利用 $G_{ij}\le2$ 和 $|z-1|\le3\delta$ 控制余项，得
$$
 |J-J_*|/C\le6 E_0 S^2+4S\delta^2+160S^2\delta^2+864S^3\delta^2
 \le4096S^3\delta^2 .
$$
因此第 3 节的最大值改成
$\max\{48S,1+\lfloor\sqrt{4096CS^3/\gamma}\rfloor\}$ 即可。程序用整数平方根求下取整。
