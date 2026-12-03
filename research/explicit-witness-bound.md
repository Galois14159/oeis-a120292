# 素数模数上无条件的显式见证界

**命题。** 设 \(q\ge10^6\) 为素数，\(a\) 为模 \(q\) 的既约剩余类。对每个实数 \(x\ge q^{3001}\)，有
\[
\pi(x;q,a)\ge\frac{x}{4q^2(\log x)^2}.
\tag{1}
\]
特别地，模 \(q\) 的每个既约剩余类都在 \(q^{3001}\) 以前取得素数。指数 \(3001\) 来自下面的推导。

## 光滑显式公式

记 \(h=q-1\)、\(y=x/\log x\)，并取 \(w(u)=u e^{-u}\)（\(u>0\)）。函数 \(x/\log x\) 在本区间递增。由 \(q\ge3001\log q\) 得 \(y\ge q^{3000}\)。记
\[
\Psi(y,\chi)=\sum_{m\ge1}\Lambda(m)\chi(m)w(m/y),\qquad
\Psi(y;q,a)=\sum_{m\equiv a\bmod q}\Lambda(m)w(m/y).
\]
特征正交给出 \(h\Psi(y;q,a)=\sum_{\chi\bmod q}\overline{\chi(a)}\Psi(y,\chi)\)。因 \(q\) 为素数，非主特征均为原始特征。主特征由模 \(1\) 的原始主特征诱导，故其和等于 \(\Psi(y,\mathbf 1)-\sum_{k\ge1}(\log q)w(q^k/y)\)。将 \(q^k/y\le1\) 和 \(q^k/y>1\) 分开，分别用 \(w(u)\le u\) 和 \(w(u)\le u^{-1}\)，这项 Euler 因子修正至多为 \(4\log q\)。

对原始特征 \(\chi\)（包括模 \(1\) 的 \(\mathbf1\)），在 \(\Re s=2\) 上将 Mellin 反演代入绝对收敛的 Dirichlet 级数，再移线到 \(\Re s=-1/2\)，得到
\[
\Psi(y,\chi)
=\delta_\chi y-\sum_\rho \Gamma(1+\rho)y^\rho
-\delta_{\chi,0}+I_\chi(y).
\tag{2}
\]
这里 \(\delta_\chi=1\) 当且仅当 \(\chi=\mathbf1\)，\(\delta_{\chi,0}=1\) 当且仅当 \(\chi\ne\mathbf1\) 为偶特征，其余取零。非平凡零点 \(\rho\) 按重数计。被积函数为 \(-L'(s,\chi)L(s,\chi)^{-1}\Gamma(1+s)y^s\)。主极点 \(s=1\) 给出 \(y\)，偶非主特征在 \(s=0\) 的单平凡零点给出 \(-1\)。取一串正、负高度趋于无穷的矩形，使其水平线与零点纵坐标的距离 \(\gg_q1/\log(2+|t|)\)。存在这样的高度，是因为对固定 \(q\)，相邻单位高度内只有 \(O_q(\log(2+|t|))\) 个零点。Hadamard 部分分式在该水平线上给出 \(L'/L(s,\chi)=O_q((\log(2+|t|))^2)\)，与 Gamma 的指数衰减合用即可令水平积分趋于零。该部分分式估计也可由在 \(2+it\) 处减去 Hadamard 对数导数式取得，距离高度 \(t\) 超过一的零点的差项按单位高度绝对求和。下面的 Gamma 界保证式 (2) 中的零点和绝对收敛。 [Thorner–Zaman，式 (2.2) 与引理 2.9](https://arxiv.org/html/2208.11123#S2)

新积分线上的余项满足
\[
|I_\chi(y)|\le 200(1+\log q)y^{-1/2}.
\tag{3}
\]
具体地，记 \(r\le q\) 为 \(\chi\) 的导子，\(\mathfrak a\in\{0,1\}\) 为奇偶指标。函数方程在 \(s=-1/2+it\) 给出
\[
-\frac{L'}L(s,\chi)
=\frac{L'}L(1-s,\overline\chi)+\log(r/\pi)
+\tfrac12\psi_\Gamma((s+\mathfrak a)/2)
+\tfrac12\psi_\Gamma((1-s+\mathfrak a)/2),
\]
其中 \(\psi_\Gamma=\Gamma'/\Gamma\)。第一项的绝对值至多为 \(5\)，这由 \(\sum_{n\ge2}(\log n)n^{-3/2}\le(\log 2)2^{-3/2}+\int_2^\infty(\log u)u^{-3/2}\,du<5\) 得出。对 \(\Re z\ge1/4\)，由
\[
\psi_\Gamma(z)=-\gamma+
\int_0^\infty\frac{e^{-u}-e^{-zu}}{1-e^{-u}}\,du
\]
及 \(1/(1-e^{-u})\le1+1/u\) 得 \(|\psi_\Gamma(z)|\le1+20|z-1|\)。若 \((s+\mathfrak a)/2\) 的实部为 \(-1/4\)，用 \(\psi_\Gamma(z)=\psi_\Gamma(z+1)-1/z\)，新增项至多为 \(4\)。因此在新积分线上 \(|L'/L|\le\log q+32+10|t|\)。再用反射公式给出的 \(|\Gamma(1/2+it)|^2=\pi/\cosh(\pi t)\)，直接积分即得 (3)。 [Thorner–Zaman，完备化与函数方程](https://arxiv.org/html/2208.11123#S2.SS1) · [DLMF，Gamma 函数和对数导数](https://dlmf.nist.gov/5.9)

## 低零点、例外零与 Gamma 尾

记 \(L=\log q\)、\(T=3L\)，并使用 Thorner–Zaman 的乘积 \(\mathscr L(s,q)\)，其中包括所有导子不超过 \(q\) 的原始特征。记 \(c_0=1/9.645908801\)。若该乘积有一个落在 \([1-c_0/L,1)\) 的实零 \(\beta_1\)，设 \(\omega=\lambda=(1-\beta_1)L\)。否则设 \(\omega=1\)。零区定理给出至多一个这样的零点，若存在则有
\[
\frac{100}{\sqrt q\,L}\le\lambda\le c_0<1.
\tag{4}
\]
故两种情形均有 \(\omega\ge100/q\)。如果该零点不属于式 (2) 用到的特征族，则该式的主项没有相应的零点修正，这仍符合下文使用 \(\omega\) 的下界。 [Thorner–Zaman，定理 2.6](https://arxiv.org/html/2208.11123#S2.Thmtheorem6)

对 \(|\Im\rho|\le T\) 且不同于上述例外零点的零点，令 \(d=1-\Re\rho\)。由于 \(T\le q^{0.28}\) 且 \(9.645908801\cdot1.28<12.35\)，零区给出
\[
d\ge d_0=\frac1{12.35 L}.
\]
用推论 6.1 统计这样的零点，从其两个上界统一得到
\[
F(d):=\#\{|\Im\rho|\le T:\ 1-\Re\rho\le d,\ \rho\text{ 不计例外零}\}
\le 10^{93}\omega q^{276d}\qquad(d\ge0).
\tag{5}
\]
其中只需统计式 (2) 用及的原始特征，论文中更大的原始特征族也满足上界。对 \(0\le d\le1\)，非例外情形用 \(q\ge10^6\) 将 \(10^{421}q^{127}\) 换成 \(q^{276}\)。有例外零时将 \(10^{466}q^{198}\) 换成 \(q^{276}\)，再用 \(\min\{1,\lambda\}=\lambda\)。定义中严格与非严格的不等式可取单侧极限。对 \(d>1\)，用 \(F(d)=F(1)\)。 [Thorner–Zaman，推论 6.1](https://arxiv.org/html/2208.11123#S6.Thmtheorem1)

对 \(0\le\beta\le1\)，\(|\Gamma(1+\beta+i\gamma)|\le\Gamma(1+\beta)\le1\)，末步是 Gamma 在 \([1,2]\) 上的对数凸性。写 \(v=(\log y)/L\ge3000\)，按 \(d\) 分部积分后，由 (5) 得到低零点在 \(h\Psi(y;q,a)/y\) 内的绝对总贡献至多为
\[
\int_{d_0}^\infty F(d)(\log y)y^{-d}\,dd
\le 10^{93}\omega\,\frac{v}{v-276}\exp\left(-\frac{v-276}{12.35}\right)
<0.002\omega.
\tag{6}
\]
中间的函数在 \(v\ge3000\) 递减，端点的系数小于 \(0.001783\)。例外零若进入式 (2)，其系数绝对值至多为 \(\Gamma(1+\beta_1)\le1\)。因此归一化主项与例外项之和至少为 \(1-y^{-(1-\beta_1)}\ge1-e^{-3000\lambda}\ge\lambda/2\)。最后一步由 \(1-e^{-3000\lambda}\) 在 \(0\le\lambda\le1\) 的凹性得出。无例外项时归一化主项为 \(1\)，所以统一下界为 \(\omega/2\)。

高零点用 Gamma 的积分射线旋转估计。对 \(1\le u\le2\)，将积分射线沿 \(\operatorname{sgn}(t)\) 旋转 \(\pi/3\)，有
\[
|\Gamma(u+it)|\le (\cos(\pi/3))^{-u}\Gamma(u)e^{-\pi|t|/3}
\le4e^{-\pi|t|/3}.
\tag{7}
\]
旋转可在有限扇形内先截断再取极限，因为大圆弧上 \(\Re z\ge|z|/2\)，绕原点的小圆弧积分也趋于零。对每个整数 \(j\ge0\)，原始特征在绝对高度 \([T+j,T+j+1]\) 内的零点总数至多
\[
4q\,\bigl(2\log(q(T+j+1))+4\bigr).
\]
为此，实部至少 \(1/2\) 的零点落在以 \(1\pm i(T+j+1/2)\) 为中心的单位圆内，对应的两个符号各用一次引理 2.9。另一半零点由函数方程的 \(\rho\mapsto1-\overline\rho\) 对称性计入，再对至多 \(q\) 个相关原始特征相加。 [Thorner–Zaman，引理 2.9](https://arxiv.org/html/2208.11123#S2.Thmtheorem9)

将 (7) 与 \(y^{\Re\rho-1}\le1\) 代入，设 \(z=e^{-\pi/3}\)，用 \(\log(T+j+1)\le\log(T+1)+j/(T+1)\) 与几何级数求和，高零点的贡献至多为
\[
16q^{1-\pi}
\left(\frac{2(L+\log(T+1))+4}{1-z}+
\frac{2z}{(T+1)(1-z)^2}\right)
\le 160q^{1-\pi}L
<\frac1{100q}.
\tag{8}
\]
这里 \(\log(3L+1)\le0.28L\)，因其除以 \(L\) 的比值递减，在 \(q=10^6\) 时小于 \(0.272\)。末步由 \(q^{2-\pi}\log q\) 在本区间递减及 \(160(10^6)^{2-\pi}\log(10^6)<0.000313\) 得出。

## 去掉素数幂及端点以外的项

按 \(h/y\) 归一化，主特征的 Euler 因子修正、式 (2) 的平凡零及 (3) 的积分合计绝对值至多为
\[
\frac qy\left(4L+1+\frac{200(1+L)}{\sqrt y}\right)<\frac1{100q}.
\tag{9}
\]
全部真素数幂的权重之和至多为 \(100\sqrt y(\log y)^2\)。确实，对 \(s\ge2\) 有
\[
\sum_{\substack{p^\ell\le s\\\ell\ge2}}\log p
\le 2\sqrt{s}(\log s)^2,
\]
因为指数 \(\ell\) 至多有 \((\log s)/\log2\) 种，每种指数的底数至多有 \(\sqrt s\) 个且 \(\log p\le\log s\)。再按 \(m\le y\) 与 \(2^j y<m\le2^{j+1}y\) 分块。对后者用 \(w(m/y)\le 2^j e^{-2^j}\) 和 \(\log(2^{j+1}y)\le(j+2)\log y\)。所得归一化到 \(\sqrt y(\log y)^2\) 的级数至多为
\[
2+2\sqrt2\sum_{j\ge0}2^{3j/2}e^{-2^j}(j+2)^2<100.
\]
例如前四项之和小于 \(7.451\)，后续项的相邻比不超过 \(0.002\)。因此剔除真素数幂造成的误差至多为
\[
\frac{100q(\log y)^2}{\sqrt y}<\frac1{100q}.
\tag{10}
\]

最后 \(w(u)\le e^{-u/2}\)，且对 \(m>x\) 有 \(\log m\le\log y+m/y\)。将尾和用自 \(x-1\) 起的积分控制，得
\[
\sum_{m>x}\Lambda(m)w(m/y)
\le\int_{x-1}^\infty(\log y+t/y)e^{-t/(2y)}\,dt
\le 8y(\log x+1)x^{-1/2}.
\]
积分控制用到被积函数在该范围递减。它的归一化贡献至多为 \(8q(\log x+1)x^{-1/2}<1/(100q)\)。这些初等数值比较可分别在 \(y=q^{3000}\) 与 \(x=q^{3001}\) 处用递减性核验，然后用 \(\log q\le q\) 控制分子。

于是由 (6)、(8)、(9)、(10) 及端点外尾项，可得
\[
\frac hy\sum_{\substack{p\le x\\p\equiv a\bmod q}}(\log p)w(p/y)
\ge\frac{\omega}{2}-0.002\omega-\frac4{100q}
>\frac{\omega}{4}\ge\frac1{4q}.
\]
每个素数项至多为 \(\log x\)，且 \(h\le q\)，所以得到 (1)。

## 对 A120292 的见证层数

写 \(N_n=\sum_{p\le x}(p+1)-1\)、\(D_n=\prod_{p\le x}(p+1)\)，其中 \(x=p_n\)。对 \(x\ge q^{3001}\)，式 (1) 的下界已经严格大于 \(2\log x/\log q\)。验证时可用 \(x/(\log x)^3\) 递增，再在 \(x=q^{3001}\) 检查 \(q^{2999}>8\cdot3001^3(\log q)^2\)。故 \(v_q(D_n)\ge\pi(x;q,-1)>2\log x/\log q\ge v_q(N_n)\)，该 \(q\) 被完全约去。

若 \(q\ge10^6\) 是某个反例的最小剩余素因子，设 \(j=1+v_q(D_n)\)。由 \(q^{j+2}\le N_n/2<x^2\) 和 \(x<q^{3001}\) 得 \(j\le5999\)。这把需要检查的见证层数降为固定有限层，模数 \(q\) 仍跨越无限范围。

## 四十五亿以内的较早约分端点

**命题。** 设 \(10^6\le q\le4.5\cdot10^9\) 为素数，\(a\bmod q\) 为既约剩余类。对每个实数 \(x\ge q^{381}\)，有
\[
\pi(x;q,a)\ge\frac{x}{200q(\log x)^2}.
\]
因此 \(x=p_n\ge q^{381}\) 时，\(q\nmid a(n)\)。

沿用式 (2) 的 \(y=x/\log x\) 和权函数 \(w(u)=ue^{-u}\)。令 \(L=\log q\) 和 \(v=(\log y)/L\)。由于 \(q/\log q\) 在本范围递增且 \(10^6>381\log(10^6)\)，在 \(x=q^{381}\) 已有 \(y=q^{381}/(381L)>q^{380}\)。故全部所考察的 \(x\) 均满足 \(v\ge380\)。

取 \(T=2L\)，令 \(z=e^{-\pi/3}\)。沿用式 (7) 和单位高度内的零点计数，所有相关原始特征的 Gamma 权重总和至多为
\[
16q\sum_{j\ge0}\bigl(2(L+\log(j+1))+4\bigr)z^j
\le 16q\left(\frac{2L+4}{1-z}+\frac{2z}{(1-z)^2}\right)<70qL .
\]
对 \(|\Im\rho|\le T\) 的非例外零点，Thorner–Zaman 定理 2.6 给出 \(1-\Re\rho\ge 1/[9.64591(L+\log(2L))]\)。所以归一化后低零点的贡献至多为
\[
70qL\exp\left(-\frac{380 L}{9.64591(L+\log(2L))}\right)<0.0171.
\]
为检查最后一个不等式，左式作为 \(L\) 的函数在本范围递增。其对数导数为 \(1+1/L\) 减去 \(380/9.64591\) 乘以 \((\log(2L)-1)/(L+\log(2L))^2\)。后一个分式小于 \(\log(2L)/L^2<0.018\)，所以对数导数为正。在 \(q=4.5\cdot10^9\) 的上端点代入即可。 [Thorner–Zaman，定理 2.6 及引理 2.9](https://arxiv.org/pdf/2208.11123#page=4)

对 \(|\Im\rho|>T\) 则直接用式 (8) 同一几何级数估计，在其中置 \(T=2L\) 并把 \(q^{1-\pi}\) 换为 \(q^{1-2\pi/3}\)。因 \(\log(2L+1)\le0.28L\)，得 \(160q^{1-2\pi/3}L<0.00061\)。这里上界随 \(q\ge10^6\) 递减，代入下端点即可。

例外零若出现在式 (2)，则 \(1-\beta_1\ge100/(\sqrt q\,L^2)\)。主项减去可能的例外项后，归一化下界为
\[
1-y^{-(1-\beta_1)}
\ge 1-\exp\left(-\frac{380\cdot100}{\sqrt q\,L}\right)>0.0251 .
\]
最后一步在 \(q=4.5\cdot10^9\) 核验，其他 \(q\) 的下界更大。无例外项时主项为 \(1\)。

原式 (9)、(10) 与 \(x\) 以外尾项的归一化误差各小于 \(1/(100q)\)。核验时在 \(y=q^{380}\) 或 \(x=q^{381}\) 代入各自单调递减的上界，再使用 \(L\le q\)。因此归一化的素数加权和超过 \(0.0251-0.0171-0.00061-3/(100q)>1/200\)。由每项权重不超过 \(\log x\) 及 \(h\le q\)，得到命题的计数下界。

该下界超过 \(2\log x/L\)。由于 \(x/(\log x)^3\) 递增，只需在 \(x=q^{381}\) 验证 \(q^{380}>400\cdot381^3 L^2\)。所以 \(v_q(D_n)\ge\pi(x;q,-1)>v_q(N_n)\)。相应地，在这个模数范围内，若 \(q\) 是反例的最小剩余素因子，则 \(x<q^{381}\) 且只需考虑见证层数 \(j=1+v_q(D_n)\le759\)。

## 用分圆域相对类数判定首见证

设 \(q\) 为奇素数，\(K=\mathbb Q(\zeta_q)\)，\(K^+=\mathbb Q(\zeta_q+\zeta_q^{-1})\)，以 \(h(K)\) 和 \(h(K^+)\) 表示相应类数。定义 Kummer 比
\[
R(q)=\frac{h(K)/h(K^+)}{2q(q/(4\pi^2))^{(q-1)/4}},
\qquad
H_+(q,x)=\frac{q-1}{2}\sum_{\substack{p\le x\\p\equiv1\bmod q}}\frac1p .
\]
令 \(C(q)=0.142\) 当 \(q\equiv1\bmod4\)，令 \(C(q)=0\) 当 \(q\equiv3\bmod4\)。

**命题。** 假设模 \(q\) 的所有奇 Dirichlet 特征的 \(L\) 函数满足黎曼假设。固定 \(1<\vartheta<2\)，写 \(Y=q^2(\log q)^8\)。若 \(q^\vartheta\le x\le Y\) 且到 \(x\) 为止没有素数 \(p\equiv-1\bmod q\)，则当 \(q\) 充分大时有
\[
\log R(q)\ \ge\
H_+(q,x)+\log\frac{\log(x/q)}{\log(Y/q)}
-C(q)-O_\vartheta\!\left(\frac{(\log\log q)^2}{\log q}\right).
\]
特别地，对固定 \(\delta>0\)，若 \(R(q)<(\vartheta-1)e^{-C(q)-\delta}\)，则对充分大的 \(q\) 已有 \(P_{-1}(q)\le q^\vartheta\)。取 \(\vartheta=3/2\) 时，不含固定余量 \(\delta\) 的阈值分别为 \(e^{-0.142}/2\) 和 \(1/2\)。

相对类数公式给出 \(R(q)=\prod_{\chi(-1)=-1}L(1,\chi)\)，而 \(\zeta_K(s)/\zeta_{K^+}(s)\) 是同一组奇特征的 \(L(s,\chi)\) 之积。对实数 \(s>1\) 展开 Euler 乘积，再用奇特征的正交性，有
\[
\log\frac{\zeta_K(s)}{\zeta_{K^+}(s)}
=\frac{q-1}{2}\sum_{p\ne q}\sum_{m\ge1}
\frac{{\bf1}_{p^m\equiv1\bmod q}-{\bf1}_{p^m\equiv-1\bmod q}}{m p^{ms}} .
\]
取 \(s\downarrow1\) 给出 \(\log R(q)\)。在 \(s=1\) 取对数导数，则得到 Euler–Kronecker 常数之差 \(\gamma_K-\gamma_{K^+}\)，每项的权重改为 \(-\log p/p^m\)。对于 \(p\ne q\)，\(p\equiv\pm1\bmod q\) 恰对应 \(p\) 在 \(K^+\) 中完全分裂。其中 \(p\equiv-1\bmod q\) 的一次素理想在 \(K/K^+\) 中惰性。一般地，若 \(p\) 在 \(K^+\) 中的剩余次数为 \(f\)，惰性对应的是 \(p^f\equiv-1\bmod q\)。当 \(f>1\) 时，这些项只贡献素数幂 \(p^f\)。[相对类数公式及奇特征，见 Kandhil 等第 1 节](https://arxiv.org/html/2402.13829) · [Euler–Kronecker 常数之差](https://arxiv.org/html/2407.09113)

在奇特征黎曼假设下，奇特征的素数定理误差为 \(O(\sqrt t\log^2(qt))\)。取奇特征平均并去掉真素数幂后，得带权素数差
\[
\sum_{p\le t}(\log p)
\bigl({\bf1}_{p\equiv1\bmod q}-{\bf1}_{p\equiv-1\bmod q}\bigr)
\ll\sqrt t\log^2(qt).
\]
因此 \(m=1\) 的差在 \(s=1\) 收敛，且截到 \(Y\) 后的误差乘以 \((q-1)/2\) 至多为 \(O(qY^{-1/2}\log^2(qY))=O((\log q)^{-2})\)。若到 \(x\) 尚无见证，则 \(m=1\) 的正项至少为 \(H_+(q,x)\)，负项只需计 \(x<p\le Y\)。Brun–Titchmarsh 不等式与分部求和给出
\[
\frac{q-1}{2}\sum_{\substack{x<p\le Y\\p\equiv-1\bmod q}}\frac1p
\le \frac{1}{\log(Y/q)}+\int_x^Y\frac{dt}{t\log(t/q)}
=\log\frac{\log(Y/q)}{\log(x/q)}+O((\log q)^{-1}).
\]

只需为真素数幂的负项给出上界。写 \(L=\log q\)。当 \(p^m>q^2\) 时，若 \(p>q\)，按 \(p\) 求和用 \(\sum_{m\ge2}1/(mp^m)\ll p^{-2}\)，若 \(p\le q\)，则每个 \(p\) 的尾和为 \(O(q^{-2})\)。用素数计数上界，归一化后的总贡献为 \(O(1/L)\)。当 \(qL^2<p^m\le q^2\) 时，每个 \(m\) 只有至多 \(m\) 个模 \(q\) 的根，且 \(p<q\)，因为 \(p=q\) 不满足该同余。由 \(m=O(L)\)，归一化后的贡献还是 \(O(1/L)\)。[素数幂分段估计，见 Kandhil 等引理 1 的证明](https://arxiv.org/html/2402.13829)

考虑余下的 \(p^m\le qL^2\)。固定 \(p\) 后，若最小的正指数 \(j\) 满足 \(p^j\equiv-1\bmod q\)，则其余这样的指数至少为 \(3j\)。而 \(p^j\ge q-1\)，所以在此范围内至多一个 \(m\)。若 \(p=2\)，则 \(m\gg L\)，归一化后的贡献为 \(O(1/L)\)。若 \(m=2^e d\) 且 \(d\ge3\) 为奇数，则 \(p^{2^e}+1\) 整除 \(p^m+1\)，并且 \(p^{2^e}+1<q\)。因此 \(p^{2^e}+1\) 整除 \((p^m+1)/q\le L^2+1\)，推出 \(p\le L^2+1\) 和 \(q/p^m\le 2/p\)。又有 \(m\gg L/\log L\)。对每个 \(p\) 唯一的 \(m\) 求和，这些项的归一化贡献为 \(O((\log L)^2/L)\)。

剩下的 \(m=2^e\ge2\) 及奇素数 \(p\) 满足 \(p^m+1=2rq\)。由于 \(p\) 模 \(q\) 的阶是 \(2m\)，有 \(q\equiv1\bmod 2m\)。对奇数逐次平方可得 \(p^m\equiv1\bmod4m\)，故 \(r\equiv1\bmod2m\)。模 \(q\) 的根成对为 \(p,q-p\)，而此范围内 \(p<q/2\)，故每个 \(m\) 至多有 \(m/2\) 项。整数 \(r=1\) 对所有指数合计至多出现一次，贡献至多 \(1/8\)，因为它唯一确定 \(p^m=2q-1\)，且
\[
\frac{q-1}{2m(2rq-1)}\le\frac{1}{4mr}.
\]
当 \(m=2\) 时也可能有 \(r>1\)。此时至多一项，其贡献至多 \(1/40\)，而 \(r=1\) 若在某个 \(m\ge4\) 的指数上出现，至多贡献 \(1/16\)。所以这两种贡献合计至多 \(1/8\)。其余 \(m=2^e\ge4\) 的项按每个 \(m\) 取最小的 \(m/2\) 个允许的 \(r>1\)，得到总常数上界
\[
\frac18+\sum_{e\ge2}\frac{1}{4\cdot 2^e}\sum_{j=1}^{2^{e-1}}\frac{1}{2^{e+1}j+1}
<0.142 .
\]
数值不等式可用 \(2\le e\le5\) 的有理和及尾项 \(\sum_{e\ge6}e/(8\cdot4^e)\) 核对。若 \(q\equiv3\bmod4\)，这些 \(m\) 全部排除。代入上述截断公式即证命题。

同一证明给出多个不同见证的判据。若 \(q\ge5\) 且到 \(x\) 为止至多有 \(J\) 个见证，则每个见证形如 \(2jq-1\)，其中 \(j\ge1\)。这部分负项的归一化贡献至多为 \(\frac14\sum_{j=1}^J 1/j\)。因此，将命题右端再减去此量即可得到至多 \(J\) 个见证时的下界。若 \(\log R(q)\) 低于该下界且差距超过其中的误差项，则至少有 \(J+1\) 个不同见证。

对实际端点 \(x=p_n\in[q^\vartheta,Y]\) 和 \(q\mid N_n\)，可取 \(J=v_q(N_n)-1\)，用上述判据完全约去 \(q\)。若 \(q\) 是一个反例中尚无见证的最小剩余因子，则 \(N_n\ge2q^3\) 及 \(N_n\log N_n<x^2\) 保证 \(x>q^{3/2}\) 对充分大的 \(q\) 成立。在 \(x\le Y\) 时，无见证便要求 \(\log R(q)\ge H_+(q,x)-\log2-C(q)-o(1)\)。已知的 Kummer 比估计还不能排除此不等式。以分别取值于两个剩余类的 Euler 常数替代时，仍需控制从实际端点 \(x\) 开始的素数尾和。 [Kummer 比的已知界](https://arxiv.org/html/2402.13829#ThmThm1) · [单个剩余类的 Euler 常数](https://arxiv.org/html/2406.16547)
