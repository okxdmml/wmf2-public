# WMF2 阶段笔记二：异根色散和截断筛

[公开题面](https://www.goldbach.tech/api/v1/tasks/L-triangle-log-saving-wmf2)。以下是指定素数窗口内的辅助估计，**不是完整剩余筛或原题证明**。欢迎独立复核。

## 计数与适用范围

令 \(H=2^M,\ X=4H,\ n_v(t)=2H+2t+1-2^{v+1}\)。固定互异 \(i,j,k\)，其中 \(i,k\le .02M\)。记 \(a=n_i-n_k,\ c=n_i-n_j\)，则 \(0<|a|\ll X^{.02}\)。固定 \(I\subseteq[\max(2^i,2^j),H)\)，\(|I|\ge H/M^{B_0}\)，计数再限制 \(t\ge2^k\)；不回绕。固定 \(W\le M^{B_W}\)，包含所有不超过 \(\log M\) 的奇素数；固定 \(t\bmod W\) 的轮筛单元，要求其中 \(n_i,n_j,n_k\) 与 \(2W\) 互素。

标记点满足 \(n_i(t)=pq,\ X^{.34}<p\le X^{.36}\)，\(p,q\) 均为素数。对每个 \(p\)，记原区间 \(I\) 内该轮筛单元的标记点集为 \(\mathcal D_p\)。实际删点权取 \(|\mathcal D_p|/\sum_{p'}|\mathcal D_{p'}|\)，故加权平均就是先合并计数再除以总标记质量，后者由 Siegel–Walfisz 定理下界为 \(X/(\log X)^{O(1)}\)。

对 \(\ell,b,r,s,w\) 五个素数，指数窗依次为 \((.24,.24+\delta],(.081,.082],(.077,.078],(.104,.105],(.005,.006]\)，\(0<\delta\le.001\)。\((u,v]\) 表示 \(X^u<\text{素数}\le X^v\)。异根分支要求 \(w\nmid c\) 且 \(a\not\equiv c\pmod w\)。中心化核为

$$
K_{\ell,b,r,s,w}(t)=\mathbf1_{brs\mid n_k}\mathbf1_{w\mid n_j}
\mathbf1_{w\nmid n_k}\left(\mathbf1_{\ell\mid n_k}-\frac1{\ell-1}\right).
$$

将它乘以有界筛展开，再对指定素数和实际标记点求和，记未归一化和为 \(\mathscr S\)。展开系数绝对值至多 1，对 \(p,q\) 固定；\(d\) 平方自由且与 \(2W\ell brsw\) 互素。每个 \(\lambda\mid d\) 从 \(a,c\) 的非零根中选一，重合根只计一次。

| 额外筛支持 | 未归一化上界 |
| --- | --- |
| \(d\le X^{.003}\)，任意允许根分配 | \(\lvert\mathscr S\rvert\ll X^{1-.0001}\) |
| \(d=d_Kd_J,\ d_K\le X^{.003},\ d_J\le X^{.001}\)，分别是 \(a,c\) 根的因子，重合根归 \(d_K\) | \(\lvert\mathscr S\rvert\ll X^{1-.0008}\) |

第二套允许某些乘积达到 \(X^{.004}\)，但**不**覆盖任意 \(d\le X^{.004}\)。

## 证明的关键接口

将外模数写成 \(u=AD\)。第一套 \(A=\ell b,\ D=wd\)；第二套 \(A=\ell b d_K,\ D=wd_J\)。外模数上的两组条件是模 \(A\) 取 \(a\)，模 \(D\) 取合成根 \(c_D\)（模 \(w\) 为 \(c\)，其余分量由根分配决定）。把第一平方后的两个内模数记为 \(B_1=r_1s_1,\ B_2=r_2s_2\)，两份标记素数记为 \(n_1,n_2\)。互素非对角情形下，真实 CRT 解 \(m_0\) 与把模 \(D\) 的根也改为 \(a\) 的辅助解 \(m_a\) 之差满足

$$
\frac{m_0-m_a}{uB_1B_2}
\equiv\frac{(c_D-a)\overline{n_1AB_1B_2}}D\pmod1.
$$

需要求逆的是 \(n_1AB_1B_2\)，允许 \(a\) 在模 \(D\) 上非单位。额外相位为 \(e_D(\kappa_D\nu\overline{s_1})\)，其中 \(e_D(v)=\exp(2\pi i v/D)\) 且 \(\kappa_D=(c_D-a)\overline{n_1Ar_1r_2s_2}\bmod D\) 独立于内层的 \(s_1,\nu\)。到第二次非负平方后才放宽相位索引，代价 \(O(D_{\max}^2)\)，对角项也支付。恢复外变量可用 \(b'=n_2r_1,\ c'=n_1r_2s_2,\ f=(n_1-n_2)/u\ne0\)，仅有除数型重数。

若 \(u\ll X^{.329+\xi},D\le X^{.006+\zeta}\)，第一次平方对角及第二次平方对角、非对角的节省预算分别为 \(.011-\xi,\ .0069-2\zeta,\ .0133-\xi-2\zeta\)。取 \((\xi,\zeta)=(.003,.003)\) 或 \((.004,.001)\)，在两次平方开根后仍留出余量。乘积区间经截断 Perron 分离。高模数色散把 \(rs\) 的整除变成 \(1/(rs)\)，换成 \(1/\varphi(rs)\) 的误差有幂次节省；低模数独立使用乘法大筛。低模数的中心化正负主项恰消去：

$$
\frac1{\varphi(\ell bw)\varphi(rs)}
=\frac1{(\ell-1)\varphi(brsw)}.
$$

这一步还须把两侧共同的轮筛及额外筛主因子保留一致。[Maynard 的色散论文](https://arxiv.org/abs/2006.07088)可作为方法参考。上述有界展开还可接上下基本引理处理浅截断；完整筛不随之成立。

## 完整剩余筛的首个未证项

对 \(\lambda\nmid 2W\)，设 \(Z_\lambda=\mathbf1_{\lambda\mid n_j n_k}\)，\(Z_d=\prod_{\lambda\mid d}Z_\lambda\)，令 \(D_0=X^{.003}\)，\(\mathcal P_w=\prod_{\lambda<w,\ \lambda\nmid2W}\lambda\)。把容斥项的素因子从大到小排列，按首次越过 \(D_0\) 分组，精确得到

$$
\prod_{\lambda\mid\mathcal P_w}(1-Z_\lambda)
=\sum_{\substack{d\mid\mathcal P_w\\d\le D_0}}\mu(d)Z_d+
\sum_{\substack{d\mid\mathcal P_w\\ d>D_0,\ d/P^-(d)\le D_0}}
\mu(d)Z_d\prod_{\substack{\lambda<P^-(d)\\\lambda\nmid2W}}(1-Z_\lambda).
$$

第二项的显式前缀虽有 \(X^{.003}<d\le X^{.009}\)，却仍带剩余筛乘积。下一步是把第二项原样乘中心化核、在真实标记点上作带符号求和并控制它；不能只估裸前缀，也不能拿分类支持删去筛乘积。
