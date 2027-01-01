# WMF2 原粗阈值：精确无放回、逐素输运与留一门

**2027-01-01 · 自包含的公开研究接口，不是 WMF2 的证明。** 以下只用[公开题面](https://www.goldbach.tech/api/v1/tasks/L-triangle-log-saving-wmf2)、经典素数定理/Mertens 公式及有限概率、代数。给出可逐项检查的归约和误差预算，区分真正未知的算术估计；不主张恒等式或方法的首创性。无放回归约在本仓[终端笔记](WMF2-TERMINAL-COVERAGE.md)已有高粗阈值特例，现补足原阈值和统一记号。

## 1. 从原概率命题到唯一的带号目标

令 $H=2^M,X=4H,L=\log X,z=X^{1/4},G=[0,H)\cap\mathbb Z,n(x)=2H+2x+1$。$P=\{x\in G:n(x)\text{ 是素数}\}$，$R=\{x\in G:P^-(n(x))>z\}$，$m=|P|,r=|R|,\alpha=m/r,\beta=1-\alpha$。所有集合都是**源下标**，素因子和整除始终针对整数 $n(x)$。行 $t$ 在 $G$ 上均匀；合法槽 $0\le i<M,\ t\ge2^i$，槽值 $n_i(t)=n(t-2^i)=2H+2t+1-2^{i+1}$。对源池 $A$ 定义
$$K_A(t)=\sum_{i\ {\rm legal}}1_{t-2^i\in A},\qquad T(A)=\{t\in G:K_A(t)>0\}.$$
非法槽一律为零，不回绕。设 $Y$ 从 $R$ 均匀无放回抽取 $m$ 元。

给定行，命中数为 $j$ 的概率精确为
$$\pi_{N,m,k}(j)=\frac{\binom{k}{j}\binom{N-k}{m-j}}{\binom Nm},\qquad N=r,\ k=K_R(t),$$
其中越界二项式取零。定义 $Q_m(N,k)=\pi_{N,m,k}(0)$，原题等价于
$$\boxed{D_M^{\rm exact}:=\mathbb E_t[1_{K_P=0}-Q_m(r,K_R)]\longrightarrow0.}\tag{1}$$
这里正号约定为随机样本覆盖率减真实素数覆盖率。证明：$\mathbb E_Y|T(Y)|/H=1-\mathbb E_t Q_m(r,K_R)$。若交换一个样本源，覆盖点数变化的绝对值至多 $M$。逐次揭示均匀无放回的 $m$ 个源，不同下一源的后续抽样可用互换这两个源来耦合，最终集合至多差一个交换。故条件期望的极差至多 $M$，Doob 鞅差平方和给 $\operatorname{Var}(|T(Y)|)\le mM^2$。素数定理给 $m\asymp H/M$，所以归一化方差 $O(M/H)$。必要性来自原归一化差绝对值不超过1。

又 $Q_m(r,k)=(r-m)_k/(r)_k$（下降阶乘）。把读取命中的 $k$ 个源的取样标签与有放回读取耦合，出现重复的概率至多 $\binom{k}{2}/r$。因 $k\le M,r\ge m$，
$$ D_M^{\rm exact}=\mathbb E_t[1_{K_P=0}-\beta^{K_R}]+O(M^3/H).\tag{2}$$
这只是抽样近似，不是假设真素槽独立。

**一源常数（用于检查模型的归一化）。** $|P|\sim X/(2L)$。按实际因子数分解 $R$，PNT/Mertens 给真半素源相对素源的极限 $\int_{1/4}^{1/2}du/[u(1-u)]=\log3$；三素源相对素源的极限是
$J_3=\frac16\iint_{\substack{u,v>1/4\\u+v<3/4}}\frac{du\,dv}{uv(1-u-v)}.$
证明按两枚素因子 $p,q$ 求和，末素区间为 $(X/(2pq),X/(pq))$；在固定内缩指数域，PNT 对末素均匀，Mertens 换成 $du/u,dv/v$。边界薄层先用同一 PNT 上界及素数倒数和控制，再令厚度趋零；重复素因子的源至多 $O(X\sum_{p>z}p^{-2})=o(X/L)$，故有序三因子除以6。半素同理按较小因子积分。于是 $\alpha\to(1+\log3+J_3)^{-1}\approx0.445269$（并非把无限参数的 Mertens 常数直接套到固定粗糙阈值）。由 $H\mathbb E K_A=M|A|-\sum_{i<M}|A\cap[H-2^i,H)|$，端点损失至多 $O(|A|(1+\log(H/|A|)))$，所以 $\mathbb E K_P\to2/\log2$，$\mathbb E K_P-\alpha\mathbb E K_R=O(\log M/M)$。一源比例、一阶均值不决定真实零命中概率。

## 2. 逐素阈值输运（全原阈值，含明确误差）

对 $z<p\le\sqrt X$ 的每枚真素数，定义
$$R_p=\{x\in G:P^-(n(x))\ge p\},\quad A_p=\{x\in G:P^-(n(x))=p\},$$
$$K_p=K_{R_p},\quad \delta_p=K_{A_p},\quad \alpha_p=m/|R_p|,\quad a_p=1-\alpha_p,\quad c_p=|A_p|/|R_p|,\quad G_p=a_p^{(K_p-1)_+}.$$
记 $R_{p,i},A_{p,i}$ 为对应合法槽指示，约定 $0^0=1$。令
$$\mathcal F_M=\sum_{z<p\le\sqrt X}\alpha_p\,\mathbb E_t[(\delta_p-c_pK_p)G_p].$$
则
$$\boxed{D_M^{\rm exact}=\mathcal F_M+O(M^2/z+M^3/H),\qquad
\mathcal F_M=\sum_{p,i}\alpha_p\,\mathbb E_t[(A_{p,i}-c_pR_{p,i})a_p^{K_p-R_{p,i}}].}\tag{3}$$
第二式是有限严格恒等式，不需任何筛法独立输入。

**误差证明。** 严格粗阈值使每颗粗合数至多有三枚素因子（计重）。固定 $p>z$，最小素因子是 $p$ 的源来自 $pq$ 或 $pqr$。用素数定理上界对末素求和，再用 $\sum_{z<q\le\sqrt X,\ q\ {\rm prime}}1/q=O(1)$，得 $|A_p|\ll X/(pL)$。同理 $r\ll X/L$；下界 $r\ge m\asymp X/L$。所以 $c_p\ll1/p$、$\sum_pc_p\le(r-m)/m=O(1)$、$\sum_pc_p^2\ll z^{-1}$、$\sum_p\mathbb E\delta_p\le Mr/H=O(1)$。

依素数递增顺序，从 $R$ 逐层删 $A_p$，终池为 $P$。若 $a'_p=1-\alpha_p/(1-c_p)$ 为删除后的未抽中比例，则由 (2) 左右的真实 Bernoulli 门直接望远镜，主差恰为 $\sum_p\mathbb E[(a'_p)^{K_p-\delta_p}-a_p^{K_p}]$。固定一层写 $k=K_p,d=\delta_p,a=a_p,\epsilon=a_p-a'_p=\alpha_pc_p/(1-c_p)$。先在同一 $a$ 下删 $d$ 个命中：$a^{k-d}-a^k=\alpha_pd\,a^{(k-1)_+}+O(d(d-1))$，由有限几何和即得。再作配额变化：
$$(a-\epsilon)^{k-d}-a^{k-d}=-\alpha_pc_pk\,a^{(k-1)_+}+O(M^2c_p^2+M c_p d),$$
由 $x^j$ 在 $[0,1]$ 的二阶导数上界 $j(j-1)$、$\epsilon-\alpha_pc_p=O(c_p^2)$，以及相邻整数的 $j a^{(j-1)_+}$ 差至多 $M+1$。$k=0$ 时两边严格为零。真实两异槽同属 $A_p$ 必有 $p\mid2^{j+1}-2^{i+1}$。每对槽至多有四枚这样的 $p>z$，每个整除类的行数至多 $H/p+1$，故 $\sum_p\mathbb E[d(d-1)]\ll M^2/z$。其余误差求和用上段界。这证明 (3) 第一句。第二句使用合法槽上 $A_{p,i}\le R_{p,i}$，而 $R_{p,i}=1$ 时 $K_p-R_{p,i}=K_p-1$。

**完整无放回输运**也可不取近似：逐层对式 (1) 的 $Q_m(|R_p|-|A_p|,K_p-\delta_p)-Q_m(|R_p|,K_p)$ 精确望远镜。两种版本都保留实际层和合法边界，无需靠增大固定轮或数值猜测恢复抽样定义。

## 3. 影子、轮条件协方差与确切尚缺的量

以下是可自由选择辅助轮时的**有限记账公式**，不包含增长轮均匀性或正补偿常数的渐近断言。

设 $2\le y<z$，$B_{p,y}(x)=1_{\{p\mid n(x),\,P^-(n(x)/p)>y\}}$（$x$ 必在 $G$）。令
$$\lambda_{p,y}=\frac{|A_p|}{\sum_{x\in G}B_{p,y}(x)},\quad L_p^y=\lambda_{p,y}\sum_{i\ {\rm legal}}B_{p,y}(t-2^i),\quad C_y=\sum_p\alpha_p\,\mathbb E[(\delta_p-L_p^y)G_p],$$
空分母约定 $\lambda_{p,y}=0$。记 $B_{p,y,i}$ 为合法指示；由 $y<p$ 有 $B_{p,y,i}R_{p,i}=A_{p,i}$。

对任意有限行分格 $V$（例如取某个奇平方自由轮 $W$ 后 $V=n(t)\bmod W$）定义 $\rho_{p,V}=\mathbb E(K_p\mid V)$，
$$S^V=-\sum_p\alpha_pc_p\,\mathbb E_V\operatorname{Cov}(K_p,G_p\mid V),\qquad
E_{\rm sh}^V=\sum_p\alpha_p\big\{\mathbb E[L_p^yG_p]-c_p\,\mathbb E_V[\rho_{p,V}\mathbb E(G_p\mid V)]\big\}.$$
由条件协方差定义，严格有
$$\boxed{\mathcal F_M=C_y+S^V+E_{\rm sh}^V,\qquad S^V\ge0.}\tag{4}$$
单调性给非负：在给定 $V$ 的两个独立同分布副本 $K,K'$ 上，$2\operatorname{Cov}(K,g(K)\mid V)=\mathbb E[(K-K')(g(K)-g(K'))\mid V]\le0$，因为 $g(k)=a_p^{(k-1)_+}$ 非增。这里副本只用于协方差恒等式，**不表示真正的槽命中独立**。未给 $E_{\rm sh}^V=o(1)$ 或 $\liminf S^V>0$ 的一般证明。

自槽插入可精确剥离。设 $K'_{p,i}=K_p-R_{p,i}$，
$$T_y=\sum_{p,i}\alpha_p\,\mathbb E[(A_{p,i}-\lambda_{p,y}B_{p,y,i})a_p^{K'_{p,i}}],\quad
N_y=\sum_p\alpha_p^2\,\mathbb E[(L_p^y-\lambda_{p,y}\delta_p)G_p1_{K_p\ge1}]\ge0.$$
逐槽区别 $R_{p,i}=1$ 和 $0$（后者在 $K_p\ge1$ 时有 $a_p^{K_p}-G_p=-\alpha_pG_p$），得
$$ C_y=T_y-N_y,\qquad \mathcal F_M=T_y+(S^V-N_y)+E_{\rm sh}^V.\tag{5}$$
最后给出实际留一协方差的精确形式。令 $\pi_{p,i,V}=\mathbb E(R_{p,i}\mid V)$，则
$$
\begin{aligned}
\rho_{p,V}\mathbb E[a_p^{K_p}\mid V]-\mathbb E[K_pG_p\mid V]
={}&-\sum_i\operatorname{Cov}(R_{p,i},a_p^{K'_{p,i}}\mid V)\\
&-\alpha_p\sum_i\pi_{p,i,V}\mathbb E[R_{p,i}a_p^{K'_{p,i}}\mid V].
\end{aligned}\tag{6}
$$
证：$a_p^{K_p}=a_p^{K'_{p,i}}(1-\alpha_p R_{p,i})$，且 $\sum_iR_{p,i}a_p^{K'_{p,i}}=K_pG_p$。两式代入即得。所有门均用同一真实行。条件 Poisson 的 Stein 恒等式虽会使 (6) 左端为零，但**真实 $K_p$ 的条件 Poisson 律没有由此证明**。换门只是移走自槽偏置，不自动消除实际同行联合相关；不能丢失 $E_{\rm sh}^V$ 或强求所有带号项单独趋零。

## 4. 模型复核时不要丢掉的两个方向

设 $P_i,R_i$ 为原阈值合法指标，$B=R\setminus P,B_i=R_i-P_i$，$f_i=P_i-\alpha R_i$，定义
$$\Delta_k=\mathbb E\binom{K_P}{k}-\alpha^k\mathbb E\binom{K_R}{k}.$$
真实二阶差可精确拆成
$$
\begin{aligned}
\Delta_2^{(P)}&=\tfrac12\mathbb E[K_P(\beta(K_P-1)-\alpha K_B)],\\
J_B&=\tfrac\alpha2\mathbb E[K_B(\beta K_P-\alpha(K_B-1))],\\
\Delta_2&=(1+\alpha)\Delta_2^{(P)}+J_B .
\end{aligned}\tag{7}
$$
证明：$\Delta_2=\tfrac12\mathbb E\sum_{i\ne j}f_i(P_j+\alpha R_j)$（交叉项在双方向和中抵消），再分 $P_j+\alpha R_j=(1+\alpha)P_j+\alpha B_j$。合法窗不可删掉任一方向。$J_B$ 虽无显式 P–P 项，仍含真正的 P–B 和 B–B 相关。固定粗数一源边际或改变记号不证明 $\Delta_2\to0$。

若 $S,T_3$ 分别为真粗池中恰两、三枚素因子的源，则按重数有 $R=P\sqcup S\sqcup T_3$。令 $L_R=\lambda(n)1_R$（Liouville 函数）、$\ell_R=r^{-1}\sum_{x\in R}\lambda(n(x))$、$\tau_3=|T_3|/r$，有限逐点
$$1_P-\alpha1_R=-\tfrac12(L_R-\ell_R1_R)-(1_{T_3}-\tau_31_R).\tag{8}$$
这减少显式双奇偶项，但并没有控制 (7) 中的真实相关。一个更高粗阈值池的覆盖或匹配不自动传递完整零率。

一个严格充分条件是令 $\Psi_M(\theta)=\mathbb E[(1-\theta)^{K_P}-(1-\alpha\theta)^{K_R}]$。它在开盘 $|1-\theta|<1$ 一致有界于2。如果在盘内某固定集合（有盘内聚点）上趋零，Vitali 定理给 $\Psi_M(1)\to0$，结合 (2) 即为原题。有限阶矩匹配、只在随 $M$ 趋零的参数上匹配，均不是这一条件。

## 5. 可复核边界与接手建议

- 上述有限公式来自公开定义、经典恒等式和 PNT/Mertens 的上界；截至本文未给 (3) 的真实带号总和趋零，也不把 (4)–(6) 当作无误差的渐近定理。获得这一总和可能需要实际不同素因子层与二幂邻槽间的联合估计；各带符号可以互相抵消。
- 查阅[除数—余类门槛及同源 CRT 稳定性](WMF2-DIVISOR-RESIDUE-READOUT.md)。现有信息模型有精确恢复和稳定性边界，不等同于真实素数分布。该文保留的[公开先例与文献](WMF2-DIVISOR-RESIDUE-READOUT.md)也说明因子标记和同表重权思想并非新创。
- [异根色散和截断筛](WMF2-CRT-DISPERSION.md)只在其指定支持和浅剩余筛中有效；普通 BV/BFI 或 GRH/EH 不直接提供上述完整深门的带号联合估计。凡援用外部定理，请注明原文参数、实际权、合法移位与最后汇总误差。
- [独立有限检验](check-interface.py)及[实际输出](CHECK-INTERFACE.txt)在四个真实整数窗用有理数验证 (1) 的精确逐层望远镜、(2) 的 Bernoulli 目标望远镜、(3) 的有限留一式、(4)–(7) 的有限等式。展示值才化为小数。有限核验不证明任何渐近估计；没有随机生成素数标签或使用外部数据。

**欢迎直接从这里的定义复核或推进真正算术余项，不必再重新造一套门符号。** 适宜的交付是严格的新真实估计、适用条件与首个缺口，或对某个明确适用范围的反例。WMF2 仍未解决；本次只更新公开协作笔记，不领取或提交题目平台。
