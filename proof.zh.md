# 公平硬币并不总让加权和的熵最大

**Wanxia Wu** · 2026 年 12 月 30 日 · 研究稿

[英文论文](paper/bernoulli-entropy-counterexample.pdf) · [预印本猜想 3.1](https://arxiv.org/abs/2609.05546v2) · [英文总览](README.md)

本文使用生成式 AI 辅助数学推导和撰写，尚未经过外部同行评审。

对 [MathOverflow 514729](https://mathoverflow.net/questions/514729/a-recursive-overlap-construction-of-finite-bernoulli-sum-laws-and-an-entropy-con) 的回答。本文给出一般猜想的一个纯解析存在性证明，不需要程序或预先指定反例长度。另有[全部权重和参数均明确的构造](general/binary/three_points.md)。两条证明可分别阅读。

**定理**　存在有限多个严格递增的正整数 $1=w_1<\dots<w_N$，使得任意两个权重和相等的子集都有相同的元素个数，而独立同分布的 $X_i\sim\operatorname{Bernoulli}(p)$ 满足

$$
H_w(p)=H\left(\sum_{i=1}^N w_iX_i\right),\qquad
 H_w(1/2-s)=H_w(1/2+s)>H_w(1/2)
$$

对某个 $0<s<1/2$ 成立。全文用自然对数。

取 $a_j=1+\sum_{i\le j}w_i$。则 $a_1=2$，且 $a_j$ 严格递增。原题右移的概率为 $1-p$，从零开始编号时，第 $N$ 步的随机位置恰好服从 $\sum_i w_i(1-X_i)$ 的分布。取补仅使概率向量反序，熵不变。因此定理给出的就是原递推的反例。此后可任意严格递增地延长数列。

## 1　为什么对称点的熵仍可能更低

若 $Y$ 是输入串经某个确定映射得到的观测量，$P_t(y)=\Pr(Y=y)$，令 $t=2p-1$。在固定支撑上求导得

$$
-\frac{d^2}{dt^2}H(Y)
 =\sum_y\frac{(P_t'(y))^2}{P_t(y)}+\sum_y P_t''(y)\log P_t(y).
$$

第一项非负，第二项的符号取决于哪些输入被合并。取补对称只保证中心一阶导数为零。以下将安排一种重叠，使负熵的二阶导数严格为负。

先在环面上计算一个符号。后面会把它变成三个参数点上的严格熵差，再把这个差传给正整数加权和。重要的是，最后所有比特都使用同一个 $p$。

## 2　选择两类频率

取充分大的偶数 $d$，置 $D=d-1$。用 $e_i$ 表示 $\mathbb R^d$ 的标准基。令

$$
b_i=e_i-e_d\quad(i<d),\qquad
 B=\left[b_1,\ldots,b_{d-2},\frac12\sum_{i<d}b_i\right],\qquad
 v_i=B^\top e_i .
$$

把 $\mathbb T^D=(\mathbb R/\mathbb Z)^D$ 的频率 $n\in\mathbb Z^D$ 记为 $k=Bn$。其像恰为坐标和为零，且所有坐标都是整数或所有坐标都是半奇整数的向量。两倍末列减去其余列之和给出 $b_{d-1}$，故可得到全部整数向量。再加末列即得到另一类。这些列线性无关，所以标记唯一。

每个方向 $v_i$ 上，第一层取一枚步长 $v_i/2$ 的比特，第 $j\ge2$ 层取四枚步长 $2^{-j}v_i$ 的比特。用 $X-1/2$ 代替 $X$ 只造成固定平移。令 $\ell_1=1,\ell_j=4\ (j\ge2)$。截断到第 $J$ 层的特征函数是

$$
P_{J,t}(k)=\prod_{i=1}^d\prod_{j=1}^J
 \left(\cos\frac{\pi k_i}{2^j}+\mathrm i t\sin\frac{\pi k_i}{2^j}\right)^{\ell_j}.
$$

对每个频率，先在 $t=0$ 取值和前两阶导数，再使 $J\to\infty$。角度绝对可和，因此各极限存在。按这三组系数定义三个傅里叶级数，分别记为

$$
1+h,\qquad l,\qquad j_*+K .
$$

其中 $K$ 只保留二阶导数的非零整数频率。所有环面积分均使用归一化 Haar 测度。此时只计算三个级数，不假设无限层在偏置参数下有密度。

**整数频率。** 非零偶数坐标使某一层出现四个零因子。非零奇数坐标在第一层产生一个零因子。由于各坐标之和为零，非零整数频率至少有两个非零坐标。因而只有一对互为相反数的奇数坐标能留下非零二阶导数。对应的两个第一层因子相乘为 $t^2$。由倍角公式
$\prod_{j\ge2}\cos(\pi x/2^j)=\operatorname{sinc}(\pi x/2)$，其中 $\operatorname{sinc} x=\sin x/x$，得到

$$
\widehat K(m(e_i-e_j))=2\rho m^{-8},\qquad
 \rho=(2/\pi)^8,\quad i\ne j,\quad m=1,3,5,\dots .
 \tag{1}
$$

这里对 $i,j$ 按有序对取值。零频率的三项为 $1,0,0$。

**半奇整数频率。** 写 $r_i=2k_i$，故各 $r_i$ 都是奇整数，且 $\sum_i r_i=0$。定义

$$
a=\frac{32\sqrt2}{\pi^4},\qquad c_r=\frac{\operatorname{sgn}\cos(\pi r/4)}{r^4},
 \qquad
 U=\sum_{i,j}\ell_j\tan\frac{\pi r_i}{2^{j+1}},\quad
 V=\sum_{i,j}\ell_j\tan^2\frac{\pi r_i}{2^{j+1}} .
$$

在这类频率处没有零因子。由余弦乘积和乘积求导，

$$
\widehat h(k)=a^d\prod_i c_{r_i},\quad
 \widehat l(k)=\mathrm i U\widehat h(k),\quad
 \widehat j_*(k)=(V-U^2)\widehat h(k).
 \tag{2}
$$

每个奇整数 $r$ 在第 $j$ 层对应的正切绝对值，若 $j\le\lceil\log_2|r|\rceil$，由到最近极点的距离可界为 $2^j$。在其余层，利用 $|\tan x|\le4|x|/\pi$ 可界为 $2|r|2^{-j}$。因此

$$
|U|=O\left(\sum_i |r_i|\right),\qquad V=O\left(\sum_i r_i^2\right).
$$

以下所有大 $O$ 常数与 $d$ 无关。对固定 $d$，三个级数绝对收敛，因为即使去掉零和限制，$(\sum_i r_i^2)\prod_i |r_i|^{-4}$ 也可求和。由共轭对称，它们为实值。又由奇整数四次幂倒数和，

$$
\|h\|_\infty\le\left(a\sum_{r\ {\rm odd}}|r|^{-4}\right)^d
 =\left(\frac{2\sqrt2}{3}\right)^d=:\eta_d,\qquad
 \|K\|_\infty=O(d^2).
 \tag{3}
$$

此处求和包括正、负奇整数。只需一个小于 1 的底数，也可以用正奇整数部分不超过 $1+3^{-4}+3^{-3}/6$ 直接得出。

## 3　决定符号的项

下面证明

$$
\mathcal F=\int\frac{l^2}{1+h}+\int(j_*+K)\log(1+h)<0.                 \tag{4}
$$

它将在下一节作为负熵二阶导数的极限出现。

记 $\langle\cdot\rangle$ 为圆周平均。以下一维级数都遍历正、负奇整数 $r$。置

$$
Q(\theta)=\sum_r c_r^2 e^{\mathrm i r\theta},\qquad
 C_m(\theta)=\sum_r c_r c_{2m-r} e^{\mathrm i r\theta},\qquad
 W=a^{2d}\langle Q^{d-2}\rangle .
$$

因为 $Q$ 实值，$d-2$ 为偶数且 $Q(0)>0$，所以 $W>0$。$W$ 本身可能非常小，比较时将一直保留这一共同因子。

**第一项的规模。** 取圆周平均恰好选出 $\sum_i r_i=0$ 的组合。对 $s=0,2,4$，

$$
\sum_{k\ {\rm 半奇整数}}|\widehat h(k)|^2\sum_i|r_i|^s
 = d a^{2d}\left\langle Q^{d-2}Q\sum_r |r|^s c_r^2 e^{\mathrm i r\theta}\right\rangle
 =O(dW).
 \tag{5}
$$

最后一步只需对 $Q^{d-2}$ 以外的两个函数分别取绝对值上界。由 (2) 和 Parseval，两个 $U^2$ 项恰好抵消，

$$
\int l^2+\int j_*h=\sum_k V|\widehat h(k)|^2=O(dW).
 \tag{6}
$$

此外 $\|h\|_2^2=O(W)$，$\|l\|_2^2=O(d^2W)$。由
$(\sum_i |r_i|)^4\le d^3\sum_i |r_i|^4$ 和 (5)，
$\|j_*\|_2^2=O(d^4W)$。

**另一个方向的贡献。** 计算 $h^2$ 在 (1) 中各频率上的系数，得

$$
\widehat{h^2}\big(m(e_i-e_j)\big)
 =a^{2d}\big\langle |C_m|^2 Q^{d-2}\big\rangle\ge0 .
 \tag{7}
$$

理由是卷积里两个向量的第 $i$ 个双倍坐标分别为 $r_i,2m-r_i$，第 $j$ 个分别为 $r_j,-2m-r_j$。前者给出 $C_m$，后者由 $c_{-r}=c_r$ 给出其共轭。其余坐标两两相反，各给出 $Q$。圆周平均强制第一个向量的坐标和为零，第二个随之满足。

当 $m=1$ 时，$C_1$ 中 $r=1$ 的一项为 $e^{\mathrm i\theta}$，其余项的绝对值之和至多

$$
2\sum_{j\ge1}(4j^2-1)^{-4}
 \le\frac{2}{81}\sum_{j\ge1}j^{-8}
 \le\frac{2}{81}(1+1/7)<0.04 .
$$

故 $|C_1|>0.96$。只保留 $m=1$ 的 $d(d-1)$ 个有序对，用 (1)、(7) 得

$$
\frac12\int Kh^2\ge \rho(0.96)^2d(d-1)W .                            \tag{8}
$$

**控制其余项。** 频率支撑不相交给出 $\int Kh=0$。对 $|x|\le\eta_d<1/2$，以 $1$ 近似 $1/(1+x)$，以 $x$ 或 $x-x^2/2$ 近似 $\log(1+x)$，三个误差分别不超过 $2|x|,2|x|^2,2|x|^3$。因此

$$
\begin{aligned}
 \mathcal F&=\int l^2+\int j_*h-\tfrac12\int Kh^2+\mathcal R,\\
 |\mathcal R|&\le2\eta_d\big(\|l\|_2^2+\|j_*\|_2\|h\|_2+
                         \|K\|_\infty\|h\|_2^2\big)
              =O(\eta_d d^2 W).
 \end{aligned}
$$

由 (6)、(8) 可知

$$
\frac{\mathcal F}{d^2 W}
 \le O(1/d)-\rho(0.96)^2(1-1/d)+O(\eta_d)<0
$$

对充分大的偶数 $d$ 成立。固定一个这样的 $d$。这就是构造中使凹性失败的原因。相位平方抵消后，式 (6) 只剩与方向数成正比的上界，而来自方向对的式 (8) 中所有贡献同号。

## 4　从符号得到三个真实参数点

对有限的 $J$，在环面和上独立加一个协方差为 $\sigma^2(1-t^2)I_D$ 的中心高斯向量并取模 1，$\sigma>0$。令 $g_{J,\sigma,t}$ 为所得光滑正密度。其傅里叶系数是

$$
P_{J,t}(Bn)e^{-\beta_n(1-t^2)},\qquad
 \beta_n=2\pi^2\sigma^2|n|^2 .
$$

在 $|t|\le1/2$ 时，各比特因子的模至多为 1，单因子导数的绝对值之和不超过 $4\pi\sum_i |k_i|$，二阶导数可用这个界的平方控制。固定 $\sigma$ 时，高斯衰减给出与 $J$ 无关的可求和上界。因此在 $t=0$，令 $J\to\infty$，密度及其前两阶导数都一致收敛。三组极限系数为

$$
e^{-\beta_n}\widehat{1+h},\quad e^{-\beta_n}\widehat l,\quad
 e^{-\beta_n}\big(\widehat j_*+\widehat K+2\beta_n\widehat{1+h}\big).
$$

最后的附加项计入了高斯协方差随 $t$ 的变化。再令 $\sigma\downarrow0$，由绝对可和性和 $x e^{-x}$ 在 $x\ge0$ 上有界，这三组系数在 $\ell^1$ 中收敛到原来三组，因而相应函数一致收敛。

由于 $1+h\ge1-\eta_d>1/2$，式 (4) 中的泛函对上述一致收敛连续。故可先选小的正 $\sigma$，再选大的有限 $J$，使真正的微分熵

$$
\mathcal H(t)=-\int g_{J,\sigma,t}\log g_{J,\sigma,t}
$$

满足 $-\mathcal H''(0)<0$。这是对有限层、已平滑的模型求导。由 Taylor 公式可选定 $0<t_*<1/2$、$\Delta>0$，使

$$
\mathcal D\mathcal H:=
 \tfrac12\{\mathcal H(t_*)+\mathcal H(-t_*)\}-\mathcal H(0)>2\Delta.
 \tag{9}
$$

以下 $\mathcal D$ 始终表示同三个点的这个差。后面的转移仅需比较熵值。

## 5　将辅助高斯和环面全部去掉

取大奇数 $M_1,\ldots,M_D$，在有限群
$G=\prod_{\nu=1}^D\mathbb Z/M_\nu\mathbb Z$ 上做加法。第 $\nu$ 个坐标除以 $M_\nu$ 便嵌入环面。将原来每个步长的各坐标按网格单位取到最近的偶整数。这样 $X-1/2$ 仍给出整数网格点，最后去掉中心化只会平移分布。对固定频率，有限个步长的特征函数乘积趋于 $P_{J,t}$。

为代替高斯，在第 $\nu$ 个坐标加入 $\lfloor2\sigma^2M_\nu^2\rfloor$ 个独立的差 $X-X'$。每对使用两枚独立的同参数比特。该坐标的特征函数乘子为

$$
\left[1-(1-t^2)\sin^2(\pi n_\nu/M_\nu)\right]^{\lfloor2\sigma^2M_\nu^2\rfloor}
 \longrightarrow e^{-2\pi^2\sigma^2(1-t^2)n_\nu^2}.
$$

对最小绝对值频率代表，由 $|\sin(\pi n_\nu/M_\nu)|\ge2|n_\nu|/M_\nu$，上式左边在模数充分大时至多为 $e^{-3\sigma^2 n_\nu^2}$。因此乘积有可求和的高斯上界。

记联合群输出为 $Y_t$。把网格外的频率系数补零，由支配收敛与傅里叶逆变换可知，相对均匀测度的密度 $|G|\Pr(Y_t=x)$ 在网格点上一致逼近 $g_{J,\sigma,t}$。由 $x\log x$ 在有界非负区间上的连续性和黎曼和收敛，

$$
H(Y_t)-\log |G|\longrightarrow \mathcal H(t)
 \qquad(t=0,\pm t_*).
$$

常数 $\log|G|$ 在取差时消失。于是只要所有模数充分大，就有 $\mathcal D H(Y_t)>\Delta$。现在每个输入都是一枚实际的同参数伯努利位。

## 6　用一组严格递增的正整数权重完成证明

独立做 $m$ 份第 5 节的实验，取 $mD$ 个不同的奇素数作模数，全部取在 $[m,2m^2]$ 内。对充分大的 $m$ 总能做到。事实上，记 $\pi_{\rm pr}(x)$ 为素数计数函数，则

$$
\frac{4^k}{2k+1}\le {2k\choose k}\le(2k)^{\pi_{\rm pr}(2k)} .
$$

上界来自每个素数的每个幂在阶乘指数作差时至多贡献 1。取 $k=m^2$，即使去掉所有小于 $m$ 的素数，剩余也超过 $mD$ 个。每份实验中原来的 $d,J,\sigma$ 已固定，附加比特个数为 $O(m^4)$，故总位数 $b=O(m^5)$。

令所有模数的乘积为 $M$。由中国剩余定理，给第 $i$ 个比特取正整数 $1\le u_i\le M$，使它在所属实验的各模坐标上有相应步长，在其余实验中步长为零。令

$$
v_i^*=u_i+(i-1)M,\quad
 V=\sum_{i=1}^b v_i^*X_i,\quad C=1+\sum_i v_i^* .
$$

权重 $v_i^*$ 严格递增。$V\bmod M$ 恰好记录全部独立实验的联合输出，其熵为各份熵之和。商 $\lfloor V/M\rfloor$ 至多有 $1+b(b+1)/2$ 个取值。

再令 $w_1=1,\ w_{i+1}=2(C+v_i^*)$，给首项配一枚新的独立同参数位 $X_0$。最终和值为

$$
S=X_0+2(CK+V),\qquad K=\sum_{i=1}^b X_i .
$$

由奇偶读出 $X_0$，再利用 $V<C$ 读出 $K,V$。故同和子集必同大小。与联合群输出相比，额外信息至多是一个整数商、$K$ 和 $X_0$，其合计熵至多

$$
L_b=\log\!\left(2(b+1)\big(1+b(b+1)/2\big)\right).
$$

在两个偏置点只用联合群输出的熵作下界，在公平点再加上 $L_b$ 作上界。这样全部实验合计只扣一次 $L_b$。得到

$$
\mathcal D H(S)>m\Delta-L_b>0
$$

对充分大的有限 $m$ 成立，因为 $L_b=O(\log m)$。取补使两端的熵相等，取 $s=t_*/2$ 即得定理。证毕。

---

[固定 $d=512$ 的数值界及受限族推论](general/共同参数反例与受限族证明.md) · [另一份带明确偏置点的二进制构造](general/binary/README.md) · [回到英文总览与两项特例的公开仓库](README.md)
