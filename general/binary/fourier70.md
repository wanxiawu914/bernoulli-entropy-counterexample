# 70 维、每层两位的归一化曲率证书

本稿只核验环面模型的主符号，并明确保留末端的连续噪声。向有限正整数权重和共同参数模型的转移需要另证。全部估计对任意有限截断深度一致，因此不必在非公平参数处假设无限二进制展开有密度。

## 1　模型与结论

取 $d=70$ 和任意整数 $J\ge1$。对每条坐标，独立生成

$$
Y=\frac{Z_1}{4}
   +\sum_{j=2}^J\frac{Z_{j1}+Z_{j2}}{2^{j+1}}
   +U_1+U_2.
$$

所有符号均独立取 $\pm1$，均值为共同参数 $t=2p-1$。两个独立的 $U_i$ 在 $[-2^{-J-1},2^{-J-1}]$ 上均匀，分布不随 $t$ 变动。取 $d$ 份独立坐标组成向量 $Y$。令矩阵 $B$ 的各行为

$$
e_i-e_d\quad(1\le i\le d-2),\qquad
 (1/2,\ldots,1/2,-(d-1)/2).
$$

令 $H(t)$ 为 $BY\bmod1$ 在标准环面上相对于归一 Haar 测度的微分熵，取自然对数。

**结论**　每个有限 $J\ge1$ 均有

$$
\boxed{\qquad H''(0)>1.2\cdot10^{-14}.\qquad} \tag{1}
$$

在本稿中所有导数关于 $t$ 计算。[有理数脚本](check_fourier70.py)和[复核记录](fourier70_run.txt)检验最后的数值边界，不需要穷举高维频率。

## 2　轴函数

在 $\mathbb T_2=\mathbb R/(2\mathbb Z)$ 上用概率测度 $dx/2$，频率 $m$ 的特征标为 $e^{\pi i m x}$。在 $t=0$ 时，每一条从第二层开始的二进制展开加上末端的均匀噪声，恰为 $[-1/4,1/4]$ 上的均匀变量。因此单轴密度为 $1+g$。两个均匀变量的卷积是三角形，平移 $\pm1/4$ 后平均，得到

$$
g(x)=
 \begin{cases}
  1,&0\le x\le 1/4,\\
  2-4x,&1/4\le x\le 3/4,\\
  -1,&3/4\le x\le 1,
 \end{cases}
 \qquad g(-x)=g(x),\quad g(x+1)=-g(x).
$$

特别地

$$
s_k:=\int |g|^k=\frac{k+2}{2k+2},\qquad s:=s_2=\frac23.
$$

对奇数 $m$，令 $c_m=\widehat g(m)$。直接对单轴分布的独立因子相乘，得

$$
c_m=\cos(\pi m/4)\operatorname{sinc}(\pi m/4)^2
     =\frac{4\sqrt2}{\pi^2m^2}\,\sigma_m,
 \qquad \sigma_m=\sqrt2\cos(\pi m/4)\in\{1,-1\}.
$$

这里 $\operatorname{sinc}x=\sin(x)/x$。用 $a_j(m)=\tan(\pi m/2^{j+1})$，定义

$$
\tau_m=a_1(m)+2\sum_{j=2}^J a_j(m),\qquad
 \lambda_m=a_1(m)^2+2\sum_{j=2}^J a_j(m)^2.
$$

在奇数频率处，单轴各比特的特征因子可写成
$\cos(\pi m/2^{j+1})-it\sin(\pi m/2^{j+1})$。
因而在公平点，奇频部分的一阶导 $h$ 的 Fourier 系数为 $-i\tau_m c_m$，二阶导的系数为 $(\lambda_m-\tau_m^2)c_m$。函数 $h$ 为实奇函数。

需要以下三个一致界

$$
\sum_{m\rm\ odd} c_m^2\lambda_m\le \frac53 s,\qquad
 \|h\|_2^2\le6,\qquad \|h\|_4\le6 . \tag{2}
$$

为此先证

$$
s^{-1}\sum_{m\rm\ odd} c_m^2 a_j(m)^2=4^{1-j}. \tag{3}
$$

置 $M=2^{j+1}$。按奇数剩余类 $r\bmod M$ 分组，令 $x=\pi r/M$。有

$$
\sum_{m\equiv r\bmod M}m^{-4}
 =\left(\frac\pi M\right)^4\left(\csc^4x-\frac23\csc^2x\right).
$$

此式可由 $\sum_{k\in\mathbb Z}(z+k)^{-2}=\pi^2\csc^2(\pi z)$ 求两次导数得到，级数在避开整数的紧子区间上逐项可导。后一等式直接对 $[0,1]$ 上的 $e^{2\pi i z y}$ 应用 Parseval 即得。乘以 $\tan^2 x$ 后，括号化为 $\csc^2x+\tfrac13\sec^2x$。奇数剩余类上的 $\csc^2x$ 之和为 $M^2/4$，这是用前述二次幂公式分组并代入 $\sum_{m\text{ 奇}}m^{-2}=\pi^2/4$ 的结果。因 $M/2$ 为偶数，$\sec^2x$ 之和也相同。代回 $c_m^2=32/(\pi^4m^4)$ 即得 (3)。

第一条界由 $1+2\sum_{j\ge2}4^{1-j}=5/3$ 得出。对一个第 $j$ 层比特单独求导，再投影到奇频部分，所得函数记为 $h_j$。式 (3) 给出 $\|h_j\|_2=\sqrt s\,2^{1-j}$。未投影的一阶导密度的绝对值不超过原密度 $1+g$，因为单比特的得分是 $\pm1$。奇频投影等于原函数与其平移 1 的差除以二，所以 $\|h_j\|_\infty\le 1$。由三角不等式，

$$
\|h\|_2\le3\sqrt s,\qquad
 \|h\|_4\le 1+2\sum_{j\ge2}s^{1/4}2^{(1-j)/2}<6 .
$$

这就得到 (2)。

## 3　中心点的高维展开

用 $x\in\mathbb T_2^d$ 作为积分变量。由于 $2B$ 为整矩阵且满行秩，$x\mapsto Bx\bmod1$ 把 Haar 概率测度送到输出环面的 Haar 概率测度。把输出密度及其导数拉回此处，则所保留的频率为

$$
\{2B^\top k:k\in\mathbb Z^{d-1}\}
 =\{m\in\mathbb Z^d:\sum_i m_i=0,\ m_i\text{ 全奇或全偶}\}.
$$

确实，前 $d-2$ 位为 $2k_i+k_{d-1}$，第 $d-1$ 位为 $k_{d-1}$，最后一位由总和决定。这里用到了 $d$ 为偶数。

把公平点的密度、一阶导、二阶导依次写成

$$
1+F,\qquad D,\qquad C+G .
$$

$F,D,G$ 的频率均为全奇，对应系数分别为

$$
f_m=\prod_i c_{m_i},\qquad
 -i\left(\sum_i \tau_{m_i}\right)f_m,\qquad
 \left[\sum_i\lambda_{m_i}-\left(\sum_i\tau_{m_i}\right)^2\right] f_m .
 \tag{4}
$$

$C$ 为全偶频部分。任何非零全偶频都至少有两条非零坐标。单轴每一条非零偶频在中心都是零，只有 $m=2l$ 且 $l$ 为奇数的非零偶频可能有非零一阶导。此时一阶导的模为 $(2/\pi l)^2$，来自第一位求导与后续两个均匀分布的特征因子。若 $m$ 为 4 的倍数，两个相同的后续展开都给出零因子，或末端均匀噪声给出零因子，一阶导必为零。故

$$
C=2b\sum_{i\ne j}\sum_{l\ge1,\ l\text{ 奇}} l^{-4}e^{2\pi i l(x_i-x_j)},\qquad
 b=(2/\pi)^4 . \tag{5}
$$

用 $\int da$ 表示 $\mathbb T_2$ 上的概率积分。保留频率之和为零相当于同时平移再平均。因此

$$
F(x)=\int\prod_i g(x_i+a)\,da,\qquad
 D(x)=\int\sum_i h(x_i+a)\prod_{j\ne i}g(x_j+a)\,da.
 \tag{6}
$$

由 Hölder 得 $\|F\|_\infty\le s_d=:\delta<1$。固定有限截断时，各密度均为有限个有界密度的参数多项式混合，故中心附近可对熵逐项求导。把 $x_1$ 平移 1 会使全奇部分反号而全偶部分不变。对求导公式应用此对称性，得

$$
-H''(0)=\frac12\int C\log(1-F^2)
           +\int G\operatorname{atanh}F
           +\int\frac{D^2}{1-F^2}. \tag{7}
$$

## 4　两项主贡献

定义

$$
U(\theta)=s^{-1}\sum_m c_m^2e^{im\theta},\qquad
 V(\theta)=s^{-1}\sum_m c_m c_{m+2} e^{i(m+1)\theta}.
$$

两和均遍历所有正负奇数。下文 $\theta$ 的积分按 $2\pi$ 周期归一化。函数 $U$ 为实偶函数，且在 $0\le y\le1$ 上有

$$
U(\pi y)=1-6y^2+4y^3.
$$

把右侧偶延拓再作 2 周期延拓，直接分部积分即得奇频系数 $48/(\pi^4 m^4)$ 和偶频系数零。这与 $c_m^2/s$ 一致。记

$$
J_k=\int |U(\theta)|^k\,d\theta=2\int_0^{1/2}(1-6y^2+4y^3)^k\,dy .
$$

所有 $J_k$ 都是有理数。由 Parseval 和总频率约束，

$$
\|F\|_2^2=s^d J_d.
$$

**正主项的上界。** 由 (4) 中的平方项精确相消，得到

$$
\begin{aligned}
 \int GF+\int D^2
 &=\sum_{\sum m_i=0}\left(\sum_i\lambda_{m_i}\right)\prod_i c_{m_i}^2\\
 &\le d\,s^d\frac53 J_{d-1}. \tag{8}
 \end{aligned}
$$

具体地，把总频率约束用 $\theta$ 的积分实现，含 $\lambda$ 的那一轴的绝对值不超过 $5s/3$，其余各轴的乘积绝对值为 $s^{d-1}|U|^{d-1}$。

**负主项的下界。** 对每个正整数 $k$，都有 $\int CF^{2k}\ge0$。为证明此式，将 (6) 中的 $F$ 乘开成 $2k$ 重平移积分。给定各个平移量后，写 $P(x)=\prod_{a}g(x+a)$，乘积包含这 $2k$ 个平移。对 (5) 中每项分别积分，就得到

$$
\left|\int e^{2\pi i l x}P(x)\,dx\right|^2
 \left(\int P(x)\,dx\right)^{d-2}\ge0 .
$$

这里用到 $d$ 为偶数，$x$ 上仍为概率积分。对数级数绝对收敛，故只保留 $k=1,l=1$ 给出上界。固定有序对 $i\ne j$，用 Fourier 系数计算

$$
\int e^{2\pi i(x_i-x_j)}F^2
   =s^d\int |V(\theta)|^2 U(\theta)^{d-2}\,d\theta.
$$

这是因为在第 $i,j$ 轴分别移动两个相反的频率单位，其余轴系数均为平方。

下面证明 $V(\theta)\ge V(0)=12/\pi^3$。由 $c_m$ 的符号，

$$
V(\theta)=\frac{48}{\pi^4}\left[1+
 2\sum_{k\ge1}\frac{(-1)^k\cos(2k\theta)}{(4k^2-1)^2}\right].
$$

在差值 $V(\theta)-V(0)$ 中，奇数项非负，偶数项非正。仅保留第一个奇数项，用 $|\sin(k\theta)|\le k|\sin\theta|$ 和

$$
\sum_{k\ge1,\ k\text{ 偶}}\frac{k^2}{(4k^2-1)^2}
 \le\frac19\sum_{k\ge1,\ k\text{ 偶}}\frac1{k^2}
 =\frac{\pi^2}{216}<\frac19
$$

便得到所需符号。由轴函数的分段式直接积分，
$V(0)=s^{-1}\int g(x)^2\cos(2\pi x)\,dx=12/\pi^3.$
综上，

$$
\frac12\int C\log(1-F^2)
 \le -b\,d(d-1)s^d (12/\pi^3)^2 J_{d-2}. \tag{9}
$$

## 5　四阶和六阶矩

对 $r=2,3$ 都有

$$
\int F^{2r}\le R_r:=s_{2r}^d
 \left[\sum_{j=0}^{k}\binom kj(1-a)^{k-j}a^j\binom{2j}j4^{-j}\right]^r,
 \qquad k=\lfloor d/r\rfloor,\quad a=\frac1{4s_{2r}}.
 \tag{10}
$$

令 $Q_r(v)=\int |g(x)|^r|g(x+v)|^r\,dx$。把 $F^{2r}$ 展开成 $2r$ 重平移积分，先对每一轴积分，得到同一个因子的 $d$ 次方。将 $2r$ 个平移两两分组，对轴积分用 Hölder 的 $r$ 个相同指数，各组分别出现 $Q_r(v)^{1/r}$。各组内平移量之差在 Haar 测度下独立均匀，故

$$
\int F^{2r}\le \left(\int Q_r(v)^{d/r}\,dv\right)^r .
$$

函数 $|g|^r$ 在频率 $2$ 的实 Fourier 系数为

$$
\int |g(x)|^r\cos(2\pi x)\,dx
 =\frac1\pi-\frac12\int_0^1 z^r\cos(\pi z/2)\,dz
 \ge \frac1\pi-\frac1{15}>\frac14 .
$$

这里用了 $z^r\le z^2$ 和 $\cos(\pi z/2)\le1-z^2$，后者由 $\sin(\pi z/4)\ge z/\sqrt2$ 得出。自相关函数 $Q_r$ 的 Fourier 系数均非负，保留一对频率 $\pm2$ 即得

$$
0\le Q_r(v)\le Q_r(0)-\tfrac14\sin^2(\pi v)
 =s_{2r}(1-a+a\cos^2(\pi v)).
$$

将括号的幂 $d/r$ 降到整数 $k$，逐项积分就得到 (10)。

## 6　导数的矩估计

以下步骤控制同一坐标中不同二进制层的交叉项。为避免大频率上的一阶项损失，利用所有频率之和为零来减去一个线性函数。记

$$
L=1+2\sum_{j=2}^J2^{1-j}\le3,\qquad
 \alpha=\frac\pi4 L,\qquad
 b_m=\tau_m-\alpha m,\qquad
 \kappa=\frac94 .
$$

在 (4) 中用 $b_m$ 代替 $\tau_m$ 不改变任何系数。在以下单轴计算中，以 $c_m^2/s$ 为概率取期望，记为 $\mathbb E_*$。有

$$
\mathbb E_*[m^2]=12/\pi^2,\quad
 \mathbb E_*[ma_j(m)]=(3/\pi)2^{1-j},\quad
 \mathbb E_*[b_m^2]\le L^2/4\le\kappa . \tag{11}
$$

第一式直接代入系数。第二式用第 2 节二次幂级数公式求一次导数，

$$
\sum_{m\equiv r\bmod M}m^{-3}
 =\left(\frac\pi M\right)^3\frac{\cos x}{\sin^3x}.
$$

乘以 $\tan x$，同样对奇数剩余类求和即得。第三式利用 $\mathbb E_*\tau_m^2\le L^2$ 及前两式展开平方。

定义 $w_m=\lambda_m-b_m^2$。有逐点界

$$
|w_m|\le90 m^2 . \tag{12}
$$

的确，$|m|\ge3$ 时，对满足 $2^j\le2|m|$ 的 $j\ge2$，角度到正切极点的距离至少为 $\pi/2^{j+1}$，从而 $|a_j(m)|\le 2^{j+1}/\pi$。这些项的绝对值之和小于 $8|m|/3$。余下各角绝对值至多 $\pi/4$，由 $|\tan x|\le4|x|/\pi$ 得尾和小于 2。于是 $\sum_{j\ge2}|a_j(m)|\le10|m|/3$，$|\tau_m|\le7|m|$，
$b_m^2\le(7+3\pi/4)^2m^2<90m^2$，且 $\lambda_m\le 1+2(10|m|/3)^2<90m^2$。当 $|m|=1$ 时由 $\sum_{j\ge2}|a_j(1)|\le1$ 直接成立。

将 $G=G_0+G_1$ 分成同轴与跨轴两项，对应 Fourier 系数为

$$
f_m\sum_i w_{m_i},\qquad -2f_m\sum_{i<j} b_{m_i}b_{m_j}.
$$

这里 $f_m$ 与 (4) 同义，向量下标由上下文区分。以下为充分的上界

$$
\begin{aligned}
 \|G_0\|_2^2&\le B_0:=s^d\left[\frac{90^2d}2+d(d-1)(5/3+\kappa)^2\right],\\
 \|G_1\|_2^2&\le B_1:=2d(d-1)\kappa^2s^d. \tag{13}
 \end{aligned}
$$

先对 $G_0$ 用 Parseval。对单项平方 $w_{m_i}^2$，给定其余频率后 $m_i$ 至多有一种选法，且

$$
w_{m_i}^2c_{m_i}^2\le90^2\,32/\pi^4<90^2s/2.
$$

其余各轴的平方和贡献 $s^{d-1}$。对 $i\ne j$ 项先取绝对值再去掉总频率限制，两条指定坐标各自用 $\mathbb E_*|w_m|\le 5/3+\kappa$。这就得到第一行。对 $G_1$ 的 Parseval 平方和直接去掉总频率限制，由于 $b_m$ 为奇函数，不同坐标独立对称，只有相同无序坐标对的平方留存。代入 (11) 即得第二行。

最后记 $h_*$ 的系数为 $-i b_m c_m$，即 $h_*=h+(\alpha/\pi)g'$，这里 $g'$ 是轴函数关于空间变量的导数。由 (11)、(2) 和 $|g'|\le4$ 得

$$
\|h_*\|_2^2\le s\kappa=3/2,\qquad \|h_*\|_4\le9 .
$$

用 $h_*$ 代替 (6) 中的 $h$ 不改变 $D$。对平移积分用 Jensen，展开四次幂，利用 $h_*$ 奇、$g$ 偶，凡某一坐标的 $h_*$ 出现奇数次都积分为零。仅留下四次项与两对平方项。由于 $\int h_*^2 g^2\le3/2$，有

$$
\int D^4\le B_4:=d\,9^4s_4^{d-1}+3d(d-1)(3/2)^2s_4^{d-2}. \tag{14}
$$

## 7　余项和符号

把 (7) 中的 $G$ 项和 $D$ 项分别减去 (8) 中的对应主项。由

$$
|\operatorname{atanh}x-x|\le |x|^3/[3(1-\delta^2)],\qquad
 (1-x^2)^{-1}-1\le x^2/(1-\delta^2)
$$

在 $|x|\le\delta$ 成立，Cauchy–Schwarz 和 (10)、(13)、(14) 将两个余项的绝对值分别控制为

$$
E_G=\frac{\sqrt{B_0R_3}+\sqrt{B_1R_3}}{3(1-\delta^2)},\qquad
 E_D=\frac{\sqrt{B_4R_2}}{1-\delta^2}.
$$

令 $N=d s^d J_d>0$。合并 (8)、(9)，得到

$$
\frac{-H''(0)}{N}\le
 \frac{5J_{d-1}}{3J_d}
 -(d-1)\left(\frac2\pi\right)^4\left(\frac{12}{\pi^3}\right)^2
 \frac{J_{d-2}}{J_d}
 +\frac{E_G}{N}+\frac{E_D}{N}.
$$

取 $d=70$，[有理数复核](check_fourier70.py)依次给出四项的上界

$$
1.6788096040,\qquad -1.7225992006,\qquad
 0.0206861326,\qquad 0.0189158082 .
$$

四个上界之和小于 $-0.004$。程序对 $J_k$ 直接积分有理多项式，用 Machin 恒等式的交错级数夹住 $\pi$，用整数平方根向上舍入。恢复归一化因子，得到式 (1)。

所有上界均与截断深度 $J$ 无关。若只需要无限层中心的形式二阶量，也可以令 $J\to\infty$ 后在 (4) 中使用绝对收敛的正切尾和。式 (11) 到 (14) 的估计仍然适用。这个形式计算本身不宣称无限层的微分熵在偏离公平点时存在。
