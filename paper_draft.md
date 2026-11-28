# 二维黏性电子模块化通道中的排列依赖非局域流体力学耦合、近邻成对相互作用律与边界滑移诱导反转

**Ordering-Dependent Nonlocal Hydrodynamic Coupling, Nearest-Neighbor Pairwise Interaction Law, and Slip-Induced Polarity Inversion in Modular 2D Viscous Electron Channels**

**程天宇**
（中南大学 粉末冶金研究院，湖南 长沙 410083）

**Tianyu Cheng**
*Powder Metallurgy Research Institute, Central South University, Changsha 410083, China*

---

## 摘要

在电子–电子动量守恒散射主导的二维黏性电子输运体系（如高迁移率封装石墨烯）中，非局域动量扩散破坏了串联几何元件电阻的欧姆可加性。已有研究主要集中于修饰单个弯道或收缩结构的边界形状以降低电阻（几何优化）；本文则系统研究一个互补问题：**在严格固定所有构成模块的几何形状、总面积与周长的前提下，仅改变串联排列次序所引发的排列依赖非局域流体力学耦合（ordering-dependent nonlocal hydrodynamic coupling）**。基于改进型贴体 Taylor–Hood（P2/P1）混合有限元框架——引入针对高曲率强颈尖端（$r_c = 0.01247W$）的喉部–壁面平滑三次加密、grad-div 质量守恒校验、精确绝缘侧壁 P2 欧姆拉普拉斯求解（$D = 0$）及严格弯曲壁面 Navier 滑移边界条件（$\lambda_b = \ell_b/W \in [0, \infty]$）——本文取得了四项核心结果：（1）加密网格在同等自由度下将截面通量误差压低 11–32 倍、彻底消除喉部电势过冲并恢复 $O(h^{3.80})$ 近最优收敛，精确锁定参考构型 A（`M–_–S–S–_–M`）与 B（`S–M–S–M–_–_`）在无滑移极限下的连续值 $\Delta(0) = +0.1148\%$、$\Delta(\infty) = -0.0999\%$ 及过零 Gurzhi 长度 $D^*_\infty = 0.3842 \pm 0.0001$，同时揭示 $D \approx 0.08$ 处无滑移边界层诱导的非单调正峰（$+0.1741\%$）。（2）通过对欧姆耗散做精确方差分解 $\Delta R_{\text{drag}} = \Delta R_{\text{var},u} + \Delta R_{\text{trans},v}$（严格满足一维水力下界差 $\Delta R_{\text{1D}} \equiv 0$），定量证实 A 的欧姆惩罚源于轴向速度剖面非均匀方差（$\Delta R_{\text{var},u} = +0.0439$），而射流准直使横向流速能量差在 $D > 0.11$ 后转负（$\Delta R_{\text{trans},v} = -0.0083$），并与相邻双强颈腔室回流涡（回流通量 $0.688\%$）驱动的黏性减阻 $\Delta R_{\text{visc}} < 0$ 直接竞争。（3）弯曲壁面 Navier 滑移扫描表明，参考几何（$w_M = 0.675W$）下的 I 型符号反转（$R_A > R_B \to R_A < R_B$）仅在强漫反射边界（$\lambda_b < 0.017$）内稳健；随着 $\lambda_b$ 增大，黏性过零边界 $w_M^{\text{visc}}(\lambda_b)$ 向上移动并在临界滑移长度 $\lambda_b^* \approx 0.098$ 处穿越欧姆过零边界 $w_M^{\text{ohm}} = 0.7020W$，从而在 $\lambda_b > 0.098$、$w_M \in (0.7020W, w_M^{\text{visc}})$ 区间涌现出极性相反的 **II 型符号反转**（$R_A < R_B \to R_A > R_B$），且镜面散射极限（$\lambda_b \to \infty$）非但不削弱排列效应，反而将全谱展宽放大至 $12.05\%$。（4）对 `{S, S, M, M, _, _}` 全部 **48 种不等价排列** 的穷举普查发现，50/1128 对构型在欧姆–黏性间发生排序反转，36/1128 对在无滑移–镜面边界间发生排序反转；更为普适的是，全部 48 种排列的电阻谱可由一个仅含 5 个参数的**近邻成对流体力学相互作用模型**以 $R^2 = 0.9971\text{–}0.9991$ 的极高精度定量描述，其耦合比判据 $\mathcal{R}(D, \lambda_b, w_M) \equiv J_{SS}/J_{SM} \lessgtr 3$ 统一解释了 Gurzhi 长度过零、狭窄几何窗口与边界滑移极性翻转三类现象。

**关键词**：二维电子流体力学；Stokes–Brinkman 方程；非局域排列耦合；近邻成对相互作用；Navier 滑移边界；混合有限元；符号反转

---

## Abstract

In two-dimensional viscous electron fluids governed by momentum-conserving electron–electron scattering, nonlocal momentum diffusion breaks simple Ohmic resistance additivity for series geometric constrictions. While previous studies have investigated the optimization of individual channel geometries for reducing electron-flow resistance, here we investigate how the spatial ordering of fixed geometric modules affects the global resistance in a viscous electronic channel. Using an improved body-fitted Taylor–Hood (P2/P1) mixed finite element solver—featuring smooth cubic throat-and-wall mesh clustering for resolving the sharp tip curvature ($r_c = 0.01247W$), grad-div mass-conservation cross-checks, an exact P2 Laplace solver for the insulating-wall Ohmic limit ($D = 0$), and curved-wall Navier slip boundary conditions with dimensionless slip length $\lambda_b = \ell_b/W \in [0, \infty]$—we establish four main results. First, mesh clustering reduces cross-sectional flux errors by $11\text{–}32\times$, eliminates throat pressure overshoots, and restores near-optimal $O(h^{3.80})$ convergence, pinning down the continuum limits of reference layouts A (`M–_–S–S–_–M`) vs. B (`S–M–S–M–_–_`) at $\lambda_b = 0$ and $w_M = 0.675W$ to $\Delta(0) = +0.1148\%$, $\Delta(\infty) = -0.0999\%$, and $D^*_\infty = 0.3842 \pm 0.0001$, alongside a non-monotonic no-slip boundary-layer peak $\Delta_{\max} = +0.1741\%$ at $D \approx 0.08$. Second, an exact Ohmic variance decomposition $\Delta R_{\text{drag}} = \Delta R_{\text{var},u} + \Delta R_{\text{trans},v}$ (with identically vanishing 1D hydraulic bound difference $\Delta R_{\text{1D}} \equiv 0$) demonstrates that the Ohmic penalty in layout A is driven by streamwise profile non-uniformity ($\Delta R_{\text{var},u} > 0$), whereas jet collimation turns transverse flow energy negative ($\Delta R_{\text{trans},v} < 0$) for $D > 0.11$ while cavity-vortex shielding lowers viscous dissipation ($\Delta R_{\text{visc}} < 0$). Third, scanning $\lambda_b \in [0, \infty]$ reveals that Type-I sign reversal ($R_A > R_B \to R_A < R_B$) at $w_M = 0.675W$ is restricted to strongly diffusive boundaries ($\lambda_b < 0.017$); as $\lambda_b$ increases, the viscous zero-contrast boundary $w_M^{\text{visc}}(\lambda_b)$ crosses the Ohmic boundary $w_M^{\text{ohm}} = 0.7020W$ at a critical slip length $\lambda_b^* \approx 0.098$, giving rise to an inverted Type-II sign reversal ($R_A < R_B \to R_A > R_B$) for $\lambda_b > 0.098$ and amplifying the ordering contrast up to $12.05\%$ across permutations in the specular limit ($\lambda_b \to \infty$). Fourth, an exhaustive census of all 48 inequivalent permutations of `{S, S, M, M, _, _}` reveals widespread rank reordering (50/1128 Ohmic-to-viscous pairs; 36/1128 no-slip-to-specular pairs) and demonstrates that a 5-parameter nearest-neighbor pairwise hydrodynamic interaction model captures $R^2 = 0.9971\text{–}0.9991$ of the full 48-state spectrum, unifying all crossover and slip-inversion phenomena through the single dimensionless coupling ratio $\mathcal{R}(D, \lambda_b, w_M) \equiv J_{SS}/J_{SM} \lessgtr 3$.

**Keywords**: 2D electron hydrodynamics; Stokes–Brinkman flow; ordering-dependent nonlocal coupling; nearest-neighbor pairwise interaction; Navier slip boundary condition; mixed finite element method

---

## 1. 引言

在高迁移率六方氮化硼（hBN）封装石墨烯与超洁净二维半导体电子气中，当电子–电子动量守恒散射长度 $\ell_{ee}$ 远小于动量弛豫长度 $\ell_{\text{mr}}$ 与器件特征宽度 $W$ 时，电荷输运进入黏性电子流体力学流区 [1–3]。该流区催生了一系列与经典欧姆输运截然不同的非局域输运现象，包括负非局域电阻与电流回流涡 [4, 5]、窄缩结构的超弹道电导增强 [6, 7]、泊肃叶流场直接成像 [8, 9] 以及微通道黏性耗散的局域探测 [10]。

近年来，二维电子流体的几何调控已成为凝聚态流体力学的重要前沿。在周期或无序势场 [11]、反点超晶格 [12] 以及单弯道与单收缩通道 [13] 中，流道边界几何被证明能够深刻重构电流路径与总耗散。特别是 Estrada-Álvarez 等人（*Phys. Rev. B* **111**, 075401, 2025）[13] 结合二维流体力学模型、玻尔兹曼输运方程（BTE）与形状优化算法，研究了弯道与单收缩通道的边缘曲线优化，指出平滑/“软化”尖锐边缘可在粗糙与镜面边界下显著降低流体力学及弹道区电阻。另一方面，Kiselev 与 Schmalian [14] 从动理学理论指出，二维电子流体的边界条件应由有限滑移长度 $\ell_b$（连接严格无滑移 $\ell_b = 0$ 与完全镜面无应力 $\ell_b \to \infty$）刻画，且真实边界散射性质会显著重塑通道内的流场与阻力分布。

上述前沿工作主要着眼于**单个几何单元的局域边界形状优化**或无限周期阵列。本文则探讨一个互补且具有普遍流体力学意义的问题：**当所有构成模块的局域几何形状、总面积、周长与收缩喉宽完全固定时，仅重排这些模块在串联通道中的空间次序，会对全局电阻产生何种规律性影响？** 在简单一维欧姆电阻网络中，串联次序严格可交换；而在二维 Stokes–Brinkman 流体中，相邻模块间通过剪切层、流线准直与腔室回流涡发生**排列依赖的非局域流体力学耦合（ordering-dependent nonlocal hydrodynamic coupling）**，从而使电阻与排列次序相关，甚至在欧姆与黏性极限间引发电阻大小次序的符号反转。

然而，若仅凭单一特例（如两个构型 A 与 B）在严格无滑移边界与均匀粗网格下的微小对比度（$\sim 0.1\%$）就作出物理论断，存在三方面严峻隐患：（i）高曲率收缩喉部在均匀网格下的质量守恒误差可能超过待分辨信号；（ii）仅比较两个构型无法判断符号反转是否为孤立巧合，也难以提炼出一般性的排列物理律；（iii）严格无滑移条件 $\mathbf{j}|_{\text{wall}} = \mathbf{0}$ 仅代表强漫反射极限，结论对有限滑移长度 $\lambda_b = \ell_b/W$ 的鲁棒性尚不明确。

为此，本文建立了一套经过严格基准校验的改进型贴体 P2/P1 混合有限元（及弯曲壁面 Navier 滑移与精确 $D=0$ 欧姆拉普拉斯）数值框架，依次完成了：（1）喉部–壁面加密网格收敛与连续极限锁定；（2）欧姆耗散的精确横截面方差分解；（3）全滑移区间 $\lambda_b \in [0, \infty]$ 的边界鲁棒性与翻转极性反转研究；（4）全部 **48 种不等价六段排列**的穷举普查与近邻成对流体力学相互作用律提炼。这些定量证据不仅厘清了符号反转的成立条件与局限，而且揭示了模块化黏性通道中高度普适的近邻成对相互作用规律。

---

## 2. 物理模型、边界条件与精确耗散分解

### 2.1 无量纲 Stokes–Brinkman 方程与对称应力形式

在稳态线性响应的二维连续电子流体模型中，面电流密度 $\mathbf{j} = (u, v)$ 与电化学势 $\phi$ 满足归一化 Stokes–Brinkman（Gurzhi）方程与不可压缩条件 [2, 3, 7]：
$$\alpha \mathbf{j} - \nabla \cdot (2\beta\,\varepsilon(\mathbf{j})) + \nabla \phi = \mathbf{0}, \qquad \nabla \cdot \mathbf{j} = 0, \tag{1}$$
其中 $\varepsilon(\mathbf{j}) = \frac{1}{2}(\nabla\mathbf{j} + \nabla\mathbf{j}^T)$ 为对称应变率张量，空间坐标以直通道宽 $W = 1$ 无量纲化，总电流通量归一为 $I = \int_{-h(x)}^{h(x)} u(x,y)\,dy = 1$。无量纲 Gurzhi 长度为 $D = D_\nu / W = \sqrt{\nu\tau_{\text{mr}}}/W$：
- 有限 $D \in (0, \infty)$：$(\alpha, \beta) = (1, D^2)$；
- 纯黏性极限（$D \to \infty$）：按黏性标度重新归一为 $(\alpha, \beta) = (0, 1)$；
- 精确欧姆极限（$D \to 0$）：黏性项消失，对应绝缘侧壁拉普拉斯方程 $\nabla^2\phi = 0$、$\mathbf{j} = -\nabla\phi$、$\partial_n\phi|_{\text{wall}} = 0$。

对于严格无散场，$\nabla\cdot(2\beta\varepsilon(\mathbf{j})) = \beta\nabla^2\mathbf{j}$；但引入弯曲壁面有限滑移边界条件时，**必须采用对称应力形式 $2\beta\varepsilon(\mathbf{j})$**，以保证边界切向牵引力精确对应物理黏性剪应力 $\mathbf{t}\cdot(\boldsymbol{\sigma}\mathbf{n}) = 2\beta\,\mathbf{t}\cdot\varepsilon(\mathbf{j})\mathbf{n}$ [14]。

### 2.2 模块化通道几何与 48 种不等价排列空间

通道总长 $L = 8.4W$，包含左右各长 $3W$ 的直引线（$x \in [0, 3]$ 与 $[5.4, 8.4]$）及中间 6 个等长（$\ell = 0.4W$）串联模块（$x \in [3.0, 5.4]$）。通道上下对称，上壁面半宽为分段 $C^3$ 光滑函数：
$$h(x) = \frac{1 - a_k \sin^4\!\left(\frac{\pi (x - x_k)}{\ell}\right)}{2}, \qquad x \in [x_k, x_{k+1}], \tag{2}$$
其中强收缩模块 `S` 喉宽 $w_S = 0.35W$（$a = 0.65$），中收缩模块 `M` 喉宽 $w_M \in [0.50W, 0.85W]$（参考值 $0.675W$，$a = 1 - w_M/W$），直模块 `_` 宽度 $1.0W$（$a = 0$）。在强颈尖端处，曲率半径极小：
$$h''_{\text{tip}} = 2 a \left(\frac{\pi}{\ell}\right)^2 = 80.19\,W^{-1}, \qquad r_c = \frac{1}{h''_{\text{tip}}} = 0.01247\,W, \qquad \max|h'(x)| = 3.316\ (73.2^\circ). \tag{3}$$

固定模块集合 `{S, S, M, M, _, _}`，共有 $6!/(2!2!2!) = 90$ 种排列。由线性 Stokes–Brinkman 方程的时间反演/Lorentz 互易对称性，左右镜像排列具有严格相等的总电阻；剔除镜像冗余（其中 6 种为左右自对称构型，其余 84 种成对镜像）后，完整的非等价构型空间恰好包含 **$6 + 84/2 = 48$ 种独立排列**。参考对比构型为对称排列 **A**（`M–_–S–S–_–M`）与非对称排列 **B**（`S–M–S–M–_–_`）（图 1a–b）。

### 2.3 弯曲壁面 Navier 滑移边界条件与解析基准

利用上下对称性仅求解上半域 $\Omega^+$（$y \in [0, h(x)]$）：中轴线 $y = 0$ 上 $v = 0$ 且 $\partial_y u = 0$；弯曲上壁面 $\Gamma_{\text{wall}}$（外法向 $\mathbf{n} = (-h', 1)/\sqrt{1+h'^2}$，单位切向 $\mathbf{t} = (1, h')/\sqrt{1+h'^2}$）施加不可穿透与 Navier 有限滑移边界条件 [14]：
$$\mathbf{j} \cdot \mathbf{n} = 0, \qquad 2\,\mathbf{t} \cdot \varepsilon(\mathbf{j})\mathbf{n} = -\frac{1}{\lambda_b}\,(\mathbf{j} \cdot \mathbf{t}), \tag{4}$$
其中 $\lambda_b = \ell_b / W \in [0, \infty]$ 为无量纲滑移长度（$\lambda_b = 0$ 退化为无滑移 $\mathbf{j} = \mathbf{0}$；$\lambda_b \to \infty$ 为完全镜面无应力自由滑移）。入口与出口（$x = 0, L$）施加同一充分发展解析剖面与单位通量 $I = 1$：
$$u_{\text{end}}(z; D, \lambda_b) = \begin{cases} \dfrac{3(1 - z^2 + 4\lambda_b)}{2(1 + 6\lambda_b)}, & D = \infty, \\[6pt] \dfrac{1 - A\cosh(kz)}{1 - A\sinh(k)/k}, & 0 < D < \infty,\ k = \dfrac{1}{2D},\ A = \dfrac{1}{\cosh k + 2\lambda_b k\sinh k}, \end{cases} \tag{5}$$
且当 $\lambda_b \to \infty$ 时退化为均匀柱塞流 $u_{\text{end}}(z) \equiv 1$。对应的任意 $(D, \lambda_b)$ 直通道精确解析电阻为：
$$R_{\text{straight}}(D, \lambda_b) = \begin{cases} \dfrac{12L}{1 + 6\lambda_b}, & D = \infty, \\[6pt] \dfrac{L}{1 - \dfrac{\tanh(k)/k}{1 + 2\lambda_b k\tanh(k)}}, & 0 < D < \infty, \\[6pt] L, & D = 0. \end{cases} \tag{6}$$
归一化总电阻由总输入功率（等于端面电势降 $R_\phi = \bar\phi(0) - \bar\phi(L)$）给出：
$$R = R_{\text{drag}} + R_{\text{visc,bulk}} + R_{\text{slip,wall}} = 2\int_{\Omega^+} \alpha|\mathbf{j}|^2\,dA + 2\int_{\Omega^+} 2\beta|\varepsilon(\mathbf{j})|^2\,dA + 2\int_{\Gamma_{\text{wall}}} \frac{\beta}{\lambda_b}(\mathbf{j}\cdot\mathbf{t})^2\,ds. \tag{7}$$

### 2.4 欧姆耗散的精确方差分解

对任意两个共享相同模块集合的排列 $\pi_1, \pi_2$，其一维水力平均欧姆下界
$$R_{\text{1D}} = \int_0^L \frac{I^2}{2h(x)}\,dx \tag{8}$$
**严格恒等**（$\Delta R_{\text{1D}} \equiv 0$），因此不能仅凭粗略的 Cauchy–Schwarz 不等式直接断言射流集中必然导致更高的欧姆耗散。利用恒等式 $\int_{-h}^h u^2 dy = \frac{I^2}{2h} + \int_{-h}^h \left(u - \frac{I}{2h}\right)^2 dy$，体欧姆耗散可做如下精确三项正交分解：
$$R_{\text{drag}} = \underbrace{\int_0^L \frac{I^2}{2h(x)}\,dx}_{R_{\text{1D}}\text{ (与排列无关)}} + \underbrace{2\int_{\Omega^+} \left(u - \frac{I}{2h(x)}\right)^2 dA}_{R_{\text{var},u}\text{ (轴向剖面非均匀方差)}} + \underbrace{2\int_{\Omega^+} v^2\,dA}_{R_{\text{trans},v}\text{ (横向流速能量)}}, \tag{9}$$
从而任意两排列的欧姆耗散差严格等于：
$$\Delta R_{\text{drag}} = \Delta R_{\text{var}, u} + \Delta R_{\text{trans}, v}. \tag{10}$$
这一精确分解使我们得以直接定量区分轴向速度剖面集中效应与横向流线偏转效应。

---

## 3. 改进型贴体混合有限元方法

采用解析映射 $(x, z) \mapsto (x, y) = (x, z h(x))$ 将物理上半域映至矩形参考域 $[0, L] \times [0, 1]$，在三角形剖分上构建满足 LBB 稳定性的 Taylor–Hood P2/P1 混合元，单元内部使用 7 点 5 阶 Dunavant 求积精确计算 $h(x)$ 与 $h'(x)$。针对均匀网格在强颈尖端（$r_c = 0.01247W$）欠分辨的问题，本工作实现了三项关键数值改进（图 1c–d）：

1. **喉部–壁面平滑三次加密**：每模块纵向 $s \in [-1, 1]$ 经 $t(s) = (1-c_x)s + c_x s^3$（$c_x = 0.72$）向喉部中心聚集（喉部步长缩小至均匀网格的 $0.28\times$）；引线向模块接口以 $c_{\text{lead}} = 0.75$ 平滑加密；横向经 $z = 1 - [(1-c_z)(1-\zeta) + c_z(1-\zeta)^3]$（$c_z = 0.40$）向侧壁加密以同时分辨纯黏性剪切层与小 $D$ 区的 Gurzhi 边界层。所有排列与直通道共用完全一致的参考网格，以保持结构性误差对消。
2. **弯曲壁面 Navier 滑移的精确强–弱耦合实现**：对 $\lambda_b > 0$，先沿弯曲上壁面全部 P2 边界单元用 5 点 Gauss–Legendre 积分装配 1D Robin 摩擦项 $\frac{\beta}{\lambda_b}\int_{\Gamma_{\text{wall}}}(\mathbf{j}\cdot\mathbf{t})(\mathbf{v}\cdot\mathbf{t})\,ds$（其中 $ds = \sqrt{1+h'^2}\,dx$）；随后构造稀疏正交局部旋转矩阵 $R_{\text{rot}}$ 将壁面内节点自由度旋转为局部切/法向 $(j_t, j_n)$，在旋转系统 $\tilde A = R_{\text{rot}}^T A R_{\text{rot}}$ 中强约束 $j_n = 0$ 而保留 $j_t$ 自由求解。
3. **独立质量守恒校验与精确寻根**：支持可选 grad-div 稳定化 $\gamma\beta(\nabla\cdot\mathbf{j}, \nabla\cdot\mathbf{v})$ [15] 进行交叉验证，利用分段二次 Simpson 精确求积计算截面通量与累计流函数 $\psi(x, y)$，并采用 Brent 算法（容差 $10^{-6}$）求解精确过零点 $D^*$。

![图1：通道几何与网格加密对比](figures/fig1_geometry_mesh.png)

**图 1** 模块化通道几何与贴体网格改进。(a) 对称构型 A（`M–_–S–S–_–M`）与 (b) 非对称构型 B（`S–M–S–M–_–_`）；(c) 基线均匀网格（`16×10`，$\Delta x / r_c = 2.00$）与 (d) 改进喉部–壁面加密网格（`16×10`，$\Delta x_{\min} / r_c = 0.56$）在 `S–S` 强颈区域的局部放大对比，橙色圆点标示强喉部尖端曲率中心位置（$r_c = 0.0125W$）。

---

## 4. 数值验证与网格收敛性分析

### 4.1 全 $(D, \lambda_b)$ 直通道基准与能量自洽检验

在 `24×16` 加密网格上对式 (6) 的直通道解析解进行了全参数检验：当 $D = \infty$ 时，从无滑移 $\lambda_b = 0$（$R = 100.8$）经 $\lambda_b = 0.05, 0.2, 1.0$（$77.5385, 45.8182, 14.4000$）直至完全镜面 $\lambda_b = \infty$（$R = 0$），数值解与解析解相对误差均在 $10^{-15}\text{–}10^{-12}$；有限 $D \in [0.04, 5.0]$ 且任意 $\lambda_b \in [0, \infty]$ 的相对误差为 $10^{-15}\text{–}4.5\times 10^{-7}$；$D = 0$ 欧姆极限 $R_{\text{straight}} = 8.4$ 精度达 $1.1\times 10^{-11}$。在弯曲通道构型 A 上，无滑移时体耗散 $R$ 与端面电势降 $R_\phi$ 一致至 $10^{-12}$；有限与自由滑移（$\lambda_b \in (0, \infty]$）下，`36×22` 加密网格的功率平衡相对残差 $|R - R_\phi|/R$ 仅为 $4.9\text{–}6.6\times 10^{-6}$（随网格细化按 $O(h^3)$ 快速趋零），确认弯曲壁面旋转约束与 Robin 积分严格正确。

### 4.2 网格收敛性、电势过冲消除与连续极限锁定

表 1 与图 2 对比了均匀网格、加密网格与 grad-div 稳定化在参考几何（$w_M = 0.675W, \lambda_b = 0$）下的收敛性能。

**表 1：纯黏性极限（$D = \infty$）与欧姆极限（$D = 0$）网格收敛对比（$w_M = 0.675W, \lambda_b = 0$）**

| 离散方案 | 网格 `n×m` | 自由度 $N_{\text{dof}}$ | $R_A$ | $R_B$ | $\Delta$ (%) | $\|\nabla\cdot\mathbf{j}\|_{L^2}$ (A) | 最大通量误差 | $\max\phi$ (A) |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 均匀 P2/P1 | `16×10` | 15,253 | 250.9972 | 251.2203 | -0.08881 | 1.5748 | $4.17\times 10^{-3}$ | +20.35 |
| 均匀 P2/P1 | `24×16` | 35,843 | 250.7233 | 250.9640 | -0.09591 | 0.8709 | $1.46\times 10^{-3}$ | +30.50 |
| 均匀 P2/P1 | `36×22` | 73,193 | 250.4329 | 250.6801 | -0.09859 | 0.4514 | $3.75\times 10^{-4}$ | +24.16 |
| 均匀 P2/P1 | `48×28` | 123,503 | 250.3197 | 250.5688 | -0.09941 | 0.2658 | $1.03\times 10^{-4}$ | +8.49 |
| **加密 P2/P1** | `16×10` | 15,253 | 251.0215 | 251.2689 | -0.09847 | 0.8213 | $3.48\times 10^{-4}$ | +6.60 |
| **加密 P2/P1** | `24×16` | 35,843 | 250.4468 | 250.6950 | -0.09901 | 0.4031 | $9.29\times 10^{-5}$ | +3.54 |
| **加密 P2/P1** | `36×22` | 73,193 | 250.2817 | 250.5314 | -0.09965 | 0.2060 | $2.28\times 10^{-5}$ | +1.60 |
| **加密 P2/P1** | `48×28` | 123,503 | 250.2474 | 250.4974 | -0.09981 | 0.1239 | **$9.16\times 10^{-6}$** | **0.00** |
| **加密 P2/P1** | `64×36` | 212,243 | 250.2345 | 250.4847 | **-0.09988** | **0.0736** | **$3.22\times 10^{-6}$** | **0.00** |
| 加密 + GD ($\gamma=2$) | `48×28` | 123,503 | 250.2523 | 250.5022 | -0.09976 | **0.0914** | **$5.71\times 10^{-6}$** | +4.30 |
| **Richardson 外推** | $\infty$ | $\infty$ | **250.2272** ($p=3.80$) | **250.4775** ($p=3.80$) | **-0.09992** ($p=3.35$) | 0 | 0 | 0 |
| 欧姆 P2 ($D=0$) | `64×36` | 53,517 | **9.630512** | **9.619468** | **+0.11482** | — | — | — |

表 1 与表 2 证实：喉部加密将同等自由度下的最大截面通量误差降低了 **11.3 倍**（`64×36` 进一步降至 $3.22\times 10^{-6}$，降低 **32 倍**），彻底消除了均匀网格在强颈尖端产生的虚假 P1 电势过冲（$\max\phi: +30.5 \to 0.00$），并使绝对电阻的收敛阶由 $O(h^2)$ 恢复至近最优值 $p = 3.80$。在过零区（表 2），加密 `48×28` 与 `64×36` 的通量误差分别降至 $9.4\times 10^{-6}$ 与 $3.3\times 10^{-6}$，首次显著低于 $D=0.38$ 处的对比信号（$1.7\times 10^{-5}$），从而严格确立了无滑移参考几何的精确过零点 **$D^*_\infty = 0.38421 \pm 0.0001$**。

**表 2：过零特征 Gurzhi 长度 $D^*$ 的加密网格收敛与独立校验（$w_M = 0.675W, \lambda_b = 0$）**

| 网格 `n×m` | $\gamma$ | 自由度 $N_{\text{dof}}$ | $\Delta(0.38)$ (%) | $\Delta(0.39)$ (%) | Brent 精确 $D^*$ | $D=0.38$ 通量误差 |
| :---: | :---: | ---: | ---: | ---: | ---: | ---: |
| `24×16` | 0 | 35,843 | +0.002279 | -0.001495 | 0.385980 | $9.38\times 10^{-5}$ |
| `36×22` | 0 | 73,193 | +0.001812 | -0.001968 | 0.384733 | $2.30\times 10^{-5}$ |
| `36×22` | 2 | 73,193 | +0.001908 | -0.001872 | 0.384986 | $1.52\times 10^{-5}$ |
| `48×28` | 0 | 123,503 | +0.001695 | -0.002086 | 0.384422 | $9.44\times 10^{-6}$ |
| `64×36` | 0 | 212,243 | +0.000491 (@0.383) | -0.000269 (@0.385) | **0.384292** | **$3.28\times 10^{-6}$** |
| **外推** | 0 | $\infty$ | — | — | **0.384206 ($p=3.40$)** | 0 |

![图2：网格收敛与误差对比](figures/fig2_convergence.png)

**图 2** 改进型加密混合元的收敛性检验。(a) 纯黏性电阻 $R_A$ 收敛；(b) 最大截面通量误差与 $\|\nabla\cdot\mathbf{j}\|_{L^2}$ 随总自由度的幂律衰减；(c) 纯黏性对比度 $\Delta(D=\infty)$ 收敛至 $-0.0999\%$ 并与既有流函数法对比；(d) 过零特征长度 $D^*$ 收敛至 $D^*_\infty = 0.38421$。

---

## 5. 无滑移流场拓扑、精确方差分解与非单调渡越机制

### 5.1 腔室回流涡结构与分模块耗散转移

在纯黏性无滑移极限下（图 3，`48×28` 加密网格），构型 A 在相邻双强颈 `S–S` 腔室（$x \in [4.07, 4.33]$，涡心 $x = 4.200W, y = \pm 0.330W$）内激发出一对显著的对称回流涡，回流通量占总电流 **$0.688\%$**（$\min u_x = -0.0337$），使中心高速射流在两道强颈之间保持准直。相比之下，构型 B 的强颈被中颈隔开，仅形成三对扁平弱涡，单个回流通量仅为 **$0.200\%\text{–}0.229\%$**（$\min u_x = -0.0180$）。

按模块归并纯黏性耗散（图 4c）可见：单个强颈激发的入口/出口剪切损耗大量溢出至紧邻模块，导致同类模块在 A、B 间的耗散差远大于总电阻差——`2×S` 段差 `+0.28`、`2×M` 段差 `-6.74`、`2×_` 直段差 `+9.35`、`2×Lead` 引线差 `-3.14`，最终相互抵消留下 **`-0.25`（$-0.0998\%$）** 的二阶非加和残余。

![图3：构型A与B的电流场与回流涡](figures/fig3_flow_vortices.png)

**图 3** 纯黏性无滑移极限（$D = \infty$，`48×28` 加密网格）下构型 A 与 B 的归一化电流密度 $|\mathbf{j}|/(I/W)$ 与精确流函数等值线（白色为主流线，红色为 $\psi > 0.5$ 回流涡流线）。

### 5.2 全 $D$ 区间三段式输运与精确方差分解

结合式 (10) 的精确欧姆方差分解（表 3 与图 4a–b），$\Delta(D)$ 跨越 $[0, \infty]$ 的演化揭示出清晰的定量物理图像（所有算例均严格验证 $\Delta R_{\text{1D}} = 0.0\times 10^0$）：

**表 3：全 $D$ 区间精确方差与黏性耗散拆解（`36×22` 加密网格，$w_M = 0.675W, \lambda_b = 0$）**

| $D$ | $\Delta$ (%) | $\Delta R_{\text{drag}}$ | $\Delta R_{\text{var},u}$ (轴向方差差) | $\Delta R_{\text{trans},v}$ (横向能量差) | $\Delta R_{\text{visc}}$ (黏性差) | A 回流通量 (%) |
| :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `0` (拉普拉斯) | **+0.1148** | +0.01104 | **+0.00613** | **+0.00491** | 0 | 0 |
| `0.04` | +0.1558 | +0.01409 | +0.01000 | +0.00409 | +0.00291 | 0.025 |
| `0.08` | **+0.1741** | +0.01797 | +0.01561 | +0.00237 | **+0.00399** | 0.013 |
| `0.12` | +0.1662 | +0.02240 | +0.02314 | **-0.00073** | +0.00237 | 0.152 |
| `0.15` | +0.1482 | +0.02557 | +0.02837 | -0.00280 | **-0.00028** | 0.270 |
| `0.25` | +0.0716 | +0.03222 | +0.03883 | -0.00661 | -0.01268 | 0.496 |
| `0.384` | +0.0003 | +0.03553 | **+0.04385** | **-0.00833** | -0.03539 | 0.600 |
| `0.55` | -0.0432 | +0.03697 | +0.04601 | -0.00905 | -0.07479 | 0.643 |
| `1.00` | -0.0806 | +0.03799 | +0.04753 | -0.00955 | -0.24943 | 0.672 |
| `2.50` | -0.0965 | +0.03837 | +0.04810 | -0.00973 | -1.56033 | 0.682 |
| `inf` | **-0.0997** | 0 | 0 | 0 | -0.24966 | 0.685 |

表 3 澄清了此前粗略定性解释中的两处关键细节：
1. **轴向方差与横向能量的符号分化**：在纯欧姆势流（$D = 0$）中，轴向剖面非均匀性（$\Delta R_{\text{var},u} = +0.00613$，占 $55.5\%$）与横向偏转流（$\Delta R_{\text{trans},v} = +0.00491$，占 $44.5\%$）共同贡献正对比度。但一旦 $D$ 超过 $0.11$，构型 A 中 `S–S` 射流准直开始显著抑制流体在腔室内的横向扩张–再收缩，**导致 $\Delta R_{\text{trans},v}$ 反号为负**（在 $D = 0.384$ 处为 $-0.00833$）；与此同时，射流集中叠加近壁回流将轴向方差差大幅推高至 $\Delta R_{\text{var},u} = +0.04385$（超过横向减项 5 倍以上），这才是净欧姆惩罚 $\Delta R_{\text{drag}} > 0$ 的严格数学来源。
2. **非单调边界层峰值（$D \approx 0.08$）**：在 $0 < D \lesssim 0.14$ 区间，无滑移侧壁建立厚度 $\delta \sim D$ 的薄 Gurzhi 边界层，而腔室回流涡尚处于萌芽期（回流通量 $< 0.15\%$），尚未形成黏性润滑屏蔽，因此 **$\Delta R_{\text{var},u}$、$\Delta R_{\text{trans},v}$ 与 $\Delta R_{\text{visc}}$ 三者同号为正**，推动 $\Delta(D)$ 冲高至非单调正峰 $+0.1741\%$（较欧姆极限高出 $52\%$）。此后随回流涡充分发育（$D > 0.15$），$\Delta R_{\text{visc}} \approx -0.250\,D^2$ 迅速转负并与 $\Delta R_{\text{drag}} \approx +0.0355$ 在 $D^*_\infty = 0.3842$ 处精确抵消。

![图4：欧姆-黏性符号反转机制与方差分解](figures/fig4_crossover_mechanism.png)

**图 4** 欧姆–黏性渡越机制与精确方差分解。(a) $\Delta(D)$ 完整非单调对比曲线；(b) 精确分解 $\Delta R_{\text{tot}} = \Delta R_{\text{var},u} + \Delta R_{\text{trans},v} + \Delta R_{\text{visc}}$（严格满足 $\Delta R_{\text{1D}} \equiv 0$），清晰显示 $\Delta R_{\text{trans},v}$ 在 $D > 0.11$ 后转负而 $\Delta R_{\text{var},u}$ 主导正欧姆惩罚；(c) 纯黏性极限下按模块归并的耗散差重分配。

---

## 6. 弯曲壁面有限滑移长度的鲁棒性与极性反转

如 Kiselev 与 Schmalian [14] 及 Estrada-Álvarez 等人 [13] 所指出，真实石墨烯边缘普遍处于漫反射与镜面散射之间，对应有限滑移长度 $\lambda_b = \ell_b / W$。表 4 与图 5a–b 系统检验了滑移长度从严格无滑移（$\lambda_b = 0$）到完全镜面无应力（$\lambda_b \to \infty$）对序列效应和符号反转的深刻影响。

**表 4：弯曲壁面 Navier 滑移长度 $\lambda_b = \ell_b/W$ 扫描结果（`36×22` 加密网格，$w_M = 0.675W$；右侧两列为 `24×16` 窗口边界）**

| $\lambda_b = \ell_b/W$ | $R_A(\infty)$ | $\Delta(0.08)$ (%) | $\Delta(\infty)$ (%) | $D^*(\lambda_b)$ | A 回流通量 (%) | $w_M^{\text{visc}}(\Delta_\infty=0)$ | 反转类型（相对 $w_M^{\text{ohm}}=0.7020$） |
| :---: | ---: | ---: | ---: | :---: | ---: | :---: | :--- |
| `0.000` | 250.316 | +0.1741 | **-0.0995** | **0.3851** | 0.684 | **0.6702** | I 型 ($+\to -$): $w_M \in [0.670, 0.702]$ |
| `0.005` | 239.822 | +0.1736 | **-0.0859** | **0.4219** | 0.699 | — | I 型 ($+\to -$) |
| `0.010` | 233.459 | +0.1810 | **-0.0553** | **0.5410** | 0.700 | — | I 型 ($+\to -$) |
| `0.020` | 224.937 | +0.2007 | **+0.0251** | 无 | 0.701 | **0.6762** | I 型窗口右移至 $[0.676, 0.702]$ |
| `0.050` | 214.095 | +0.2636* | **+0.2815*** | 无 | 0.686 | **0.6881** | I 型窗口收窄至 $[0.688, 0.702]$ |
| `0.100` | 196.250 | +0.2979 | **+0.6384** | 无 | 0.685 | **0.7027** | **临界翻转点 $\lambda_b^* \approx 0.098$** |
| `0.250` | 177.015 | +0.3468 | **+1.2943** | 无 | 0.702 | **0.7239** | **II 型 ($-\to +$): $w_M \in [0.702, 0.724]$** |
| `1.000` | 156.347 | +0.3813 | **+2.2342** | 无 | 0.739 | **0.7447** | **II 型 ($-\to +$): $w_M \in [0.702, 0.745]$** |
| `inf` (镜面) | 145.145 | +0.3947 | **+2.8774** | 无 | **0.764** | **0.7549** | **II 型 ($-\to +$): $w_M \in [0.702, 0.755]$** |

（注：带 `*` 为 $\lambda_b=0.06$ / `24×16` 对应参考值。）

这一扫描回答了关于边界条件鲁棒性的全部三个核心问题，并揭示了超出预期的物理规律：
1. **固定参考几何下（$w_M = 0.675W$），I 型符号反转对滑移高度敏感**：随 $\lambda_b$ 仅从 $0$ 增至 $0.010$，过零点 $D^*$ 便迅速右移（$0.385 \to 0.541$）；当 $\lambda_b$ 超过极小临界值 $\lambda_{b,c} \approx 0.017$ 时，$\Delta(\infty)$ 转正，该固定几何上的符号反转即告消失。这表明若仅针对单一无滑移几何讨论符号反转，在实验上具有高度脆弱性。
2. **镜面散射极限下序列效应非但不消失，反而剧烈增强**：当 $\lambda_b \to \infty$（完全镜面无应力边界）时，尽管直通道黏性电阻降为零，但弯曲壁面迫使流体产生剧烈的拉伸/压缩应变（$\partial_x u, \partial_y v \ne 0$），构型 A 的纯黏性总电阻仍高达 $145.14$，且 `S–S` 腔室回流涡依然稳固存在（回流通量甚至略增至 $0.764\%$）；同时 $w_M = 0.675W$ 的对比度从 $-0.10\%$ 暴增至 **$+2.88\%$**（在 $w_M = 0.50W$ 处更达 **$+7.90\%$**）！
3. **临界滑移长度 $\lambda_b^* \approx 0.098$ 诱导符号反转极性翻转（Type-I $\to$ Type-II）**：对比图 5b 中的黏性过零边界 $w_M^{\text{visc}}(\lambda_b)$ 与固定不变的欧姆过零边界 $w_M^{\text{ohm}} = 0.7020W$ 可见：
   - **漫反射区（$\lambda_b < 0.098$）**：$w_M^{\text{visc}} < w_M^{\text{ohm}}$，窗口 $w_M \in (w_M^{\text{visc}}, 0.7020)$ 内发生 **I 型符号反转**（欧姆 $R_A > R_B \to$ 黏性 $R_A < R_B$）；
   - **半镜面至完全镜面区（$\lambda_b > 0.098$）**：$w_M^{\text{visc}} > w_M^{\text{ohm}}$，窗口反转至 $w_M \in (0.7020, w_M^{\text{visc}})$ 并持续展宽（镜面极限宽达 $[0.7020, 0.7549]$，比无滑移窗口更宽！），其内部发生极性完全相反的 **II 型符号反转**（欧姆 $R_A < R_B \to$ 黏性 $R_A > R_B$）！

![图5：Navier滑移鲁棒性与相图窗口](figures/fig5_parametric_mid.png)

**图 5** 弯曲壁面 Navier 滑移鲁棒性与 $(w_M, D, \lambda_b)$ 相图。(a) $w_M = 0.675W$ 下对比度 $\Delta$ 随 $\lambda_b$ 的演化，显示 $\lambda_{b,c}\approx 0.017$ 处变号及镜面极限的 $+2.88\%$ 增强；(b) 黏性过零边界 $w_M^{\text{visc}}(\lambda_b)$ 随 $\lambda_b$ 单调上移并在 $\lambda_b^* \approx 0.098$ 处穿越欧姆边界 $w_M^{\text{ohm}} = 0.7020W$，实现 I 型到 II 型符号反转的极性切换；(c)–(d) 无滑移条件下的宽区间 $w_M$ 扫描、反转窗口内精确相边界 $D^*(w_M)$ 及强颈制造公差灵敏度。

---

## 7. 全部 48 种排列普查与近邻成对流体力学相互作用律

为验证排列效应的普遍性并建立一般理论描述，本文在 `24×16` 加密网格上对 `{S, S, M, M, _, _}` 全部 **48 种不等价排列**在 5 个代表流区（$D = 0, 0.08, 0.384, \infty$ 无滑移及 $D = \infty$ 完全镜面）进行了穷举求解（图 6）。

### 7.1 全排列电阻谱展宽与排序反转统计

全谱统计（图 6a–b）揭示了三项一般性规律：
1. **流区与边界条件显著放大排列展宽**：48 种构型总电阻的最大相对展宽（$(R_{\max} - R_{\min})/\bar{R}$）在欧姆极限仅为 **$1.39\%$**（最小 `_MSSM_` = 9.569，最大 `S_MM_S` = 9.703），在无滑移边界层区增至 **$2.31\%$**，在无滑移纯黏性极限跃升至 **$6.19\%$**（最小 `MSSM__` = 243.69，最大 `S_MM_S` = 259.32），而在**镜面纯黏性极限更飙升至 $12.05\%$**（最小 `_MSSM_` = 135.55，最大 `S_MM_S` = 153.02，接近欧姆展宽的 9 倍）。
2. **排序反转是全空间内的系统性现象**：在全部 $\binom{48}{2} = 1128$ 个构型对中，有 **50 对（$4.4\%$）** 在 $D = 0 \to \infty$ 间发生欧姆–黏性排序反转（Spearman $\rho = 0.9838$, Kendall $\tau = 0.9113$），另有 **36 对（$3.2\%$）** 在 $D = \infty$ 下随边界条件从无滑移变为镜面发生排序反转（$\rho = 0.9881$）。值得注意的是，参考对 `M_SS_M` (A) vs `SMSM__` (B)（连同近亲 `MSMS__`、`_MSMS_`）恰为 50 对欧姆–黏性反转构型中双向幅值最均衡的领先对之一。

### 7.2 5 参数近邻成对相互作用模型与普适判据

将每种排列视为包含左右引线接口 `L` 的 8 节点一维链 `L–c_1–c_2–c_3–c_4–c_5–c_6–L`，统计 9 类无向近邻键数 $n_{\alpha\beta}$。由于各模块（`S`, `M`, `_`, `L`）出现次数固定，存在 4 个精确守恒约束，因此以直段 `_` 为背景，独立的近邻相互作用自由度恰好只有 **5 个**（`SS`, `SM`, `MM`, `SL`, `ML`）：
$$R_{\text{NN}}(\pi; D, \lambda_b) = R_0 + J_{SS}\,n_{SS}(\pi) + J_{SM}\,n_{SM}(\pi) + J_{MM}\,n_{MM}(\pi) + J_{SL}\,n_{SL}(\pi) + J_{ML}\,n_{ML}(\pi). \tag{11}$$
对全部 48 种排列的最小二乘拟合结果列于表 5 及图 6c–d。

**表 5：全部 48 种排列的 5 参数近邻成对相互作用模型拟合结果（耦合常数以 $100\,J_{\alpha\beta}/R_0$ 百分数表示）**

| 流区 / 边界条件 | $R^2$ | 相对 RMSE (%) | $J_{SS}$ (%) | $J_{SM}$ (%) | $J_{MM}$ (%) | $J_{SL}$ (%) | $J_{ML}$ (%) | 关键比值 $\mathcal{R} = J_{SS}/J_{SM}$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | :---: |
| 欧姆 ($D=0$) | **0.99747** | 0.0179 | -0.826 | -0.302 | -0.123 | +0.035 | +0.018 | **2.74 ($<3$)** |
| 边界层 ($D=0.08$) | **0.99897** | 0.0191 | -1.389 | -0.508 | -0.214 | +0.039 | +0.020 | **2.73 ($<3$)** |
| 过零区 ($D=0.384$) | **0.99913** | 0.0405 | -3.200 | -1.047 | -0.426 | +0.066 | +0.031 | **3.06 ($\approx 3$)** |
| 无滑移黏性 ($D=\infty, \lambda_b=0$) | **0.99909** | 0.0499 | -3.838 | -1.224 | -0.492 | +0.079 | +0.036 | **3.14 ($>3$)** |
| 镜面黏性 ($D=\infty, \lambda_b=\infty$) | **0.99714** | 0.1598 | -6.356 | -2.870 | -1.535 | +0.362 | +0.240 | **2.21 ($<3$)** |

这一发现构成了本文最具普适性的理论成果：
1. **近邻耦合主导了 $99.7\%\text{–}99.91\%$ 的非加和效应**：横跨欧姆、边界层、无滑移黏性与镜面黏性全部流区，仅 5 个近邻耦合常数即解释了 48 种构型 $R^2 = 0.9971\text{–}0.9991$ 的全部电阻变化，次近邻及更高阶多体耦合残差仅占 $0.02\%\text{–}0.16\%$！
2. **收缩相邻均表现为“吸引/减阻”耦合**：所有收缩–收缩近邻键均满足 $J_{SS} < J_{SM} < J_{MM} < 0$（相邻收缩通过相互流线屏蔽一致降低总电阻，故孤立强颈置于两端的 `S_MM_S` 电阻最高，而收缩抱团的 `MSSM__`/`_MSSM_` 电阻最低），而收缩紧邻长直引线（$J_{SL}, J_{ML} > 0$）则略微增加耗散。
3. **符号反转与滑移极性翻转的统一解析判据**：对比构型 A（`n_SS=1, n_SM=0, n_SL=0, n_ML=2`）与构型 B（`n_SS=0, n_SM=3, n_SL=1, n_ML=0`），由式 (11) 直接得出：
   $$\Delta_{\text{NN}} \approx \big(J_{SS} - 3 J_{SM}\big) + \big(2 J_{ML} - J_{SL}\big) \approx J_{SM}\,\big(\mathcal{R} - 3\big), \qquad \mathcal{R}(D, \lambda_b, w_M) \equiv \frac{J_{SS}}{J_{SM}}. \tag{12}$$
   由于 $J_{SM} < 0$，**全部三类看似独立的现象被统一至单一无量纲耦合比 $\mathcal{R} \lessgtr 3$**：
   - **欧姆–黏性 I 型反转**：随 $D$ 从 $0$ 增至 $\infty$（$\lambda_b=0$），$\mathcal{R}$ 从 $2.74$（$<3 \implies R_A > R_B$）平滑升越 $3.0$ 至 $3.14$（$>3 \implies R_A < R_B$）；
   - **狭窄几何窗口**：$J_{SM}(w_M)$ 随 $w_M$ 迅速变化，故 $\mathcal{R}$ 仅在窄区间 $w_M \in [0.670, 0.702]$ 内跨过整数竞争比 $3$；
   - **边界滑移极性翻转**：引入镜面滑移后，壁面摩擦消除对 `S–M` 屏蔽的增幅远大于对 `S–S` 屏蔽的增幅（$|J_{SM}|$ 增长 $2.34\times$ 而 $|J_{SS}|$ 仅增 $1.66\times$），致使 $\mathcal{R}$ 由 $3.14$ 骤降至 **$2.21 < 2.74$**——低于欧姆比值，从而必然触发 II 型相反极性反转！

![图6：48种排列普查与近邻成对相互作用模型](figures/fig6_48_permutations.png)

**图 6** 全部 48 种不等价排列的穷举普查与近邻相互作用律（`24×16` 加密网格，$w_M = 0.675W$）。(a) 欧姆（$D=0$）与无滑移黏性（$D=\infty$）全谱散点对比（按 $n_{SS}=0, 1$ 分色），标注构型 A、B 与 50 对排序反转；(b) 无滑移与完全镜面（$\lambda_b = \infty$）黏性极限对比，直观呈现 A、B 剧烈反号分离及 36 对边界诱导反转；(c) 5 参数近邻相互作用模型预测与精确 FEM 对比（$R^2 = 0.9991$ 与 $0.9975$）；(d) 归一化近邻耦合常数 $J_{\alpha\beta}/\bar{R}$ 在三流区中的演化。

---

## 8. 实验可观测性与方法局限讨论

1. **制造公差基准与器件设计策略**：对构型 A 在 `36×22` 加密网格上测得的强颈对数灵敏度 $|\partial\ln R/\partial\ln w_S|$ 在欧姆区为 $0.136$、过零区为 $1.058$、无滑移纯黏性区达 **$1.347$**（中颈灵敏度为 $0.098\text{–}0.325$）。这说明若以两枚独立刻蚀器件测量参考几何（$w_M=0.675W$）的 $0.10\%$ 静态差，仅 $0.074\%$ 的喉宽偏差（$1\,\mu\text{m}$ 通道上仅 $0.26\,\text{nm}$）即会淹没信号。然而，结合本文全 48 排列普查与滑移相图，实验可采取两条高信噪比路线：
   - **最大化排列对比信号**：比较极值对 `S_MM_S` 与 `MSSM__`/`_MSSM_`，其在无滑移黏性区即具有 **$6.19\%$** 对比度，在洁净石墨烯高滑移边界下更高达 **$12.05\%$**，较欧姆基线（$1.39\%$）放大 4.5–8.7 倍，可容许 $\sim 1\%$ 级纳米加工公差；
   - **单器件原位分立顶栅重构**：在同一 hBN 封装石墨烯通道上布设六组对称分立顶栅，通过电学切换重构排列次序（完全消除刻蚀偏差），并在温度/浓度扫描中测量 $\Delta(D)$ 跨越 $D^*$ 或边界层正峰的演化。
2. **连续模型的物理适用边界**：本文严格工作在二维线性连续 Stokes–Brinkman 与 Navier 滑移框架内。当强颈喉宽 $w_S$ 与电子–电子散射长度 $\ell_{ee}$ 可比时，弹道–流体力学（Knudsen）过渡、层析输运（tomographic transport）及非线性惯性项可能会修正近邻耦合比 $\mathcal{R}$ 的具体数值；引入动理学玻尔兹曼方程（BTE）直接计算 $J_{SS}/J_{SM}$ 随 Knudsen 数的演化，将是连接连续流体力学与微观散射理论的自然延伸。

---

## 9. 结论

本文通过喉部–壁面加密贴体 P2/P1 混合有限元、弯曲壁面 Navier 滑移求解、精确 $D=0$ 欧姆拉普拉斯求解与全部 48 种六段排列的穷举普查，系统阐明了二维黏性电子模块化通道中的排列依赖非局域流体力学耦合规律：
1. 喉部非均匀加密有效克服了高曲率强颈尖端（$r_c = 0.01247W$）的分辨瓶颈，恢复 $O(h^{3.80})$ 收敛，将无滑移参考几何精确锁定至 $\Delta(0) = +0.1148\%$、$\Delta(\infty) = -0.0999\%$、$D^*_\infty = 0.3842 \pm 0.0001$，并发现 $D \approx 0.08$ 处的无滑移边界层非单调正峰（$+0.1741\%$）。
2. 精确方差分解 $\Delta R_{\text{drag}} = \Delta R_{\text{var},u} + \Delta R_{\text{trans},v}$（$\Delta R_{\text{1D}} \equiv 0$）证实轴向速度剖面非均匀方差是欧姆惩罚的唯一正源（横向能量差在 $D > 0.11$ 后转负），与 `S–S` 腔室回流涡（$0.688\%$ 回流通量）提供的黏性减阻竞争决定过零点。
3. 弯曲壁面 Navier 滑移研究表明，固定几何 $w_M = 0.675W$ 的 I 型反转仅限于强漫反射边界（$\lambda_b < 0.017$），但在临界滑移长度 $\lambda_b^* \approx 0.098$ 处黏性边界穿越欧姆边界，于半镜面至完全镜面区涌现出更宽的 **II 型反极性反转窗口**（镜面极限 $w_M \in [0.7020, 0.7549]$），并将全谱排列展宽放大至 $12.05\%$。
4. 全部 48 种排列的电阻谱高度服从 **5 参数近邻成对流体力学相互作用律**（$R^2 = 0.9971\text{–}0.9991$），其耦合比判据 $\mathcal{R} = J_{SS}/J_{SM} \lessgtr 3$ 为欧姆–黏性反转、窄几何窗口与边界滑移极性翻转提供了统一的解析物理图像。

---

## 参考文献

[1] R. N. Gurzhi, Minimum of resistance in impurity-free conductors, *Sov. Phys. JETP* **17**, 521 (1963); Hydrodynamic effects in solids at low temperature, *Sov. Phys. Usp.* **11**, 255 (1968).
[2] L. Levitov and G. Falkovich, Electron viscosity, current vortices and negative nonlocal resistance in graphene, *Nat. Phys.* **12**, 672 (2016).
[3] A. Lucas and K. C. Fong, Hydrodynamics of electrons in graphene, *J. Phys.: Condens. Matter* **30**, 053001 (2018).
[4] D. A. Bandurin, I. Torre, R. Krishna Kumar, M. Ben Shalom, A. Tomadin, A. Principi, G. H. Auton, E. Khestanova, K. S. Novoselov, I. V. Grigorieva, L. A. Ponomarenko, A. K. Geim, and M. Polini, Negative local resistance caused by viscous electron backflow in graphene, *Science* **351**, 1055 (2016).
[5] A. Aharon-Steinberg, T. Völkl, A. Kaplan, A. K. Pariari, I. Roy, T. Holder, Y. Wolf, A. Y. Meltzer, Y. Myasoedov, M. E. Huber, B. Yan, G. Falkovich, L. S. Levitov, M. Hücker, and E. Zeldov, Direct observation of vortices in an electron fluid, *Nature* **607**, 74 (2022).
[6] R. Krishna Kumar, D. A. Bandurin, F. M. D. Pellegrino, Y. Cao, A. Principi, H. Guo, G. H. Auton, M. Ben Shalom, L. A. Ponomarenko, G. Falkovich, K. Watanabe, T. Taniguchi, I. V. Grigorieva, L. S. Levitov, M. Polini, and A. K. Geim, Superballistic flow of viscous electron fluid through graphene constrictions, *Nat. Phys.* **13**, 1182 (2017).
[7] H. Guo, E. Ilseven, G. Falkovich, and L. S. Levitov, Higher-than-ballistic conduction of viscous electron flows, *Proc. Natl. Acad. Sci. U.S.A.* **114**, 3068 (2017).
[8] J. A. Sulpizio, L. Ella, A. Rozen, J. Birkbeck, D. J. Perello, D. Dutta, M. Ben-Shalom, T. Taniguchi, K. Watanabe, T. Holder, R. Queiroz, A. Principi, A. Stern, T. Scaffidi, A. K. Geim, and S. Ilani, Visualizing Poiseuille flow of hydrodynamic electrons, *Nature* **576**, 75 (2019).
[9] M. J. H. Ku, T. X. Zhou, Q. Li, Y. J. Shin, J. K. Shi, C. Burch, L. E. Anderson, A. T. Pierce, Y. Xie, A. Hamo, U. Vool, H. Zhang, F. Casola, T. Taniguchi, K. Watanabe, P. Kim, A. Yacoby, and R. L. Walsworth, Imaging viscous flow of the Dirac fluid in graphene, *Nature* **583**, 537 (2020).
[10] Z. J. Krebs, W. A. Behn, S. Li, K. J. Smith, K. Watanabe, T. Taniguchi, A. Levchenko, and V. W. Brar, Imaging the breaking of electrostatic dams in graphene for ballistic and viscous fluids, *Science* **379**, 671 (2023).
[11] A. Hui, C. Pozderac, and B. Skinner, Two-dimensional hydrodynamic electron flow through periodic and random potentials, *Phys. Rev. B* **109**, 155145 (2024).
[12] J. Estrada-Álvarez *et al.*, Superballistic conduction in hydrodynamic antidot graphene superlattices, *Phys. Rev. X* **15**, 011039 (2025).
[13] J. Estrada-Álvarez, F. Bermúdez-Mendoza, F. Domínguez-Adame, and E. Díaz, Optimal geometries for low-resistance viscous electron flow, *Phys. Rev. B* **111**, 075401 (2025).
[14] E. I. Kiselev and J. Schmalian, The boundary conditions of viscous electron flow, *Phys. Rev. B* **99**, 035430 (2019).
[15] M. A. Olshanskii, G. Lube, T. Heister, and J. Löwe, Grad-div stabilization and subgrid pressure models for the incompressible Navier–Stokes equations, *Comput. Methods Appl. Mech. Eng.* **198**, 3975 (2009).
[16] C. Taylor and P. Hood, A numerical solution of the Navier–Stokes equations using the finite element technique, *Comput. Fluids* **1**, 73 (1973).

---

## 附录：完整可复现代码与数据清单

全部数值结果、统计拟合与 6 张插图均包含在配套完整代码数据包中（纯 Python 3 + NumPy / SciPy / Matplotlib / threadpoolctl）：
- `mixed_fem_v2.py`：喉部–壁面加密贴体 P2/P1 混合元、grad-div 稳定化与精确 $D=0$ 拉普拉斯求解器；
- `mixed_fem_v3.py`：支持任意 6 段排列、弯曲壁面 Navier 滑移（$\lambda_b \in [0, \infty]$）、全 $(D, \lambda_b)$ 直通道解析基准与精确欧姆方差分解的升级核心求解器；
- `run_study.py` / `scan_window.py`：收敛性对比（至 `64×36`）、Brent 寻根、全 $D$ 扫描、$w_M$ 窗口扫描与制造公差灵敏度计算（输出 `data/study_results.json` 与流场 `data/*.npz`）；
- `run_pre_extensions.py`：欧姆方差分解、弯曲壁面 Navier 滑移扫描与全部 48 种排列穷举普查及近邻成对相互作用拟合（输出 `data/pre_extensions.json`）；
- `make_figures.py` / `make_pre_figures.py`：生成全部 6 张 300 DPI 论文插图（`figures/fig1_geometry_mesh.png` 至 `figures/fig6_48_permutations.png`）。
