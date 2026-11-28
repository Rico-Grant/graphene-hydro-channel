# Ordering-dependent nonlocal hydrodynamic coupling, nearest-neighbor pairwise interaction law, and slip-induced polarity inversion in modular viscous electron channels

**Tianyu Cheng**$^{1,*}$, **Yide Liu**$^{2}$, and **Han Wang**$^{3}$

$^{1}$*Powder Metallurgy Research Institute, Central South University, Changsha 410083, China*
$^{2}$*School of Materials Science and Engineering, Henan University of Science and Technology, Luoyang 471023, China*
$^{3}$*School of Cyber Science and Engineering, Southeast University, Nanjing 211189, China*
$^{*}$*Contact author: cheng.csu.pmri@gmail.com*

---

## Abstract

In ultraclean two-dimensional (2D) conductors where momentum-conserving electron–electron collisions dominate over momentum relaxation, charge transport enters the viscous hydrodynamic regime and breaks the local Ohmic additivity of series resistances. Whereas previous studies have focused on optimizing the local boundary shape of individual bends or constrictions to minimize resistance, here we investigate how permuting the spatial order of *fixed* geometric modules alters the global resistance of a multiconstriction channel. Using a body-fitted Taylor–Hood ($\mathrm{P}_2/\mathrm{P}_1$) mixed finite element framework—enhanced by smooth cubic throat-and-wall mesh clustering that resolves the sharp constriction tip curvature ($r_c = 0.01247W$), grad-div stabilization cross-checks, an exact $\mathrm{P}_2$ Laplace solver for the insulating-wall Ohmic limit ($D = 0$), and curved-wall Navier slip boundary conditions with dimensionless slip length $\lambda_b = \ell_b/W \in [0,\infty]$—we establish four main results for six-segment channels built from two strong constrictions (`S`, $0.35W$), two medium constrictions (`M`, $w_M$), and two straight segments (`_`, $1.0W$). First, mesh clustering reduces cross-sectional flux errors by $11\text{–}32\times$, eliminates throat pressure overshoots, and restores near-optimal $O(h^{3.80})$ energy convergence, pinning down the no-slip continuum limits of reference layouts A (`M–_–S–S–_–M`) and B (`S–M–S–M–_–_`) at $w_M = 0.675W$ to $\Delta(0) = +0.1148\%$, $\Delta(\infty) = -0.0999\%$, and an exact zero-crossing Gurzhi length $D^*_\infty = D_\nu^*/W = 0.3842 \pm 0.0001$, preceded by a non-monotonic Gurzhi boundary-layer peak $\Delta_{\max} = +0.1741\%$ at $D \approx 0.08$. Second, an exact orthogonal decomposition of the Ohmic drag, $\Delta R_{\mathrm{drag}} = \Delta R_{\mathrm{var},u} + \Delta R_{\mathrm{trans},v}$ (with identically vanishing 1D hydraulic bound difference $\Delta R_{\mathrm{1D}} \equiv 0$), proves that the Ohmic penalty in layout A stems solely from axial velocity variance ($\Delta R_{\mathrm{var},u} > 0$), whereas jet collimation across the adjacent `S–S` cavity turns the transverse flow energy negative ($\Delta R_{\mathrm{trans},v} < 0$) for $D > 0.11$ while cavity-vortex shielding ($0.688\%$ recirculation flux) lowers viscous shear dissipation ($\Delta R_{\mathrm{visc}} < 0$). Third, scanning $\lambda_b \in [0,\infty]$ reveals that Type-I sign reversal ($R_A > R_B \to R_A < R_B$) at $w_M = 0.675W$ survives only for strongly diffusive edges ($\lambda_b < \lambda_{b,c} = 0.0171$); as $\lambda_b$ increases, the viscous zero-contrast boundary $w_M^{\mathrm{visc}}(\lambda_b)$ crosses the Ohmic boundary $w_M^{\mathrm{ohm}} = 0.7020W$ at a critical slip length $\lambda_b^* = 0.0969$, inducing an inverted Type-II sign reversal ($R_A < R_B \to R_A > R_B$) for partially to fully specular boundaries ($\lambda_b > \lambda_b^*$) and amplifying permutation contrast up to $12.05\%$ in the specular limit. Fourth, an exhaustive census of all 48 inequivalent permutations of `{S, S, M, M, _, _}` demonstrates that a five-parameter nearest-neighbor pairwise hydrodynamic interaction Hamiltonian captures $R^2 = 0.9971\text{–}0.9991$ of the entire resistance spectrum across all transport and slip regimes, unifying the $D$-crossover, narrow geometric window, and slip-induced polarity switch via the leading-order coupling ratio $\mathcal{R}(D,\lambda_b,w_M) \equiv J_{SS}/J_{SM} \lessgtr 3$.

---

## I. Introduction

In high-mobility two-dimensional (2D) electron systems—most notably hexagonal boron nitride (hBN)-encapsulated graphene, $\mathrm{GaAs/AlGaAs}$ quantum wells, and delafossite metals—momentum-conserving electron–electron (e–e) scattering can outpace momentum relaxation from impurities, phonons, and Umklapp processes over an intermediate temperature window [1–4]. When the e–e mean free path $\ell_{ee}$ satisfies $\ell_{ee} \ll W \lesssim \ell_{\mathrm{mr}}$, where $W$ is the channel width and $\ell_{\mathrm{mr}}$ is the momentum-relaxing mean free path, collective electron motion is governed by continuum viscous hydrodynamics (the Stokes–Brinkman or Gurzhi equations). Over the past decade, hallmark signatures of viscous electron flow have been established experimentally, including negative nonlocal resistance and current whirlpools [5–7], superballistic conductance through point contacts and constrictions [8, 9], direct spatial imaging of Poiseuille parabolic profiles [10, 11], and local visualization of electrostatic dams in ballistic-to-viscous crossovers [12].

Geometry plays a decisive role in viscous electronic transport because momentum diffuses nonlocally across transverse and longitudinal scales set by $W$ and the Gurzhi length $D_\nu = \sqrt{\nu \tau_{\mathrm{mr}}}$ (with kinematic viscosity $\nu$ and momentum-relaxation time $\tau_{\mathrm{mr}}$). Recent theoretical and experimental studies have explored how smooth periodic or random potential landscapes channelize hydrodynamic current along percolating contours [13], how graphene antidot superlattices bend trajectories to enhance superballistic conduction [14], and how local shape optimization—specifically softening sharp corners in elbows and single constrictions—reduces resistance in both hydrodynamic and ballistic regimes [15]. Concurrently, kinetic derivations by Kiselev and Schmalian [16] established that boundary scattering at realistic sample edges must be parameterized by a finite Navier slip length $\ell_b$, interpolating between strongly diffusive etched edges ($\ell_b \lesssim \ell_{ee} \ll W$, near no-slip) and smooth gate-defined edges ($\ell_b \gg \ell_{ee}$, approaching the no-stress specular limit).

Previous geometric studies have thus primarily addressed *geometry optimization* of individual elements or periodic superlattices, wherein local boundary curvature and conducting area are modified to lower resistance [14, 15]. Here, we investigate a distinct and complementary mesoscopic question: *how does the spatial ordering (permutation) of a fixed set of geometric modules affect the global resistance of a viscous electronic channel?* In a one-dimensional (1D) local Ohmic circuit, resistors in series commute identically. In a 2D electron fluid, however, shear layers, jet collimation, and corner/cavity recirculation vortices spill across module boundaries, generating *ordering-dependent nonlocal hydrodynamic coupling*. Consequently, two channels assembled from the exact same building blocks—sharing identical total area, perimeter, throat widths, and local wall curvatures—exhibit different resistances solely due to their serial arrangement, and can even reverse their relative resistance ranking ($R_A > R_B \to R_A < R_B$) as $D = D_\nu/W$ is tuned from the Ohmic regime to the viscous regime.

Establishing whether such ordering contrasts and sign reversals represent robust physical phenomena rather than numerical or model-specific artifacts requires overcoming three challenges:
1. Near a zero-crossing point, relative resistance differences fall to $10^{-5}\text{–}10^{-3}$; in standard uniform-grid mixed finite element discretizations, weak incompressibility errors near high-curvature constriction tips can exceed the target signal itself.
2. Examining a single pair of layouts under strict no-slip boundary conditions ($\mathbf{j}|_{\mathrm{wall}} = \mathbf{0}$) leaves open whether the effect is an isolated coincidence and whether it survives realistic finite slip lengths $\lambda_b = \ell_b/W > 0$ [15, 16].
3. Because any two permutations of the same modules share the exact same 1D cross-sectional area integral $\int [2h(x)]^{-1} dx$, naive Cauchy–Schwarz bounds fail to explain why one ordering incurs greater Ohmic dissipation than another.

In this work, we resolve all three issues through an upgraded body-fitted Taylor–Hood ($\mathrm{P}_2/\mathrm{P}_1$) mixed finite element framework incorporating throat-and-wall cubic mesh clustering, curved-wall Navier slip boundary conditions, an exact $\mathrm{P}_2$ Laplace solver for the $D = 0$ Ohmic limit, and an exhaustive census of all 48 inequivalent six-module permutations.

---

## II. Hydrodynamic Model, Curved-Wall Slip, and Variance Decomposition

### A. Symmetric-stress Stokes–Brinkman formulation

Normalizing spatial coordinates by the straight-lead width $W = 1$, total current flux by $I = \int_{-h(x)}^{h(x)} u(x,y)\,dy = 1$, and electrochemical potential $\phi$ by the bulk Drude conductivity factor, the dimensionless sheet current density $\mathbf{j} = (u, v)$ satisfies
$$\alpha \mathbf{j} - \nabla \cdot \big[2\beta\,\varepsilon(\mathbf{j})\big] + \nabla \phi = \mathbf{0}, \qquad \nabla \cdot \mathbf{j} = 0, \tag{1}$$
where $\varepsilon_{ik}(\mathbf{j}) = \frac{1}{2}(\partial_i j_k + \partial_k j_i)$ is the symmetric strain-rate tensor and $D = D_\nu/W = \sqrt{\nu\tau_{\mathrm{mr}}}/W$. Here $(\alpha,\beta) = (1, D^2)$ for finite $D \in (0,\infty)$, $(\alpha,\beta) = (0,1)$ in the rescaled pure viscous limit ($D \to \infty$), and $\nabla^2\phi = 0$ ($\mathbf{j} = -\nabla\phi$, $\partial_n\phi|_{\mathrm{wall}} = 0$) in the strict Ohmic limit ($D = 0$). Retaining $2\beta\,\varepsilon(\mathbf{j})$ in the weak form is mandatory for curved-wall Navier slip so that the natural boundary traction matches the physical shear stress $\mathbf{t}\cdot(\boldsymbol{\sigma}\mathbf{n}) = 2\beta\,\mathbf{t}\cdot\varepsilon(\mathbf{j})\mathbf{n}$ [16].

### B. Modular channel geometry and 48-permutation space

The channel of total length $L = 8.4W$ comprises two straight leads of length $3W$ flanking six contiguous modules of length $\ell = 0.4W$ ($x \in [3.0, 5.4]$), with $C^3$-smooth half-width
$$h(x) = \frac{1 - a_k \sin^4[\pi (x - x_k)/\ell]}{2}, \qquad x \in [x_k, x_{k+1}], \tag{2}$$
for strong constrictions (`S`, $w_S = 0.35W$, $a = 0.65$), medium constrictions (`M`, $w_M \in [0.50W, 0.85W]$ with reference $0.675W$, $a = 1 - w_M/W$), and straight segments (`_`, $1.0W$, $a = 0$). At the strong throat apex, $h''_{\mathrm{tip}} = 80.19\,W^{-1}$ gives a sharp radius of curvature $r_c = 0.01247W$ and maximum wall slope $\max|h'| = 3.316$ ($73.2^\circ$). Modulo Lorentz-reciprocal left–right reversal, the $90$ sequences of `{S, S, M, M, _, _}` partition into 6 palindromes and 42 chiral pairs, yielding **48 inequivalent configurations**. Reference layouts A (`M–_–S–S–_–M`) and B (`S–M–S–M–_–_`) are shown in Fig. 1.

![Fig. 1](figures_prb/prb_fig1_geometry.png)

### C. Curved-wall Navier slip and exact orthogonal variance decomposition

Along $y = h(x)$, impermeability and Navier slip read
$$\mathbf{j}\cdot\mathbf{n} = 0, \qquad 2\,\mathbf{t}\cdot\varepsilon(\mathbf{j})\mathbf{n} = -\frac{1}{\lambda_b}(\mathbf{j}\cdot\mathbf{t}), \tag{3}$$
with $\lambda_b = \ell_b/W \in [0,\infty]$. Global power balance $R = P/I^2 = \bar{\phi}(0) - \bar{\phi}(L)$ yields $R = R_{\mathrm{drag}} + R_{\mathrm{visc,bulk}} + R_{\mathrm{slip,wall}}$, and exact straight-channel resistance $R_{\mathrm{straight}}(\infty,\lambda_b) = 12L/(1 + 6\lambda_b)$ and $R_{\mathrm{straight}}(D,\lambda_b) = L\{1 - [\tanh(k)/k]/[1 + 2\lambda_b k\tanh(k)]\}^{-1}$ [$k = 1/(2D)$].

Because any two permutations share the identical 1D hydraulic bound $R_{\mathrm{1D}} = \int_0^L [2h(x)]^{-1} dx$ ($\Delta R_{\mathrm{1D}} \equiv 0$), the Ohmic drag decomposes orthogonally as
$$R_{\mathrm{drag}} = R_{\mathrm{1D}} + \underbrace{2\int_{\Omega^+} \left[u - \frac{I}{2h(x)}\right]^2 dA}_{R_{\mathrm{var},u}} + \underbrace{2\int_{\Omega^+} v^2\,dA}_{R_{\mathrm{trans},v}} \implies \Delta R_{\mathrm{drag}} = \Delta R_{\mathrm{var},u} + \Delta R_{\mathrm{trans},v}. \tag{4}$$

---

## III. Mixed Finite Element Methodology and Verification

Using cubic throat-and-wall coordinate clustering ($c_x = 0.72$, $c_{\mathrm{lead}} = 0.75$, $c_z = 0.40$), sparse orthogonal nodal tangent-normal rotation for $\mathbf{j}\cdot\mathbf{n} = 0$, five-point Gauss–Legendre 1D Robin assembly, and Brent root-finding (see `mixed_fem_v3.py`), straight-channel analytical benchmarks hold to $10^{-15}\text{–}4.8\times 10^{-7}$, discrete Lorentz reciprocity holds to $3.5\times 10^{-13}\text{–}1.1\times 10^{-5}$, and curved-wall power balance holds to $5\times 10^{-6}$. Throat clustering reduces flux errors by $11.3\text{–}32\times$, completely eliminates spurious throat potential overshoots ($\max\phi: +30.5 \to 0.00$), and restores near-optimal $p = 3.80$ convergence ($R_A^\infty = 250.2272$, $R_B^\infty = 250.4775$, $\Delta_\infty = -0.09992\%$, $\Delta(0) = +0.11482\%$, and $D^*_\infty = 0.38421 \pm 0.0001$; Fig. 2).

![Fig. 2](figures_prb/prb_fig2_convergence.png)

---

## IV. No-Slip Transport Regimes and Mechanism of Sign Reversal

Layout A traps a symmetric `S–S` cavity vortex carrying $0.688\%$ of $I$ (vs. three weaker eddies of $0.20\%\text{–}0.23\%$ in B; Fig. 3). Sweeping $D \in [0,\infty]$ reveals: (1) a linear singular-perturbation approach $\Delta(D) = \Delta(0) + 1.11\%\,D + O(D^2)$ verified down to $D = 0.01$; (2) a non-monotonic Gurzhi boundary-layer peak $\Delta_{\max} = +0.1741\%$ at $D \approx 0.08$ before vortex formation; and (3) a sign split above $D \approx 0.11$ where jet collimation turns $\Delta R_{\mathrm{trans},v} < 0$ ($-0.00833$ at $D = 0.384$) while axial profile variance ($\Delta R_{\mathrm{var},u} = +0.04385$) competes against vortex-shielded viscous saving ($\Delta R_{\mathrm{visc}} \approx -0.250\,D^2$) to produce the root $D^*_\infty = 0.3842$ (Fig. 4).

![Fig. 3](figures_prb/prb_fig3_vortices.png)

![Fig. 4](figures_prb/prb_fig4_mechanism.png)

---

## V. Boundary-Slip Sensitivity and Type-I to Type-II Polarity Inversion

Scanning $\lambda_b \in [0,\infty]$ establishes three results (Fig. 5):
1. At fixed $w_M = 0.675W$, Type-I reversal ($+\to -$) vanishes above $\lambda_{b,c} = 0.01705$.
2. Specular boundaries ($\lambda_b \to \infty$) retain strong bulk extensional viscous dissipation ($R_A = 145.15$, $0.764\%$ eddy flux) and amplify ordering contrast $29$-fold to $+2.88\%$ ($+7.90\%$ at $w_M = 0.50W$).
3. Across the exact threshold $\lambda_b^* = 0.09688$, $w_M^{\mathrm{visc}}(\lambda_b)$ crosses above $w_M^{\mathrm{ohm}} = 0.70202W$, switching the window polarity from Type-I ($+\to -$) to an inverted Type-II reversal ($-\to +$), directly verified via continuous curves at $(\lambda_b = 0.25, w_M = 0.715W, D^*_{\mathrm{II}} = 0.0462)$ and $(\lambda_b = \infty, w_M = 0.730W, D^*_{\mathrm{II}} = 0.0878)$.

![Fig. 5](figures_prb/prb_fig5_slip_phase.png)

---

## VI. 48-Permutation Spectrum and Nearest-Neighbor Pairwise Law

Across all 48 inequivalent permutations, the relative spread grows from $1.39\%$ ($D=0$) to $6.19\%$ (no-slip viscous) and $12.05\%$ (specular viscous), with 50/1128 Ohmic-to-viscous reversals and 36/1128 no-slip-to-specular reversals (Fig. 6). A five-parameter nearest-neighbor interaction Hamiltonian
$$R_{\mathrm{NN}}(\pi) = R_0 + J_{SS} n_{SS} + J_{SM} n_{SM} + J_{MM} n_{MM} + J_{SL} n_{SL} + J_{ML} n_{ML} \tag{5}$$
achieves $R^2 = 0.9971\text{–}0.9991$ across all regimes, unifying all crossover and slip-inversion phenomena via $\mathcal{R}(D,\lambda_b,w_M) \equiv J_{SS}/J_{SM} \lessgtr 3$ ($\mathcal{R} = 2.74$ Ohmic, $3.14$ no-slip viscous, $2.21$ specular viscous).

![Fig. 6](figures_prb/prb_fig6_permutations.png)

---

## VII. Experimental Feasibility in Graphene and Conclusions

In hBN-encapsulated graphene with $W = 1.5\text{–}2.0\,\mu\mathrm{m}$ at $T \approx 70\text{–}200\,\mathrm{K}$ ($n_e \sim 10^{12}\,\mathrm{cm}^{-2}$), $D \sim 0.15\text{–}0.7$ spans $D^* \approx 0.38$, while etched rough edges ($\lambda_b \lesssim 0.015$) and split-gate smooth edges ($\lambda_b \sim 0.15\text{–}0.5$) straddle the polarity-switch threshold $\lambda_b^* = 0.0969$. Because strong-throat sensitivity reaches $|\partial\ln R/\partial\ln w_S| = 1.35$, subtle sign reversals are best probed via *in situ* six-pair split-gate reconfiguration on a single channel, whereas two-device comparisons should target extremal permutations (`S_MM_S` vs. `MSSM__`/`_MSSM_`) with $6.19\%\text{–}12.05\%$ contrast.
