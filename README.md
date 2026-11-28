# Ordering-Dependent Nonlocal Hydrodynamic Coupling in Modular 2D Viscous Electron Channels

**Code, datasets, figures, and manuscripts for:**

> **Ordering-dependent nonlocal hydrodynamic coupling, nearest-neighbor pairwise interaction law, and slip-induced polarity inversion in modular viscous electron channels**  
> **Tianyu Cheng**$^{1,\ast}$, **Yide Liu**$^{2}$, and **Han Wang**$^{3}$  
> $^{1}$*Powder Metallurgy Research Institute, Central South University, Changsha 410083, China*  
> $^{2}$*School of Materials Science and Engineering, Henan University of Science and Technology, Luoyang 471023, China*  
> $^{3}$*School of Cyber Science and Engineering, Southeast University, Nanjing 211189, China*  
> $^{\ast}$Contact author: `cheng.csu.pmri@gmail.com`

- **English PRB Manuscript (REVTeX 4.2 two-column PDF)**: [`manuscript_prb.pdf`](manuscript_prb.pdf) ([LaTeX source](manuscript_prb.tex) | [Markdown](manuscript_prb.md))
- **Chinese Manuscript Draft (PDF)**: [`paper_draft.pdf`](paper_draft.pdf) ([XeLaTeX source](paper_draft.tex) | [Markdown](paper_draft.md))

---

## Highlights

1. **Throat- & Wall-Clustered Body-Fitted $\mathrm{P}_2/\mathrm{P}_1$ Mixed FEM (`mixed_fem_v3.py`)**: Resolves extreme strong-throat tip curvature ($r_c = 0.01247W$) and thin Gurzhi boundary layers ($\delta \sim D$), cutting cross-sectional flux errors by $11\text{–}32\times$, eliminating throat pressure overshoots, and restoring near-optimal $O(h^{3.80})$ energy convergence.
2. **Exact Variance Decomposition & Non-Monotonic Crossover**: Proves identically vanishing 1D hydraulic bound difference ($\Delta R_{\mathrm{1D}} \equiv 0$) across permutations, isolates axial profile variance ($\Delta R_{\mathrm{var},u} > 0$) from transverse flow energy ($\Delta R_{\mathrm{trans},v} < 0$ for $D > 0.11$), and establishes the no-slip reference continuum limits $\Delta(0) = +0.1148\%$, boundary-layer peak $\Delta_{\max}(0.08) = +0.1741\%$, zero crossing $D^*_\infty = 0.3842 \pm 0.0001$, and $\Delta(\infty) = -0.0999\%$.
3. **Curved-Wall Navier Slip & Type-I $\to$ Type-II Polarity Switch**: Scanning dimensionless slip length $\lambda_b = \ell_b/W \in [0,\infty]$ shows that fixed-geometry Type-I reversal ($+\to -$) at $w_M = 0.675W$ vanishes above $\lambda_{b,c} = 0.0171$, whereas crossing the critical threshold $\lambda_b^* = 0.0969$ opens a wider inverted **Type-II sign-reversal window** ($-\to +$) and amplifies full-spectrum ordering contrast up to **$12.05\%$** in the specular limit.
4. **48-Permutation Census & Nearest-Neighbor Pairwise Hamiltonian**: Exhaustive enumeration of all 48 inequivalent permutations of `{S, S, M, M, _, _}` demonstrates that a 5-parameter nearest-neighbor interaction model captures **$R^2 = 0.9971\text{–}0.9991$** of the entire spectrum, governed by the dimensionless shielding ratio $\mathcal{R}(D,\lambda_b,w_M) \equiv J_{SS}/J_{SM} \lessgtr 3$.

<p align="center">
  <img src="figures_prb/prb_fig3_vortices.png" width="88%" alt="Cavity vortices in Layouts A and B"/>
</p>
<p align="center">
  <img src="figures_prb/prb_fig5_slip_phase.png" width="88%" alt="Navier slip phase diagram and Type-I/II polarity switch"/>
</p>
<p align="center">
  <img src="figures_prb/prb_fig6_permutations.png" width="88%" alt="48-permutation census and nearest-neighbor pairwise law"/>
</p>

---

## Repository Structure

```text
├── mixed_fem_v3.py         # Core solver: arbitrary 6-module permutations, curved-wall Navier slip,
│                           # exact (D, lambda_b) straight-channel benchmark & variance decomposition
├── mixed_fem_v2.py         # No-slip throat-clustered P2/P1 + grad-div + exact D=0 P2 Laplace solver
├── run_study.py            # Mesh convergence (up to 64x36), Brent D* roots, full D & w_M sweeps
├── scan_window.py          # Fine scan of the no-slip geometric sign-reversal window w_M
├── run_pre_extensions.py   # Variance decomposition, Navier slip sweep & 48-permutation census
├── run_prb_checks.py       # Pre-submission checks: reciprocity, D->0+ limit, lambda_c, lambda*, Type-II curves
├── make_prb_figures.py     # Generates 6 APS/PRB figures (vector PDF + 400 DPI PNG) in figures_prb/
├── make_figures.py         # Generates initial figures in figures/
├── make_pre_figures.py     # Generates extended diagnostic figures in figures/
├── manuscript_prb.tex      # English APS Physical Review B manuscript (REVTeX 4.2 reprint)
├── manuscript_prb.pdf      # Compiled 11-page two-column PRB PDF
├── paper_draft.tex         # Chinese manuscript source (XeLaTeX) & paper_draft.pdf
├── data/                   # JSON numerical summaries & compressed .npz velocity/potential fields
├── figures_prb/            # Publication-ready PRB figures (PDF + PNG)
└── baseline_v1/            # Archived initial uniform-mesh verification code & CSVs
```

---

## Reproducing All Data and Figures

```bash
pip install -r requirements.txt

# 1. Recompute numerical datasets (saved to ./data/)
python run_study.py
python scan_window.py
python run_pre_extensions.py
python run_prb_checks.py

# 2. Regenerate all 6 APS/PRB figures (saved to ./figures_prb/)
python make_prb_figures.py

# 3. Compile the REVTeX 4.2 English manuscript
pdflatex manuscript_prb.tex
pdflatex manuscript_prb.tex
```

---

## 中文简介

本仓库包含二维黏性电子模块化收缩通道中**排列依赖的非局域流体力学耦合、5 参数近邻成对相互作用律（$R^2 > 0.997$）及弯曲壁面 Navier 滑移诱导极性翻转（$\lambda_b^* = 0.0969$）**的全部有限元求解器源码、结构化数据、APS *Physical Review B* 矢量插图及中英文论文手稿。运行上述命令即可从零完整复现文中所有表格与图像。
