# Functional and Topological Data Analysis of PERG Signals

An empirical study applying **Functional Data Analysis (FDA)** and **Topological Data Analysis (TDA)** to Pattern Electroretinogram (PERG) waveforms from the PhysioNet **PERG-IOBA Dataset**.

Developed for the *Functional and Topological Data Analysis* course (Università degli Studi di Milano).

---

## Project Overview

Pattern Electroretinograms record the bioelectrical response of retinal ganglion cells and macular photoreceptors following visual pattern stimulation. Because each recording is a continuous voltage trajectory evolving over a $[0, 250]\text{ ms}$ post-stimulus window, we combine functional and topological techniques to distinguish **Normal** ($N = 196$) from **Pathological** ($N = 366$) baseline eye responses across $562$ independent eyes:

* **Part A — Functional Data Analysis (FDA):**
  * Cubic B-spline basis representation ($K = 35$, order $4$) with second-derivative roughness penalty selected via Generalized Cross-Validation ($\lambda = 1$).
  * Group mean waveform comparison and landmark registration targeting the P50 peak and N95 trough.
  * Functional Principal Component Analysis (FPCA) and orthogonal **VARIMAX** rotation ($92.99\%$ cumulative variance explained by the first 3 harmonics).
  * One-way Functional ANOVA (FANOVA) pointwise $F$-test ($F_{\max} = 30.10 > F_{0.95} = 3.86$) and scalar-on-function regression predicting visual acuity ($\text{logMAR} \sim \text{PERG}(t)$, $R^2 = 0.1154$).
  * Non-parametric centrality analysis using **Modified Band Depth (MBD)** and **Half-Region Depth**, Wilcoxon rank-sum tests, and $k$-means clustering.

* **Part B — Topological Data Analysis (TDA):**
  * Two-dimensional time–amplitude point-cloud embeddings with **Alpha-Complex** persistent homology (`GUDHI`) and bottleneck distance evaluation ($d_B = 0.0004$).
  * One-dimensional **superlevel-set persistent homology** quantifying physical microvolt peak-to-trough prominence across all $562$ eyes (Wilcoxon $p = 1.79 \times 10^{-12}$).

---

## Repository Structure

```text
├── src/
│   ├── Main.R          # Complete R script for FDA & TDA pipeline
│   ├── FNTA Project.Rproj          # R Project file for easier execution
├── perg-ioba-dataset-1.0.0.zip   # Raw PhysioNet PERG-IOBA dataset archive
├── Docs/
│   ├── FNTA_report.pdf               # Exam report
│   ├── results_summary.txt           # Output Text
│   ├── Functional and Topological Analysis of PERG Signals.pdf # Slides for FNTA presentation
├── plots/                        # Generated figures used in the report and slides
│   ├── fig1_mean_perg_curves.png
│   ├── fig2_landmark_registration.png
│   ├── fig3_fpca_scores.png
│   ├── fig4_fpca_varimax_harmonics.png
│   ├── fig5_fanova_ftest.png
│   ├── fig6_functional_depth.png
│   └── fig7_persistence_diagrams.png
└── README.md                     # Project documentation
```

---

## Requirements & How to Run

1. **Software:** R ($\ge 4.3$) and RStudio (tested on Windows x64).
2. **Required R Packages:**
   ```r
   install.packages(c("fda", "fda.usc", "ddalpha", "TDA", "data.table", "rstudioapi"))
   ```
3. **Execution:**
   * Place `Main.R` and `perg-ioba-dataset-1.0.0.zip` in the same working directory.
   * Open `Main.R` in RStudio and run the script from top to bottom. It automatically unzips the data, runs all FDA and TDA models, prints summary statistics to the console, and exports all figures to `/plots`.

---

## Summary of Key Results

| Method / Metric | Key Result | Interpretation |
| :--- | :--- | :--- |
| **GCV B-Spline Smoothing** | $\lambda = 1$ ($K = 35$) | Suppresses baseline noise while preserving P50 and N95 inflection points |
| **FPCA + VARIMAX** | $92.99\%$ variance (3 PCs) | Isolates late baseline drift ($34.4\%$), P50 peak ($17.1\%$), and N95 trough ($41.5\%$) |
| **One-Way FANOVA** | $F_{\max} = 30.10$ ($p < 0.0001$) | Statistically significant attenuation in pathological eyes across P50 and N95 |
| **Scalar-on-Function Reg.** | $R^2 = 0.1154$ | Moderate explanatory power of PERG waveform for $\text{logMAR}$ visual acuity |
| **Functional Depth (MBD / HR)** | $p = 0.3348$ / $p = 0.1058$ | Centrality overlaps because attenuated pathological curves collapse near zero |
| **1D Superlevel Persistence** | $p = 1.79 \times 10^{-12}$ | Physical microvolt peak prominence strongly separates Normal vs. Pathological |

---

## References

* Ramsay, J. O., Hooker, G., & Graves, S. (2009). *Functional Data Analysis with R and MATLAB*. Springer.
* López-Pintado, S., & Romo, J. (2009). On the concept of depth for functional data. *JASA*, 104(486), 718–734.
* López-Pintado, S., & Romo, J. (2011). A half-region depth for functional data. *CSDA*, 55(4), 1679–1695.
* Dey, T. K., & Wang, Y. (2022). *Computational Topology for Data Analysis*. Cambridge University Press.
* Goldberger, A. L., et al. (2000). PhysioBank, PhysioToolkit, and PhysioNet. *Circulation*, 101(23), e215–e220.
