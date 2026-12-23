# Partition Regularity Outside $k$-Thin Ideals and Selectivity of $G$-Ramsey Ultrafilters

**Author:** Yitzchak Shmalo (Einstein Institute of Mathematics and the Rachel and Selim Benin School of Computer Science and Engineering, The Hebrew University of Jerusalem; in research partnership with Axia / BRAG Research Partnership)

## Overview
This repository contains the LaTeX source, compiled PDF, and standalone zero-dependency verification script for *Partition Regularity Outside $k$-Thin Ideals and Selectivity of $G$-Ramsey Ultrafilters*.

### Main Results
1. **Theorem 1 (Simultaneous positivity outside all $k$-thin ideals; cf. Mira, `Mira-Cult/math` commit `e0f9cb2e`, 12 Dec 2026):** Independent, self-contained Central Sets Theorem proof that every finite translation-invariant pair coloring $c\colon[\mathbb{Z}]^2\to\{1,\dots,r\}$ admits a single $c$-monochromatic set $E\subseteq\mathbb{Z}$ containing strongly superincreasing ($d^{(m)}_j > 2\sum_{i<j} d^{(m)}_i$) binary subset-sum $m$-cubes $Q_m$ of cardinality $2^m$ for every $m\ge1$, and hence $E\in\bigcap_{k=1}^{\infty}\mathcal{I}_{k\text{-thin}}^+$ simultaneously for all $k\ge1$ (answering Question 6.6 of Corona-García, Fernández-Bretón, and Ramos-García, `arXiv:2606.09761`, first made public by Mira).
2. **Proposition 2 (Sharpness against $\mathcal{W}$ and cube counting bound):** Records the failure $\mathbb{Z}\not\xrightarrow{\mathrm{left\text{-}inv.}}(\mathcal{W}^+)_2^2$ via $v_2(|y-x|)\bmod 2$ (Protasov and Protasova, *Mat. Stud.* 49(2), 2018, Prop. 3.1) and the elementary counting bound $s(s-1)\le k(3^m-1)$ (first made public by Mira; equality for $k=1,m=1$; integer bound $s\le 3$ attained for $k=1,m=2$ with $6<8$).
3. **Theorem 3 (Selectivity of $\mathbb{Z}$-Ramsey ultrafilters; cf. Mira, `hexagon:2612.01936v1`):** Independent $2$-adic valuation and block-gap proof extracting a $1$-thin member directly (using two translation-invariant colorings to reach a $1$-thin member, followed by a third coloring encoding an arbitrary pair coloring, as in Mira's Hexagon paper) of the selectivity of every nonprincipal $\mathbb{Z}$-Ramsey ultrafilter (answering Question 5.1 of Petrenko and Protasov, first made public by Mira).
4. **Corollary 4 (New group-theoretic extension: nonprincipal $\mathbb{Z}$-pushforwards and polycyclic-by-finite groups):** Proves that every nonprincipal $G$-Ramsey ultrafilter $u$ admitting a group homomorphism $\varphi\colon G\to\mathbb{Z}$ with nonprincipal pushforward $\varphi(u)$ is selective; in particular, selectivity holds for every nonprincipal $G$-Ramsey ultrafilter on any infinite polycyclic-by-finite group (including all finitely generated infinite abelian and nilpotent groups).

## Files
- `main.tex` — Complete self-contained LaTeX source (including linked Table of Notation and grayscale TikZ Figure 1).
- `main.pdf` — Compiled PDF.
- `code/verify_z_ramsey.py` — Standalone zero-dependency Python verification script (finite checks for Theorem 1, Proposition 2, Theorem 3, and Corollary 4, including Heisenberg subgroup extension).
- `code/verify_z_ramsey.log` — Saved verification log.

## Reproducibility
```bash
python code/verify_z_ramsey.py
```

DOI: [10.5281/zenodo.25550673](https://doi.org/10.5281/zenodo.25550673)
