# A counterexample to the Torquato–Stillinger pair-correlation conjecture at packing fraction $2^{-n}$

Peiwei Wu and Qian Peng · December 28, 2026  
Correspondence to [Qian Peng](mailto:qianpeng@student.unimelb.edu.au)

[Read the preprint](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py) · [Citation metadata](CITATION.cff)

## Result

For each integer $n\ge 10^9$, Theorem 1 gives an explicit smooth radial function $g_n$ for unit-diameter spheres. It vanishes on $[0,1]$, is strictly positive for $r>1$, and equals one for $r\ge 1.165$. Write $v_n$ for the volume of the unit ball and $\lambda=\rho v_n$ for normalized intensity. The packing fraction is $2^{-n}\lambda$.

| Packing fraction | Structure factor | Realization of the prescribed data |
| --- | --- | --- |
| $2^{-n}$ | $S_1(0)=0$ and $S_1(k)\ge\tfrac12\min\{1,\lVert k\rVert^2/(2n)\}$ | Impossible |
| $2^{-n-1}$ | $S_{1/2}(k)\ge 1/2$ for every $k$ | Impossible |

Both fractions are attainable with other pair statistics. The nonnegativity conditions and Yamada’s number-variance inequality hold for the proposed data throughout $0<\lambda\le1$. But every stationary realization must satisfy

$$
\rho v_n\le 2(1.159/1.164)^n.
$$

This disproves the universal sufficiency assertion in [Torquato and Stillinger, Conjecture 5.4](https://doi.org/10.1080/10586458.2006.10128964), numbered [5.1 in the preprint](https://arxiv.org/pdf/math/0508381#page=28). It leaves the optimized shrinking-gap family and the proposed lower bound for the maximal packing density open.

## Reading the proof

Section 2 gives the smooth function and a second example with an exact contact mass. Section 3 bounds the number of near contacts using the number of pairs in the adjacent annulus. Sections 4 and 5 establish the Fourier and window bounds. Section 6 extends the count inequality to weighted configurations. Appendix A treats a separate pressure comparison for all fixed $A>0$.

Section 1.2 distinguishes the obstruction at attainable densities from the high-density comparison in [Vanoni, Guo and Torquato, Section VI](https://arxiv.org/abs/2608.00920) and [A strict asymptotic upper bound for unrestricted sphere packing, page 3](https://hexagonmath.org/pdf/2612.05232v1#page=3). The proof is independent of those results.

## Reproduce the finite checks

From this directory, use Python 3.8 or later with its standard library.

```sh
python3 -I -B verify.py
```

The program has no data files or third-party dependencies. Success ends with `All finite checks passed.` and exit status 0. It uses exact integer and rational comparisons for the geometric, entropy, Fourier, intensity and window bounds.

| Finite test | Coverage |
| --- | --- |
| Deleting endpoints of gap pairs | All 59,049 three-way labelings of the ten pairs on five vertices |
| Centroid identity | 775 one-coordinate choices for one, two or three anchors |
| Differential comparison | 108 nonconstant Wronskian coefficients for four dimensions and three radius pairs in each |
| Retained ordered pairs | 4,096 coefficients for four sites, 64 conflict graphs and sample sizes two through five |

The enumeration checks algebra and counting. The manuscript proves the universal statements about dimensions, configurations, frequencies, windows and stationary processes analytically.

## Check the files and build the paper

Run the checksum check on the original files before rebuilding. The manifest covers the five named public files and omits the deposit metadata and the manifest itself.

```sh
shasum -a 256 -c SHA256SUMS.txt
```

The bibliography is included in the source. Use a current TeX distribution with pdfLaTeX, Latin Modern and the AMS packages. To keep the supplied PDF intact, build in a separate directory.

```sh
build_dir=$(mktemp -d)
pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$build_dir" main.tex
pdflatex -halt-on-error -interaction=nonstopmode -output-directory="$build_dir" main.tex
```
