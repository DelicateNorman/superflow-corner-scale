# Is there a limiting drive for superflow past a hard corner?

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[14-page research note](proof.pdf) · [Markdown](proof.md) · [Identities](algebra.py) · [Conditional exclusions](exclude.py) · [Conformal grid](branch.py) · [Physical grid](physical.py)

Eq. (4) asks for the large-radius limit of the first stability threshold of a specific driven Dirichlet branch in a sector of fluid angle 270 degrees. The modeling choice is motivated by the cutoff in *Superflows around corners*. That paper's fitted parameter and the branch threshold here are different quantities.

The note gives arguments for review: a positive lower bound independent of radius, an upper bound proportional to the cube root of the radius, and a singular phase gradient even on the weak stable branch. No limiting critical value is claimed.

## Reproducibility

Use Python 3.10 or later with assertions enabled. The rational exclusions need only the standard library. Use SymPy for the identities, and NumPy and SciPy for the two numerical programs.

```
python3 -B algebra.py
python3 -B exclude.py --square 4 0.19
python3 -B exclude.py --winding 0.35
OPENBLAS_NUM_THREADS=1 python3 -B branch.py
OPENBLAS_NUM_THREADS=1 python3 -B physical.py
```

In the square test the arguments are side length and an upper bound on density throughout an interior square. In the winding test the input is a uniform absolute error bound on the radius-one-half circle in the rescaled chart of Section 8. The exclusions are conditional on establishing these bounds, not estimates from grid samples. See Section 9. The controls exercise two strict exclusions, four inconclusive comparisons and three invalid bounds.

The remaining programs probe only initial portions of finite-domain branches. In the half-disk program, “positive pivots” refers to floating-point factorization of a discrete Hessian, not a continuum result. A Newton stop reports failure of a numerical procedure, not loss of a physical solution. The physical-coordinate program compares two different grid schemes and uses the conformal program for the comparison value. Mesh resolution is particularly relevant to the hard-wall and apex layers.

[Selected research and validation excerpts](development.jsonl) include early trials at larger drives than the ones tabulated. OpenAI Codex (gpt-6.3-astra xhigh) assisted with search, derivation, programming and writing. The proposers shared supervision and computing resources equally.

The PDF uses Pandoc, pdfLaTeX and [layout.tex](layout.tex). Contributor text and data: CC BY 4.0. Code: Apache-2.0. Third-party excerpts retain their original attribution and rights.
