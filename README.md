# Quantitative local rigidity of product metrics without Killing fields

**Xiang Qiu · Independent researcher**

For a fixed finite product of closed, connected Riemannian manifolds whose factor metrics have no nonzero Killing fields, a sufficiently $C^{2,\alpha}$-close smooth metric admits a nearby product representative and a controlled residual after a diffeomorphism near the identity. For each finite $q>1$, the $L^q$ norm of the residual to the $q$th power is bounded by the integral of the pointwise worst negative sectional curvature times a constant and the $C^{2,\alpha}$ norm of the residual to the power $q-1$.

In particular, around a product of two Killing-free sphere metrics on $S^2\times S^2$, a sufficiently small $C^{2,\alpha}$ neighborhood, and thus a sufficiently small $C^3$ neighborhood, contains only metrics isometric to products among smooth metrics with nonnegative sectional curvature. This answers the $C^3$ regularity question in the introduction of [Burago and Qiu, arXiv:2612.00394v1](https://arxiv.org/abs/2612.00394v1).

[Read the paper and download the v1.0 evidence](https://github.com/spacexun2/killing-free-product-rigidity/releases/tag/v1.0)

## Evidence

The paper gives an AI-generated written proof. Separate AI sessions checked the arguments independently. No human expert has reviewed the proof line by line, and the proof has not been formally verified. The scripts check specific finite algebraic identities and examples. See the paper’s “Use of AI tools” section and the [evidence guide](evidence/README.md).

## Reproduction

Compile the self-contained source with pdfLaTeX twice.

```sh
cd paper
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode main.tex
pdflatex -no-shell-escape -halt-on-error -interaction=nonstopmode main.tex
```

With Python 3.12 and SymPy 1.14.0 installed, run the finite checks from the repository root.

```sh
cd evidence
sha256sum -c SHA256SUMS
python audit_exponents.py
python check_linearization.py
python check_exact_remainder.py
```

See the [evidence guide](evidence/README.md) for the inputs, saved outputs and scope of each check.

## Citation

```bibtex
@misc{qiu2026productrigidity,
  author       = {Xiang Qiu},
  title        = {Quantitative local rigidity of product metrics without Killing fields},
  year         = {2026},
  howpublished = {Preprint, version 1.0},
  url          = {https://github.com/spacexun2/killing-free-product-rigidity/releases/tag/v1.0}
}
```

## License

Code and project data are licensed under [Apache-2.0](LICENSE). The paper text, figures and tables are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
