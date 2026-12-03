# Evidence and reproduction

The preprint uses a written analytic proof. The scripts below check finite algebra. The reviews were conducted in separate AI sessions. No human expert has performed a line-by-line review.

Run with Python 3.12 and SymPy 1.14.0:

```sh
python -m pip install sympy==1.14.0
python audit_exponents.py
python check_linearization.py
python check_exact_remainder.py
```

- `audit_exponents.py` checks the frequency balance for the \(H^1\) exponent \(\lambda\), the identities for \(\theta=2(1-\lambda)/p\), the remaining power of \(y\) in the absorption, and the exponents in the uniform-norm corollary. It also includes four-dimensional rational parameter examples and circle-moment checks. It writes `audit_results.json` beside itself.
- `check_linearization.py` is Claude Code's independent check of the mixed-curvature first-variation formula at a rational point for three fixed-seed polynomial product metrics and perturbations. `check_linearization.out` records the exact rational comparisons. The contraction uses \(K=R_{xyxy}/\lvert x\wedge y\rvert^2\) in the script's index convention.
- `check_exact_remainder.py` evaluates the full curvature numerator and the expression using the homogeneous four-linear term and the quadratic connection difference. It compares them in exact rational arithmetic on five fixed-seed examples with factor dimensions \((2,2),(2,3),(3,2),(3,3)\). `check_exact_remainder.out` labels exact equality and prints rounded values only for readability.
- [Claude Code review](review/CC-SUMMARY.md), [blind referee report summary](review/ASTRA-SUMMARY.md), and [prior-art search](review/PRIOR-ART-SUMMARY.md) record their inputs, conclusions and coverage.
- `SHA256SUMS` covers this payload and excludes the manifest itself. Use `sha256sum -c SHA256SUMS` from this directory, or PowerShell's `Get-FileHash -Algorithm SHA256` for each listed file.

The TeX source is self-contained and compiles independently of these files.
