# Independent verification

[Verification results](../evidence/verification-results.tsv) record the numerical comparisons and tolerances. Tests include exhaustive binary-state LPs for small named events, verified topology thresholds, count variance moments, arithmetic checks of ecological scenarios and synthetic cases with perfect, impossible and unobserved margins. An independent direct weighted quadratic implementation uses the original modern-genome input to check the interpolated LOESS focal predictions. Both historical model and validation design replay in base R.

The six Phase V–VII checksum lists passed against the historical local workspaces. The clean archive separates upstream retrieval checksums and output checksums. The first FAST test reconciles derived values, published targets and selected mathematical alternative calculations. It does not repeat external archive acquisition. Raw inputs are required for the direct fit check. [Commands](../REPRODUCE.md) · [Upstream manifest](../data/manifests/upstream.sha256)

Reference environment: Python 3.12.7, NumPy 2.0.2, pandas 2.2.3, SciPy 1.14.1, Matplotlib 3.9.3, Pillow 12.3.0, and R 4.4.2. FAST uses no third-party raw data. The full comparison script checks regenerated evidence tables against the curated archive within a relative and absolute tolerance of 10⁻⁸.
