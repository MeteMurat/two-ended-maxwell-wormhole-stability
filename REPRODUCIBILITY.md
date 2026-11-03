# Reproduction levels

1. **Data identity:** Compare the SHA-256 records in `PROVENANCE_MANIFEST_SHA256.txt` against the repository tree and `RELEASE_ASSET_SHA256.txt` against the downloaded asset. This verifies bytes, not scientific correctness.
2. **Figures:** Run `reproduce/make_all_figures.py` in an isolated Python environment using `requirements-figures.txt`; check the 12 CSV numerical datasets and distinguish the six legacy label variants documented in `FIGURE_VERSION_NOTE.md`.
3. **Action and source identities:** Run the relevant scripts in `verification/` with compatible SymPy; consult the raw original model files for their expected outputs.
4. **Full stability certificates:** Download the release's complete computational archive. The archive contains 233 original members including a third-party wheel; the public release omits that one binary and retains 232 members. The full original file SHA is recorded separately. Several routines use python-flint and precise numerical tools; running them requires establishing an appropriate environment, not just executing figure scripts.
5. **Independent proof status:** Stored certificates and reported reruns are not a replacement for an independent derivation of the full coupled differential operator and every interval remainder. See the accompanying manuscript for the mathematical assumptions and limitations.

This project does not use hidden weights, pretrained models or machine-learning training.
