# Two-ended Maxwell wormhole

Computational material for *Monopole oscillations and radial wave delays at fixed wormhole geometry* by Murat Metehan Türkoğlu.

## Radial timing (v1.1.0)

The [timing directory](timing/) contains the two calculations behind Figures 1 and 3 and Table 4 of manuscript revision 79. The data are synthetic. At a fixed wormhole geometry two kinetic profiles share the same spherical frequency but yield different delays relative to light. The scripts test how a change in source position can hide the difference at a single receiver.

[Reproduction instructions and units](timing/README.md) · [Timing release notes](RELEASE_NOTES_v1.1.0.md) · [Original stability archive](https://github.com/MeteMurat/two-ended-maxwell-wormhole-stability/releases/tag/v1.0.0)

## Reference calculations (v1.0.0)

The original figure numbers below refer to the earlier stability study, *Constrained linear energy of a two-ended Maxwell wormhole in spatially covariant gravity*. Its eleven figures are retained in the technical supplement of revision 79, with the spatial embedding also shown as Figure 2 of the main article.

This repository concerns a particular spatially covariant gravitational action coupled to a Maxwell field. It is **distinct from the previous finite-domain f(R) inverse-reconstruction study** and does not reuse that study's numerical results as proof of the present model.

### Contents of the reference study

- `figure_data/`: **12 numerical CSV datasets** underlying the **11 manuscript figures**.
- `source_data/` and `figure_reference/`: original optical input data, transit results and reference profiles.
- `reproduce/`: plotting code and pinned rendering dependencies.
- `manuscript_figures/`: the 11 vector PDF figures from the original stability study.
- `archived_plot_outputs/`: original computational rendering outputs. Some figure labels differ from the manuscript edition; numerical CSV data agree. See `FIGURE_VERSION_NOTE.md`.
- `source/` and `verification/`: symbolic and numerical consistency check programs.
- `proof_notes/`: selected analytic arguments and computational certificate context.
- **Full archived calculation inputs, interval and Bernstein certificates and Python source tree:** the *release attachment* `COMPLETE_LINEAR_STABILITY_COMPUTATIONS_NO_VENDOR_WHEEL.zip` on [v1.0.0](https://github.com/MeteMurat/two-ended-maxwell-wormhole-stability/releases/tag/v1.0.0).

The raw original archive's SHA-256 was `17e4594fe162829d6216704f2bc6509d13530bd439fdf8edfea079757276bea9`. The release asset is **not byte-identical**: it excludes one bundled third-party Windows wheel while preserving every other original member unchanged. Download the appropriate Python package through a trusted package index rather than executing a redistributed wheel.

### Reference figure generation

Use a suitable CPython interpreter and install the dependencies listed in `reproduce/requirements-figures.txt`. From the repository root:

```bash
python -m pip install -r reproduce/requirements-figures.txt
python -I reproduce/make_all_figures.py --output-dir generated_figures --data-dir generated_data
```

The scripts render 11 figures in PDF, PNG and SVG format. They recover seven recorded optical/trajectory datasets, recompute two stability profiles from fixed formulas and recompute three background profiles with reference comparisons. The resulting 12 CSVs were already checked in the preparation environment; rendering-file hashes may vary with fonts and platforms.

**This is a lightweight figure-generation workflow.** It does not independently repeat every high-precision null-geodesic boundary-value calculation or prove every global linear stability certificate. For original model-specific calculations inspect the full computational archive attached to v1.0.0, including its documented Python environment and proof records.

## Theoretical and reproducibility scope

The manuscript presents linear energy/orbital stability on a specified two-ended constrained perturbation domain. The available certificates support that stated claim and are supplied for examination. A separate, fully independent rederivation of every interval remainder bound and coefficient of the coupled seven-jet form has **not** been established. Nonlinear stability, dynamical formation, observational detection and human-safe transport are not claimed.

Do not treat archived `PASS` status fields alone as independent proofs. Pickle (`.pkl`) files in the original calculation archive are binary data serialized by Python; **never deserialize pickles from untrusted sources**.

## Citation and data access

Use the versioned timing files for the radial delay calculations and [v1.0.0](https://github.com/MeteMurat/two-ended-maxwell-wormhole-stability/releases/tag/v1.0.0) for the original stability archive. The releases have different scopes. See [CITATION.cff](CITATION.cff) for software attribution. No DOI or new reuse license is assigned here.

## Scientific provenance

`PROVENANCE_MANIFEST_SHA256.txt` lists byte-level hashes for the files in this public repository; `RELEASE_ASSET_SHA256.txt` identifies the original and public v1.0.0 computation archives. The archived sources retain their internal development filenames solely for provenance; those labels do not define physical variables or additional theories.
