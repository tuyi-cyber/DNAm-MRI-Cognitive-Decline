# Blood DNA methylation clocks, MRI markers and cognitive change in ADNI

This package contains analysis scripts, 15 header-only input templates and plotting code for Figures 2 and 3. The scripts document how the study used blood DNA methylation measures, brain age gap (BAG), free-water fraction (FWF) and peak width of skeletonized mean diffusivity (PSMD) to study cognitive change.

## Access and scope

Reproducing the results requires authorized, version-matched inputs, identifier mappings, historical results and checkpoints held separately. The package excludes participant records, imaging assets, methylation arrays, model weights, fitted models and private prediction scores. It does not include the original brain age calibration program, the complete calibration cohort roster or the complete upstream imaging and methylation workflows. The authors grant no redistribution license here.

Read `DATA_ACCESS.md` before handling data. Work in a private copy. Scripts can print identifiers or create participant-level files. Keep the working directory, logs and outputs private.

## Where to start

- `RUN.md` gives the execution order, private prerequisites and commands for individual checks.
- `DATA_DICTIONARY.md` describes the templates, linkage keys and measurement units.
- `documentation/MAP.md` links the analyses to the paper. `PROVENANCE.md` identifies adaptations.
- `environment/R.md` and `requirements.txt` describe software dependencies. Some modules require different R environments.
- `REPRODUCIBILITY.md` explains the verification limits and figure inputs.

## Interpreting the analyses

Table 1 describes 232 participants. Table 2 uses marker-specific longitudinal models with a marker-by-time interaction and participant-specific random effects. Benjamini–Hochberg adjustment separates the eight clocks and three MRI markers within each outcome. Matched-sample, common-sample and cluster-robust analyses assess sensitivity to sample selection, scaling, model structure and covariance estimation. Figure 2 uses the primary model-based results. Figure 3 uses complete marker records independently of cognitive outcome coverage.

The original clinical BAG uses predicted age minus expected age from the reference regression. Module 02 recovers coefficients from existing fitted expectations. Module 12 examines residual age dependence and sensitivity to additional age adjustment. These steps require the original clinical predictions. The historical reference sample cannot be reconstructed from this package.

Module 11 retains the original clock scores, adjusts for five unrounded cell fractions with neutrophils as the reference and examines a stricter quality-control subset. Diagnosis interactions use joint tests with two numerator degrees of freedom. Binary modifiers use one. For reduced clinical prediction, the script links descriptive diagnosis after scoring. Paired AUC differences condition on the same participants and fixed out-of-fold scores.

## Running the checks

Use [RUN.md](RUN.md) for setup, synthetic checks and private execution. [The analysis map](documentation/MAP.md) distinguishes published analyses and supporting checks. Start with Python 3.12 and R 4.3.3. The default command requires the exact frozen inputs and reference exports. Empty schemas cannot produce estimates.

## Verification limits

The default workflow independently estimates Gaussian mixed models. Its automatic random-effects choices can differ from the historical lme4 fits. The separate conditional checks use the recorded random structures. Compare both sets of diagnostics before interpretation. See [REPRODUCIBILITY.md](REPRODUCIBILITY.md) for tested branches and unresolved issues. This is a review candidate.
