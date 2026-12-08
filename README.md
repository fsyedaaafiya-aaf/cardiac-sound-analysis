# Cardiac Sound Analysis and Murmur Detection

MATLAB-based biomedical signal processing project investigating cardiac sounds using the CirCor DigiScope phonocardiogram dataset. Developed as a two-member engineering project at Abu Dhabi University (CEN/BME464, Fall 2026).

## Overview

The system compares FIR and IIR filters, performs zero-phase preprocessing and annotation-guided cardiac-cycle segmentation, extracts time and spectral features, and evaluates rule-based murmur detection. An integrated MATLAB GUI displays waveforms, cardiac phases, PSD, STFT spectrograms and available predictions. No machine-learning classifier is used.

## Processing pipeline

```mermaid
flowchart TD
    A[PCG WAV and TSV annotations] --> B[25–400 Hz Butterworth filtering]
    B --> C[Annotation-guided cardiac-cycle segmentation]
    C --> D[7 time-domain features]
    C --> E[14 spectral features]
    D --> F[Envelope-ratio detector]
    E --> G[Spectral characterization]
    F --> H[MATLAB GUI and evaluation]
    G --> H
```

- Sampling rate: 4,000 Hz.
- Sixth-order Butterworth prototype; 12th-order bandpass realization before forward-backward filtering. No amplitude normalization.
- Reference TSV annotations identify S1, systole, S2 and diastole; segmentation is not automatic.
- Time features: systolic/diastolic RMS and energy, mean S1/S2 duration, envelope ratio.
- Spectral features: phase-specific relative band power, centroid, bandwidth and STFT power/variation.
- STFT: 50 ms Hamming window, 75% overlap, 2048-point FFT.
- Final recording-level rule: systolic-to-diastolic envelope ratio > approximately 1.3293. Spectral candidate regions are not confirmed murmur boundaries.

## Dataset and evaluation

The original manifest contains 3,163 recordings, with 3,162 valid time-feature rows. The feature-complete labeled partitions contain 1,998 training, 441 validation and 446 test recordings, separated by patient. Unknown labels are not treated as normal.

| Metric | Reported result |
|---|---:|
| Median passband energy retention | 95.56% |
| Median stopband energy reduction | 52.58 dB |
| Recording-level test accuracy | 87.89% |
| Test sensitivity | 66.22% |
| Test specificity | 92.20% |
| Test precision | 62.82% |
| Test F1-score | 64.47% |
| Test balanced accuracy | 79.21% |

Filter results are from a preliminary comparison of eight configurations on 16 training recordings. The recording-level test confusion matrix was TP=49, TN=343, FP=29, FN=25. The original patient-level test detector achieved 76.52% accuracy and 66.67% sensitivity. An exploratory mean-envelope patient rule achieved 92.37% accuracy on 131 validation patients; this is not independent test performance.

![Passband retention comparison](figures/01_Filter_Passband_Retention.png)

![Stopband reduction comparison](figures/02_Filter_Stopband_Reduction.png)

## Individual contributions

Syeda Aafiya Fathima: dataset preparation and annotation review, filter design/comparison, zero-phase preprocessing, cardiac-cycle segmentation, seven time-domain features, and integrated MATLAB GUI development and testing. Frequency-domain/STFT analysis and murmur-detection evaluation were led by teammate Fariha Farzeen Shafiullah. Integration and final reporting were collaborative.

## Repository structure

- `START_PROJECT.m` — GUI launcher.
- `gui/` — integrated MATLAB interface.
- `shared/` — filter settings and helper functions.
- `scripts/` — analysis, extraction, validation and detector experiments.
- `experimental_evidence/` — aggregate experiment tables and reported test metrics.
- `figures/` — aggregate analysis figures.
- `restore_local_data.py` — optional local restoration of original research CSVs.

## Running locally

Requires MATLAB with Signal Processing Toolbox. Python 3 is needed only for the optional local restoration helper.

The public-facing package intentionally excludes raw audio, annotations, patient-level feature tables and the recording manifest. The original submission ZIP is required to restore the exact precomputed tables; the repository alone is not a fully standalone reproduction.

1. Obtain the original dataset from [PhysioNet, CirCor DigiScope v1.0.3](https://physionet.org/content/circor-heart-sound/1.0.3/) and follow its license and attribution requirements.
2. Keep the extracted `training_data` directory under `data/` locally, or select it in the GUI.
3. If authorized to use the original submission archive, restore its required CSVs locally:

   ```sh
   python restore_local_data.py "path/to/original_submission.zip"
   ```

4. Open the repository root as the MATLAB Current Folder and run:

   ```matlab
   run('scripts/VERIFY_INTEGRATION.m')
   run('scripts/VERIFY_MANIFEST_LOOKUP.m')
   run('scripts/VERIFY_ORIGINAL_TEST_BASELINE.m')
   START_PROJECT
   ```

The original GUI was tested on representative normal, murmur-positive and missing-annotation recordings. Missing annotations must not produce unsupported predictions. The reorganized package has not been executed in MATLAB. Individual exploratory scripts may prompt for CSVs or create local outputs; review generated data before committing.

## Limitations and attribution

Offline academic research prototype, not a clinically validated diagnostic device. Sensitivity remains limited, and the test results have already been examined during development. The dataset is credited to Oliveira et al., *The CirCor DigiScope Dataset*, DOI: 10.13026/tshs-mw03. Collaborative source code should be published only with the team's permission; no new license is assigned here.
