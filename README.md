# sBOSC

**Detection of neural oscillations in the source space of MEG data.**

![MATLAB](https://img.shields.io/badge/MATLAB-R2021b%2B-e16737) ![FieldTrip](https://img.shields.io/badge/FieldTrip-20230118-3572a5) [![Psychophysiology](https://img.shields.io/badge/Psychophysiology-10.1111%2Fpsyp.70345-1f6feb)](https://doi.org/10.1111/psyp.70345)

sBOSC (source-BOSC) finds oscillatory episodes directly in source-reconstructed MEG data. It identifies **where** (voxel), **when** (start and end), and **at which frequency** neural oscillatory episodes occur.

![**sBOSC: Identification of oscillatory episodes**](README_media/hero.png)

Three sources oscillate in bursts at 6, 10 and 20 Hz, on a background of noise, in 30 s of simulated MEG. sBOSC finds where they are and when and at which frequency they oscillate.

## How it works

```mermaid
flowchart LR
  A[MEG sensors] --> B[Beamformer<br/>sBOSC_beamforming]
  B --> C[Aperiodic background<br/>sBOSC_aperiodic]
  C --> D[Time-frequency<br/>sBOSC_timefreq]
  D --> E[Local and spatial peaks<br/>sBOSC_spatialpeaks]
  E --> F[Episodes<br/>sBOSC_episodes<br/>sBOSC_connect_episodes]
  F --> G[False discovery rate<br/>sBOSC_fdr]
```

- **Aperiodic threshold.** The 1/f background of each voxel is estimated with specparam (FOOOF). Its 95th percentile is the threshold.
- **Local and spatial peaks.** An oscillation must be a peak in frequency and a maximum among its neighbours (1.5 cm).
- **Leakage removal.** Peaks explained by a stronger source further away are removed with the resolution matrix of the beamformer.
- **Episodes.** At least 3 cycles.
- **False discovery rate.** A control signal without oscillations, analysed in the same way, gives the proportion of false episodes.

## Installation

Clone the repository and add it to the MATLAB path together with FieldTrip.

```matlab
addpath(genpath('C:\Toolbox\sourceBOSC\sourceBOSC'))
addpath('C:\Toolbox\fieldtrip-20230118')
ft_defaults
```

**Requirements:** MATLAB with the Image Processing, Statistics and Machine Learning, and Optimization toolboxes; [FieldTrip](https://www.fieldtriptoolbox.org/) (v20230118); [Brainstorm](https://neuroimage.usc.edu/brainstorm/Tutorials/Fooof) for specparam. Parallel Computing Toolbox is optional.

## Quick start

30 s of simulated MEG with three sources, each with five bursts at random times: frontal at 6 Hz (5 cycles), occipital at 10 Hz (8 cycles) and left motor at 20 Hz (8 cycles).

```matlab
%% 1. Simulate MEG and reconstruct the sources
rng(2)
src = [2320 1502 2963];  freq = [6 10 20];  cycles = [5 8 8];
cfg = [];
cfg.fsample = 512;  cfg.length = 30;  cfg.apgenerators = 'ROI';
k = 0;
for s = 1:3
    for b = 1:5
        k = k + 1;
        cfg.events(k) = struct('voxel', src(s), 'freq', freq(s), 'cycles', cycles(s), 'snr', 1);
    end
end
simsignal = sBOSC_SimulateSignalSource(cfg);
source    = sBOSC_SimulateBeamformer(simsignal, struct('resamplefs', 256));

%% 2. Aperiodic background and threshold
ap  = sBOSC_aperiodic(source, struct('datatype', 'continuous'));
cfg = [];  cfg.frex = exp(0.6:0.1:3.7);  cfg.frex_window = 3;  cfg.resamplefs = 128;
[fou, thshld, frex, fs] = sBOSC_timefreq(source, ap, cfg);

%% 3. Peaks, leakage removal and episodes
cfg = [];  cfg.resolution = source.resolution;  cfg.sigma = ap.sigma;
cfg.frex = frex;  cfg.fsample = fs;  cfg.frex_window = 3;
[spk, ~, fou] = sBOSC_spatialpeaks(fou, thshld, cfg);
epis = sBOSC_episodes(spk, fou, thshld, struct('frex', frex, 'fsample', fs));
cfg = [];  cfg.fsample = fs;  cfg.frex = frex;  cfg.time = size(spk, 4);  cfg.frex_window = 3;
conepis = sBOSC_connect_episodes(cfg, epis);

%% 4. False discovery rate
cfg = [];  cfg.frex = exp(0.6:0.1:3.7);  cfg.frex_window = 3;  cfg.resamplefs = 128;
cfg.fdr = 0.05;
[conepis, cut] = sBOSC_fdr(cfg, conepis, source, ap, thshld);

%% 5. Keep the reliable episodes (fdr <= 0.05) of every cortical voxel
reliable = conepis;
for j = 1:size(conepis, 2)
    e = conepis{1, j};
    if ~isempty(e), reliable{1, j} = e([e.fdr] <= 0.05); end
end
```

## Step by step

The figures show 5 s of the recording with one burst of each source, one after the other. Each source keeps its colour in all the figures.

### 1. Simulated signal and source reconstruction

The bursts are generated at the three voxels, on a 1/f background produced by one random voxel per region of the AAL atlas, and everything is projected to the sensors. `sBOSC_SimulateBeamformer` reconstructs each voxel with an LCMV beamformer and returns the resolution matrix. With real data, use `sBOSC_beamforming`. At the sensor, the three sources and the background are mixed.

![**Oscillatory signal at the sources, projected to sensors**](README_media/signal.png)

### 2. Aperiodic background

`sBOSC_aperiodic` fits specparam to the spectrum of each voxel and removes the peaks. The aperiodic spectrum becomes a time series with random phase: the same 1/f background, without oscillations.

![**Spectrum of the data and of the aperiodic signal at the three sources**](README_media/spectrum.png)

### 3. Time-frequency and threshold

`sBOSC_timefreq` decomposes the data and the aperiodic signal with the same wavelets. The threshold of each voxel and frequency is the 95th percentile of the aperiodic power: 5 % of the background without oscillations exceeds it. Most of the time the data overlap with the aperiodic signal; during the bursts, power rises well above the threshold and forms a second peak on the right.

![**Power of the aperiodic signal and of the data, and the threshold, at the three sources**](README_media/threshold.png)

Over time, the power of the bursts exceeds the threshold, but so do small, brief stretches of the background (black contour): by definition, 5 % of it lies above the threshold.

![**Power relative to the threshold at the three sources**](README_media/timefreq.png)

### 4. Local and spatial peaks

A point is a local peak if it is a maximum in frequency above the threshold, and a spatial peak if it is also higher than its nearest (18 voxels) neighbours within 1.5 cm.

![**Local and spatial peaks at the three sources**](README_media/peaks.png)

### 5. Leakage removal

The beamformer spreads each source over a large part of the brain, and the spread has secondary maxima far from the source: spatial peaks that are only leakage. `sBOSC_spatialpeaks` predicts the leakage of each source with the resolution matrix and removes the peaks it explains.

![**Spatial peaks after leakage removal**](README_media/leakage.png)

Each map shows, seen from above, the voxels with a spatial peak at the frequency of one burst of each source, at any time point of the burst. Hollow circles are peaks removed as leakage. The filled grey circles left are mostly background noise, which should be removed in the following steps.

### 6. Episodes

The points above the threshold with a spatial peak within 1.5 cm are grouped into episodes. `sBOSC_episodes` keeps those of at least 1 cycle. `sBOSC_connect_episodes` merges episodes close in time and frequency, trims the spread of the wavelet and keeps those of at least 3 cycles.

![**Episodes at the three sources**](README_media/episodes.png)

Background noise crosses the threshold often, but only briefly: most of its episodes last only a cycle or two. In contrast, oscillations, as defined here (the BOSC family of methods), stay above the threshold for several cycles in a row. Requiring at least 3 cycles therefore removes most of the false points while keeping most of the real ones.

### 7. False discovery rate

`sBOSC_fdr` analyses a control signal without oscillations in the same way. For each frequency and height (`peak_ratio`), the rate of control episodes divided by the rate of data episodes is the FDR. Each episode gets its value in `.fdr`, and `cut` gives, for each frequency, the lowest height with FDR ≤ 0.05. In grey, the heights rejected at each frequency; where no height reaches FDR ≤ 0.05, the whole column is grey.

![**Episodes kept and rejected by the FDR**](README_media/fdr.png)

Episodes higher than any episode of the control get `fdr = 0`: no false episode is expected at that height. This is the case of most bursts.

The final episodes of the three voxels, with `fdr <= 0.05`:

![**Definitive episodes of the three voxels**](README_media/episodes_fdr.png)

## Whole-brain view: step by step.

Instead of looking at one voxel at a time, sBOSC analyses all voxels together. Each panel shows time against frequency, adding up all cortical voxels: the colour says whether the points belong to a source (its colour) or are false (grey).

![**sBOSC steps: all voxels**](README_media/steps.png)


## Output

`conepis` is a cell array `{nTrials x 1925}`, one cell per cortical voxel. Each cell holds the episodes of that voxel:

| Field | Content |
|---|---|
| `freq` | Frequency (Hz) |
| `timeps` | Time points (samples at `fs`) |
| `dur_sec`, `dur_cyc` | Duration in seconds and cycles |
| `power` | Mean power |
| `power_ratio`, `peak_ratio` | Mean and maximum power / threshold |
| `fdr` | Expected proportion of false episodes at this height |

## Functions

| Name | Information |
|---|---|
| `sBOSC_beamforming` | LCMV source reconstruction of real data |
| `sBOSC_aperiodic` | Aperiodic (1/f) background as a time series |
| `sBOSC_timefreq` | Complex time-frequency coefficients and threshold |
| `sBOSC_spatialpeaks` | Local and spatial peaks, leakage removal |
| `sBOSC_episodes` | Episodes per cortical voxel |
| `sBOSC_connect_episodes` | Merge, trim and minimum duration |
| `sBOSC_fdr` | False discovery rate of each episode |
| `sBOSC_SimulateSignalSource` | Simulated MEG with oscillations at chosen voxels |
| `sBOSC_SimulateBeamformer` | Source reconstruction of the simulation |
| `sBOSC_Stats` | Recall and precision against the simulated ground truth |
| `sBOSC_sourcefig`, `sBOSC_nii` | Brain maps and NIfTI export |

Real data: `Scripts/OMEGA/Batch_OMEGA.m` and `Scripts/HCP/Batch_HCP.m` run the whole pipeline.


## Citation

Stern, E., Niso, G., & Capilla, A. (2026). sBOSC: A method for source-level identification of neural oscillations in electromagnetic brain signals. *Psychophysiology*, *63*(6), e70345. https://doi.org/10.1111/psyp.70345
