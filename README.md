# Clustering of LTI Systems

MATLAB research code for [Clustering of LTI systems](https://doi.org/10.1016/j.sysconle.2026.106566), Xiaoquan Tang and Tianshi Chen.

## Data

Measurement data are distributed separately in `dataset_bdpmm/current` and `dataset_bdpmm/vibration`; they are not included in this repository. The supplied small `AMI_*.mat` and `params_*.mat` files are saved experiment results, not measurement datasets.

## Running

1. Open this repository in MATLAB. The code uses parallel computing (`parcluster`, `parpool`); configure the worker count in `main.m` for your machine (the supplied setting is 50).
2. Replace the original machine-specific `/home/tangxiaoquan/1.0kW` path and its `addpath` calls in `main.m`: add this repository's `basis functions` and `TDMS_reader` folders, and the separate dataset's `current` and `vibration` folders.
3. Select the method in `main.m` (for example `method = {'BDPMM'}`). The supplied default is `RLS-K`.
4. Run `main.m`; use `boxplot.m` to compare saved results. See `Readme.txt` for the original instructions.

Original research code is preserved. Experiments have not been rerun or dependencies exhaustively validated for this upload. Dataset files and macOS metadata are excluded.
