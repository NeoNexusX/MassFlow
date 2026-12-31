# Baseline Correction

This page introduces the baseline correction module in MassFlow.



Authors: Leqiang Dong, Jingwei Dong

**Feedback:** If you find any problems while using MassFlow or reading the documentation, you can submit feedback through [GitHub Issues](https://github.com/NeoNexusX/MassFlow/issues), or contact us by email at 707244007@qq.com.

## Overview

The baseline in a mass spectrum is a background signal that changes slowly with *m/z*. When the baseline is too high, it may affect peak-intensity comparison, normalization, and peak picking.

Baseline correction first estimates the background curve and then subtracts it from the original intensities, making true peaks easier to distinguish from the background. MassFlow sets corrected intensities below 0 to 0 while keeping the *m/z* values and spatial coordinates unchanged.

- Input and output
  - The input is the mass-spectrometry data to be processed. Users only need to provide the data-file path; MassFlow automatically reads the *m/z* values and signal intensities for each pixel.
  - The output is baseline-corrected mass-spectrometry data. The *m/z* positions and pixel coordinates remain unchanged, while the intensities are replaced by the corrected values.

- Methods:

  - LocMin (`locmin_numba`): estimates the background trend from locally low-intensity positions in a spectrum. It is suitable for routine baseline correction.

  - SNIP (`snip_numba`): estimates the background progressively through repeated iterations. It is generally more suitable for data with dense peaks or obvious background variation, while preserving peak shapes well.

## Check Whether Baseline Correction Is Needed First

Baseline correction is not required for every dataset.

Before processing, check the original profile spectrum:

- If the background between peaks is already close to a stable level, with no obvious overall elevation or slow drift, baseline correction is unnecessary.
- If the background between peaks is clearly above the zero level and changes slowly with *m/z*, then baseline correction should be considered.


## Function Description

### Preprocessor.baseline_correction

```python
massflow.preprocess.api.PreprocessorAPI.baseline_correction(
    *,
    method: str = "locmin_numba",
    smooth: str = "none",
    span: float = 0.1,
    upper: bool = False,
    width: int = 5,
    niter: int = 15,
    baseline_scale: float = 1.0,
    m: int | None = None,
    decreasing: bool = True,
    backend: Literal["python", "cardinal"] = "python",
) -> Self
```

- Function: performs baseline correction on all spectra in batches.

- Parameters:
  - `method`: baseline correction method. The default is `"locmin_numba"`. Available methods are `"locmin_numba"` and `"snip_numba"`.
    - `"locmin_numba"`: Establishes baseline anchors based on local minima; this parameter is relatively intuitive and is suitable for use as a standard baseline correction method to start with;
    - `"snip_numba"`: Estimates the background iteratively; this can serve as an alternative option when peaks are densely packed or the background pattern is complex.
  
  - `baseline_scale`: baseline scaling factor in the range `(0, 1]`, default `1.0`. Smaller values make over-subtraction less likely; `1.0` subtracts the full baseline.
  - Parameters used with the LocMin Numba method:
    - `smooth`: LocMin smoothing method. `"none"` joins the local minima with straight lines; `"loess"` additionally smooths the resulting curve with local line fits. Default: `"none"`.
    - `span`: Loess smoothing span ratio (`0 < span <= 1`), default `0.1`. Larger values produce stronger smoothing. Only used with `smooth="loess"`.
    - `upper`: when `True`, local maxima are used as anchors to form an upper envelope. Default: `False`. Set it to `True` only when an upper envelope is needed; for ordinary baseline correction, keep it `False`.
    - `width`: neighborhood width for local-extrema detection, default `5`. Larger windows produce sparser anchors. A starting range of 5–9 is recommended. It must be an integer and `>= 3`.
    - `niter`: number of additional rounds of the loess smoothing, an integer `>= 0`, default `15`. Each round gives less weight to points that lie far from the previous curve; with `0`, the curve is fitted only once. Only used with `smooth="loess"`.
  
  - Parameters used with the SNIP Numba method:
    - `m`: SNIP window half-width in data points, at least `1`. `None` (default) means `100`. It never exceeds half the spectrum length; an excessively large window may cause over-subtraction.
    - `decreasing`: SNIP iteration direction. `True` means from large to small. `True` (coarse to fine) is usually more robust, while `False` (fine to coarse) gives higher priority to local structure.
  
  - `backend`: `"python"` (default) or `"cardinal"`. The Cardinal backend needs the [R environment](./r_environment_setup.md) and differs in three points: `niter`, `baseline_scale`, and `m` have no effect (changed values log a warning); SNIP takes its window from `width`; LocMin does not use `width`.


Example:

```python
from massflow.data_manager import MSDataManagerImzML
from massflow.preprocess import Preprocessor
from massflow.tools.plot import plot_spectrum
from massflow.tools.imzml_monkey_patch import risky_imzml_loader

with risky_imzml_loader():
    dm = MSDataManagerImzML(filepath="data/example.imzML")
    dm.load_head_data()

corrected = (
    Preprocessor(dm)
    .baseline_correction(method="locmin_numba", width=5, baseline_scale=1)
    .start()
)

plot_spectrum(
    base=dm.ms[0],
    target=corrected.ms[0],
    mz_range=(120.0, 300.0),
    intensity_range=(0.0, 50),
    metrics_box=False,
)

corrected.close()
dm.close()
```

This example performs the following steps:

1. Read the imzML data.
2. Estimate the baseline of each spectrum using the LocMin method.
3. Subtract the baseline from the original intensities.
4. Set corrected intensities below 0 to 0.
5. Display a comparison of the spectra before and after processing.

Example output (a measured MALDI spectrum of mouse kidney with a simulated background added):

`"locmin_numba"` method：

![baseline_locmin](https://neonexus-picture.oss-ap-southeast-1.aliyuncs.com/test/20270101003517872.jpg/kawu_tech_ez)

`"snip_numba"` method：

![baseline_snip](https://neonexus-picture.oss-ap-southeast-1.aliyuncs.com/test/20270101003446740.jpg/kawu_tech_ez)

## Overall Processing Workflow

```mermaid
graph TD
  A["Input raw spectrum"] --> B["Choose locmin_numba or snip_numba"]
  B --> C["Estimate background baseline"]
  C --> D["Adjust subtraction ratio with baseline_scale"]
  D --> E["Subtract estimated baseline from original intensity"]
  E --> F["Set negative intensities to 0"]
  F --> G["Output corrected data"]
```

## Error Handling and Logging

- The input data must be a non-empty one-dimensional NumPy array; otherwise, a `TypeError` or `ValueError` is raised.
- `baseline_scale` must be a finite value in `(0, 1]`; otherwise, a `ValueError` is raised.
- Only `"locmin_numba"` and `"snip_numba"` are supported. Any other method raises a `ValueError`.
- LocMin requires `width >= 3` and a `smooth` value of `"none"` or `"loess"`. With `"loess"`, `span` must be in `(0, 1]` and `niter` must be an integer `>= 0`. SNIP requires `m >= 1`. Otherwise, a `ValueError` is raised.
- When the step runs in a `Preprocessor`, these errors end the run with `RuntimeError: Async preprocessing pipeline failed.`; the original error is shown in the traceback as its cause.

## References

- [`preprocess/helper/baseline_correction_helper.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/helper/baseline_correction_helper.py): baseline correction dispatcher (`baseline_corrector`)
- [`preprocess/numba/baseline_correction_numba.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/numba/baseline_correction_numba.py): Numba-accelerated implementation (`baseline_locmin_numba`, `baseline_snip_numba`)
- [`preprocess/numba/extrema_numba.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/numba/extrema_numba.py): kernels for local extrema, prominence and peak boundaries
- [`preprocess/numba/loess_numba.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/numba/loess_numba.py): loess smoothing (`loess_jit`), based on W. S. Cleveland, *Robust Locally Weighted Regression and Smoothing Scatterplots*, Journal of the American Statistical Association 74 (1979), 829–836
- [`preprocess/flat_pre_fun.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/flat_pre_fun.py): `FlatPreprocess.baseline_correction_flat`, preprocessing entry point for flat data arrays
- [`preprocess/api.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/api.py): `PreprocessorAPI.baseline_correction`, API entry point for baseline correction
