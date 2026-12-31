# Normalization

This page introduces the normalization module in MassFlow.



Authors: Leqiang Dong, Jingwei Dong

**Feedback:** If you find any problems while using MassFlow or reading the documentation, you can submit feedback through [GitHub Issues](https://github.com/NeoNexusX/MassFlow/issues), or contact us by email at 707244007@qq.com.

## Overview

The overall signal intensity of different pixels may be affected by tissue thickness, sample amount, ionization efficiency, and changes in instrument response. Intensity normalization adjusts each spectrum to a comparable scale, reducing the effect of a spectrum being globally stronger or weaker on ion images and downstream statistical analysis.

- Input and output
  - The input is the mass-spectrometry data to be processed. Users only need to provide the data-file path; MassFlow automatically reads the *m/z* values and signal intensities for each pixel.
  - The output is normalized mass-spectrometry data. The *m/z* positions and pixel coordinates remain unchanged, while the intensities are replaced by normalized values.
- Methods
  - TIC (Total Ion Current) normalization (`tic_numba`): scales each spectrum so that the sum of all intensities equals a specified value.
  - RMS (Root Mean Square) normalization (`rms_numba`): scales each spectrum so that its RMS equals a specified value.
  - Reference-peak normalization (`ref_numba`): scales each spectrum so that the signal near a specified *m/z* value is normalized to a target value.

## Function Description

### Preprocessor.normalization

```python
massflow.preprocess.api.PreprocessorAPI.normalization(
    *,
    method: str = "tic_numba",
    scale: float | None = None,
    ref: float | None = None,
    ref_tolerance: float = 0.1,
    backend: Literal["python", "cardinal"] = "python",
) -> Self
```

- Function: performs normalization on all spectra in batches.

- Parameters:

  - `method`: normalization method, default `"tic_numba"`. Three methods are available: `"tic_numba"`, `"rms_numba"`, and `"ref_numba"`.

    - `"tic_numba"` normalizes based on the total ion current of each mass spectrum. This is suitable for situations where you want to reduce differences in the overall total signal intensity across different pixels.
    - `"rms_numba"`: Normalizes based on the root-mean-square (RMS) intensity of each mass spectrum. Since intensities are squared when calculating the RMS, high-intensity signals have a relatively greater impact on the normalization factor.
    - `"ref_numba"`: Normalizes based on a specified reference peak. Use this when known internal standard peaks or other clear and stable reference signals are present in the experiment.

  - `scale`: optional target value. It must be finite and non-negative. After normalization, the total intensity (TIC), the RMS, or the intensity of the reference peak equals this value. If it is `None` (default), the Python backend uses the number of points in each spectrum for TIC and RMS, and 1 for the reference peak. A common use is to set TIC-normalized data to 1,000 or 10,000 for easier numerical display.

  - `ref`: target internal-standard *m/z* value for `method="ref_numba"`; setting it explicitly is recommended. If it is omitted, the value in the middle of the *m/z* data of the current batch is used as a temporary reference, which can differ between batches. The Cardinal backend always requires `ref`.

  - `ref_tolerance`: matching tolerance for the reference peak, used by `ref_numba` on the Python backend. Default: `0.1 Da`. The value must be finite and non-negative. Cardinal ignores a non-default value with a warning.

  - `backend`: `"python"` (default) or `"cardinal"`. The tolerance-matching and preserve-on-failure behavior described below applies to the Python backend; Cardinal uses its own reference-matching rules and needs the [R environment](./r_environment_setup.md).

Example:

```python
from massflow.data_manager import MSDataManagerImzML
from massflow.preprocess.preprocessor import Preprocessor
from massflow.tools.plot import plot_spectrum

FILE_PATH = "data/example.imzML"
dm = MSDataManagerImzML(filepath=FILE_PATH)
dm.load_head_data()

normalized = (
    Preprocessor(dm)
    .noise_reduction(method="gaussian_numba", window=7)
    .normalization(method="tic_numba")
    .start()
)

plot_spectrum(
    base=dm.ms[100],
    target=normalized.ms[100],
    mz_range=(400.0, 420.0),
    metrics_box=True,
)
normalized.close()
dm.close()
```

This example performs the following steps:

1. Read the imzML data.
2. Smooth each spectrum with a Gaussian filter.
3. Calculate the total ion current of each smoothed spectrum.
4. Scale every signal intensity in each spectrum by the same factor, so that the total intensity equals the number of points in the spectrum (the default `scale`).

![image-20260430140609289](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/image-20260430140609289.jpg_view)



### Overall Workflow

```mermaid
graph TD
  A["Input intensities of each spectrum"] --> B["Choose TIC, RMS, or reference peak"]
  B --> C["Calculate normalization reference for the current spectrum"]
  C --> D["Determine target scale"]
  D --> E["Scale the entire spectrum by the same factor"]
  E --> F["Keep m/z values and spatial coordinates unchanged"]
  F --> G["Output normalized data"]
```



## Method Details

### TIC Normalization (`tic_numba`)

The entire spectrum is scaled according to the sum of all signal intensities in that spectrum. After normalization, the sum of all signal intensities in one spectrum equals `scale`. By default, this is the number of points in the spectrum, which makes the mean intensity 1.

Use case: suitable for reducing differences in total signal amount between pixels so that spectra from different pixels can be compared more easily.

### RMS Normalization (`rms_numba`)

All peaks are scaled according to the root mean square intensity of the spectrum,
$RMS=\sqrt{\frac{1}{n}\sum_{i=1}^{n}x_i^2}$. After normalization, the RMS of the spectrum equals `scale`. By default, this is the number of points in the spectrum.

Since intensity is squared during the calculation, high-intensity signals contribute relatively more to the RMS value. Therefore, RMS normalization and TIC normalization may produce different scaling results for mass spectra with different intensity distributions.

### Reference-Peak Normalization (`ref_numba`)

The following matching and warning rules describe the Python backend.

Reference-peak normalization uses a predefined ion peak as a reference and scales the other peaks in each spectrum according to the intensity of that reference peak. If `scale` is set, the normalized result is multiplied by `scale`.

Set `ref` explicitly to the internal-standard or other stable reference ion, and choose `ref_tolerance` in Da. Do not rely on the temporary per-batch reference that is used when `ref` is omitted. The nearest m/z point within tolerance supplies the normalization intensity. If no point matches, or the matched intensity is non-positive or NaN, that spectrum keeps its original intensities (without applying `scale`), and a warning summarizes the affected spectra.



The following figures show ion images produced after the three normalization methods:

TIC normalization (`tic_numba`):

![ion_500_2000_2](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260815221630080.jpg_view)

RMS normalization (`rms_numba`):

![ion_500_2000_1](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260815221602925.jpg_view)

Reference-peak normalization (`ref_numba`) with `ref=500`:

![ion_500_2000_3](https://official-oss.oss-cn-hongkong.aliyuncs.com/docs/20260815221707408.jpg_view)

## Error Handling and Logging

- Input validation: the input data must be a NumPy array; otherwise, a `TypeError` is raised. Empty or multi-dimensional arrays raise a `ValueError`.

- `method` validation: only `"tic_numba"`, `"rms_numba"`, and `"ref_numba"` are supported; otherwise, a `ValueError` is raised.

- `scale` and `ref_tolerance` validation: both must be finite and non-negative; otherwise, a `ValueError` is raised.

- When the step runs in a `Preprocessor`, these errors end the run with `RuntimeError: Async preprocessing pipeline failed.`; the original error is shown in the traceback as its cause.

- TIC and RMS normalization set all intensities of a spectrum to 0 if its TIC or RMS is not positive or is NaN.

- When using `ref_numba`, check that `ref` lies within the *m/z* range of the data. Unmatched or non-positive/NaN reference intensities preserve the input spectrum and produce a summary warning.

  

## References

- [`preprocess/helper/normalizer_helper.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/helper/normalizer_helper.py): normalization dispatcher (`normalizer`)
- [`preprocess/numba/normalization_numba.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/numba/normalization_numba.py): Numba-accelerated implementation (`normalizer_numba`)
- [`preprocess/flat_pre_fun.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/flat_pre_fun.py): `FlatPreprocess.normalization_flat`, preprocessing entry point for flat data arrays
- [`preprocess/api.py`](https://github.com/NeoNexusX/MassFlow/blob/main/src/massflow/preprocess/api.py): `PreprocessorAPI.normalization`, API entry point for normalization
