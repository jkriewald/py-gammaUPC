# gammaupc

[![CI](https://github.com/jkriewald/py-gammaUPC/actions/workflows/ci.yml/badge.svg)](https://github.com/jkriewald/py-gammaUPC/actions/workflows/ci.yml)

Unofficial python wrapper for [`gamma-UPC` v1.8](https://www.lpthe.jussieu.fr/~hshao/gammaupc.html).


## Requirements

- `Python ≥ 3.9`
- `NumPy`
- For the build system: `meson-python>=0.15` and `ninja`
- A Fortran compiler (`gfortran` recommended)
- (Optional) for testing: `pytest`

## Features

- Process-local caching of interpolation grids (no recomputation)
- Independent backend per Python process (safe multiprocessing)
- Automatic reuse of identical beam configurations
- Fully vectorized flux evaluation (NumPy-compatible)
- Thread-safe (process-isolated backend)
## Installation
Download or clone the repository, from the root directory:
```bash
pip install .
```

For development or testing, install the test extras:
```bash
pip install ".[test]"
```

Run the quick test subset via
```bash
pytest tests/test_api_basics.py tests/test_photon_density.py tests/test_q2_and_singlebeam.py
```

Run the full test suite via (will take ~ 30 mins)
```bash
pytest
```

The full suite includes `tests/test_flux_x1x2.py` and `tests/test_luminosity.py`, which build and reuse larger gamma-UPC interpolation grids and can take several minutes.

## Usage
`gamma-UPC` provides the $\gamma\gamma$-fluxes from elastic $pp$, $pA$ and $AA$ collisions, as well as convenience methods for $2\to1$ resonance production in $\gamma\gamma \to X$.
As in the original [`fortran` code](https://www.lpthe.jussieu.fr/~hshao/gammaupc.html) by Hua-Sheng Shao and David d'Enterria (published in [JHEP 2209 (2022) 248 [arXiv:2207.03012 [hep-ph]]](http://arxiv.org/abs/2207.03012)), either the electric dipole form factors (EDFF) or charge form factors (ChFF) can be chosen, as well as a hard-sphere or Woods-Saxon model for the nuclei.

Import the module and instantiate a beam-configuration via

```python
from gammaupc import GammaUPC

g = GammaUPC.get(beam1='p', beam2='p', ebeam1=6500., ebeam2=6500.)
```
The function `flux_x1x2(x1, x2)` returns the photon–photon luminosity density
\[
\text{flux}(x_1,x_2) = \frac{d^2 N}{dx_1 dx_2}
= \frac{1}{x_1 x_2}\frac{d^2 N}{dE_1 dE_2}.
\]
```python
print(g.flux_x1x2(x1=1e-3, x2=2e-3))
```
which outputs

```bash
===============================================================
 |                                                             |
 |                       __    __  _______    ______           |
 |                      |  \  |  \|       \  /      \          |
 |   __      __         | $$  | $$| $$$$$$$\|  $$$$$$\         |
 |  |  \    /  \ ______ | $$  | $$| $$__/ $$| $$   \$$         |
 |   \$$ \/  $$ |      \| $$  | $$| $$    $$| $$               |
 |     \$$  $$   \$$$$$$| $$  | $$| $$$$$$$ | $$   __          |
 |      \$$$$           | $$__/ $$| $$      | $$__/  \         |
 |      | $$             \$$    $$| $$       \$$    $$         |
 |       \$$              \$$$$$$  \$$        \$$$$$$          |
 |                                                             |
 |    A library for exclusive photon-photon processes in       |
 |    ultraperipheral proton and nuclear collisions            |
 |                                                             |
 |    By Hua-Sheng Shao (LPTHE) and David d'Enterria (CERN)    |
 |                                                             |
 |    Please cite arXiv:2207.03012                             |
 |                                                             |
 ===============================================================
 INFO: generate grid of photon-photon flux in pp (will take tens of seconds)
 237.2327938559576
 ```
 The generated grid will be cached such that after initialisation repeated calls of the flux are cheap.
 Each `python` process also owns its own `fortran` backend to make things thread-safe.
 Instances of `GammaUPC` are cached by beam-configuration for the duration of the `python` process, such that they don't need to be re-initialised.
 Furthermore, the `flux` method is fully vectorized and accepts `numpy` arrays (or array-like) for `x1` and `x2` (of the same shape).

 Vectorized usage:

```python
import numpy as np

x = np.logspace(-6, -1, 10000)
y = np.logspace(-6, -1, 10000)

f = g.flux_x1x2(x,y)
```
which returns
```python
array([3.10118119e+09, 3.09345250e+09, 3.08574300e+09, ...,
       7.02461428e-04, 6.98848131e-04, 6.95251867e-04], shape=(10000,))
```

and preserves shapes

```python
import numpy as np

x = np.logspace(-6, -1, 10000).reshape(100,100)
y = np.logspace(-6, -1, 10000).reshape(100,100)

f = g.flux_x1x2(x,y)
```
which returns
```python
array([[3.10118119e+09, 3.09345250e+09, 3.08574300e+09, ...,
        2.43428457e+09, 2.42821348e+09, 2.42215748e+09],
       [2.41611654e+09, 2.41009062e+09, 2.40407969e+09, ...,
        1.89619190e+09, 1.89145920e+09, 1.88673826e+09],
       [1.88202908e+09, 1.87733161e+09, 1.87264583e+09, ...,
        1.47675810e+09, 1.47306939e+09, 1.46938985e+09],
       ...,
       [2.96888626e-03, 2.95532062e-03, 2.94181205e-03, ...,
        1.88877355e-03, 1.87982375e-03, 1.87091292e-03],
       [1.86204090e-03, 1.85320753e-03, 1.84441267e-03, ...,
        1.16363898e-03, 1.15790132e-03, 1.15218960e-03],
       [1.14650373e-03, 1.14084359e-03, 1.13520908e-03, ...,
        7.02461428e-04, 6.98848131e-04, 6.95251867e-04]], shape=(100, 100))
```


 Supported beams are (as in the original `gamma-UPC`):
 `'p', 'H2', 'Li7', 'Be9', 'B10', 'B11', 'C13', 'C14', 'N14', 'N15', 'O16', 'Ne20', 'Mg24', 'Mg25', 'Al27', 'Si28', 'Si29', 'Si30', 'P31', 'Cl35', 'Cl37', 'Ar40', 'K39', 'Ca40', 'Ca48', 'Ni58', 'Ni60', 'Ni61', 'Ni62', 'Ni64', 'Cu63', 'Kr78', 'Ag110', 'Sb122', 'Xe129', 'Xe132', 'Nd142', 'Er166', 'W186', 'Au197', 'Pb207', 'Pb208'`

By default, the electric dipole form-factors are used. The charge form-factors can be enabled in the beam-configuration via
```python
g = GammaUPC.get(beam1='p', beam2='p', ebeam1=6500., ebeam2=6500., FF='ChFF')
```
When calculating the flux for $pA$ or $AA$ collisions, one can further switch between a hard sphere or Woods-Saxon model of the nucleon density distributions as inputs for the optical Glauber geometry calculation.
They can be switched as
```python
gPbPb = GammaUPC.get(beam1='Pb208', beam2='Pb208', ebeam1=2760., ebeam2=2760.,  FF='ChFF')

print(gPbPb.flux_x1x2(x1=1e-3, x2=2e-3, nuclear_profile='WS'))
```
outputting
```bash
 INFO: generate grid of photon-photon flux in AB (will take a few minutes)
 INFO: Two photon UPCs in Pb208+Pb208 collisions
 INFO: generate a grid for TABhat in Woods Saxon (may take a few seconds)
 INFO: generate A grid for TAhat in Woods-Saxon (may take a few seconds)
 INFO: generate B grid for TAhat in Woods-Saxon (may take a few seconds)
 INFO: generate grid of photon number density from charge form factor of beam=           1
 INFO: it will take a few minutes !
100% |*************************************|
3782882339.5662394
```
for the Woods-Saxon model or

```python
print(gPbPb.flux_x1x2(x1=1e-3, x2=2e-3, nuclear_profile='HS'))
```
outputting
```bash
 INFO: generate grid of photon-photon flux in AB (will take tens of seconds)
 INFO: Two photon UPCs in Pb208+Pb208 collisions
 INFO: generate a grid for TABhat in hard sphere (may take a few seconds)
3343822399.278047
```
for the hard sphere model.

Finally, the survival probabilities can be forced to be 1 via the optional argument
```python
g.flux_x1x2(..., ignore_survival_suppression=True)
```

There are also (vectorized) convenience methods for the (differential) di-photon luminosities $\mathcal L_{\gamma\gamma}$ and $\frac{d\mathcal L_{\gamma\gamma}}{d W_{\gamma\gamma}}$ available via
```python
g.lumi(scale)
```
and
```python
g.diff_lumi(scale)
```
with the same options for nuclear modeling as the `flux` method and `scale` can be either a real scalar or array-like.

### Cross section calculation

For a subprocess \(\gamma\gamma \to X\) with partonic cross section \(\hat\sigma(\hat s)\),
the UPC cross section is obtained as

\[
\sigma = \int dx_1 dx_2\; \text{flux}(x_1,x_2)\; \hat\sigma(x_1 x_2 s),
\]

where \(s = 4 E_1 E_2\).

## License and Attribution

This package includes a vendored copy of the `gamma-UPC` Fortran code:

  Hua-Sheng Shao and David d'Enterria  
  https://www.lpthe.jussieu.fr/~hshao/gammaupc.html  
  arXiv:2207.03012

The original `gamma-UPC` source code does not include an explicit software license.
As a result, all rights are retained by the original authors.

The included Fortran source code is provided here for convenience only.
Users are responsible for ensuring that their use complies with the
authors' terms and applicable copyright laws.

This repository only provides an interface layer.

The Python wrapper code in this repository is licensed under the MIT License
(see LICENSE file). This license does **not** apply to the bundled `gamma-UPC`
source code.

## Citation

If you use this package, please cite:

- H.-S. Shao and D. d'Enterria, JHEP 2209 (2022) 248  
  https://arxiv.org/abs/2207.03012

and optionally this wrapper if relevant.
