# AmpMT

**Bayesian estimation of earthquake moment tensors from P-wave first-motion polarities and amplitudes**

AmpMT is a Fortran 2008 program for estimating unit seismic moment tensors (MTs), including non-double-couple (non-DC) components, from P-wave first-motion polarity and amplitude observations. It uses Markov chain Monte Carlo (MCMC) sampling with parallel tempering to explore the posterior distribution of the MT and quantify its uncertainty.

The method is described in [Akuhara et al. (2025), *Earth, Planets and Space*](https://doi.org/10.1186/s40623-025-02279-6), where it was applied to aftershocks of the 2024 Noto Peninsula earthquake.

## Features

- Full unit MT inversion, including isotropic (ISO) and compensated linear vector dipole (CLVD) components.
- Optional double-couple (DC) constraint and polarity-only inversion.
- Joint use of first-motion polarities and relative P-wave amplitudes.
- Bayesian treatment of polarity reliability at individual stations.
- MPI-parallel MCMC sampling with parallel tempering.
- Posterior samples of MT components, principal axes, source types, and polarity reliability.
- Prediction of P-wave radiation patterns using the accompanying `mt2amp` utility.

AmpMT currently supports **one earthquake per run**. It does not estimate hypocenters, ray paths, absolute seismic moments, or propagation and site corrections. These must be determined independently where needed.

## Method

A symmetric unit MT is represented by five independent parameters following the parameterization of Tape and Tape (2015): two for its eigenvalues and three for its orientation. For a ray direction **n**, the theoretical P-wave radiation coefficient is

$$
R_P = \mathbf{n}^{\mathsf{T}}\mathbf{M}\mathbf{n}.
$$

The sign of this coefficient predicts the first-motion polarity. Its magnitude describes the relative source radiation amplitude. The polarity likelihood assigns probability $q_j$ to a matching polarity at station $j$ and $1-q_j$ to a mismatch. The station-specific reliability parameters are sampled with uniform priors between 0.65 and 1. The amplitude likelihood is evaluated using signed, corrected amplitudes in linear space; an amplitude scale factor and common amplitude-error standard deviation are treated through their analytical maximum-likelihood estimates rather than sampled explicitly.

Parallel tempering facilitates exploration of multimodal posterior distributions. Only samples from chains at unit temperature after burn-in are retained for posterior analysis. See Section 3.2 of [Akuhara et al. (2025)](https://doi.org/10.1186/s40623-025-02279-6) for the derivation and methodological details.

## Requirements

- GNU Fortran (verified with version 12.3.0)
- Open MPI (verified with version 4.1.2)
- FFTW3 development library (linked by the current Makefile)
- GNU Make

For example, on Ubuntu or Debian:

```bash
sudo apt install gfortran openmpi-bin libopenmpi-dev libfftw3-dev make git
```

## Installation

```bash
git clone https://github.com/akuhara/AmpMT.git
cd AmpMT/src
make
cd ..
```

Two executables are generated in `bin/`:

| Executable | Description |
| --- | --- |
| `ampmt` | Bayesian MT inversion |
| `mt2amp` | Calculation of P-wave radiation coefficients from a given MT |

The default Makefile uses the MPI Fortran wrapper `mpif90` and debugging options. Edit `FC`, `FFLAGS`, and `FFTW` in [`src/Makefile`](src/Makefile) as appropriate for your system. For production runs, optimized compiler options may improve performance. Use serial `make` rather than parallel `make -j` with the current dependency rules.

To rebuild after changing compiler options:

```bash
cd src
make clean
make
```

## Quick start

Prepare three plain-text files in a working directory: `params.in`, `obs.dat`, and `station.list`. The following examples use a subset of the Noto earthquake observations included in the original README. They demonstrate the input format, not a scientifically validated inversion or convergence benchmark.

### 1. Parameter file (`params.in`)

```ini
polarity_file = obs.dat
station_file = station.list
n_procs = 4
n_iter = 20000
n_burn = 10000
n_interval = 100
n_chains = 5
n_cool = 1
temp_high = 300.0
dc_only = F
sample_prior = F
use_amp = T
```

### 2. Observation file (`obs.dat`)

```text
75 240129.162657 37.89743 137.71090 11.303
N_OBS 8
S18A 67.5 160.4 U 0.127270788244829
S14A 222.3 139.0 U 0.922355355570759
S13A 304.6 135.2 D -0.560374488663066
S15A 169.4 124.9 U 0.0488284060526949
S17A 19.3 122.4 U -1.0623461853513
S19A 100.4 120.4 D -0.0267965193199355
S21A 64.8 111.5 D -0.669528277096184
S10A 226.9 110.0 U -0.481746686896991
```

### 3. Station file (`station.list`)

```text
S18A 37.907917 137.743073 -1520
S14A 37.849492 137.655698 -1275
S13A 37.938550 137.635842 -1597
S15A 37.799720 137.733750 -983
S17A 37.996615 137.755077 -1643
S19A 37.877072 137.849167 -1595
S21A 37.958532 137.875622 -1815
S10A 37.792092 137.568768 -418
```

### 4. Run the inversion

From the directory containing the three input files:

```bash
mpirun -np 4 /path/to/AmpMT/bin/ampmt params.in
```

Replace `/path/to/AmpMT` with the actual installation path. The number of MPI processes must match `n_procs`. Results are written to the current working directory. Use a separate directory for each event and each inversion configuration to avoid overwriting results.

## Input file formats

### Parameter file

Specify all of the following parameters using `name = value` syntax.

| Parameter | Description |
| --- | --- |
| `polarity_file` | Path to the observation file. |
| `station_file` | Path to the station list. |
| `n_procs` | Number of MPI processes; must match `mpirun -np`. |
| `n_iter` | Number of MCMC iterations per chain. |
| `n_burn` | Number of initial iterations discarded as burn-in. |
| `n_interval` | Interval between retained samples and progress reports; use an integer greater than 1. |
| `n_chains` | Number of MCMC chains per MPI process. |
| `n_cool` | Number of chains initialized at unit temperature per MPI process. |
| `temp_high` | Upper bound for the initialization of heated-chain temperatures. |
| `dc_only` | `T`: restrict the MT to DC; `F`: allow non-DC components. |
| `sample_prior` | `T`: sample without evaluating the data likelihood; `F`: perform inversion. |
| `use_amp` | `T`: use polarities and amplitudes; `F`: use polarities only. |

The total number of chains is `n_procs * n_chains`. For parallel tempering, choose `1 <= n_cool < n_chains` and `temp_high > 1`. Choose `0 <= n_burn < n_iter` with enough retained samples. The short quick-start settings are for demonstration only. For research applications, assess convergence, mixing, and sensitivity to the sampling settings. Prior-only and polarity-only runs do not provide a meaningful fitted amplitude scale factor.

### Observation file

The first line contains event metadata:

```text
[event_id] [yymmdd.HHMMSS] [latitude] [longitude] [depth_km]
```

The second line specifies the number of observations:

```text
N_OBS [number_of_observations]
```

Each subsequent line contains one station observation:

```text
[station_name] [azimuth_deg] [takeoff_angle_deg] [polarity] [ln_amplitude]
```

| Field | Description |
| --- | --- |
| Station name | Must match a name in the station file (maximum 16 characters). |
| Azimuth | Ray azimuth at the source, measured clockwise from north in degrees. |
| Takeoff angle | Angle measured from vertically downward: 0° downward, 90° horizontal, 180° upward. |
| Polarity | `U` for upward/compressional, `D` for downward/dilatational, following the required observation convention. |
| Log amplitude | Natural logarithm of the positive corrected amplitude magnitude, not a signed amplitude or a base-10 logarithm. Omit this column when `use_amp = F`. |

Supply exactly one event block. Do not include header lines, duplicate station observations, or blank lines. Compute the azimuths and takeoff angles externally using an appropriate velocity model. Event and station coordinates are read as metadata; the program uses the supplied ray directions rather than calculating them from these coordinates.

### Amplitude preprocessing

The amplitude input must represent relative P-wave **source radiation**, not raw waveform amplitudes. Before inversion:

1. Measure P-wave amplitudes consistently and verify first-motion polarities and instrument orientations.
2. Account for instrument response, geometrical spreading, attenuation, and station/site effects as appropriate for the data and amplitude definition. Consider receiver-side projection and free-surface effects when needed.
3. Express the corrected amplitude magnitudes on a common relative scale and take their natural logarithms. A common logarithmic offset is absorbed by the fitted amplitude scale factor.

Do **not** remove the source radiation pattern itself: this is the signal that AmpMT seeks to fit. The program exponentiates the log amplitudes and assigns their signs using the polarity column. For the amplitude correction procedure used for the Noto observations, see [Akuhara et al. (2025)](https://doi.org/10.1186/s40623-025-02279-6).

**Current implementation notes:** Amplitude magnitudes greater than 100 after exponentiation are excluded from the amplitude likelihood. Use a suitable common scaling to avoid this cutoff for valid measurements. Include only stations with observations for the event in the station list: the current forward-model implementation does not consistently skip unobserved stations in the polarity likelihood. Avoid zero or degenerate amplitude datasets.

### Station file

```text
[station_name] [latitude_deg] [longitude_deg] [elevation_m]
```

Use negative elevation for ocean-bottom stations below sea level. Station names must be unique. The order of station entries determines the column order of the `quality_*.dat` output.

## Inversion modes

| Analysis | `dc_only` | `use_amp` | `sample_prior` |
| --- | --- | --- | --- |
| Full MT using polarity and amplitude | `F` | `T` | `F` |
| Full MT using polarity only | `F` | `F` | `F` |
| DC using polarity and amplitude | `T` | `T` | `F` |
| Conventional DC polarity inversion | `T` | `F` | `F` |
| Prior sampling (diagnostic) | Set as desired | `F` | `T` |

Comparing these modes can help assess the contribution of amplitude data and the influence of the DC assumption. Differences do not by themselves establish the presence of non-DC components; examine posterior uncertainties and possible systematic errors.

## Output files

The files below are generated for the single input event. The suffix `00001` is the sequential event index, not the event ID in `obs.dat`.

| File | Contents |
| --- | --- |
| `summary_00001.dat` | Retained MT samples and associated quantities (18 columns). |
| `axes_00001.dat` | T-, B-, and P-axis strike and dip (six columns, degrees). |
| `source_00001.dat` | Two coordinates for the source-type diagram. |
| `fault_00001.dat` | Two coordinates for the fault-type ternary diagram. |
| `pol_00001.dat` | Projected easting, northing, and posterior fraction of positive P-wave radiation. |
| `quality_00001.dat` | Sampled polarity reliability parameters, one column per station in station-file order. |

### `summary_00001.dat`

Each row represents a retained MCMC sample. The file has no header.

| Columns | Contents |
| --- | --- |
| 1 | Log-likelihood (not normalized posterior probability). |
| 2–7 | `Mrr Mtt Mff Mrt Mrf Mtf` (unit MT components). |
| 8–9 | T-axis strike and dip (degrees). |
| 10–11 | B-axis strike and dip (degrees). |
| 12–13 | P-axis strike and dip (degrees). |
| 14–15 | Horizontal and vertical coordinates in the fault-type ternary diagram. |
| 16–17 | Coordinates in the source-type diagram. |
| 18 | Fitted amplitude scale factor in linear amplitude space. |

The MT components use the spherical **up–south–east** convention (`r`, `t`, `f`), equivalent to the commonly used GCMT convention. They describe the normalized tensor, not an absolute moment in N m. See [`src/cls_output.f90`](src/cls_output.f90) for exact output definitions.

The output contains pooled samples from MPI processes; it is not a single chronological chain. Use the samples to visualize marginal distributions, uncertainty in source type and principal-axis orientation, and the range of radiation patterns compatible with the observations. Do not interpret the mean tensor or a single best-fitting sample as a complete description of a multimodal posterior.

## Forward calculation with `mt2amp`

The utility calculates P-wave radiation coefficients from six MT components in the same convention as the summary file.

```bash
mt2amp Mrr Mtt Mff Mrt Mrf Mtf [azimuth takeoff_angle]
```

Use the full executable path if `bin/` is not on your `PATH`.

To calculate a radiation pattern over a hemisphere (2° angular spacing):

```bash
/path/to/AmpMT/bin/mt2amp 0 1 -1 0 0 0 > radiation.dat
```

The three output columns are projected easting, projected northing, and the signed P-wave radiation coefficient. Projection coordinates use a unit-radius equal-area hemisphere.

To calculate the coefficient at azimuth 45° and takeoff angle 60°:

```bash
/path/to/AmpMT/bin/mt2amp 0 1 -1 0 0 0 45 60
```

This produces a single signed P-wave radiation coefficient. No propagation or receiver response is included.

## Limitations and practical considerations

- One earthquake per run; batch processing requires separate invocations.
- The method assumes externally determined ray directions and properly corrected amplitudes. Errors in either may bias the inferred MT, particularly the non-DC components.
- Limited focal-sphere coverage and near-nodal observations may lead to poorly constrained or multimodal solutions.
- P-wave data alone may not resolve all source parameters. Assess posterior uncertainty before interpreting ISO or CLVD components physically.
- The repository does not currently provide dedicated plotting scripts or standalone example data files; the text examples above can be copied into files for initial use.

## Citation

If you use AmpMT in your research, please cite:

Akuhara, T., Shinohara, M., Yamada, T., Azuma, R., Hino, R., Obana, K., Takahashi, T., Fujie, G., Kodaira, S., Murai, Y., Baba, H., Yamashita, Y., & Yakiwara, H. (2025). Non-double-couple components of the 2024 Noto earthquake aftershocks: influence on focal mechanism estimation. *Earth, Planets and Space*, **77**, 145. https://doi.org/10.1186/s40623-025-02279-6

For reproducibility, also record the Git commit used for the analysis (`git rev-parse HEAD`).

## License and contact

Source files containing license notices specify the GNU General Public License, version 3 or later ([GPL-3.0-or-later](https://www.gnu.org/licenses/gpl-3.0.html)).

For questions, bug reports, and feature requests, please use [GitHub Issues](https://github.com/akuhara/AmpMT/issues).

Developed by Takeshi Akuhara, Earthquake Research Institute, The University of Tokyo.
