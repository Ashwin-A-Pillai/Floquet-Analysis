# Replot the published hBN SHG results

This guide describes `SHG/hBN/TDSHF/Output` at repository commit
[`3d906cb`](https://github.com/Ashwin-A-Pillai/Floquet-Analysis/tree/3d906cbe57bb18a655367126c3480ce1e1804c5b/SHG/hBN/TDSHF/Output).
The numerical results and figures are already stored in the repository. The
commands below read those results; they do not run a new electronic-structure
calculation.

## Quick start

From the repository root, with Python 3.10 or newer:

```bash
cd SHG/hBN/TDSHF/Output
python3 -m pip install "numpy>=1.24" "matplotlib>=3.7" "scipy>=1.10"

export DATA="$PWD/FLQ_018/Data"
export OUTPUT_ROOT="$PWD/Replots"
export COMPLEX_MODE="Polar"
export VERBOSITY="light"
export calc="FLQ_018"

bash run_plots.sh "$OUTPUT_ROOT"
```

**Set `DATA` explicitly:** this repository layout has `FLQ_018/Data`, but no
shared `Data` directory beside the scripts. Each of the five published `Data`
folders contains the same complete 64-frequency `plot_data.npz` scan.
The separate `bz_maps.npz` in each folder contains only that folder's driving
frequency; the two archives are not interchangeable. `frequency_index.csv` lists the calculation identifiers and
their photon energies; `table_index.csv` lists the logical tables.

Results go to `Replots/FLQ_018/Data` and `Replots/FLQ_018/Img`. Images are
regenerated on every invocation. Complex images use `_polar` or `_cartesian`
suffixes; both representations can coexist. Scalar images keep one filename.

## Several selected frequencies

```bash
bash run_group.sh "$OUTPUT_ROOT" FLQ_011 FLQ_018 FLQ_032 FLQ_039
```

These four selected peak samples have driving energies 3.012316, 3.455666,
5.967982 and 6.854681 eV. `FLQ_015` is an additional stored sample at
3.258621 eV and can be appended to the command.

`run_group.sh` calls `run_plots.sh` once per identifier and creates separate
folders automatically. The selected identifier controls local snapshots and
cumulative exciton sums. Spectrum figures still show the complete saved scan,
so those figures repeat across folders. Band and local FKS tables exist only
for `FLQ_018`; the group launcher omits these two scripts by default.

## Individual scripts and display options

```bash
python3 decomposition.py \
    --data "$DATA" --output-root "$OUTPUT_ROOT" \
    --calc FLQ_018 --component y --cmode Polar --verb light

python3 exciton_spectra.py \
    --data "$DATA" --output-root "$OUTPUT_ROOT" \
    --calc FLQ_032 --groups G0001,G0002,G0004 \
    --cmode Cartesian --verb full
```

- `--output-root` appends the selected calculation name. `--output` instead
  accepts the exact parent directory of `Data` and `Img`.
- `--cmode Polar` places magnitude on the left and argument on the right.
  The circular plot has photon energy as radius, or exciton-energy cutoff for
  cumulative sums. Both panels share one legend; there is no colourbar.
  `Cartesian` displays real and imaginary parts. Scalar quantities remain scalar.
- `--verb light` writes one compact NPZ snapshot and recomputes derived tables
  when required. `full` additionally materializes the CSV cache. This flag does
  not change the physical definitions or number of figures.
- `--groups` selects saved multiplets; `--states` selects individual excitons
  where supported. `--format png`, `pdf` or `svg` controls image format.
- `--show-unresolved` in `decomposition.py` shows the complex remainder after
  the displayed interband and intraband contributions.

To run a smaller collection through either launcher:

```bash
PLOT_SCRIPTS="chi_complex.py decomposition.py exciton_spectra.py" \
    bash run_plots.sh "$OUTPUT_ROOT"
```

## Full Brillouin-zone (BZ) maps

The five published calculation directories contain momentum-resolved data on
an $18\times18$ full electronic BZ mesh (324 points) for the three displayed
exciton groups $\{1,2\}$, $\{3,4\}$ and $\{6\}$ and all other retained groups.
The four principal peaks and the intermediate sample are:

| Sample | Calculation | Driving photon energy (eV) |
|---|---|---:|
| P1 | `FLQ_011` | 3.012316 |
| I (not a peak) | `FLQ_015` | 3.258621 |
| P2 | `FLQ_018` | 3.455666 |
| P3 | `FLQ_032` | 5.967982 |
| P4 | `FLQ_039` | 6.854681 |

### Use the revised `run_bz.sh`

Place the accompanying updated launcher beside `plot_bz.py`. It first uses a
shared master archive at `Data/bz_maps.npz` when present; otherwise, it
recognizes each published `FLQ_***/Data/bz_maps.npz` automatically. From
`SHG/hBN/TDSHF/Output`:

```bash
export OUTPUT_ROOT="$PWD/Replots"
bash run_bz.sh "$OUTPUT_ROOT"
```

With the published per-frequency archives, this plots the five available
frequencies. With the complete 64-frequency master archive, it plots all 64.
To select only particular frequencies:

```bash
bash run_bz.sh "$OUTPUT_ROOT" FLQ_011 FLQ_015 FLQ_018 FLQ_032 FLQ_039
```

An explicit master NPZ elsewhere can be provided with
`BZ_DATA=/path/to/bz_maps.npz bash run_bz.sh "$OUTPUT_ROOT"`.
Each frequency gets its own `Data` and `Img` directories under the output root.
`Data` contains the corresponding compact single-frequency archive, integration
checks and provenance. `Img` contains the three map families in PNG and PDF.
No external calculation databases are required for these plots.

### Use the published Python plotter directly (also works with the older launcher)

The original launcher at the commit linked above expects a master
`Data/bz_maps.npz`, which is not present at the root of that checkout.
The following works directly with the published per-frequency data, with no
launcher replacement:

```bash
for calc in FLQ_011 FLQ_015 FLQ_018 FLQ_032 FLQ_039; do
    python3 plot_bz.py \
        --data "$PWD/$calc/Data/bz_maps.npz" \
        --output-root "$OUTPUT_ROOT" --calcs "$calc" \
        --groups G0001,G0002,G0004 --harmonic 2 --component y \
        --plots signed local interband --formats png pdf
done
```

For one existing archive and images only, use `--output` instead of
`--output-root` and specify `--calcs`:

```bash
python3 plot_bz.py \
    --data FLQ_015/Data/bz_maps.npz \
    --output "$OUTPUT_ROOT/FLQ_015/Img" --calcs FLQ_015 \
    --groups G0001,G0002,G0004 --harmonic 2 --component y \
    --plots signed local interband --formats png pdf
```

The BZ options are distinct from `--cmode` and `--verb` for the spectral plots.
`--groups` accepts the stored multiplet identifiers; `--harmonic` selects a
stored density harmonic for the exciton maps, while `interband` is the saved
second-harmonic optical readout. The present optical projector retains `y`.
`--phase-floor` masks near-zero full interband magnitudes in the phase map
(default $10^{-3}$ of the row maximum). Each individual frequency figure uses
its own colour limits; to compare absolute colours, use a combined atlas from
a master archive with `--output` and several explicit `--calcs` values.

The figures show (1) signed allocation of the global coherence norm, (2)
positive local coherence norms and (3) full/retained interband magnitude and
full interband phase. The 324 mesh nodes carry equal weights. These are not
exciton populations, centre-of-mass exciton dispersion or individual ordered
Floquet sideband-pair channels. The signed allocation can be negative, and
its net sum is 100%; the interband optical summands add **as complex numbers**.

## Role of each Python script

| Script | Role |
|---|---|
| `bands.py` | Floquet quasienergies and KS bands along the stored path. |
| `chi_complex.py` | Complex SHG susceptibility; saved RT/Floquet and IPA/TD-HSEX comparison. |
| `chi_norm.py` | Magnitude-only susceptibility, $\lvert\chi^{(2)}\rvert$. |
| `polarization.py` | Saved second-harmonic polarization $P(2\omega_0)$. |
| `exciton_amplitudes.py` | $X^{(1)}$, $X^{(2)}$, multiplet norms, or individual complex amplitudes. |
| `exciton_spectra.py` | Exciton contributions, coherent retained sums and cumulative interband response. |
| `decomposition.py` | Total/interband/intraband comparison; pairs the saved Stage D candidate with the older decomposition table. |
| `floquet_channels.py` | Optical channel norm fractions; optional separate orbital-weight diagnostic. |
| `fks_projection.py` | Local FKS coefficient amplitudes $\lvert\Lambda\rvert$; squared weights are stored separately. Optional momentum view when available. |
| `plot_candidates_kappa.py` | Bundled candidate intraband reconstruction/cumulative sum, independent model, model discrepancy and kernel-source norm $\kappa$. |
| `resonance.py` | Reads the BSE catalogue and supplies labelled resonance overlays; no standalone image. |
| `intraband.py` | Cumulative intraband sums and optional pathway matrices from its compatible pathway schema. |
| `kernel_residual.py` | Separate reader for certified native-source/model tables. |
| `momentum_maps.py` | Full-BZ and high-symmetry-path views from its own momentum-resolved schema (not `bz_maps.npz`). |
| `plot_bz.py` | Full-BZ signed coherence allocations, local coherence norms and complex interband emission maps from `bz_maps.npz`. Supports single frequencies and common-scale atlases. |
| `export_bz.py` | Builds the portable BZ archive from the original saved SHG analysis data; not needed when `bz_maps.npz` is already available. |
| `pack_data.py` | Command-line utility to pack CSV tables into an NPZ archive. |
| `common.py` | Shared arguments, table access, units and figure output; imported helper. |
| `complex_plot.py` | Complex display transforms, circular phase plots and shared legends; imported helper. |
| `data_store.py` | Decodes the NPZ tables and reconstructs verified derived tables; imported helper. |
| `plot_cache.py` | Manages compact snapshots and optional CSV caching; imported helper. |
| `momentum_geometry.py` | Reciprocal-space geometry and periodic interpolation; imported helper. |
| `shg_data.py` | Shared SHG readers and consistency checks; imported helper. |

The published candidate tables are handled by `plot_candidates_kappa.py`.
They do not supply the certified native inputs expected by `kernel_residual.py`
or the validated pathway schema of `intraband.py`. The published BZ data are intended for `plot_bz.py`. They do not supply the
separate momentum schema required by `momentum_maps.py`, and cannot resolve
individual ordered Floquet sideband-pair optical amplitudes. These availability
limits cannot be resolved by changing a plotting flag.

## Read or customize the data

```python
from data_store import load_table

rows = load_table("FLQ_018/Data", "chi2_complex_y")
z = complex(float(rows[0]["chi_total_real"]),
            float(rows[0]["chi_total_imag"]))
```

Use the stored units and sum complex contributions **before** taking their
magnitude or phase. Group norms, optical channel fractions and kernel-source
norms are different quantities. In particular, a candidate status remains a
candidate status after replotting.

If both an NPZ and CSVs are present, the NPZ takes precedence for tables it
contains. To plot edited CSVs, use a separate CSV-only directory or repack it:

```bash
python3 pack_data.py --data ./EditedCSV --output ./EditedCSV/plot_data.npz
```

Use `python3 SCRIPT.py --help` for a plotting or packing entry point's options.
