# Replot the published hBN SHG results

This guide describes `SHG/hBN/TDSHF/Output` at repository commit
[`70c89a5`](https://github.com/Ashwin-A-Pillai/Floquet-Analysis/tree/70c89a5bcfb17ab0d0a529294e660e104bda1410/SHG/hBN/TDSHF/Output).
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
folders contains the same complete frequency scan, so one folder supplies all
the examples below. `frequency_index.csv` lists the calculation identifiers and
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
| `momentum_maps.py` | Full-BZ and high-symmetry-path views from additional momentum-resolved samples and geometry. |
| `pack_data.py` | Command-line utility to pack CSV tables into an NPZ archive. |
| `common.py` | Shared arguments, table access, units and figure output; imported helper. |
| `complex_plot.py` | Complex display transforms, circular phase plots and shared legends; imported helper. |
| `data_store.py` | Decodes the NPZ tables and reconstructs verified derived tables; imported helper. |
| `plot_cache.py` | Manages compact snapshots and optional CSV caching; imported helper. |
| `momentum_geometry.py` | Reciprocal-space geometry and periodic interpolation; imported helper. |
| `shg_data.py` | Shared SHG readers and consistency checks; imported helper. |

The published candidate tables are handled by `plot_candidates_kappa.py`.
They do not supply the certified native inputs expected by `kernel_residual.py`
or the validated pathway schema of `intraband.py`. Full-BZ samples needed by
`momentum_maps.py` are also absent from this snapshot. These availability limits
cannot be resolved by changing a plotting flag.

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
