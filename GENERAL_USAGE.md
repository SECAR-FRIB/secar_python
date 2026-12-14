# SECAR Python pipeline: general user guide

This guide explains how to process any supported run, choose your analysis settings, and view the results. It complements the original README, which documents the first reference test and the implementation details.

## 1. What the pipeline does

The pipeline has three stages:

| Stage | Input | Work performed | Output |
|---|---|---|---|
| Decode | Original built DDAS `.evt` files | Read hardware hits, timestamps, traces and acquisition records | Raw `.h5` file |
| Build | Raw `.h5` file | Group hits into analysis events, map detectors, apply calibration, calculate LS pulse quantities | Sorted `.h5` file |
| Histogram | Sorted `.h5` file | Apply analysis gates and neutron cuts; accumulate spectra and coincidence plots | Histogram `.h5` file |

HDF5 files, with the `.h5` extension, are containers holding named tables and arrays. They serve a similar purpose here to ROOT files. You can inspect them, generate PNG plots, or optionally export histograms to a ROOT-format file.

**No ROOT installation is required.** The processing code uses Python, NumPy and h5py. Plotting additionally uses Matplotlib. ROOT-format export additionally uses Uproot.

The current decoder supports the built-event, 250 MSPS DDAS format described in the original README. A different digitizer frequency, unbuilt `sid-*` file, external-clock mode, or unsupported event layout may require extending the decoder. Changing a configuration file does not add a new binary format.

## 2. Install once

Extract the release ZIP, open a terminal, and enter its `secar_python` folder:

```bash
cd /path/to/secar_python
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Use Python 3.10 or newer. Create the environment on the computer where you will run the analysis; do not transfer a virtual environment between operating systems.

Optional tools:

```bash
python -m pip install matplotlib       # PNG plots
python -m pip install uproot           # optional ROOT-file export
```

You can check the installation with:

```bash
python -m unittest discover -s tests -v
python -m secar_pipeline --help
```

### Each time you open a new terminal

Return to the code folder and activate the same environment:

```bash
cd /path/to/secar_python
source .venv/bin/activate
```

The examples below assume that this is your working folder. Paths to data and results can point anywhere you can read or write.

## 3. Choose a configuration

Configurations are JSON files in `secar_pipeline/config`.

| Supplied configuration | Intended use |
|---|---|
| `corrected.json` | Starting template with the documented corrections and the supplied updated calibration |
| `legacy.json` | Comparison with the original analysis behavior and its earlier calibration |

The supplied configurations belong to the existing SECAR setup. They are not universal calibration files for every experiment. The corrected configuration is used when `--config` is omitted.

For your own analysis, make a named copy in the same directory:

```bash
cp secar_pipeline/config/corrected.json \
   secar_pipeline/config/my_analysis.json
```

Edit that copy in a text editor. Keep it with the results so you know exactly how they were produced. JSON uses double quotes and lowercase `true`/`false`; it does not allow comments or trailing commas.

### Settings you may need to change

| Setting | Meaning |
|---|---|
| `simap` | DSSD hardware map, gains, offsets and thresholds |
| `mapping` | Crate/slot/channel addresses for each detector and reference signal |
| `ic_calibration` | IC gain and offset |
| `monitor_calibration` | Monitor gains and offsets |
| `window_ns` | Analysis event-building window in nanoseconds |
| `pulse_shape` | Baseline and short/long LS integration windows, in trace samples |
| `ls_long_threshold` | Minimum long-gate integral for LS histogram selection |
| `cuts` | Neutron polygon definitions, indexed by LS channel |
| `tof_ns` | Open lower/upper limits for the LS–silicon timing gate |
| `front_energy_gate_MeV` | Open front-energy limits used by the relevant gated PID histogram |
| `ic_energy_gate_MeV` | Open IC-energy limits used by the relevant gated PID histogram |
| `histogram_definitions` | Histogram names, groups, axes and binning |
| `invalid_trace_policy` | `flag` to retain and mark unusable traces, or `error` to stop |

`calibration_target_MeV` and `units` are descriptive metadata. **Changing the target label does not recalibrate the data**; the numerical calibration comes from SiMap and the gain/offset settings.

File paths inside the JSON are resolved relative to that JSON file, not the directory containing your input data. Keeping a copied configuration beside the supplied files preserves its relative paths. If you move it elsewhere, update `simap`, `cuts`, and `histogram_definitions` to valid relative or absolute paths.

### DSSD calibration format

Each SiMap row contains:

```text
side  strip  gain  offset  threshold
```

Side 0 is front; side 1 is back. The calibrated silicon energy is `raw_ADC × gain + offset`, in MeV. The threshold is applied to the raw ADC value. Keep all 64 unique side/strip entries in **hardware-channel row order**; do not sort the file by physical strip number.

Neutron cuts and histogram definitions are already supplied as JSON. The processing pipeline reads those JSON files; it does not execute the original ROOT `.C` cut files. Changing a histogram axis does not add a new analysis variable or a new filling rule to the Python code.

## 4. Process a complete run with one command

Set the following variables for the run you want to analyze. The number 42 is only an example; the code is not restricted to any particular run number.

```bash
RUN_NUMBER=42
INPUT_FILE=/path/to/data/input.evt
OUTPUT_DIR=/path/to/results/my_analysis
CONFIG_FILE=secar_pipeline/config/my_analysis.json
```

Then run:

```bash
python -m secar_pipeline run \
  --input "$INPUT_FILE" \
  --output "$OUTPUT_DIR" \
  --run-number "$RUN_NUMBER" \
  --config "$CONFIG_FILE"
```

`--run-number` controls the output filename label. It does not locate the input file or choose the calibration for you. The actual input comes from `--input`; the analysis settings come from `--config`.

The output directory is created if needed. A run-number label is padded to at least four digits. The example above therefore creates:

| Output | Contents |
|---|---|
| `run0042.raw.h5` | Decoded raw hits and traces |
| `run0042.sorted.h5` | Analysis events and detector hit tables |
| `run0042.hist.h5` | Histograms and neutron-cut definitions |
| `run0042.summary.json` | Counts, processing times and diagnostics |

### Runs containing several segments

Supply all segments of **one run**, in acquisition order:

```bash
python -m secar_pipeline run \
  --input /path/run-0042-00.evt /path/run-0042-01.evt \
  --output "$OUTPUT_DIR" \
  --run-number "$RUN_NUMBER" \
  --config "$CONFIG_FILE"
```

A shell wildcard is convenient for consistently zero-padded filenames:

```bash
--input /path/to/one_run/run-0042-*.evt
```

Do not quote the entire wildcard if you want the shell to expand it. Do not accidentally include several different runs. Processing carries pending analysis events across segment boundaries, so segments do not independently lose their final window.

For several runs, invoke the command once per run and use a separate output directory for each. A wildcard containing different runs does not automatically split them into independent analyses.

### Process multiple runs: conversion and event building only

Use a Bash loop to process a list of runs. Change the example run numbers, data/results paths, and configuration filename for your setup:

```bash
CONFIG_FILE=secar_pipeline/config/my_analysis.json

for RUN_NUMBER in 42 43 44; do
  RUN_LABEL=$(printf "%04d" "$RUN_NUMBER")
  OUTPUT_DIR="/path/to/results/run${RUN_LABEL}"
  mkdir -p "$OUTPUT_DIR" || break

  python -m secar_pipeline decode \
    --input /path/to/data/run${RUN_NUMBER}/run-${RUN_LABEL}-*.evt \
    --output "$OUTPUT_DIR/raw.h5" || break

  python -m secar_pipeline build \
    --input "$OUTPUT_DIR/raw.h5" \
    --output "$OUTPUT_DIR/events.h5" \
    --config "$CONFIG_FILE" || break
done
```

This creates a separate `raw.h5` and `events.h5` inside each run's output folder. The wildcard collects the segments for that run. The example assumes input directories such as `run42` containing segment files such as `run-0042-00.evt`; adjust that pattern if your server uses a different naming convention.

`|| break` stops the loop if a stage fails. Completed earlier runs remain available. Existing outputs are protected; use a fresh results location for a repeat test, or add `--overwrite` to a processing command only when you intend to replace its output.

### Process multiple runs: the complete pipeline

To include histogramming, use the combined `run` command inside the loop:

```bash
CONFIG_FILE=secar_pipeline/config/my_analysis.json

for RUN_NUMBER in 42 43 44; do
  RUN_LABEL=$(printf "%04d" "$RUN_NUMBER")
  OUTPUT_DIR="/path/to/results/run${RUN_LABEL}"

  python -m secar_pipeline run \
    --input /path/to/data/run${RUN_NUMBER}/run-${RUN_LABEL}-*.evt \
    --output "$OUTPUT_DIR" \
    --run-number "$RUN_NUMBER" \
    --config "$CONFIG_FILE" || break
done
```

Each run gets its own raw, sorted, histogram, and summary files. These examples use one shared configuration for the listed runs; split them into separate groups or choose the configuration inside the loop if the detector setup, calibration, or analysis settings changed between runs. The loop processes runs sequentially.

## 5. Run individual stages

You do not need to decode the `.evt` files again whenever you adjust a cut or calibration. Choose clear filenames and reuse the appropriate upstream output:

```bash
# Decode once.
python -m secar_pipeline decode \
  --input "$INPUT_FILE" \
  --output /path/to/results/raw.h5

# Build events and apply the selected calibration.
python -m secar_pipeline build \
  --input /path/to/results/raw.h5 \
  --output /path/to/results/events.h5 \
  --config "$CONFIG_FILE"

# Apply histogram gates and cuts.
python -m secar_pipeline histogram \
  --input /path/to/results/events.h5 \
  --output /path/to/results/histograms.h5 \
  --config "$CONFIG_FILE"
```

These stage commands accept your chosen filenames; the automatic `runNNNN` naming applies to the combined `run` command.

### Which stages need rerunning?

| Change | Rerun |
|---|---|
| Different original data or decoder logic | Decode, build, histogram |
| Detector mapping, SiMap, IC/monitor calibration, event window, PSD integration | Build and histogram |
| Neutron polygons, LS long-gate threshold, timing/energy gates, histogram binning | Histogram |
| Plot selection or PNG filename | Plot only |

The histogram stage checks the SiMap hash against the calibration used to build the events. If they differ, rebuild the events with the intended SiMap rather than relabeling old calibrated energies.

## 6. Check what was produced

### Read the summary

Open the `.summary.json` file from a combined `run` in a text editor. It reports stage counts, detector multiplicities, processing times and waveform diagnostics. Individual stage outputs also contain their summaries as HDF5 metadata.

### List a file's contents

```bash
python -m secar_pipeline inspect /path/to/results/histograms.h5
```

`inspect` also works for raw and sorted outputs. It prints the metadata and the names, dimensions and types of the stored datasets.

Useful locations inside the files are:

| Location | Meaning |
|---|---|
| `raw/hits` | One row per decoded hardware hit |
| `raw/trace_samples` | Trace samples, referenced by offsets and lengths in the hit table |
| `raw/built_events` | Boundaries of the original acquisition-built events |
| `sorted/events` | Analysis events, detector multiplicities and references to detector hit rows |
| `sorted/SiF/hits` | Front-strip raw/calibrated energies, times and strip numbers |
| `sorted/LS/hits` | LS raw data, pulse quantities and quality flags |
| `histograms/Si/h_ep_SiF` | Front energy versus strip histogram |

Original acquisition-built events and the analysis windows used by the sorter are separate layers; their counts need not be equal.

### Make a PNG plot

```bash
python -m secar_pipeline plot /path/to/results/histograms.h5 \
  --histogram Si/h_ep_SiF \
  --output front_energy_vs_strip.png
```

Other examples:

| Histogram selector | Plot |
|---|---|
| `Si/h_e_SiF` | Front silicon energy spectrum |
| `Si/h_e_SiB` | Back silicon energy spectrum |
| `LS/h_psd_LS1` | PSD versus long-gate integral for LS channel 1 |
| `IC/h_e_IC_dE` | IC energy spectrum |
| `IC_Si/h_pid` | Silicon–IC PID |
| `LS_Si/h_et_LS_Si` | LS–silicon time difference versus silicon energy |

Use the exact group/name shown by `inspect`. Open the resulting PNG as an ordinary image, or download it from the server to view locally.

### Read a histogram from Python

```python
import h5py

with h5py.File('/path/to/results/histograms.h5', 'r') as f:
    h = f['histograms/Si/h_ep_SiF']
    counts = h['counts'][1:-1, 1:-1]
    energy_edges = h['edges_0'][:]
    strip_edges = h['edges_1'][:]
```

For 2D histograms, the array axes are x,y. The first and last bin on each axis store underflow and overflow; `[1:-1, 1:-1]` selects only regular bins. For a 1D histogram, use `[1:-1]`.

### Add histograms of several runs

```bash
python -m secar_pipeline merge \
  --input results/run0154/run0154.hist.h5 results/run0155/run0155.hist.h5 \
  --output results/sum_0154_0155.hist.h5
```

Counts are added bin by bin, including underflow and overflow, and entries are summed. The output is an ordinary
histogram file: `plot`, `inspect` and `export-root` work on it, and it can itself be merged with further runs.
The merge refuses inputs with different histogram names, shapes or bin edges, the same file listed twice, and the same
run added twice through an already merged file (same histogram file or same sorted input). It also refuses inputs made
with different configurations (SiMap, cuts, gates, event window, ...). `--allow-different-config` overrides this last
check; the output is then marked `mixed_configuration` and each input's configuration is kept in `merged_inputs_json`.
Only finished histograms are added: a new cut needs the per-run sorted files.

## 7. Optional ROOT-format export

If you want to open the histograms with an existing ROOT-based viewer:

```bash
python -m secar_pipeline export-root /path/to/results/histograms.h5 \
  --output histograms.root
```

This uses Uproot and does not require ROOT to create the file. Histograms are grouped in directories, not the original TLists. Old macros that assume TLists need adjustment. Bin contents, flow bins and entry counts are preserved; moments such as the mean are reconstructed from bin centers rather than original unbinned samples. The HDF5 file remains the main analysis output.

## 8. Output protection and troubleshooting

### An output already exists

Use a new output filename or directory to keep the previous result. To replace existing analysis outputs intentionally, add `--overwrite` to `run`, `decode`, `build` or `histogram`. Plot and ROOT export commands require a new output filename and do not have an overwrite flag.

### Python cannot find a module

Check that your environment is activated and that you are in the extracted `secar_python` folder:

```bash
source .venv/bin/activate
python -m pip install -r requirements.txt
```

Install Matplotlib for plotting or Uproot for export only if you need those optional commands.

### A configuration or calibration file cannot be found

Check the `--config` path first, then the relative `simap`, `cuts` and `histogram_definitions` paths inside that JSON file. A copied configuration in a new directory may need updated paths.

### Truncated input or unsupported format

Check that the input download/copy has finished and that you selected the original built `.evt`, not an unbuilt `sid-*` file. The decoder refuses unsupported formats instead of guessing. Changing the `.evt` filename or extension does not convert its format.

### Invalid LS waveform diagnostics

These hits are retained but marked as unsuitable for PSD. Flag value 1 means an invalid integration/baseline window; value 2 means a missing trace. Their pulse quantities do not pass the positive-gate PSD selection. Review trace shapes and integration settings before changing the policy. The alternative `invalid_trace_policy: "error"` stops at the first such hit.

### Memory or processing speed

`--chunk-size` controls buffering, with a default of 25,000. A smaller value may help under memory constraints, at the cost of more I/O. It does **not** change `window_ns`, which defines the physical analysis event window. Throughput depends on the machine, input format and trace volume.

### Keep a terminal log

Append this to a command to save its terminal output:

```bash
> processing.log 2>&1
```

If a server test fails, send the command used and the relevant error/log text. Keep the configuration and calibration files that produced the result.

## A practical workflow

1. Activate the environment.
2. Choose or copy a configuration appropriate to the setup.
3. Check its detector map, calibration and gates.
4. Run the pipeline into a new output directory.
5. Read the summary and make a few diagnostic plots.
6. Reuse raw or sorted HDF5 files when adjusting later stages.

The existing package implements the supplied analysis definitions. New detector types, different binary formats, new event-building rules or additional histogram filling logic require code changes as well as configuration changes.
