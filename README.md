# SECAR Python pipeline — v0.1

A working, ROOT-free replacement for the supplied SECAR pipeline:

**DDAS `.evt` → raw HDF5 → calibrated event HDF5 → HDF5 histograms.**

The three processing stages require only Python 3.10+, NumPy and h5py. They do not import ROOT, invoke ROOT macros, load the old C++ dictionaries, or call ddasdumper. Matplotlib and Uproot are optional for plots and ROOT-format export. Your original analysis folder is not modified.

## Quick server test with run 123

Extract the ZIP and enter `secar_python`. Use a fresh Python environment rather than copying a virtual environment from another machine:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
```

Run the reference configuration first. Replace the input path if the server stores the file elsewhere:

```bash
python -m secar_pipeline run \
  --input /mnt/rawdata/e25069/experiment/run123/run-0123-00.evt \
  --output python_run123_reference \
  --run-number 123 \
  --config secar_pipeline/config/legacy.json
```

This produces:

- `run0123.raw.h5`: raw hits, traces, built-event boundaries and acquisition metadata.
- `run0123.sorted.h5`: events, per-detector hits, calibrated energy, timing and LS pulse quantities.
- `run0123.hist.h5`: all 97 histograms defined in the supplied analysis, plus the neutron-cut vertices.
- `run0123.summary.json`: stage counts, timings and diagnostics.

Existing files are refused. Use a new output folder for each trial, or pass `--overwrite` deliberately. Failed HDF5 writes use temporary files and do not leave a completed-looking output.

To process all segments, supply their paths in acquisition order, e.g. `--input /path/run-0123-*.evt`. Processing chunks and segment boundaries do not reset a pending event. This differs from separately running the old converter per segment, which drops each segment's pending final window.

For the updated 118 MeV calibration and the listed fixes, use a separate output folder:

```bash
python -m secar_pipeline run \
  --input /mnt/rawdata/e25069/experiment/run123/run-0123-00.evt \
  --output python_run123_updated \
  --run-number 123 \
  --config secar_pipeline/config/corrected.json
```

If `--config` is omitted, `corrected.json` is the default. Specify the legacy configuration explicitly for the reference comparison.

## What the configurations mean

| Behavior | `legacy.json` | `corrected.json` |
|---|---|---|
| DSSD map | Earlier 112.6 MeV alignment used by reference run | Latest requested 118 MeV alignment |
| Silicon thresholds | Threshold element 0 for all strips, matching old code | Each hardware channel's threshold |
| Final pending event | Omitted, matching old code | Written |
| Initial empty window | Retained if the old algorithm would create it | Suppressed |
| LS channel selection | 0–9, matching old converter; histogram/cuts accept 1–9 | 1–9 |
| LS detector histogram axes | Old edges, including channel-9 overflow | Bin centers 1–9 |
| Neutron-gated front/back positions | Old front-index lookup; absent back index goes to underflow | All positive-energy back hits paired with the front hit |
| Invalid LS integration windows | Flagged and excluded from PSD | Flagged and excluded from PSD |

The legacy profile is not an instruction to reproduce undefined memory reads. Both profiles safely flag bad traces. It is therefore called a **reference configuration**, not a guarantee of bit-for-bit reproduction of corrupt values.

Histogram multiplicity labels still follow the supplied loop-index filling conventions. PID and coincidence histograms still count pairs/triples, not unique events. These scientific counting definitions have not been silently redesigned. Histograms created but never filled in the supplied source remain present and empty.

The IC and monitor gains and the hardware mapping are copied from the provided converter, not inferred from a different wiring document. Review the JSON mapping for a new setup. The earlier inconsistency between the separate IC wiring map and converter is not resolved by this port.

Calibration, cuts, histogram axes, detector addresses, timing/energy gates and PSD windows live in JSON/text files under `secar_pipeline/config`. Paths in JSON are relative to that JSON file. SiMap row order remains hardware order; do not sort it. Keep calibration energies in MeV. A histogram command refuses a SiMap that differs from the one used to build its input events.

## Important waveform fix

The old pulse code sometimes integrates beyond the end of a trace. That has no deterministic C++ result. This version preserves the raw hit and trace, sets its unusable pulse quantities to zero, marks `quality_flags`, and reports the count. It does not pad fabricated samples or silently shift the integration window.

Sorted-hit `quality_flags` bits:

- `1`: integration/baseline window invalid.
- `2`: no recorded trace for an LS hit.

Such hits remain in the LS multiplicity and raw-energy/time data but do not pass positive-gate PSD selection. To stop instead of flagging, set `invalid_trace_policy` to `error` in a copied configuration. The reference sample has 1,006 invalid LS integration windows; 875 of those previously passed the old PSD preselection. This is the sole cause of the observed LS-histogram changes in the reference test.

## Run stages separately / resume

Raw HDF5 can be reused when changing calibration or cuts:

```bash
python -m secar_pipeline decode --input /path/run-0123-00.evt --output raw.h5
python -m secar_pipeline build --input raw.h5 --output events.h5 \
  --config secar_pipeline/config/corrected.json
python -m secar_pipeline histogram --input events.h5 --output hist.h5 \
  --config secar_pipeline/config/corrected.json
python -m secar_pipeline inspect hist.h5
```

`--chunk-size` changes buffering, not physics event windows. The default is 25,000. Output files record the resolved configuration, calibration/cut/definition hashes, schema/software versions, and source provenance. Raw files also record source `.evt` SHA-256 hashes. Keep those files with your analysis output.

## Viewing results

```bash
python -m pip install matplotlib
python -m secar_pipeline plot python_run123_reference/run0123.hist.h5 \
  --histogram Si/h_ep_SiF --output python_run123_reference/front.png
```

Any configured 1D or 2D histogram can be selected using `group/name`.

HDF5 is directly readable from Python:

```python
import h5py
with h5py.File('python_run123_reference/run0123.hist.h5') as f:
    g = f['histograms/Si/h_ep_SiF']
    counts = g['counts'][1:-1, 1:-1]  # x=energy, y=strip; omit flow bins
    energy_edges = g['edges_0'][:]
    strip_edges = g['edges_1'][:]
```

Each histogram has explicit underflow/overflow bins on every axis. Dataset axis order is x,y, independent of ROOT's flat global-bin storage order. Zero-filled chunks are not allocated; sparse accumulation avoids allocating the entire large histogram suite in memory.

Optional export to a ROOT-format file requires **Uproot, not ROOT**:

```bash
python -m pip install uproot
python -m secar_pipeline export-root python_run123_reference/run0123.hist.h5 \
  --output python_run123_reference/histograms.root
```

Export preserves bin/flow counts and entry counts. It organizes histograms in directories rather than old TLists. Original ROOT macros using `TList::FindObject` need adaptation. Statistical moments are reconstructed from bin centers; original unbinned moments are unavailable. HDF5 is the canonical output.

## Validation completed here

The entire supplied run 123 was processed through all three new stages without ROOT. The included `validation/run123_results.json` records comparisons against the legacy reference files:

- Raw HDF5 readback matches reference hit fields, calculated times, traces and counts.
- 41 sorted fields match exactly across 26,212,315 checked values. Pulse quantities are compared only for the waveforms with valid integration windows; all other hit energies, times, channels and multiplicities are checked normally.
- 85 of 97 histograms match every bin exactly, including flow bins.
- The remaining 12 LS histograms differ **only** by the original contributions of flagged invalid waveforms. `validation/flagged_differences.json` proves that every changed bin is explained.
- All 97 histograms survive the optional Uproot export/readback with exact bin counts.
- Both configurations complete on the supplied run. Unit/integration tests also cover truncated records, unsupported frequency, HDF5 trace offsets, optional QDC-word retention, final-window handling, per-strip thresholds, chunk/segment continuity, output overwrite protection, and the full CLI.

Optional repeat of reference validation (requires `uproot` and `awkward`, not ROOT):

```bash
python -m pip install uproot awkward
python validation/compare_reference.py \
  --outputs python_run123_reference \
  --references /path/to/folder/containing/the/four/reference/files \
  --report reference_comparison.json
python validation/check_flagged_differences.py \
  --outputs python_run123_reference \
  --references /path/to/reference/files \
  --report flagged_differences.json
```

The validators expect the supplied run-123 filenames. They are optional and do not participate in normal processing.

## Scope of this first version

Supported and exercised: timestamped NSCLDAQ 11/12 built-event records, 250 MSPS Pixie data, 14/16-bit ADC metadata and recorded traces, the provided SECAR detector mapping and all 97 histogram definitions. Standard energy/QDC optional words are preserved losslessly but are not used by this analysis. Header modes not recognized by this reader, other frequencies, older format-10 streams, unbuilt `sid-*` streams, and external-clock/external-timestamp modes are not supported or validated; the decoder rejects unsupported headers/frequencies rather than guessing. Do not feed it `sid-0`/`sid-1` as if they were the original built `.evt`.

Hit traversal order follows acquisition fragments exactly. A pending event is anchored at its first hit; it is not a sliding or nearest-neighbor clustering rule. Some hit times run backward in that ordering, as in the legacy pipeline. A different chronological sorting/event-building algorithm should be a separate scientific change.

This is a first server-test release, not a replacement for acquisition software or a newly validated detector calibration. Use the reference configuration for your initial server check, then review the deliberate corrections and configuration for ongoing analysis.
