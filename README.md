# MIPHYS Engine v0.12

Use `acquisition.py` for discrete PET simulation (HD) or Geant4 Monte Carlo (HM). Both feed the same three-dimensional OSEM/MLEM reconstruction in `reqon.py`. Run an acquisition and any inline reconstructions in one MPI job, or use ReQon later on the same measured counts. You can run the standalone Engine without a website account or a saved system matrix.

| Start with | Use |
| --- | --- |
| Scanner, source and settings files | [Acquire and run two reconstructions](#acquire-and-run-two-reconstructions) |
| MIPHYS Geant4 project or measured listmode ZIP | [Run HM or import events](docs/geant4.md) with the matching Engine inputs |
| Completed standalone acquisition | [Reconstruct existing measurements](#reconstruct-existing-measurements) with the original scanner |
| Completed WEBWORLD HD acquisition | [Run ReQon in place](#reconstruct-an-existing-webworld-acquisition) with the frozen scanner, including matched scatter and rate effects |
| Experiment ZIP from WEBWORLD | [Start a new acquisition](#run-an-exported-experiment) with the exported recipes |
| Python application | [Call the Engine and read detector counts](#use-python) |

[File formats](docs/file-formats.md) · [Twelve effects](#select-the-physics-once) · [Setup reuse](#share-setup-across-recipes) · [Saved geometry](docs/stored.md) · [MPI planning](docs/layout.md) · [Validation](docs/validation.md) · [Provenance](docs/provenance.md)

## Build on Linux

Use Python 3.12, Bash, a C++17 compiler with OpenMP and matching MPI development headers, compiler wrapper and launcher. Build for the target CPU. The supplied build uses `-march=native`. Use a Linux environment such as WSL2 for computation on Windows.

From a [v0.12 checkout](docs/github.md#reproduce-a-published-version), run the following commands at the repository root. On Big Red 200 the supplied Slurm scripts build inside the allocation, so you can skip this local build.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python build.py --verify
python build.py
```

The defaults are `mpicc` and `g++`. The build places three shared libraries and their receipt in `runtime/`. Build once before launching jobs. Rebuild after changing runtime versions, MPI installations or target CPUs.

## Acquire and run two reconstructions

Supply independent filenames. The scanner defines ring geometry and calibration. The source defines the isotope and scan-start activity in Bq/mm³. Grid dimensions use XYZ order and NumPy arrays use ZYX. An optional `--scene scene.json` supplies the resolved grid, material labels and attenuation geometry as needed. Paths inside JSON are relative to the document. See the [file guide](docs/file-formats.md) for units, placement and a NumPy example.

The [example files](examples/files) describe a synthetic 96-crystal ring, F-18 activity, a 60-second acquisition with expected coincidences, randoms (#8) and directional detector response (#12). The first reconstruction omits the directional correction. The second enables it. Both include the randoms correction.

```bash
f=examples/files
python acquisition.py \
  --scanner "$f/scanner.json" --source "$f/source.json" \
  --settings "$f/acquisition.json" --strategy onfly \
  --recon "$f/recon-off.json" --recon "$f/recon-on.json" \
  --ranks-per-node 2 --memory-gib 8 --output runs/measurements
```

This launches one MPI job. It prepares the detector pairs and calibration, simulates one measurement dataset and runs the recipes in order. Omit both `--recon` arguments for acquisition alone. Add `--check` to preview inputs and per-node memory without creating output. The engine checks actual pair counts and routing inside MPI. A dry run checks metadata and estimates. It cannot prove every payload is intact or predict peak usage exactly.

The example yields 2,000 accepted incident pairs and approximately 41,548.83 expected coincidences. Fractional expectations are intentional. The two images are `runs/measurements/recon-01/reconstruction.nii` and `runs/measurements/recon-02/reconstruction.nii`.

## Use Geant4 or measured listmode

HD is the default. For HM, supply the same Engine scanner, source, optional scene and settings files and add either of the following to the acquisition command. Use files from the same physical experiment.

- `--method geant4 --geant4-project DIR --geant4-executable FILE` launches your trusted compiled experiment in the MPI allocation.
- `--method geant4 --listmode FILE.zip` uses a MIPHYS measured-listmode archive. An optional `--prepared DIR` reads its existing WEBWORLD coincidences.

Supply each inline recipe with `--recon`. After the first run, point ReQon at the sealed acquisition directory to skip transport and sorting. ReQon can also start from a raw archive with matching acquisition inputs. See the [HM guide](docs/geant4.md) for complete commands, source requirements, detector response and calibration.

On Big Red 200 the [HM guide](docs/geant4.md#big-red-200) covers building a trusted Geant4 project inside the allocation, importing a measured ZIP and replaying the resulting readout. The optional `python3 examples/br200.py` launcher previews inputs by default. Add `--submit` before the argument separator to submit one job. Use `python3 examples/br200.py status NAME` or a Slurm job number to recover the receipt and inspect the latest results.

## Reconstruct existing measurements

Pass the completed standalone acquisition directory, the same scanner and one or more reconstruction recipes in the desired order. Use a fresh output path each time.

```bash
python reqon.py \
  --scanner examples/files/scanner.json --input runs/measurements \
  --settings examples/files/recon-off.json --settings examples/files/recon-on.json \
  --strategy onfly \
  --ranks-per-node 2 --memory-gib 8 --output runs/repeat
```

Use one `--settings` argument per recipe. Two recipes produce `runs/repeat/recon-01/` and `runs/repeat/recon-02/`. With one recipe, files stay directly under `runs/repeat/`. Each reconstruction starts from its own initial image. Compatible stages reuse the measured counts in RAM. Each `summary.json` reports `measurementAccess` as `loaded` or `resident`.

ReQon creates a new plan from the sealed acquisition. No original activity image, source JSON, acquisition settings file, previous stage plan or website is needed. A missing readout stops the job. To change the scanner or simulated physics, acquire new measurements.

## Use Python

From the repository root, use the same filenames as the CLI. Each call launches one isolated local MPI session, returns the absolute output path on success and raises `subprocess.CalledProcessError` if the command fails. A successful `check=True` returns `None`. Use the CLI under a scheduler for multi-node work.

```python
from pathlib import Path
from miphys import acquire, reconstruct, iter_counts

f = Path("examples/files")
data = acquire(
    scanner=f / "scanner.json", source=f / "source.json",
    settings=f / "acquisition.json", strategy="onfly",
    recon=[f / "recon-off.json", f / "recon-on.json"],
    ranks=2, memory_gib=8, output="runs/python-data",
)
print(sum(block.sum() for faces, block in iter_counts(data)))
result = reconstruct(
    scanner=f / "scanner.json", input=data,
    settings=[f / "recon-off.json", f / "recon-on.json"], strategy="onfly",
    ranks=2, memory_gib=8, output="runs/python-recon",
)
print(result / "recon-02" / "reconstruction.nii")
```

The optional `projector` keyword supplies a saved V2 weights directory. Omit `recon` for acquisition alone. To inspect individual files, use `from miphys import inputs` and call `inputs.scanner(path)`, `inputs.scene(path)`, `inputs.source(path, scene_path=scene)`, `inputs.acquisition(path)` or `inputs.reconstruction(path)`. The [file guide](docs/file-formats.md) includes a NumPy volume generator and details of dimensions, units, coordinates, calibration and count settings.

## Reconstruct an existing WEBWORLD acquisition

Run `reqon.py` against the completed HD acquisition on the filesystem where it was made. Use the folder containing `ab6-measurement.json` as `--input`. ReQon reads the measured detector blocks directly, uses the acquisition's frozen scanner and creates a fresh reconstruction plan. Omit `--scanner`. No source, website session or previous reconstruction is required. Leave the original files in place and choose a new output directory outside them.

For a small dataset on a local MPI host, replace the acquisition path and adjust resources to suit the data.

```bash
acq=/absolute/path/to/acquisition
python3 reqon.py --input "$acq" --settings examples/files/recon-on.json \
  --strategy onfly --ranks-per-node 2 --memory-gib 8 --output runs/replay --check
```

Remove `--check` to execute. In Python, call `miphys.reconstruct(input=acq, settings="examples/files/recon-on.json", output="runs/replay", ranks=2)`. Continue passing the original `--scanner` for standalone Engine acquisitions.

For **Big Red 200**, use the [ReQon Slurm script](examples/br200-reqon.sbatch) from a clean checkout. It builds in the job. Replace JOB_ID with your completed WEBWORLD acquisition or standalone `hd_inline` job number and ACCOUNT with your allocation. For a standalone job the script reads the scanner from `runs/JOB_ID/inputs/scanner.json` in the acquisition checkout. Supply `--scanner FILE` if you kept it elsewhere.

```bash
acq=$(bash examples/br200-reqon.sbatch --resolve JOB_ID) &&
bash examples/br200-reqon.sbatch --check "$acq" examples/files/recon-off.json examples/files/recon-on.json
```

Review the printed path, measurement digest, physics and memory estimate. With the same shell and inputs, submit both reconstructions in one independent job. For a single reconstruction, supply just one recipe in both commands.

```bash
sbatch -A ACCOUNT examples/br200-reqon.sbatch "$acq" examples/files/recon-off.json examples/files/recon-on.json
```

Both `recon-on.json` and `recon-off.json` request matched randoms (#8) and three iterations of eight subsets with attenuation correction off. They differ in directional response (#12). Use `recon-basic.json` to disable all three corrections. See [compatibility, I/O and verification](docs/webworld.md) for locating the acquisition without Slurm accounting.

### Reuse matched scatter and electronics data

For a completed WEBWORLD acquisition with #3, #4, #8, #9 and #12, this recipe applies those five corrections. Supply the JSON as a recipe file in place of `examples/files/recon-on.json` above. For other acquisitions, select only the corrections supported by their recorded physics.

```json
{
  "schema": "miphys-reconstruction-v1",
  "algorithm": "osem",
  "iterations": 3,
  "subsets": 8,
  "corrections": {
    "attenuation": true,
    "scatter": true,
    "randoms": true,
    "rateEffects": true,
    "empiricalDetector": true
  }
}
```

ReQon uses the acquisition's matched scatter estimate and electronics survival data. Retain the reports, inventories and background files alongside the original measurements, even when comparing recipes with corrections switched off. The measurement seal binds the request and detector readout to their original paths. An experiment ZIP describes a simulation and cannot replace a missing measurement.

## Run an exported experiment

An HD experiment ZIP transports the scanner, resolved scene, scan-start activity volume, acquisition settings and ordered reconstruction recipes. It contains no executable code or projector. The bundle reader accepts compatible on-the-fly exports from v0.6, v0.7, v0.8, v0.8.1, v0.8.2, v0.9, v0.10, v0.10.1, v0.11 and v0.12.

In WEBWORLD, open the experiment in Experiments and select **Experiment library → Export for MIPHYS Engine**. Review the download before sharing it. The archive contains your response probabilities, activity and optional quantitative references. With additional effects it may include material labels, a detector spectrum or a measured scanner profile. Retain the original ZIP for reproduction. Use a new destination directory when unpacking. The commands below use the example filename `miphys-experiment.zip`.

```bash
python3 -m miphys.bundle miphys-experiment.zip inputs
f=inputs
python3 acquisition.py --check --strategy onfly \
  --scanner "$f/scanner.json" --scene "$f/scene.json" --source "$f/source.json" \
  --settings "$f/acquisition.json" --recon "$f/recon-01.json" --recon "$f/recon-02.json" \
  --nodes 16 --ranks-per-node 48 --memory-gib 240 --output runs/exported
```

The example checks a two-recipe experiment. Match the number and order of `--recon` arguments to `experiment.json`. Omit `--check` and supply `--mpi` under the appropriate MPI launcher to acquire on multiple nodes. For a local run, use one node and a rank count and memory limit suitable for the computer and input.

### Big Red 200

Run from a clean v0.12 checkout with the ZIP in the parent directory. The [Slurm example](examples/br200-hd.sbatch) loads the site modules and builds on the compute node. It reads the ZIP directly, so skip manual unpacking for this workflow. Replace ACCOUNT with the allocation.

```bash
bash examples/br200-hd.sbatch --check ../miphys-experiment.zip
```

Before submitting, check the export version, acquisition effects, grid, isotope, activity, expected or sampled counts, recipe order and memory estimate. For #3, check the original attenuation dimensions and `affineMm`. They may differ from the emission grid. A failed export leaves any previous ZIP unchanged. See [attenuation geometry](docs/file-formats.md#attenuation-geometry).

For a table touching a voxel volume with a known exterior material, read [support contact](docs/file-formats.md#support-contact). Append the same optional `--support-background-cm-inv MU` after the ZIP in both commands. Without it, the strict separation check remains in effect.

Submit the reviewed ZIP from the same checkout.

```bash
sbatch -A ACCOUNT examples/br200-hd.sbatch ../miphys-experiment.zip
```

The example requests 16 nodes with 48 ranks and 240 GiB per node for up to 8 hours. It launches a single MPI step for detector setup, acquisition and every exported reconstruction. MPI checks actual routing and memory requirements during setup. Keep the ZIP and checkout unchanged through completion. Use separate checkouts for concurrent builds.

To check a different allocation before submitting, see [Slurm layout options](docs/layout.md#checking-another-slurm-layout). Read `hd-JOBID.log`. The job keeps the verified inputs in `runs/JOBID/inputs/`, the shared measurements in `runs/JOBID/acq/readout/` and images under `runs/JOBID/acq/recon-NN/`. For two recipes, expect `PASS 3 stages`. Each reconstruction summary should report `iterations × subsets` completed updates, or 24 for a 3 × 8 recipe. Check `acq/ab6/batch-status.json` for the build commit and readout digest. These checks verify execution and reuse. Compare the images separately when qualifying a new scanner.

## Select the physics once

Set simulation parameters in acquisition `--settings`. Select corrections independently in each inline `--recon` or ReQon `--settings` file. Each [recipe](docs/file-formats.md#reconstruction) uses `"algorithm": "osem"`, a positive iteration count and 1, 2, 4 or 8 subsets. One subset gives MLEM. The `corrections` object requires booleans for `attenuation`, `randoms` and `empiricalDetector`. Other corrections default to off. The planner rejects corrections absent from the acquisition.

The [shared catalog](miphys/effects.json) identifies twelve HD effects across two detector configurations. The geometric detector allows #5 and #6. Directional #12 already models losses and crystal migration and excludes #5 and #6. The [parameter guide](docs/effects.md) links to the required input formats and model assumptions.

| ID | Model | Acquisition settings | Reconstruction correction |
| --- | --- | --- | --- |
| 1 | Positron range | `positronRange` | `positronRange` |
| 2 | Non-collinearity | `nonCollinearity` | `nonCollinearity` |
| 3 | Attenuation at 511 keV | `attenuation` | `attenuation` |
| 4 | Single and double object scatter | `scatter` | `scatter` |
| 5 | Energy-dependent efficiency | `energyEfficiency` | `energyEfficiency` |
| 6 | Intrinsic detector position response | `detectorPsf` | `detectorPsf` |
| 7 | Physical counts, decay and optional Poisson noise | `durationSeconds`, `poisson`, `seed` | Automatic exposure scaling |
| 8 | Random coincidences | `randoms` | `randoms` |
| 9 | Dead time and pileup | `rateEffects` | `rateEffects` |
| 10 | Signed time of flight | `tof` | `tof` |
| 11 | Crystal variation | `crystalVariation` | `crystalNormalization` with independent measured calibration |
| 12 | Calibrated directional response | `empiricalDetector` | `empiricalDetector` |

For new acquisitions, #4 requires #3 and material labels. With #12 it also requires explicit acceptance of an energy approximation. #9 needs a singles model even when #8 is disabled. See [backgrounds and electronics](docs/backgrounds.md). Set `poisson` to `false` for expected counts and `true` for seeded draws. A recipe with #10 off reconstructs the timing sum.

## Share setup across recipes

Pass all recipes together in the desired order. In both standalone and WEBWORLD runs using this Engine, the MPI job writes one readout and passes the generated counts to the first inline reconstruction in RAM. An independent ReQon job loads and verifies the saved measurement once for compatible recipes. Changing the timing representation can require another read. Each recipe starts with a fresh image.

Consecutive on-the-fly recipes can share detector routing and native sensitivities, including routes for matching TOF planes. Changes to iterations, subsets, #1, #4 or #8 alone allow that reuse. A change to subsets or #1 still requires new subset sensitivities. A change to #3 or #12 requires new native sensitivities. When #12 is on in acquisition, off in the first reconstruction and on in the second, the job can still retain the directional weights for the second reconstruction.

In each `summary.json`, inspect `setupReuse.acquisitionHandoff` for the first inline reuse and `measurementAccess` for later reuse. `loaded` includes first use of acquisition buffers. `resident` means an existing observation set was reused. Compare `setupSecondsByPhase` with `iterationComputeSeconds` to distinguish preparation cost from iteration cost. See [memory and I/O](docs/hd-io.md) for limits and exceptions.

## Outputs

| Location relative to the standalone acquisition | Contents |
| --- | --- |
| `ab6/batch-status.json` | Stage, completed stage count, acquisition effect IDs and readout digest. A complete acquisition can coexist with an unfinished reconstruction. |
| `ab6/engine-run.json`, `ab6/file-inputs.json` | Runtime digest, driver hashes, input identities, chosen strategy, memory estimate and ordered recipes |
| `ab6-measurement.json`, `readout/blocks.json` | Measurement seal, detector-pair inventory, physical count totals and exposure metadata |
| `readout/onfly-ranks.json` | One acquisition report for all ranks when using on-the-fly projection |
| `readout/arrays-v150.json`, `readout/values-*.npybin` | Indexed, lossless NumPy records in one stream. `iter_counts` yields zero-based face pairs and raw expected FP64 or sampled int64 count arrays. |
| `recon-01/`, `recon-02/` | One directory per requested reconstruction. Each contains `reconstruction.nii`, `summary.json`, iteration images and timings. |

Independent ReQon keeps the original single-recipe layout. With one `--settings` argument or `settings=f / "recon-on.json"`, the image is `reconstruction.nii` directly in the output directory. With multiple recipes, each gets its own `recon-01/`, `recon-02/` and so on in input order. The shared `batch-status.json` and `file-inputs.json` stay at the output root. Each reconstruction has a `reqon-readout.json` receipt identifying the reused measurement.

Keep the complete measurement directory at its original absolute path. It contains scanner metadata, correction inputs and measurement identities. A saved V2 projector must also remain at its original path. Absolute paths participate in the seals in this release. Keep your original source separately if you want to repeat the simulation. ReQon needs only the frozen acquisition metadata and correction data alongside the measured counts and matching scanner.

## Strategies and resource limits

| Strategy | Acquisition input | Reconstruction |
| --- | --- | --- |
| `onfly` (default) | Native grid and ring geometry. Each rank generates its pairs in memory and traces 16 rays per pair. | Recreates the matched pairs inside MPI. No stored voxel coefficients. |
| `ultrafast` | Supply `--projector PATH` to a compatible, verified V2 weights directory. | Keeps rank-owned coefficients resident across the job. |
| `streaming` or `conventional` | Supply the same V2 inputs as UltraFast. | Reads groups of saved coefficients within the memory budget. Recorded internally as `conventional`. |

ReQon can switch between the two saved modes. On-the-fly acquisitions retain their matrix-free identity. See [a complete saved example](docs/stored.md). The default resource settings are one node, one MPI rank and an 8 GiB planning budget. The engine does not request scheduler resources itself.

To launch inside an existing allocation, match the launcher's rank count and consecutive ranks per node to the plan. Stage the built checkout and inputs on paths visible to the allocation. For example, on a host with two MPI slots, run

```bash
mpiexec -n 2 python -u acquisition.py --mpi \
  --nodes 1 --ranks-per-node 2 --memory-gib 8 \
  --scanner examples/files/scanner.json --source examples/files/source.json \
  --settings examples/files/acquisition-basic.json --output runs/geometry-only
```

For Slurm, replace the launcher prefix with the site's MPI-compatible `srun` invocation. Include `--mpi` to prevent a second launch. Use one CPU per rank and block placement. [Memory estimates](docs/layout.md) and [I/O behavior](docs/hd-io.md) describe the initial and resolved plans.

## Scope and tests

HD uses physical-crystal rings and the full native XYZ grid. For a #12-off comparison against directional measurements the solver reports and excludes structural zeros. Read the support audit with the images. New file acquisitions use Gaussian non-collinearity for #2. Full-angular v313 replay requires original V2 weights and `streaming` or `ultrafast`. Stored timing needs verified v311 data.

Existing [prepared AB6 stage commands](docs/inputs.md) remain available. The WEBWORLD HD folder reader and the HM listmode reader accept different inputs. HM uses ordinary MIPHYS Geant4 PET exports. The Engine does not decode scanner-vendor listmode. Browser and scheduler interfaces are maintained separately.

```bash
python -m unittest discover -s tests -v
python tests/qualify_files.py
python tests/qualify_iterations.py
python tests/qualify_webworld.py
python tests/qualify_backgrounds.py
```

The MPI qualification scripts need two MPI slots. Use `--trace` on small runs for subset-level diagnostics. Traces can consume substantial storage. The software checks establish consistency for the cases exercised. Physical accuracy requires independent reference data. See [qualification details](docs/validation.md) and the [release process](docs/github.md). This is a research development version. No project software license has been selected.
