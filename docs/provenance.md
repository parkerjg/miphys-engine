# Source and data inventory

This research snapshot was extracted from HD at commit `e69ed53cce4dc4bf0d26dd34eac1cec6942983e4`. Run `python build.py --verify` for the exact release inventory digest.

- Version 0.12 retains the upstream SHA-256 values in `upstream.json`. The `engine_changes` section records the reviewed changes to those inherited files. The 171-file `runtime/SHA256SUMS` inventory covers both inherited code and the Engine additions. The historical `orchestration.diff` describes the original extraction only.
- The Engine adds the V2 pair generator, scanner preparation and recovery, compact detector preparation and optional FP64 attenuation factor generation. The inherited changes bind these plans to AB6 and reuse the existing background estimator. No saved matrix is created by the pair generator.
- `engine_v02.py` keeps its original filename for the common MPI launcher. Its version and the recorded runtime identity are 0.12. File-based runs also record SHA-256 digests for the Python drivers and the planning modules in `file-inputs.json`. A clean Git build records the checkout commit in the build receipt. The file driver propagates it to the run when the driver hashes and runtime inventory agree. Source archives or builds without a verified commit may record null. The runtime manifest covers the flat runtime directory. Each deployment chooses its own release pin.
- `cli.py`, `build.py`, `acquisition.py`, `reqon.py`, the geometric example, its dense checker and the qualification runner support standalone use. The four-rank crystal tests and unit tests are adapted from the same snapshot. Import paths refer to the flattened runtime. The energy fixture contains only the model and freeze helpers from the v95 energy test.
- The original 0.2 extraction included 16 preparation and support files from the same upstream tree, including the xraylib notice. The new `projector-files.json` identifies the isolated projector subset of the original batch manifest. Its paths are logical names. The runtime stores their basenames.
- The complete upstream manifest includes shared utilities for earlier modes and MC-related handling. Their presence is part of reproducing the staged source inventory. The documented HD and HM commands use that shared runtime. Historical diagnostic scripts, alternate launchers and other conditional imports may require their original test environments or additional modules.

## Geant4 and HM

The [Geant4 Collaboration](https://geant4.web.cern.ch/about/) develops the transport toolkit. Users install it separately and supply an experiment-specific application. This repository ships no Geant4 library, physics data or vendor software.

The HM adapter reuses MIPHYS scientific routines for readout, event clocks, crystal assignment, electronics and truth bookkeeping from the MIPHYS Geant4 exporter v2.9.2. The streaming sorter in `miphys/hm/` adapts MIPHYS coincidence-sorter 1.2.0. The Engine records hashes of its Python and CommonJS drivers in `file-inputs.json`. The transport receipt records the project and application digests. Record the installed toolkit, physics list, compiler and data versions as well when reporting a study. See [HM provenance](geant4.md).

## Data review before public distribution

No project license was selected for this snapshot. The maintainers should decide the software license and review ownership, permissions and acknowledgements for bundled data before making a public release. Preserve the per-file citations and source identifiers. The following inventory is taken from the supplied scientific files.

| File in runtime | Recorded provenance |
| --- | --- |
| miphys_count_isotopes_v96.json | Frozen MIPHYS source parameters, including the Ge-68 equilibrium assumption. |
| miphys_noncollinearity_atoms_v75.json | Bohlen et al. model and data inputs from Geant4 atomic shells and xraylib Compton profiles. |
| miphys_noncollinearity_library_v75.json | Angular data derived from the atomic inputs, with source checksums and model citation. |
| miphys_nc_material_library_v84.json | Material mixture fits, source hashes, scope and fit criteria. |
| miphys_positron_range_catalog_v1.json | Paneque-Yunta et al., [Physics in Medicine & Biology 70, 165013](https://doi.org/10.1088/1361-6560/adf591). The catalog records PRcomp data sources, versions and known limitations. Review the data terms separately from the article. |
| miphys_scatter_xsections_v94.json | xraylib 4.3.0 CS_Total / EPDL and Klein–Nishina scattering model. |

No production job directories, patient images, scanner caches, cloud credentials, PHP files or website assets are part of the standalone archive. Build outputs and example runs are local and excluded from version control by default when using the documented paths.
