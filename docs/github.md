# Publishing and using the Engine release

The canonical source for MIPHYS Engine is [parkerjg/MIPHYS-Engine](https://github.com/parkerjg/MIPHYS-Engine). Both the CLI and the optional WEBWORLD path execute the verified files in `runtime/`. No website account or network access is required to run an already downloaded standalone release.

## Reproduce a published version

```bash
git clone --branch v0.12 --single-branch https://github.com/parkerjg/MIPHYS-Engine.git
cd MIPHYS-Engine
git rev-parse HEAD
python3 build.py --verify
```

Use the same commit and inventory digest as the original run. A website deployment may still pin an earlier version. Then follow the build and example instructions in [the README](../README.md).

## Maintainers

1. Review the source and bundled data in [the provenance inventory](provenance.md). Confirm redistribution terms before changing visibility.
2. Keep scientific edits in this repository. Update the runtime inventory, provenance, version checks and tests together. Run [the qualification suite](validation.md) in a clean checkout.
3. Commit and tag each approved version once in the Engine repository. An experiment export can be deployed independently of the web execution pin. A GitHub Release page is optional.
4. The site adapter pins a full Git commit and the SHA-256 digest of `runtime/SHA256SUMS`. Update those pins and the supported version through the site review process. The cache and cluster staging directories can be recreated from the pinned commit. Do not maintain a separate set of runtime edits there.
5. Preserve the previous commit and tag for reproducibility. Future work on main does not change the source selected by an existing pin.
