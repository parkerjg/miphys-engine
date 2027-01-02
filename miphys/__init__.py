"""File-based HD and HM acquisition and reconstruction. Launch one isolated MPI job per call."""
from pathlib import Path
import os
import subprocess
import sys

__version__ = '0.12'
ROOT = Path(__file__).resolve().parents[1]


def _local_modules():
    # The original AB6 modules share a flat namespace. Make them available
    # only when loading the low-level input or planner modules.
    path = str(ROOT / 'runtime')
    if path not in sys.path:
        sys.path.append(path)


def _run(command, scanner, settings, output, strategy, projector, ranks, memory_gib,
         check, trace, extra):
    out = Path(output).resolve()
    args = [sys.executable, str(ROOT / command),
            '--settings', os.fspath(settings), '--output', str(out),
            '--strategy', strategy, '--ranks-per-node', str(ranks),
            '--memory-gib', str(memory_gib), *extra]
    if scanner is not None:
        args.extend(['--scanner', os.fspath(scanner)])
    if projector is not None:
        args.extend(['--projector', os.fspath(projector)])
    if check:
        args.append('--check')
    if trace:
        args.append('--trace')
    # A process boundary lets Python callers run MPI repeatedly without
    # re-initializing a finalized communicator or changing their working directory.
    if any(key in os.environ for key in ('OMPI_COMM_WORLD_RANK', 'PMI_RANK', 'SLURM_PROCID')):
        raise RuntimeError('Call the Python API once outside MPI. Use the CLI with --mpi inside a launcher.')
    subprocess.run(args, check=True)
    return None if check else out


def acquire(*, scanner, source, settings, output, scene=None, recon=(), strategy='onfly',
            projector=None, ranks=1, memory_gib=8, check=False, trace=False, support_background_cm_inv=None,
            method=None, geant4_project=None, geant4_executable=None, listmode=None, prepared=None):
    """Acquire into a new directory. Supply an ordered sequence of inline recipes."""
    if isinstance(recon, (str, os.PathLike)):
        recon = [recon]
    extra = ['--source', os.fspath(source)]
    for key, value in (("method", method), ("geant4-project", geant4_project),
                       ("geant4-executable", geant4_executable), ("listmode", listmode), ("prepared", prepared)):
        if value is not None:
            extra.extend(["--" + key, os.fspath(value)])
    if scene is not None:
        extra.extend(['--scene', os.fspath(scene)])
    if support_background_cm_inv is not None:
        extra.extend(['--support-background-cm-inv', str(support_background_cm_inv)])
    for path in recon:
        extra.extend(['--recon', os.fspath(path)])
    return _run('acquisition.py', scanner, settings, output, strategy, projector,
                ranks, memory_gib, check, trace, extra)


def reconstruct(*, scanner=None, input, settings, output, strategy='onfly', projector=None,
                ranks=1, memory_gib=8, check=False, trace=False, source=None, scene=None,
                acquisition_settings=None, prepared=None, support_background_cm_inv=None):
    """Apply one recipe path or an ordered sequence. Omit scanner for WEBWORLD inputs."""
    recipes = [settings] if isinstance(settings, (str, os.PathLike)) else list(settings)
    if not recipes:
        raise ValueError('Provide at least one reconstruction recipe')
    extra = ['--input', os.fspath(input)]
    for key, value in (("source", source), ("scene", scene), ("acquisition-settings", acquisition_settings),
                       ("prepared", prepared)):
        if value is not None:
            extra.extend(["--" + key, os.fspath(value)])
    if support_background_cm_inv is not None:
        extra.extend(["--support-background-cm-inv", str(support_background_cm_inv)])
    for recipe in recipes[1:]:
        extra.extend(['--settings', os.fspath(recipe)])
    return _run('reqon.py', scanner, recipes[0], output, strategy, projector,
                ranks, memory_gib, check, trace, extra)


def iter_counts(directory):
    """Yield ((face_a, face_b), ndarray) in acquisition units, one block at a time.

    Reads the public file format with NumPy alone. Coordinates are zero-based.
    Keep the complete run directory available while iterating.
    """
    import hashlib
    import io
    import json
    import numpy as np
    from .measurement import open_measurement
    data = open_measurement(directory)
    folder, meta = data.readout, data.manifest

    def checked(path, expected):
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != expected:
            raise ValueError(f'Checksum mismatch for {path.name}')
        return json.loads(raw)

    dim = meta['identity']['dimensions']
    width = dim['tangential'] * dim['axial']
    dtype = np.dtype('<i8' if meta.get('monteCarlo') or (meta.get('physicalCounts') or {}).get('poisson') else '<f8')

    def validate(arr, entry):
        if (arr.shape != (width, width) or arr.dtype != dtype or not arr.flags.c_contiguous
                or hashlib.sha256(arr).hexdigest() != entry['dataSha256']):
            raise ValueError('Measurement array failed validation')
        return tuple(entry['faces']), arr

    if 'arrayIndexSha256' not in meta:
        for entry in meta['blocks']:
            yield validate(np.load(folder / entry['file'], allow_pickle=False), entry)
        return
    index = checked(folder / 'arrays-v150.json', meta['arrayIndexSha256'])
    if index.get('contract') != 'miphys-array-store-v150':
        raise ValueError('Unsupported measurement index')
    names = {v['pack'] for v in index['arrays'].values()}
    if len(names) != 1:
        raise ValueError('Expected a single measurement stream')
    name = names.pop()
    if name != Path(name).name or not name.endswith('.npybin'):
        raise ValueError('Invalid stream name')
    with (folder / name).open('rb') as stream:
        for entry in meta['blocks']:
            a, b = entry['faces']
            row = index['arrays'][entry['file']]
            if row['offset'] != stream.tell() or not 0 < row['bytes'] <= 8*width*width + 4096:
                raise ValueError('Invalid packed record')
            raw = stream.read(row['bytes'])
            if len(raw) != row['bytes'] or hashlib.sha256(raw).hexdigest() != row['sha256']:
                raise ValueError(f'Damaged measurement on faces {a}, {b}')
            yield validate(np.load(io.BytesIO(raw), allow_pickle=False), entry)
        if stream.read(1) or len(meta['blocks']) != len(index['arrays']):
            raise ValueError('Unexpected measurement payload')
