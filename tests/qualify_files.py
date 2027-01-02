"""End-to-end qualification of the HD file interface. Requires two MPI slots."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from miphys import acquire, reconstruct, iter_counts


def read(path):
    return json.loads(path.read_bytes())


def write(path, doc):
    path.write_text(json.dumps(doc, allow_nan=False))
    return path


def compare(left, right, exact=False):
    peak = [0., 0.]
    for i, f in enumerate(['sensitivities.npy'] + [f'update-{n:02d}.npy' for n in range(1, 25)]):
        x, y = (np.load(p / f, allow_pickle=False) for p in (left, right))
        if not np.isfinite(x).all() or not np.isfinite(y).all() or (not i and len(x) != 8):
            raise ValueError(f'Invalid {f}')
        np.testing.assert_allclose(x, y, rtol=0 if exact else 2e-11, atol=0 if exact else 2e-12)
        peak[int(i > 0)] = max(peak[int(i > 0)], float(np.max(np.abs(x - y))))
    print('PASS', left.name, right.name, '8 sensitivities and 24 updates, absolute maxima', peak, flush=True)


def run(root):
    f = root / 'files'
    shutil.copytree(ROOT / 'examples/files', f)
    source = f / 'source.json'
    scanner = f / 'scanner.json'
    recipes = [f / 'recon-off.json', f / 'recon-on.json']
    options = dict(scanner=scanner, source=source, settings=f / 'acquisition.json',
                   recon=recipes, ranks=2, trace=True)
    target = root / 'onfly'
    acquire(**options, output=target, check=True)
    assert not target.exists()
    acquire(**options, output=target)
    status = read(target / 'ab6/batch-status.json')
    assert status['stage'] == 'complete' and status['done'] == 3 and status['engineVersion'] == '0.12'
    assert read(target / 'ab6/mpi-setup.json')['pairFiles'] == 0
    assert not any(target.rglob('pairs.bin')) and not any(target.rglob('voxel.bin'))
    assert not (target / 'truth.npy').exists() and 'sourceGzip' not in read(target / 'request.json')
    assert len(read(target / 'readout/onfly-ranks.json')) == 2
    assert len(list((target / 'readout').glob('*.npybin'))) == 1
    ref = dict(iter_counts(target))
    assert len(ref) == 120 and all(x.dtype == np.float64 for x in ref.values())
    for i in (1, 2):
        summary = read(target / f'recon-{i:02d}/summary.json')
        assert summary['empiricalDetectorCorrection'] == (i == 2)
        assert summary['readoutSha'] == status['readoutSha256'] and summary['randoms']['applied']

    # Only the V2 reference uses the tiny geometry builder. Acquisition is
    # already complete before the saved projector is created.
    saved = root / 'geometry'
    subprocess.run([sys.executable, str(ROOT/'examples/make_fixture.py'), str(saved)], check=True)
    for mode in ['streaming', 'ultrafast']:
        out = acquire(**options, output=root / mode, strategy=mode, projector=saved / 'weights')
        measured = dict(iter_counts(out))
        assert measured.keys() == ref.keys()
        for key in ref:
            np.testing.assert_allclose(measured[key], ref[key], rtol=2e-11, atol=2e-12)
        print('PASS', mode, '120 blocks, max error',
              max(np.max(np.abs(measured[k]-v)) for k, v in ref.items()))
        for i in (1, 2):
            compare(target / f'recon-{i:02d}', out / f'recon-{i:02d}')
        if mode == 'ultrafast':
            reuse = read(out / 'ab6/batch-status.json')['reuse']
            assert [step['geometryLoads'] for step in reuse] == [2, 0, 0]

    # Preserve only the data needed for an independent ReQon launch.
    source.unlink()
    options['settings'].unlink()
    for name in ['onfly', 'streaming']:
        path = root / name
        shutil.rmtree(path / 'ab6')
        for i in (1, 2):
            (path / f'recon-{i:02d}').rename(root / f'baseline-{name}-{i}')
    for name, mode, i in [('onfly','onfly',1), ('onfly','onfly',2), ('streaming','ultrafast',2)]:
        new = reconstruct(scanner=scanner, settings=recipes[i-1], input=root / name,
                          strategy=mode, output=root / f'replay-{name}-{i}', ranks=2, trace=True)
        compare(root / f'baseline-{name}-{i}', new, exact=True)
        assert read(new / 'reqon-readout.json')['action'] == 'reused'

    # Reject a different scanner and a damaged stream. This temporary
    # dataset belongs exclusively to the test.
    alt = read(scanner)
    del alt['calibration']
    wrong = write(f / 'wrong.json', alt)
    cmd = [sys.executable, str(ROOT/'reqon.py'), '--input', str(target), '--settings', str(recipes[1]),
           '--output', str(root/'bad'), '--ranks-per-node', '2']
    def reject(args, reason):
        result = subprocess.run(cmd + args, capture_output=True, text=True, timeout=90)
        if result.returncode == 0 or reason not in result.stderr or (root / 'bad/complete').exists():
            raise ValueError(f'Expected {reason}, got {result.stderr[-500:]}')
    reject(['--scanner', str(wrong), '--check'], 'Scanner or calibration differs')
    reject(['--scanner', str(scanner), '--memory-gib', '1', '--check'], 'exceeding')
    stream, = (target/'readout').glob('*.npybin')
    with stream.open('r+b') as handle:
        handle.seek(-1, 2)
        last = handle.read(1)
        handle.seek(-1, 2)
        handle.write(bytes([last[0] ^ 1]))
    reject(['--scanner', str(scanner)], 'Packed array checksum mismatch')
    print('PASS mismatch, insufficient memory and damaged readout rejected')

    # Switch both scanner and source, using independent activity and μ-map
    # files, no directional calibration and Poisson measurements.
    alt['geometry']['ring']['blocks'] = 18
    second = write(f/'second.json', alt)
    a = np.zeros((4, 18, 20))
    a[1:3, 4:14, 5:15] = 10.
    np.save(f/'a.npy', a)
    np.save(f/'mu.npy', np.full_like(a, .096))
    src = write(f/'other.json', dict(schema='miphys-source-v1', grid=[20,18,4], fovMm=[24,24,6],
             isotope='c11', units='Bq/mm3', referenceTime='scan-start', activity='a.npy',
             attenuation=dict(units='cm^-1', values='mu.npy')))
    spec = write(f/'ac.json', dict(read(f/'acquisition-basic.json'), poisson=True, attenuation=True))
    doc = read(f/'recon-basic.json')
    doc['corrections']['attenuation'] = True
    recipe = write(f/'recon-ac.json', doc)
    data = acquire(scanner=second, source=src, settings=spec, output=root/'data', ranks=2)
    assert read(data/'ab6/batch-status.json')['done'] == 1 and not list(data.glob('recon-*'))
    assert all(x.dtype == np.int64 for _, x in iter_counts(data))
    for path in (src, f/'a.npy', f/'mu.npy', spec):
        path.unlink()
    result = reconstruct(scanner=second, input=data/'readout', settings=recipe, output=root/'fresh', ranks=1)
    summary = read(result/'summary.json')
    assert summary['completedUpdates'] == 24 and summary['attenuationCorrection']
    print('PASS second scanner, C-11, external arrays, #3, counts, 2 to 1 ranks')


if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as tmp:
        run(Path(tmp).resolve())
