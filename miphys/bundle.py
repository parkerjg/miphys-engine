"""Verify and open an HD experiment ZIP. Members are data, never commands."""
import argparse
import hashlib
import math
from pathlib import Path
import shutil
from zipfile import ZipFile, BadZipFile, ZIP_STORED, ZIP_DEFLATED

from . import __version__
from .inputs import _parse

_DOCS = {k: k + '.json' for k in ('scanner', 'scene', 'source', 'acquisition')}
_CATALOG = Path(__file__).resolve().parents[1] / 'runtime/miphys_count_isotopes_v96.json'
_MIB = 1024 * 1024


def _inventory(doc):
    if (doc.get('schema') != 'miphys-hd-experiment-v1' or doc.get('engineVersion') not in ('0.6', '0.7', '0.8', '0.8.1', '0.8.2', '0.9', '0.10', '0.10.1', '0.11', __version__)
            or doc.get('strategy') != 'onfly' or any(doc.get(k) != v for k, v in _DOCS.items())):
        raise ValueError('Expected a compatible HD onfly experiment')
    recipes = doc.get('reconstructions')
    if (not isinstance(recipes, list) or len(recipes) > 16
            or recipes != [f'recon-{i+1:02d}.json' for i in range(len(recipes))]):
        raise ValueError('Expected consecutively numbered reconstruction recipes in order')
    files = doc.get('files')
    required = {*_DOCS.values(), *recipes, 'activity.npy'}
    if (not isinstance(files, dict) or not required <= files.keys()
            or files.keys() - required - {'directional.json', 'attenuation.npy', 'materials.u16', 'detector-efficiency.json'}):
        raise ValueError('Unexpected experiment file inventory')
    if doc.get('isotopeCatalogSha256') != hashlib.sha256(_CATALOG.read_bytes()).hexdigest():
        raise ValueError('The export and engine use different isotope catalogs')
    return files


def _references(folder, doc):
    def read(name):
        return _parse((folder / name).read_bytes())

    src, scene = read('source.json'), read('scene.json')
    scanner, settings = read('scanner.json'), read('acquisition.json')
    files = doc['files']
    if (src.get('activity') != 'activity.npy' or 'attenuation' in src
            or src.get('activitySha256') != files['activity.npy']):
        raise ValueError('Invalid activity reference')
    if 'directional.json' in files:
        if scanner.get('calibration') != 'directional.json' or settings.get('empiricalDetector') is not True:
            raise ValueError('Calibration reference mismatch')
    elif 'calibration' in scanner or settings.get('empiricalDetector') is not False:
        raise ValueError('Missing directional calibration')
    field = scene.get('materialField')
    if 'materials.u16' in files or 'materialField' in scene:
        if (not isinstance(field, dict) or field.get('labels') != 'materials.u16'
                or 'materials.u16' not in files or field.get('sha256') != files['materials.u16']):
            raise ValueError('Material field reference mismatch')
    energy = settings.get('energyEfficiency', False)
    if energy is not False or 'detector-efficiency.json' in files:
        if (not isinstance(energy, dict) or energy.get('path') != 'detector-efficiency.json'
                or 'detector-efficiency.json' not in files or energy.get('sha256') != files['detector-efficiency.json']):
            raise ValueError('Detector spectrum reference mismatch')
    mu = scene.get('attenuation')
    if 'attenuation.npy' in files:
        if (settings.get('attenuation') is not True or not isinstance(mu, dict)
                or mu.get('values') != 'attenuation.npy' or mu.get('sha256') != files['attenuation.npy']):
            raise ValueError('Attenuation reference mismatch')
    elif mu is not None or settings.get('attenuation') is not False:
        raise ValueError('Missing attenuation volume')
    isotope = _parse(_CATALOG.read_bytes())['isotopes'][src['isotope']]
    lam = math.log(2) / isotope['halfLifeSeconds']
    exposure = -math.expm1(-lam * settings['durationSeconds']) * isotope['positronYield'] / lam
    if not math.isclose(exposure, doc['exposureSeconds'], rel_tol=1e-10, abs_tol=1e-10):
        raise ValueError('Exposure mismatch')
    print('Experiment export version', doc['engineVersion'])
    if mu is not None:
        print('#3 attenuation grid', mu.get('dims', scene['grid']), 'affineMm', mu.get('affineMm', 'emission grid'))
    print('Verified', src['grid'], 'voxels,', src['isotope'], 'at scan start,',
          src['rasterActivityBq'], 'Bq in grid')
    if 'reference' in doc:
        print('Reference only', doc['reference'])
    print('Acquisition', settings)
    for name in doc['reconstructions']:
        print(name, read(name))


def unpack(archive, destination):
    """Extract the fixed data inventory to a new directory once per job."""
    folder = Path(destination)
    folder.mkdir(mode=0o700)
    try:
        with ZipFile(archive) as z:
            infos = z.infolist()
            if len(infos) > 27 or len(set(z.namelist())) != len(infos) or 'experiment.json' not in z.namelist():
                raise ValueError('Missing manifest, duplicate or extra experiment members')
            for m in infos:
                limit = {'directional.json': 128 * _MIB, 'activity.npy': 256 * _MIB + 1024,
                         'attenuation.npy': 256 * _MIB + 1024, 'materials.u16': 128 * _MIB,
                         'scanner.json': 32 * _MIB, 'detector-efficiency.json': 128 * _MIB}.get(m.filename, 2 * _MIB)
                if (m.compress_type not in (ZIP_STORED, ZIP_DEFLATED) or m.flag_bits & 1
                        or not 0 < m.file_size <= limit or m.filename != m.orig_filename):
                    raise ValueError('Invalid archive member')
            doc = _parse(z.read('experiment.json'))
            files = _inventory(doc)
            if set(z.namelist()) != {*files, 'experiment.json', 'SHA256SUMS'}:
                raise ValueError('Archive members disagree with the manifest')
            checks = []
            for m in infos:
                name = m.filename
                h = hashlib.sha256()
                with z.open(m) as src, (folder / name).open('xb') as dst:
                    while chunk := src.read(_MIB):
                        h.update(chunk)
                        dst.write(chunk)
                    if dst.tell() != m.file_size:
                        raise ValueError(f'Incomplete member {name}')
                if name != 'SHA256SUMS':
                    checks.append(f'{h.hexdigest()}  {name}')
                    if name in files and h.hexdigest() != files[name]:
                        raise ValueError(f'Checksum mismatch for {name}')
            if sorted(checks) != sorted((folder / 'SHA256SUMS').read_text('ascii').splitlines()):
                raise ValueError('SHA256SUMS mismatch')
        _references(folder, doc)
        return doc
    except BaseException:
        shutil.rmtree(folder)
        raise


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('archive', type=Path)
    p.add_argument('destination', type=Path, help='New directory for the verified experiment files')
    args = p.parse_args()
    try:
        unpack(args.archive, args.destination)
    except (OSError, ValueError, KeyError, TypeError, ArithmeticError, BadZipFile) as e:
        p.error(str(e))
