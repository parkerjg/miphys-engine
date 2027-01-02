"""Check the saved metadata of every inline or independent BR200 reconstruction."""
from hashlib import sha256
import json
from pathlib import Path
import sys


def read(path):
    return json.loads(path.read_bytes())


def enabled(settings):
    return {key for key, value in settings['corrections'].items() if value}


def verify(mode, commit, run, *paths):
    run = Path(run)
    inline = mode in ('inline', 'combined')
    if mode == 'combined':
        source = root = run
        workspace = source/'ab6'
        recipes = list(map(Path, paths))
    elif inline:
        source = root = run/'acq'
        workspace = source/'ab6'
        doc = read(run/'inputs/experiment.json')
        recipes = [run/'inputs'/name for name in doc['reconstructions']]
    elif mode == 'reqon' and len(paths) >= 2:
        source, *recipes = map(Path, paths)
        workspace = root = run
    else:
        raise SystemExit('Expected inline run or ReQon run, source and recipes')

    seal = read(source/'ab6-measurement.json')
    status = read(workspace/'batch-status.json')
    stages = len(recipes) + int(inline)
    if (status['stage'] != 'complete' or status['count'] != stages or status['done'] != stages
            or status['engineCommit'] != commit or status['engineVersion'] != '0.12'
            or status['readoutSha256'] != seal['readoutSha256'] or not (source/'complete').is_file()):
        raise SystemExit('Check Engine build identity, stage count and sealed readout')
    print(json.dumps(status, indent=2))
    for i, recipe in enumerate(recipes, 1):
        folder = root/f'recon-{i:02d}' if inline or len(recipes) > 1 else root
        settings = read(recipe)
        receipt = read(folder/'reqon-readout.json')
        result = read(folder/'summary.json')
        raw = (folder/'request.json').read_bytes()
        request = json.loads(raw)
        # The runtime checks each applied operator against the stage request.
        # Bind that exact request to the user's ordered recipe and measurement.
        if (receipt['action'] != 'reused' or receipt['acquisitionSeconds'] != 0
                or receipt['readout'] != seal['readout'] or receipt['readoutSha256'] != seal['readoutSha256']
                or not result['complete'] or result['readoutSha'] != seal['readoutSha256']
                or not result['measuredSha'] or result['measuredSha'] != status['measuredSha']
                or not (folder/'complete').is_file() or not (folder/'reconstruction.nii').is_file()
                or result['requestSha'] != sha256(raw).hexdigest() or enabled(request) != enabled(settings)
                or any(result[k] != settings[k] or request[k] != settings[k] for k in ('iterations', 'subsets'))
                or result['completedUpdates'] != settings['iterations'] * settings['subsets']):
            raise SystemExit(f'Check measurement reuse and settings for reconstruction {i} ({recipe.name})')
        if not inline:
            print(json.dumps(receipt, indent=2))
        print(f"PASS {recipe.name}, {result['completedUpdates']} updates, same readout, "
              f"#12 {result['empiricalDetectorCorrection']}, AC {result['attenuationCorrection']}")
        if 'setupReuse' in result:
            print('Setup reuse', result['setupReuse'])
            print('Setup seconds by phase', {k: round(v, 3) for k, v in result['setupSecondsByPhase'].items()})
        print(folder/'reconstruction.nii')
    print('PASS', stages, 'stage' if stages == 1 else 'stages')


if __name__ == '__main__':
    verify(*sys.argv[1:])
