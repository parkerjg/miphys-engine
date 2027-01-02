"""Common MPI entry point for a local plan and the opt-in web deployment."""
from pathlib import Path
import re
import sys
import traceback

from exchange import Wire
from frozen import load
from plan import atomic, digest
from resident import require
import web_batch

VERSION = '0.12'
ROOT = Path(__file__).resolve().parent
UPSTREAM = 'e69ed53cce4dc4bf0d26dd34eac1cec6942983e4'


def execute(config, workspace, *, trace=False, wire=None):
    """Run one validated AB6 plan in one MPI lifetime, retaining resident state."""
    w = wire if wire is not None else Wire(ROOT / 'wire.so')
    status = dict(index=0, stage='setup', done=0, engineVersion=VERSION,
                  upstream=UPSTREAM, engineRepository='parkerjg/MIPHYS-Engine',
                  engineCommit=config.get('engineCommit'), batchId=config['batchId'],
                  count=len(config['stages']), mode=config['strategy'])
    try:
        if not w.rank:
            sha = digest(ROOT / 'SHA256SUMS')
            require(config['runtime'] == sha, 'Engine release changed after planning')
            status['engineManifestSha256'] = sha
            pathway = "HM" if config.get("measurementMethod") == "geant4" else "HD"
            if pathway == "HM":
                status.update(pathway=pathway, measurementMethod="geant4")
            print(f"MIPHYS Engine v{VERSION} | {pathway} | {config['strategy']} | {sha}", flush=True)
            atomic(workspace / 'engine-run.json', dict(status, stages=config['stages'],
                   trace=trace, ranks=w.size, python=sys.version.split()[0]))
        web_batch.run(w, config, status, workspace=workspace, trace=trace)
    except BaseException as exc:
        traceback.print_exc()
        if not w.rank:
            try:
                status.update(failed=True, error=str(exc)[:500])
                atomic(workspace / 'batch-status.json', status)
            except Exception:
                traceback.print_exc()
        w.lib.die()
        raise
    if w.lib.done():
        raise RuntimeError('MPI finalization failed')


def staged(sha):
    """Scheduler adapter. The server fixes the file paths, plan and release."""
    path = ROOT / 'batch-web.json'
    require(digest(path) == sha, 'Batch manifest changed')
    config = load(path)
    require(config.get('engineVersion') == VERSION and
            bool(re.fullmatch('[a-f0-9]{40}', str(config.get('engineCommit', '')))),
            'Missing or incorrect Engine identity')
    require(config['stages'][0]['folder'] == str(ROOT) or
            Path(config['stages'][0]['folder']).resolve() == ROOT, 'Unexpected stage path')
    execute(config, ROOT)


if __name__ == '__main__':
    if len(sys.argv) != 2:
        sys.exit('For interactive use, run acquisition.py or reqon.py at the repository root.')
    staged(sys.argv[1])
