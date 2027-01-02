"""Local BR200 launcher checks with fake accounting and no cluster access."""
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest


ROOT = Path(__file__).resolve().parents[1]


class BR200Test(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory(prefix='engine test ')
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name)
        self.env = dict(os.environ, PATH=f"{self.work}:{os.environ['PATH']}", BASH_ENV='',
                        SLURM_JOB_ID='88', SLURM_SUBMIT_DIR=str(self.work), SLURM_JOB_NUM_NODES='4',
                        SLURM_NTASKS_PER_NODE='3', SLURM_MEM_PER_NODE='32768')
        (self.work/'examples').symlink_to(ROOT/'examples')
        (self.work/'build.py').touch()
        (self.work/'reqon.py').write_text('import json,sys;print(json.dumps(sys.argv))')
        for name, cmd in [('module', 'exit 0'), ('git', 'echo commit'),
                          ('sacct', 'echo "$ACCOUNTING"'), ('srun', 'printf "%s\\n" "$@" > launch')]:
            p = self.work/name
            p.write_text('#!/bin/bash\n' + cmd + '\n')
            p.chmod(0o700)
        self.run_dir = self.work/'runs/42'
        self.acq = self.run_dir/'acq'
        (self.acq/'readout').mkdir(parents=True)
        (self.acq/'complete').touch()
        self.seal = dict(readout=str(self.acq/'readout'), readoutSha256='abc')
        (self.acq/'ab6-measurement.json').write_text(json.dumps(self.seal))
        (self.run_dir/'inputs').mkdir()
        self.scanner = self.run_dir/'inputs/scanner.json'
        self.scanner.touch()
        self.recipes = [self.work/'first recipe.json', self.work/'second.json']
        for i, p in enumerate(self.recipes):
            p.write_text(json.dumps(dict(iterations=i+1, subsets=[1,4][i],
                                    corrections=dict(attenuation=True, randoms=True, empiricalDetector=bool(i)))))
        self.env['ACCOUNTING'] = f'42|COMPLETED|hd_inline|{self.work}'

    def launch(self, *args, ok=True):
        p = subprocess.run(['bash', 'examples/br200-reqon.sbatch', *args], cwd=self.work,
                           env=self.env, text=True, capture_output=True)
        self.assertEqual(p.returncode == 0, ok, p.stderr + p.stdout)
        return p.stdout.strip().splitlines()

    def test_resolve(self):
        self.assertEqual(self.launch('--resolve', '42'), [str(self.acq)])
        for state in ('PENDING', 'FAILED', 'RUNNING'):
            self.env['ACCOUNTING'] = f'42|{state}|hd_inline|{self.work}'
            self.launch('--resolve', '42', ok=False)
        for record in ('hd_reqon|/', 'hd_inline|relative', f'hd_inline|{self.work}|extra'):
            self.env['ACCOUNTING'] = '42|COMPLETED|' + record
            self.launch('--resolve', '42', ok=False)

    def test_check_and_legacy_input(self):
        args = json.loads(self.launch('--check', '--layout', '4', '3', '32', '42', *self.recipes)[-1])
        self.assertEqual(args[-4:], ['--settings', str(self.recipes[0]), '--settings', str(self.recipes[1])])
        self.assertEqual(Path(args[args.index('--scanner')+1]).resolve(), self.scanner)
        self.assertIn('--check', args)
        self.assertEqual(args[args.index('--ranks-per-node')+1], '3')
        self.scanner.rename(self.work/'another.json')
        self.launch('--check', self.acq, self.recipes[0], ok=False)
        self.launch('--check', self.acq, self.recipes[0], '--scanner', 'another.json')
        (self.acq/'readout').rename(self.acq/'detector-readout-9x9')
        self.env['ACCOUNTING'] = f'42|COMPLETED|miphys_cached_acquisition|{self.acq}'
        args = json.loads(self.launch('--check', '42', self.recipes[0], 'streaming')[-1])
        self.assertNotIn('--scanner', args)
        self.assertEqual(args[args.index('--strategy')+1], 'streaming')
        self.assertFalse((self.work/'launch').exists())

    def save_results(self, recipes, inline=False):
        out = self.work/'runs/reqon-88'
        root = self.acq if inline else out
        workspace = self.acq/'ab6' if inline else out
        workspace.mkdir(parents=True)
        for i, recipe in enumerate(recipes, 1):
            folder = root/f'recon-{i:02d}' if inline or len(recipes) > 1 else root
            folder.mkdir(exist_ok=True)
            (folder/'request.json').write_bytes(recipe.read_bytes())
            (folder/'reqon-readout.json').write_text(json.dumps(dict(self.seal, action='reused', acquisitionSeconds=0)))
            d = json.loads(recipe.read_bytes())
            (folder/'summary.json').write_text(json.dumps(dict(
                complete=True, readoutSha='abc', measuredSha='xyz', requestSha=sha256(recipe.read_bytes()).hexdigest(),
                iterations=d['iterations'], subsets=d['subsets'], completedUpdates=d['iterations']*d['subsets'],
                empiricalDetectorCorrection=d['corrections']['empiricalDetector'], attenuationCorrection=True)))
            (folder/'complete').touch()
            (folder/'reconstruction.nii').touch()
        steps = len(recipes) + int(inline)
        status = dict(stage='complete', count=steps, done=steps, engineCommit='commit',
                      engineVersion='0.12', readoutSha256='abc', measuredSha='xyz' if recipes else None)
        (workspace/'batch-status.json').write_text(json.dumps(status))
        return root

    def test_inline_and_single_replay(self):
        self.save_results(self.recipes, inline=True)
        inputs = self.run_dir/'inputs'
        (inputs/'experiment.json').write_text(json.dumps(dict(reconstructions=[r.name for r in self.recipes])))
        for recipe in self.recipes:
            (inputs/recipe.name).write_bytes(recipe.read_bytes())
        result = subprocess.check_output([sys.executable, ROOT/'examples/br200_results.py',
                                          'inline', 'commit', self.run_dir], text=True)
        self.assertIn('PASS 3 stages', result)
        self.save_results(self.recipes[:1])
        self.assertIn('PASS 1 stage', self.launch(self.acq, self.recipes[0]))

    def test_multi_replay(self):
        out = self.save_results(self.recipes)
        self.assertIn('PASS 2 stages', self.launch('42', *self.recipes))
        cmd = (self.work/'launch').read_text().splitlines()
        self.assertEqual(cmd.count('--settings'), 2)
        self.assertEqual(cmd.count('reqon.py'), 1)
        self.assertIn('-n12', cmd)
        self.launch('42', *reversed(self.recipes), ok=False)
        (out/'recon-02/reqon-readout.json').write_text(json.dumps(dict(self.seal, action='generated', acquisitionSeconds=0)))
        self.launch('42', *self.recipes, ok=False)


if __name__ == '__main__':
    unittest.main()
