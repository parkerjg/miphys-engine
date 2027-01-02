# Source from the BR200 launcher. Only build explicitly trusted CMake projects.
# Keep the QEPET Python, compiler and libraries out of the Engine MPI process.
miphys_check_geant4() { _miphys_geant4 "$1"; }

miphys_build_geant4() {
    if [[ ! ${SLURM_JOB_ID:-} || ! ${2:-} ]]; then
        echo 'A Slurm allocation and a fresh Geant4 build directory are required.' >&2
        return 2
    fi
    _miphys_geant4 "$1" "$2"
}

_miphys_geant4() {
    local settings entry
    settings=$(python3 - "$@" <<'PY'
import json, os, re, shlex, shutil, subprocess, sys
from pathlib import Path

project = Path(sys.argv[1]).resolve()
build = Path(sys.argv[2]).absolute() if len(sys.argv) == 3 else None
target = json.loads((project/'manifest/export-manifest.json').read_bytes())['targets']['geant4']
if not (project/'CMakeLists.txt').is_file():
    sys.exit('Missing CMakeLists.txt in Geant4 project ' + str(project))

# The caller selects the trusted toolkit, never the experiment archive.
prefix = os.environ.get('MIPHYS_QEPET_ENV')
if not prefix:
    prefix = '/N/project/MIPHYS/QEPET/env'
    if not (Path(prefix)/'bin/geant4-config').is_file() and shutil.which('geant4-config'):
        prefix = Path(shutil.which('geant4-config')).resolve().parents[1]
prefix = Path(prefix).expanduser().resolve()
config = prefix/'bin/geant4-config'
if not os.access(config, os.X_OK):
    sys.exit(f'Missing {config}. Set MIPHYS_QEPET_ENV to the Geant4 {target} installation.')
libs = [prefix/'lib', prefix/'lib64']
paths = os.pathsep.join(str(d) for d in libs if d.is_dir())
env = os.environ.copy()
def prepend(name, value):
    env[name] = os.pathsep.join(filter(None, (str(value), env.get(name))))
prepend('PATH', prefix/'bin')
prepend('LD_LIBRARY_PATH', paths)
prepend('CMAKE_PREFIX_PATH', prefix)
def query(*args):
    return subprocess.check_output(args, text=True, env=env).strip()
version = query(config, '--version')
if version != target:
    sys.exit(f'Project requires Geant4 {target}, found {version} in {prefix}')
cmake = shutil.which('cmake', path=env['PATH'])
v = re.search(r'version (\d+)\.(\d+)', query(cmake,'--version')) if cmake else None
if not v or tuple(map(int,v.groups())) < (3,20):
    sys.exit('Load CMake 3.20 or later to build miphys_g4.')
configs = [d/'cmake/Geant4' for d in libs] + [prefix/'share/Geant4/cmake']
g4dir = next((d for d in configs if (d/'Geant4Config.cmake').is_file()), None)
if not g4dir:
    sys.exit('Cannot find Geant4Config.cmake under ' + str(prefix))
print(f'Geant4 {version} in {prefix}, using {cmake}', file=sys.stderr)

# Read only dataset settings from the selected toolkit's activation hooks.
for hook in [prefix/'bin/geant4.sh', *sorted((prefix/'etc/conda/activate.d').glob('*geant4*.sh'))]:
    if not hook.is_file():
        continue
    setup = dict(env, CONDA_PREFIX=str(prefix))
    data = subprocess.check_output(['bash','-c','source "$1" >&2 && env -0','geant4',hook],env=setup)
    for record in os.fsdecode(data).split('\0'):
        key, _, value = record.partition('=')
        if key == 'GEANT4_DATA_DIR' or re.fullmatch('G4[A-Z0-9_]+DATA',key):
            env[key] = value

required = {'G4ENSDFSTATEDATA','G4LEDATA','G4LEVELGAMMADATA','G4RADIOACTIVEDATA'}
advertised = {}
for line in query(config,'--datasets').splitlines():
    row = shlex.split(line)
    if len(row)>=3 and re.fullmatch('G4[A-Z0-9_]+DATA',row[1]):
        advertised[row[1]] = Path(row[2])
roots = [prefix/p for p in ('share/Geant4/data','share/geant4/data','share/Geant4','share/data','share','data')]
roots.extend((prefix/'share').glob('Geant4-*/data'))
for key in sorted(required.union(advertised)):
    def valid(p):
        return p.is_dir() and (key!='G4ENSDFSTATEDATA' or (p/'ENSDFSTATE.dat').is_file())
    source = advertised.get(key)
    candidates = [Path(env[key])] if env.get(key) else []
    if source and env.get('GEANT4_DATA_DIR'):
        candidates.append(Path(env['GEANT4_DATA_DIR'])/source.name)
    if source:
        candidates.append(source)
    path = next((p.resolve() for p in candidates if p.is_absolute() and valid(p)),None)
    if path is None and source:
        matches = {p.resolve() for p in (r/source.name for r in roots) if valid(p)}
        if len(matches)==1:
            path = matches.pop()
    if path is None:
        if key in required:
            sys.exit(f'Missing or ambiguous {key}. Set it to the matching dataset for Geant4 {version}.')
        continue
    env[key] = str(path)
    print(f'{key}={path}', file=sys.stderr)
    print(f'{key}={path}')
print('MIPHYS_G4_LD_LIBRARY_PATH=' + paths)

if build:
    try:
        build.mkdir(mode=0o700)
    except OSError as exc:
        sys.exit(f'Use a fresh, writable Geant4 build directory. {exc}')
    def run(*args):
        subprocess.run([cmake,*args], check=True, env=env, stdout=sys.stderr)
    run('-S',project,'-B',build,'-DCMAKE_BUILD_TYPE=Release',f'-DGeant4_DIR={g4dir}',f'-DCMAKE_PREFIX_PATH={prefix}')
    run('--build',build,'--target','miphys_g4','--parallel',str(min(4,len(os.sched_getaffinity(0)))))
    exe = build/'miphys_g4'
    if not exe.is_file() or not os.access(exe,os.X_OK):
        sys.exit('CMake did not produce ' + str(exe))
    print('MIPHYS_G4_EXECUTABLE=' + str(exe))
PY
    ) || return 1
    while IFS= read -r entry; do
        [[ $entry =~ ^(G4[A-Z0-9_]+DATA|MIPHYS_G4_LD_LIBRARY_PATH|MIPHYS_G4_EXECUTABLE)= ]] || return 1
        export "$entry"
    done <<< "$settings"
}
