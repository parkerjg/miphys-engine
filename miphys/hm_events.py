"""MIPHYS HM listmode → shared measured detector blocks.

Geant4 supplies transport. MIPHYS interprets measured crystal IDs and sorts
prompts. Never derive detector addresses from a hit or a truth coordinate.
The archive stays in place. The prepared path, when given, is WEBWORLD's
existing verified coincidence directory, not a working directory.
"""
import gzip
import hashlib
import io
import json
import math
import os
import re
import shutil
import struct
import subprocess
import zipfile
from pathlib import Path

import numpy as np

_SORTER = 'browser-physics-v1 coincidence-sorter-1.2.0'
_PREPARED = 'miphys-prepared-coincidences-v1'
_MANIFEST = 'results/listmode-manifest.json'
_STREAM = Path(__file__).with_name('hm') / 'stream.cjs'
_GROUP = 128  # WEBWORLD tools/prepare_coincidences_v1.cjs
_BATCH = 65536
_EVENT = np.dtype([('i', '<u4'), ('j', '<u4'), ('dt', '<f8'), ('category', 'u1')])
_MAX_CHUNK = 256 << 20
_MEMBERS = dict(experiment='experiment.miphys.json', export='manifest/export-manifest.json',
                run='output/run_summary.json', summary='output/import_summary.json')


def _require(ok, message):
    if not ok:
        raise ValueError('HM listmode: ' + message)


def _natural(n):
    return type(n) is int and n >= 0


def _digest(path):
    h = hashlib.sha256()
    with path.open('rb') as src:
        for b in iter(lambda: src.read(8 << 20), b''):
            h.update(b)
    return h.hexdigest()


def _preview_digest(path):
    """Check the exporter's digest declaration during planning only."""
    side = path.with_name(path.name + '.sha256')
    if side.is_file() and not side.is_symlink() and side.stat().st_size <= 4096:
        row = side.read_bytes().rstrip(b'\r\n')
        value, sep, name = row.partition(b'  ')
        if (sep and re.fullmatch(b'[0-9a-f]{64}', value)
                and os.path.basename(name) == os.fsencode(path.name)):
            print('Prepared preview uses the declared ZIP checksum. The job verifies the bytes before import.',
                  flush=True)
            return value.decode('ascii')
    print('No usable ZIP checksum sidecar. Reading the archive to check its identity.', flush=True)
    return _digest(path)


def _verified(data, expected):
    _require(len(data) == expected['byteLength'] and
             hashlib.sha256(data).hexdigest() == expected['sha256'],
             'length or checksum mismatch for ' + expected['path'])
    return data


def _safe(name):
    return (isinstance(name, str) and '\\' not in name and ':' not in name and
            not any(k in ('', '.', '..') for k in name.split('/')))


def _inventory(z):
    names = z.namelist()
    _require(len(set(names)) == len(names) and all(map(_safe, names)) and
             _MANIFEST in names, 'missing manifest or ambiguous ZIP paths')
    _require(z.getinfo(_MANIFEST).file_size <= 128 << 20, 'oversized manifest')
    raw = z.read(_MANIFEST)
    manifest = json.loads(raw)
    _require(manifest.get('kind') == 'miphys-measured-listmode' and
             manifest.get('version') in ('1.0.0', '2.0.0'), 'expected measured-listmode v1/v2')
    inventory = {v['path']: v for v in manifest['inventory']}
    _require(len(inventory) == len(manifest['inventory']) and set(inventory) == set(names)-{_MANIFEST}
             and set(_MEMBERS.values()) <= set(inventory), 'inconsistent ZIP inventory')
    for name, item in inventory.items():
        _require(z.getinfo(name).file_size == item['byteLength'] and
                 re.fullmatch('[0-9a-f]{64}', item['sha256']), 'invalid inventory entry ' + name)
    return manifest, inventory, hashlib.sha256(raw).hexdigest()


def _check_parts(base, info, manifest):
    path = base/'manifest.json'
    _require(path.is_file() and not path.is_symlink() and path.stat().st_size <= 128 << 20,
             'missing or invalid prepared manifest')
    meta = json.loads(path.read_bytes())
    _require(meta.get('contract') == _PREPARED and meta.get('version') == '1.0.0' and
             meta.get('sourceSha256') == info['sha256'] and meta.get('sourceBytes') == info['sourceBytes']
             and meta.get('experimentFingerprint') == info['export']['experimentFingerprint']
             and meta.get('totalChunks') == len(manifest['chunks'])
             and meta.get('measuredSingles') == info['summary']['measuredSingles']
             and meta.get('sorterVersion') == _SORTER, 'prepared data do not match the supplied ZIP')
    # Same effective prompt settings after normalization of the canonical aliases.
    cfg = info['experiment']['acquisition']['coincidence']
    prepared = meta['sorterConfig']
    energy = cfg.get('energyWindowKeV', [cfg.get('energyLowKeV',425), cfg.get('energyHighKeV',650)])
    _require(prepared['windowPolicy'] == 'first_single_fixed' and
             cfg.get('windowNs', 4) == prepared['windowNs'] and
             energy == [prepared['energyLowKeV'], prepared['energyHighKeV']] and
             cfg.get('minimumDetectorSeparationDeg', cfg.get('minSeparationDeg',90)) == prepared['minSeparationDeg']
             and cfg.get('multiplePolicy', 'winner') == prepared['multiplePolicy'],
             'prepared coincidence configuration differs from acquisition')
    _require(re.fullmatch('[0-9a-f]{64}',meta['sorterCodeSha256']), 'invalid sorter code digest')
    seen = set()
    total = end = 0
    for p in meta['parts']:
        name = p['file']
        _require(_safe(name) and '/' not in name and name not in seen and
                 p.get('contract') == 'miphys-prepared-coincidences-part-v1' and
                 p['sourceSha256'] == info['sha256'] and p['sorterVersion'] == _SORTER and
                 p['sorterCodeSha256'] == meta['sorterCodeSha256'] and
                 re.fullmatch('[0-9a-f]{64}',p['sorterConfigSha256']) and
                 p['sorterConfigSha256']==meta['parts'][0]['sorterConfigSha256'] and
                 re.fullmatch('[0-9a-f]{64}',p['sha256']) and _natural(p['coincidences']) and
                 p['first'] == end + 1 and end <= p['end'] <= meta['totalChunks'] and
                 (end<p['end'] or meta['totalChunks']==0==len(seen)) and
                 sum(c['rowCount'] for c in manifest['chunks'][end:p['end']]) == p['measuredSingles'],
                 'invalid prepared partition ' + str(name))
        seen.add(name)
        end = p['end']
        total += p['coincidences']
    _require(seen and end == meta['totalChunks'] and total == meta['coincidences'],
             'incomplete prepared coincidence inventory')
    if info['rate']:
        _require(len(seen)==1 and meta.get('electronicsV347') and
                 meta['electronicsV347']==meta['parts'][0].get('electronicsV347'),
                 'missing global coincidence processor receipt')
    return meta


def _stamp(path):
    stat = path.stat()
    return (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)


def check_sorter():
    node = shutil.which(os.environ.get('MIPHYS_NODE', 'node'))
    if node:
        version = subprocess.run([node, '--version'], capture_output=True, text=True, check=False)
        if not version.returncode and re.match(r'^v(1[89]|[2-9][0-9]|[1-9][0-9]{2,})\.', version.stdout):
            return
    raise ValueError('Load Node.js 18+ to sort singles, or supply prepared coincidences')


def inspect(path, prepared=None, *, published=None, preview=False):
    """Only the in-process Geant4 writer may pass its just-published fingerprint."""
    try:
        return _inspect(Path(path), prepared, published, preview)
    except (KeyError, AttributeError, TypeError, OverflowError) as exc:
        raise ValueError(f'Invalid HM listmode metadata: {exc}') from exc


def _inspect(path, prepared, published, preview):
    """Validate immutable input identity and metadata. Payloads are checked as consumed."""
    stamp = _stamp(path)
    if published is not None:
        _require(tuple(published['stat'])==stamp and re.fullmatch('[0-9a-f]{64}', published['sha256']),
                 'published listmode changed before inspection')
    with zipfile.ZipFile(path) as z:
        m, inv, manifest_hash = _inventory(z)
        info = {}
        for key, name in _MEMBERS.items():
            _require(inv[name]['byteLength'] <= 128 << 20, 'oversized metadata ' + name)
            info[key] = json.loads(_verified(z.read(name), inv[name]))
    doc, export, run, summary = (info[k] for k in _MEMBERS)
    fp = export['experimentFingerprint']
    effects = export.get('geant4Effects') or {}
    _require(fp and fp == m['experimentFingerprint'] == run['experiment_fingerprint'] and
             effects.get('contract') == 'miphys-geant4-effects-v145' == run['reference_contract']
             and effects['historyUnit'] == run['reference_history_unit']
             and any(x['role']=='reference-photon-truth' for x in inv.values()),
             'expected a matching quantitative Geant4 effects export, run and photon truth receipt')
    n = summary['measuredSingles']
    chunks = m['chunks']
    _require(_natural(n) and n == m['counts']['measuredSingles'] and
             m['counts']['eventsRequested'] == run['events_requested'] == summary['eventsRequested']
             and len(chunks) == summary['chunks'] == len({c['path'] for c in chunks}),
             'inconsistent history, singles or chunk inventory')
    v2 = m['version'] == '2.0.0'
    for c in chunks:
        item = inv[c['path']]
        _require(_natural(c['rowCount']) and _natural(c['byteLength']) and
                 math.isfinite(c.get('timestampOffsetPs',0)) and
                 ((v2 and c.get('encoding') == 'gzip-csv-exact-v1' and
                   item['role'] == 'gzip-measured-listmode-chunk' and
                   item['decodedByteLength'] == c['byteLength'] and item['decodedSha256'] == c['sha256'])
                  or (not v2 and item['role'] == 'measured-listmode-chunk' and
                      item['byteLength'] == c['byteLength'] and item['sha256'] == c['sha256'])),
                 'invalid measured chunk ' + c['path'])
    chunk_paths = {v['path'] for v in inv.values()
                   if v['role'] in ('measured-listmode-chunk','gzip-measured-listmode-chunk')}
    _require({c['path'] for c in chunks}==chunk_paths and sum(c['rowCount'] for c in chunks)==n,
             'singles inventory does not balance')
    settings = doc['acquisition']['coincidence']
    band = settings.get('energyWindowKeV',[settings.get('energyLowKeV',425),settings.get('energyHighKeV',650)])
    _require(len(band)==2 and 0<=band[0]<band[1]<=3000 and
             0.05<=settings.get('windowNs',4)<=50 and
             0<=settings.get('minimumDetectorSeparationDeg',settings.get('minSeparationDeg',90))<=180,
             'invalid coincidence energy, timing or angular window')
    _require(settings.get('windowPolicy','first_single_fixed') == 'first_single_fixed' and
             settings.get('multiplePolicy','winner') in ('winner','all','reject'),
             'unsupported coincidence policy')
    dig = export.get('digitizerV347') or {}
    _require(not dig.get('genericThroughput'), 'generic electronics have no matched model')
    rate = dig.get('rate')
    if rate:
        receipt = summary.get('electronicsV347') or {}
        _require(receipt.get('contract') == 'miphys-geant4-digitizer-v347' == dig['contract']
                 and receipt.get('model') == dig and receipt.get('accepted') == n
                 and n + receipt['rejectedDeadTime'] + receipt['rejectedPileup'] == receipt['input']
                 and receipt.get('chronological') is True
                 and all(c.get('chronological') is True and c.get('timestampOffsetPs',0)==0 for c in chunks)
                 and math.isfinite(rate['coincidenceDeadTimeNs']) and rate['coincidenceDeadTimeNs'] >= 0
                 and rate['coincidenceDeadTimeMode'] in ('paralyzable','nonparalyzable'),
                 'expected one globally chronological acquisition with applied electronics')
    if preview:
        sha = _preview_digest(path) if prepared else None
    elif published is None:
        print(f'Verifying listmode ZIP ({stamp[2] / 2**30:.2f} GiB)', flush=True)
        sha = _digest(path)
    else:
        sha = published['sha256']
    info.update(sourceBytes=stamp[2], sha256=sha, sourceStamp=stamp, prepared=None, preparedPath=None,
                manifestSha256=manifest_hash, rate=rate, totalChunks=len(chunks), version=m['version'])
    _require(stamp == _stamp(path), 'source changed during inspection')
    if prepared:
        base = Path(prepared).resolve(strict=True)
        info.update(preparedPath=str(base), prepared=_check_parts(base, info, m))
    else:
        check_sorter()
        _require(all(c['byteLength'] <= _MAX_CHUNK and c['rowCount'] <= 200000
                     and inv[c['path']]['byteLength'] <= _MAX_CHUNK for c in chunks),
                 'large individual chunks require WEBWORLD preparation')
    return info


def _dimensions(geometry):
    """Canonical block, tangential, axial order used by the MPI face operator."""
    s = geometry['segmentation']
    _require(geometry['type']=='ring' and s['mode']=='physical-crystals',
             'expected a physical-crystal ring')
    nb = geometry['ring']['blocks']
    mt, ct, rings, mz, cz = (s[k] for k in ('miniBlocksTangential','crystalsPerMiniTangential',
                                           'axialBlockRings','miniBlocksAxial','crystalsPerMiniAxial'))
    _require(all(_natural(n) and n for n in (nb,mt,ct,rings,mz,cz)), 'invalid crystal hierarchy')
    nt, nz = mt*ct, rings*mz*cz
    _require(nb*nt*nz < 2**32, 'crystal inventory exceeds the operator index width')
    return nb, nt, nz, ct, mz, cz


def _lookup(geometry, detector_path):
    nb, nt, nz, ct, mz, cz = _dimensions(geometry)
    ids = None
    if detector_path is not None:
        import miphys_array_store_v150 as arrays
        with arrays.load(detector_path, allow_pickle=False) as f:
            ids = f['ids']
        _require(len(ids)==nb*nt*nz, 'detector count differs from measurement')
    lookup = {}
    for b in range(nb):
        label = str(b+1).zfill(max(2, len(str(nb))))
        for t in range(nt):
            tm, tc = divmod(t, ct)
            for z in range(nz):
                i = (b*nt+t)*nz+z
                flat = f'{b+1:02d}:{t+1}:{z+1}'
                if ids is not None:
                    _require(str(ids[i])==flat, 'detector order differs at '+flat)
                ring, within = divmod(z, mz*cz)
                zm, zc = divmod(within, cz)
                key = f'{label}:R{ring+1:02d}:MT{tm+1:02d}:MZ{zm+1:02d}:CT{tc+1:02d}:CZ{zc+1:02d}'
                lookup[flat] = lookup[key] = i
    return lookup, nb, nt*nz


def _prepared(work, lookup, stats):
    rows = np.empty(_BATCH, _EVENT)
    used = 0
    for p in work['parts']:
        path = Path(work['preparedPath']) / p['file']
        _require(not path.is_symlink() and path.stat().st_size == p['byteLength'],
                 'invalid prepared part ' + path.name)
        h = hashlib.sha256()
        n = 0
        with path.open('rb', buffering=1 << 20) as f:
            for line in iter(lambda:f.readline(1 << 20), b''):
                _require(len(line) < 1<<20, 'oversized prepared row')
                h.update(line)
                if not line.strip():
                    continue
                row = json.loads(line)
                a, b = row['single_1'], row['single_2']
                _require(all(r.get(k,1)==1 for r in (row,a,b) for k in ('weight','event_weight','history_weight')),
                         'non-unit Geant4 history weight')
                dt = row['dt_ps']
                _require(type(dt) in (float,int) and math.isfinite(dt) and 0<=dt<=work['coincidence'].get('windowNs',4)*1000
                         and dt==float(b['timestamp_ps'])-float(a['timestamp_ps']), 'invalid prepared timing')
                _require(all(r.get('reference_contract')==work['contract'] and
                             r.get('experiment_fingerprint')==work['fingerprint'] and
                             _natural(r.get('backend_event_id')) and r['backend_event_id']<work['events']
                             for r in (a,b)), 'prepared event provenance mismatch')
                i, j = lookup.get(a['detector_element_id']), lookup.get(b['detector_element_id'])
                _require(i is not None and j is not None, 'unknown crystal ID in ' + path.name)
                kind = row.get('classification','unknown')
                _require(kind in work['classes'], 'unknown classification ' + str(kind))
                rows[used] = i, j, dt, work['classes'].index(kind)
                used += 1
                n += 1
                if used == _BATCH:
                    yield rows
                    used = 0
        _require(h.hexdigest()==p['sha256'] and n==p['coincidences'], 'corrupt prepared part '+path.name)
        stats['singles'] += p['measuredSingles']
    if used:
        yield rows[:used]


def _chunk(z, c, expected):
    data = _verified(z.read(c['path']), expected)
    if c.get('encoding') == 'gzip-csv-exact-v1':
        with gzip.GzipFile(fileobj=io.BytesIO(data)) as f:
            return _verified(f.read(c['byteLength']+1), c)
    return data


def _raw(work, lookup, stats):
    """Frame each verified chunk into a persistent sorter. Never extract on disk."""
    def send(control):
        b = json.dumps(control, allow_nan=False, separators=(',',':')).encode()
        proc.stdin.write(struct.pack('<I', len(b)))
        proc.stdin.write(b)

    command = [os.environ.get('MIPHYS_NODE', 'node'),'--v8-pool-size=1',str(_STREAM)]
    with zipfile.ZipFile(work['path']) as z, subprocess.Popen(command, stdin=subprocess.PIPE,
                                                            stdout=subprocess.PIPE) as proc:
        try:
            m, inv, sha = _inventory(z)
            _require(sha==work['manifestSha256'], 'archive changed since inspection')
            send(dict(lookup=lookup, geometry='ring', classes=work['classes'], rate=work['rate'],
                      coincidence=work['coincidence'], events=work['events'],
                      contract=work['contract'], fingerprint=work['fingerprint']))
            chunks = m['chunks']
            for start, end in work['ranges']:
                lo, hi = max(0,start-1), min(len(chunks),end+1)
                for i in range(lo,hi):
                    c = chunks[i]
                    data = _chunk(z, c, inv[c['path']])
                    owned = start<=i<end
                    send(dict(first=i==lo, last=i==hi-1, owned=owned, rows=c['rowCount'],
                              offset=c.get('timestampOffsetPs',0), bytes=len(data)))
                    proc.stdin.write(data)
                    proc.stdin.flush()
                    del data
                    while True:
                        line = proc.stdout.readline()
                        _require(line, 'prompt sorter failed in '+c['path']+' (see Node.js diagnostic)')
                        response = json.loads(line)
                        if 'events' not in response:
                            stats['config'] = response['config']
                            if i==hi-1:
                                stats['rejected'] += response['rejected']
                            break
                        count = response['events']
                        _require(0 < count <= _BATCH, 'invalid coincidence packet')
                        yield np.frombuffer(proc.stdout.read(count*_EVENT.itemsize), _EVENT, count)
                    if owned:
                        stats['singles'] += c['rowCount']
            send(dict(stop=True))
            proc.stdin.flush()
            _require(proc.wait()==0, 'prompt sorter terminated abnormally')
        finally:
            if proc.poll() is None:
                proc.kill()


def _packets(work, detector_path, result):
    lookup, faces, pos = _lookup(work['geometry'], detector_path)
    classes = work['classes']
    allowed = np.array([k in work['included'] for k in classes])
    cut = np.array(work['cut'])
    width = len(cut)+1
    _require((faces*pos)**2*width < 2**63, 'detector and TOF index width exceeded')
    totals = np.zeros(len(classes), np.int64)
    result.update(singles=0, selected=0, sameDetector=0, sameFace=0, rejected=0)
    source = _prepared if work['preparedPath'] else _raw
    buf = np.empty(4*_BATCH, np.int64)
    used = 0
    for rows in source(work, lookup, result):
        totals += np.bincount(rows['category'], minlength=len(classes))
        rows = rows[allowed[rows['category']]]
        ii, jj = rows['i'].astype(np.int64), rows['j'].astype(np.int64)
        i, j = np.minimum(ii,jj), np.maximum(ii,jj)
        a, x = divmod(i,pos)
        b, y = divmod(j,pos)
        result['sameDetector'] += int((i==j).sum())
        result['sameFace'] += int(((a==b) & (i!=j)).sum())
        # Sorter dt is second minus first. The native axis is t_i - t_j for
        # ascending crystal IDs. Exact boundary cases belong to the right bin.
        t = np.searchsorted(cut, np.where(ii<jj,-rows['dt'],rows['dt']),side='right') if cut.size else 0
        codes = (((a*faces+b)*width+t)*pos*pos+x*pos+y)[a!=b]
        result['selected'] += len(codes)
        if used+len(codes)>len(buf):
            yield np.stack(np.unique(buf[:used], return_counts=True))
            used = 0
        buf[used:used+len(codes)] = codes
        used += len(codes)
    if used:
        yield np.stack(np.unique(buf[:used], return_counts=True))
    result['classes'] = totals.tolist()


class _Blocks:
    """Only root retains binned counts, initially sparse per active face/time."""
    def __init__(self, faces, pos, width):
        self.faces, self.pos, self.width = faces, pos, width
        self.sparse = {}
        self.dense = {}
        self.active = set()
        self.total = 0
        self.receipt = {}

    def add(self, packet):
        self.total += int(packet[1].sum())
        plane, cell = divmod(packet[0], self.pos**2)
        breaks = np.flatnonzero(np.diff(plane))+1
        for lo, hi in zip(np.r_[0,breaks], np.r_[breaks,len(plane)]):
            pair, t = divmod(int(plane[lo]), self.width)
            a,b = divmod(pair,self.faces)
            self.active.add((a,b))
            key = (a,b,t)
            ix, values = cell[lo:hi], packet[1,lo:hi]
            if key in self.dense:
                # The sender has coalesced duplicate cells in each packet.
                self.dense[key][ix] += values
                continue
            n, data = self.sparse.get(key,(0,[]))
            if n+len(ix) < self.pos**2//2:
                data.append((ix.copy(),values.copy()))
                self.sparse[key] = n+len(ix), data
            else:
                self.dense[key] = self._take(key)
                self.dense[key][ix] += values

    def _take(self, key):
        if key in self.dense:
            return self.dense.pop(key)
        out = np.zeros(self.pos**2, np.int64)
        for ix, values in self.sparse.pop(key,(0,[]))[1]:
            out[ix] += values
        return out

    def plane(self, a, b, t):
        return self._take((a,b,t)).reshape(self.pos,self.pos)

    def block(self, a, b):
        if self.width == 1:
            return self.plane(a,b,0)
        # Marginal first. Individual timing planes are consumed once below.
        out = np.zeros(self.pos**2, np.int64)
        for t in range(self.width):
            key = (a,b,t)
            if key in self.dense:
                out += self.dense[key]
            for ix, values in self.sparse.get(key,(0,[]))[1]:
                out[ix] += values
        return out.reshape(self.pos,self.pos)

    def keys(self):
        return self.active

    def report(self):
        return self.receipt


def _work(path, metadata, geometry, physics, timing, selection):
    from miphys_mc_absolute_v346 import selected_classes, CLASSES
    from miphys_tof_v106 import edges
    info = metadata
    _require(info['sha256'], 'preview metadata cannot be used for reconstruction')
    _require(tuple(info['sourceStamp'])==_stamp(Path(path)), 'source changed since inspection')
    return dict(path=str(path), preparedPath=info['preparedPath'], manifestSha256=info['manifestSha256'],
                classes=CLASSES, included=selected_classes(selection,physics),
                cut=edges(timing)[1:-1].tolist() if timing else [],
                geometry=geometry, rate=info['rate'], events=info['summary']['eventsRequested'],
                coincidence=info['experiment']['acquisition']['coincidence'],
                fingerprint=info['export']['experimentFingerprint'], contract=info['run']['reference_contract'])


def _finish(blocks, work, metadata, reports):
    by_class = {c:sum(r['classes'][i] for r in reports) for i,c in enumerate(work['classes'])}
    total = sum(by_class.values())
    selected, same, face, singles = (sum(r[k] for r in reports)
                                     for k in ('selected','sameDetector','sameFace','singles'))
    _require(selected==blocks.total and
             selected+same+face==sum(by_class[k] for k in work['included']),
             'selected prompt count mismatch')
    _require(singles==metadata['summary']['measuredSingles'], 'singles count mismatch')
    if metadata['prepared']:
        _require(total==metadata['prepared']['coincidences'],'prepared count mismatch')
        meta = {k:v for k,v in metadata['prepared'].items() if k!='parts'}
    else:
        meta = dict(contract=_PREPARED, sourceSha256=metadata['sha256'],
                    experimentFingerprint=work['fingerprint'], measuredSingles=singles, coincidences=total,
                    totalChunks=metadata['totalChunks'], sorterVersion=_SORTER,
                    sorterConfig=reports[0].get('config',work['coincidence']))
        if work['rate']:
            rejected = sum(r['rejected'] for r in reports)
            meta['electronicsV347'] = dict(contract=metadata['export']['digitizerV347']['contract'],
                model=work['rate'], sourceSinglesAccepted=singles, coincidenceInput=total+rejected,
                coincidenceAccepted=total, coincidenceRejected=rejected)
    blocks.receipt = dict(prepared=meta, events=total, selected=selected, byClass=by_class,
                          sameDetector=same, sameFace=face, includedClasses=work['included'],
                          readers=len(reports), source='prepared' if metadata['prepared'] else 'singles')
    return blocks


def histogram(w, path, metadata, geometry, detector_path, physics, timing, selection='matched', *, nodes=1):
    """Merge bounded, coalesced int64 counts. Only rank 0 needs the inputs.

    Read each independent preparation partition once, with one neighbor of
    context either side for unsorted inputs. Global electronics retain one
    process and a continuous dead-time gate. Never write sorted intermediates.
    """
    from ram_scanner import share
    work = None
    if not w.rank:
        work = _work(path,metadata,geometry,physics,timing,selection)
        prepared = metadata['prepared']
        n = metadata['totalChunks']
        count = len(prepared['parts']) if prepared else (
            1 if metadata['rate'] else max(1,(n+_GROUP-1)//_GROUP))
        # Root services incoming streams when multiple readers are active.
        readers = min(max(1,w.size-1),count)
        faces, nt, nz, *_ = _dimensions(geometry)
        if readers>1 and detector_path is not None:
            # Validate the shared order only once, on the coordinator.
            _lookup(geometry,detector_path)
        blocks = _Blocks(faces,nt*nz,len(work['cut'])+1)
    readers = share(w,readers if not w.rank else None)
    def complete(value=None):
        # No other traffic can use the shared Wire tag until the final
        # reader is drained, including ranks with an empty partition.
        if w.size > 1 and w.lib.stage_barrier():
            raise RuntimeError('HM coincidence reader barrier failed')
        return value

    from .layout import node_order
    owners = node_order(w.size, nodes, readers, offset=int(readers > 1))
    if not w.rank:
        print(f"HM sorting | groups {count} | readers {readers} | "
              f"{'prepared coincidences' if prepared else 'measured singles'}", flush=True)
    if w.rank and w.rank not in owners:
        return complete()
    if not w.rank:
        for i in range(readers):
            if prepared:
                work['parts'] = prepared['parts'][i::readers]
            else:
                work['ranges'] = [(0,n)] if metadata['rate'] else [
                    (j*_GROUP,min(n,(j+1)*_GROUP)) for j in range(i,count,readers)]
            if readers>1:
                w.tell(json.dumps(work,allow_nan=False).encode(),owners[i])
    else:
        work = json.loads(w.hear(0).tobytes())
    reports = []
    if readers==1 or w.rank:
        stats = {}
        for packet in _packets(work,detector_path if not w.rank else None,stats):
            if w.rank:
                w.tell(packet,0)
            else:
                blocks.add(packet)
        if w.rank:
            w.tell(b'\0',0)
            w.tell(json.dumps(stats,allow_nan=False).encode(),0)
            return complete()
        reports.append(stats)
    else:
        active = set(owners)
        while active:
            peer = w.lib.ready_worker()
            _require(peer in active, 'unexpected MPI reader')
            data = w.hear(peer)
            if len(data)==1:
                active.remove(peer)
                reports.append(json.loads(w.hear(peer).tobytes()))
                if not active or len(reports) % max(1, readers // 10) == 0:
                    print(f'HM sorting | {len(reports)}/{readers} readers complete', flush=True)
            else:
                blocks.add(data.view(np.int64).reshape(2,-1))
    return complete(_finish(blocks,work,metadata,reports))
