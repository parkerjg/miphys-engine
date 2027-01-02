"""AB6 placement, resource estimates and bounded rank groups for file-based HD.

The scanner recipe is independent of the host and allocation. Its temporary
pair count is replaced in MPI before any measurement or reconstruction.
"""
from bisect import bisect_right
import hashlib
import json
import math
from pathlib import Path

from . import _local_modules

_local_modules()

import geometric_detector
import miphys_otf_pairs as pairs
from ram_scanner import groups

_MIB = 2**20
_GIB = 2**30
_INT_MAX = 2**31 - 1


def node_order(size, nodes, count, offset=0):
    """Place independent work across hosts before filling the next local rank.

    The launcher verifies consecutive ranks on each host. Slot zero is the
    coordinator. Readers can reserve it by passing offset=1.
    """
    if nodes < 1 or size % nodes or not 0 <= offset <= offset + count <= size:
        raise ValueError('Invalid rank placement')
    per = size // nodes
    return tuple((i % nodes) * per + i // nodes for i in range(offset, offset + count))


def _digest(obj):
    data = json.dumps(obj, sort_keys=True, separators=(',', ':'), allow_nan=False)
    return hashlib.sha256(data.encode()).hexdigest()


def onfly(scene, configuration, model=None):
    """Return the MPI recipe, frozen descriptor and provisional scanner plan."""
    dim = geometric_detector.dimensions(dict(experiment=scene))
    detector = pairs.siddon.scanner(scene)
    cfg = pairs._configuration(detector, configuration)
    n = len(detector['centers'])
    if n != math.prod(dim.values()):
        raise ValueError('Detector coordinates and scanner segmentation disagree')
    # A planning estimate only. The allocation counts the admitted rows.
    rows = n * (n - 1) // 2 if n < 5000 else n * n // 6
    response = model['sha256'] if model is not None else None
    stamp = _digest([pairs.CONTRACT, scene, cfg, response])
    estimate = dict(contract=pairs.CONTRACT, planningOnly=True, configuration=cfg,
                    stamp=stamp, detectorCount=n, pairs=rows, entries=0)
    key = _digest(estimate)
    descriptor = dict(version=286, baseProjectorId=stamp[:32], onFlyPairs=True,
                      mpiRecipe=key, geometryManifestSha256=key)
    if model is not None:
        descriptor.update(modelSha256=response, responseJobId=stamp[:32])
    scanner = dict(geometry=None, compact=None, geometryManifestSha256=key,
                   responseManifestSha256=None, detectorModels={},
                   detectorOperator='geometric' if model is None else 'directional',
                   dimensions=dim, incidentPairs=rows, parts=[], configuration=cfg)
    return dict(scene=scene, estimate=estimate), descriptor, scanner


def _preview(n, rows, step):
    # Triangular first-endpoint distribution before FOV and acceptance cuts.
    last = 0
    for start in range(0, n - 1, step):
        stop = min(n - 1, start + step)
        high = int(rows * (1 - ((n - 1 - stop) / (n - 1))**2) + 0.5)
        if high > last:
            yield dict(start=start, end=stop, pairs=high-last, entries=0)
            last = high


class _Inventory:
    """Row-to-detector and row-to-voxel-entry bounds from one manifest."""
    def __init__(self, chunks, n, rows, voxels, saved):
        self.ends, self.starts, self.stops = [], [], []
        self.entry_ends, self.prefix = [], [0]
        self.voxels = voxels
        count = entries = 0
        for chunk in chunks:
            size, nx = chunk['pairs'], chunk['entries']
            start, stop = chunk['start'], chunk['end']
            if (any(type(x) is not int for x in (size, nx, start, stop)) or
                    min(size, nx) < 0 or not 0 <= start < stop <= n or
                    (size == 0 and nx) or (saved and nx < size)):
                raise ValueError('Invalid detector or entry bounds in scanner inventory')
            if not size:
                continue
            check = chunk.get('step1Verification', {})
            if saved and 'planningEntryOffsets' in check:
                stride = check['planningEntryStride']
                offsets = check['planningEntryOffsets']
                if (type(stride) is not int or stride < 1 or not isinstance(offsets, list)
                        or len(offsets) != (size-1)//stride):
                    raise ValueError('Invalid stored scanner entry stride')
                prev = 0
                for i, offset in enumerate(offsets, 1):
                    if type(offset) is not int or not prev < offset < nx:
                        raise ValueError('Invalid stored scanner entry prefix')
                    self.entry_ends.append(count + stride*i)
                    self.prefix.append(entries + offset)
                    prev = offset
            count += size
            entries += nx
            self.starts.append(start)
            self.stops.append(stop)
            self.ends.append(count)
            self.entry_ends.append(count)
            self.prefix.append(entries)
        if count != rows:
            raise ValueError('Scanner inventory does not cover the requested pairs')

    def span(self, a, b):
        return self.starts[bisect_right(self.ends, a)], self.stops[bisect_right(self.ends, b-1)]

    def working(self, a, b, direct):
        # A partial interval cannot consume more than its enclosing entry
        # prefixes, or more than one merged coefficient per voxel and row.
        lo = bisect_right(self.entry_ends, a)
        hi = bisect_right(self.entry_ends, b-1)
        nx = min(self.prefix[hi+1]-self.prefix[lo], (b-a)*self.voxels)
        count = bisect_right(self.ends, b-1) - bisect_right(self.ends, a) + 1
        return 12*nx + (128 if direct else 1410)*(b-a) + 256*count


def _widths(faces, pos, delta, first, stop):
    # One enclosing rectangle per face, including wraparound of the 9x9 stencil.
    n = faces * pos
    for face in range(faces):
        begin, end = face * pos, (face+1) * pos
        lo, hi = end, begin
        for wrap in (-n, 0, n):
            a, b = max(begin, first-delta+wrap), min(end, stop+delta+wrap)
            if a < b:
                lo, hi = min(lo, a), max(hi, b)
        if hi > lo:
            yield face, hi-lo


def _routes(inv, bounds, faces, pos, delta):
    """Project rank intervals into per-subset detector tile bounds."""
    for a, b in zip(bounds, bounds[1:]):
        first, stop = inv.span(a, b)
        cells = [0]*8
        cols = list(_widths(faces, pos, delta, first+1, faces*pos))
        for f, x in _widths(faces, pos, delta, first, stop):
            for g, y in cols:
                if f != g:
                    cells[((f+g)//2) % 8] += x*y
        yield sum(cells), max(cells), b-a


def _bounds(inv, rows, ranks, saved):
    # On-the-fly uses the generator's exact integer partition. On disk each
    # unsplit chunk can be validated while loading its original bytes.
    equal = [rows*i//ranks for i in range(ranks+1)]
    if not saved or len(inv.ends) < ranks:
        return equal
    chosen, prev = [0], -1
    for i, goal in enumerate(equal[1:-1], 1):
        after = bisect_right(inv.ends, goal)
        closest = min((after-1, after), key=lambda j: abs(inv.ends[j]-goal)) if after else 0
        prev = min(max(prev+1, closest), len(inv.ends)-1-(ranks-i))
        chosen.append(inv.ends[prev])
    chosen.append(rows)
    # Do not assign an exceptionally coarse chunk to a single overloaded rank.
    if max(b-a for a, b in zip(chosen, chosen[1:])) > 2*math.ceil(rows/ranks):
        return equal
    return chosen


def _stream(inv, a, b, direct, allowance, detectors, faces):
    """Maximal consecutive groups, re-budgeting metadata after the first pass."""
    retained = (40 if direct else 1400)*(b-a)
    for keep in ([True, False] if retained <= allowance//2 else [False]):
        row = (40 if direct else 1400) if keep else 0
        resident = row*(b-a)
        per_group = 4096 + (4*(detectors+1) + 16*faces**2 if keep else 0)
        expected = 1
        while True:
            budget = allowance-resident-expected*per_group
            start, count, peak = a, 0, 0
            runs = [a]
            while start < b:
                lo, hi = start, min(b, start+_INT_MAX)
                while lo < hi:
                    mid = (lo+hi+1)//2
                    if inv.working(start, mid, direct)-row*(mid-start) <= budget:
                        lo = mid
                    else:
                        hi = mid-1
                edge = bisect_right(inv.ends, lo)
                if lo < b and edge and inv.ends[edge-1] > start:
                    lo = inv.ends[edge-1]
                width = lo-start
                if not width:
                    break
                peak = max(peak, inv.working(start, lo, direct)-row*width)
                # Reuse equal-width cuts inside one planning interval.
                end = min(b, inv.entry_ends[bisect_right(inv.entry_ends, start)])
                repeats = max(1, (end-start-1)//width)
                count += repeats
                if count*per_group > allowance-resident:
                    break
                if len(runs) > 1 and runs[-2] == width:
                    runs[-1] += repeats
                else:
                    runs.extend([width, repeats])
                start += width*repeats
            if start != b:
                break
            if count <= expected:
                return dict(cutRuns=runs, retainEndpoints=keep), resident+count*per_group+peak
            expected = count
    raise ValueError('Conventional projection cannot fit one group per rank. '
                     'Increase memory per node or reduce ranks per node.')


def _lookup(scanner, direct):
    if direct:
        return 0
    if not scanner.get('compact'):
        # The MPI coordinator enforces this cap at materialization.
        return 32*_MIB
    manifest = json.loads((Path(scanner['compact'])/'manifest.json').read_bytes())
    sizes = [v.get('bytes', v.get('byteLength')) for v in manifest['files'].values()]
    if not sizes or any(type(n) is not int or n < 0 for n in sizes):
        raise ValueError('Invalid compact response inventory')
    return sum(sizes)


def execution(scanner, nodes, ranks_per_node, memory_gib, *, acquire, stages=1, monte_carlo=False,
              manifest=None, mode='onfly', randoms=False, corrections=None, physics=None, histories=0):
    """Make a common layout for sequential stages. Add per-stage paths at staging."""
    if mode not in ('onfly', 'conventional', 'ultrafast'):
        raise ValueError('Unknown projection strategy')
    saved = mode != 'onfly'
    provisional = manifest is None
    if provisional and (saved or not acquire):
        raise ValueError('The resolved scanner inventory is required for this operation')
    if any(type(v) is not int or v < 1 for v in (nodes, ranks_per_node, memory_gib, stages)):
        raise ValueError('Use positive integer nodes, ranks per node, memory GiB and stage count')
    ranks = nodes*ranks_per_node
    rows = scanner['incidentPairs']
    if type(rows) is not int or ranks > min(rows, 131072):
        raise ValueError('MPI rank count exceeds the pair count or the 131072-rank limit')
    limit = memory_gib*_GIB*24//25
    dim = scanner['dimensions']
    faces, nz = dim['faces'], dim['axial']
    pos = nz*dim['tangential']
    n = faces*pos
    direct = scanner.get('detectorOperator') == 'geometric'
    cfg = scanner['configuration'] if provisional else manifest['configuration']
    grid = cfg['grid']
    nv = math.prod(grid)
    if len(grid) != 3 or any(type(v) is not int or v < 1 for v in grid) or nv >= 2**32:
        raise ValueError('Invalid native grid for MPI planning')
    if provisional:
        chunks = _preview(n, rows, cfg['detectorsPerChunk'])
    else:
        if manifest['detectorCount'] != n or manifest['pairs'] != rows:
            raise ValueError('Resolved scanner and detector inventory disagree')
        chunks = manifest['chunks']
    inv = _Inventory(chunks, n, rows, nv, saved)
    if saved and inv.prefix[-1] != manifest['entries']:
        raise ValueError('Unexpected number of V2 coefficients')
    lookup = _lookup(scanner, direct)
    bounds = _bounds(inv, rows, ranks, saved)
    routes = list(_routes(inv, bounds, faces, pos, 0 if direct else 4*nz+4))
    angular = 0
    if saved and scanner.get('angularWeights'):
        from .source_models import angular_overhead
        angular = angular_overhead(scanner, manifest, ranks_per_node, bounds)
    faces_by_subset = [0]*8
    for f in range(faces):
        for g in range(f+1, faces):
            faces_by_subset[((f+g)//2) % 8] += 1
    blocks = sum(faces_by_subset)
    wire = 8*(sum(route[1] for route in routes[1:]) + max(route[1] for route in routes))
    shared = (9*blocks + 8*(max(faces_by_subset)+2))*pos**2 + 8*nv*(ranks-1)
    if corrections is None:
        corrections = [dict(randoms=randoms, empiricalDetector=False)] * (stages-int(acquire))
    if len(corrections) != stages-int(acquire):
        raise ValueError('Provide one correction set per reconstruction')
    recipes = ([dict(randoms=randoms, empiricalDetector=not direct)] if acquire else []) + list(corrections)
    if acquire and physics is not None:
        recipes[0] = physics
    physics = physics or {}
    width = (scanner['timing']['model']['settings']['binCount']+2) if physics.get('tof') else 0
    costs, usages = [], []
    for i, flags in enumerate(recipes):
        generate = bool(acquire and i == 0)
        extra = shared
        if monte_carlo:
            if generate:
                # Reserve a second marginal during compaction, sparse/dense
                # timing counts and the coordinator's streaming sorter.
                extra += (8 + 8*width)*blocks*pos**2 + 512*_MIB
            elif direct or flags.get('empiricalDetector'):
                extra += max(1, width if flags.get('tof') else 1)*blocks*((pos**2+7)//8+512)
        if physics.get('scatter'):
            extra += (192*histories if histories else 16*blocks*pos**2) + 512*_MIB
        if physics.get('rateEffects'):
            extra += 8*blocks*pos**2 + 256*_MIB
        if physics.get('detectorPsf'):
            extra += 9*blocks*pos**2
        if physics.get('positronRange') or physics.get('nonCollinearity'):
            extra += 128*nv
        timed = width if flags.get('tof') else 0
        if timed:
            # Acquisition publishes a face pair at a time. Reconstruction
            # holds observations in RAM and shares exchange buffers across bins.
            extra += timed*pos**2*24
            if not generate:
                # Routes share a global activity mask across MPI peers.
                extra += timed*(10*blocks*pos**2 + 16*histories)
        if randoms:
            extra += (8 if flags.get('randoms') else 1)*blocks*pos**2 + 32*pos**2 + 256*_MIB
        if not direct and not flags.get('empiricalDetector'):
            extra += blocks*((pos**2+7)//8+512) + 16*pos**2
        costs.append(dict(extra=extra, timed=timed, lookup=lookup, limit=limit, generate=generate))
        usage = [angular]*nodes
        usage[0] += extra + wire
        for rank, (total, largest, size) in enumerate(routes):
            fixed = 8*nv*(13 if rank else 23) + largest*24 + total + size
            if generate:
                fixed = max(fixed, 24*nv + 16*total + 32*pos**2)
            fixed += timed*((8*total if generate else total+8*largest)+8*size)
            fixed += 384*_MIB + lookup + (0 if direct else n*324)
            if mode == 'onfly':
                fixed += 1400*size + 192*_MIB
            elif mode == 'ultrafast':
                fixed += 8*size
            usage[rank//ranks_per_node] += fixed
        usages.append(usage)
    if mode == 'onfly':
        assignments = list(groups(rows, ranks))
    else:
        assignments = []
        for r, (a, b) in enumerate(zip(bounds, bounds[1:])):
            node = r//ranks_per_node
            if mode == 'ultrafast':
                if b-a > _INT_MAX:
                    raise ValueError('UltraFast rank interval exceeds the native row limit')
                assignment = dict(cuts=[a, b], retainEndpoints=True)
                work = inv.working(a, b, direct)
            else:
                remaining = ranks_per_node - r%ranks_per_node
                available = (limit - max(u[node] for u in usages))//remaining
                assignment, work = _stream(inv, a, b, direct, available, n, faces)
            assignments.append(assignment)
            for usage in usages:
                usage[node] += work
    peaks = [max(usage) for usage in usages]
    peak = max(peaks)
    if peak > limit:
        raise ValueError(f'{mode} stage {peaks.index(peak)+1} needs an estimated '
                         f'{peak/_GIB:.2f} GiB/node, exceeding {limit/_GIB:.2f} GiB usable. '
                         'Increase memory per node or reduce ranks per node.')
    memory = dict(peakGiB=peak/_GIB, usableGiB=limit/_GIB, peakBytes=peak,
                  budgetBytes=limit, planningOnly=provisional, stagePeakBytes=peaks)
    plan = dict(mode=mode, nodes=nodes, ranksPerNode=ranks_per_node, threadsPerRank=1,
                ranks=assignments, incidentPairs=rows, memory=memory)
    if mode == 'onfly':
        plan.update(mpiCosts=costs, mpiPairLimit=rows+(limit-peak)*nodes//2048)
    return plan
