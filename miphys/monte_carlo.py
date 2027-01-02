"""Geant4 measurement adapter to the existing acquisition seal and AB6 solver."""
from pathlib import Path
from time import perf_counter
import hashlib
import json
import math
from zipfile import BadZipFile

import numpy as np

from . import hm_events, hm_physics
from miphys_mc_absolute_v346 import history_exposure, selected_classes
from matched_readout import block_name
from plan import atomic, digest

CONTRACT = 'miphys-hm-geant4-v1'


def _inspect(path, prepared, preview):
    try:
        return hm_events.inspect(path, prepared, preview=preview)
    except BadZipFile as exc:
        raise ValueError('Expected a complete MIPHYS measured listmode ZIP') from exc


def _stamp(data):
    doc = json.dumps(data, sort_keys=True, allow_nan=False, separators=(',', ':'))
    return hashlib.sha256(doc.encode()).hexdigest()


def plan(args, q):
    """Validate the two independent definitions before any output or transport."""
    model = q['countStatisticsModel']
    if args.hd_poisson:
        print('HM uses event counts directly. The HD Poisson option is recorded and no additional noise is drawn.', flush=True)
    proof = dict(contract=CONTRACT, hdPoissonRequested=args.hd_poisson, operation='import' if args.listmode else 'transport',
                 selection='matched', classes=selected_classes('matched', q['acquisitionPhysics']))
    load = bool(q.get('rateEffectsModel',{}).get('settings',{}).get('coincidenceDeadTimeNs'))
    if load and not q['acquisitionPhysics']['randoms']:
        raise ValueError('Global #9 coincidence dead time requires #8 to include random events in the processor load')
    if args.listmode:
        path = args.listmode.resolve(strict=True)
        meta = _inspect(path, args.prepared, args.check)
        proof.update(listmodeSha256=meta['sha256'], sourceBytes=meta['sourceBytes'])
        if meta['prepared'] is not None:
            proof.update(preparedSha256=_stamp(meta['prepared']))
        cfg = dict(path=str(path))
    else:
        from . import geant4
        hm_events.check_sorter()
        root = args.geant4_project.resolve(strict=True)
        exe = args.geant4_executable
        if exe is None and not args.check:
            raise ValueError('Geant4 transport requires a compiled executable')
        if exe is not None:
            exe = exe.resolve(strict=True)
        meta = geant4.inspect(root, exe, args.nodes * args.ranks_per_node)
        meta.update(nodes=args.nodes, ranksPerNode=args.ranks_per_node,
                    transportNodes=min(meta['transportRanks'], args.nodes),
                    maxTransportPerNode=math.ceil(meta['transportRanks']/args.nodes))
        proof.update({k: meta[k] for k in ('packageSha256','executableSha256','shards','transportRanks',
                                              'transportNodes','maxTransportPerNode')})
        if exe is None:
            print('Geant4 source preflight only. The executable will be checked when supplied.', flush=True)
        print('Memory estimate covers Engine processing. Allow additional space for Geant4 and node-local raw hits.', flush=True)
        cfg = dict(package=str(root), executable=str(exe), path=str(args.output.resolve()/'listmode.zip'))
        print(f"Geant4 | {meta['shards']} exported shards | {meta['transportRanks']} transport ranks "
              f"| active nodes {meta['transportNodes']} | up to {meta['maxTransportPerNode']} per node | "
              f"{meta['ranks']} Engine ranks", flush=True)
    exp, export = meta['experiment'], meta['export']
    hm_physics.validate_definition(q, exp, export)
    print('HM geometry and activity checks passed. Confirm source placement and materials across the two exports.',
          flush=True)
    proof.update(experimentFingerprint=export['experimentFingerprint'], exportSha256=_stamp(export),
                 experimentSha256=_stamp(exp), histories=export['acquisition']['executionEvents'],
                 historyUnit=export['geant4Effects']['historyUnit'])
    if args.listmode:
        history_exposure(model, export, meta['run'], meta['summary'], exp)
    q['monteCarlo'] = proof
    print('HM', proof['operation'], '|', proof['histories'], proof['historyUnit'],
          'histories | selected', ', '.join(proof['classes']), flush=True)
    # Keep full provenance on the coordinator. Only the job specification
    # travels with the scanner setup and per-rank reconstruction plans.
    return dict(cfg, projectLoad=load, nodes=args.nodes, _coordinator=meta)


def start(w, cfg, meta, acq):
    if 'package' in cfg:
        from . import geant4
        path = geant4.run(w, Path(cfg['package']), Path(cfg['executable']), acq, meta)
        if not w.rank:
            meta = hm_events.inspect(path, published=meta.get('published'))
    return meta


def collect(w, cfg, st):
    q = st['q']
    proof = q['monteCarlo']
    meta = cfg.pop('_coordinator', None)
    detector = None
    if not w.rank:
        if (_stamp(meta['experiment']) != proof['experimentSha256'] or _stamp(meta['export']) != proof['exportSha256']
                or ('listmodeSha256' in proof and meta['sha256'] != proof['listmodeSha256'])
                or (meta['prepared'] is not None and _stamp(meta['prepared']) != proof.get('preparedSha256'))):
            raise ValueError('HM input differs from the reviewed experiment')
        detector = Path(q['cache'])/'detectors.npz'
        if not detector.is_file():
            if not q.get('ramPlan'):
                raise ValueError('Missing stored crystal index')
            detector = None
    hist = hm_events.histogram(w, Path(cfg['path']), meta, q['experiment']['scanner']['geometry'],
                               detector, q['acquisitionPhysics'], q.get('tofModel'), selection='matched',
                               nodes=cfg['nodes'])
    if not w.rank:
        report = hist.report()
        cal = hm_physics.calibration(q, meta, report['prepared'])
        if not report['selected'] or report['includedClasses'] != cal['includedClasses']:
            raise ValueError('Empty or inconsistent HM event selection')
        info = dict(listmodeSha256=meta['sha256'], sourceBytes=meta['sourceBytes'], version=meta['version'],
                    experimentFingerprint=proof['experimentFingerprint'], calibration=cal, selection=report,
                    geant4Effects=meta['export']['geant4Effects'], operation=proof['operation'])
        return hist, info


def _corrections(st, scanner, receipt, folder, blocks, info, handoff):
    """Estimate additive terms and survival for the solver. Never resample detector counts."""
    stats = {}
    scatter = rates = None
    if 'scatter' in receipt:
        from scatter_background import SavedScatter
        scatter = SavedScatter(st, scanner)
    if 'rateEffects' in receipt:
        from rate_survival import Tables, prepare
        record = prepare(st, folder, blocks, scatter)
        stats['rateEffects'] = record
        rates = Tables(st, folder, record, primary=True, random='randoms' in receipt, acquiring=True)
    blocks.clear()
    if scatter is not None:
        scatter.apply_survival(rates)
        stats['scatter'] = dict(before=scatter.before, after=scatter.after)
        if handoff is not None:
            handoff['scatter'] = scatter
    if 'randoms' in receipt:
        from random_background import SavedRandoms
        background = SavedRandoms(st, scanner)
        cal = info['calibration']
        factor = cal['nativeIntegratedToStationaryRandomFactor']
        if handoff is not None:
            handoff.update(background={}, use_randoms=True)
        total = 0.
        for key, values in background.blocks():
            if rates is not None:
                values = values * rates.random_block(key)
            values = values * factor
            total += float(values.sum())
            if handoff is not None:
                values.flags.writeable = False
                handoff['background'][key] = values
        info['expectedRandomCounts'] = total * cal['exposureSeconds']
    return stats


def publish(args, st, scanner, receipt, measured, blocks, start_time):
    """Write packed integer observations once. Transfer ownership to the next stage in RAM."""
    from miphys_array_store_v150 import Writer, INDEX
    from tof import stack_path
    hist, info = measured
    folder, handoff = args.out, getattr(args, 'handoff', None)
    if handoff is not None:
        handoff['counts'] = {}
    stats = _corrections(st, scanner, receipt, folder, blocks, info, handoff)
    dim = receipt['dimensions']
    nf, pos = dim['faces'], dim['tangential'] * dim['axial']
    width = receipt['timing']['model']['settings']['binCount'] + 2 if 'timing' in receipt else 0
    signal = positive = time_positive = 0
    entries = []
    writer = Writer(folder, pack_bytes=32*2**20)
    timing = None
    try:
        if width:
            timing = Writer(folder/'timing', pack_bytes=32*2**20)
        for a in range(nf):
            for b in range(a+1, nf):
                y = np.ascontiguousarray(hist.block(a,b))
                if y.dtype != np.dtype('<i8') or y.shape != (pos,pos) or np.any(y < 0):
                    raise ValueError('Invalid HM detector counts')
                name = block_name(a,b)
                entry = dict(faces=[a,b], file=name, dataSha256=hashlib.sha256(y).hexdigest())
                writer.save(name, y)
                if width:
                    stack = np.empty((width,pos,pos), dtype='<i8')
                    for t in range(width):
                        stack[t] = hist.plane(a,b,t)
                    if np.any(stack < 0) or not np.array_equal(stack.sum(axis=0), y):
                        raise ValueError('HM TOF counts differ from prompt marginal')
                    time_positive += int(np.count_nonzero(stack))
                    timing.save(stack_path(folder, (a,b)).name, stack)
                    entry['tofSha256'] = hashlib.sha256(stack).hexdigest()
                    del stack
                signal += int(y.sum())
                positive += int(np.count_nonzero(y))
                entries.append(entry)
                if handoff is not None:
                    handoff['counts'][a,b] = y
        if signal != info['selection']['selected']:
            raise ValueError('HM event total differs from packed detector counts')
        writer.close()
        if timing:
            timing.close()
    except BaseException:
        for output in (writer, timing):
            if output is not None:
                output.abort()
        raise
    if width:
        stats.update(timingIndexSha256=digest(folder/'timing'/INDEX),
                     timing=dict(bins=width, positiveTimingBins=time_positive,
                                 detectorPairsChecked=len(entries)*pos**2, maxMeasuredPairError=0))
    cal = info['calibration']
    duration = (cal['timedDurationSeconds'] if cal['timedClockVerified'] else
                cal['equivalentDecayIntegratedDurationSeconds'])
    counts = dict(measuredCounts=signal, poisson=False, seed=None, sampler='Geant4 unit histories',
                  exposureSeconds=cal['exposureSeconds'], durationSeconds=duration,
                  isotope=cal['isotope'], units='coincidence counts')
    doc = dict(identity=receipt, contract=receipt['contract'], complete=True, monteCarlo=info,
               physicalCounts=counts, blocks=entries, arrayIndexSha256=digest(folder/INDEX),
               positiveBins=positive, measuredSignal=signal, seconds=perf_counter()-start_time,
               attenuation=bool(st['attenuation']), **stats)
    validate_readout(doc)
    atomic(folder/'blocks.json', doc)
    if handoff is not None:
        handoff['generated_sha'] = digest(folder/'blocks.json')
    print(f"HM measurement | {signal:,} coincidences | {positive:,} bins | {counts['exposureSeconds']:.9g} s exposure",
          flush=True)


def validate_readout(doc):
    """Check history normalization against the frozen source, without reopening the ZIP."""
    identity = doc['identity']
    proof, model = identity['monteCarlo'], identity['countStatisticsModel']
    info, counts = doc['monteCarlo'], doc['physicalCounts']
    cal, report = info['calibration'], info['selection']
    unit, n = cal['historyUnit'], cal['simulatedHistories']
    yield_ = model['nuclearData']['positronYield']
    exposure = n * (yield_ if unit == 'parent radioactive decay' else 1.) / model['source']['fullSourceActivityBq']
    if (proof['contract'] != CONTRACT or proof['experimentFingerprint'] != info['experimentFingerprint']
            or proof.get('listmodeSha256', info['listmodeSha256']) != info['listmodeSha256']
            or proof['histories'] != n or proof['historyUnit'] != unit or proof['classes'] != report['includedClasses']
            or counts['poisson'] is not False or counts['seed'] is not None or counts['units'] != 'coincidence counts'
            or counts['durationSeconds'] != (cal['timedDurationSeconds'] if cal['timedClockVerified'] else
                                             cal['equivalentDecayIntegratedDurationSeconds'])
            or counts['isotope'] != model['isotope'] or counts['exposureSeconds'] != cal['exposureSeconds']
            or not math.isclose(exposure, cal['exposureSeconds'], rel_tol=1e-12)
            or not counts['measuredCounts'] == doc['measuredSignal'] == report['selected'] > 0):
        raise ValueError('HM measurement provenance, exposure or counts differ from the acquisition')
    if 'rateEffects' in identity and not 0 <= doc['rateEffects']['minimumCoincidenceLive'] <= 1:
        raise ValueError('Invalid HM survival probability')
    if 'randoms' in identity and not 0 <= info['expectedRandomCounts'] < math.inf:
        raise ValueError('Invalid HM randoms expectation')
