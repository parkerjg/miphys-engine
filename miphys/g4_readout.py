"""MIPHYS single-event digitization of externally generated Geant4 hits.

Adapted from MIPHYS v2.9.2's measured-listmode reducer. Geant4 provides
particle transport. The Engine owns detector readout and source clocks.
Shards have no shared raw scratch or independently sorted coincidences.
"""
from __future__ import annotations

import csv
import hashlib
import gzip
import io
import json
import math
import zipfile
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Tuple

KIND = 'miphys-measured-listmode'
VERSION = '1.0.0'
DIGITIZER_ID = 'miphys-geant4-shower-localized-digitizer-v1'
DIGITIZER_VERSION = '1.5.0'
BROWSER_PHYSICS_CONTRACT = 'browser-physics-v1'
BROWSER_PHYSICS_VERSION = '1.0.0'
SCANNER_MODEL_CONTRACT = 'miphys-scanner-model-v2'
SCANNER_MODEL_VERSION = '2.0.0'
SOURCE_DOMAIN = 0x534F5552
DIGITIZER_DOMAIN = 0x4734494D
from .g4_truth import parse_hit as reference_parse, aggregate as reference_aggregate, ROW_FIELDS as REFERENCE_FIELDS, copy_stream as reference_copy, receipt as reference_receipt
from .g4_electronics import crystal_map, channel_uniform
from .g4_clock import Clock

REQUIRED_HIT_COLUMNS = [
    'event_id','track_id','parent_id','copy_no','particle','process','time_ns','edep_keV','x_mm','y_mm','z_mm'
]
STATIC_FIELDS = [
    'acquisition_id','config_hash','experiment_id','experiment_fingerprint','simulation_backend','geant4_version','pssource_version',
    'digitizer_contract','digitizer_version','browser_physics_contract','browser_physics_version',
    'readout_aggregation','readout_group_id','readout_crystal_count','readout_winner_energy_keV',
    'scanner_model_contract','scanner_model_version','scanner_preset','segmentation_mode','total_crystals',
    'geometry','ring_blocks','ring_tangential_fill_factor','head_width_cm','axial_length_cm','material','depth_cm','face_to_face_cm',
    'source_model','attenuation_model','attenuation_mu_511_cm_inv','pair_direction_mode','position_sampling',
    'elements_per_block_tangential','elements_per_block_axial','source_activity_bq','experiment','response_mode',
    'detector_response_contract','detector_response_version','detector_response_architecture','localization_mode','doi_bins','doi_fwhm_mm',
    'gain_variation_fwhm_pct','photosensor_technology','photosensor_model','photosensor_pde','photosensor_dark_count_mean_pe',
    'photosensor_channel_threshold_pe','photosensor_ordering','photosensor_forward_model','photosensor_validation_status',
    'timing_mode','timing_fwhm_ps','energy_resolution_pct','position_fwhm_mm','threshold_keV'
]
ROW_FIELDS = STATIC_FIELDS + [
    'single_id','timestamp_ps','backend_event_id','detector_id','detector_element_id','element_tangential','element_axial',
    'x_mm','y_mm','z_mm','energy_deposit_keV',
    'truth_x_mm','truth_y_mm','truth_z_mm','truth_timestamp_ps','truth_energy_deposit_keV','truth_endpoint_kind',
    'raw_energy_deposit_keV','raw_step_count','raw_deposition_clusters','raw_track_count','raw_root_photon_ids','raw_processes','raw_particles'
]+REFERENCE_FIELDS


def now_iso() -> str:
    return datetime.now(timezone.utc).replace(microsecond=0).isoformat().replace('+00:00','Z')


def fail(msg: str) -> None:
    raise RuntimeError(msg)


def finite(v, default=0.0):
    try:
        n = float(v)
    except Exception:
        return default
    return n if math.isfinite(n) else default


def int_clamp(v, default: int, lo: int, hi: int) -> int:
    try:
        n = int(v)
    except Exception:
        return default
    return max(lo, min(hi, n))


def mix_seed(base: int, index: int) -> int:
    x = ((base & 0xFFFFFFFF) ^ ((index & 0xFFFFFFFF) * 0x9E3779B1 & 0xFFFFFFFF)) & 0xFFFFFFFF
    x ^= (x >> 16)
    x = (x * 0x85EBCA6B) & 0xFFFFFFFF
    x ^= (x >> 13)
    x = (x * 0xC2B2AE35) & 0xFFFFFFFF
    x ^= (x >> 16)
    return x or 1


def mul32_hi_lo(a: int, b: int) -> Tuple[int, int]:
    a &= 0xFFFFFFFF
    b &= 0xFFFFFFFF
    a0, a1 = a & 0xFFFF, (a >> 16) & 0xFFFF
    b0, b1 = b & 0xFFFF, (b >> 16) & 0xFFFF
    p0 = (a0 * b0) & 0xFFFFFFFF
    p1 = (a0 * b1) & 0xFFFFFFFF
    p2 = (a1 * b0) & 0xFFFFFFFF
    p3 = (a1 * b1) & 0xFFFFFFFF
    mid = (p0 >> 16) + (p1 & 0xFFFF) + (p2 & 0xFFFF)
    hi = (p3 + (p1 >> 16) + (p2 >> 16) + (mid >> 16)) & 0xFFFFFFFF
    lo = (((mid & 0xFFFF) << 16) | (p0 & 0xFFFF)) & 0xFFFFFFFF
    return hi, lo


def philox4x32_block(c0: int, c1: int, c2: int, c3: int, k0: int, k1: int) -> Tuple[int, int, int, int]:
    M0 = 0xD2511F53
    M1 = 0xCD9E8D57
    W0 = 0x9E3779B9
    W1 = 0xBB67AE85
    c0 &= 0xFFFFFFFF
    c1 &= 0xFFFFFFFF
    c2 &= 0xFFFFFFFF
    c3 &= 0xFFFFFFFF
    k0 &= 0xFFFFFFFF
    k1 &= 0xFFFFFFFF
    for _ in range(10):
        a_hi, a_lo = mul32_hi_lo(M0, c0)
        b_hi, b_lo = mul32_hi_lo(M1, c2)
        n0 = (b_hi ^ c1 ^ k0) & 0xFFFFFFFF
        n1 = b_lo & 0xFFFFFFFF
        n2 = (a_hi ^ c3 ^ k1) & 0xFFFFFFFF
        n3 = a_lo & 0xFFFFFFFF
        c0, c1, c2, c3 = n0, n1, n2, n3
        k0 = (k0 + W0) & 0xFFFFFFFF
        k1 = (k1 + W1) & 0xFFFFFFFF
    return c0, c1, c2, c3


class PhiloxRng:
    def __init__(self, seed: int, stream: int = 0):
        self.c0 = 0
        self.c1 = 0
        self.c2 = stream & 0xFFFFFFFF
        self.c3 = (stream >> 32) & 0xFFFFFFFF
        self.k0 = seed & 0xFFFFFFFF
        self.k1 = mix_seed(seed & 0xFFFFFFFF, (stream & 0xFFFFFFFF) ^ 0xA5A5A5A5)
        self.buf = [0, 0, 0, 0]
        self.i = 4

    def __call__(self) -> float:
        if self.i >= 4:
            self.buf = list(philox4x32_block(self.c0, self.c1, self.c2, self.c3, self.k0, self.k1))
            self.i = 0
            self.c0 = (self.c0 + 1) & 0xFFFFFFFF
            if self.c0 == 0:
                self.c1 = (self.c1 + 1) & 0xFFFFFFFF
                if self.c1 == 0:
                    self.c3 = (self.c3 + 1) & 0xFFFFFFFF
        out = (self.buf[self.i] & 0xFFFFFFFF) / 4294967296.0
        self.i += 1
        return out


def domain_seed(seed: int, domain: int) -> int:
    return mix_seed(seed & 0xFFFFFFFF, domain & 0xFFFFFFFF)


def source_uniform(seed: int, decay_id: int) -> float:
    return max(1e-12, PhiloxRng(domain_seed(seed, SOURCE_DOMAIN), decay_id)())


def source_interval_ns(seed: int, decay_id: int, activity_bq: float) -> float:
    return -math.log(source_uniform(seed, decay_id)) / max(float(activity_bq), 1e-9) * 1e9


def gaussian(rng: PhiloxRng, state: dict) -> float:
    spare = state.get('spare', None)
    if spare is not None:
        state['spare'] = None
        return spare
    u = max(1e-12, rng())
    v = rng()
    r = math.sqrt(-2.0 * math.log(u))
    a = 2.0 * math.pi * v
    state['spare'] = r * math.sin(a)
    return r * math.cos(a)


@dataclass
class Block:
    copy_no: int
    label: str
    angle: float
    cx: float
    cy: float
    width_mm: float
    axial_mm: float


@dataclass
class Hit:
    event: int
    track_id: int
    parent_id: int
    root_photon_id: Optional[int]
    copy_no: int
    axial_ring_copy: Optional[int]
    mini_block_copy: Optional[int]
    crystal_copy: Optional[int]
    detector_element_id: str
    particle: str
    process: str
    time: float
    edep: float
    x: float
    y: float
    z: float
    row_index: int
    reference_truth: Optional[dict] = None


def normalize_segmentation(raw: dict) -> dict:
    mode = 'physical-crystals' if raw.get('mode') == 'physical-crystals' else 'monolithic'
    return {
        'mode': mode,
        'axialBlockRings': int_clamp(raw.get('axialBlockRings', 1), 1, 1, 128),
        'miniBlocksTangential': int_clamp(raw.get('miniBlocksTangential', 1), 1, 1, 128),
        'miniBlocksAxial': int_clamp(raw.get('miniBlocksAxial', 1), 1, 1, 128),
        'crystalsPerMiniTangential': int_clamp(raw.get('crystalsPerMiniTangential', 8), 8, 1, 256),
        'crystalsPerMiniAxial': int_clamp(raw.get('crystalsPerMiniAxial', 32), 32, 1, 256),
        'crystalSizeTangentialMm': max(0.01, min(100.0, finite(raw.get('crystalSizeTangentialMm', 3.2), 3.2))),
        'crystalSizeAxialMm': max(0.01, min(100.0, finite(raw.get('crystalSizeAxialMm', 3.2), 3.2))),
        'crystalGapMm': max(0.0, min(20.0, finite(raw.get('crystalGapMm', 0.0), 0.0))),
        'miniBlockGapMm': max(0.0, min(50.0, finite(raw.get('miniBlockGapMm', 0.0), 0.0))),
        'axialBlockGapMm': max(0.0, min(100.0, finite(raw.get('axialBlockGapMm', 0.0), 0.0))),
    }


def segmentation_hierarchy(seg_raw: dict, transaxial_blocks: int) -> dict:
    s = normalize_segmentation(seg_raw)
    tangential_per_block = s['miniBlocksTangential'] * s['crystalsPerMiniTangential']
    axial_per_block_ring = s['miniBlocksAxial'] * s['crystalsPerMiniAxial']
    axial_total = s['axialBlockRings'] * axial_per_block_ring
    return {
        **s,
        'tangentialPerBlock': tangential_per_block,
        'axialPerBlockRing': axial_per_block_ring,
        'axialTotal': axial_total,
        'totalCrystals': int(transaxial_blocks) * tangential_per_block * axial_total,
    }


def axis_layout(groups: int, mini_groups: int, cells_per_mini: int, size_mm: float, crystal_gap_mm: float = 0.0, mini_gap_mm: float = 0.0, group_gap_mm: float = 0.0) -> dict:
    cells = []
    cursor = 0.0
    index = 0
    for group in range(groups):
        for mini in range(mini_groups):
            for cell in range(cells_per_mini):
                start = cursor / 10.0
                end = (cursor + size_mm) / 10.0
                cells.append({'index': index, 'group': group, 'mini': mini, 'cell': cell, 'start': start, 'end': end, 'center': (start + end) / 2.0})
                index += 1
                cursor += size_mm
                last_cell = cell == cells_per_mini - 1
                last_mini = mini == mini_groups - 1
                last_group = group == groups - 1
                if not last_cell:
                    cursor += crystal_gap_mm
                elif not last_mini:
                    cursor += mini_gap_mm
                elif not last_group:
                    cursor += group_gap_mm
    span_cm = cursor / 10.0
    half = span_cm / 2.0
    for c in cells:
        c['start'] -= half
        c['end'] -= half
        c['center'] -= half
    return {'spanCm': span_cm, 'cells': cells}


def layouts(seg_raw: dict) -> Optional[dict]:
    s = normalize_segmentation(seg_raw)
    if s['mode'] != 'physical-crystals':
        return None
    return {
        'segmentation': s,
        'tangential': axis_layout(1, s['miniBlocksTangential'], s['crystalsPerMiniTangential'], s['crystalSizeTangentialMm'], s['crystalGapMm'], s['miniBlockGapMm']),
        'axial': axis_layout(s['axialBlockRings'], s['miniBlocksAxial'], s['crystalsPerMiniAxial'], s['crystalSizeAxialMm'], s['crystalGapMm'], s['miniBlockGapMm'], s['axialBlockGapMm']),
    }


def block_for(copy_no: int, doc: dict, export_manifest: dict) -> Block:
    n = int(doc['scanner']['geometry']['ring']['blocks'])
    i = int(copy_no)
    if i < 0 or i >= n:
        fail(f'Geant4 detector copy number {copy_no} is outside the {n}-block ring.')
    digits = max(2, len(str(n)))
    a = i * 2.0 * math.pi / n
    geom = export_manifest.get('geometry') or {}
    active_span = geom.get('activeSpanMm') or {}
    r = finite(geom.get('centerRadiusCm'), 0.0) * 10.0
    w = finite(geom.get('blockWidthCm'), 0.0) * 10.0
    axial = finite(active_span.get('axial'), finite(doc['scanner']['geometry'].get('axialLengthCm'), 30.0) * 10.0)
    return Block(i, str(i + 1).zfill(digits), a, r * math.cos(a), r * math.sin(a), w, axial)


def element_for(point: dict, block: Block, readout: dict) -> dict:
    nt = max(1, int(readout.get('elementsTangential', 8)))
    nz = max(1, int(readout.get('elementsAxial', 32)))
    dx = point['x'] - block.cx
    dy = point['y'] - block.cy
    local_y = -dx * math.sin(block.angle) + dy * math.cos(block.angle)
    ti = max(0, min(nt - 1, int(math.floor((local_y + block.width_mm / 2.0) / max(block.width_mm, 1e-12) * nt))))
    zi = max(0, min(nz - 1, int(math.floor((point['z'] + block.axial_mm / 2.0) / max(block.axial_mm, 1e-12) * nz))))
    yc = -block.width_mm / 2.0 + (ti + 0.5) * block.width_mm / nt
    zc = -block.axial_mm / 2.0 + (zi + 0.5) * block.axial_mm / nz
    return {
        'key': f'{block.label}:T{str(ti + 1).zfill(2)}:Z{str(zi + 1).zfill(2)}',
        'x': block.cx - yc * math.sin(block.angle),
        'y': block.cy + yc * math.cos(block.angle),
        'z': zc,
        'tangential': ti + 1,
        'axial': zi + 1,
    }


def physical_element_for(hit: Hit, block: Block, L: dict) -> dict:
    s = L["segmentation"]
    ring = int(hit.axial_ring_copy)
    mini = int(hit.mini_block_copy)
    crystal = int(hit.crystal_copy)
    mt = mini // s['miniBlocksAxial']
    mz = mini % s['miniBlocksAxial']
    ct = crystal // s['crystalsPerMiniAxial']
    cz = crystal % s['crystalsPerMiniAxial']
    if ring < 0 or ring >= s['axialBlockRings'] or mt < 0 or mt >= s['miniBlocksTangential'] or mz < 0 or mz >= s['miniBlocksAxial'] or ct < 0 or ct >= s['crystalsPerMiniTangential'] or cz < 0 or cz >= s['crystalsPerMiniAxial']:
        fail(f'Invalid physical-crystal touchable hierarchy for detector block {hit.copy_no}.')
    yc = L['tangential']['cells'][mt * s['crystalsPerMiniTangential'] + ct]['center'] * 10.0
    zi = ring * s['miniBlocksAxial'] * s['crystalsPerMiniAxial'] + mz * s['crystalsPerMiniAxial'] + cz
    zc = L['axial']['cells'][zi]['center'] * 10.0
    pad = lambda n: str(n).zfill(2)
    key = f'{block.label}:R{pad(ring + 1)}:MT{pad(mt + 1)}:MZ{pad(mz + 1)}:CT{pad(ct + 1)}:CZ{pad(cz + 1)}'
    if hit.detector_element_id and hit.detector_element_id != key:
        fail(f'Geant4 detector-element ID {hit.detector_element_id} disagrees with its touchable hierarchy ({key}).')
    return {
        'key': key,
        'x': block.cx - yc * math.sin(block.angle),
        'y': block.cy + yc * math.cos(block.angle),
        'z': zc,
        'tangential': mt * s['crystalsPerMiniTangential'] + ct + 1,
        'axial': zi + 1,
    }


def is_gamma(particle: str) -> bool:
    return str(particle or '').lower() == 'gamma'


def hit_element_key(hit: Hit) -> str:
    return hit.detector_element_id or f'{hit.copy_no}/{hit.axial_ring_copy if hit.axial_ring_copy is not None else -1}/{hit.mini_block_copy if hit.mini_block_copy is not None else -1}/{hit.crystal_copy if hit.crystal_copy is not None else -1}'


def localized_depositions(hits: List[Hit], stats: dict) -> List[dict]:
    tracks = {}
    for h in hits:
        t = tracks.get(h.track_id)
        if t is None or h.time < t['first'].time:
            tracks[h.track_id] = {'trackId': h.track_id, 'parentId': h.parent_id, 'particle': h.particle, 'first': h}
    root_cache = {}

    def charged_root(hit: Hit) -> str:
        if is_gamma(hit.particle):
            return f'gamma-step:{hit.row_index}'
        cache_key = f'{hit.track_id}:{hit_element_key(hit)}'
        if cache_key in root_cache:
            return root_cache[cache_key]
        t = tracks.get(hit.track_id)
        guard = 0
        while t and t['parentId'] > 0 and guard < 128:
            parent = tracks.get(t['parentId'])
            if not parent or is_gamma(parent['particle']):
                break
            t = parent
            guard += 1
        key = f"shower:{t['trackId'] if t else hit.track_id}:{hit_element_key(hit)}"
        root_cache[cache_key] = key
        return key

    clusters = {}
    for h in hits:
        key = charged_root(h)
        c = clusters.get(key)
        if c is None:
            c = {
                'key': key, 'copyNo': h.copy_no, 'energy': 0.0, 'earliest': float('inf'), 'anchor': h,
                'processes': set(), 'particles': set(), 'tracks': set(), 'rootPhotons': set(), 'refs': [], 'steps': 0
            }
            clusters[key] = c
        if h.reference_truth:c['refs'].append(h.reference_truth)
        c['energy'] += h.edep
        c['steps'] += 1
        c['processes'].add(h.process)
        c['particles'].add(h.particle)
        c['tracks'].add(h.track_id)
        if h.time < c['earliest']:
            c['earliest'] = h.time
            c['anchor'] = h
        explicit = h.root_photon_id
        if isinstance(explicit, int) and explicit > 0:
            c['rootPhotons'].add(explicit)
        else:
            t = tracks.get(h.track_id)
            if is_gamma(h.particle):
                c['rootPhotons'].add(h.track_id)
            elif t and t['parentId'] > 0:
                c['rootPhotons'].add(t['parentId'])
    stats['rawTracks'] += len(tracks)
    stats['depositionClusters'] += len(clusters)
    stats['collapsedStepRows'] += max(0, len(hits) - len(clusters))
    return list(clusters.values())


def experiment_compat(doc: dict) -> dict:
    g = doc.get('scanner', {}).get('geometry', {})
    d = doc.get('scanner', {}).get('detector', {})
    response = d.get('response', {})
    source = doc.get('source', {})
    sg = source.get('geometry', {})
    att = doc.get('attenuation', {}) or {}
    ag = att.get('geometry', {}) or {}
    acq = doc.get('acquisition', {}) or {}
    coinc = acq.get('coincidence', {}) or {}
    seg = normalize_segmentation(g.get('segmentation', {'mode': 'monolithic'}))
    h = segmentation_hierarchy(seg, int(g.get('ring', {}).get('blocks', 38) or 38))
    photos = d.get('photosensors', {}) or {}
    inference = response.get('photosensorInference') or response.get('qepet') or {}
    return {
        'scannerPreset': g.get('presetId') or 'custom',
        'scannerModelContract': (((doc.get('provenance') or {}).get('scannerModel') or {}).get('contract')) or SCANNER_MODEL_CONTRACT,
        'scannerModelVersion': (((doc.get('provenance') or {}).get('scannerModel') or {}).get('version')) or SCANNER_MODEL_VERSION,
        'geometry': 'heads' if g.get('type') == 'opposed_heads' else 'ring',
        'material': d.get('material') or 'lso',
        'depthCm': finite(g.get('detectorDepthCm'), 2.0),
        'faceToFaceCm': finite(g.get('faceToFaceCm'), 60.0),
        'ringBlocks': int(g.get('ring', {}).get('blocks', 38) or 38),
        'ringTangentialFillFactor': finite(g.get('ring', {}).get('tangentialFillFactor'), 0.82),
        'headWidthCm': finite((g.get('opposedHeads') or {}).get('headWidthCm'), 25.0),
        'pixelatedReadout': (d.get('readout') or {}).get('mode') != 'continuous',
        'elementsTangential': int((d.get('readout') or {}).get('elementsTangential', 8) or 8),
        'elementsAxial': int((d.get('readout') or {}).get('elementsAxial', 32) or 32),
        'axialLengthCm': finite(g.get('axialLengthCm'), 30.0),
        'sourceModel': sg.get('type') or 'point',
        'attenuationModel': ag.get('type') or 'none',
        'attenuationMuCmInv': finite(att.get('mu511CmInv'), 0.096),
        'pairDirectionMode': 'beam' if ((source.get('emission') or {}).get('pairDirection') == 'guided_beam') else 'isotropic',
        'activityBq': finite(source.get('activityBq'), 1.0),
        'experiment': acq.get('experimentMode') or 'detector',
        'responseMode': 'measured' if response.get('mode') == 'measured' else 'ideal',
        'timingMode': ((response.get('timing') or {}).get('mode')) or 'ctr',
        'timingFwhmPs': finite((response.get('timing') or {}).get('fwhmPs'), 200.0),
        'energyResPct': finite((response.get('energy') or {}).get('resolutionFwhmPercentAt511'), 12.0),
        'positionFwhmMm': finite((response.get('position') or {}).get('fwhmMm'), 3.0),
        'thresholdKeV': finite((response.get('energy') or {}).get('thresholdKeV'), 50.0),
        'localizationMode': ((response.get('position') or {}).get('mode')) or ('photosensor-inference' if response.get('architecture') == 'photosensor' else ('crystal-center' if (d.get('readout') or {}).get('mode') != 'continuous' else 'truth-3d')),
        'doiBins': int((response.get('position') or {}).get('doiBins', 4) or 4),
        'doiFwhmMm': finite((response.get('position') or {}).get('doiFwhmMm'), 2.0),
        'gainVariationFwhmPct': finite((response.get('gain') or {}).get('variationFwhmPercent'), 0.0),
        'segmentationMode': seg.get('mode', 'monolithic'),
        'totalCrystals': h['totalCrystals'],
        'photosensorTechnology': photos.get('technology') or '',
        'photosensorModel': photos.get('model') or '',
        'photosensorPde': finite(photos.get('pdePercent'), 0.0),
        'photosensorDarkCountMeanPe': finite(photos.get('darkCountMeanPe'), 0.0),
        'photosensorChannelThresholdPe': finite(photos.get('channelThresholdPe'), 0.0),
        'photosensorOrdering': photos.get('ordering') or '',
        'photosensorForwardModel': inference.get('forwardModel') or '',
        'photosensorValidationStatus': inference.get('validationStatus') or '',
        'detectorResponseContract': (((doc.get('provenance') or {}).get('detectorResponse') or {}).get('contract')) or 'miphys-detector-response-v2',
        'detectorResponseVersion': (((doc.get('provenance') or {}).get('detectorResponse') or {}).get('version')) or '2.0.0',
        'detectorResponseArchitecture': response.get('architecture') or ('photosensor' if 'photosensor' in str(((response.get('position') or {}).get('mode') or '')) else 'conventional'),
        'browserPhysicsContract': (((doc.get('provenance') or {}).get('browserPhysics') or {}).get('contract')) or BROWSER_PHYSICS_CONTRACT,
        'browserPhysicsVersion': (((doc.get('provenance') or {}).get('browserPhysics') or {}).get('version')) or BROWSER_PHYSICS_VERSION,
    }


def static_row(doc: dict, export_manifest: dict, acquisition_id: str, config_hash: str) -> dict:
    c = experiment_compat(doc)
    effects=doc.get('execution',{}).get('geant4Effects') or {}
    if effects.get('energyResolution') is False:c['energyResPct']=0
    if effects.get('timingResolution') is False:c['timingFwhmPs']=0
    if effects.get('attenuation') is False:c.update(attenuationModel='none',attenuationMuCmInv=0)
    return {
        'acquisition_id': acquisition_id,
        'config_hash': config_hash,
        'experiment_id': doc.get('id') or '',
        'experiment_fingerprint': export_manifest.get('experimentFingerprint') or '',
        'simulation_backend': 'geant4',
        'geant4_version': ((export_manifest.get('targets') or {}).get('geant4')) or '',
        'pssource_version': ((export_manifest.get('targets') or {}).get('pssource')) or '',
        'digitizer_contract': DIGITIZER_ID,
        'digitizer_version': DIGITIZER_VERSION,
        'browser_physics_contract': c['browserPhysicsContract'],
        'browser_physics_version': c['browserPhysicsVersion'],
        'scanner_model_contract': c['scannerModelContract'],
        'scanner_model_version': c['scannerModelVersion'],
        'scanner_preset': c['scannerPreset'],
        'segmentation_mode': c['segmentationMode'],
        'total_crystals': c['totalCrystals'],
        'geometry': c['geometry'],
        'ring_blocks': c['ringBlocks'],
        'ring_tangential_fill_factor': c['ringTangentialFillFactor'],
        'head_width_cm': c['headWidthCm'],
        'axial_length_cm': c['axialLengthCm'],
        'material': c['material'],
        'depth_cm': c['depthCm'],
        'face_to_face_cm': c['faceToFaceCm'],
        'source_model': c['sourceModel'],
        'attenuation_model': c['attenuationModel'],
        'attenuation_mu_511_cm_inv': c['attenuationMuCmInv'],
        'pair_direction_mode': c['pairDirectionMode'],
        'position_sampling': 'pixel_center' if c['pixelatedReadout'] else 'continuous_centroid',
        'elements_per_block_tangential': c['elementsTangential'],
        'elements_per_block_axial': c['elementsAxial'],
        'source_activity_bq': c['activityBq'],
        'experiment': c['experiment'],
        'response_mode': c['responseMode'],
        'detector_response_contract': c['detectorResponseContract'],
        'detector_response_version': c['detectorResponseVersion'],
        'detector_response_architecture': c['detectorResponseArchitecture'],
        'localization_mode': c['localizationMode'],
        'doi_bins': c['doiBins'],
        'doi_fwhm_mm': c['doiFwhmMm'],
        'gain_variation_fwhm_pct': c['gainVariationFwhmPct'],
        'photosensor_technology': c['photosensorTechnology'],
        'photosensor_model': c['photosensorModel'],
        'photosensor_pde': c['photosensorPde'],
        'photosensor_dark_count_mean_pe': c['photosensorDarkCountMeanPe'],
        'photosensor_channel_threshold_pe': c['photosensorChannelThresholdPe'],
        'photosensor_ordering': c['photosensorOrdering'],
        'photosensor_forward_model': c['photosensorForwardModel'],
        'photosensor_validation_status': c['photosensorValidationStatus'],
        'timing_mode': c['timingMode'],
        'timing_fwhm_ps': c['timingFwhmPs'],
        'energy_resolution_pct': c['energyResPct'],
        'position_fwhm_mm': c['positionFwhmMm'],
        'threshold_keV': c['thresholdKeV'],
    }


def readout_definition(doc: dict) -> dict:
    settings = doc.get('execution', {}).get('geant4Effects') or {}
    measured = doc['scanner']['detector']['response'].get('mode') == 'measured'
    mode = settings.get('readout', 'crystal')
    physical = doc['scanner']['geometry'].get('segmentation', {}).get('mode') == 'physical-crystals'
    if mode not in ('crystal', 'block-winner'):
        fail('Unsupported Geant4 readout aggregation: ' + str(mode))
    if mode == 'block-winner' and (not physical or doc['scanner']['geometry']['type'] != 'ring'):
        fail('Block-summed Geant4 readout requires a ring with physical crystals.')
    return {
        'contract': 'miphys-geant4-readout-v148', 'aggregation': mode if physical else 'legacy-logical',
        'groupBoundary': 'transaxial face and axial block ring' if mode == 'block-winner' else 'physical crystal or configured logical element',
        'integration': 'within one simulated event; different events are not merged',
        'crystalAssignment': 'largest total deposited energy; ties use lowest tangential then axial index' if mode == 'block-winner' else 'depositing crystal or configured logical element',
        'energy': 'sum deposits, apply Gaussian energy resolution once, then singles threshold; coincidence energy window is applied by the sorter',
        'timing': 'earliest deposit in the readout group, then configured Gaussian single-detector timing jitter; CTR is divided by sqrt(2)',
        'energyResolutionEnabled': measured and settings.get('energyResolution', True), 'timingResolutionEnabled': measured and settings.get('timingResolution', True),
        'limitations': 'No optical signal inference, cross-event pulse integration, dead time, pileup or gain variation in this PET readout'
    }


def regroup_readout(groups: dict, doc: dict) -> dict:
    if readout_definition(doc)['aggregation'] != 'block-winner':
        return groups
    seg = doc['scanner']['geometry']['segmentation']
    per_block = int(seg['miniBlocksAxial']) * int(seg['crystalsPerMiniAxial'])
    out = {}
    # Characterization enumerates crystals by face, tangential index, axial index.
    for c in sorted(groups.values(), key=lambda c: (c['block'].copy_no, c['element']['tangential'], c['element']['axial'])):
        ring = (c['element']['axial'] - 1) // per_block
        key = f"{c['block'].label}:R{ring+1:02d}"
        if key not in out:
            out[key] = dict(key=key, block=c['block'], element=c['element'], energy=0.0, wx=0.0, wy=0.0, wz=0.0,
                            earliest=float('inf'), processes=set(), particles=set(), tracks=set(), rootPhotons=set(),
                            refs=[], steps=0, clusters=0, crystalCount=0, winnerEnergy=-1.0)
        g = out[key]
        if c['energy'] > g['winnerEnergy']:
            g['element'], g['winnerEnergy'] = c['element'], c['energy']
        for k in ('energy', 'wx', 'wy', 'wz', 'steps', 'clusters'):
            g[k] += c[k]
        g['earliest'] = min(g['earliest'], c['earliest'])
        g['crystalCount'] += 1
        g['refs'].extend(c['refs'])
        for k in ('processes', 'particles', 'tracks', 'rootPhotons'):
            g[k].update(c[k])
    return out


def digitize_event(doc: dict, export_manifest: dict, stats: dict, event_id: int, hits: List[Hit], source_time_ns: float, base_time_ns: float, row_static: dict) -> List[dict]:
    if not hits:
        return []
    readout = doc['scanner']['detector']['readout']
    response = doc['scanner']['detector']['response']
    effect_settings = doc.get('execution',{}).get('geant4Effects') or {}
    pixelated = readout.get('mode') == 'pixelated'
    seg = doc['scanner']['geometry'].get('segmentation') or {'mode': 'monolithic'}
    physical = seg.get('mode') == 'physical-crystals'
    measured = response.get('mode') == 'measured'
    groups = {}
    for dep in localized_depositions(hits, stats):
        block = stats['blocks'][dep['copyNo']]
        site: Hit = dep['anchor']
        point = {'x': site.x, 'y': site.y, 'z': site.z}
        el = physical_element_for(site, block, stats['layout']) if physical else (element_for(point, block, readout) if pixelated else None)
        key = el['key'] if el else block.label
        g = groups.get(key)
        if g is None:
            g = {
                'key': key, 'block': block, 'element': el, 'energy': 0.0, 'wx': 0.0, 'wy': 0.0, 'wz': 0.0,
                'earliest': float('inf'), 'processes': set(), 'particles': set(), 'tracks': set(), 'rootPhotons': set(), 'refs': [], 'steps': 0, 'clusters': 0
            }
            groups[key] = g
        g['refs'].extend(dep['refs'])
        g['energy'] += dep['energy']
        g['wx'] += site.x * dep['energy']
        g['wy'] += site.y * dep['energy']
        g['wz'] += site.z * dep['energy']
        g['earliest'] = min(g['earliest'], dep['earliest'])
        g['processes'].update(dep['processes'])
        g['particles'].update(dep['particles'])
        g['tracks'].update(dep['tracks'])
        g['rootPhotons'].update(dep['rootPhotons'])
        g['steps'] += dep['steps']
        g['clusters'] += 1
    groups = regroup_readout(groups, doc)
    stats['readoutGroups'] += len(groups)
    stream = event_id if export_manifest.get('historyRng') else event_id & 0xFFFFFFFF
    rng = PhiloxRng(domain_seed(int(doc['acquisition']['randomSeed']), DIGITIZER_DOMAIN), stream)
    gstate = {'spare': None}
    spatial = doc['scanner']['detector']['intrinsicPsf'] if effect_settings.get('detectorPsf') else None
    if spatial:
        spatial_rng = PhiloxRng(domain_seed(int(doc['acquisition']['randomSeed']), 0x50534636), stream)
        spatial_state = {'spare': None}
        layout = stats['layout']
        def localize(axis, index, width):
            cells = layout[axis]['cells']
            target = cells[index]['center'] + gaussian(spatial_rng, spatial_state)*width/(10*math.sqrt(8*math.log(2)))
            lo, hi = 0, len(cells)-1
            while lo < hi:
                mid = (lo+hi)//2
                if target <= (cells[mid]['center']+cells[mid+1]['center'])/2:
                    hi = mid
                else:
                    lo = mid+1
            return lo, cells[lo]['center']*10
    timing = response.get('timing') or {}
    single_timing_fwhm = (finite(timing.get('fwhmPs'), 200.0) / math.sqrt(2.0)) if timing.get('mode') == 'ctr' else finite(timing.get('fwhmPs'), 200.0)
    timing_sigma_ns = single_timing_fwhm / math.sqrt(8.0 * math.log(2.0)) / 1000.0 if measured and effect_settings.get('timingResolution',True) else 0.0
    pos_sigma = finite((response.get('position') or {}).get('fwhmMm'), 3.0) / math.sqrt(8.0 * math.log(2.0)) if measured and not pixelated else 0.0
    out = []
    ordinal = 0
    for key in sorted(groups.keys()):
        g = groups[key]
        if not (g['energy'] > 0):
            continue
        e = g['energy']
        crystal_gain=1.0;crystal_accepted=True
        if stats.get('crystalMapV347') is not None:
            el=g['element'];cid=f"{int(g['block'].label):02d}:{el['tangential']}:{el['axial']}"
            efficiency,crystal_gain=stats['crystalMapV347'][cid]
            crystal_accepted=channel_uniform(int(doc['acquisition']['randomSeed']),event_id,cid)<efficiency
        if measured and effect_settings.get('energyResolution',True):
            sigma = finite((response.get('energy') or {}).get('resolutionFwhmPercentAt511'), 12.0) / 100.0 * math.sqrt(511.0 * e) / math.sqrt(8.0 * math.log(2.0))
            e = max(0.0, e + gaussian(rng, gstate) * sigma)
        e*=crystal_gain
        if not crystal_accepted:
            stats['crystalRejectedV347']+=1
            continue
        if e < (finite((response.get('energy') or {}).get('thresholdKeV'), 0.0) if measured else 0.0) or e > (export_manifest.get('referenceBenchmark') or {}).get('energyHighKeV',float('inf')):
            stats['thresholdRejected'] += 1
            continue
        raw_x = g['wx'] / g['energy']
        raw_y = g['wy'] / g['energy']
        raw_z = g['wz'] / g['energy']
        x, y, z = raw_x, raw_y, raw_z
        et = None
        ez = None
        eid = ''
        if g['element']:
            x, y, z = g['element']['x'], g['element']['y'], g['element']['z']
            et, ez, eid = g['element']['tangential'], g['element']['axial'], g['element']['key']
            if spatial:
                ti, yc = localize('tangential', et-1, spatial['tangentialFwhmMm'])
                zi, z = localize('axial', ez-1, spatial['axialFwhmMm'])
                block = g['block']
                x, y = block.cx-yc*math.sin(block.angle), block.cy+yc*math.cos(block.angle)
                mt, ct = divmod(ti, seg['crystalsPerMiniTangential'])
                ring, mz = divmod(zi//seg['crystalsPerMiniAxial'], seg['miniBlocksAxial'])
                cz = zi%seg['crystalsPerMiniAxial']
                et, ez = ti+1, zi+1
                eid = f'{block.label}:R{ring+1:02d}:MT{mt+1:02d}:MZ{mz+1:02d}:CT{ct+1:02d}:CZ{cz+1:02d}'
        elif pos_sigma:
            x += gaussian(rng, gstate) * pos_sigma
            y += gaussian(rng, gstate) * pos_sigma
            z += gaussian(rng, gstate) * pos_sigma
        relative_ns = g['earliest'] - base_time_ns
        truth_ts = (source_time_ns + relative_ns) * 1000.0
        ts = truth_ts + (gaussian(rng, gstate) * timing_sigma_ns * 1000.0 if timing_sigma_ns else 0.0)
        if export_manifest.get('referenceBenchmark') and not -100 <= ts/1000.0-source_time_ns <= 400:
            fail('Reference history exceeds the isolated timing interval; use ordinary event-stream acquisition for delayed emissions.')
        ordinal += 1
        row = dict(row_static)
        row.update({
            'readout_aggregation': effect_settings.get('readout', 'crystal') if physical else 'legacy-logical',
            'readout_group_id': key,
            'readout_crystal_count': g.get('crystalCount', 1),
            'readout_winner_energy_keV': g.get('winnerEnergy', g['energy']),
            'backend_event_id': event_id,
            'single_id': f"{row_static['acquisition_id']}:g4:{event_id + 1}:{ordinal}",
            'timestamp_ps': ts,
            'detector_id': g['block'].label,
            'detector_element_id': eid,
            'element_tangential': et,
            'element_axial': ez,
            'x_mm': x,
            'y_mm': y,
            'z_mm': z,
            'energy_deposit_keV': e,
            'truth_x_mm': raw_x,
            'truth_y_mm': raw_y,
            'truth_z_mm': raw_z,
            'truth_timestamp_ps': truth_ts,
            'truth_energy_deposit_keV': g['energy'],
            'truth_endpoint_kind': 'g4-energy-weighted-transport-centroid',
            'raw_energy_deposit_keV': g['energy'],
            'raw_step_count': g['steps'],
            'raw_deposition_clusters': g['clusters'],
            'raw_track_count': len(g['tracks']),
            'raw_root_photon_ids': '+'.join(str(x) for x in sorted(g['rootPhotons'])),
            'raw_processes': '+'.join(sorted(g['processes'])),
            'raw_particles': '+'.join(sorted(g['particles']))
        })
        if export_manifest.get('geant4Effects') or export_manifest.get('referenceBenchmark'):row.update(reference_aggregate(g['refs'],(export_manifest.get('geant4Effects') or export_manifest['referenceBenchmark'])['contract']))
        out.append(row)
    out.sort(key=lambda r: (float(r['timestamp_ps']), str(r['detector_id']), str(r['single_id'])))
    return out


def stringify_cell(v):
    if v is None:
        return ''
    if isinstance(v, bool):
        return 'true' if v else 'false'
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        if math.isnan(v) or math.isinf(v):
            return ''
        return format(v, '.17g')
    return str(v)


def make_csv_bytes(rows: List[dict]) -> bytes:
    bio = io.StringIO(newline='')
    writer = csv.DictWriter(bio, fieldnames=ROW_FIELDS, extrasaction='ignore')
    writer.writeheader()
    for row in rows:
        writer.writerow({k: stringify_cell(row.get(k)) for k in ROW_FIELDS})
    return bio.getvalue().encode('utf-8')


def write_entry(zout: zipfile.ZipFile, inventory: List[dict], name: str, data: bytes, role: str):
    zout.writestr(name, data)
    inventory.append({'path': name, 'role': role, 'byteLength': len(data), 'sha256': hashlib.sha256(data).hexdigest()})



def digitize(directory: Path, output: Path, doc: dict, export_manifest: dict, run_summary: dict, *, progress=None):
    """Write a private, transient ZIP for one deterministic history range."""
    max_rows_per_chunk = 16384
    max_events_per_chunk = 250000
    reference = reference_receipt(export_manifest, run_summary)
    acquisition_id = f"hpc_{str(doc.get('id') or 'experiment').replace(' ', '_')}"
    config_hash = str(export_manifest.get('experimentFingerprint') or '').replace('fnv1a32:', '')
    row_static = static_row(doc, export_manifest, acquisition_id, config_hash)
    stats = {
        'acquisitionId': acquisition_id,
        'configHash': config_hash,
        'rawHitRows': 0,
        'rawTracks': 0,
        'depositionClusters': 0,
        'collapsedStepRows': 0,
        'readoutGroups': 0,
        'measuredSingles': 0,
        'eventsWithHits': 0,
        'eventsWithSingles': 0,
        'thresholdRejected': 0,
        'chunks': 0,
        'blocks': [block_for(i, doc, export_manifest) for i in range(int(doc['scanner']['geometry']['ring']['blocks']))],
    }
    digitizer=export_manifest.get('digitizerV347') or {}
    crystal_receipt=None
    if digitizer.get('crystal'):
        stats['crystalMapV347'],crystal_receipt=crystal_map(doc,digitizer['crystal']);stats['crystalRejectedV347']=0
    events_requested = int(run_summary.get('events_requested') or 0)
    event_id_offset = int(run_summary.get('event_id_offset') or 0)
    event_id_end = event_id_offset + events_requested
    expected_hits = int(run_summary.get('detector_hit_rows') or 0)
    stats['layout'] = layouts(doc['scanner']['geometry']['segmentation'])
    activity = max(finite((export_manifest.get('sourceClockV346b') or {}).get('historyRateHz',doc.get('source', {}).get('activityBq')), 1.0), 1e-9)
    seed = int(doc.get('acquisition', {}).get('randomSeed') or 1)

    current_event: Optional[int] = None
    event_hits: List[Hit] = []
    source_clock = 0.0
    last_clock = event_id_offset
    history_rng = export_manifest.get('historyRng')
    if history_rng not in (None, 'philox-history64-v1'):
        fail('Unknown history RNG')
    receipt_ac3 = export_manifest.get('sourceClockV346b') or {}
    ac3 = None
    if receipt_ac3.get('contract') == 'miphys-ac3-timed-v1':
        ac3 = Clock(receipt_ac3, seed, receipt_ac3['partitionJobs'], event_id_offset, events_requested)
    current_chunk_rows: List[dict] = []
    current_chunk_start_decay: Optional[int] = None
    current_chunk_last_decay: Optional[int] = None
    chunk_inventory: List[dict] = []
    inventory: List[dict] = []

    def source_time_for(decay_id: int) -> float:
        nonlocal source_clock, last_clock
        if export_manifest.get('referenceBenchmark'):
            source_clock=(decay_id-event_id_offset)*1000.0
            return source_clock
        if ac3:
            source_clock = ac3.at(decay_id)
            return source_clock
        if decay_id > last_clock:
            for i in range(last_clock + 1, decay_id + 1):
                source_clock += source_interval_ns(seed, i if history_rng else i & 0xFFFFFFFF, activity)
            last_clock = decay_id
        return source_clock

    def flush_chunk(zout: zipfile.ZipFile):
        nonlocal current_chunk_rows, current_chunk_start_decay, current_chunk_last_decay
        if not current_chunk_rows:
            return
        chunk_index = len(chunk_inventory) + 1
        name = f'output/listmode_chunks/chunk_{chunk_index:06d}.csv'
        data = make_csv_bytes(current_chunk_rows)
        # Encode measured CSV once on the owner. Only pre-electronics
        # chunks must be decoded again on the global electronics process.
        encoded = gzip.compress(data, compresslevel=1, mtime=0)
        zout.writestr(name, encoded, compress_type=zipfile.ZIP_STORED)
        chunk_inventory.append({
            'path': name,
            'encodedSha256': hashlib.sha256(encoded).hexdigest(),
            'startDecayId': int(current_chunk_start_decay),
            'lastDecayId': int(current_chunk_last_decay),
            'decayCount': int(current_chunk_last_decay - current_chunk_start_decay + 1),
            'rowCount': len(current_chunk_rows),
            **({'hm2MinPs':min(float(r['timestamp_ps']) for r in current_chunk_rows)}
               if (export_manifest.get('hm2') or {}).get('enabled') else {}),
            'byteLength': len(data),
            'sha256': hashlib.sha256(data).hexdigest()
        })
        stats['chunks'] += 1
        current_chunk_rows = []
        current_chunk_start_decay = None
        current_chunk_last_decay = None

    def add_rows_for_event(event_index: int, rows: List[dict], zout: zipfile.ZipFile):
        nonlocal current_chunk_start_decay, current_chunk_last_decay, current_chunk_rows
        decay_id = event_index + 1
        if current_chunk_start_decay is None:
            current_chunk_start_decay = decay_id
        current_chunk_last_decay = decay_id
        current_chunk_rows.extend(rows)
        decay_span = current_chunk_last_decay - current_chunk_start_decay + 1
        if len(current_chunk_rows) >= max_rows_per_chunk or decay_span >= max_events_per_chunk:
            flush_chunk(zout)

    def process_current(zout: zipfile.ZipFile):
        nonlocal event_hits, current_event
        if current_event is None:
            return
        stats['eventsWithHits'] += 1
        base_time = min(h.time for h in event_hits)
        rows = digitize_event(doc, export_manifest, stats, current_event, event_hits, source_time_for(current_event + 1), base_time, row_static)
        if ac3:
            rows = [r for r in rows if 0 <= float(r['timestamp_ps']) + ac3.start*1000 < receipt_ac3['durationSeconds']*1e12]
        if rows:
            stats['eventsWithSingles'] += 1
        stats['measuredSingles'] += len(rows)
        add_rows_for_event(current_event, rows, zout)
        event_hits = []

    with zipfile.ZipFile(output, 'x', compression=zipfile.ZIP_DEFLATED, compresslevel=1, allowZip64=True) as zout:
        with (directory / 'hits.csv').open('rb') as raw:
            text = io.TextIOWrapper(raw, encoding='utf-8', newline='')
            reader = csv.DictReader(text)
            if reader.fieldnames is None:
                fail('output/hits.csv is empty.')
            header = [h.lstrip('\ufeff') for h in reader.fieldnames]
            reader.fieldnames = header
            for key in REQUIRED_HIT_COLUMNS:
                if key not in header:
                    fail(f'output/hits.csv is missing required column {key}.')
            row_index = 0
            for row in reader:
                if not row:
                    continue
                h = Hit(
                    event=int(row['event_id']),
                    track_id=int(row['track_id']),
                    parent_id=int(row['parent_id']),
                    root_photon_id=(int(row['root_photon_id']) if row.get('root_photon_id') not in (None, '') else None),
                    copy_no=int(row['copy_no']),
                    axial_ring_copy=(int(row['axial_ring_copy_no']) if row.get('axial_ring_copy_no') not in (None, '') else None),
                    mini_block_copy=(int(row['mini_block_copy_no']) if row.get('mini_block_copy_no') not in (None, '') else None),
                    crystal_copy=(int(row['crystal_copy_no']) if row.get('crystal_copy_no') not in (None, '') else None),
                    detector_element_id=row.get('detector_element_id') or '',
                    particle=row['particle'],
                    process=row['process'],
                    time=float(row['time_ns']),
                    edep=float(row['edep_keV']),
                    x=float(row['x_mm']),
                    y=float(row['y_mm']),
                    z=float(row['z_mm']),
                    row_index=row_index,
                    reference_truth=reference_parse(row) if reference else None,
                )
                if reference and h.reference_truth is None:fail('Reference hit is missing interaction truth')
                if h.event < event_id_offset or h.event >= event_id_end:
                    fail(f'Invalid Geant4 hit event_id {h.event} at row {row_index + 2}; expected [{event_id_offset}, {event_id_end}).')
                if h.track_id < 1 or h.parent_id < 0 or not 0 <= h.copy_no < len(stats["blocks"]) or not math.isfinite(h.time) or not math.isfinite(h.edep) or not math.isfinite(h.x) or not math.isfinite(h.y) or not math.isfinite(h.z) or not (h.edep > 0):
                    fail(f'Invalid Geant4 hit row {row_index + 2}.')
                if doc.get('scanner', {}).get('geometry', {}).get('segmentation', {}).get('mode') == 'physical-crystals':
                    if h.axial_ring_copy is None or h.mini_block_copy is None or h.crystal_copy is None:
                        fail(f'Physical-crystal Geant4 hit row {row_index + 2} is missing its touchable hierarchy.')
                if current_event is not None and h.event < current_event:
                    fail('Geant4 hits are not ordered by event_id; this input cannot be streamed safely.')
                if current_event is not None and h.event != current_event:
                    process_current(zout)
                if current_event is None or h.event != current_event:
                    current_event = h.event
                event_hits.append(h)
                stats['rawHitRows'] += 1
                row_index += 1
                if progress and row_index % 65536 == 0:
                    progress(row_index, expected_hits)
        process_current(zout)
        flush_chunk(zout)
        if reference:
            with (directory / 'photon_truth.csv').open('rb') as stream:reference_copy(zout,inventory,'output/photon_truth.csv',stream)
        source_time_for(event_id_end)
        if stats['rawHitRows'] != expected_hits:
            fail(f'Run summary reports {expected_hits} hit rows but output/hits.csv contained {stats["rawHitRows"]}.')
        import_summary = {
            'kind': KIND,
            'version': VERSION,
            'createdAt': now_iso(),
            'eventsRequested': events_requested,
            'eventIdOffset': event_id_offset,
            'eventIdEnd': event_id_end,
            **({'historyRng':history_rng} if history_rng else {}),
            'sourceDurationNs': ac3.duration if ac3 else source_clock,
            **({'ac3StartNs':ac3.start,'ac3EndNs':ac3.end} if ac3 else {}),
            **({'sourceClockV346b':export_manifest['sourceClockV346b']} if export_manifest.get('sourceClockV346b') else {}),
            'timestampOrigin': 'shard-local' if event_id_offset else 'experiment-start',
            'rawHitRows': stats['rawHitRows'],
            'rawTracks': stats['rawTracks'],
            'depositionClusters': stats['depositionClusters'],
            'collapsedStepRows': stats['collapsedStepRows'],
            'readoutGroups': stats['readoutGroups'],
            'eventsWithHits': stats['eventsWithHits'],
            'eventsWithSingles': stats['eventsWithSingles'],
            'thresholdRejected': stats['thresholdRejected'],
            **({'crystalMapV347':crystal_receipt,'crystalRejectedV347':stats['crystalRejectedV347']} if crystal_receipt else {}),
            **({'electronicsPendingV347':True} if digitizer.get('rate') or digitizer.get('genericThroughput') else {}),
            'measuredSingles': stats['measuredSingles'],
            'chunks': stats['chunks'],
            **({'geant4Effects':reference} if export_manifest.get('geant4Effects') else {'referenceBenchmark':reference}),
            'timeNormalization': 'AC3 timed exponential source, conditional fixed count' if ac3 else 'Fixed-history reference: event-separated 1000 ns clock; not a physical acquisition duration.' if export_manifest.get('referenceBenchmark') else 'Per-event Geant4 nuclear-decay offset removed; chronological event times regenerated from canonical activity and source-clock RNG.',
            'digitizer': {
                'id': DIGITIZER_ID,
                'version': DIGITIZER_VERSION,
                'response': doc.get('scanner', {}).get('detector', {}).get('response'),
                'readout': doc.get('scanner', {}).get('detector', {}).get('readout'),
                'readoutModel': readout_definition(doc)
            }
        }

        header = {'run': run_summary, 'summary': import_summary, 'chunks': chunk_inventory,
                  'truth': next(entry for entry in inventory if entry['path'] == 'output/photon_truth.csv')}
        zout.writestr('shard.json', json.dumps(header, allow_nan=False))
