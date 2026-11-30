from copy import deepcopy
import numpy as np

from .optimize import optimize_ca_stage
from .library import parse_backbone_library, parse_rotomer_libraries
from .reconstruct import (
    rebuild_backbone,
    retrieve_rotamers,
    place_candidate,
    select_original_candidate,
    correct_structure_stage,
    assemble_candidate_record,
    run_reconstruction,
    _extend_ca_trace,
    _trace_bins,
)


# Author: Jimmy
def _backbone_stage(library, ca_record, options, rebuild=rebuild_backbone):
    # only pass options that Y7 needs
    keys = ['include_ca', 'library_version', 'source_commit']
    backbone_options = {}
    for key in keys:
        if key in options:
            backbone_options[key] = options[key]
    return rebuild(ca_record, library, backbone_options)


# Author: Jimmy
def make_stages(backbone_library, candidates, select, correct,
                optimize=optimize_ca_stage, rebuild=rebuild_backbone):
    def run_backbone(ca_record, options):
        return _backbone_stage(backbone_library, ca_record, options, rebuild=rebuild)

    stages = {
        'optimize_ca': optimize,
        'backbone': run_backbone,
        'candidates': candidates,
        'select': select,
        'correct': correct,
    }
    return stages


# Author: Jimmy
def skip_candidates(ca, backbone, options):
    return []


# Author: Jimmy
def keep_backbone(backbone, pools, options):
    backbone['selected_candidate_ids'] = []
    backbone['stage_status'] = 'backbone_only'
    return backbone


# Author: Jimmy
def skip_correction(selected, pools, options):
    selected['stage_status'] = 'disabled'
    return selected


# Author: Jimmy
def _trace_stage(trace_sink, libraries, stage, options, **records):
    if 'source_version' in options:
        source_version = options['source_version']
    else:
        source_version = options.get('source_commit')

    lib_versions = {}
    for name in libraries:
        lib_versions[name] = libraries[name]['version']

    event = {
        'stage': stage,
        'options': options,
        'source_version': source_version,
        'library_versions': lib_versions,
    }
    for k, v in records.items():
        event[k] = v

    # copy it so later changes don't affect the trace
    trace_sink(deepcopy(event))


# Author: Jimmy
def _run_with_trace(stage, function, trace, *args):
    result = function(*args)
    if result is None:
        raise NotImplementedError(f'{stage} must return a result, including when disabled')
    options = args[-1]
    trace(stage, options, result=result)
    return result


# Author: Jimmy
def _candidate_adapter(implementations, library, trace, ca, backbone, options):
    pools = []

    rebuilt = set()
    for key in backbone['atom_keys']:
        rebuilt.add(tuple(key[:3]))

    for segment in ca['segments']:
        for row in segment:
            residue_key = tuple(ca['atom_keys'][row][:3])
            if residue_key not in rebuilt:
                continue

            name = ca['residue_names'][row]
            descriptor = implementations['build_descriptor'](ca, row, options)
            origin, axes = implementations['frame_for_residue'](ca, backbone, row, options)
            retrieved = implementations['retrieve_rotamers'](
                name, descriptor, library, options['scope']
            )
            trace('retrieval', options, residue_key=residue_key,
                  descriptor=descriptor, candidates=retrieved)

            candidates = []
            for entry in retrieved:
                candidate = deepcopy(entry)
                coords = implementations['place_candidate'](
                    candidate['local_coords'], origin, axes
                )
                candidate['global_coords'] = coords
                candidates.append(candidate)
                trace('placement', options, residue_key=residue_key, candidate=candidate)

            pool = {
                'residue_key': residue_key,
                'residue_name': name,
                'origin': deepcopy(origin),
                'axes': deepcopy(axes),
                'descriptor': descriptor,
                'scope': options['scope'],
                'candidates': candidates,
            }
            pools.append(pool)
            trace('candidates', options, **pool)

    return pools


# Author: Jimmy
def _selection_adapter(implementations, trace, backbone, pools, options):
    selected_pools = deepcopy(pools)
    selected_ids = []

    for pool in selected_pools:
        cands_copy = deepcopy(pool['candidates'])
        origin_info = {'origin': deepcopy(pool['origin'])}
        decision = implementations['select_original_candidate'](cands_copy, origin_info, options)

        if decision is None:
            raise NotImplementedError('C5 must return a selection decision')

        chosen = decision['selected_id']
        ids = []
        for candidate in pool['candidates']:
            ids.append(candidate['id'])

        if len(ids) == 0:
            if chosen is not None:
                raise ValueError('Selected candidate is outside the pool')
        else:
            if chosen not in ids:
                raise ValueError('Selected candidate is outside the pool')

        pool['selected_id'] = chosen
        pool['decision_trace'] = deepcopy(decision['decision_trace'])
        selected_ids.append(chosen)
        trace('selected', options, **pool)

    result = implementations['assemble_selected_structure'](
        deepcopy(backbone), selected_pools, list(selected_ids), options
    )
    result['selected_candidate_ids'] = selected_ids
    return result


# Author: Jimmy
def _correction_adapter(function, selected, pools, options):
    correction_pools = []
    for pool in pools:
        record = deepcopy(pool)
        extra = assemble_candidate_record(
            pool['residue_key'], pool['candidates'], pool['selected_id'], pool['scope']
        )
        record.update(extra)
        correction_pools.append(record)
    return function(selected, correction_pools, options)


# Task: I5
# Author: Jimmy
def make_stage_adapters(implementations, libraries, trace_sink):
    required = [
        'optimize_ca_stage',
        'rebuild_backbone',
        'retrieve_rotamers',
        'place_candidate',
        'select_original_candidate',
        'correct_structure_stage',
        'build_descriptor',
        'frame_for_residue',
        'assemble_selected_structure',
    ]
    for name in required:
        if name not in implementations or not callable(implementations[name]):
            raise ValueError(f'Missing implementation: {name}')

    for name in ['backbone', 'sidechain']:
        if name not in libraries or not libraries[name] or not libraries[name].get('version'):
            raise ValueError(f'Missing library: {name}')

    if not callable(trace_sink):
        raise ValueError('trace_sink must be callable')

    impls = implementations.copy()
    libs = libraries.copy()

    def trace(stage, options, **records):
        _trace_stage(trace_sink, libs, stage, options, **records)

    def candidate_stage(ca, backbone, options):
        return _candidate_adapter(impls, libs['sidechain'], trace, ca, backbone, options)

    def selection_stage(backbone, pools, options):
        return _selection_adapter(impls, trace, backbone, pools, options)

    def correction_stage(selected, pools, options):
        return _correction_adapter(impls['correct_structure_stage'], selected, pools, options)

    stages = make_stages(
        libs['backbone'],
        candidate_stage,
        selection_stage,
        correction_stage,
        optimize=impls['optimize_ca_stage'],
        rebuild=impls['rebuild_backbone'],
    )

    def wrap_with_trace(stage_name, fn):
        def wrapped(*args):
            return _run_with_trace(stage_name, fn, trace, *args)
        return wrapped

    for name in ['optimize_ca', 'backbone', 'correct']:
        stages[name] = wrap_with_trace(name, stages[name])

    return stages


# Author: Jimmy
def _residue_window(ca_record, row_index):
    # get CA[i-2:i+2] inside the segment
    for segment in ca_record['segments']:
        if row_index in segment:
            pos = segment.index(row_index)
            all_coords = np.asarray(ca_record['coords'])
            seg_coords = all_coords[segment]
            extended = _extend_ca_trace(seg_coords)
            return extended[pos:pos + 4]
    raise ValueError('CA row is not in a segment')


# Author: Jimmy
def build_descriptor(ca_record, row_index, options):
    window = _residue_window(ca_record, row_index)
    bins = _trace_bins(window)
    return list(bins[0])


# Author: Jimmy
def frame_for_residue(ca_record, backbone, row_index, options):
    window = _residue_window(ca_record, row_index)
    previous = window[1]
    current = window[2]
    following = window[3]

    axis1 = following - previous
    axis2 = np.cross(following - current, current - previous)
    axis3 = np.cross(axis1, axis2)

    axis1 = axis1 / np.linalg.norm(axis1)
    axis2 = axis2 / np.linalg.norm(axis2)
    axis3 = axis3 / np.linalg.norm(axis3)

    axes = np.column_stack((axis1, axis2, axis3))
    return current.copy(), axes


# Author: Jimmy
def assemble_selected_structure(backbone, pools, selected_ids, options):
    if len(pools) != len(selected_ids):
        raise ValueError('pools and selected_ids must have the same length')

    choices = {}
    for i in range(len(pools)):
        pool = pools[i]
        chosen = selected_ids[i]
        for candidate in pool['candidates']:
            if candidate['id'] == chosen:
                res_key = tuple(pool['residue_key'])
                choices[res_key] = candidate
                break

    result = deepcopy(backbone)
    keys = []
    names = []
    coords = []
    segments = []

    for segment in backbone['segments']:
        start = len(keys)
        for pos in range(len(segment)):
            row = segment[pos]
            key = tuple(backbone['atom_keys'][row])
            residue = key[:3]
            name = backbone['residue_names'][row]

            keys.append(key)
            names.append(name)
            coords.append(backbone['coords'][row])

            # check if this is the last atom of the residue
            is_last = False
            if pos == len(segment) - 1:
                is_last = True
            else:
                next_row = segment[pos + 1]
                next_key = backbone['atom_keys'][next_row]
                if tuple(next_key[:3]) != residue:
                    is_last = True

            if is_last and residue in choices:
                candidate = choices[residue]
                atom_names = candidate['atom_names']
                global_coords = candidate['global_coords']
                if len(atom_names) != len(global_coords):
                    raise ValueError('atom_names and global_coords length mismatch')
                for j in range(len(atom_names)):
                    keys.append(residue + (atom_names[j],))
                    names.append(name)
                    coords.append(global_coords[j])

        segments.append(list(range(start, len(keys))))

    result['atom_keys'] = keys
    result['residue_names'] = names
    result['coords'] = np.array(coords).reshape(-1, 3)
    result['segments'] = segments
    return result


class ReconstructionEngine:
    # Author: Jimmy
    def __init__(self):
        self.libraries = {
            'backbone': parse_backbone_library(),
            'sidechain': parse_rotomer_libraries(),
        }
        self.trace_sink = None

    # Author: Jimmy
    def register_trace_sink(self, sink):
        self.trace_sink = sink

    # Author: Jimmy
    def emit(self, event):
        if self.trace_sink is not None:
            self.trace_sink(event)

    # Author: Jimmy
    def run(self, ca_record, options, scope):
        opts = dict(options)
        if 'optimize_ca' not in opts:
            opts['optimize_ca'] = False
        if 'correct_sidechains' not in opts:
            opts['correct_sidechains'] = False
        if 'pdb_sg' not in opts:
            opts['pdb_sg'] = False
        if 'source_version' not in opts:
            opts['source_version'] = '23a3e4afc01ab48fe81e5d4a8d5902352d8f0977'
        opts['scope'] = scope

        if opts['pdb_sg']:
            raise ValueError('The CA-only runner does not supply PDBSG side-chain centroids')

        implementations = {
            'optimize_ca_stage': optimize_ca_stage,
            'rebuild_backbone': rebuild_backbone,
            'retrieve_rotamers': retrieve_rotamers,
            'place_candidate': place_candidate,
            'select_original_candidate': select_original_candidate,
            'correct_structure_stage': correct_structure_stage,
            'build_descriptor': build_descriptor,
            'frame_for_residue': frame_for_residue,
            'assemble_selected_structure': assemble_selected_structure,
        }
        stages = make_stage_adapters(implementations, self.libraries, self.emit)
        self.result = run_reconstruction(ca_record, opts, stages)
        return self.result
