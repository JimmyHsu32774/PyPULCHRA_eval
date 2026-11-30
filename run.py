"""Reconstruct a protein backbone from a CA PDB file."""

import argparse
from pathlib import Path

from pypulchra.function import read_ca_record, write_backbone_pdb
from pypulchra.library import parse_backbone_library, parse_rotomer_libraries
from pypulchra.reconstruct import run_reconstruction
from pypulchra.stages import ReconstructionEngine, keep_backbone, make_stages, skip_candidates, skip_correction

ROOT = Path(__file__).resolve().parent


# Written by Codex, small edit by Tiffay to add rotomer_libraries and reconstruct options
def run_backbone(input_path, output_path, optimize_ca=False, scope="retrieved_bins", pdb_sg=False):
    ca = read_ca_record(input_path)
    backbone_library = parse_backbone_library()
    rotomer_libraries = parse_rotomer_libraries()
    stages = make_stages(backbone_library, rotomer_libraries, skip_candidates, keep_backbone, skip_correction)
    options = {'optimize_ca': optimize_ca, 'scope': scope, 'pdb_sg': pdb_sg, 'correct_sidechains': False}
    result = run_reconstruction(ca, options, stages)
    if not result['backbone']['atom_keys']:
        raise ValueError('No segment has the five CA atoms needed to rebuild a backbone')
    write_backbone_pdb(output_path, result['backbone'])
    return result


# Written by Codex.
def run_full_atom(input_path, output_path, optimize_ca=False, correct_sidechains=False):
    ca = read_ca_record(input_path)
    engine = ReconstructionEngine()
    options = {'optimize_ca': optimize_ca, 'correct_sidechains': correct_sidechains}
    result = engine.run(ca, options, 'nearest_bin')
    write_backbone_pdb(output_path, result['corrected'])
    return result


# Written by Codex.
def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=['reconstruct'])
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--optimize-ca', action='store_true', help='Run C6 before rebuilding the backbone')
    parser.add_argument('--sidechains', action='store_true', help='Also rebuild side-chain heavy atoms')
    parser.add_argument('--correct-sidechains', action='store_true', help='Run the team\'s C7 correction')
    args = parser.parse_args()
    if args.correct_sidechains and not args.sidechains:
        parser.error('--correct-sidechains requires --sidechains')
    if args.sidechains:
        result = run_full_atom(args.input, args.output, args.optimize_ca, args.correct_sidechains)
        print(f"Wrote {len(result['corrected']['atom_keys'])} atoms to {args.output}")
        return
    result = run_backbone(args.input, args.output, args.optimize_ca)
    backbone = result['backbone']
    print(f"Wrote {len(backbone['atom_keys'])} backbone atoms to {args.output}")
    excluded = sum(row['status'] == 'excluded' for row in backbone['diagnostics'])
    if excluded:
        print(f"Excluded {excluded} residues in segments shorter than five CA atoms")


if __name__ == '__main__':
    main()
