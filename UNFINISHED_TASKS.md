# Unfinished tasks and the 1UBQ demo

The default Python command rebuilds the backbone (305 atoms for 1UBQ). With `--sidechains`, it rebuilds 602 heavy atoms. The following seven functions contain only `pass`. Blank Author cells mean no author is explicitly named beside that function; task prefixes and enclosing functions are not used to infer ownership.

| Task | Function | File | Author |
|---|---|---|---|
| J1 | `angular_error_deg(a, b, period=360.0)` | [function.py](pypulchra/function.py) |  |
| C2 | `pair_overlap_energy(coords_a, coords_b, cutoff)` | [clashes.py](pypulchra/clashes.py) |  |
| C3 | `icm_sweep(states, unary_costs, pairwise_costs)` | [clashes.py](pypulchra/clashes.py) |  |
| C4 | `compare_stage_metrics(before, after, atol=1e-10)` | [evaluate.py](pypulchra/evaluate.py) |  |
| T2 | `summarize_recovery(labels)` | [evaluate.py](pypulchra/evaluate.py) |  |
| T3 | `paired_metric_summary(before, after, atol=1e-10)` | [evaluate.py](pypulchra/evaluate.py) |  |
| T5 | `evaluate_chi1(reference_atoms, predicted_atoms, definitions, angle_fn, error_fn, tolerance=40.0)` | [evaluate.py](pypulchra/evaluate.py) |  |

The original task list also includes T1 `perturb_ca`, T4 `build_experiment_plan` and T7 `run_experiment_batch`. These functions and `experiment.py` are absent from this copy.

J7 `capture_candidate_trace` and the standalone `parse_heavy_atoms_library` are now implemented under Jimmy's task assignment.

## Evaluation functions added by Yitian

`function.py` now provides Y1 `match_atom_keys`, Y2 `coordinate_rmsd`, and Y3 `dihedral_degrees`. `evaluate.py` provides J2 `choose_oracle`, J3 `classify_selection`, I2 `evaluate_candidate_pool`, and the two I3 callbacks `evaluate_stages` and `evaluate_pools`.

The implementations retain Yitian Xiao's notebook signatures and author comments. Shared evaluation infrastructure and migrated tests are marked as AI-assisted. The separate I3 `run_one_protein` runner and T6 `run_c_reference` wrapper are outside the current scope. Use the existing `run.py` and `run_C.py` entry points. C7 is implemented in `reconstruct.py`; its availability does not establish parity with C.

Run `python -m pytest -q tests/test_evaluation.py` for the notebook cases and boundary checks. Native accuracy uses one backbone fit shared by backbone and side-chain atoms; Python/C parity uses no fit. Candidate scoring requires placed side-chain coordinates, stable candidate IDs, and an explicit pool scope.

## Integration dependencies

Jimmy's I1/I5 integration, J7 capture, heavy-atom reader and full-atom command are implemented. The added code and tests were developed with Codex assistance. Existing numerical implementations by the other members remain unchanged.

| Completed function | Purpose | Author |
|---|---|---|
| `parse_heavy_atoms_library` | Read the original C atom names in table order. | Jimmy |
| `build_descriptor` | Compute the three CA distance bins using Yitian's source-guided helpers. | Jimmy |
| `frame_for_residue` | Construct the side-chain axes from the original C formulas. | Jimmy |
| `assemble_selected_structure` | Join chosen side chains to the backbone without duplicating CA. | Jimmy |
| `capture_candidate_trace` | Collect each residue's candidates and selection from one run. | Jimmy |

`ReconstructionEngine` supplies the small `register_trace_sink` / `run` interface required by J7 and connects the real functions through I5. J4 records are passed to C7 using local coordinates; J7 exports placed coordinates for analysis. I1 keeps separate pre-selection and post-selection snapshots. The original backbone CLI still works, and `--sidechains` enables the full-atom path. I3/T6 execution wrappers remain excluded.

The first source comparison used 1UBQ, 108L_A and 10CW_A with CA optimization and correction off. Python was run with `--sidechains`; C was run with `-coz`. Chain labels were normalized for these single-chain inputs, and coordinates were compared without fitting.

| Protein | Matched heavy atoms | Side-chain RMSD (angstrom) | Largest side-chain difference (angstrom) |
|---|---:|---:|---:|
| 1UBQ | 602 | 0.000338 | 0.002236 |
| 108L_A | 1295 | 0.000436 | 0.006000 |
| 10CW_A | 1409 | 0.000291 | 0.001414 |

The tests also cover both ends of a segment, chain breaks, short-segment exclusions, Gly, empty J7 input, trace snapshots, and the CLI with CA optimization and C7 enabled. J7 passes the original Notebook check. These results cover the tested proteins and settings.

Remaining validation work: compare the team's C7 correction against C, run native-structure RMSD/Oracle evaluation across the chosen proteins, and finish the summary/chi1 functions above if they are needed for the report. The CA-only engine rejects `pdb_sg=True` because it has no reference side-chain centroid. PDBSG and the C5 fallback branch need separate source review. Yitian's existing evaluation callbacks remain available. C2/C3 toy optimization and model/noise extensions can remain deferred.

## Running the demo

Use the [README](README.md) for environment setup, commands for both implementations, CA optimization and the single-file example. The Python CLI takes a PDB file and an output filename. The C runner takes input and output directories. To run both at the same time, use two terminal tabs with the same working directory and environment.

Run `python -m pytest -q tests` to check the project. The integration test reads the PDB in `data/demo/Input/`. The Y7 test checks backbone coordinates against a [recorded reference structure](tests/fixtures/y7_1ubq_c_backbone.json), including checks for chain breaks, proline and terminal atoms.

## Python and C outputs for 1UBQ

The [Python run](data/demo/output/1ubq_backbone.pdb) with default settings and the [C run](data/demo/output/C/y7_1ubq_ca.pdb) with `-c` both preserve the input CA coordinates. C writes a blank chain field. For this single-chain input it corresponds to chain A. Atoms were matched by chain, residue number, insertion code, residue name and atom name, then compared in the input coordinate frame.

| Measure | Result |
|---|---:|
| Python backbone atoms | 305 |
| C atoms | 602, including 297 side-chain atoms |
| Matched backbone atoms | 305 of 305 |
| RMSD for 76 CA atoms | 0.000000 Å |
| RMSD for all matched backbone atoms | 0.00119 Å |
| Largest atom displacement | 0.005099 Å at GLN 2 O, chain A |

## Comparing C6 with the C optimizer

The six single-chain inputs were 1UBQ, 108L_A, 109L_A, 10CW_A, 6FSX_B and 2EAB_A. With optimization enabled, both implementations used the same number of iterations on each input (5 to 9). All 1,763 CA coordinates matched at the output PDB precision of 0.001 Å. With optimization disabled, both preserved the input CA coordinates.

The six-protein benchmark used an instrumented C build with coordinate preservation disabled and the `-sv` flags for backbone-only output and an iteration log. To run the optimizer with your own `pulchra` executable, follow the [C build instructions](README.md#build-pulchra-for-the-c-runner). The runner passes `-c` by default and omits it for `--optimize-ca`.

| 1UBQ measure | C6 off | C6 on |
|---|---:|---:|
| Python CA RMS displacement from input | 0.0000 Å | 0.0178 Å |
| Python vs. C CA RMSD | 0.0000 Å | 0.0000 Å |
| Python backbone RMSD from the experimental backbone | 0.4533 Å | 0.4232 Å |

RMSDs use the output PDB coordinates in the original frame. Optimization took six iterations and reduced the 1UBQ energy from 0.37002 to 0.00002. [Python optimized backbone](data/demo/output/1ubq_backbone_optimized.pdb) · [C optimized backbone](data/demo/output/C/1ubq_backbone_optimized.pdb)

Known limitation: exactly coincident consecutive CA atoms give the angle calculation a zero-length bond. The Python optimizer can return NaN coordinates with status `executed`. A scan of 10,000 PDB files in `data/Input/` found no such pair. The optimization comparison used only the six inputs listed above.
