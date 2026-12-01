# PhysiCell-X MPI validation suite

To check MPI mesh face/Moore neighbors and global voxel IDs with AddressSanitizer and
UBSan, run `bash tests/mpi/run_mesh_neighbors_test.sh` from the repository root.
This standalone regression test reproduces the consortium's 125-by-125-by-1
mesh and checks 3D, singleton-axis, and uneven-partition cases. It constructs
each rank's mesh in-process without MPI initialization or an MPI launcher, and
builds in `/tmp` without changing simulation objects. Override `PHYSICELL_CPP`
to select a different MPI C++ compiler. Leak detection is disabled by default;
the test checks invalid memory accesses and neighbor correctness.

Run `bash tests/mpi/run_planar_numerics_test.sh` for numerical regression checks
with AddressSanitizer and UBSan. This checks fractional cell-distribution geometry,
uneven ownership, singleton axes, rectangular multisubstrate diffusion with decay,
and gradients across MPI interfaces, using one, two, and three ranks. Both the
blocking and AVX solvers are exercised, along with the serial 2D and 3D solvers.
It also verifies uneven-slab XML mesh coordinates and builds in `/tmp` without
changing simulation objects.

MPI gradient preparation is collective: call
`compute_all_gradient_vectors(world, cart_topo)` on every rank after changing the
field and before reading gradients at an MPI interface. The standard MPI mechanics
path does this when `calculate_gradients` is enabled. Custom code using lazy
gradient lookups must also prepare the current field collectively; a single-cell
lookup cannot safely initiate MPI communication.

Build and run the simulation correctness suite from the repository root with:

```bash
tests/mpi/run_all_tests.sh
```

The runner creates an isolated results directory under `/tmp` and prints its
location. It stops at the first failure. The `template` directory is not run
because it is development scaffolding rather than a test.

Console output contains only test metadata: test name and pass/fail status.
Complete output from each executable is stored under `logs/` in the
results directory. If a test fails, the runner prints the corresponding log
path.

Useful overrides:

```bash
JOBS=8 MPI_RANKS=2 tests/mpi/run_all_tests.sh
tests/mpi/run_all_tests.sh build
RESULTS_DIR=/path/to/results tests/mpi/run_all_tests.sh run
```

The suite checks:

- XML cell definitions and asymmetric-division probabilities on every rank;
- preservation of cell identity, kinematics, phenotype state, and custom data
  across `Cell::pack` / `unpack` communication;
- an analytical constant steady-state diffusion invariant across MPI boundaries;
- deterministic serial-versus-MPI mechanics trajectories;
- one-rank-versus-multi-rank MultiCellDS cell and field data;
- one-rank-versus-multi-rank deterministic phenotype integration.

The phenotype comparison reports paper-ready numerical equivalence metrics. It
requires identical cell IDs, types, viability, oncoprotein, and volume; a cell
position maximum error below 1 micrometre and RMSE below 0.25 micrometre; field
relative L2 error below 2%; internalized-substrate relative maximum error below
1%; and pressure maximum error below 0.1. Random cell orientation is excluded
because motility is disabled in this deterministic validation scenario.

The launch command defaults to `mpiexec`. Set `MPIEXEC` to another compatible
launcher when needed. Existing Slurm launch scripts remain available for large
benchmarks but are not used by this short correctness suite.
