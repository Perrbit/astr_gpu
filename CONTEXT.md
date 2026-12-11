# ASTR GPU Porting

This context defines the project language for migrating ASTR from CPU Fortran/MPI to CUDA Fortran while keeping numerical validation explicit.

## Language

**ASTR outer physical timestep**:
The simulation-time interval advanced by one complete fluid Runge-Kutta step. It is distinct from an internal chemistry substep, a statistical sampling interval, or a visualization output interval.
_Avoid_: Calling an output interval the fluid timestep, treating chemistry substep adaptation as outer-flow timestep control

**ASTR fluid timestep adaptation**:
The planned selection of changing outer physical timesteps from the evolving flow, separate from adaptive output cadence. A target estimated before advancing and an acceptance condition checked after advancing are different contracts.
_Avoid_: Claiming a chosen CFL target guarantees the CFL of all future RK states, interpreting adaptive product output as adaptive integration

**Core solver maintenance scope**:
The maintained production solver boundary, including CPU orchestration, accelerator execution, build entry points, and the validation evidence needed to change them safely. Peripheral experiments and auxiliary applications are outside this detailed documentation boundary.
_Avoid_: Whole-repository deep documentation, every example as a core module

**Curated architecture document**:
A human-audited explanation of responsibilities, ownership, and supported relationships in the core solver. It distinguishes confirmed current behavior from target architecture and is not generated directly from lexical call matches.
_Avoid_: Automatic architecture truth, undifferentiated current-and-future diagram

**Generated source inventory**:
A deterministic lexical index of source files, modules, declared procedures, imports, calls, includes, and build membership. It detects documentation drift but does not infer dynamic dispatch or replace architecture review.
_Avoid_: Complete semantic call graph, generated design decision

**Architecture view**:
A diagram and its evidence-bounded explanation at one declared time horizon. A current view contains implemented behavior; a target view contains planned, restricted, and deferred boundaries without presenting them as complete.
_Avoid_: Mixed implementation-roadmap diagram, unlabeled future capability

**First-stage acceptance boundary**:
The initial GPU validation target is Taylor-Green Vortex on one MPI rank and one GPU, with no species transport and no turbulence model. It is the boundary for proving CPU/GPU numerical equivalence before broader ASTR coverage.
_Avoid_: Full ASTR GPU port, complete GPU migration

**Explicit sixth-order central difference**:
The finite-difference derivative scheme for the first-stage GPU port is the explicit sixth-order central scheme. It does not solve compact finite-difference linear systems.
_Avoid_: Compact difference, tridiagonal derivative solve

**KEEP convection discretization**:
A coupled split-form discretization of mass, momentum and total-energy convection that preserves specified kinetic/internal-energy exchange relations. Its name alone does not imply exact discrete entropy conservation, positivity, or stable physical boundary closures.
_Avoid_: Calling an ordinary central derivative KEEP, treating every KEEP variant as the same numerical flux

**Original KEEP**:
The arithmetic-average KEEP formulation using cross-point kinetic-energy and pressure-work terms, distinct from pressure-equilibrium-preserving or revised entropy-preserving variants. Explicit and compact spatial realizations do not change that formula identity by themselves.
_Avoid_: Calling KEEP-PE original KEEP, claiming exact entropy conservation from the KEEP name

**KEEP-compact**:
A KEEP split-form spatial discretization using compact derivative operators. Compact spatial coupling is distinct from implicit time integration and from the treatment of physical boundary conditions.
_Avoid_: Calling an ordinary compact derivative KEEP-compact, assuming a periodic conservation result covers nonperiodic boundaries

**ME6-Opti viscous discretization**:
An optimized explicit sixth-order midpoint-based discretization of viscous flux derivatives, using dedicated midpoint reconstruction and a mixed-derivative penalty. It is distinct from KEEP convection and from filtering the conservative solution.
_Avoid_: Calling the mixed-derivative penalty a wall SAT, treating ME6-Opti as a mandatory part of KEEP

**Explicit tenth-order central filter**:
The filter scheme for the first-stage GPU port is the explicit tenth-order central filter. It does not solve compact filter linear systems.
_Avoid_: Compact filter, tridiagonal filter solve

**Rank-local compact operator**:
A compact spatial operator whose MPI interfaces are closed using known field values, leaving each rank with an independent local line system. It is not generally the same discrete operator as a globally coupled compact system.
_Avoid_: Globally coupled compact operator, calling every local array endpoint a physical boundary

**Eighth-order tridiagonal compact derivative**:
A centered first-derivative approximation with eighth-order Taylor accuracy on a uniform computational mesh, coupling three adjacent derivative unknowns with a radius-three function-value stencil. This order describes the spatial relation, not the accuracy of physical boundary closures, filtering, or time integration.
_Avoid_: Eighth-order time integration, assuming eighth-order physical boundary accuracy from the interior relation

**Globally coupled compact operator**:
A compact spatial operator whose interface unknowns remain coupled across MPI partitions within one global line system. Physical boundary closures and MPI partition interfaces are distinct parts of this operator.
_Avoid_: Independent rank-local solves, identifying GPU calculation tiles with MPI partitions

**Compact local subsystem solve**:
A solve within a globally coupled compact operator that expresses local unknowns in terms of the RHS and unresolved interface unknowns. It retains interface coupling rather than replacing it with an independent rank-local closure.
_Avoid_: Treating a local subsystem response as the final independent rank-local solution

**Two-level compact PCR**:
The target globally coupled compact solve separates local subsystem PCR from PCR on the reduced interface system across MPI ranks. It is distinct from device-local tiling of the rank-local compact operator.
_Avoid_: Calling a rank-local tiled solve a globally coupled solve, applying local closures and retained unknown coupling at the same MPI interface

**Compact operator workspace**:
Private device storage for compact-operator RHS and intermediate states, distinct from the authoritative flow arrays. Directional grouping changes this workspace layout rather than the identity or ownership of the flow state.
_Avoid_: A second authoritative flow state, interpreting a grouped workspace as a changed physical grid

**Periodic compact unknown set**:
The unique global nodal unknowns of a cyclic compact line system, with periodic endpoint replicas referring to the same unknown. Solver arrays may retain those replicas without enlarging the linear system.
_Avoid_: Counting periodic endpoint copies twice, removing endpoint storage to define a unique linear-system unknown

**Directional thread block**:
A CUDA thread block shape selected by derivative/filter direction: x uses `(512,1,1)`, y uses `(32,16,1)`, and z uses `(64,1,8)`.
_Avoid_: Universal 3D block, fixed `(8,8,8)` block

**First-stage conservative variable set**:
The first-stage GPU RHS covers only the five compressible-flow conservative variables: density, three momentum components, and total energy. Species, modal energy, chemistry, and turbulence equations are outside this boundary.
_Avoid_: Full `numq` coverage, chemistry-ready RHS

**Single-rank GPU validation**:
The first-stage validation runs on one MPI rank and one GPU. It validates GPU numerical kernels without cross-rank halo exchange.
_Avoid_: CUDA-aware MPI validation, multi-rank GPU acceptance

**Tiered numerical tolerance**:
The validation tolerance separates exact-like algebra/copy checks from stencil and time-integration checks. It is meant to expose logic errors without mistaking harmless floating-point ordering differences for porting failures.
_Avoid_: Universal `1e-14` tolerance

**Synchronous correctness kernel**:
A first-stage GPU kernel launch followed immediately by explicit synchronization and error checking. It prioritizes fault localization over throughput.
_Avoid_: Asynchronous performance launch

**Geometry-aware stencil path**:
The first-stage GPU derivative, convection, and diffusion path uses ASTR geometry arrays such as `dxi` and `jacob` rather than hard-coded uniform-grid spacings.
_Avoid_: Hard-coded TGV spacing, `dx/dy/dz`-only GPU path

**Detect-only crash check**:
A first-stage crash check that reports NaN, negative density, pressure, or temperature and stops the run. It does not repair the field.
_Avoid_: Crashfix, automatic field repair

**LF input contract**:
ASTR runtime input files use LF line endings so NVHPC does not read carriage returns as part of string tokens.
_Avoid_: CRLF input files, Windows line endings in runtime inputs

**Runtime GPU switch**:
`use_gpu` is a runtime input-file option that selects CPU or GPU execution inside a CUDA-capable binary. It is not a CMake or compiler option.
_Avoid_: `-DUSE_GPU`, compile-time `use_gpu`

**Native FP32 advancement**:
The proposed precision mode in which the authoritative flow state, RHS, Runge-Kutta state and admitted flow arithmetic use FP32. It is distinct from lowering only temporary workspace storage.
_Avoid_: Calling FP64 advancement with FP32 workspaces native FP32

**Build-selected numerical precision**:
An ASTR executable has one numerical precision selected when it is built from the shared source; a separately built executable provides the other precision. This choice is independent of selecting CPU or GPU execution at runtime.
_Avoid_: Changing an allocated array's type at runtime, treating the runtime GPU switch as the precision selector

**Strict FP32 numerical mode**:
The selected new-mode contract extends native FP32 advancement to numerical geometry, physical time, CFL, statistics and auxiliary numerical solves without FP64 numerical exceptions. FP64 execution-time measurement is outside that numerical contract and must not feed physical time or statistics; the existing FP64 solver remains a separate reference.
_Avoid_: FP32 storage with FP64 numerical initialization, undisclosed mixed-precision fallback, confusing execution time with simulation time

**Algorithm-consistent precision comparison**:
For the proposed native FP32 delivery, preserve the governing equations, discrete operators, boundary/filter rules, RK ordering and communication ownership across precision builds. Report numerical differences without a fixed FP32-versus-FP64 deviation ceiling. This does not require identical floating-point trajectories or remove finite/positive state, transfer identity and same-precision exact restart checks.
_Avoid_: Treating algorithm consistency as physical accuracy, changing a method to hide precision effects, applying this policy to existing FP64 acceptance

**Production chemistry backend**:
The chemistry implementation called by the ASTR production time loop. The first chemistry stage means the matched CPU and CUDA Fortran implementations of the fixed Kim-Jo/Park five-species two-temperature neutral-air model; it does not depend on the Cantera runtime.
_Avoid_: Arbitrary Cantera mechanism execution, host-side chemistry inside the GPU loop

**Cantera CPU reference backend**:
An optional independent validation tool for single-temperature thermodynamics, species reference energies, selected rates, and equilibrium checks. It is not the production chemistry backend and does not define the complete two-temperature kinetics or V-T relaxation oracle.
_Avoid_: Linking Cantera into the production CUDA executable, treating Cantera as a complete two-temperature oracle

**GPU chemistry equivalence oracle**:
The CPU Fortran FP64 production chemistry backend using the same fixed mechanism, thermodynamics, analytic Jacobian, and ROS2 algorithm as CUDA Fortran. It isolates porting differences but cannot expose an error shared by both production implementations.
_Avoid_: Calling CPU/GPU agreement independent chemistry validation, using the historical donor trajectory as the pass/fail reference

**Independent zero-dimensional chemistry oracle**:
A validation-only Python/SciPy driver that reads the versioned production mechanism data but independently implements the coupled two-temperature equations and integrates them with high-accuracy Radau or BDF. It tests trajectory, conservation, stiffness, and convergence without entering the production executable.
_Avoid_: Reusing the production ROS2 implementation, bypassing the generated-data drift test, treating Cantera as a complete two-temperature oracle

**Fixed air-five mechanism source**:
`chemMech/air5_kimjo12.json` is the only manually maintained source for the first mechanism, thermodynamics, and transport constants. A deterministic repository generator emits the shared Fortran compile-time module used by CPU and CUDA Fortran, while tests enforce byte-identical regeneration and a content hash. Runtime reports only the fixed mechanism identifier and version.
_Avoid_: Runtime mechanism parsing or MPI broadcast, duplicate hand-maintained CPU/GPU constants, printing SHA-256 at program startup, accepting arbitrary mechanisms in the first backend

**Air-five validation domain**:
The first authoritative zero-dimensional domain is 300 to 8000 K for translational and vibrational temperatures and `1e3` to `1e6` Pa. Representative states cover dissociation, near equilibrium, zero initial products, and translational-vibrational nonequilibrium. More extreme states test explicit rejection and finite failure behavior rather than physical accuracy.
_Avoid_: Claiming physical validation above 8000 K, treating range-stress states as accuracy passes, constructing an unnecessary full Cartesian state matrix, mixing nondimensional ASTR state with SI chemistry constants

**Scaled chemistry acceptance gate**:
Separate scale-aware tolerances govern thermodynamic round trips, analytic Jacobians, CPU/GPU source equivalence, matched ROS2 trajectories, independent Radau trajectories, conservation, and positivity. Accepted chemistry states are never repaired by clipping or renormalization, and any non-finite or continued failed solve is a hard failure.
_Avoid_: One tolerance for every chemistry quantity, relative-only checks near zero, loosening a gate to obtain a pass, calling CPU/GPU agreement independent validation

**Air-five case promotion ladder**:
The first reaction-flow path advances from a uniform reactor embedded in a periodic three-dimensional mesh, through frozen-chemistry quasi-one-dimensional transport, post-normal-shock relaxation, an extruded three-dimensional shock, high-temperature TGV, a laminar high-enthalpy flat plate, and finally finite-rate-air SBLI. Each level opens one new coupling boundary.
_Avoid_: Treating high-temperature TGV as chemistry physics validation, using fuel-flame cases with the neutral-air mechanism, opening a separate one-dimensional GPU solver, skipping transport isolation before SBLI

**Authoritative chemistry halo state**:
Multi-rank chemistry advances active solution nodes without communication inside adaptive substeps and exchanges only `q(1:11)` at required operator boundaries. Existing `qswap` semantics carry one duplicate interface plane plus `hm` exterior halo planes; all primitive, species, temperature, and property caches are rebuilt from conservative state. Global conservation uses cell-volume integration rather than duplicate node sums.
_Avoid_: Integrating exterior halos, exchanging derived chemistry caches, MPI inside cell-local ROS2 substeps, direct global sums over duplicate interface nodes, allowing one rank to exit while peers remain in MPI

**Chemistry performance authority**:
Local RTX 4000 Ada runs provide correctness, sanitizer, profiling, and capacity-preflight evidence only. Authoritative performance uses one rank per A800 over the fixed `256^3`, `384^3`, and `512^3` matrix with warmups, five-run stability, residency checks, and measured strong scaling. CPU speedup targets are frozen only after a correct baseline exists.
_Avoid_: Publishing local Ada FP64 speedup as production evidence, timing before correctness, inventing a speedup target before measurement, hiding run-to-run variation or adaptive-substep statistics

**Complete two-temperature total energy**:
The fifth flow conservative variable contains kinetic, translational-rotational, vibrational, and species formation energies. Vibrational modal energy is evolved separately to determine its share of the same total energy; an adiabatic constant-volume chemistry step conserves the fifth variable while updating species and modal energy and recovering both temperatures.
_Avoid_: Adding an explicit formation-energy source to an energy variable that already contains formation energy, treating modal energy as an additional copy of total energy

**Unfiltered first chemistry path**:
The first five-species two-temperature reaction-flow path requires `lfilter=f`. Existing full and scalar explicit-filter backends remain available for validated non-reacting cases, while reaction-flow filtering is deferred until a bounded correction can preserve species positivity, total mass, N/O elements, modal-energy admissibility, and complete total energy together.
_Avoid_: Filtering reactive species and then clipping or renormalizing them, treating a memory-saving scalar workspace as a positivity method

**Cell-local ROS2 chemistry solve**:
The first production chemistry integrator is an adaptive second-order L-stable Rosenbrock method over five species densities and one vibrational modal-energy variable. One CUDA thread owns one cell-local adaptive solve and its private fixed-size linear algebra; threads are scheduled in warps and are not permanently assigned to physical CUDA cores.
_Avoid_: Calling one thread one CUDA core, splitting reaction and V-T integration, treating register spill or adaptive warp divergence as already acceptable performance

**Chemistry terminal-candidate projection**:
A composition-only correction of an unaccepted final chemistry substep candidate. It enforces nonnegative species and the substep's elemental inventory without changing total energy or the candidate vibrational energy. The correction counts against the substep error budget before the candidate can be accepted.
_Avoid_: Repairing an already accepted state, clipping a Runge-Kutta stage, treating boundary extrapolation or transport fluxes as chemistry, repartitioning modal energy during a composition-only correction

**Reduced five-species two-temperature thermodynamics**:
The first chemistry backend uses an ideal neutral-air mixture with fixed translational-rotational degrees of freedom, harmonic-oscillator vibrational energy for N2/O2/NO, and fixed species formation energies. Translational temperature is recovered algebraically from complete total energy, while the shared vibrational temperature is boundedly inverted from modal energy and composition.
_Avoid_: NASA variable-heat-capacity thermodynamics, electronic excitation, rotational nonequilibrium, ions, electrons, claiming complete high-temperature-air coverage

**Reduced five-species laminar transport**:
The first reaction-flow transport closure uses Blottner species viscosity, Wilke mixture rules, modified-Eucken translational-rotational conductivity, Gupta binary fits, and correction-velocity mixture-averaged species diffusion. Species diffusion carries complete species enthalpy in total energy and vibrational energy in the modal equation, while the summed species mass flux is zero.
_Avoid_: Omitting formation energy from diffusive enthalpy, arbitrary small-denominator clipping, claiming Stefan-Maxwell/Soret/Dufour coverage

**Air-five C4 transport status**:
C4 keeps `q(1:11)` authoritative and resident on the GPU while applying fixed-air5 state conversion, convection, sixth-order explicit viscous/thermal/species diffusion, and fixed-width multi-rank halo exchange with `lfilter=f`. A zero-velocity, uniform-pressure/temperature composition wave independently requires density-weighted species variance to decrease while its mean is conserved. That gate exposed and corrected a shared CPU/GPU RHS sign error that equivalence and global conservation could not detect.
_Avoid_: Calling CPU/GPU agreement an independent diffusion-direction oracle, calling C4 reacting CFD, adding `div(Js)` when `Js=-rho*Ds*grad(Ys)`, bypassing the composition-wave variance gate

**Constrained chemistry Jacobian**:
The production ROS2 Jacobian differentiates the coupled reaction and V-T source at fixed density, momentum, and complete total energy, including the induced translational- and vibrational-temperature derivatives. A scale-aware centered finite-difference Jacobian is a CPU-only derivative oracle.
Strictly positive interior states use the centered oracle. Exact-zero species lie on the boundary of the admissible composition domain and use an admissible second-order one-sided directional derivative with Richardson extrapolation under the same tolerance. This boundary acceptance semantics was approved for Phase C0 on 2026-09-14.
_Avoid_: Negative-species perturbations, frozen-temperature Jacobian, production GPU finite-difference Jacobian, validating one shared analytic implementation against itself

**Unified two-temperature conservative state**:
The five-species model stores flow conservation, all species densities, and vibrational modal energy in one indexed conservative state. The authoritative modal energy is the modal component of that state; vibrational temperature is a reconstructable thermodynamic cache rather than a second conserved value.
_Avoid_: Separate authoritative `Ev/Evrhs/Evsave` evolution, independently checkpointing a derived vibrational temperature

**Host-staged halo buffer**:
The first multi-rank GPU halo-exchange baseline. Each rank packs device halo data into a GPU buffer, copies only that halo buffer to host, exchanges host halo buffers with MPI, copies the received halo buffer back to device, and unpacks it into device halo cells. It keeps full field variables resident on GPU while avoiding CUDA-aware or HIP-aware MPI as a first dependency.
_Avoid_: Full-field D2H halo bridge, mandatory CUDA-aware MPI, device-MPI-only baseline

**GPU validation slab decomposition**:
The first multi-rank GPU validation topology for two available GPUs: two MPI ranks with one rank bound to one GPU, decomposed as `isize=2, jsize=1, ksize=1` for 3D TGV. It intentionally allows a 1D slab decomposition even though the legacy CPU 3D auto-decomposition prefers all three directions to have more than one rank.
_Avoid_: Requiring `2x2x2` for first multi-rank validation, treating two-GPU TGV as impossible

**Validation-controlled topology override**:
The first multi-rank validation may override the legacy 3D MPI auto-decomposition through an explicit validation control such as `ASTR_FORCE_MPI_TOPOLOGY=2,1,1`. This lets CPU and GPU validation runs use the same `2x1x1` topology while leaving default CPU decomposition behavior unchanged.
_Avoid_: `use_gpu`-only topology override, changing CPU default decomposition behavior, comparing different CPU/GPU topologies

**Node-local GPU binding**:
The first multi-rank GPU device-selection policy. Each MPI rank computes its node-local rank with a shared-memory MPI communicator and selects `device_id = mod(node_local_rank, visible_device_count)`. The first two-rank validation requires two visible GPUs and does not silently oversubscribe one GPU.
_Avoid_: Global-rank GPU binding, input-file GPU maps, silent multi-rank single-GPU oversubscription

**Single-node two-GPU validation**:
The first multi-rank GPU validation environment. It runs exactly two MPI ranks on one physical node with two visible GPUs, using node-local GPU binding and `2x1x1` slab decomposition. Cross-node GPU validation is a later extension and is not part of the first multi-rank acceptance target.
_Avoid_: Multi-node first validation, cross-node launcher assumptions

**Conservative-only halo exchange**:
The first multi-rank GPU halo exchange transfers only `q_d(1:5)` halo data. Primitive halo fields (`rho_d`, `vel_d`, `prs_d`, `tmp_d`) are refreshed on the GPU after unpacking `q_d`, rather than exchanged directly.
_Avoid_: Exchanging primitive halo fields, duplicating `q` and primitive communication

**Qswap-compatible halo exchange**:
The first multi-rank GPU halo exchange matches CPU `parallel:qswap`. Each exchanged direction transports `hm+1` layers of `q_d(1:5)`: `hm` layers fill the exterior halo and the extra interface plane synchronizes/averages duplicate periodic or rank-interface planes. Primitive halo fields are refreshed on GPU after unpacking.
_Avoid_: Exchanging only `hm` layers for `qswap`, skipping interface-plane averaging, treating halo exchange as plain endpoint copy

**Physical-face stencil gating**:
Selection of a physical boundary closure based on actual domain ownership rather than the end of a rank-local array. Physical endpoint stencils or explicitly constructed physical ghost states are distinct from interior stencils supplied by MPI halo data.
_Avoid_: Treating every local array endpoint as a physical face, requiring a physical closure to be low order, applying physical closures at internal MPI interfaces

**ASTR smooth-boundary accuracy target**:
The accepted redesign target requires at least sixth-order spatial accuracy of boundary and adjacent interior derivatives and the final spatial RHS for smooth solutions with inactive nonlinear limiting. Shock- or admissibility-limiter activation may reduce order locally and must be recorded separately; stability remains an independent acceptance requirement.
_Avoid_: Inferring RHS order from interface reconstruction order alone, requiring sixth-order accuracy across a shock, equating a spatial accuracy target with achieved stability or RK time accuracy

**ASTR boundary closure strip**:
The physical boundary nodes and adjacent interior nodes whose discrete updates depend on a boundary-specific closure or transition. Its extent follows the combined operator, not the number of allocated ghost layers or the GPU execution tile.
_Avoid_: Checking only the boundary row, equating the closure strip with MPI halo width, excluding smooth transition nodes from the maximum error

**ASTR physical ghost state**:
A numerical state extension outside the physical domain consumed by an identified boundary operator. It differs from MPI halo data representing a neighboring subdomain and from an analytic exterior reference that need not be stored in the flow array.
_Avoid_: Treating allocated ghost space as initialized physical data, identifying a GRCBC reference point with a populated ghost cell

**ASTR boundary filter accuracy target**:
The accepted redesign target of at least sixth-order smooth accuracy for one application of the boundary filter map. It does not by itself guarantee sixth-order spatial convergence of time advancement with repeated filtering.
_Avoid_: Interpreting an unchanged boundary node as a zeroth-order error, replacing the single-map target with an unapproved full-time-integration requirement

**Dataswap-compatible filter halo**:
The explicit filter path uses `dataswap` semantics rather than `qswap` semantics. It exchanges or locally refreshes exactly `hm` halo layers and does not average duplicate endpoint planes. In single-rank homogeneous y/z directions, GPU refreshes local halos for the ping-pong filter arrays before launching the same halo stencil kernels used after MPI filter exchange. In single-rank y/z zeroextrap slices, GPU preserves the physical-direction exterior halo values required by CPU `filterq` rather than inventing one-sided filter stencils.
_Avoid_: Reusing qswap endpoint averaging for filter halos, mapping endpoint index `n` to `0` inside filter stencils, treating local periodic filter handling as a different numerical operator from MPI filter handling, replacing CPU explicit center-filter semantics with one-sided physical-boundary filters

**Optional single-work-array filter path**:
The validated full-variable ping-pong explicit-filter implementation remains the default and fallback. A future memory-saving option may reuse one scalar 3-D work array across `numq` conservative variables, reducing temporary filter storage from one full `numq` field set to one scalar field. This option must preserve the same tenth-order explicit center-filter coefficients, CPU `filterq` timing, dataswap-compatible `hm` halo semantics, and old-GPU/full-ping-pong versus new-GPU/work-array validation. It is not a direct in-place overwrite scheme and not a replacement for the current ping-pong path.
_Avoid_: Removing the validated ping-pong path, claiming the work-array path is faster before profiling, doing unsafe in-place stencil overwrite across GPU blocks or MPI faces

**Blocking staged halo exchange**:
The first multi-rank GPU communication implementation uses blocking `MPI_Sendrecv` on host-staged halo buffers, in the same directional order as CPU `parallel:qswap`. Nonblocking MPI, overlap, and device-aware MPI are later performance backends behind the same halo-exchange interface.
_Avoid_: First implementation based on overlap, mandatory CUDA-aware MPI, changing main-loop semantics for performance

**Private GPU halo MPI tags**:
The GPU halo exchange uses a fixed private MPI tag range instead of modifying `parallel:mpitag`. This keeps GPU communication local to the halo module and avoids collisions with CPU-side communication state.
_Avoid_: Reusing and mutating global `mpitag` inside GPU halo exchange

**CPU-aligned exchange cadence**:
The multi-rank GPU path follows the CPU `mainloop:time_integration_rk` exchange cadence. For TGV, each RK substep performs qswap-compatible halo exchange after filter/boundary handling and before `gradcal`/RHS assembly. There is no extra final halo exchange at the end of the RK step unless a later CPU-owned output boundary explicitly needs synchronized host data.
_Avoid_: One exchange per outer time step, unconditional final exchange after RK update

**CPU bug decision gate**:
When GPU porting exposes a clear CPU design bug or numerically invalid CPU behavior, the GPU implementation must not automatically reproduce that behavior as the long-term semantics. The issue should be reported to the user for an explicit human decision first: either fix the CPU oracle/common path, temporarily compatibility-match the CPU behavior behind a documented validation gate, or reject/defer that case. This applies especially to stale halo usage, missing boundary closures, invalid active ranges, non-taken expressions that still evaluate invalid arithmetic, and boundary-condition branches whose active code contradicts the intended physics.
_Avoid_: Silently porting known CPU bugs, treating CPU/GPU agreement with an invalid CPU oracle as correctness, hiding CPU fixes inside GPU-only logic

**Global GPU statistic reduction**:
The multi-rank GPU statistics path computes local numerator sums on each GPU, copies only scalar or partial-sum data to host, applies MPI global reduction, and lets the I/O rank write native `flowstate.dat`. Per-rank local averages are not valid global diagnostics.
_Avoid_: Each rank writing local `flowstate.dat`, averaging already-normalized rank values, device-aware reduction as the first baseline

**Same-topology CPU/GPU validation**:
The first multi-rank GPU acceptance comparison uses CPU and GPU runs with the same MPI rank count and decomposition, starting with `mpirun -np 2` and `2x1x1`. Single-rank CPU output may be recorded as reference context but is not the primary pass/fail oracle for multi-rank GPU correctness.
_Avoid_: Comparing multi-rank GPU directly against single-rank CPU as the primary acceptance test

**Multi-rank first-stage physics boundary**:
The first multi-rank GPU validation keeps the same physics boundary as the single-rank acceptance path: TGV, homogeneous periodic directions, `numq=5`, no immersed boundary, no species transport, no turbulence model, and no chemistry. It validates cross-rank stencil correctness before expanding physical models.
_Avoid_: Opening boundary-condition, species, turbulence, chemistry, or immersed-boundary paths during first multi-rank validation

**Topology-general halo exchange**:
The multi-rank GPU halo exchange interface is designed for x, y, and z directions even when the first two-GPU validation only exercises `2x1x1`. Each direction chooses MPI exchange when the corresponding rank count is greater than one, otherwise local homogeneous periodic handling is used.
_Avoid_: X-only exchange APIs, two-GPU-only naming, validation topology baked into module names

**Backend-neutral GPU facade**:
The first multi-rank implementation may use CUDA Fortran internally, but the public GPU facade and module names should stay backend-neutral. This leaves room for future HIP/DCU backends without changing `src/` call sites.
_Avoid_: CUDA-specific public routine names, TGV/two-GPU topology baked into facade names

**Full-GPU migration architecture**:
The long-term ASTR GPU migration boundary in which CPU `src/` keeps orchestration, runtime input, output, and case lifecycle responsibilities while GPU backend implementations own resident compute-loop data, kernels, halo exchange, and reductions behind backend-neutral facades.
_Avoid_: CUDA-only source architecture, rewriting `src/` around CUDA Fortran internals, treating the TGV backend as the full architecture

**GPU-authoritative compute loop**:
The full-GPU migration data-ownership rule that resident compute-loop fields are authoritative on the GPU between initialization and explicit CPU-owned output/control boundaries. Whole-field CPU/GPU transfers are allowed at initialization and output/checkpoint boundaries, while per-kernel or per-module whole-field round trips are outside the architecture.
_Avoid_: CPU-authoritative GPU acceleration, per-kernel full-field D2H/H2D bridge, treating host arrays as the live compute state during GPU execution

**HaloTransport backend**:
A replaceable GPU halo-communication backend behind the same halo-exchange semantics. The current baseline is host-staged blocking MPI; later backends may use nonblocking host-staged MPI, pinned host buffers, CUDA-aware MPI, HIP-aware MPI, or multi-node topology-aware transport without changing CPU orchestration call sites.
_Avoid_: Hard-wired CUDA-aware MPI, embedding transport policy in solver kernels, treating host-staged MPI as the only architecture

**Full-GPU module expansion order**:
The full ASTR GPU migration order that first stabilizes the backend-neutral architecture and non-reacting flow path, then expands to species transport, turbulence models, chemistry, and immersed-boundary support. This keeps high-complexity physics from driving the architecture before resident data ownership, halo transport, and validation contracts are stable.
_Avoid_: Chemistry-first GPU migration, immersed-boundary-first migration, adding all physics models before the GPU architecture skeleton is stable

**Deferred turbulence-model phase**:
RANS/LES turbulence models are deliberately out of scope for the current GPU migration track. GPU execution should continue to accept only `turbmode='none'`; non-`none` turbulence modes remain explicit rejects unless the turbulence phase is reopened.
_Avoid_: Accidental RANS/LES support claims, treating shock-boundary-layer work as turbulence-model support, weakening the `turbmode='none'` gate

**Combustion GPU target**:
The fixed-air5 GPU track now includes resident species-bearing conservative variables, unfiltered species/`Ev` convection and diffusion, and multi-rank halo ownership. Its chemistry source and ROS2 integrator have separate CPU/GPU gates, but C5 Strang coupling has not yet connected them to the CFD time loop. Cantera remains an optional CPU reference rather than the production backend.
_Avoid_: Calling C4 reacting CFD, treating `srccomb` as a drop-in GPU kernel, generalizing the fixed-air5 layout to arbitrary mechanisms, enabling filtered reaction flow before a conservation and positivity contract

**Fixed-air5 versus generic species transport**:
The fixed five-species, two-temperature air layout is the only admitted `num_species > 0` GPU path. C4 validates its resident `numq=11` state, no-reaction convection/diffusion, and fixed-halo transport. Arbitrary species counts, runtime mechanisms, and fuel chemistry remain explicit rejects.
_Avoid_: Treating fixed-air5 C4 as generic species support, reopening arbitrary layouts by weakening the runtime gate, requiring generic species support before continuing the fixed-air5 C5 path

**Shock/SBLI GPU target**:
The future shock and shock-boundary-layer GPU track covers shock-capable numerical formats, shock sensors, shock-region filtering or added dissipation, and inlet/outlet/sponge/high-speed wall boundaries for laminar or DNS-like cases with `turbmode='none'`.
_Avoid_: Mixing this with RANS/LES support, using current explicit central-filter validation as shock-capturing validation, treating compact schemes as reopened

**Phase S2-A0 oblique-shock HBL compatibility gate**:
The first S2 slice is a controlled CPU/GPU equivalence gate, not a resolved physical SBLI validation. `tests/gpu_validation/run_s2_hbl_oblique_shock_compare.sh` keeps the S1 Mach-5 Sutherland flat-plate contract, initializes from `ninit=3`, and overlays an analytic perfect-gas oblique shock on the x-varying compressible Blasius HDF field. The overlay updates `rho,T,u,v` consistently so CPU pressure reconstruction from `rho*T` is closed. The `64x64x8` one- and two-step smoke gates pass at `1e-10`; the two-step smoke has `q5 L_inf=8.8818e-16`. The default `192x192x8` two-step gate passes for NP=1, NP=2 x/y/z, NP=4 xy/xz/yz, and NP=8 `2x2x2`; z-decomposed cases use `KM=16`, all MPI runs retain `q5 L_inf=1.3323e-15`, and `run_s2_hbl_oblique_shock_mpirank_matrix.sh` captures the matrix plus NP=1/NP=8 `MAXSTEP=20` long subset. The long subset passes with `q5 L_inf=3.3307e-15` and max stats diff `1.2062e-12`; optional `RUN_STRESS=t MAXSTEP_STRESS=100` passes NP=1 and NP=8 with `q5 L_inf=5.7732e-15` and max stats diff `1.2217e-12`. This gate exposed a GPU `bctype=21` outlet bug: CPU extrapolates sound speed directly, while GPU previously computed `sqrt(extrapolate(T))/Mach`; `outflow_x_kernel` now matches CPU `extrapolate(sos(T1),sos(T2))`.
_Avoid_: Calling S2-A0 a physical SBLI validation, enabling RANS/LES, claiming characteristic farfield/inflow standardization, or treating the 64-grid smoke as mesh/time convergence

**Phase S2-B1 inlet-sustained compressed-layer gate**:
`inletprofile` now accepts a backward-compatible optional fifth `pressure` column when the first profile line contains `pressure=provided`. With `density=provided pressure=provided`, it preserves file density and pressure but stops if `rho*T/(gamma*Mach^2)` is inconsistent with the pressure column. `tests/gpu_validation/run_s2_hbl_inlet_sustained_shock_compare.sh` reuses the S2-A0 driver with `PROFILE_OBLIQUE_SHOCK=t`, `PROFILE_PRESSURE_MODE=provided`, and a shock line entering at the inlet, so the upper inlet profile continuously injects the compressed post-shock state. This is still a boundary-forced compatibility gate, not full physical SBLI. The `64x64x8` two-step smoke passes with `q5 L_inf=8.8818e-16`; the default `192x192x8` NP=1 two-step gate passes with `q5 L_inf=1.3323e-15` and max stats diff `7.8382e-13`. The two-step `192x192x8` core MPI matrix also passes for NP=2 x/y/z, NP=4 xy/xz/yz, and NP=8 `2x2x2`; z-decomposed cases use `KM=16`, all runs retain `q5 L_inf=1.3323e-15`, and the largest statistics difference is the NP=2 z-slab `massflux=1.2244e-12`.
_Avoid_: Treating sustained profile compression as a characteristic shock generator, claiming mesh/time convergence, or applying pressure-provided profiles without EOS consistency checks

**Phase S2-C characteristic SBLI design**:
The next SBLI architecture step is documented in `documents/ASTR_S2_SBLI_CHARACTERISTIC_DESIGN.md`. Maintainer feedback is that farfield/NSCBC behavior varies strongly by case, so the near-term GPU route should not be blocked by the CPU `farfield_nscbc` unconditional acoustic overwrite question. Keep the simplest already validated boundary contract for the first common-path gate, then couple the existing Ducros sensor and selective-Roe reconstruction into the HBL/SBLI setup. S2-C1 characteristic profile inflow and S2-C2 upper-y farfield remain later case-specific branches; the immediate implementation target is S2-C3, using S2-B1/simple boundaries plus rankwise sensor/mask and field/statistics validation. The physical SBLI target rule for future true characteristic boundaries remains incoming-wave-only correction, but it is no longer the next implementation dependency.
_Avoid_: Letting farfield/NSCBC policy block the common shock-format path, combining characteristic inflow, upper farfield, selective Roe, outlet NSCBC, and sponge in one first gate, treating simple-boundary S2-C3 as full physical SBLI validation

**Phase S2-C3 selective-Roe HBL status**:
S2-C3 now has a CUDA path for `flowtype=bl`, `543e/643e`, `lchardecomp=t`, `lfilter=f`, `diffterm=f`, simple `11,prof/21/41/51` boundaries, and pressure-provided sustained compressed inlet profiles. GPU adds xy-physical characteristic flux/RHS kernels, y-physical MP7/SUW3/MP5 degradation inside the characteristic reconstruction path, and CPU-compatible `npdci/npdcj` shock-sensor boundary clamping. `run_s2_hbl_selective_roe_s2c3_compare.sh` is the regression entry. The enabled topology set is NP=1, all NP=2 slabs, all NP=4 two-axis slabs (`2x2x1`, `2x1x2`, `1x2x2`), and NP=8 `2x2x2`. The `64x64x16` z-decomposed gates keep local `km=8>=hm`; every one- and three-step CPU/GPU field comparison passes at `1e-10`, with final `q5 L_inf=8.88e-16` for the combined NP=4 and NP=8 gates. The `64x64x8` NP=1 and `64x64x16` NP=8 `2x2x2` 20-step gates pass with final `q5 L_inf=2.00e-15` and `1.33e-15`; their 100-step gates pass with `3.33e-15` and `4.88e-15`. Root cause: the characteristic vector Steger-Warming split periodized `jacob_d` indices even when its stencil read exchanged physical/MPI geometry halos; its scalar counterpart already used direct halo indices. Direct halo geometry access restores CPU/GPU y-interface flux agreement.
_Avoid_: Treating this topology-complete simple-boundary equivalence matrix as physical SBLI validation, treating full physical-y sensor dumps as a clean oracle near CPU halo-history-dependent physical boundaries, enabling diffusion/filter/NSCBC/farfield/sponge in this gate

**Phase S2-C3-S x-max sponge status**:
The existing device-resident x-max `layer` sponge is now coupled to the C3 simple-boundary selective-Roe path under a separate, narrow capability predicate. It is intentionally not S2-C4/C5: it retains `11,prof/21/41/51`, avoids characteristic inlet/farfield policy, and only permits positive `spg_im` with all other sponge extents zero. GPU preserves CPU ordering after every RK substage: q halo exchange, two-kernel `qwork_d` sponge ping-pong, explicit synchronization, then primitive refresh. `run_s2_hbl_selective_roe_s2c3_sponge_compare.sh` validates `SPONGE_IM=16`; NP=1 `64x64x8` and NP=8 `2x2x2` `64x64x16` both pass 1, 20, and 100 steps at `1e-10`. Final 100-step `q5 L_inf` is `7.55e-15` for NP=1 and `8.66e-15` for NP=8.
_Avoid_: Claiming characteristic-boundary or physical-SBLI behavior, enabling y/z/circular sponge, or allowing unvalidated NP=2/4 sponge topology combinations

**Shock-format readiness gate**:
S0-A1 is a non-reacting, no-wall shock-format gate that isolates explicit upwind reconstruction, flux splitting, and shock-format RHS behavior before opening sponge, inlet/outlet, high-speed wall, or full SBLI coupling. It uses a forced 3D extruded Sod case via `sodini`: x contains the discontinuity and y/z are uniform thin directions. `examples/sod/datin/input.sod` is not trusted as-is because it declares `flowtype=shuosher`, uses a 1D grid, compact upwind, and characteristic decomposition. The controlled porting-equivalence gate uses `GRID=200,8,8`, periodic x/y/z, `deltat=5.d-4`, `maxstep=20`, `conschm='543e'`, `difschm='643e'`, `lchardecomp=.false.`, `diffterm=f`, and `lfilter=f`. S0-A1 (`recon_schem=-1`), S0-A2 (`recon_schem=1`, WENO7), and S0-A3 (`recon_schem=3`, MP7) are explicitly single rank. All three pass 20-step CPU/GPU statistics and fields at `1e-10`; WENO7 and MP7 share generic explicit-reconstruction kernels and one scalar `flux_work_d`. The separate `GRID=800,5,5`, `deltat=5.d-4`, `maxstep=400` exact-solution gate passes unchanged finite thresholds for both WENO7 and MP7. WENO7 measured maximum smooth `L1/L2/Linf=7.1864e-4/4.0087e-3/4.6338e-2`, bound violation `1.3889e-2`, contact/shock thickness `2.9780/2.1989` cells, and position error `0.7527` cells. MP7 measured `7.2439e-4/4.1951e-3/4.8797e-2`, `8.5021e-3`, `2.9496/1.6939` cells, and `0.7272` cells. MP7 is sharper on this shock but is not uniformly lower-error in smooth regions. S0-A4 is a single-rank sensor-only gate using forced-3D Shu-Osher because initial Sod velocity produces an all-zero Ducros factor. S0-A5 extends it to `NP=2 TOPOLOGY=2,1,1`: `ASTR_SHUOSHER_SHOCK_X=0.d0` places the test jump beside the x-slab interface, and raw `ssf` is exchanged through the generic `hm`-layer field transport before mask expansion. The merged CPU/GPU raw field passes at `L_inf=1.1102e-16`, the 1944-node mask matches exactly, and two-rank memcheck passes with MPI CUDA probing disabled. S0-A6 then consumes the same mask at `NP=1`: sensor-active interfaces use Roe projection, MP7 characteristic reconstruction, and conservative back projection, while smooth interfaces retain physical-space MP7. The one-step field gate gives `q5 L_inf=4.4409e-16`, the three-step gate `1.4211e-14`, and memcheck passes. Its prescribed 512-thread x kernel uses an NVHPC 128-register cap. Caching one five-component Steger-Warming split for each original positive and negative stencil point reduces x/y/z characteristic flux means by `1.93x/2.52x/2.74x` without a global field, kernel, or new synchronization; it remains a periodic selective-Roe result only. S0-A7/A8/A9 validate x/y/z two-rank characteristic decompositions, and S0-A10 validates the combined `2x2x2` topology with rankwise y/z mask ownership. S0-B owns outlet, sponge, NSCBC, and other open-boundary treatment. Compact upwind, physical-boundary MP5 fallback, MP-LD coupling, diffusion, and filtering remain unsupported in the completed shock slices.
_Avoid_: Starting Phase S with full SBLI, diagnosing wall/sponge/stability issues before the shock format itself is validated, using the current `input.sod` without correcting/overriding its flowtype, reopening compact schemes in the shock gate, treating CPU/GPU agreement alone as exact-solution accuracy, treating MP7's sharper shock as uniformly better accuracy, treating physical-boundary MP5 or multi-rank support beyond the documented S0-A5 x-slab gate as completed, using a 3-D validation dimension smaller than `hm=5`, evaluating the periodic-boundary Riemann problem as part of the central Sod oracle, enabling diffusion/filtering in these gates, describing periodic `recon_schem=1` as WENO5, treating the S0-A4/A5 validation side path as characteristic reconstruction

**CPU-owned output boundary**:
The full-GPU migration boundary where HDF5 flowfield output, checkpoint/restart files, slice/list/monitor output, and controller reload remain CPU-owned operations. GPU execution may perform whole-field D2H at these explicit boundaries without violating the GPU-authoritative compute-loop rule.
_Avoid_: Treating HDF5/checkpoint GPU writing as a near-term compute migration requirement, counting output-boundary D2H as per-kernel data residency failure

**Layered GPU validation matrix**:
The full-GPU migration validation strategy that separates build/runtime contracts, module equivalence, time integration, multi-rank correctness, performance/residency profiling, and physics-expansion cases. Each layer uses an explicit oracle such as same-topology CPU/GPU statistics, field comparison at output boundaries, single-rank versus multi-rank GPU statistics, or Nsight transfer budgets.
_Avoid_: Ad hoc validation commands, comparing different topologies as the primary oracle, treating one successful run as full architecture acceptance

**Full-GPU architecture skeleton phase**:
The next architecture phase after the validated TGV CUDA Fortran baseline. It turns the current experimental TGV GPU path into a reusable full-GPU architecture baseline by stabilizing facades, device data ownership, HaloTransport boundaries, kernel module taxonomy, and reusable validation scripts before adding complex physics modules.
_Avoid_: Chemistry-first next phase, adding new physics before architecture boundaries are stable, treating the current TGV implementation as already architecture-complete

**Stable src_gpu CUDA backend directory**:
The near-term code organization rule that keeps the current `src_gpu/` directory as the CUDA Fortran backend implementation while architecture work stabilizes backend-neutral facades and internal module boundaries. Backend-specific directory splits such as `src_backend_cuda/` or `src_backend_hip/` are deferred until a second backend or stronger evidence justifies the churn.
_Avoid_: Immediate large directory migration, CUDA-specific imports in `src/`, directory reshuffling as a substitute for facade boundaries

**Second GPU validation case**:
The first non-TGV case used to test whether the full-GPU architecture skeleton generalizes beyond the Taylor-Green Vortex baseline. It should remain non-reacting, `num_species=0`, no turbulence, no chemistry, no immersed boundary, and primarily `numq=5`, while preferably exposing non-TGV initialization, boundary-condition, or geometry behavior.
_Avoid_: Chemistry or immersed-boundary cases as the second validation case, TGV flame as the architecture-generalization test, picking a case that opens many physics dimensions at once

**Phase A 2dvort validation case**:
The current second-case GPU validation target. It starts from `examples/Vortex_Transport/datin/input.2dvort` but rewrites the runtime case to a 3D extruded periodic explicit case: `flowtype=2dvort`, `643e,643e`, `numq=5`, `num_species=0`, no turbulence, no chemistry, no immersed boundary. It validates generic non-TGV initialization and `flowstate.dat` output while avoiding compact schemes and wall/forcing physics.
_Avoid_: Original 2D `km=0` 2dvort as the GPU acceptance case, channel-flow wall physics as the next low-risk step, compact-filter CPU baselines for Phase A

**Phase A explicit-filter tolerance**:
The filtered `2dvort` Phase A comparison currently uses separate thresholds from the mature TGV baseline: `flowstate.dat` passes at `1e-9` absolute and final `flowfield.h5` reconstructed `q` passes at `1e-9` absolute after matching the CPU-owned output boundary semantics. The no-filter `2dvort` isolation check passes at `1e-10`. A stricter filtered field check at `1e-10` is still blocked by CPU roundoff in the physically zero `u3/q4` component, about `8e-10`, while the GPU keeps that component exactly zero.
_Avoid_: Reporting filtered `2dvort` as a TGV-level `1e-10` field match, hiding the no-filter strict comparison, treating the relaxed Phase A threshold as final acceptance for all cases, manufacturing spanwise momentum noise only to match CPU roundoff

**Phase A 2dvort multi-rank tolerance**:
The first `2dvort` multi-rank validation uses same-topology CPU/GPU comparisons for `NP=2` with `2x1x1`, `1x2x1`, and `1x1x2`. No-filter field output remains strict at `1e-10`; filtered `flowstate.dat` remains `1e-9`; filtered HDF5 field output uses `5e-9` because x/y interface-adjacent reconstructed energy differences reach about `4.7e-9` while native statistics remain at `1e-11` to `1e-10` scale except for physically zero `u3/q4` CPU roundoff.
_Avoid_: Collapsing statistics and HDF5 output tolerances into one number, treating HDF5 interface-adjacent filtered field tolerance as proof of performance readiness, using single-rank CPU as the primary multi-rank oracle

**Phase A 2dvort NP4 core evidence**:
The optional `NP=4` `2dvort` core matrix has passed for `2x2x1`, `2x1x2`, and `1x2x2` with the same no-filter `1e-10` and filtered-statistics `1e-9` contracts. Filtered HDF5 field output needs `FILTER_FIELD_ATOL=6e-9`; the observed maximum was reconstructed `q5=5.1636668274568365e-09` for `2x2x1`, again near decomposition interfaces.
_Avoid_: Promoting `6e-9` to the single-rank or NP2 default without recording why, treating two-GPU oversubscribed NP4 as performance evidence

**Phase A 2dvort NP8 smoke evidence**:
The optional `NP=8` `2x2x2` `2dvort` smoke has passed as a statistics-only same-topology CPU/GPU comparison with field output disabled: no-filter uses `1e-10`; filtered uses `1e-9`. This validates combined x/y/z halo routing under two-GPU oversubscription but is not an HDF5 field-output contract and not performance evidence.
_Avoid_: Treating NP8 oversubscription as production scaling proof, using this smoke to relax field-output tolerances, skipping same-topology CPU/GPU comparison

**Third-case screening result**:
Most remaining `examples/` cases are not low-risk under the current GPU capability gate: many are compact-scheme defaults, `numq=3`, 1D/2D, wall/inflow/shock/boundary-condition heavy, or chemistry/species cases. The next code step should be capability-gate cleanup, replacing hard-coded `flowtype=tgv/2dvort` checks with explicit supported-feature checks, before accepting another genuinely new flowtype.

**Phase D channel wall slice**:
The first channel/wall GPU validation target is `examples/Channel` with y-direction `bctype=41,41` isothermal no-slip walls and periodic x/z directions. The current slice includes deterministic channel initialization, GPU y-wall boundary application, resident geometry `x_d`, GPU channel statistics, and GPU channel body-force source. The GPU source kernel must read `jacob_d` directly from `commarray_gpu`, matching the global RHS kernels; passing the halo-bounded `jacob_d` through a `0:im,0:jm,0:km` dummy caused a force-proportional source error. Single-rank `MAXSTEP=20` feedback validation now passes strictly, and fixed-force no-filter validation passes to 100 steps at roundoff scale. At `GRID=128,128,128 DELTAT=7.5d-4 MAXSTEP=100 LFILTER=f DIFFTERM=t CHANNEL_FORCE_MODE=fixed`, stats-only multi-rank validation passes for NP=2 `2x1x1/1x2x1/1x1x2`, NP=4 `2x2x1/2x1x2/1x2x2`, and NP=8 `2x2x2` with max observed `massflux` difference about `5.0e-13` and `forcex=0`. `NP=2`, `NP=4`, `NP=8 2x2x2`, and `NP=27 3x3x3` short filtered-feedback checks also pass. It is not a general wall-boundary implementation.
_Avoid_: Treating `bctype=41` support as all wall BCs, passing halo-bounded device arrays through mismatched lower-bound kernel dummies, assuming wall blowing/suction, turbulence wall models, or production larger-rank channel performance are covered

**Artificial TGV wall41 slices**:
`tests/gpu_validation/run_wall41_phased_compare.sh` creates a non-physical TGV-template probe with one Cartesian direction set to `bctype=41,41` and the other two directions periodic. GPU x/y/z artificial wall slices pass single-rank and NP=2 physical-direction 5-step `LFILTER=t,DIFFTERM=t` CPU/GPU statistics and field comparison at `GRID=32,32,32`. `tests/gpu_validation/run_wall41_phased_mpirank_matrix.sh` passes the default 18-entry NP=2/NP=4 field matrix and NP=8 `2x2x2` smoke. This validates explicit Cartesian isothermal no-slip boundary kernels, physical-face `MPI_PROC_NULL` gating, and existing physical-direction RHS/filter/diffusion routing for the artificial slice. It is not physical TGV-wall validation and not a general wall-boundary implementation.
_Avoid_: Comparing x/y/z artificial-wall statistics as if they should be equal, treating artificial TGV wall slices as channel-wall physics, assuming wall blowing/suction, turbulence wall models, curvilinear normals, species, chemistry, compact schemes, or GPU HDF5/checkpoint writing are covered, treating two-GPU NP=8 oversubscription as performance scaling evidence

**Phase E wall42 slices**:
GPU `bctype=42` support is limited to CPU-compatible Cartesian no-slip adiabatic x/y wall slices. CPU `noslip_adibatic` implements only `ndir=1..4`; z wall42 has no CPU branch and is intentionally rejected by `BC_KIND=adiabaticwall ZERO_AXIS=z`. The implemented GPU rule matches the supported CPU scope: pressure and temperature are second-order extrapolated from the interior, velocity is set to zero, density is reconstructed by EOS, and q/qrhs are rebuilt on device. Single-rank x/y and NP=2 physical-direction x/y 5-step `LFILTER=t,DIFFTERM=t` statistics plus field comparisons pass at `GRID=32,32,32`.
_Avoid_: Claiming wall42 z support, attributing later C19 y-min blowing evidence to x walls, claiming turbulence wall model support, or general wall-boundary support from the Phase E Cartesian slice

**Phase F wall411 slice**:
GPU `bctype=411` support is limited to y slip-nonslip isothermal wall slices. CPU `slipisotwall` implements only `ndir=3/4`; x/z wall411 have no CPU branch and are intentionally rejected by `BC_KIND=slipisotwall ZERO_AXIS=x/z`. C19 supersedes the original Cartesian component clamp: the lower `x <= xslip` section now extrapolates all velocity components and projects onto the physical tangent plane, while the lower no-slip section remains zero unless physical-normal blowing is configured. The upper wall remains no-slip isothermal. Single-rank y, NP=2 physical y, and NP=2 transverse x/z slab 3-5 step `LFILTER=t,DIFFTERM=t` statistics plus field comparisons pass at `GRID=32,32,32`; C19 adds y-wavy NP=1/2/4/8 coverage.
_Avoid_: Claiming wall411 x/z support, turbulence wall model support, species support, or extending the y-face C19 contract to arbitrary wall combinations

**Phase G wall421 slice**:
GPU `bctype=421` support is limited to y slip-adiabatic wall slices. CPU `slipadibwall` implements only `ndir=3/4`; x/z wall421 have no CPU branch and are intentionally rejected by `BC_KIND=slipadibwall ZERO_AXIS=x/z`. C19 supersedes the original Cartesian component assignments: both y faces extrapolate all velocity components and project onto the physical tangent plane; optional y-min blowing is added along the normal. The historical commented `xslip` split remains inactive. Single-rank y, NP=2 physical y, and NP=2 transverse x/z slab 3-5 step `LFILTER=t,DIFFTERM=t` statistics plus field comparisons pass at `GRID=32,32,32`; C19 adds y-wavy NP=1/2/4/8 coverage.
_Avoid_: Claiming wall421 x/z support, active xslip split behavior, turbulence wall model support, species support, or extending the y-face C19 contract to arbitrary wall combinations

**Phase H wall-family regression matrix**:
`tests/gpu_validation/run_wall_family_phaseh_matrix.sh` is the canonical regression entry point for the currently supported wall family. The default supported matrix covers wall41 x/y/z physical NP=2 slabs, wall42 x/y physical NP=2 slabs, wall411 y physical plus transverse x/z NP=2 slabs, and wall421 y physical plus transverse x/z NP=2 slabs. The default reject matrix checks `42-z`, `411-x/z`, and `421-x/z`; those cases must stay rejected until the corresponding CPU boundary routines and GPU kernels both implement those directions. The full default run under `tests/gpu_validation/out/wall_family_phaseh_matrix_full` passed 11 supported stats/field entries and 5 expected rejects.
_Avoid_: Treating Phase H as new wall physics, removing expected rejects to make the matrix green, or claiming general wall-boundary support from the current Cartesian CPU-compatible slices

**Phase I LDC gate**:
`examples/Lid-Driven-Cavity` is the next true case candidate because it avoids species, chemistry, turbulence, and shock-capturing while opening multi-axis physical boundaries and the top-lid `bctype=0` UDF boundary. `tests/gpu_validation/run_ldcavity_phasei_gate.sh` records the current RED state: the original LDC input is rejected by the GPU path as non-3D, and forced 3-D probes with filter or diffusion enabled are rejected by explicit LDC pending gates. A one-step explicit CPU LDC probe completes without `ieee_invalid`; the earlier Release/O2 warning was traced to `gridcube(1.d0,1.d0,0.d0)` and fixed by guarded `dx/dy/dz` precomputation in `src/gridgeneration.F90`. LDC grid generation keeps `lz=0` for the original `ka==0` 2-D case and uses `lz=1` for forced `ka>0` 3-D oracle probes. The GPU boundary capability layer identifies the LDC x/y physical plus top-lid UDF pattern separately from generic unsupported boundary combinations. The LDC boundary function applies x isothermal no-slip walls, then y lower isothermal no-slip, then the y upper moving lid. This order matches CPU `boucon`/`udf_bc`: the top lid is applied after the side walls, so the top-left/top-right corner velocity is overwritten to `(u,v,w)=(1,0,0)`.
_Avoid_: Treating LDC as fully GPU-supported, enabling filtered LDC before multi-axis filter ownership is implemented, hiding CPU oracle warnings, or adding a shock/upwind format while the current blocker is boundary architecture

**Phase I-A LDC no-filter/no-diffusion slice**:
`tests/gpu_validation/run_ldcavity_phaseia_compare.sh` validates a forced 3-D `examples/Lid-Driven-Cavity` probe at `GRID=32,32,32`, explicit `643e`, `LFILTER=f`, and `DIFFTERM=f`. This slice supports x/y physical boundaries plus z periodic halo, applies the top lid last to preserve CPU corner semantics, and uses dedicated x+y physical convection flux kernels so neither x nor y is treated as periodic. Single-rank 1-step and 5-step CPU/GPU statistics plus field comparisons pass; the 5-step run has max `flowstate.dat` difference `maxq5=2.8620661396416835e-11` and reconstructed field `q5` `L_inf=2.8421709430404007e-14`.
_Avoid_: Claiming default LDC support, filtered LDC support, or full cavity physics from this no-filter/no-diffusion slice

**Phase I-B LDC no-filter/diffusion slice**:
Forced 3-D LDC now supports `LFILTER=f,DIFFTERM=t` using dedicated x+y physical diffusion gradient, stored diffusion flux, and x/y/z diffusion RHS kernels. The z direction remains periodic or MPI-exchanged; x/y use physical one-sided stencils only at true physical faces. Single-rank 1-step and 5-step CPU/GPU statistics plus field comparisons pass at `GRID=32,32,32`; the 5-step run has final `flowstate.dat` max `maxq5=3.9619862945983186e-11` and reconstructed field `q5` `L_inf=8.5265128291212022e-14`. `NP=4, TOPOLOGY=2,2,1` 5-step diffusive LDC also passes, covering x/y internal halos and true physical faces together.
_Avoid_: Treating original 2-D LDC, compact schemes, species/turbulence/shock paths, or GPU HDF5/checkpoint writing as covered by Phase I-B

**Phase I-C LDC filter/diffusion status**:
Forced 3-D LDC now passes strict `LFILTER=t,DIFFTERM=t` CPU/GPU field and statistics comparison at `GRID=32,32,32`. The previous combined-path mismatch was localized near the top-lid/side-wall corner at `(i,j,k)=(0,31,1)` and traced to GPU x/y physical diffusion RHS kernels applying all three `is:ie/js:je/ks:ke` restrictions at once. CPU `diffrsdcal6` applies direction-specific ranges: x RHS restricts only `is:ie`, y RHS restricts only `js:je`, and z RHS restricts only `ks:ke`; GPU `xyphysical` diffusion RHS and `x_xphysical` diffusion RHS now follow that rule. Clean validation: `OUT_DIR=tests/gpu_validation/out/ldcavity_filter_diff_1step_fixed_clean LFILTER=t DIFFTERM=t MAXSTEP=1 FEQCHKPT=1 COMPARE_STATS=f COMPARE_FIELD=t FIELD_ATOL=1e-10 FIELD_RTOL=1e-10 tests/gpu_validation/run_ldcavity_phaseia_compare.sh` passed with reconstructed `q5 L_inf=2.2737367544323206e-13`; `OUT_DIR=tests/gpu_validation/out/ldcavity_filter_diff_5step_fixed_clean LFILTER=t DIFFTERM=t MAXSTEP=5 FEQCHKPT=5 COMPARE_STATS=t COMPARE_FIELD=t FIELD_ATOL=1e-10 FIELD_RTOL=1e-10 STATS_ATOL=1e-10 STATS_RTOL=1e-10 ...` passed with final `flowstate.dat` max `maxq5=8.1854523159563541e-12` and reconstructed `q5 L_inf=5.6843418860808015e-13`. A 20-step run is still not a valid gate on the current small LDC setup because CPU/GPU diagnostics both enter abnormal/crash-prone territory by about 16-20 steps.
_Avoid_: Reintroducing all-axis compute-range restrictions into direction-split diffusion RHS kernels, using the 20-step unstable small-grid run as a GPU correctness failure, or treating this as support for compact schemes/species/turbulence/shock paths

**Phase J RTI explicit validation variant**:
`examples/Rayleigh–Taylor-Instability` is the next non-shock explicit case after LDC. This is an explicit validation variant, not a reproduction of the original compact 2-D input: the validation forces `GRID=32,64,32`, explicit `643e`, `rk3`, `numq=5`, no species, no turbulence, no shock/upwind, x/z periodic, y physical fixed `bctype=31`, and RTI gravity source. `src/gridgeneration.F90` preserves the original RTI zero-thickness grid when `ka==0`, but uses `lz=0.25` when `ka>0`; otherwise the forced 3-D oracle has zero volume. GPU adds y-only `bctype=31` fixed-boundary support and an RTI source kernel equivalent to CPU `src_rti`. `tests/gpu_validation/run_rti_phasej_matrix.sh` is now the canonical Phase J regression driver. The current driver run under `tests/gpu_validation/out/rti_phasej_matrix_driver_current` passed all 13 default entries: single-rank `LFILTER=f/t,DIFFTERM=f/t`, `NP=2` x/y/z slabs, `NP=4` combined slabs, `NP=8 TOPOLOGY=2,2,2`, and 20-step single-rank plus `NP=4 TOPOLOGY=2,2,1`.
_Avoid_: Calling the original compact RTI input supported, enabling x/z `bctype=31` fixed boundaries whose CPU branches are empty, treating this as shock/upwind/species/turbulence support, or using original `km=0` as the GPU correctness gate

**Phase K GPU case-source dispatcher**:
GPU source terms now enter the main loop through `solver_gpu:apply_case_sources_gpu()`, mirroring the CPU `solver:rhscal` source-dispatch position after convection/diffusion RHS assembly and before RK update. Source capability selection is centralized in `case_capability_gpu:gpu_case_source_kind()`, currently covering channel (`src_chan` equivalent, only when `lihomo`) and RTI (`src_rti` equivalent), with `GPU_SOURCE_NONE` for no-source cases. `tests/gpu_validation/run_source_phasek_matrix.sh` is the canonical Phase K source regression driver; the current run under `tests/gpu_validation/out/source_phasek_matrix_current` passed TGV no-source, channel source, and RTI source entries. The full RTI matrix also passes after capability extraction under `tests/gpu_validation/out/rti_phasej_matrix_after_capability`.
_Avoid_: Reintroducing `flowtype` source branches in `mainloop_gpu`, treating source dispatch as chemistry/turbulence support, or moving source application before diffusion/convection RHS assembly

**Channel filtered long-step limit**:
The small `GRID=32,32,32` channel validation with `LFILTER=t` is a strict CPU/GPU equivalence gate through 20 steps after the channel source fix. It is not a good time-step convergence study beyond that point: the CPU baseline itself crashes around 23 filtered steps at `DELTAT=5.d-4`, and around 20 filtered steps for smaller `DELTAT`. Use fixed-force `LFILTER=f,DIFFTERM=t` for 100-step source/wall/diffusion residency validation until the filtered channel baseline is redesigned.
_Avoid_: Loosening tolerances to hide a CPU baseline crash, claiming filtered long-step convergence from GPU-only completion when CPU `crashcheck` stops earlier, using the resident GPU path's lack of host `crashcheck` as stability evidence
_Avoid_: Jumping directly to channel flow, treating shock-tube/upwind or wall-bounded examples as equivalent to the current periodic explicit non-reacting path

**Capability-gated explicit periodic case**:
The GPU runtime gate is increasingly capability-based rather than a hard-coded `flowtype` whitelist. The broad shared periodic path still requires 3D, `numq=5`, no species, no modal equations, no turbulence model, `rk3`, explicit `643e,643e`, homogeneous x/y/z, consistent MPI topology, and positive Jacobian; this covers TGV, 3D extruded `2dvort`, and HIT. Later validated gates add specific non-periodic boundaries, wall slices, LDC, RTI, and source dispatch. S0-A1/A2/A3 are separate controlled single-rank forced-3D Sod capabilities for `conschm='543e'`; S0-A4 is the validation-only single-rank forced-3D Shu-Osher sensor capability, S0-A5 is its `NP=2 TOPOLOGY=2,1,1` raw-sensor halo extension, S0-A6 is a separate `NP=1` Shu-Osher Roe/MP7 characteristic capability, and S0-A7/A8/A9 extend it to x/y/z two-rank slabs while S0-A10 validates `2x2x2`. All S0-A4 through S0-A10 gates require `ASTR_SHOCK_SENSOR_DUMP`; every decomposed direction must retain `local_n>=hm`, and y/z masks require rankwise CPU/GPU comparison because CPU owns duplicate active-interface masks locally.
_Avoid_: Treating `flowtype` names as the support contract, accidentally accepting compact or unsupported non-periodic cases because their name is known, extending a controlled S0 capability beyond its validated contract, enabling Shu-Osher GPU execution without the explicit S0-A4/S0-A5 validation switch

**Phase A HIT validation case**:
The current third explicit non-reacting validation target is `flowtype=hit` using `examples/Taylor_Green_Vortex` as a template plus a generated deterministic `datin/velocity.h5`. The generator writes a periodic ABC-style velocity field with zero discrete divergence after `hitini` refreshes halos. Validation compares CPU/GPU `flowstate.dat` statistics for `kenergy`, `enstophy`, and `dissipation`; HDF5 field-output comparison remains outside the current HIT contract.
_Avoid_: Calling HIT validated while using a divergent generated velocity field, treating CPU/GPU agreement as physical correctness without checking `hitini` divergence, making HIT depend on GPU HDF5 output

**HIT initialization halo contract**:
`src/initialisation.F90:hitini` reads `vel(0:im,0:jm,0:km,1:3)` from `datin/velocity.h5` and then must refresh CPU halos before calling `grad()` for the divergence diagnostic. `grad()` consumes `-hm:im+hm` style halo arrays, so the diagnostic is not meaningful without `dataswap(vel)`.
_Avoid_: Trusting the original HIT divergence print before halo refresh, changing GPU kernels to compensate for a CPU initialization diagnostic bug

**Phase B x-zeroextrap boundary slice**:
The first non-periodic GPU boundary slice is a regular 3D `numq=5` explicit case with x-direction `bctype(1:2)=50,50`, y/z periodic, and single MPI rank. GPU applies the same second-order zero-extrapolation physical boundary update as CPU `bc:zeroextrap`, restricts RHS assembly to CPU `is:ie/js:je/ks:ke` active ranges, uses x-physical `gradcal`, has x-physical diffusion flux/RHS support for `diffterm=t`, and now supports the explicit 10th-order filter for `lfilter=t`.
_Avoid_: Treating this as general wall/farfield support, using periodic x-gradient or periodic x-diffusion diagnostics as the oracle, assuming this single-rank x-physical filter path already covers multi-rank non-periodic boundaries

**Phase B y/z zeroextrap filter slices**:
The next non-periodic boundary tracer supports single-rank y-direction or z-direction `bctype=50,50` with the other two directions periodic and `lfilter=t,diffterm=t`. GPU applies y/z zeroextrap physical boundary kernels, skips periodic qswap in the physical direction, keeps periodic qswap in the other two directions, and uses y/z physical `gradcal`, y/z physical convection RHS, y/z physical diffusion flux/RHS, and CPU-compatible explicit filter ping-pong halo handling over CPU direction-specific active ranges. `MAXSTEP=5` CPU/GPU statistics and `flowfield.h5` comparisons pass at roundoff scale for `ZERO_AXIS=y/z` with `lfilter=t,diffterm=t`.
_Avoid_: Treating y/z zeroextrap filtering as a one-sided physical-boundary filter, refreshing all primitive fields immediately after filterq, treating this as multi-rank non-periodic boundary support

**Phase B zeroextrap multi-rank slices**:
The first multi-rank non-periodic boundary support allows exactly one physical zeroextrap direction and now supports decomposition in that physical direction as well as the remaining homogeneous periodic directions. GPU physical-direction boundary kernels, gradcal, convection RHS, diffusion flux/RHS, qswap-compatible halo exchange, filter ping-pong halo exchange, and diffusion field halo exchange gate true physical faces with `MPI_PROC_NULL`; internal MPI interfaces use exchanged halos. The reusable one-step field matrix now covers x/y/z zeroextrap with NP=2 and NP=4 topologies including `2x1x1`, `1x2x1`, `1x1x2`, `2x2x1`, `2x1x2`, and `1x2x2` where applicable. Earlier matrix variants pass at `MAXSTEP=5` with field comparison and at `MAXSTEP=20` for statistics-only validation.
_Avoid_: Claiming full wall/farfield/general boundary-condition support, refreshing full-domain primitives after filterq, treating the current host-staged blocking MPI path as a performance/scaling result

**Phase C symmetry boundary slice**:
GPU `bctype=60` symmetry supports exactly one physical x/y/z direction, with the other two directions homogeneous periodic. On a curvilinear face, CPU and GPU extrapolate the full velocity vector and apply `u_t=u^*-(u^* dot n)n`; all six CPU-generated `bnorm_i0/im,j0/jm,k0/km` planes are resident on the device. This replaces the former y-face and k-min Cartesian component clamps after explicit approval. CPU `geom` also now forms `bnorm_jm` from the correct `j=jm` metric plane. True physical faces are gated by `MPI_PROC_NULL`, internal interfaces use exchanged halos, q is rebuilt on device, and physical-boundary qrhs is zeroed. CURVE-C13 passes x/y/z wavy-face tests at NP=1/2/4/8; the maximum discrete-normal no-penetration residual is `7.2316284904783146e-17` and x/y/z memchecks report zero errors.
_Avoid_: Treating six-face `bctype=60` support as six-face wall/farfield/NSCBC support, replacing geometric projection with Cartesian component clamping, using physical one-sided stencils on MPI internal interfaces

**Filtered primitive timing contract**:
For the explicitly approved all-periodic, five-variable, non-reacting path (`num_species=0`, `lcomb=f`, both spatial schemes explicit), CPU now rebuilds all physical-node primitives immediately after each `filterq`, before boundary/halo work and `gradcal/rhscal`. GPU does the same after filtering in both first-stage preparation and later RK stages, using the resident q-to-primitive kernel with explicit synchronization. The former interior pre-filter cache mixed with refreshed shared faces caused a partition-dependent TGV result; the bounded CPU/GPU NP=1/2 x/y/z gate is recorded in output redesign plan 10.33.
Physical-boundary paths retain their existing timing: CPU primitives at interior nodes may remain pre-filter while `boucon/qswap` refreshes boundary/halo slices. GPU filtered zeroextrap paths continue to mirror that behavior. AIR5, compact schemes and physical faces are not changed by the periodic correction.
_Avoid_: Extending the periodic correction to unapproved wall/NSCBC/AIR5 paths, assuming all filtered paths use the same primitive phase, treating a short TGV gate as general physical or performance validation

**Completed-step archive lineage**:
New archive history `ASTROA02` stores the two current product segment IDs and SEGMENT size/CRC receipts as a separate 48-byte tail, sealed in the checkpoint. On restore, the source segment must match; SEGMENT-2 records an explicit relative parent edge, restore clock and input fingerprint. Each new frame binds SEGMENT and shared coordinates. `scripts/output/combine_series.py` follows only these edges and caps each ancestor at its child's restore point, writing independent indexes outside source products after writers stop. Old branches are preserved, and combined reading does not depend on retained source checkpoint files. Schedule payload remains exactly comparable; a new segment's receipts intentionally differ.
_Avoid_: Guessing parents from segment numbers/times, joining unrelated future frames, treating an offline builder as live automatic recovery, loading ASTROA01 into the new runtime, claiming CURVE/AIR5 repartition from archive-only tests

### Native AIR5 GPU Diagnostic Baseline
New-output GPU AIR5 checkpoints seal the existing conservation diagnostic's eleven FP64 baseline totals and activation/first/last/count identity in `air5_conservation.bin` (168 bytes). Native-only fixed-order local GPU reduction removes atomic ordering variation for same-topology exact diagnostic continuation; its bounded partial array shares the output device budget. Disabled/unset state is canonical zero. CPU has no equivalent diagnostic and rejects enabling it. A resumed exclusive per-origin file echoes the saved baseline and appends only new phase-1 records, never overwriting an older file.
_Avoid_: Calling these stored-q cell integrals q-carry physical totals, shifting their transport-entry/transport-exit phase to the completed coupled step, claiming open-boundary conservation or cross-topology exactness, silently resetting a baseline, or accepting short binary garbage tails as EOF

### Native Completed-Step Render Continuation
Every new checkpoint seals `insitu_control.bin` (`ASTRIR01`): canonical 144-byte inactive control or 313-byte active render schedule. Registered GPU Cartesian periodic TGV can continue its existing EGL preset through native checkpoints without old flow sidecars. Final rendering precedes final checkpoint sealing; restoration reopens only the schedule termination flag, preserving progress and emitted-step deduplication. Changed rendering needs explicit output `override`, resets only the changed render origin, and may render the restore point without resampling statistics. Old paired restart remains independent and cannot be mixed with this path.
Native rendering starts resource observation before restored postprocessing allocation. Scheduled frames still download the full local physical q/primitive sample, then compute private host diagnostics and geometry; selected-plane basic file output remains separate. Entry-script/plugin fingerprints are not a transitive dependency lock. Plan 10.36 records NP=1/2 short same-topology gates, not CURVE/AIR5 rendering, renderer repartition or long-sequence memory acceptance.
_Avoid_: Repeating a final frame or statistics sample after restart, accepting a missing control member as disabled rendering, inferring zero-copy from EGL, or reusing old paired sidecars in new checkpoints

**Single-rank non-homogeneous CPU active range**:
For `lihomo=f,isize=1` and the analogous y/z cases, CPU `parallelini` must set active ranges to interior nodes (`1:im-1`, `1:jm-1`, `1:km-1`) while physical boundary planes are owned by `boucon`. Leaving these module variables unset makes the CPU baseline effectively skip interior RHS for a single-rank finite-domain test.
_Avoid_: Validating GPU non-periodic boundary support against an uninitialized CPU active range, letting boundary planes receive convective RHS after `boucon` zeroes their boundary residual

**GPU device field ownership table**:
The explicit inventory of device-resident fields, their allocation extents, producer/consumer modules, halo semantics, and host-transfer policy. It is the guardrail that keeps the compute loop GPU-authoritative while still allowing CPU-owned initialization and output/checkpoint boundaries.
_Avoid_: Adding new device arrays without ownership records, hidden whole-field transfers, treating host arrays as live compute state during GPU execution

**HaloTransport semantic/transport split**:
The rule that qswap, dataswap, halo width, local periodic fallback, primitive refresh, and tag ownership are solver semantics, while host-staged blocking, nonblocking, pinned, CUDA-aware MPI, HIP-aware MPI, and multi-node scheduling are transport backends. New communication optimizations must preserve the semantic layer.
_Avoid_: Encoding CUDA-aware MPI into solver logic, hiding `hm` versus `hm+1` behind a byte transport, changing qswap/dataswap behavior while optimizing transfer paths

**Reusable GPU validation drivers**:
The current repeatable GPU validation entry points are `tests/gpu_validation/run_tgv_mpirank_matrix.sh` for the core multi-rank stats/field matrix and `tests/gpu_validation/run_tgv_256_nsys_profile.sh` for the `256^3 NP=1/NP=2` Nsight profile. Both have post-script pass evidence; high-rank oversubscription smoke remains opt-in with `RUN_SMOKE=t`.
_Avoid_: Treating old hand-run profile output as the only evidence, rerunning validation by manual case edits, marking oversubscription runs as performance proof

**CURVE-C10 viscous selective-Roe status**:
The static single-block curvilinear Mach 5 path now combines the C9 Ducros/selective Roe-characteristic MP7 convection with sixth-order explicit diffusion and Sutherland viscosity under the simple `11/21,41/51`, z-periodic contract. The separate `gpu_s2_hbl_selective_roe_diffusion_supported()` capability preserves the original inviscid C9 predicate. The C10 matrix passes NP=1 isolation/20 steps, all NP=2 slabs, all NP=4 planes, and NP=8 `2x2x2`; separate NP=1 and NP=8 100-step gates pass. Maximum observed field/statistic errors are `u1=7.6039174956576971e-13` and `massflux=5.0892623448817176e-13`; one-step sensor masks match exactly with 7659 nodes, wall invariants stay below `1.8e-15`, Jacobians remain positive, and NP=1 Compute Sanitizer reports zero errors. A dedicated no-checkpoint C10 Nsight trace contains no H2D/D2H operation at or above 64 KiB after the first characteristic x-RHS kernel; H2D is `3 x 176 B` and D2H is `3 x 6144 B`.
_Avoid_: Calling C10 physical SBLI validation, enabling global explicit filtering in the shock region without a separate numerical-policy decision, or broadening the capability to NSCBC/sponge/general curved faces without independent gates

**CURVE-C11 full-domain filter negative gate**:
The first scheme-A probe retained the CPU full-domain explicit 10th-order filter on the sharp C9/C10 oblique-shock input. At `64x64x8`, NP=1, `lfilter=t,diffterm=f`, the CPU reference became non-finite after the first complete RK step and `crashcheck` stopped at step 1. The same-phase snapshot contained non-finite values in 22529 density entries, 22160 entries in each velocity component, 22412 pressure entries, and 22104 temperature entries out of 38025 nodes. No C11 GPU capability or driver is retained. Global centered-filter overshoot across the discontinuity, potentially amplified by filtered-`q`/pre-filter-primitive timing, is a hypothesis rather than an isolated root cause.
The approved policy closes this as a negative gate and keeps shock-containing selective-Roe paths at `lfilter=f`.
_Avoid_: Treating GPU-only completion as validation, loosening comparison tolerances when the CPU oracle is non-finite, or reopening filtered selective Roe without a new numerical-policy decision

**CURVE-C12 characteristic-boundary and sponge status**:
The C10 curved viscous selective-Roe path now composes with `bctype=12/21,41/52` and an optional x-max `layer` sponge. Separate diffusion predicates admit NP=1, all NP=2 slabs, all NP=4 planes, and NP=8 `2x2x2`, while rejecting filtering and all unvalidated sponge extents. The C12 matrix, NP=1 and NP=8 100-step gates, NP=1 memcheck, and a three-step no-checkpoint residency trace pass. Largest observed field/statistic errors are `u1=7.6039174956576971e-13` and `massflux=4.9964921089440395e-11`; sensor masks match exactly, wall invariants remain below `1.8e-15`, and Jacobians remain positive. No RK-window H2D/D2H transfer reaches 64 KiB; maximum sizes are 176 B and 6144 B. A missing pre-statistics q snapshot route for the new diffusion predicates was corrected after explicit approval.
_Avoid_: Calling C12 physical SBLI or mesh/time convergence validation, generalizing its characteristic conditions to arbitrary curved faces, enabling y/z/circular sponge, or treating two-GPU oversubscription as scaling evidence

**CURVE-C13 six-face geometric symmetry status**:
The curvilinear symmetry contract now prioritizes physical geometry on every face. CPU and GPU use the same discrete face normal and project the extrapolated velocity into the local tangent plane. Three analytic `J=1` mappings independently curve x, y, and z face pairs. The 12-entry matrix covers NP=1/2/4/8 and gives maximum CPU/GPU field and statistic errors of `8.5265128291212022e-14` and `4.6171400036598698e-14`. NP=1 discrete-normal residuals are below `7.3e-17`; nonzero coordinate-normal components prove that the result is a projection rather than a component clamp. Independent analytic-normal residuals measure boundary-metric truncation and remain below `6.84e-8`. Targeted x/y/z memchecks are clean, and Cartesian Phase C plus C12 regressions pass.
_Avoid_: Extending this claim beyond static single-block `bctype=60`, evaluating projection accuracy only against analytic normals without separating metric truncation, or claiming production scaling from shared-GPU high-rank tests

**CURVE-C14 physical HBL refinement status**:
The C7 nonorthogonal Mach 5 laminar boundary layer now has a matched-time physical-consistency matrix on `96x96x8`, `144x144x8`, and `192x192x8` grids with `deltat=1e-5` and `5e-6`. Physical gradients are reconstructed from computational derivatives and the mapping before evaluating geometric skin friction and heat flux. Both near-recovery hot-wall and cold-wall families pass all CPU/GPU, wall, positive-J, spatial-refinement, and time-step-separation gates. The largest field/statistic errors are `1.4166445794216997e-13` and `7.616129948928574e-14`. Cold-wall `Cf/qw` spatial-delta ratios are `0.4964/0.5943`; hot-wall `Cf` is `0.4697`; all sampled profile ratios are `0.4355-0.4560`. Hot-wall heat flux is informational because the Blasius reference crosses zero inside an unresolved near-wall interval; cold-wall heat flux is the required thermal diagnostic.
_Avoid_: Calling this a steady DNS, experimental, or SBLI validation; accepting near-zero relative heat-flux errors as well-conditioned evidence; comparing wall derivatives only in computational coordinates

**CURVE-C15 performance and residency closure**:
The full C10 `256x256x256` trace initially exposed a `3,145,728 B` D2H statistics transfer from returning `65536 x 6` block partials. `gpu_s1_bl_scalars()` now performs a deterministic second device reduction and returns six real(8) scalars (`48 B`). The complete C14 dual-wall matrix still passes, targeted NP=1 memcheck is clean, and the post-change RK trace has no H2D/D2H operation >=64 KiB: H2D is `2 x 176 B`, D2H is `2 x 48 B`. For six RK advances with initialization/output included, repeated NP=1 times are `57.297/57.517/57.712 s`; NP=2 x-slab times are `36.320/36.487/36.548 s`, giving median two-GPU speedup `1.5764x` and efficiency `78.82%`. Peak device-level memory is `9876/5573 MiB`, both configurations reach 100% sampled utilization, and `nvitop` confirms separate GPU binding for the two ranks.
_Avoid_: Reporting this as CPU acceleration, scaling beyond two GPUs, long-time throughput, communication overlap, or GPU HDF5 support

**CURVE-C16 six-face isothermal no-slip status**:
The zero-blowing `bctype=41` curvilinear validation harness covers x-, y-, and z-wavy physical wall pairs with the remaining directions periodic. The 15-entry matrix exercises NP=1 convection isolation, NP=1 five-step filter plus diffusion, physical-axis NP=2 slabs, NP=4 planes, and NP=8 `2x2x2`. Maximum field/statistic/wall errors are `6.2527760746888816e-13`, `4.9640846988552312e-14`, and `1.1368683772161603e-13`; y/z targeted memchecks report zero errors. CPU pressure extrapolation still follows the computational line. The optional y-min physical-normal `wallbs.dat` route is validated separately by C19.
_Avoid_: Calling C16 a geometric-normal pressure closure, attributing C19 blowing evidence to x/z faces, extending it to `bctype=42/411/421/51/52`, or using NP>2 shared-GPU entries as scaling evidence

**CURVE-C17 zero-extrapolation six-face status**:
The `bctype=50` curvilinear harness covers x-, y-, and z-wavy physical pairs at NP=1/2/4/8. The boundary oracle follows CPU direction-specific semantics and reads the CPU complete-RK snapshot: x extrapolates velocity, pressure, and temperature and reconstructs density; y/z extrapolate velocity, pressure, and density and reconstruct temperature. All 15 entries pass with maximum field/statistic/boundary residuals `3.9790393202565610e-13`, `4.9960036108132044e-14`, and `7.6170181273482740e-12`; targeted y/z memchecks are clean.
_Avoid_: Requiring density itself to be linearly extrapolated on x faces, requiring temperature itself to be linearly extrapolated on y/z faces, or comparing boundary invariants at unmatched output phases

**CURVE-C18 adiabatic no-slip status**:
The zero-blowing CPU-defined `bctype=42` subset supports x/y faces only. Ten x/y wavy-face NP=1/2/4/8 entries pass, z is rejected before launch, and maximum field/statistic/wall residuals are `3.6948222259525210e-13`, `4.9071857688431919e-14`, and `5.1585402616183273e-12`. X/y targeted memchecks report zero errors. Pressure and temperature remain computational-line extrapolations. The optional y-min physical-normal `wallbs.dat` route is validated separately by C19.
_Avoid_: Claiming z-face or x-direction wall-blowing `42` support, describing computational-line extrapolation as a geometric-normal Neumann condition, or broadening C18 to slip-wall semantics

**CURVE-C19 y-face slip-wall and wall-blowing status**:
CPU and GPU `bctype=411/421` y-face slip sections now extrapolate all three velocity components and project them with `u_t=u*-(u* dot n)n` onto the local discrete tangent plane. `411` no-slip sections remain zero. `421` lower y combines tangent projection with signed physical-normal blowing; upper y remains tangent-only. The y-min `41/42/411/421` blowing amplitude follows the stored inward normal, and the 10% perturbation uses global i/k indices with a fixed integer hash. The 15-entry y-wavy NP=1/2/4/8 matrix includes negative-amplitude suction and passes with maximum CPU/GPU field, statistic, topology, and normal residuals `8.5265128291212022e-14`, `4.6865289426989420e-14`, `5.6843418860808015e-14`, and `6.0281640790194047e-17`. Five-step filter-plus-diffusion `411/421` regressions, blowing-`421` memcheck, and no-checkpoint residency pass; the RK trace contains no transfer at or above 64 KiB.
_Avoid_: Inventing x/z `411/421` branches, claiming z `42`, treating NP>2 shared-GPU correctness as scaling, or describing computational-line pressure/temperature extrapolation as geometric-normal closure

**CURVE-C20 open-boundary inventory status**:
CPU `bctype=11` now imposes the complete `rho_in/vel_in/prs_in/spc_in` state, validates `tmp_in` against the EOS, and reconstructs temperature; GPU updates all resident primitive and conservative inlet fields consistently. A stale-initial-state gate passes with maximum x-min target error `4.44e-15`, EOS residual `2.22e-16`, and full-field `q5` CPU/GPU error `7.11e-15`; its targeted Compute Sanitizer run reports zero errors with OpenMPI `ob1/self/pt2pt` isolation. Open boundaries remain deliberately restricted: `21/51` require axis-aligned physical faces, `22` is rejected on nonorthogonal grids, and `12/52` retain only the existing Cartesian OpenShock and C12 boundary-layer compositions. One-step Cartesian `22`, C7, and C12 regressions pass after the new checks.
_Avoid_: Treating prescribed `11` as characteristic inflow, claiming arbitrary curved `21/22/51/52`, inferring absent CPU directions, or changing deferred NSCBC relaxation policy under the C20 inventory

**CURVE-C21 aggregate closure status**:
The final aggregate driver rebuilt the CPU/GPU binaries and passed 23 stages covering C0-C20, required rejects, and representative x/y/z memchecks. Across 136 field reports, 128 statistic reports, and 226 boundary-invariant reports, the maxima are `q5=6.2527760746888816e-13`, `massflux=2.5093260802577788e-11`, and `7.6170181273482740e-12`; all 70 explicit finite-field checks pass and the minimum numerical Jacobian is `2.5296638468231652e-7`. The `256^3` no-checkpoint interval contains 221 kernels, zero transfers >=64 KiB, H2D `2 x 176 B`, and D2H `2 x 48 B`. Current rerun medians are `58.490 s` for GPU NP=1 and `38.989 s` for NP=2 x-slab, giving `1.5002x` speedup and `75.01%` two-GPU efficiency.
_Avoid_: Extending this closure beyond static single-block nonreacting explicit schemes, treating the C11 closed-negative filter policy as a passing shock-filter implementation, or claiming arbitrary curved open boundaries, moving/multi-block grids, GPU HDF5, or scaling beyond two GPUs

**P2/P3 performance closure status**:
The local performance campaign is closed. P2 retains only the physical-flux reuse candidate: complete-RK medians for Shu-Osher `256x64x32` and controlled SBLI `256x192x32` improve by `27.234%` and `48.910%` relative to their P2-0 GPU baselines. P3 keeps pageable host-staged blocking as the default, pinned blocking as an option, and pinned overlap only for the fully periodic stored-diffusion interior path. Across the final NP=2 dual-physical-GPU matrix, pinned reduces complete-RK time by `2.829%--23.728%`; paired x/y/z TGV overlap adds `2.616%/3.085%/2.944%` over pinned. Standalone nonblocking was rejected below the 3% gate, and CUDA-aware MPI was deferred after current-stack large-message or sanitizer failures. Every retained path preserves FP64, explicit per-kernel synchronization, halo semantics, and the pageable fallback.
_Avoid_: Relabeling these GPU-internal gains as CPU-to-GPU speedup, extrapolating them to A800 or multi-node systems, enabling periodic-diffusion overlap for physical boundaries or shock sensors, or deleting the portable pageable baseline

**OpenSBLI production and restart status**:
The optional perfect-gas conservative-boundary mode is connected to the CPU/GPU production loop for the 609x255x9 OpenSBLI Katzer laminar-SBLI setup. Fresh initialization requires an x-uniform profile; restart accepts evolved nonuniform physical fields, reconstructs the prescribed inlet ghost density and momentum from `inlet.prof`, and rebuilds the remaining boundary and MPI halos. CPU NP=1 and GPU NP=2 continuous four-step versus two-step-plus-restart checks agree within `1.3322676295501878e-15`; NP=1/2/4 admission, empty-halo restart stages, nstep mismatch rejection, and GPU memcheck pass. A service-isolated NP=2 continuation is running from the immutable step-60000 checkpoint. Over steps 60000--62211, the restart seam is roundoff-continuous; mass flux, `fbcx`, and wall heat flux remain close, while tiny `wrms` trajectories later separate by up to `3.8914281162951948e-6`. This establishes local restart continuity, not long-horizon bitwise identity or external physical validation.
_Avoid_: Treating the running job as G4 completion, treating CPU/GPU or restart equivalence as OpenSBLI physical agreement, overwriting the source checkpoint, or ignoring the long-horizon `wrms` separation before G3 closure

**Post-P3 migration priority**:
The next order is OpenSBLI time/grid/external-data closure, then A800 NP=1/2/4 one-rank-per-GPU performance and strong scaling, then measured nonperiodic/SBLI overlap work. The 609x255x9 OpenSBLI thin layer is a physics case, not the sole four-GPU scaling workload. Future AMD/HIP/DCU work should begin with a small backend-neutral facade plus `ISO_C_BINDING` prototype for representative derivative, filter, and halo kernels. The current deliverable is the single-species nonreacting explicit-format GPU solver scope, not every ASTR physics module.
_Avoid_: Adding more artificial shock slices before OpenSBLI closure, using oversubscribed ranks as scaling evidence, removing explicit synchronization without a separate gate, or claiming CUDA Fortran itself is portable to AMD/DCU

## In Situ Analysis Language

**ASTR completed-step output state**:
The authoritative flow state after all updates belonging to one complete advance, including its chemistry and required finishing operations, and before preprocessing the next advance. New output products observe this state with its completed-step count and actual physical time, at independently selected cadences, without changing the numerical update sequence.
_Avoid_: First-stage preprocessed state, transport-only state in a reacting advance, relabeling a stage field as a completed step, applying extra filtering for output

**ASTR in situ sample**:
A read-only observation of a completed flow advance. For reacting flow it includes the completed transport and chemistry update, rather than a transport-only RK intermediate state.
_Avoid_: Arbitrary kernel snapshot, equating transport completion with coupled-step completion

**Preset visualization product**:
A flow image generated during the simulation from a predefined view and analysis recipe, including flow-field views, streamlines, or Q-criterion isosurfaces. Within one time sequence its Q threshold, coloring field, and color range are fixed; it does not require a live desktop connection.
_Avoid_: Online interaction, treating a rendered image as the underlying quantitative field, silently rescaling each frame

**ASTR visualization recipe**:
A predefined selection of input fields, extraction operations, views, and display settings used to generate visualization products. It is distinct from the solver's authoritative field definitions, statistical accumulation, and postprocessing cadence.
_Avoid_: Redefining quantitative statistics in a display recipe, silently adding another output schedule, equating offline scene preparation with live simulation control

**ASTR runtime product instance**:
A separately identified request for an implemented postprocessing product type with selected fields, spatial region and, where applicable, presentation parameters. Multiple instances may use the same product type; adding an instance does not introduce a new diagnostic algorithm or extend that type to unsupported flow configurations.
_Avoid_: Runtime loading of arbitrary numerical code, equating one product type with one fixed view, treating a new display region as a change to the simulated flow

**ASTR product definition version**:
A revision of a runtime product instance that groups outputs with fixed field, spatial-extraction and presentation definitions. Changing those definitions starts a new version under the retained product name, without rewriting the earlier output sequence.
Cadence-only changes retain the definition version and have their own recorded activation step and time.
_Avoid_: Mixing changed planes or Q thresholds into one unchanged definition, deleting earlier images when revising a view, treating a display revision as a solver algorithm change

**ASTR runtime product catalog**:
The complete intended set of runtime product instances, rather than an incremental command list. An instance absent from a new identifiable catalog is stopped without deleting its historical output; invalid records are handled individually.
_Avoid_: Assuming an omitted product stays active, treating unreadable input as an intentionally empty catalog, deleting old images when changing catalog membership

**ASTR product enable request**:
An explicitly increased user request number that re-enables a product suspended by a recoverable resource failure without changing its observation definition. The consumed request is retained so publishing unrelated edits does not reactivate the product again.
_Avoid_: Product definition version, interpreting a cadence edit as a retry request, retrying a resource-suspended product every output period

**ASTR product catalog publication**:
A user's explicit submission of a completed candidate runtime product catalog to a running simulation. Publication is distinct from accepting each product and from observing or emitting a completed-step state.
_Avoid_: Treating an intermediate editing save as a submitted update, assuming every published entry was activated, equating a changed file with an emitted image

**ASTR extracted spatial product**:
A saved slice, streamline, or isosurface together with its selected attached fields. It supports offline inspection of the extracted object, not arbitrary reanalysis of the unsaved full flow field, and is not a restart checkpoint.
_Avoid_: Full-field archive, assuming saved geometry permits new thresholds or seed integration

**ASTR volume-field series**:
A sequence of selected postprocessing fields covering the full physical domain at recorded completed-step times. When enabled, all emitted frames are retained by default independently of checkpoint retention; full spatial coverage does not imply every timestep, every derived field, or complete restart state.
_Avoid_: Rolling recovery points used as a permanent archive, confusing full-domain coverage with all solver state, assuming volume output is mandatory for slices

**ASTR slice series**:
A sequence of fields on selected sampling surfaces at recorded completed-step times, with its own output cadence. When enabled, all emitted frames are retained by default independently of volume-field and checkpoint output, but cannot reconstruct the unsaved three-dimensional domain.
_Avoid_: A rendered screenshot sequence, a complete three-dimensional field, a restart checkpoint, deleting slice history during checkpoint rotation

**ASTR slice archive segment**:
A self-contained sequence of actual slice observations produced during one run or continuation for a product definition version. Starting a continuation segment preserves the restored definition and scheduling history without creating observations for unsaved times or implicitly including another run's frames.
_Avoid_: Product definition revision, checkpoint generation, assuming continuation requires copying historical flow files

**ASTR grid-index slice**:
A sampling surface formed by fixing one global computational-grid index and retaining the physical coordinates and nodal fields on that surface. It can be curved on a curvilinear mesh and is distinct from an interpolated plane specified in physical space.
_Avoid_: Rank-local index used as a global location, identifying fixed j with constant physical y, describing a curved grid surface as a flat plane

**ASTR offline checkpoint export**:
Read-only conversion of saved continuation state into postprocessing fields with the saved state's physical definitions and required dependencies. It neither advances the flow or chemistry nor accumulates new statistical samples, and does not change the source checkpoint.
_Avoid_: Running an extra step to produce an output file, reinitializing boundaries before presenting the saved field, treating exported visualization fields as a complete restart state

**ASTR boundary-layer conductive wall heat flux**:
Fourier conductive heat transfer at a wall, positive into the solid; with the wall-to-fluid normal it equals conductivity times the normal temperature gradient. It excludes energy carried by transpiration and viscous work.
_Avoid_: Total boundary energy flux, turbulent enthalpy flux, assuming an unqualified legacy `q_w` uses this sign

**ASTR local temporal fluctuation profile**:
A spatially weighted summary of pointwise temporal variances or stresses. It excludes the spatial variation of pointwise temporal means; a Favre summary retains the corresponding density weights.
_Avoid_: Pooled space-time variance, variance of a spatially averaged signal

**ASTR statistical Stanton coefficient**:
A heat-transfer coefficient formed from mean conductive wall heat flux and the difference between a fixed recovery temperature and mean wall temperature, with fixed free-stream references. It is distinct from the mean of instantaneous Stanton coefficients when wall temperature varies.
_Avoid_: Mean instantaneous Stanton coefficient, total wall energy flux coefficient

**ASTR statistical development monitor**:
A comparison of flow statistics over specified time blocks used to assess their ongoing evolution. It does not by itself certify statistical stationarity or distinguish turbulent fluctuations from startup drift.
_Avoid_: Automatic convergence certificate, labeling every short-window RMS as turbulence

**ASTR statistical support**:
The selected spatial locations or region over which statistical moments are accumulated, ranging from probes and surfaces to an explicitly requested three-dimensional field. It is distinct from which data are retained in output files.
_Avoid_: Inferring full-field accumulation from a three-dimensional visualization, equating saved images with the statistical support

**ASTR physical spatial average**:
A reduction over an explicitly selected line, surface, or volume using its physical length, area, or volume measure. It is distinct from pointwise time averaging and does not by itself establish statistical homogeneity.
_Avoid_: Equal-node averaging on a stretched mesh presented as a physical-measure average, duplicate contributions from MPI overlap, treating geometric averaging as evidence of homogeneous turbulence

**ASTR spatially aggregated local fluctuation intensity**:
The square root of the physical-measure average of local temporal variances, with each local fluctuation referenced to its own time mean. It is distinct from averaging pointwise RMS values or taking the temporal RMS of a spatially averaged signal.
_Avoid_: Mixing mean spatial gradients into local fluctuations, averaging RMS instead of variance, conflating this diagnostic with collective signal variation

**ASTR region-mean signal RMS**:
The temporal RMS fluctuation of a signal formed by spatially averaging each sampled state over a declared region. Spatial cancellation can reduce it even when local fluctuations remain nonzero.
_Avoid_: Presenting it as the spatially aggregated local fluctuation intensity, omitting the region or averaging convention

**ASTR statistical time weight**:
The duration represented by a sample in the new in situ time statistics, expressed in the solver's time convention. Adjacent valid samples share their interval through trapezoidal quadrature. The same time weights apply to ordinary moments and combine with density for Favre moments, rather than being inferred from sample count or wall-clock runtime.
_Avoid_: Using a single solver timestep for a sparsely sampled interval, reinterpreting legacy equal-sample sums without their original convention

**ASTR statistical continuation**:
Resumption of the same statistical window using accumulated quantities and time weights consistent with the restored flow state. Starting a new window after a flow restart is a separate explicit operation, not a reconstruction of unsampled history.
_Avoid_: Silent reset on missing statistics, merging incompatible windows, counting restart wall-clock downtime as sampled flow time

**ASTR paired restart set**:
A flow checkpoint and its compatible statistical continuation state from the same save generation. It is complete only when all required parts are present and consistent; matching step numbers alone do not establish that identity.
_Avoid_: Combining independently saved flow and statistics, treating a partial save as a valid continuation point

**ASTR checkpoint bundle**:
A logically complete saved continuation state from one generation, selected for restoration through one directory entry rather than by manually matching its member files. Its restart completeness is distinct from whether a visualization application can interpret its contents.
_Avoid_: Loose files paired only by step number, assuming directory organization defines a visualization format, treating missing required members as optional

**ASTR shared restart resource**:
Immutable mesh, prescribed input data, or other unchanged run data referenced by multiple checkpoint bundles through a declared content identity. It is a required dependency when referenced, unlike time-dependent boundary history or statistical state, which belongs to a particular saved generation.
_Avoid_: Assuming a checkpoint directory is self-contained, treating a growing inlet sequence as immutable, confusing an inlet source with its current time index

**ASTR exact continuation**:
Resumption that reproduces the numerical state of an uninterrupted run under the same executable, execution backend, MPI decomposition, numerical configuration, and deterministic execution conditions. It includes the continuation state needed by enabled statistics and stateful boundaries, but does not require identical file-container bytes or imply exact trajectories after changing the backend or decomposition.
_Avoid_: Tolerance-only restart presented as exact continuation, deleting necessary state to reduce file count, claiming unvalidated configurations are covered

**ASTR cross-precision restoration**:
The planned non-exact resumption that converts a checkpoint's required state to a different advancement precision and rebuilds derived quantities in that precision. Exact representability at the restore point does not make the subsequent trajectory identical to the source-precision run.
_Avoid_: Calling a precision change exact continuation, retaining a hidden source-precision flow mirror

**Offline statistical segment merge**:
The planned explicit combination of preserved averaging segments using their actual time or density weights, means and accumulated central moments, including the correction for different segment means. Its separate FP64 arithmetic preserves precision provenance and does not change online FP32 accumulation or turn a cross-precision window into a pure-precision trajectory.
_Avoid_: Averaging RMS values directly, silently joining overlapping or missing intervals, calling an offline merge exact continuation

**ASTR repartitioned continuation**:
Resumption of the same mesh and physical problem after changing the MPI rank count or decomposition within the same execution backend. It requires consistent redistribution of the necessary flow, boundary, and statistical state and separate numerical-equivalence validation, rather than assuming the exact-continuation guarantee survives a different floating-point operation order.
_Avoid_: Mesh adaptation, CPU/GPU backend migration, silently resetting statistics, treating successful field loading as validated continuation

The current native gate admits generated periodic five-variable TGV only
(ninit=0, 643e/643e, diffusion/filter enabled, no legacy averages), for NP=1<->2
and the six ordered NP=2 x/y/z slab changes. At 16 cubed, dt=1e-3, continuous
12 versus 5+7 passes q/cache/statistics at 2e-10 with exact sampling clocks and
schedule identity. Same-topology continuation remains exact. Saved or current
render enablement forbids repartition, even if an override disables rendering;
walls, CURVE, AIR5, larger topologies and backend migration are not admitted.
See output redesign plan 10.38; do not reuse this TGV tolerance for SI AIR5.

**ASTR averaging window**:
A user-selected interval of simulation time contributing to formal mean and fluctuation statistics, distinct from the period recorded by development monitors or visualization. Its bounds are retained through linear interpolation of sampled statistical integrands, without extrapolating beyond valid sample coverage or modifying the flow. Its start does not certify a statistically stationary flow.
_Avoid_: Automatically including startup monitoring in the mean, restarting the averaging clock on job resumption

**ASTR synchronous postprocessing boundary**:
A scheduled point where the solver waits for the requested analysis and visualization to finish before advancing the flow again. This describes solver/postprocessing ordering, not the synchronization policy of individual solver kernels.
_Avoid_: Background analysis queue, interpreting synchronous visualization as a change to numerical kernel synchronization

**ASTR postprocessing cadence**:
The independently selected simulation-time or completed-step interval that schedules statistical sampling or visualization. Scheduled target times and actual observation times are distinct; a step-based cadence does not imply equal statistical time weights.
_Avoid_: Counting RK or chemistry substeps as full steps, binding visualization cadence to statistical sampling, relabeling a late observation as an exact target-time state

**ASTR adaptive product cadence**:
A variable output cadence for individually selected images, extracted geometry, volume fields or slices. It is distinct from the independently fixed cadence of formal statistical sampling and checkpoints, and does not change the solver timestep.
_Avoid_: Treating denser output as denser statistical sampling, reconstructing missed events from sparse outputs, changing checkpoint cadence implicitly

**ASTR output event**:
A shared scalar-diagnostic condition, evaluated at its actual observation times, that temporarily selects the dense cadence of associated output products. Its activation marks an output decision, not proof of a physical transition or statistical stationarity, and is distinct from formal statistical accumulation and product emission clocks.
_Avoid_: Calling an output threshold a universal physical criterion, applying one event to unrelated products, independent duplicate decisions for the same shared event

**ASTR important output window**:
A configured half-open simulation-time or completed-step interval that selects the dense cadence of associated output products. It is independent of the averaging window and cannot supply states missed between completed steps.
_Avoid_: Adding this interval to formal statistics implicitly, labeling a state outside the interval as an observation inside it

**ASTR distributed visualization**:
Coordinated extraction and image generation from rank-local mesh and field partitions, without first gathering the complete flow field onto one rank. Partition interfaces are not physical boundaries, and composing images is distinct from gathering the full field.
_Avoid_: Independent disconnected rank images presented as one domain, duplicate geometry from overlap data, terminating streamlines at MPI partition interfaces

**ASTR headless rendering**:
Image generation without a desktop session or display server, using an explicitly selected and verified hardware or software rendering backend. It is distinct from whether flow analysis and geometry extraction run on the GPU.
_Avoid_: Treating a hidden window as proof of headless operation, inferring GPU execution solely from an EGL request, silently switching rendering backends

**ASTR processing/rendering pipeline**:
The selected route from sampled fields or extracted geometry to visualization products within Catalyst and ParaView. It is distinct from the execution device, analysis-face transport, and hardware or software rendering backend.
_Avoid_: Calling Catalyst and a VTK mapper mutually exclusive frameworks, treating a communication backend as a visualization pipeline

**ASTR standard device-array pipeline**:
A processing/rendering route that presents shared device-resident extracted geometry through Conduit to the supported Viskores/VTK data model and uses the standard ParaView pipeline. Device input does not by itself establish device residency through rendering.
_Avoid_: Assuming set_external guarantees no geometry readback, describing every standard ParaView filter as device-resident

**ASTR device-geometry direct pipeline**:
A processing/rendering route that connects the same shared device-resident extracted geometry to rendering through a dedicated VTK representation or mapper while retaining Catalyst and ParaView. It shares the numerical product definitions with the standard route but requires its own end-to-end residency evidence.
_Avoid_: A replacement visualization application, an independent definition of Q or streamlines, inferring availability from a graphics-interop API name

**ASTR image-only device-residency contract**:
The selected product route keeps volume fields and extracted geometry on the device through rendering, allowing image and bounded control-state readback, including rank-local color/depth buffers for host MPI composition and the explicitly admitted streamline continuation state. Host materialization of vertices, connectivity, normals, geometric coloring fields or accepted trajectory sequences violates the contract, including implicit library copies and managed-memory migrations.
_Avoid_: Calling extracted geometry small metadata, equating GPU rendering or set_external with validated geometry residency

**ASTR display geometry**:
A rendering-only device representation of the shared FP64 numerical geometry, permitted to use FP32 coordinates, normals and coloring attributes. It does not replace or modify numerical geometry, streamline integration state, statistics or the authoritative flow state.
_Avoid_: Applying the FP64 field tolerance to display pixels, treating a display conversion as mixed-precision Q or streamline computation

**ASTR streamline continuation state**:
The bounded current particle state used to determine ownership and continue an approved streamline integration across MPI partitions, distinct from its accepted trajectory geometry. Its permitted host exchange does not authorize accumulating particle-state histories into host trajectories.
_Avoid_: Calling an entire streamline small metadata, reporting a per-round state size as total frame traffic

**ASTR postprocessing transport**:
The communication of private analysis halo or shared-node face data between partitions, distinct from communication of the solver's authoritative state. A device-buffer route and a pinned-host face-staging route are alternative transports, not different flow or diagnostic definitions.
_Avoid_: Solver transport inheritance, full-volume host mirroring presented as face staging, inferring physical GPU-direct transfer from a device pointer

**ASTR derived physical field**:
A diagnostic quantity calculated by ASTR from a declared sampled state and a specified physical definition, including derivative-based quantities such as vorticity and Q. Its state, gradient, coordinates, and units must describe the same observation.
_Avoid_: Mixing a final state with stale stage derivatives, silently replacing the field with a visualization-tool recomputation

Native file derivatives currently admit generated periodic 16-cubed-cell TGV
only: dimensionless five-variable FP64, 643e/643e, viscosity/filter enabled,
CPU/GPU NP=1/2. A private complete-step velocity snapshot receives fresh halos;
selected physical gradients, curl, Q_rs and divergence are computed by the same
sixth-order stencil and only selected GPU field tiles are downloaded. Private
velocity neighbourhood and full halo buffers remain part of the budget. The
real 12 versus 5+7 and output-switch gates preserve q/cache/statistics exactly;
independent discrete reference and CPU/GPU errors pass 2e-10. This does not
admit other sizes, walls, CURVE/AIR5 derivatives or production performance.
See output redesign plan 10.44, and use explicit override for layout changes.

**ASTR visualization Q**:
The rotation-strain diagnostic Q=(||Omega||_F^2-||S||_F^2)/2, using the full symmetric and antisymmetric parts of the physical velocity gradient, with velocity divergence available separately. In compressible flow it differs from the second principal velocity-gradient invariant by minus one half the squared divergence.
_Avoid_: Calling both compressible definitions Q without qualification, removing the strain trace silently, treating an isosurface as turbulence validation

**ASTR streamline product**:
A curve tangent to a specified instantaneous velocity field or an explicitly identified Reynolds/Favre mean velocity field over a recorded averaging window. It is not a particle path through an evolving flow or a time average of streamline geometry.
_Avoid_: Mixing instantaneous and mean velocity along a curve, implying mean coverage outside the accumulated region, calling streamlines particle trajectories

## Source Architecture Memory

The canonical source-structure note is `documents/ASTR_SRC_ARCHITECTURE_MEMORY.md`.

`src/astr.F90` is the only main program. The `run` path is:
`readinput -> mpisizedis -> parapp -> parallelini -> refcal -> fileini -> infodisp -> allocommarray -> ibprocess -> gridgen -> solvrinit -> geomcal -> spongelayerini -> flowinit -> steploop`.

`src/commvar.F90` owns global scalar configuration and runtime state. `src/commarray.F90` owns global field arrays. Most solver modules mutate these globals directly; new GPU work should treat their shapes, halo ranges, and update order as the CPU contract.

The CPU time-integration contract is in `src/mainloop.F90`: per RK substep it applies filter if enabled, boundary/halo work, `gradcal`, `rkfirst` only on substep 1, `rhscal`, RK update using `qsave=q*jacob`, sponge filtering, then `updatefvar`.

The CPU RHS contract is in `src/solver.F90`: `rhscal` accumulates convection into `qrhs`, negates it as `-conv`, then adds diffusion as `+diff`. Central convection/diffusion both use `src/derivative.F90` through `src/comsolver.F90`; explicit-vs-compact behavior is selected by the scheme suffix `e` or `c`.

Single-rank periodic halo semantics are not a plain endpoint copy. `parallel:qswap` fills both halo sides and then averages the duplicate periodic planes, e.g. `q(0)=0.5*(q(0)+q(im))` and `q(im)=q(0)`. GPU validation must match this before comparing statistics or fields.
