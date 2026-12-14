# Glossary

This page defines the terms used in IBAMR's documentation, comments, error
messages, changelog entries, and pull requests. Each concept has one preferred
name, and the synonyms an entry lists are also correct. If a word has more than
one sense, state which one is meant wherever the context leaves it open.

- Use the terms on this page. If a SAMRAI, PETSc, or libMesh class defines
  a term, the entry names that class, and its documentation is the reference.
- SAMRAI terms are defined in the [SAMRAI
  glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) (proposed in
  IBAMR/IBSAMRAI2\#157), including its Words to avoid table. Each section below
  names the SAMRAI terms it relies on, and adds only what is specific to IBAMR.
- For a concept the glossary does not list, use the term from SAMRAI, PETSc,
  libMesh, or the numerical-methods literature, defined where it is first used.
- A PR may introduce a new term only if all three hold: (1) no glossary, SAMRAI,
  PETSc, libMesh, or literature term names the concept; (2) the concept recurs,
  across files, in an API, or in the documentation, so the name saves more words
  than it costs; (3) the term is defined once where readers first meet it, and
  the same PR adds it to the glossary. The names of new classes, structs, and
  input keys follow the same rule: a name built from terms that condition (1)
  lists needs no entry, and a name that adds a word of its own must meet all
  three conditions.
- The Words to avoid table at the end of this page lists words that reviewers
  have questioned, along with their replacements.
- A name that a third-party library defines, such as MPI's `MPI_MINLOC`, is
  correct if the text refers to that library's object, even if the Words to
  avoid table lists a word in the name. An IBAMR name for such an object may use
  the same word, as in `IBTK_MPI::minMaxLocReduction()`.
- Quoted text is not changed. A name on master that this page would reject is
  not renamed in a PR of its own. It is renamed when a PR that fits the rename
  already changes that file. Names that a third-party library defines stay.

## Grids and patches

The [SAMRAI glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) defines box,
patch, level, patch hierarchy, physical domain, load balancer, search tree,
patch boundary, owner, ghost cells, ghost box, ghost region, and ghost cell
width. The entries below add terms and rules specific to IBAMR.

- <a name="patch-layout"></a>**patch layout**: The boxes of the patches of a
  level and the MPI process that each patch is assigned to. The [SAMRAI
  glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) calls these the box
  configuration and the processor mapping. A regrid can replace the `PatchLevel`
  object of a level without changing its patch layout.

- <a name="workload"></a>**workload**
  (`IBTK::HierarchyIntegrator::getWorkloadDataIndex()`): Cell data that estimate
  the cost of computing on each cell. The load balancer uses them as weights
  when it assigns patches to MPI processes. Integrators and IB methods add their
  own estimates, as with `workload_quad_point_weight`. The [SAMRAI
  glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) describes how the load
  balancer uses them.

- <a name="secondary-hierarchy"></a>**secondary hierarchy**
  (`IBTK::SecondaryHierarchy`): A patch hierarchy with the same index space as
  another hierarchy but a different parallel partitioning. `IBAMR::IBFEMethod`
  calls its secondary hierarchy the scratch hierarchy in its documentation, its
  input key `use_scratch_hierarchy`, and `getScratchHierarchy()`; keep that name
  there, and write "secondary hierarchy" or `IBTK::SecondaryHierarchy` for the
  class.

- <a name="owner"></a>**owner**: The MPI process that a patch is assigned to, as
  the [SAMRAI glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) defines it.
  In IBAMR, matrix rows and Lagrangian nodes have owners in the same sense: the
  owner of a row is the process whose PETSc ownership range contains it.

- <a name="layer"></a>**layer**: A set of cells parallel to a boundary, one or
  more cells thick, as in "the two layers of ghost cells" and "a ghost layer two
  cells wide".

## Patch data

The [SAMRAI glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) defines
centering, cell data, node data, staggered data, side data, face data, edge
data, axis, depth, index class, variable, variable context, and patch data
index. IBAMR's staggered-grid discretizations store the velocity as side data.

- <a name="solver-vector"></a>**solver vector**
  (`SAMRAI::solv::SAMRAIVectorReal`): A SAMRAI vector, as the [SAMRAI
  glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) defines it: one or more
  patch data indices on a range of levels, treated by a solver as a single
  vector. Each patch data index in it is a component of the solver vector. A
  variable is not a solver vector, and neither is a patch data index. Write
  "vector field" for a quantity such as the velocity.

- <a name="component"></a>**component**: Name the sense: a patch data index of a
  solver vector, one of the depth values at an index location, or one coordinate
  of a vector field, as in "the velocity component in direction `d`".

- <a name="copy"></a><a name="reference"></a>**copy** and **reference**: Used as
  in C++. A copy is a separate value or object with the same contents, so
  changing it leaves the original unchanged, as with SAMRAI's
  `PatchData::copy()`. A reference or pointer, including
  `SAMRAI::tbox::Pointer`, refers to the original object itself. Do not call a
  reference a copy.

## Boundaries and ghost filling

The [SAMRAI glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) defines
physical boundary, periodic shift, periodic image, coarse-fine boundary,
boundary box, location index, refine and coarsen operators, fill pattern, fill
ghost width, stencil width, schedule, transaction, and equivalence class. Use
SAMRAI's location index numbering for any index over the sides of a patch. Name
a fill pattern by its class, such as `IBTK::CellNoCornersFillPattern` or
`IBTK::SideNoCornersFillPattern`, which leave out the corners. Use "transaction"
for one movement of values from a source patch to a destination patch, also in
the names of structs that describe one.

- <a name="robin-boundary-condition"></a>**Robin boundary condition**: The
  condition \f$ a u + b \partial u / \partial n = g \f$ on the physical
  boundary, with \f$ n \f$ the outward normal.
  `SAMRAI::solv::RobinBcCoefStrategy::setBcCoefs()` sets the coefficients in
  `acoef_data`, `bcoef_data`, and `gcoef_data`. The class documentation writes
  them as \f$ \alpha \f$, \f$ \beta \f$, and \f$ \gamma \f$.

- <a name="open-boundary"></a>**open boundary**: A part of the physical boundary
  through which fluid can enter or leave the domain, so that the normal velocity
  is not prescribed there. In IBAMR the normal velocity at an open boundary has
  a `TRACTION` or `PSEUDO_TRACTION` condition. Name these conditions if the
  difference between them matters.

- <a name="coarse-fine-interface"></a>**coarse-fine interface**: Defined with
  the coarse-fine boundary in the [SAMRAI
  glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157). In prose, write
  "coarse-fine". Existing identifiers abbreviate it as CF, as in
  `IBTK::CartCellDoubleQuadraticCFInterpolation`, `cf_bdry`, and the
  `cf_interface` directory. New identifiers spell out `CoarseFine`, because the
  complex-fluid classes also use the prefix CF.

- <a name="coarse-fine-synchronization"></a>**coarse-fine synchronization**:
  Replacing the coarse values on the faces of a coarse-fine interface with the
  restriction of the fine values there, as
  `IBTK::HierarchyMathOps::synchronizeCoarseFineBoundary()` does.

- <a name="ghost-filling"></a>**ghost filling**
  (`IBTK::HierarchyGhostCellInterpolation`): Setting the ghost values of patch
  data: copying from neighboring patches, interpolating at coarse-fine
  interfaces, and applying physical boundary conditions. SAMRAI performs the
  copies and refinement with `SAMRAI::xfer::RefineSchedule`.

- <a name="physical-boundary-operator"></a>**physical boundary operator**: An
  object that sets ghost values at physical boundaries through
  `SAMRAI::xfer::RefinePatchStrategy::setPhysicalBoundaryConditions()`, such as
  `IBTK::CartSideRobinPhysBdryOp`, which is a
  `IBTK::RobinPhysBdryPatchStrategy`, and `IBTK::CartExtrapPhysBdryOp`. Class
  names abbreviate it as `PhysBdryOp`. Name a particular operator by its class
  or by what it imposes.

- <a name="extension"></a>**extension** (of data beyond a physical boundary):
  Values set outside the physical domain so that a stencil can be applied next
  to the boundary, as in "the extension of the coarse data beyond the physical
  boundary" before coarse-fine interpolation. Extrapolation is one way to
  compute an extension. Say what is extended and beyond which boundary.

## Time stepping

- <a name="explicit"></a> <a name="semi-implicit"></a>
  <a name="fully-implicit"></a>**explicit**, **semi-implicit**, and **fully
  implicit**: Define these by the terms that are evaluated at the start and at
  the end of the time step.

- <a name="time-step"></a><a name="time-step-size"></a>**time step**
  and **time-step size**: The time step is the interval \f$ [t^n, t^{n+1}] \f$.
  The time-step size is \f$ \Delta t = t^{n+1} - t^n \f$. Write "time-stepping
  scheme".

- <a name="hierarchy-integrator"></a>**hierarchy integrator**
  (`IBTK::HierarchyIntegrator`): An object that advances the data on a patch
  hierarchy through time steps and regrids the hierarchy, for example every
  `regrid_interval` steps. It may own child integrators, as
  `IBAMR::IBHierarchyIntegrator` owns an `IBAMR::INSHierarchyIntegrator` for the
  fluid.

- <a name="cycle"></a>**cycle**: One pass of a hierarchy integrator over a time
  step. A time step takes `num_cycles` cycles, as in a predictor-corrector
  scheme.

## Linear algebra and solvers

- <a name="matrix"></a> <a name="row"></a> <a name="apply"></a>
  <a name="transpose"></a>**matrix**, **row**, **apply**, and **transpose**: Use
  linear-algebra terms for linear maps. A matrix acts on degrees of freedom, not
  on a physical domain. Use "row" only for a row of a matrix.

- <a name="krylov-solver"></a>**Krylov solver**
  (`IBTK::PETScKrylovLinearSolver`, PETSc's `KSP`): An iterative solver for a
  linear system, such as GMRES or CG. Name the method if it matters, by its
  PETSc name (`ksp_type`). A `KSP` may also only apply its preconditioner
  (`preonly`) or run Richardson iteration, which are not Krylov methods.

- <a name="preconditioner"></a>**preconditioner** (PETSc's `PC`): An approximate
  inverse that a Krylov solver applies to speed up convergence, such as an FAC
  preconditioner. Name it by its class or by its PETSc name (`pc_type`).

- <a name="newton-solver"></a>**Newton solver**
  (`IBTK::PETScNewtonKrylovSolver`, PETSc's `SNES`): A solver for a nonlinear
  system that solves a linear system with the Jacobian at each iteration. Write
  "Jacobian operator" (`IBTK::JacobianOperator`) for that linear map, not
  "Jacobian" alone.

- <a name="operator"></a>**operator**: Name the kind: a linear operator
  (`IBTK::LinearOperator`), a refine or coarsen operator, a physical boundary
  operator, or a convective operator.

- <a name="options-prefix"></a>**options prefix** (input key `options_prefix`):
  The string that PETSc puts in front of a solver's option names, such as
  `ksp_type`, in the PETSc options database, so that each solver has its own
  options.

- <a name="relative-and-absolute-residual-tolerances"></a>**relative and
  absolute residual tolerances** (`rel_residual_tol`, `abs_residual_tol`): The
  convergence tolerances of an iterative solver, which PETSc calls `rtol` and
  `atol`.

- <a name="shell-matrix"></a>**shell matrix** (PETSc's `MATSHELL`, created with
  `MatCreateShell()`): A PETSc matrix defined only by the function that applies
  it. IBTK wraps linear operators as shell matrices.

- <a name="null-space"></a>**null space**: Name its basis vectors, as in "the
  null space contains the constant pressure vector". Write "null space" as two
  words in prose; existing identifiers such as `setNullSpace()` and
  `d_nullspace_*` are unchanged. PETSc's object for a null space is a
  `MatNullSpace`; name it that way if the text means the object.

- <a name="schur-complement"></a>**Schur complement**: Name it by its variables,
  as in "pressure Schur complement".

- <a name="c-and-d-coefficients"></a>**C and D coefficients**
  (`SAMRAI::solv::PoissonSpecifications`): The coefficients of the operator \f$
  C u + \nabla \cdot (D \nabla u) \f$. Write "the D coefficient", and say at
  first use what it is, as in "the D coefficient, which is \f$ -K \mu \f$, with
  \f$ K \f$ the weight of the implicit viscous term (1/2 for the trapezoidal
  rule)". Use "viscosity" only for \f$ \mu \f$ itself.

- <a name="geometric-multigrid"></a>**geometric multigrid**: Multigrid whose
  coarse problems come from coarser grids: the levels of a patch hierarchy, as
  in an FAC preconditioner, or grids coarsened within one level, as in hypre's
  PFMG. Write "geometric multigrid", not "multigrid" alone, wherever algebraic
  multigrid could also be meant.

- <a name="smoother"></a>**smoother**: An iterative method applied on one level
  of a multigrid cycle to reduce the high-frequency components of the error,
  such as `PATCH_GAUSS_SEIDEL` or `RED_BLACK_GAUSS_SEIDEL`. Each application is
  a sweep. An FAC preconditioner applies `num_pre_sweeps` sweeps before the
  coarse-level correction and `num_post_sweeps` after it.

- <a name="fac-preconditioner"></a>**FAC preconditioner**
  (`IBTK::FACPreconditioner`): Geometric multigrid on a patch hierarchy (fast
  adaptive composite grid). Its cycles are `V_CYCLE`, `W_CYCLE`, and `F_CYCLE`.

- <a name="level-solver"></a>**level solver**: A solver for the equations on one
  level. In an FAC preconditioner, the coarse level solver solves on the
  coarsest level. A level solver may also be a smoother on finer levels.

## Fluid models

- <a name="complex-fluid"></a>**complex fluid**: A viscoelastic fluid whose
  extra stress satisfies a constitutive model, such as Oldroyd-B, Giesekus, or
  Rolie-Poly. In prose, write "complex fluid", and write "complex-fluid" before
  a noun. The classes in `src/complex_fluids` use the prefix CF, as in
  `IBAMR::CFINSForcing`.

## Immersed boundary methods

- <a name="eulerian-grid"></a><a name="cartesian-grid"></a>**Eulerian grid**
  or **Cartesian grid**: The grid on which the fluid equations are discretized.

- <a name="lagrangian-mesh"></a> <a name="nodes"></a>
  <a name="ib-points"></a>**Lagrangian mesh**, **nodes**, and **IB points**: The
  discretization of the structure. The structure may be volumetric, so do not
  call it "the boundary". The immersed boundary literature also calls IB points
  "marker points". `IBTK::LDataManager` and `IBAMR::IBMethod` and related
  classes also say "curvilinear mesh" and "Lagrangian nodes"; they are synonyms
  there. In `IBAMR::IBFEMethod` and the other IB classes that use libMesh, the
  IB points are the quadrature points, and "node" means a libMesh node.

- <a name="node"></a>**node**: Name the sense: an IB point of
  `IBTK::LDataManager`, a libMesh node of a finite element mesh, or the node
  centering of SAMRAI patch data. The SAMRAI glossary lists SAMRAI's other
  senses.

- <a name="ib-method"></a>**IB method** (`IBAMR::IBStrategy`): The object that
  couples a structure to the fluid in an `IBAMR::IBHierarchyIntegrator`, such as
  `IBAMR::IBMethod` or `IBAMR::IBFEMethod`.

- <a name="part"></a>**part**: One of the meshes that a class derived from
  `IBAMR::FEMechanicsBase` manages, numbered from zero, as in the argument
  `part` of `IBAMR::FEMechanicsBase` functions.

- <a name="quadrature-point"></a>**quadrature point**: A point of the quadrature
  rule on an element of a finite element mesh. `IBAMR::IBFEMethod` and the other
  IB classes that use libMesh evaluate forces and do spreading and interpolation
  at quadrature points.

- <a name="lagrangian-index"></a>**Lagrangian index**
  (`IBTK::LNodeIndex::getLagrangianIndex()`): The number that identifies an IB
  point for the whole simulation. It does not change when points move between
  MPI processes. Write the kind of any index, such as "Lagrangian index", "PETSc
  index", "patch data index", or "cell index".

- <a name="petsc-index"></a>**PETSc index**: The position of an IB point's
  values in the PETSc vectors of `IBTK::LData`. It changes in a redistribution.
  The local PETSc index (`getLocalPETScIndex()`) counts from zero on each
  process, and the global PETSc index (`getGlobalPETScIndex()`) counts over all
  processes. `IBTK::LDataManager` maps Lagrangian indices to PETSc indices with
  a PETSc application ordering (`AO`).

- <a name="redistribution"></a>**redistribution**: Moving IB points and their
  data to the MPI processes that own the patches containing them, as
  `IBTK::LDataManager::beginDataRedistribution()` and `endDataRedistribution()`
  do.

- <a name="local-nodes"></a><a name="ghost-nodes"></a>**local nodes**
  and **ghost nodes**: The IB points whose owner is this MPI process, and copies
  of the points that lie in the ghost cells of its local patches but have
  another owner (`IBTK::LDataManager::getNumberOfLocalNodes()` and
  `getNumberOfGhostNodes()`). A ghost node is not a ghost cell.

- <a name="target-point"></a>**target point** (`IBAMR::IBTargetPointForceSpec`):
  An IB point tied by a penalty spring to a target position, which approximately
  imposes its position.

- <a name="anchor-point"></a>**anchor point** (`IBAMR::IBAnchorPointSpec`): An
  IB point held in place.

- <a name="force"></a> <a name="force-density"></a>
  <a name="nodal-force"></a>**force**, **force density**, and **nodal force**:
  State which of the three a quantity is, and for a force density, per unit of
  what. In the continuum formulation, the Lagrangian force is a force density.
  `IBAMR::IBMethod` computes nodal forces. `IBAMR::IBFEMethod` computes force
  densities, per unit reference volume for a volumetric structure and per unit
  reference area for a surface. The Eulerian force density \f$ \vect{f} \f$ is
  per unit volume in the current configuration.

- <a name="kernel"></a><a name="kernel-function"></a>**kernel** or **kernel
  function**: The basic function from which a regularized delta function is
  built: the one-dimensional function \f$ \phi \f$, or its tensor product \f$
  \Phi(\vect{x}) = \prod_{i} \phi(x_i) \f$. Name a kernel by its IBAMR name,
  such as `IB_4`, `IB_6`, `BSPLINE_3`, or `COMPOSITE_BSPLINE_32`. Write
  "one-dimensional kernel" if the distinction matters. "Kernel" also names
  Fortran compute routines; write "kernel function" if both could apply. The
  input keys `IB_delta_fcn`, `spread_delta_fcn`, and `interp_delta_fcn` take
  kernel names; the keys stay as they are.

- <a name="regularized-delta-function"></a>**regularized delta function**: The
  kernel rescaled to the grid, \f$ \delta_h(\vect{x}) = \prod_{i} h_i^{-1}
  \phi(x_i / h_i) \f$, with \f$ h_i \f$ the grid spacing in direction \f$ i \f$.
  It is used for spreading and interpolation.

- <a name="stencil-width"></a>**stencil width**: For a kernel, the number of
  grid points in each direction of the stencil that spreading and interpolation
  use (`IBTK::LEInteractor::getStencilSize()`). For a kernel whose support is an
  odd number of cells wide, such as `IB_3`, the stencil is one point wider than
  the support. The IB classes call this number the stencil size; existing names
  stay. SAMRAI uses "stencil width" for the ghost cells of source data that an
  operator reads, and for the ghost width within which a fill pattern sets
  values (see the [SAMRAI glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157)).
  State which sense is meant if both could apply. A kernel's support is the
  closure of the set on which it is nonzero. The support of the IB_3 kernel
  extends 1.5 cells on each side of the point.

- <a name="spreading"></a>**spreading**: The map from a Lagrangian quantity,
  such as nodal forces or a force density, to an Eulerian density with a
  regularized delta function. `IBTK::LDataManager::spread()` spreads densities
  if it is given the curvilinear volume element, and values otherwise. The
  continuum coupling through the Dirac delta distribution is not spreading.

- <a name="interpolation"></a>**interpolation**: In immersed boundary coupling,
  the map from an Eulerian quantity, such as the velocity, to a Lagrangian
  quantity with a regularized delta function (`IBTK::LDataManager::interp()`).
  Because refine operators also interpolate, state which interpolation is meant
  if both could apply.

- <a name="marker-point"></a>**marker point** (`IBTK::MarkerPatchHierarchy`): In
  IBAMR, a passive tracer: a point that moves with the fluid velocity and
  applies no force to the fluid. Also called a particle. Prefer "IB points" or
  "nodes" for the structure, so that "marker points" refers to passive tracers.

- <a name="instrumentation"></a>**instrumentation**: Either the flow meters and
  pressure gauges of `IBAMR::IBInstrumentPanel`, or code added to measure a
  program, such as timers and counters. If both meanings could apply, as in IB
  code, name `IBInstrumentPanel` for the first.

## Continuum mechanics

These are the standard terms of continuum mechanics. Each concept has one name
in IBAMR's prose, and the synonyms listed are also correct.

- <a name="reference-configuration"></a>**reference configuration**: The fixed
  region \f$ \Omega_0^{\mathrm{s}} \f$ on which the reference coordinates of a
  structure are defined. It labels material points and need not be stress free.
  "Reference domain" is a synonym.

- <a name="initial-configuration"></a>**initial configuration**: The region
  \f$ \vect{\chi}(\Omega_0^{\mathrm{s}}, 0) \f$ that a structure occupies at the
  initial time. It is the reference configuration unless an initial coordinate
  mapping is registered, as with
  `IBAMR::FEMechanicsBase::registerInitialCoordinateMappingFunction()`.

- <a name="current-configuration"></a>**current configuration**: The region
  \f$ \Omega_t^{\mathrm{s}} = \vect{\chi}(\Omega_0^{\mathrm{s}}, t) \f$ that a
  structure occupies at time \f$ t \f$. "Current solid domain" and "deformed
  configuration" are synonyms.

- <a name="lagrangian-coordinates"></a> <a name="material-coordinates"></a>
  <a name="reference-coordinates"></a>**Lagrangian coordinates**, **material
  coordinates**, or **reference coordinates**: The coordinates \f$ \vect{X} \in
  \Omega_0^{\mathrm{s}} \f$ that label material points in the reference
  configuration. They do not change as the structure moves, and Lagrangian
  quantities, such as the force density \f$ \vect{F}(\vect{X}, t) \f$, are
  functions of them. The three are synonyms; use the one natural to the context:
  "Lagrangian coordinates" in `IBAMR::IBMethod` and related classes, and
  "reference coordinates" or "material coordinates" in continuum-mechanics text,
  such as on stresses and the deformation gradient.

- <a name="deformation-map"></a>**deformation map**: The map \f$
  \vect{\chi}(\vect{X}, t) \f$ that gives the current position of the material
  point with reference coordinates \f$ \vect{X} \f$. The structure occupies \f$
  \vect{\chi}(\Omega_0^{\mathrm{s}}, t) \f$ at time \f$ t \f$, and \f$ \partial
  \vect{\chi} / \partial t \f$ at fixed \f$ \vect{X} \f$ is the Lagrangian
  velocity \f$ \vect{U} \f$.

- <a name="deformation-gradient"></a>
  <a name="deformation-gradient-tensor"></a>**deformation gradient**
  or **deformation gradient tensor**: The tensor \f$ \tensF = \partial
  \vect{\chi} / \partial \vect{X} \f$, written `FF` in code. Its symbol differs
  from that of the Lagrangian force density \f$ \vect{F} \f$ only in typeface,
  so name the quantity if both appear.

- <a name="jacobian-determinant"></a><a name="volume-ratio"></a>**Jacobian
  determinant** or **volume ratio**: \f$ J = \det \tensF \f$, the ratio of a
  volume element in the current configuration to the corresponding volume
  element in the reference configuration, so that \f$ dv = J \, dV \f$. Write
  "Jacobian determinant", not "Jacobian" alone, which also means the Jacobian
  matrix of a nonlinear system.

- <a name="surface-jacobian-determinant"></a><a name="area-ratio"></a>**surface
  Jacobian determinant** or **area ratio**: \f$ j = J \, \| \tensF^{\invtran}
  \vect{N} \| \f$, the ratio of an area element of a surface in the current
  configuration to the corresponding area element in the reference
  configuration, so that \f$ da = j \, dA \f$. Here \f$ \vect{N} \f$ is the unit
  normal in the reference configuration. It follows from Nanson's relation, \f$
  \vect{n} \, da = J \tensF^{\invtran} \vect{N} \, dA \f$. In
  `IBAMR::IBFEMethod`, `dA_da` is \f$ 1 / j \f$.

- <a name="first-piola-kirchhoff-stress-tensor"></a>
  <a name="first-piola-kirchhoff-stress"></a> <a name="pk1-stress"></a>**first
  Piola-Kirchhoff stress tensor**, **first Piola-Kirchhoff stress**, or **PK1
  stress**: The tensor \f$ \tensP = J \tenssigma \tensF^{\invtran} \f$, which
  gives the force per unit area in the reference configuration. Prefer "stress
  tensor"; "stress" alone is also correct. Users of the classes derived from
  `IBAMR::FEMechanicsBase` supply it through
  `IBAMR::FEMechanicsBase::PK1StressFcnPtr` functions.

- <a name="cauchy-stress-tensor"></a><a name="cauchy-stress"></a>**Cauchy stress
  tensor** or **Cauchy stress**: The tensor \f$ \tenssigma \f$, which gives the
  force per unit area in the current configuration.

- <a name="material-point"></a>**material point**: A point of a structure,
  labeled by its Lagrangian coordinates \f$ \vect{X} \f$.

- <a name="lagrangian-description"></a>
  <a name="eulerian-description"></a>**Lagrangian description** and **Eulerian
  description**: Writing a quantity as a function of the Lagrangian coordinates
  \f$ \vect{X} \f$ and time, or of the position \f$ \vect{x} \f$ in the physical
  domain and time. "Material description" and "spatial description" are
  synonyms.

- <a name="lagrangian-velocity"></a>**Lagrangian velocity**: The velocity
  \f$ \vect{U}(\vect{X}, t) = \partial \vect{\chi} / \partial t \f$ of the
  material point \f$ \vect{X} \f$. "Material velocity" is a synonym. In the
  continuum IB formulation,
  \f$ \vect{U}(\vect{X}, t) = \vect{u}(\vect{\chi}(\vect{X}, t), t) \f$, and
  interpolation discretizes this relation.

- <a name="hyperelastic-material"></a>**hyperelastic material**: A material
  whose stress derives from a strain-energy density.

- <a name="strain-energy-density"></a>
  <a name="strain-energy-function"></a>**strain-energy density**
  or **strain-energy function**: The function \f$ W(\tensF) \f$ that gives the
  stored energy of a hyperelastic material per unit volume in the reference
  configuration, so that \f$ \tensP = \partial W / \partial \tensF \f$.
  "Stored-energy function" is a synonym.

## Input and restart

The [SAMRAI glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) defines input
database, restart database, and object name.
`doc/input-and-restart-databases.md` describes how IBAMR objects use them.

## Tests, changelogs, and pull requests

- <a name="expected-output"></a>**expected output**: The `.output` file that
  `attest` compares with the output of a test run.

- <a name="regression-test"></a>**regression test**: A test whose expected
  output records the current results so that later changes are detected. Write
  "regression test", not "regression".

- <a name="changelog-entry"></a>**changelog entry**: A file in
  `doc/news/changes/major/`, `doc/news/changes/minor/`, or
  `doc/news/changes/incompatibilities/` that describes a user-visible change.
  Describe the behavior users see, in the terms on this page. Do not describe
  internal data structures.

- <a name="indicates"></a><a name="proves"></a>**indicates** and **proves**: In
  pull requests and changelog entries, write "indicates" for an empirical result
  and "proves" only for an analytical one.

## Words to avoid

This table covers text in the repository and in pull requests. Each row
replaces a word only in the sense given in parentheses; the word stays correct
in other senses. Rules about verbs and agency, such as data that "hold",
"keep", or "need" something, are in the Language rules of
`doc/agents/documentation.md`.

| Avoid | Write instead |
| --- | --- |
| row (of cells) | layer, for cells parallel to a boundary; line, for cells along one axis, as in a lexicographic sweep |
| set-up (of a fill's boundary conditions, as in "the set-up changed") | the setting that changed, as in "the extrapolation type changed" |
| coarse extension (alone) | the extension of the coarse data beyond the physical boundary |
| the traction term (for the viscous term of a traction boundary condition) | the viscous part of the `TRACTION` or `PSEUDO_TRACTION` condition, naming which |
| tape, slot, replay (terms from automatic differentiation, for a linear map) | matrix rows, apply, apply the transpose |
| nullspace | null space, or `MatNullSpace` for the PETSc object |
| geometrical multigrid | geometric multigrid |
| placement (of a kernel stencil) | the lower stencil index, as in `stencil_lower` |
| padding, natural number of stencil points (for the stencil of a kernel) | stencil width |
| reach (of a kernel) | support |
| baseline (for a test's expected output) | expected output |
| mark (for a value that a test checks, as in "the mark") | value, as in "the expected value" |
| regression (alone) | regression test |
| check (if the code only asserts) | asserts; add "in Debug builds" only if the assertion is wrapped in `DEBUG_CHECK_ASSERTIONS` or `#ifndef NDEBUG`, because, in IBSAMRAI2, an unwrapped `TBOX_ASSERT` is active in every build |
| purity, important, and other words for an unnamed property | the property, such as "the input vector is unchanged" |
| legacy | deprecated, or name the API |
| parity, live, pin, probe (as working vocabulary from developing a change, such as "pin the value" or "parity between two code paths") | the precise relation or action; "pin" stays for a pinned version |
| `loc` (alone or in a name, such as `touches_wall_loc_idx`) | `location`, as in `location_index`; another complete word, such as `position`; or nothing, if the name is clear without it |
