# Glossary

This page defines the terms used in IBAMR's documentation, comments, error
messages, changelog entries, and pull requests. The term in bold is the one to
write, and the synonyms an entry lists are also correct. SAMRAI terms are
defined in the [SAMRAI glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157)
(proposed in IBAMR/IBSAMRAI2\#157). The table at the end lists words to avoid
and what to write instead.

## Grids and patches

The [SAMRAI glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) defines box,
patch, level, patch hierarchy, physical domain, load balancer, search tree,
patch boundary, owner, ghost cells, ghost box, ghost region, and ghost cell
width.

- <a name="patch-layout"></a>**patch layout**: The boxes of the patches of a
  level and the MPI process that each patch is assigned to, which the [SAMRAI
  glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) calls the box
  configuration and the processor mapping.

- <a name="workload"></a>**workload**
  (`IBTK::HierarchyIntegrator::getWorkloadDataIndex()`): Cell data that estimate
  the cost of computing on each cell. The load balancer uses them as weights.

- <a name="secondary-hierarchy"></a>**secondary hierarchy**
  (`IBTK::SecondaryHierarchy`): A patch hierarchy with the same index space as
  another hierarchy but a different parallel partitioning. `IBAMR::IBFEMethod`
  calls it the scratch hierarchy.

- <a name="owner"></a>**owner**: The MPI process that a patch is assigned to, as
  the [SAMRAI glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) defines it.
  Matrix rows and IB points have owners in the same sense.

- <a name="layer"></a>**layer**: A set of cells parallel to a boundary, one or
  more cells thick, as in "the two layers of ghost cells".

## Patch data

The [SAMRAI glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) defines
centering, cell data, node data, staggered data, side data, face data, edge
data, axis, depth, index class, variable, variable context, and patch data
index.

- <a name="solver-vector"></a>**solver vector**
  (`SAMRAI::solv::SAMRAIVectorReal`): A SAMRAI vector, as the [SAMRAI
  glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) defines it: one or more
  patch data indices on a range of levels, treated by a solver as a single
  vector.

- <a name="component"></a>**component**: A patch data index of a solver vector,
  one of the depth values at an index location, or one coordinate of a vector
  field. Name the sense.

- <a name="copy"></a><a name="reference"></a>**copy** and **reference**: Used as
  in C++. A copy is a separate object with the same contents, and a reference or
  pointer, including `SAMRAI::tbox::Pointer`, refers to the original object.

## Boundaries and ghost filling

The [SAMRAI glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) defines
physical boundary, periodic shift, periodic image, coarse-fine boundary,
boundary box, location index, refine and coarsen operators, fill pattern, fill
ghost width, stencil width, schedule, transaction, and equivalence class.

- <a name="robin-boundary-condition"></a>**Robin boundary condition**: The
  condition \f$ a u + b \partial u / \partial n = g \f$ on the physical
  boundary, with \f$ n \f$ the outward normal.
  `SAMRAI::solv::RobinBcCoefStrategy::setBcCoefs()` sets these boundary
  condition coefficients. A coefficient of the operator, such as the viscosity,
  is an operator coefficient.

- <a name="open-boundary"></a>**open boundary**: A part of the physical boundary
  through which fluid can enter or leave the domain. In IBAMR, the normal
  velocity there has a `TRACTION` or `PSEUDO_TRACTION` condition.

- <a name="coarse-fine-interface"></a>**coarse-fine interface**: Defined with
  the coarse-fine boundary in the [SAMRAI
  glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157). Identifiers abbreviate
  it as CF, as in `IBTK::CartCellDoubleQuadraticCFInterpolation`, but the
  complex-fluid classes also use the prefix CF.

- <a name="coarse-fine-synchronization"></a>**coarse-fine synchronization**:
  Replacing the coarse values on the faces of a coarse-fine interface with the
  restriction of the fine values there
  (`IBTK::HierarchyMathOps::synchronizeCoarseFineBoundary()`).

- <a name="ghost-filling"></a>**ghost filling**
  (`IBTK::HierarchyGhostCellInterpolation`): Setting the ghost values of patch
  data by copying from neighboring patches, interpolating at coarse-fine
  interfaces, and applying physical boundary conditions.

- <a name="physical-boundary-operator"></a>**physical boundary operator**: An
  object that sets ghost values at physical boundaries through
  `SAMRAI::xfer::RefinePatchStrategy::setPhysicalBoundaryConditions()`, such as
  `IBTK::CartSideRobinPhysBdryOp` or `IBTK::CartExtrapPhysBdryOp`. Class names
  abbreviate it as `PhysBdryOp`.

- <a name="extension"></a>**extension** (of data beyond a physical boundary):
  Values set outside the physical domain so that a stencil can be applied next
  to the boundary. Extrapolation is one way to compute an extension.

## Time stepping

- <a name="explicit"></a> <a name="semi-implicit"></a>
  <a name="fully-implicit"></a>**explicit**, **semi-implicit**, and **fully
  implicit**: Defined by the terms that are evaluated at the start and at the
  end of the time step.

- <a name="time-step"></a><a name="time-step-size"></a>**time step**
  and **time-step size**: The time step is the interval \f$ [t^n, t^{n+1}] \f$,
  and the time-step size is \f$ \Delta t = t^{n+1} - t^n \f$. A method that
  advances through time steps is a time-stepping scheme.

- <a name="hierarchy-integrator"></a>**hierarchy integrator**
  (`IBTK::HierarchyIntegrator`): An object that advances the data on a patch
  hierarchy through time steps and regrids the hierarchy. It may own child
  integrators, as `IBAMR::IBHierarchyIntegrator` owns an
  `IBAMR::INSHierarchyIntegrator`.

- <a name="cycle"></a>**cycle**: One pass of a hierarchy integrator over a time
  step. A time step takes `num_cycles` cycles, as in a predictor-corrector
  scheme.

## Linear algebra and solvers

- <a name="matrix"></a> <a name="row"></a> <a name="apply"></a>
  <a name="transpose"></a>**matrix**, **row**, **apply**, and **transpose**: The
  linear-algebra terms for a linear map. A matrix acts on degrees of freedom,
  not on a physical domain, and a row is a row of a matrix.

- <a name="krylov-solver"></a>**Krylov solver**
  (`IBTK::PETScKrylovLinearSolver`, PETSc's `KSP`): An iterative solver for a
  linear system, such as GMRES or CG, named by its PETSc name (`ksp_type`). A
  `KSP` that only applies its preconditioner (`preonly`) is not a Krylov method.

- <a name="preconditioner"></a>**preconditioner** (PETSc's `PC`): An approximate
  inverse that a Krylov solver applies to speed up convergence, such as an FAC
  preconditioner.

- <a name="newton-solver"></a>**Newton solver**
  (`IBTK::PETScNewtonKrylovSolver`, PETSc's `SNES`): A solver for a nonlinear
  system that solves a linear system with the Jacobian operator
  (`IBTK::JacobianOperator`) at each iteration.

- <a name="operator"></a>**operator**: Name the kind: a linear operator
  (`IBTK::LinearOperator`), a refine or coarsen operator, a physical boundary
  operator, or a convective operator.

- <a name="options-prefix"></a>**options prefix** (input key `options_prefix`):
  The string that PETSc puts in front of a solver's option names in the PETSc
  options database, so that each solver has its own options.

- <a name="relative-and-absolute-residual-tolerances"></a>**relative and
  absolute residual tolerances** (`rel_residual_tol`, `abs_residual_tol`): The
  convergence tolerances of an iterative solver, which PETSc calls `rtol` and
  `atol`.

- <a name="shell-matrix"></a>**shell matrix** (PETSc's `MATSHELL`): A PETSc
  matrix defined only by the function that applies it. IBTK wraps linear
  operators as shell matrices.

- <a name="null-space"></a>**null space** (PETSc's `MatNullSpace`): The vectors
  that an operator maps to zero, named by a basis, as in "the null space
  contains the constant pressure vector".

- <a name="schur-complement"></a>**Schur complement**: Named by its variables,
  as in "pressure Schur complement".

- <a name="c-and-d-coefficients"></a>**C and D coefficients**
  (`SAMRAI::solv::PoissonSpecifications`): The coefficients of the operator \f$
  C u + \nabla \cdot (D \nabla u) \f$. In a viscous solve, the D coefficient is
  \f$ -K \mu \f$, with \f$ K \f$ the weight of the implicit viscous term, and
  only \f$ \mu \f$ is the viscosity.

- <a name="geometric-multigrid"></a>**geometric multigrid**: Multigrid whose
  coarse problems come from coarser grids: the levels of a patch hierarchy, as
  in an FAC preconditioner, or grids coarsened within one level, as in hypre's
  PFMG.

- <a name="smoother"></a>**smoother**: An iterative method applied on one level
  of a multigrid cycle to reduce the high-frequency components of the error,
  such as `RED_BLACK_GAUSS_SEIDEL`. Each application is a sweep.

- <a name="fac-preconditioner"></a>**FAC preconditioner**
  (`IBTK::FACPreconditioner`): Geometric multigrid on a patch hierarchy (fast
  adaptive composite grid).

- <a name="level-solver"></a>**level solver**: A solver for the equations on one
  level, such as the coarse level solver of an FAC preconditioner.

## Fluid models

- <a name="complex-fluid"></a>**complex fluid**: A viscoelastic fluid whose
  extra stress satisfies a constitutive model, such as Oldroyd-B. The classes in
  `src/complex_fluids` use the prefix CF, as in `IBAMR::CFINSForcing`.

## Immersed boundary methods

- <a name="eulerian-grid"></a><a name="cartesian-grid"></a>**Eulerian grid**
  or **Cartesian grid**: The grid on which the fluid equations are discretized.

- <a name="lagrangian-mesh"></a> <a name="nodes"></a>
  <a name="ib-points"></a>**Lagrangian mesh**, **nodes**, and **IB points**: The
  discretization of the structure, which may be volumetric. `IBTK::LDataManager`
  and `IBAMR::IBMethod` also say "curvilinear mesh" and "Lagrangian nodes". In
  the IB classes that use libMesh, the IB points are the quadrature points.

- <a name="node"></a>**node**: An IB point of `IBTK::LDataManager`, a libMesh
  node of a finite element mesh, or the node centering of SAMRAI patch data.
  Name the sense.

- <a name="ib-method"></a>**IB method** (`IBAMR::IBStrategy`): The object that
  couples a structure to the fluid in an `IBAMR::IBHierarchyIntegrator`, such as
  `IBAMR::IBMethod` or `IBAMR::IBFEMethod`.

- <a name="part"></a>**part**: One of the meshes that a class derived from
  `IBAMR::FEMechanicsBase` manages, numbered from zero.

- <a name="quadrature-point"></a>**quadrature point**: A point of the quadrature
  rule on an element of a finite element mesh.

- <a name="lagrangian-index"></a>**Lagrangian index**
  (`IBTK::LNodeIndex::getLagrangianIndex()`): The number that identifies an IB
  point for the whole simulation. It does not change when points move between
  MPI processes.

- <a name="petsc-index"></a>**PETSc index**: The position of an IB point's
  values in the PETSc vectors of `IBTK::LData`, local (`getLocalPETScIndex()`)
  or global (`getGlobalPETScIndex()`). It changes in a redistribution.

- <a name="redistribution"></a>**redistribution**: Moving IB points and their
  data to the MPI processes that own the patches containing them
  (`IBTK::LDataManager::beginDataRedistribution()`).

- <a name="local-nodes"></a><a name="ghost-nodes"></a>**local nodes**
  and **ghost nodes**: The IB points whose owner is this MPI process, and copies
  of the points that lie in the ghost cells of its local patches but have
  another owner. A ghost node is not a ghost cell.

- <a name="force"></a> <a name="force-density"></a>
  <a name="nodal-force"></a>**force**, **force density**, and **nodal force**: A
  force, a force per unit area or volume, and the force on one IB point.
  `IBAMR::IBMethod` computes nodal forces, and `IBAMR::IBFEMethod` computes
  force densities per unit reference volume or area. The Eulerian force density
  \f$ \vect{f} \f$ is per unit volume in the current configuration.

- <a name="kernel"></a><a name="kernel-function"></a>**kernel** or **kernel
  function**: The one-dimensional function \f$ \phi \f$ from which a regularized
  delta function is built, or its tensor product, named as in `IB_4` or
  `BSPLINE_3`. "Kernel" also names Fortran compute routines; write "kernel
  function" if both could apply.

- <a name="regularized-delta-function"></a>**regularized delta function**: The
  kernel rescaled to the grid, \f$ \delta_h(\vect{x}) = \prod_{i} h_i^{-1}
  \phi(x_i / h_i) \f$, with \f$ h_i \f$ the grid spacing in direction \f$ i \f$.

- <a name="stencil-width"></a>**stencil width**: For a kernel, the number of
  grid points in each direction of the stencil that spreading and interpolation
  use, which the IB classes call the stencil size
  (`IBTK::LEInteractor::getStencilSize()`). The [SAMRAI
  glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) defines the SAMRAI
  sense. A kernel's support is the closure of the set on which it is nonzero.

- <a name="spreading"></a>**spreading**: The map from a Lagrangian quantity,
  such as nodal forces or a force density, to an Eulerian density with a
  regularized delta function. The continuum coupling through the Dirac delta
  distribution is not spreading.

- <a name="interpolation"></a>**interpolation**: In immersed boundary coupling,
  the map from an Eulerian quantity, such as the velocity, to a Lagrangian
  quantity with a regularized delta function (`IBTK::LDataManager::interp()`).

- <a name="marker-point"></a>**marker point** (`IBTK::MarkerPatchHierarchy`): A
  passive tracer, a point that moves with the fluid velocity and applies no
  force to the fluid. The immersed boundary literature also calls IB points
  marker points.

- <a name="instrumentation"></a>**instrumentation**: Either the flow meters and
  pressure gauges of `IBAMR::IBInstrumentPanel`, or code added to measure a
  program, such as timers and counters.

## Continuum mechanics

- <a name="reference-configuration"></a>**reference configuration**: The fixed
  region \f$ \Omega_0^{\mathrm{s}} \f$ on which the reference coordinates of a
  structure are defined. It need not be stress free. "Reference domain" is a
  synonym.

- <a name="initial-configuration"></a>**initial configuration**: The region that
  a structure occupies at the initial time. It is the reference configuration
  unless an initial coordinate mapping is registered
  (`IBAMR::FEMechanicsBase::registerInitialCoordinateMappingFunction()`).

- <a name="current-configuration"></a>**current configuration**: The region \f$
  \Omega_t^{\mathrm{s}} = \vect{\chi}(\Omega_0^{\mathrm{s}}, t) \f$ that a
  structure occupies at time \f$ t \f$. "Current solid domain" and "deformed
  configuration" are synonyms.

- <a name="lagrangian-coordinates"></a> <a name="material-coordinates"></a>
  <a name="reference-coordinates"></a>**Lagrangian coordinates**, **material
  coordinates**, or **reference coordinates**: The coordinates \f$ \vect{X} \in
  \Omega_0^{\mathrm{s}} \f$ that label material points in the reference
  configuration. The three are synonyms.

- <a name="deformation-map"></a>**deformation map**: The map \f$
  \vect{\chi}(\vect{X}, t) \f$ that gives the current position of the material
  point \f$ \vect{X} \f$.

- <a name="deformation-gradient"></a>
  <a name="deformation-gradient-tensor"></a>**deformation gradient**
  or **deformation gradient tensor**: The tensor \f$ \tensF = \partial
  \vect{\chi} / \partial \vect{X} \f$, written `FF` in code.

- <a name="jacobian-determinant"></a><a name="volume-ratio"></a>**Jacobian
  determinant** or **volume ratio**: \f$ J = \det \tensF \f$, so that \f$ dv = J
  \, dV \f$.

- <a name="surface-jacobian-determinant"></a><a name="area-ratio"></a>**surface
  Jacobian determinant** or **area ratio**: \f$ j = J \, \| \tensF^{\invtran}
  \vect{N} \| \f$, with \f$ \vect{N} \f$ the unit normal in the reference
  configuration, so that \f$ da = j \, dA \f$. In `IBAMR::IBFEMethod`, `dA_da`
  is \f$ 1 / j \f$.

- <a name="first-piola-kirchhoff-stress-tensor"></a>
  <a name="first-piola-kirchhoff-stress"></a> <a name="pk1-stress"></a>**first
  Piola-Kirchhoff stress tensor**, **first Piola-Kirchhoff stress**, or **PK1
  stress**: The tensor \f$ \tensP = J \tenssigma \tensF^{\invtran} \f$, which
  gives the force per unit area in the reference configuration
  (`IBAMR::FEMechanicsBase::PK1StressFcnPtr`).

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

- <a name="lagrangian-velocity"></a>**Lagrangian velocity**: The velocity \f$
  \vect{U}(\vect{X}, t) = \partial \vect{\chi} / \partial t \f$ of the material
  point \f$ \vect{X} \f$. "Material velocity" is a synonym.

- <a name="hyperelastic-material"></a>**hyperelastic material**: A material
  whose stress derives from a strain-energy density.

- <a name="strain-energy-density"></a>
  <a name="strain-energy-function"></a>**strain-energy density**
  or **strain-energy function**: The function \f$ W(\tensF) \f$ that gives the
  stored energy per unit reference volume, so that \f$ \tensP = \partial W /
  \partial \tensF \f$. "Stored-energy function" is a synonym.

## Input and restart

The [SAMRAI glossary](https://github.com/IBAMR/IBSAMRAI2/pull/157) defines input
database, restart database, and object name.
`doc/input-and-restart-databases.md` describes how IBAMR objects use them.

## Tests, changelogs, and pull requests

- <a name="expected-output"></a>**expected output**: The `.output` file that
  `attest` compares with the output of a test run.

- <a name="regression-test"></a>**regression test**: A test whose expected
  output records the current results so that later changes are detected.

- <a name="changelog-entry"></a>**changelog entry**: A file in
  `doc/news/changes/major/`, `doc/news/changes/minor/`, or
  `doc/news/changes/incompatibilities/` that describes a user-visible change.

## Words to avoid

Each row replaces a word only in the sense given in parentheses.

| Avoid | Write instead |
| --- | --- |
| row (of cells) | layer, for cells parallel to a boundary; line, for cells along one axis |
| the boundary (for a structure that may be volumetric) | the structure |
| markers (for IB points) | IB points or nodes |
| coarse extension (alone) | the extension of the coarse data beyond the physical boundary |
| the traction term (for the viscous term of a traction boundary condition) | the viscous part of the `TRACTION` or `PSEUDO_TRACTION` condition |
| Jacobian (alone) | Jacobian operator or Jacobian determinant |
| nullspace | null space |
| geometrical multigrid | geometric multigrid |
| multigrid (alone, where algebraic multigrid could be meant) | geometric multigrid or algebraic multigrid |
| padding (for the stencil of a kernel) | stencil width |
| reach (of a kernel) | support |
| baseline (for a test's expected output) | expected output |
| regression (alone) | regression test |
| `loc` (alone or in a name, such as `touches_wall_loc_idx`) | `location`, as in `location_index`; another complete word, such as `position`; or nothing |
