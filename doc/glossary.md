# Glossary

This page defines the terms used in IBAMR's documentation, comments, error
messages, changelog entries, and pull requests. Each concept has one preferred
name, and the synonyms an entry lists are also correct. If a word has more than
one sense, state which one is meant wherever the context leaves it open.

- Use the terms on this page. If a SAMRAI, PETSc, or deal.II class defines
  a term, the entry names that class, and its documentation is the reference.
- For a concept the glossary does not list, use the term from SAMRAI, PETSc,
  deal.II, or the numerical-methods literature, defined where it is first used.
- A PR may introduce a new term only if all three hold: (1) no glossary,
  SAMRAI, PETSc, deal.II, or literature term names the concept; (2) the
  concept recurs, across files, in an API, or in the documentation, so the
  name saves more words than it costs; (3) the term is defined once where
  readers first meet it, and the same PR adds it to the glossary. Names of
  internal structs and classes are terms too.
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

- **box** (`SAMRAI::hier::Box`): A logically rectangular set of cell indices,
  given by its lower and upper cell indices. Boxes are in cell index space for
  every centering.

- **patch** (`SAMRAI::hier::Patch`): A box of cells on one level, together with
  the data defined on those cells. Each patch is assigned to one MPI process.

- **level** (`SAMRAI::hier::PatchLevel`): The patches with the same grid
  spacing. Level `ln + 1` refines part of level `ln` by the refinement ratio.

- **patch hierarchy** (`SAMRAI::hier::PatchHierarchy`): The levels of a locally
  refined Cartesian grid. Level 0 is the coarsest.

- **patch layout**: The boxes of the patches of a level and the MPI process that
  each patch is assigned to (`SAMRAI::hier::ProcessorMapping`). A regrid can
  replace the `PatchLevel` object of a level without changing its patch layout.

- **load balancer** (`SAMRAI::mesh::LoadBalancer`): The object that splits the
  boxes of a new level and assigns the patches to MPI processes. Write that it
  splits boxes, as SAMRAI's documentation does.

- **workload** (`IBTK::HierarchyIntegrator::getWorkloadDataIndex()`): Cell data
  that estimate the cost of computing on each cell. The load balancer uses them
  as weights when it assigns patches to MPI processes. Integrators and IB
  methods add their own estimates, as with `workload_quad_point_weight`.

- **spatial index**: A data structure that finds the boxes that intersect a
  query box faster than checking every box, such as `SAMRAI::hier::BoxTree`.
  Write "spatial index" or name the class; a bare "index" means a patch data
  index or a cell index.

- **physical domain** (`SAMRAI::hier::GridGeometry::getPhysicalDomain()`): The
  union of a list of boxes on the coarsest level. It may consist of several
  boxes. A point is outside the physical domain if it lies outside every one of
  these boxes.

- **notch**: A region outside the physical domain that boxes of the domain bound
  on two or more sides, such as the region next to the reentrant corner of an
  L-shaped domain.

- **seam**: The faces where two boxes of the physical domain meet. A seam lies
  inside the domain; it is not part of the physical boundary.

- **secondary hierarchy** (`IBTK::SecondaryHierarchy`): A patch hierarchy with
  the same index space as another hierarchy but a different parallel
  partitioning. `IBAMR::IBFEMethod` calls its secondary hierarchy the scratch
  hierarchy (input key `use_scratch_hierarchy`); keep that name for IBFEMethod's
  object, and write "secondary hierarchy" or `IBTK::SecondaryHierarchy` for the
  class.

- **patch boundary**: The boundary of the box of a patch. Node, side, face, and
  edge data have values on it, and adjacent patches each store a value at the
  same location (`SAMRAI::hier::Variable::dataLivesOnPatchBorder()`). Write
  "patch boundary", and "the value stored on patch `k`" for one patch's value
  there.

- **owner**: The patch whose value is used for a location that several patches
  store, such as a value on a patch boundary or the interior value behind
  another patch's ghost cell. The owner of a ghost cell is the patch whose box
  contains it or a periodic image of it. If adjacent patches both contain a
  location, state the rule that picks the owner, such as the patch with the
  highest touching cell. PETSc and deal.II use "owned" in the same sense for
  rows and cells.

- **junction**: A point or edge where three or more patches meet.

- **ghost cells**: Storage outside the box of a patch. Ghost values come from
  neighboring patches, from coarser levels, or from boundary conditions. The
  ghost box (`SAMRAI::hier::PatchData::getGhostBox()`) is the box of a patch
  grown by the ghost cell width. The ghost region is the part of the ghost box
  outside the box of the patch.

- **ghost cell width** (`SAMRAI::hier::IntVector`): The number of cells of ghost
  storage outside the box of a patch in each direction.

- **layer**: A set of cells parallel to a boundary, one or more cells thick, as
  in "the two layers of ghost cells", "a ghost layer two cells wide", and
  `num_inward_layers`.

## Patch data

- **centering**: The location of data values relative to a cell: cell, side,
  face, edge, or node. Name the centering by the SAMRAI data class, as in "side
  data".

- **cell data** (`SAMRAI::pdat::CellData`): Values at cell centers, stored in
  one array.

- **node data** (`SAMRAI::pdat::NodeData`): Values at cell vertices, stored in
  one array.

- **staggered data**: Side, face, and edge data: centerings that store one array
  per axis.

- **axis**: For staggered data, the coordinate direction that selects one of the
  `NDIM` arrays: the normal direction for side and face data, and the tangent
  direction for edge data. SAMRAI uses this name in
  `SAMRAI::pdat::SideIndex::getAxis()` and `SAMRAI::pdat::EdgeData`. Do not call
  an axis an orientation, or call staggered data oriented. An orientation is one
  of the two choices of sign for a normal or tangent vector. Side data may store
  arrays for only some axes (`SideData::getDirectionVector()`); write that the
  data "have an array for every axis" or "have arrays for only some axes".

- **side data** (`SAMRAI::pdat::SideData`): Values at the centers of cell sides,
  stored in one array per axis. The array for axis `d` contains the values on
  the sides normal to direction `d`. IBAMR's staggered-grid discretizations
  store the velocity as side data. Its values lie on cell faces, which may also
  be called cell sides, as is natural in two spatial dimensions. Call the data
  itself side data, not face data.

- **face data** (`SAMRAI::pdat::FaceData`): The same locations as side data. The
  indices of each array are permuted so that the normal direction is the
  fastest-varying index.

- **edge data** (`SAMRAI::pdat::EdgeData`): Values on cell edges, stored in one
  array per axis. The array for axis `d` contains the values on the edges
  parallel to direction `d`. In two spatial dimensions, the edges are cell
  sides: the array for axis 0 contains the values on the sides normal to
  direction 1.

- **index type**: The SAMRAI class that indexes the values of a centering:
  `pdat::CellIndex`, `NodeIndex`, `SideIndex`, `FaceIndex`, or `EdgeIndex`. The
  native index type of patch data is the index type of its own centering.

- **depth**: The number of values at each index location, such as the `NDIM`
  components of a vector field that is stored as cell data.

- **variable** (`SAMRAI::hier::Variable`): A description of a quantity: its
  name, centering, depth, and data type. A variable contains no values.

- **variable context** (`SAMRAI::hier::VariableContext`): A label that
  distinguishes data for the same variable, such as current, new, and scratch
  data.

- **patch data index**: The integer that
  `SAMRAI::hier::VariableDatabase::registerVariableAndContext()` returns for a
  variable, a context, and a ghost cell width. It identifies the same patch data
  on every patch.

- **vector** (`SAMRAI::solv::SAMRAIVectorReal`): One or more patch data indices
  on a range of levels, treated by a solver as a single vector. Each patch data
  index in it is a component of the vector. A variable is not a vector, and
  neither is a patch data index.

- **copy** and **reference**: Used as in C++. A copy is a separate value or
  object with the same contents, so changing it leaves the original unchanged,
  as with SAMRAI's `PatchData::copy()`. A reference or pointer, including
  `SAMRAI::tbox::Pointer`, refers to the original object itself. Do not call a
  reference a copy.

## Boundaries and ghost filling

- **physical boundary**: The boundary of the physical domain. Boundary
  conditions determine the ghost values there, except in periodic directions.

- **Robin boundary condition**: The condition
  \f$ a u + b \partial u / \partial n = g \f$ on the physical boundary, with
  \f$ n \f$ the outward normal.
  `SAMRAI::solv::RobinBcCoefStrategy::setBcCoefs()` sets the coefficients in
  `acoef_data`, `bcoef_data`, and `gcoef_data`. The class documentation writes
  them as \f$ \alpha \f$, \f$ \beta \f$, and \f$ \gamma \f$.

- **open boundary**: A part of the physical boundary through which fluid can
  enter or leave the domain, so that the normal velocity is not prescribed
  there. In IBAMR the normal velocity at an open boundary has a `TRACTION` or
  `PSEUDO_TRACTION` condition. Name these conditions if the difference
  between them matters.

- **periodic shift** and **periodic image**: In a periodic direction, the
  periodic shift (`SAMRAI::hier::GridGeometry::getPeriodicShift()`) is the
  number of cells of a level across the physical domain. The periodic image of a
  box or an index is that box or index translated by an integer multiple of the
  periodic shift.

- **coarse-fine interface**: The cell faces between a fine level and the coarser
  cells next to it: the part of the boundary of a fine level that is not shared
  with another patch of the same level or a periodic image of one, and does not
  lie on a nonperiodic part of the physical boundary. It can lie on a periodic
  part of the physical boundary. Level 0 has no coarse-fine interface. In prose,
  write "coarse-fine". Existing identifiers abbreviate it as CF, as in
  `IBTK::CartCellDoubleQuadraticCFInterpolation`, `cf_bdry`, and the
  `cf_interface` directory. New identifiers spell out `CoarseFine`, because the
  complex-fluid classes also use the prefix CF.

- **coarse-fine boundary** (`SAMRAI::hier::CoarseFineBoundary`): The boundary
  boxes of a fine level along its coarse-fine interface: the ghost cells just
  outside the interface. Use this name for the SAMRAI object and its boxes, and
  "coarse-fine interface" for the faces themselves.

- **coarse-fine synchronization**: Replacing the coarse values on the faces of a
  coarse-fine interface with the restriction of the fine values there, as
  `IBTK::HierarchyMathOps::synchronizeCoarseFineBoundary()` does.

- **boundary box** (`SAMRAI::hier::BoundaryBox`): A box that describes one piece
  of the boundary of a patch. Its codimension (`getBoundaryType()`) is 1 for a
  side, 2 for an edge in three spatial dimensions or a node in two, and 3 for a
  node in three spatial dimensions.

- **location index** (`SAMRAI::hier::BoundaryBox::getLocationIndex()`): The
  number of the side, edge, or node of a patch that a boundary box lies on. For
  codimension 1, location index `2 d` is the lower side and `2 d + 1` the upper
  side in direction `d`. Use SAMRAI's numbering for any index over the sides of
  a patch.

- **refine operator** and **coarsen operator**: The spatial interpolation from a
  coarse level to a fine level, and the restriction from a fine level to a
  coarse level. They are registered with the grid geometry by name, as in
  `"CONSERVATIVE_LINEAR_REFINE"`.

- **ghost filling** (`IBTK::HierarchyGhostCellInterpolation`): Setting the ghost
  values of patch data: copying from neighboring patches, interpolating at
  coarse-fine interfaces, and applying physical boundary conditions. SAMRAI
  performs the copies and refinement with `SAMRAI::xfer::RefineSchedule`.

- **fill pattern** (`SAMRAI::xfer::VariableFillPattern`): The rule that selects
  which indices of the destination a refine schedule sets. The default,
  `SAMRAI::xfer::BoxGeometryFillPattern`, sets every ghost cell;
  `IBTK::CellNoCornersFillPattern` and `IBTK::SideNoCornersFillPattern` leave
  out the corners. Name a fill pattern by its class.

- **fill width**: The number of ghost cells in each direction that a fill sets:
  the ghost cell width, or less if the fill pattern's stencil width
  (`SAMRAI::xfer::VariableFillPattern::getStencilWidth()`) is smaller.

- **schedule** and **transaction** (`SAMRAI::tbox::Schedule`,
  `SAMRAI::tbox::Transaction`): A transaction moves the values of one source
  patch to a box of one destination patch, which may be on another MPI process,
  possibly shifted by a periodic shift. A schedule is a set of transactions that
  run together, as in `SAMRAI::xfer::RefineSchedule`. Use "transaction" for one
  such movement of values, also in the names of structs that describe one.

- **equivalence class** (`SAMRAI::xfer::RefineClasses`): A set of refine items
  that can share one communication pattern in a refine schedule. The first item
  registered in a class is its representative (`getClassRepresentative()`).

- **physical boundary operator** (`IBTK::RobinPhysBdryPatchStrategy`): An object
  that sets ghost values at physical boundaries, such as
  `IBTK::CartSideRobinPhysBdryOp` and `IBTK::CartExtrapPhysBdryOp`. Class names
  abbreviate it as `PhysBdryOp`. Name a particular operator by its class or by
  what it imposes.

- **extension** (of data beyond a physical boundary): Values set outside the
  physical domain so that a stencil can be applied next to the boundary, as in
  "the extension of the coarse data beyond the physical boundary" before
  coarse-fine interpolation. Extrapolation is one way to compute an extension.
  Say what is extended and beyond which boundary.

## Time stepping

- **explicit**, **semi-implicit**, and **fully implicit**: Define these by the
  terms that are evaluated at the start and at the end of the time step.

- **time step** and **time-step size**: The time step is the interval
  \f$ [t^n, t^{n+1}] \f$. The time-step size is
  \f$ \Delta t = t^{n+1} - t^n \f$. Write "time-stepping scheme".

- **hierarchy integrator** (`IBTK::HierarchyIntegrator`): An object that
  advances the data on a patch hierarchy through time steps and regrids the
  hierarchy every `regrid_interval` steps. It may own child integrators, such
  as the fluid solver of an IB integrator.

- **cycle**: One pass of a hierarchy integrator over a time step. A time step
  takes `num_cycles` cycles, as in a predictor-corrector scheme.

## Linear algebra and solvers

- **matrix**, **row**, **apply**, and **transpose**: Use linear-algebra terms
  for linear maps. A matrix acts on degrees of freedom, not on a physical
  domain. Use "row" only for a row of a matrix.

- **Krylov solver** (`IBTK::PETScKrylovLinearSolver`, PETSc's `KSP`): An
  iterative solver for a linear system, such as GMRES or CG. Name the method
  if it matters, by its PETSc name (`ksp_type`).

- **preconditioner** (PETSc's `PC`): An approximate inverse that a Krylov solver
  applies to speed up convergence, such as an FAC preconditioner. Name it by
  its class or by its PETSc name (`pc_type`).

- **Newton solver** (`IBTK::PETScNewtonKrylovSolver`, PETSc's `SNES`): A solver
  for a nonlinear system that solves a linear system with the Jacobian at each
  iteration. Write "Jacobian operator" (`IBTK::JacobianOperator`) for that
  linear map, not "Jacobian" alone.

- **operator**: Name the kind: a linear operator (`IBTK::LinearOperator`), a
  refine or coarsen operator, a physical boundary operator, or a convective
  operator.

- **options prefix** (input key `options_prefix`): The string that PETSc puts in
  front of a solver's option names, such as `ksp_type`, in the PETSc options
  database, so that each solver has its own options.

- **relative and absolute residual tolerances** (`rel_residual_tol`,
  `abs_residual_tol`): The convergence tolerances of an iterative solver, which
  PETSc calls `rtol` and `atol`.

- **shell matrix** (PETSc's `MatShell`): A PETSc matrix defined only by the
  function that applies it. IBTK wraps linear operators as shell matrices.

- **null space**: Name its basis vectors, as in "the null space contains the
  constant pressure vector". Write "null space" as two words in prose; existing
  identifiers such as `setNullSpace()` and `d_nullspace_*` are unchanged.
  PETSc's object for a null space is a `MatNullSpace`; name it that way if the
  text means the object.

- **Schur complement**: Name it by its variables, as in "pressure Schur
  complement".

- **C and D coefficients** (`SAMRAI::solv::PoissonSpecifications`): The
  coefficients of the operator \f$ C u + \nabla \cdot (D \nabla u) \f$. Write
  "the D coefficient", and say at first use what it is, as in "the D
  coefficient, which is \f$ -K \mu \f$, with \f$ K \f$ the weight of the
  implicit viscous term (1/2 for the trapezoidal rule)". Use "viscosity" only
  for \f$ \mu \f$ itself.

- **geometric multigrid**: Multigrid on the levels of a grid. Write "geometric
  multigrid", not "multigrid" alone, wherever algebraic multigrid could also be
  meant.

- **smoother**: An iterative method applied on one level of a multigrid cycle to
  reduce the high-frequency components of the error, such as
  `PATCH_GAUSS_SEIDEL` or `RED_BLACK_GAUSS_SEIDEL`. Each application is a sweep.
  An FAC preconditioner applies `num_pre_sweeps` sweeps before the coarse-level
  correction and `num_post_sweeps` after it.

- **FAC preconditioner** (`IBTK::FACPreconditioner`): Geometric multigrid on a
  patch hierarchy (fast adaptive composite grid). Its cycles are `V_CYCLE`,
  `W_CYCLE`, and `F_CYCLE`.

- **level solver**: A solver for the equations on one level. In an FAC
  preconditioner, the coarse level solver solves on the coarsest level. A level
  solver may also be a smoother on finer levels.

## Fluid models

- **complex fluid**: A viscoelastic fluid whose extra stress satisfies a
  constitutive model, such as Oldroyd-B, Giesekus, or Rolie-Poly. In prose,
  write "complex fluid", and write "complex-fluid" before a noun. The classes in
  `src/complex_fluids` use the prefix CF, as in `IBAMR::CFINSForcing`.

## Immersed boundary methods

- **Eulerian grid** or **Cartesian grid**: The grid on which the fluid equations
  are discretized.

- **Lagrangian mesh**, **nodes**, and **IB points**: The discretization of the
  structure. The structure may be volumetric, so do not call it "the boundary".
  The immersed boundary literature also calls IB points "marker points".
  `IBTK::LDataManager` and `IBAMR::IBMethod` and related classes also say
  "curvilinear mesh"; it is a synonym there.

- **Lagrangian index** (`IBTK::LNodeIndex::getLagrangianIndex()`): The number
  that identifies an IB point for the whole simulation. It does not change when
  points move between MPI processes. Write the kind of any index, such as
  "Lagrangian index", "PETSc index", "patch data index", or "cell index".

- **PETSc index**: The position of an IB point's values in the PETSc vectors of
  `IBTK::LData`. It changes when points are redistributed. The local PETSc
  index (`getLocalPETScIndex()`) counts from zero on each process, and the
  global PETSc index (`getGlobalPETScIndex()`) counts over all processes.
  `IBTK::LDataManager` maps Lagrangian indices to PETSc indices with a PETSc
  application ordering (`AO`).

- **local nodes** and **ghost nodes**: The IB points whose owner is this MPI
  process, and copies of points owned by other processes that this process also
  needs (`IBTK::LDataManager::getNumberOfLocalNodes()` and
  `getNumberOfGhostNodes()`). Ghost nodes are unrelated to ghost cells.

- **force**, **force density**, and **nodal force**: State which of the three a
  quantity is, and for a force density, per unit of what. In the continuum
  formulation, the Lagrangian force is a force density. `IBAMR::IBMethod`
  computes nodal forces. `IBAMR::IBFEMethod` computes force densities, per unit
  reference volume for a volumetric structure and per unit reference area for a
  surface. The
  Eulerian force density \f$ \vect{f} \f$ is per unit volume in the current
  configuration.

- **kernel** or **kernel function**: The basic function from which a
  regularized delta function is built: the one-dimensional function
  \f$ \phi \f$, or its tensor product
  \f$ \Phi(\vect{x}) = \prod_{i} \phi(x_i) \f$. Name a kernel by its IBAMR
  name, such as `IB_4`, `IB_6`, `BSPLINE_3`, or `COMPOSITE_BSPLINE_32`. Write
  "one-dimensional kernel" if the distinction matters. "Kernel" also names
  Fortran compute routines; write "kernel function" if both could apply.

- **regularized delta function**: The kernel rescaled to the grid,
  \f$ \delta_h(\vect{x}) = \prod_{i} h_i^{-1} \phi(x_i / h_i) \f$, with
  \f$ h_i \f$ the grid spacing in direction \f$ i \f$. It is used for spreading
  and interpolation.

- **stencil width**: The number of grid points in each direction on which a
  kernel is nonzero. `IBTK::LEInteractor::getStencilSize()` returns it. SAMRAI
  uses "stencil width" for the ghost cells of source data that an operator
  reads, and for the ghost width within which a fill pattern sets values. State
  which sense is meant if both could apply. A
  kernel's support is the closure of the set on which it is nonzero. The support
  of the IB_3 kernel extends 1.5 cells on each side of the point.

- **spreading**: The map from Lagrangian force densities to Eulerian force
  densities with a regularized delta function. The continuum coupling through
  the Dirac delta distribution is not spreading.

- **interpolation**: In immersed boundary coupling, the map from Eulerian
  velocities to Lagrangian velocities with a regularized delta function. Because
  refine operators also interpolate, state which interpolation is meant if
  both could apply.

- **marker point** (`IBTK::MarkerPatchHierarchy`): In IBAMR, a passive tracer: a
  point that moves with the fluid velocity and applies no force to the fluid.
  Also called a particle. Prefer "IB points" or "nodes" for the structure, so
  that "marker points" refers to passive tracers.

- **instrumentation**: Either the flow meters and pressure gauges of
  `IBAMR::IBInstrumentPanel`, or code added to measure a program, such as timers
  and counters. If both meanings could apply, as in IB code, name
  `IBInstrumentPanel` for the first.

## Continuum mechanics

These are the standard terms of continuum mechanics. Each concept has one name
in IBAMR's prose, and the synonyms listed are also correct.

- **reference configuration**: The fixed region \f$ \Omega_0^{\mathrm{s}} \f$ on
  which the reference coordinates of a structure are defined. It labels
  material points and need not be stress free. "Reference domain" is a synonym.

- **initial configuration**: The region
  \f$ \vect{\chi}(\Omega_0^{\mathrm{s}}, 0) \f$ that a structure occupies at the
  initial time. It is the reference configuration unless an initial coordinate
  mapping is registered, as with
  `IBAMR::FEMechanicsBase::registerInitialCoordinateMappingFunction()`.

- **current configuration**: The region
  \f$ \Omega_t^{\mathrm{s}} = \vect{\chi}(\Omega_0^{\mathrm{s}}, t) \f$ that a
  structure occupies at time \f$ t \f$. "Current solid domain" and "deformed
  configuration" are synonyms.

- **Lagrangian coordinates**, **material coordinates**, or **reference
  coordinates**: The coordinates \f$ \vect{X} \in \Omega_0^{\mathrm{s}} \f$ that
  label material points in the reference configuration. They do not change as
  the structure moves, and Lagrangian quantities, such as the force density
  \f$ \vect{F}(\vect{X}, t) \f$, are functions of them. The three are synonyms;
  use the one natural to the context: "Lagrangian coordinates" in
  `IBAMR::IBMethod` and related classes, and "reference coordinates" or
  "material coordinates" in continuum-mechanics text, such as on stresses and
  the deformation gradient.

- **deformation map**: The map \f$ \vect{\chi}(\vect{X}, t) \f$ that gives the
  current position of the material point with reference coordinates
  \f$ \vect{X} \f$. The structure occupies
  \f$ \vect{\chi}(\Omega_0^{\mathrm{s}}, t) \f$ at time \f$ t \f$, and
  \f$ \partial \vect{\chi} / \partial t \f$ at fixed \f$ \vect{X} \f$ is the
  Lagrangian velocity \f$ \vect{U} \f$.

- **deformation gradient** or **deformation gradient tensor**: The tensor
  \f$ \tensF = \partial \vect{\chi} / \partial \vect{X} \f$, written `FF` in
  code. Its symbol differs from that of the Lagrangian force density
  \f$ \vect{F} \f$ only in typeface, so name the quantity if both appear.

- **Jacobian determinant** or **volume ratio**: \f$ J = \det \tensF \f$, the
  ratio of a volume element in the current configuration to the corresponding
  volume element in the reference configuration, so that
  \f$ dv = J \, dV \f$. Write "Jacobian determinant", not "Jacobian" alone,
  which also means the Jacobian matrix of a nonlinear system.

- **surface Jacobian determinant** or **area ratio**:
  \f$ j = J \, \| \tensF^{\invtran} \vect{N} \| \f$, the ratio of an area
  element of a surface in the current configuration to the corresponding area
  element in the reference configuration, so that \f$ da = j \, dA \f$. Here
  \f$ \vect{N} \f$ is the unit normal in the reference configuration. It
  follows from Nanson's relation,
  \f$ \vect{n} \, da = J \tensF^{\invtran} \vect{N} \, dA \f$. In
  `IBAMR::IBFEMethod`, `dA_da` is \f$ 1 / j \f$.

- **first Piola-Kirchhoff stress tensor**, **first Piola-Kirchhoff stress**,
  or **PK1 stress**: The tensor \f$ \tensP = J \tenssigma \tensF^{\invtran} \f$,
  which gives the force per unit area in the reference configuration. Prefer
  "stress tensor"; "stress" alone is also correct. Users of the FE-based IB
  classes supply it through `IBAMR::FEMechanicsBase::PK1StressFcnPtr`
  functions.

- **Cauchy stress tensor** or **Cauchy stress**: The tensor
  \f$ \tenssigma \f$, which gives the force per unit area in the current
  configuration.

- **material point**: A point of a structure, labeled by its Lagrangian
  coordinates \f$ \vect{X} \f$.

- **Lagrangian description** and **Eulerian description**: Writing a quantity
  as a function of the Lagrangian coordinates \f$ \vect{X} \f$ and time, or of
  the position \f$ \vect{x} \f$ in the physical domain and time. "Material
  description" and "spatial description" are synonyms.

- **Lagrangian velocity**: The velocity
  \f$ \vect{U}(\vect{X}, t) = \partial \vect{\chi} / \partial t \f$ of the
  material point \f$ \vect{X} \f$. "Material velocity" is a synonym. In the
  continuum IB formulation,
  \f$ \vect{U}(\vect{X}, t) = \vect{u}(\vect{\chi}(\vect{X}, t), t) \f$, and
  interpolation discretizes this relation.

- **hyperelastic material**: A material whose stress derives from a
  strain-energy density.

- **strain-energy density** or **strain-energy function**: The function
  \f$ W(\tensF) \f$ that gives the stored energy of a hyperelastic material per
  unit volume in the reference configuration, so that
  \f$ \tensP = \partial W / \partial \tensF \f$. "Stored-energy function" is a
  synonym.

## Input and restart

- **input database** (`SAMRAI::tbox::InputDatabase`, a typedef of
  `SAMRAI::tbox::MemoryDatabase`): The block of keys and values in an input file
  that configures one object. `SAMRAI::tbox::InputManager` parses the input
  file, and an application passes each object its block, usually the one named
  after the object's class. An object reads its input database whenever it is
  constructed, including on a restart.

- **restart database** (`SAMRAI::tbox::RestartManager::getRootDatabase()`): The
  part of a restart file that stores one object's saved state, under its object
  name. An object writes its state with `putToDatabase()` and reads it back in
  its constructor on a restart. Only objects registered with the restart
  manager are saved.

- **object name**: The string passed to an object's constructor. It identifies
  the object in log and error messages and names its restart database, so
  objects registered with the restart manager must have distinct names;
  `SAMRAI::tbox::RestartManager::registerRestartItem()` reports an error
  otherwise.

## Tests, changelogs, and pull requests

- **expected output**: The `.output` file that `attest` compares with the output
  of a test run.

- **regression test**: A test whose expected output records the current results
  so that later changes are detected. Write "regression test", not "regression".

- **changelog entry**: A file in `doc/news/changes/` that describes a
  user-visible change. Describe the behavior users see, in the terms on this
  page. Do not describe internal data structures.

- **indicates** and **proves**: In pull requests and changelog entries, write
  "indicates" for an empirical result and "proves" only for an analytical one.

## Words to avoid

This table covers text in the repository and in pull requests. Each row
replaces a word only in the sense given in parentheses; the word stays correct
in other senses. Rules about verbs and agency, such as data that "hold",
"keep", or "need" something, are in the Language rules of
`doc/agents/documentation.md`.

| Avoid | Write instead |
| --- | --- |
| rim (of a ghost box) | ghost region, or the outermost layer of the ghost region |
| row (of cells) | layer, for cells parallel to a boundary; line, for cells along one axis, as in a lexicographic sweep |
| orientation, oriented (as a synonym for axis, for side, face, or edge data) | axis; one array per axis |
| hold every face normal, hold only some face normals (for side data) | have an array for every axis, have arrays for only some axes |
| face data, face-centered (for `SAMRAI::pdat::SideData`); side data, side-centered (for `SAMRAI::pdat::FaceData`) | the centering's own name; "cell faces" and "cell sides" stay for the geometry |
| data kind | the centering and depth of the data |
| copy (for a reference or pointer) | reference, or pointer |
| wall (for a physical boundary) | physical boundary; "wall" stays for a solid boundary in the physics, such as a channel wall |
| geometry (for the boxes and transactions of a fill) | name its contents; "grid geometry", "patch geometry", and "box geometry" stay for SAMRAI's objects |
| receiver (for a destination patch) | destination patch, as in `dst_patch` |
| slot (for values received from another patch) | buffer |
| shape, kind (of a fill pattern) | the fill pattern's class; equivalent fill patterns |
| heads (a class) | is the representative of the equivalence class |
| set-up (of a fill's boundary conditions) | the quantity that changed, such as the extrapolation type |
| coarse extension (alone) | the extension of the coarse data beyond the physical boundary |
| the traction term | the viscous part of the `TRACTION` (and `PSEUDO_TRACTION`) conditions |
| tape, slot, replay (for a linear map) | matrix rows, apply, apply the transpose |
| nullspace | null space, or `MatNullSpace` for the PETSc object |
| geometrical multigrid | geometric multigrid |
| placement (of a stencil) | the lower stencil index |
| padding, natural number of stencil points | stencil width |
| reach (of a kernel) | support |
| baseline (for a test's expected output) | expected output |
| mark (for a test value) | value |
| regression (alone) | regression test |
| check (if the code only asserts) | asserts; add "in Debug builds" only if the assertion is wrapped in `DEBUG_CHECK_ASSERTIONS` or `#ifndef NDEBUG`, because an unwrapped `TBOX_ASSERT` is active in every build |
| purity, important, and other words for an unnamed property | the property, such as "the input vector is unchanged" |
| legacy | deprecated, or name the API |
| parity, live, pin, probe (as working vocabulary from developing a change, such as "pin the value" or "parity between two code paths") | the precise relation or action; "pin" stays for a pinned version and a lease pinned to a SHA |
| `loc` (alone or in a name, such as `touches_wall_loc_idx`) | `location`, as in `location_index`; another complete word, such as `position`; or nothing, if the name is clear without it |
