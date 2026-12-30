# Errors, ownership, and numerical behavior

- Prefer validating construction-time arguments and invariants during construction;
  omit repeated checks of unchanged validated state. Continue checking new
  arguments and state or lifecycle requirements that can change. Mutations must
  preserve invariants.
- Use `static_assert` at the earliest meaningful compile-time scope for compile-time
  requirements. Retain `static_assert` checks of function-template arguments only
  known at use; they have no runtime overhead.
- Use `TBOX_ERROR()` for fatal IBAMR runtime errors, with the surrounding
  stream-style formatting. Avoid C++ exceptions and catch-and-rethrow/translate
  scaffolding unless an existing external interface requires that boundary.
  Retain `TBOX_ERROR()` for invalid external input that must fail in Release.
- A function that cannot do its job calls `TBOX_ERROR()` itself. Avoid nonlocal
  error handling, in which a helper function only checks a condition for its
  callers and stops the program, unless it is critically needed. A
  `[[noreturn]]` helper for unexpected `enum class` values is an exception.
- A function that tests a condition or looks up a value returns a `bool` or
  `std::optional` to its caller. An established interface may return a status, as
  `solveSystem()` does. Avoid a new parameter whose only use is to name the
  caller in an error message.
- Assert, once, what a nontrivial algorithm guarantees or relies on, such as
  sorted input.
- Make an error or warning look like the other errors and warnings of the same
  class, then of its sibling classes: prefix, line breaks and indentation,
  capitalization, punctuation, and length. Where they give no lead, write
  `TBOX_ERROR(d_object_name << "::functionName():\n" << "  message\n");`
  with a literal class or function name in static and free functions, and the
  message in lower case without a final period.
- An error or warning says what is wrong and names the offending input key and
  value, in one line. Where possible, a second line says how to fix the problem
  or what is allowed; when changing an existing message, add that if it is
  missing. Do not explain the method or why the check exists. If the user could
  still fix the problem without a sentence, remove it.
- Report a warning with `TBOX_WARNING()`, in the same form, not by writing
  `"WARNING"` to `pout`. Warn only about a condition the user can act on, and at
  most once per object for a condition that recurs.
- Write per-step diagnostics to `plog` under the class's logging flag, usually
  `d_enable_logging`, as `d_object_name << "::functionName(): message\n"`. Use
  `pout` only for output every user must see.
- Use `noexcept` when required by an interface or when it has a concrete
  performance benefit, such as enabling standard-library containers to move
  elements instead of copying them. Verify that all operations performed support
  the nonthrowing guarantee. Do not annotate ordinary functions solely because
  IBAMR avoids exceptions, or add error-handling machinery just to make an
  operation `noexcept`.
- Call `TBOX_ERROR()` on the rank that detects the error. Do not broadcast an
  error string or add a collective just so all ranks report it. Communication
  needed to establish successful shared state or a global predicate is different:
  use the required reduction with consistent participation before evaluating a
  genuinely global condition, such as subdomain coverage.
- Handle PETSc failures through `IBTK_CHKERRQ()` or the established local macro.
  Make owned versus borrowed objects explicit, preserve lifetime requirements,
  and release owned resources through the normal teardown path.
- Pass opaque PETSc handles (`Mat`, `Vec`, `KSP`, `PC`, `SNES`, `IS`, `AO`, etc.)
  by value when the caller's handle is not replaced, even when modifying the
  object's entries or state. Modifying a `Vec`'s entries does not replace its
  handle. Borrowed getters normally return handles by value too: for example,
  `void setOperatorMat(Mat A);` and `Mat getOperatorMat() const;`.
  In ordinary new IBAMR C++ interfaces, use `Handle&` for a required output/in-out
  handle that is created, replaced, or reset, as in `void assembleOperator(Mat& A);`.
  Use `Handle*` when the output slot itself is optional or a required external
  interface dictates it; optional outputs are not a preferred API everywhere.
- Copying a handle does not copy its object. Passing by value or reference, or
  applying `const` to the pointer typedef, establishes neither object immutability
  nor ownership. Document borrowing, retention, transfer, and lifetime where the
  contract needs them; do not change reference counts to satisfy a signature rule.
  Handle arrays and containers retain their buffer/container interfaces, such as
  `const std::vector<Mat>&` for a read-only container. Use ordinary value-type rules
  for `PetscInt`, `PetscScalar`, and structs.
- Apply the handle rules consistently to new or reworked interfaces and matching
  declarations, definitions, and callers. Preserve required PETSc/C callback and
  override signatures and unchanged inherited APIs. Recognize necessary interface
  exceptions without using them to justify new inconsistencies; this is not a
  repository-wide ABI migration or a rewrite of native PETSc signatures.
- Do not write a new matrix or matrix-like data structure, such as compressed-row
  arrays, a map from a row to its (column, value) pairs, or a dense matrix stored
  in a vector with hand-written index arithmetic. First check whether the matrix
  must be stored at all.
- Use PETSc for matrices that are distributed among processes. For a matrix on one
  process, use a sequential PETSc matrix or an Eigen matrix, whichever suits its
  use:
  - PETSc suits a matrix that comes from PETSc, such as those from
    `MatCreateSubMatrices()`, or that is used with PETSc's solvers,
    factorizations, or matrix products, such as `MatPtAP()`.
  - Eigen suits small matrices, large numbers of matrices, such as one for each
    patch, and matrices whose entries are read or written in IBAMR's own loops.
- Copy a matrix from one library to the other only if the copy makes the code
  clearly simpler or faster. Extract values from a distributed matrix only when
  they change, because the extraction can communicate.
- Use `Eigen::Map` to treat an existing array, such as one that PETSc or LAPACK
  uses, as a matrix without a copy. Many small dense matrices may share one array
  if each is used through `Eigen::Map`.
- For a row-major matrix, `SparseMatrix::setFromTriplets()` allocates an array
  with one entry for each column. Number the columns locally instead of using
  global DOF indices as columns.
- The matrix rules do not apply to SAMRAI patch data, arrays of point data such as
  positions, the stencil weights of one point, or libMesh's own types.
- Prefer RAII and `std::unique_ptr` for new exclusive ownership. Use
  `std::shared_ptr` only for actual shared ownership. Borrowed pointers and
  references remain appropriate; preserve established SAMRAI and PETSc ownership
  conventions rather than imposing standard smart pointers on their interfaces.
- Do not add singletons or other mutable global state to library code. Examples
  are file-scope variables and static data members that change, function-level
  `static` variables for per-object state, and global counters for detecting
  outdated data. Make such state a member of the object that uses it, and pass it
  explicitly to other code. The following are allowed: constants, timers, one-time
  warnings, static members that an existing singleton requires, such as
  `STREAMABLE_CLASS_ID`, and flags for initialization that can happen only once
  per process, as in `IBTKInit`.
- When reworking code, look for singletons and other mutable global state in that
  code and in its callers, and replace them with objects that are passed in. Put
  the replacement in its own PR. If users call the singleton directly, get a
  maintainer's agreement first. Leave SAMRAI's own singletons, such as
  `VariableDatabase`, in place.
- If data are stored only because computing them is slow, first try to make the
  computation fast enough that we achieve acceptable performance without caching
  such data. Otherwise, compute them at set-up and after each regrid. If they also
  depend on something that changes between regrids, such as time-dependent boundary
  coefficients, the code that makes that change also has them recomputed. Store
  communication schedules between regrids, and never rebuild them per call.
- Preserve numerical contracts, signs, scaling, and boundary conditions unless
  intentionally correcting them. Explain and test an approved correction rather
  than preserving a known defect or silently changing an expected result.
- Register variables determining the maximum required ghost width before SAMRAI
  geometry computes that width; a later increase can be rejected.
- Composite-vector norms can mask coarse cells covered by finer levels through
  control-volume weights. For a whole-level comparison, select the intended
  levels and masking explicitly; an appropriate operation with volume index `-1`
  can include cells that a composite norm would omit.
- Choose exact, absolute-tolerance, or relative-tolerance floating-point comparisons
  according to the mathematical requirement. Reuse suitable existing helpers;
  do not prescribe one comparison helper or tolerance for every quantity.
- Use an extension's declared contract, such as an operator's stencil width,
  rather than inferring capabilities from its name. Correct a misreported contract
  at its source. Validate supported-mode restrictions at the earliest valid
  lifecycle point.
- Avoid `dynamic_cast` where an interface gives another way. SAMRAI's design
  often leaves none: determining the centering or data type of a variable or of
  patch data held through a base pointer, or whether an object implements an
  optional interface, requires a cast, and that is established practice. Do not
  use `typeid` or `dynamic_cast` to take a different code path for one particular
  implementation of an IBAMR interface, for example a faster path only for the
  base class or work kept because a derived class might use it. Remove work that
  nothing uses; when implementations differ in what they support, express that in
  the interface.
  Before adding a virtual function or a capability query so that callers can skip
  work, check whether every existing implementation already supports the cheaper
  path; if so, use it directly.
- Review frequently called code affected by the change for repeated conversions,
  lookups, allocations, and indirect calls. Move invariant work outside loops
  when practical, and use profiling when an uncertain cost could matter to the
  change. This does not require a benchmark for every PR or prohibit indirect
  calls where they are appropriate. Include repeated setup and rebuild costs;
  choose data structures for their access pattern and allocation cost, especially
  for per-degree-of-freedom storage. Debug timings are not performance evidence.
  Weigh the work an optimization saves, such as the number of ghost fills or
  copies per time step it removes, against the interface and code it adds.

```cpp
// Prefer a direct fatal error at the point of detection.
if (width <= 0)
{
    TBOX_ERROR("Interpolator::initialize():\n" << "  kernel width must be positive\n");
}
```

Avoid throwing `std::runtime_error`, catching it in the caller, broadcasting
`what()`, and finally calling `TBOX_ERROR()` for the same invalid width.

## Configuration and small utility functions

- Check existing input keys and their meanings before adding a new mechanism.
  Keep related settings with the component they configure and preserve established
  precedence, including command-line PETSc overrides.
- Preserve and document each component's precedence between restart data and
  input settings. An intentional change needs justification and tests; do not
  impose a universal restart/input ordering on existing components.
- Validate the rules IBAMR introduces. Let SAMRAI handle database syntax and PETSc
  handle PETSc option syntax and values instead of implementing a second parser
  or a more restrictive set of rules in IBAMR.
- Prefer direct processing when no intermediate representation is needed. Use a
  standard-library conversion or algorithm when it fits, rather than adding a
  custom text helper or Boost usage. Check that conversion preserves the intended
  value; do not add normalization or locale handling without a concrete need.
- Prefer `std::filesystem::path` consistently for filesystem operations, converting
  to strings where an interface requires them. Use nonthrowing overloads when
  handling filesystem errors through `TBOX_ERROR()`, and check the reported error.

| Prefer | Avoid |
| --- | --- |
| Walk a database directly when finding and applying settings is the whole operation. | Collect, sort, normalize, and replay settings without an ordering requirement. |
| Add a distinct input key for a new mechanism. | Reinterpret an existing key such as `petsc_options_prefix`. |
| Use `std::to_chars` with appropriate precision to format a floating-point setting. | Use `std::to_string` for a tiny tolerance without checking whether it becomes `"0.000000"`; write a custom numeric formatter unnecessarily. |
| Use an enum for a genuinely closed set of choices. | Force an extensible application-supplied catalog into a closed enum. |
