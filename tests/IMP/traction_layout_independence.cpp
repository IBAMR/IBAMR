// ---------------------------------------------------------------------
//
// Copyright (c) 2026 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

// Check that IMPMethod force spreading near physical boundaries does not depend on the division of the level into
// patches: build one stack for each of two layouts, move the points to the same designed positions, and compare.

#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IMPInitializer.h>
#include <ibamr/IMPMethod.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/IndexUtilities.h>
#include <ibtk/LData.h>
#include <ibtk/LDataManager.h>
#include <ibtk/LMesh.h>
#include <ibtk/LNode.h>
#include <ibtk/RobinPhysBdryPatchStrategy.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <libmesh/enum_elem_type.h>
#include <libmesh/mesh.h>
#include <libmesh/mesh_generation.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <LoadBalancer.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <StandardTagAndInitialize.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include <ibamr/app_namespaces.h>

// One complete stack: the fluid solver, the IB method and integrator, and the grid, with object names made distinct by
// a suffix so that several stacks can coexist.
struct Stack
{
    explicit Stack(const libMesh::Parallel::Communicator& comm) : mesh(comm, NDIM)
    {
    }

    std::string layout;
    Mesh mesh;
    Pointer<INSHierarchyIntegrator> ins_integrator;
    Pointer<IMPMethod> ib_method_ops;
    Pointer<IBHierarchyIntegrator> ib_integrator;
    Pointer<CartesianGridGeometry<NDIM>> grid_geometry;
    Pointer<PatchHierarchy<NDIM>> patch_hierarchy;
    Pointer<StandardTagAndInitialize<NDIM>> error_detector;
    Pointer<BergerRigoutsos<NDIM>> box_generator;
    Pointer<LoadBalancer<NDIM>> load_balancer;
    Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm;
    std::vector<std::unique_ptr<muParserRobinBcCoefs>> u_bc_coef_owners;
    std::vector<RobinBcCoefStrategy<NDIM>*> u_bc_coefs;
};

// The results of one stack, the same on every rank: the positions of the points by Lagrangian index and the spread
// force on each face of the domain. The force is stored by axis and global face index, with the flag set for the faces
// that are counted.
struct StackResult
{
    std::vector<std::array<double, NDIM>> points;
    std::array<std::vector<double>, NDIM> f;
    std::array<std::vector<int>, NDIM> f_counted;
};

// The number of points of the finest level, which the Lagrangian indices number from zero.
static int
count_points(Stack& stack)
{
    const int ln = stack.patch_hierarchy->getFinestLevelNumber();
    const LDataManager* l_data_manager = stack.ib_method_ops->getLDataManager();
    return IBTK_MPI::sumReduction(static_cast<int>(l_data_manager->getLMesh(ln)->getLocalNodes().size()));
} // count_points

// Stop unless every entry of counted, a sum over the ranks of the entries they set, is one, or, if at_most_once, at
// most one, for the faces of a periodic domain that no patch counts. Every rank has the sums, so every rank stops.
static void
check_counts(const std::vector<int>& counted, const bool at_most_once, const std::string& what)
{
    for (std::size_t k = 0; k < counted.size(); ++k)
    {
        if (counted[k] != 1 && !(at_most_once && counted[k] == 0))
        {
            TBOX_ERROR("traction_layout_independence::main():\n  " << what << ' ' << k << " is counted " << counted[k]
                                                                   << " times\n");
        }
    }
} // check_counts

// Build a stack whose object names end with suffix, up to the initialization of the patch hierarchy. The existing
// inputs use the empty suffix, so their names and output do not change.
static std::unique_ptr<Stack>
build_stack(const LibMeshInit& init, Pointer<AppInitializer> app_initializer, const std::string& layout)
{
    Pointer<Database> input_db = app_initializer->getInputDatabase();
    Pointer<Database> test_db = input_db->getDatabase("test");
    const std::string suffix = layout.empty() ? "" : "_" + layout;
    auto stack = std::make_unique<Stack>(init.comm());
    stack->layout = layout;

    // A rectangle of elements along the lower boundary, across the boundary between two patches.
    std::array<double, 4> rectangle{};
    test_db->getDoubleArray("rectangle", rectangle.data(), 4);
    MeshTools::Generation::build_square(stack->mesh,
                                        static_cast<int>(test_db->getInteger("num_elements_x")),
                                        static_cast<int>(test_db->getInteger("num_elements_y")),
                                        rectangle[0],
                                        rectangle[1],
                                        rectangle[2],
                                        rectangle[3],
                                        QUAD4);
    stack->mesh.prepare_for_use();

    stack->ins_integrator =
        new INSStaggeredHierarchyIntegrator("INSStaggeredHierarchyIntegrator" + suffix,
                                            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
    stack->ib_method_ops = new IMPMethod("IMPMethod" + suffix, app_initializer->getComponentDatabase("IMPMethod"));
    stack->ib_integrator =
        new IBExplicitHierarchyIntegrator("IBHierarchyIntegrator" + suffix,
                                          app_initializer->getComponentDatabase("IBHierarchyIntegrator"),
                                          stack->ib_method_ops,
                                          stack->ins_integrator);
    stack->grid_geometry = new CartesianGridGeometry<NDIM>("CartesianGeometry" + suffix,
                                                           app_initializer->getComponentDatabase("CartesianGeometry"));
    stack->patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy" + suffix, stack->grid_geometry);
    stack->error_detector =
        new StandardTagAndInitialize<NDIM>("StandardTagAndInitialize" + suffix,
                                           stack->ib_integrator,
                                           app_initializer->getComponentDatabase("StandardTagAndInitialize"));
    stack->box_generator = new BergerRigoutsos<NDIM>();
    stack->load_balancer =
        new LoadBalancer<NDIM>("LoadBalancer" + suffix, app_initializer->getComponentDatabase("LoadBalancer"));
    stack->gridding_algorithm =
        new GriddingAlgorithm<NDIM>("GriddingAlgorithm" + suffix,
                                    app_initializer->getComponentDatabase("GriddingAlgorithm" + suffix),
                                    stack->error_detector,
                                    stack->box_generator,
                                    stack->load_balancer);

    Pointer<IMPInitializer> ib_initializer = new IMPInitializer("IMPInitializer" + suffix,
                                                                app_initializer->getComponentDatabase("IMPInitializer"),
                                                                stack->patch_hierarchy,
                                                                stack->gridding_algorithm);
    ib_initializer->registerMesh(&stack->mesh);
    stack->ib_method_ops->registerLInitStrategy(ib_initializer);

    for (unsigned int d = 0; d < NDIM; ++d)
    {
        stack->u_bc_coef_owners.push_back(std::make_unique<muParserRobinBcCoefs>(
            "u_bc_coefs_" + std::to_string(d) + suffix,
            app_initializer->getComponentDatabase("VelocityBcCoefs_" + std::to_string(d)),
            stack->grid_geometry));
        stack->u_bc_coefs.push_back(stack->u_bc_coef_owners.back().get());
    }
    stack->ins_integrator->registerPhysicalBoundaryConditions(stack->u_bc_coefs);

    stack->ib_integrator->initializePatchHierarchy(stack->patch_hierarchy, stack->gridding_algorithm);
    stack->ib_method_ops->freeLInitStrategy();
    ib_initializer.setNull();
    return stack;
} // build_stack

// Preprocessing sets up the velocity boundary conditions.
static void
preprocess(Stack& stack)
{
    const double current_time = stack.ib_integrator->getIntegratorTime();
    stack.ib_integrator->preprocessIntegrateHierarchy(
        current_time, current_time + stack.ib_integrator->getMaximumTimeStepSize(), 1);
} // preprocess

// Set each coordinate of each point to new_value(Lagrangian index, axis, current value), without assigning the points
// to patches again, and update the ghost positions.
static void
set_positions(Stack& stack, const std::function<double(int, unsigned int, double)>& new_value)
{
    const int ln = stack.patch_hierarchy->getFinestLevelNumber();
    LDataManager* l_data_manager = stack.ib_method_ops->getLDataManager();
    Pointer<LData> X_data = l_data_manager->getLData(LDataManager::POSN_DATA_NAME, ln);
    {
        boost::multi_array_ref<double, 2>& X = *X_data->getLocalFormVecArray();
        for (const auto& node : l_data_manager->getLMesh(ln)->getLocalNodes())
        {
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                double& x = X[node->getLocalPETScIndex()][d];
                x = new_value(node->getLagrangianIndex(), d, x);
            }
        }
        X_data->restoreArrays();
    }
    X_data->beginGhostUpdate();
    X_data->endGhostUpdate();
} // set_positions

// The positions along one axis: each face and center and the doubles one, two, and six ulps on either side of it,
// eight golden-ratio positions, and positions beyond each end of the domain.
static std::vector<double>
axis_positions(const double x_lo, const double x_up, const int N)
{
    const double h = (x_up - x_lo) / N;
    std::vector<double> positions;
    const auto add_with_neighbors = [&positions](const double x)
    {
        positions.push_back(x);
        double below = x, above = x;
        for (int k = 1; k <= 6; ++k)
        {
            below = std::nextafter(below, -std::numeric_limits<double>::infinity());
            above = std::nextafter(above, std::numeric_limits<double>::infinity());
            if (k == 1 || k == 2 || k == 6)
            {
                positions.push_back(below);
                positions.push_back(above);
            }
        }
    };
    for (int j = 0; j <= N; ++j)
    {
        add_with_neighbors(j == 0 ? x_lo : (j == N ? x_up : x_lo + j * h));
        if (j < N)
        {
            add_with_neighbors(x_lo + (j + 0.5) * h);
        }
    }
    for (int k = 1; k <= 8; ++k)
    {
        const double fraction = k * 0.6180339887498949 - std::floor(k * 0.6180339887498949);
        positions.push_back(x_lo + fraction * (x_up - x_lo));
    }
    for (const double cells : { 0.3, 0.9 })
    {
        positions.push_back(x_lo - cells * h);
        positions.push_back(x_up + cells * h);
    }
    std::vector<double> kept;
    for (const double x : positions)
    {
        if (x >= x_lo - h && x <= x_up + h)
        {
            kept.push_back(x);
        }
    }
    std::sort(kept.begin(), kept.end());
    kept.erase(std::unique(kept.begin(), kept.end()), kept.end());
    return kept;
} // axis_positions

// The designed points, NDIM values each: for each axis, every position along it, combined with positions along the
// other axes in a fixed order.
static std::vector<double>
designed_points(const Stack& stack)
{
    std::array<std::vector<double>, NDIM> along;
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        along[d] = axis_positions(stack.grid_geometry->getXLower()[d],
                                  stack.grid_geometry->getXUpper()[d],
                                  stack.grid_geometry->getPhysicalDomain()[0].numberCells(d));
    }
    std::vector<double> X;
    for (unsigned int lead = 0; lead < NDIM; ++lead)
    {
        for (std::size_t k = 0; k < along[lead].size(); ++k)
        {
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                const std::size_t n = along[d].size();
                X.push_back(d == lead ? along[d][k] : along[d][(7 * k + 13 * d + 5) % n]);
            }
        }
    }
    return X;
} // designed_points

// Move the points toward the designed positions, point n to position n modulo the number of positions, in steps of at
// most one cell along each axis with a regrid after each step. A regrid clamps a point beyond a non-periodic boundary,
// or too close to the upper one, with clampToDomain(), and wraps one beyond a periodic boundary, so the steps end at
// the clamped position or, along a periodic axis, at the nearest position inside the domain.
static void
move_points_in_steps(Stack& stack, const std::vector<double>& design)
{
    const int ln = stack.patch_hierarchy->getFinestLevelNumber();
    LDataManager* l_data_manager = stack.ib_method_ops->getLDataManager();
    const double* const x_lo = stack.grid_geometry->getXLower();
    const double* const x_up = stack.grid_geometry->getXUpper();
    const double* const dx = stack.grid_geometry->getDx();
    const IntVector<NDIM> periodic_shift = stack.grid_geometry->getPeriodicShift();
    const int num_design = static_cast<int>(design.size() / NDIM);

    // The start positions, which each rank sets for its points and the sum over the ranks gives to all of them, and
    // the positions that the steps end at. Every rank stores both for all points, because a regrid moves points between
    // ranks, and finds the same number of steps.
    const int num_points = count_points(stack);
    std::vector<double> start(NDIM * num_points, 0.0), end(NDIM * num_points, 0.0);
    std::vector<int> start_counted(num_points, 0);
    Pointer<LData> X_data = l_data_manager->getLData(LDataManager::POSN_DATA_NAME, ln);
    {
        boost::multi_array_ref<double, 2>& X = *X_data->getLocalFormVecArray();
        for (const auto& node : l_data_manager->getLMesh(ln)->getLocalNodes())
        {
            const int lag_idx = node->getLagrangianIndex();
            if (lag_idx < 0 || lag_idx >= num_points)
            {
                continue;
            }
            for (unsigned int d = 0; d < NDIM; ++d)
            {
                start[NDIM * lag_idx + d] = X[node->getLocalPETScIndex()][d];
            }
            start_counted[lag_idx] = 1;
        }
        X_data->restoreArrays();
    }
    IBTK_MPI::sumReduction(start.data(), static_cast<int>(start.size()));
    IBTK_MPI::sumReduction(start_counted.data(), num_points);
    check_counts(start_counted, false, "the point with Lagrangian index");
    if (num_points < num_design)
    {
        TBOX_ERROR("traction_layout_independence::main():\n  the mesh has " << num_points << " points, fewer than the "
                                                                            << num_design << " designed positions\n");
    }
    double max_cells = 0.0;
    for (int lag_idx = 0; lag_idx < num_points; ++lag_idx)
    {
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            const double target = design[NDIM * (lag_idx % num_design) + d];
            double& x_end = end[NDIM * lag_idx + d];
            if (periodic_shift(d))
            {
                x_end = target < x_lo[d] ? x_lo[d] : (target < x_up[d] ? target : std::nextafter(x_up[d], x_lo[d]));
            }
            else
            {
                x_end = IndexUtilities::clampToDomain(target, x_lo[d], x_up[d]);
            }
            max_cells = std::max(max_cells, std::abs(x_end - start[NDIM * lag_idx + d]) / dx[d]);
        }
    }
    const int num_steps = std::max(1, static_cast<int>(std::ceil(max_cells)));
    for (int step = 1; step <= num_steps; ++step)
    {
        set_positions(stack,
                      [&](const int lag_idx, const unsigned int d, const double)
                      {
                          // The last step assigns the end position, so that it is exact.
                          if (step == num_steps)
                          {
                              return end[NDIM * lag_idx + d];
                          }
                          return start[NDIM * lag_idx + d] + (end[NDIM * lag_idx + d] - start[NDIM * lag_idx + d]) *
                                                                 (static_cast<double>(step) / num_steps);
                      });
        stack.ib_integrator->regridHierarchy();
    }
} // move_points_in_steps

// Move the points to their designed positions, at most one cell from where the steps ended, without a regrid. Points
// beyond a periodic boundary are then reached through their periodic images.
static void
move_points_to_design(Stack& stack, const std::vector<double>& design)
{
    const int num_design = static_cast<int>(design.size() / NDIM);
    set_positions(stack,
                  [&](const int lag_idx, const unsigned int d, const double)
                  { return design[NDIM * (lag_idx % num_design) + d]; });
} // move_points_to_design

// Spread a stress. Store the positions of the points and the spread force in result.
static void
check_partition_independence(Stack& stack, StackResult& result)
{
    Pointer<PatchHierarchy<NDIM>> patch_hierarchy = stack.patch_hierarchy;
    Pointer<INSHierarchyIntegrator> ins_integrator = stack.ins_integrator;
    Pointer<IBHierarchyIntegrator> ib_integrator = stack.ib_integrator;
    Pointer<IMPMethod> ib_method_ops = stack.ib_method_ops;
    Pointer<CartesianGridGeometry<NDIM>> grid_geom = stack.grid_geometry;
    const int ln = patch_hierarchy->getFinestLevelNumber();
    Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
    const double time = ib_integrator->getIntegratorTime();
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const Pointer<Variable<NDIM>> u_var = ins_integrator->getVelocityVariable();
    const int f_idx = var_db->registerVariableAndContext(
        u_var, var_db->getContext("traction_layout_independence"), ib_method_ops->getMinimumGhostCellWidth());
    level->allocatePatchData(f_idx, time);
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<SideData<NDIM, double>> f_data = level->getPatch(p())->getPatchData(f_idx);
        f_data->fillAll(0.0);
    }

    // The operator with the boundary conditions of the fluid solver applies the transpose of the fill of the ghost
    // values outside the domain.
    RobinPhysBdryPatchStrategy* bdry_op = ib_integrator->getVelocityPhysBdryOp();
    bdry_op->setHomogeneousBc(false);

    // Set a stress that depends only on the Lagrangian index, and store the positions.
    LDataManager* l_data_manager = ib_method_ops->getLDataManager();
    Pointer<LData> tau_data = l_data_manager->getLData("tau", ln);
    Pointer<LData> X_data = l_data_manager->getLData(LDataManager::POSN_DATA_NAME, ln);
    const int num_points = count_points(stack);
    std::vector<double> point_values(static_cast<std::size_t>(NDIM) * num_points, 0.0);
    std::vector<int> point_counted(num_points, 0);
    {
        boost::multi_array_ref<double, 2>& tau = *tau_data->getLocalFormVecArray();
        boost::multi_array_ref<double, 2>& X = *X_data->getLocalFormVecArray();
        for (const auto& node : l_data_manager->getLMesh(ln)->getLocalNodes())
        {
            const int lag_idx = node->getLagrangianIndex();
            const int petsc_idx = node->getLocalPETScIndex();
            for (unsigned int i = 0; i < NDIM; ++i)
            {
                for (unsigned int j = 0; j < NDIM; ++j)
                {
                    tau[petsc_idx][NDIM * i + j] = std::cos(1.3 * lag_idx + 0.7 * (NDIM * i + j) + 0.2);
                }
            }
            if (lag_idx >= 0 && lag_idx < num_points)
            {
                // The rank that owns the point sets its values.
                std::copy_n(&X[petsc_idx][0], NDIM, &point_values[static_cast<std::size_t>(NDIM) * lag_idx]);
                point_counted[lag_idx] = 1;
            }
        }
        tau_data->restoreArrays();
        X_data->restoreArrays();
    }
    IBTK_MPI::sumReduction(point_values.data(), static_cast<int>(point_values.size()));
    IBTK_MPI::sumReduction(point_counted.data(), num_points);
    check_counts(point_counted, false, "the point with Lagrangian index");
    result.points.resize(num_points);
    for (int lag_idx = 0; lag_idx < num_points; ++lag_idx)
    {
        std::copy_n(&point_values[static_cast<std::size_t>(NDIM) * lag_idx], NDIM, result.points[lag_idx].begin());
    }

    // Spread the stress. The spread force is zero outside the domain. Each face is counted once, by the rank that owns
    // the patch, and the sum over the ranks gives every rank the force and the count of every face.
    ib_method_ops->spreadForce(f_idx, bdry_op, {}, time);
    const Box<NDIM>& domain_box = grid_geom->getPhysicalDomain()[0];
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        std::size_t num_faces = 1;
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            num_faces *= static_cast<std::size_t>(domain_box.numberCells(d) + (d == axis ? 1 : 0));
        }
        result.f[axis].assign(num_faces, 0.0);
        result.f_counted[axis].assign(num_faces, 0);
    }
    for (PatchLevel<NDIM>::Iterator p(level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = level->getPatch(p());
        Pointer<SideData<NDIM, double>> f_data = patch->getPatchData(f_idx);
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            for (Box<NDIM>::Iterator b(SideGeometry<NDIM>::toSideBox(patch->getBox(), axis)); b; b++)
            {
                // Faces on a patch boundary that is not a physical boundary are shared with another patch.
                const bool on_lower_face = b()(axis) == patch->getBox().lower(axis);
                const bool shared = on_lower_face && !Pointer<CartesianPatchGeometry<NDIM>>(patch->getPatchGeometry())
                                                          ->getTouchesRegularBoundary(axis, 0);
                const double v = f_data->getArrayData(axis)(b(), 0);
                if (shared)
                {
                    continue;
                }
                std::size_t face = 0, stride = 1;
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    face += stride * static_cast<std::size_t>(b()(d) - domain_box.lower(d));
                    stride *= static_cast<std::size_t>(domain_box.numberCells(d) + (d == axis ? 1 : 0));
                }
                result.f[axis][face] = v;
                result.f_counted[axis][face] = 1;
            }
        }
    }
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        IBTK_MPI::sumReduction(result.f[axis].data(), static_cast<int>(result.f[axis].size()));
        IBTK_MPI::sumReduction(result.f_counted[axis].data(), static_cast<int>(result.f_counted[axis].size()));
    }
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        check_counts(result.f_counted[axis], true, "the face of axis " + std::to_string(axis) + " with index");
    }
    level->deallocatePatchData(f_idx);
} // check_partition_independence

// Every rank compares the same results. Stop unless the points are at the same positions and the spread force agrees
// to 1e-12 relative to its largest value on every face. Print the number of points and faces compared and the sum of
// squares of the force.
static void
compare_layouts(const std::string& name_a, const StackResult& a, const std::string& name_b, const StackResult& b)
{
    if (a.points.size() != b.points.size())
    {
        TBOX_ERROR("traction_layout_independence::main():\n  layout " << name_a << " has " << a.points.size()
                                                                      << " points, and layout " << name_b << " has "
                                                                      << b.points.size() << "\n");
    }
    for (int lag_idx = 0; lag_idx < static_cast<int>(a.points.size()); ++lag_idx)
    {
        if (a.points[lag_idx] != b.points[lag_idx])
        {
            TBOX_ERROR("traction_layout_independence::main():\n  the position of the point with Lagrangian index "
                       << lag_idx << " differs between layouts " << name_a << " and " << name_b << "\n");
        }
    }

    double f_sum_squares = 0.0, f_max = 0.0, f_max_difference = 0.0;
    std::size_t num_faces = 0;
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        for (std::size_t face = 0; face < a.f[axis].size(); ++face)
        {
            if (a.f_counted[axis][face] != b.f_counted[axis][face])
            {
                TBOX_ERROR("traction_layout_independence::main():\n  the layouts count different faces of axis "
                           << axis << "\n");
            }
            if (!a.f_counted[axis][face])
            {
                continue;
            }
            if (!std::isfinite(a.f[axis][face]) || !std::isfinite(b.f[axis][face]))
            {
                TBOX_ERROR("traction_layout_independence::main():\n  the spread force is not finite on face "
                           << face << " of axis " << axis << "\n");
            }
            ++num_faces;
            f_sum_squares += a.f[axis][face] * a.f[axis][face];
            f_max = std::max({ f_max, std::abs(a.f[axis][face]), std::abs(b.f[axis][face]) });
            f_max_difference = std::max(f_max_difference, std::abs(a.f[axis][face] - b.f[axis][face]));
        }
    }
    if (f_max_difference > 1.0e-12 * f_max)
    {
        std::ostringstream message;
        message << std::setprecision(17)
                << "traction_layout_independence::main():\n  the spread force differs between layouts " << name_a
                << " and " << name_b << " by " << f_max_difference << ", more than 1e-12 times its largest value "
                << f_max << "\n";
        TBOX_ERROR(message.str());
    }

    pout << std::setprecision(10);
    pout << "points compared = " << a.points.size() << '\n';
    pout << "faces compared = " << num_faces << '\n';
    pout << "f_sum_squares = " << f_sum_squares << '\n';
} // compare_layouts

int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    const LibMeshInit& init = ibtk_init.getLibMeshInit();

    // Suppress warnings caused by running without Silo.
    SAMRAI::tbox::Logger::getInstance()->setWarning(false);

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "IB.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        Pointer<Database> test_db = input_db->getDatabase("test");

        // One stack for each layout, with the points moved to the same designed positions.
        std::vector<std::string> layouts(test_db->getArraySize("layouts"));
        test_db->getStringArray("layouts", layouts.data(), static_cast<int>(layouts.size()));
        if (layouts.size() != 2)
        {
            TBOX_ERROR("traction_layout_independence::main():\n  the test key layouts must name two layouts\n");
        }
        std::vector<std::unique_ptr<Stack>> stacks;
        std::vector<StackResult> results(layouts.size());
        for (std::size_t n = 0; n < layouts.size(); ++n)
        {
            stacks.push_back(build_stack(init, app_initializer, layouts[n]));
            Stack& stack = *stacks.back();
            const std::vector<double> design = designed_points(stack);
            move_points_in_steps(stack, design);
            preprocess(stack);
            move_points_to_design(stack, design);
            check_partition_independence(stack, results[n]);
        }
        compare_layouts(layouts[0], results[0], layouts[1], results[1]);
        // Destroy the stacks in the reverse order of construction.
        while (!stacks.empty())
        {
            stacks.pop_back();
        }
    }
    return 0;
} // main
