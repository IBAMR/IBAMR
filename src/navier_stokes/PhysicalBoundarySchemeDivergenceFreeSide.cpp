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

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/INSHierarchyIntegrator.h>
#include <ibamr/StokesSpecifications.h>
#include <ibamr/ibamr_enums.h>
#include <ibamr/private/PhysicalBoundarySchemeDivergenceFreeSide.h>
#include <ibamr/private/ins_staggered_traction_stencil.h>
#include <ibamr/private/ins_velocity_boundary_condition.h>

#include <ibtk/ibtk_utilities.h>
#include <ibtk/private/PhysicalBoundaryScheme.h>
#include <ibtk/private/ScopedShiftedPatchGeometry.h>
#include <ibtk/private/linear_robin_ghost_value_weights.h>
#include <ibtk/private/physical_boundary_geometry.h>

#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <Box.h>
#include <BoxArray.h>
#include <CartesianPatchGeometry.h>
#include <EdgeData.h>
#include <GridGeometry.h>
#include <Index.h>
#include <IntVector.h>
#include <NodeData.h>
#include <Patch.h>
#include <PatchData.h>
#include <PatchDataFactory.h>
#include <PatchDescriptor.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <RobinBcCoefStrategy.h>
#include <SideData.h>
#include <SideGeometry.h>
#include <Variable.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

#include <ibamr/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
namespace detail
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
constexpr int REFINE_OP_STENCIL_WIDTH = 0;

// The number of ways to be below, inside, or above the domain along each axis.
constexpr int NUM_SIDE_CODES = NDIM == 2 ? 9 : 27;

// How a tangential velocity component is determined from the value across the boundary.
enum class TangentialRule
{
    PRESCRIBED,
    PSEUDO_TRACTION,
    TRACTION
};

// The location index of the boundary on the lower (upper) side of an axis.
inline unsigned int
get_location_index(const unsigned int axis, const bool is_upper)
{
    return 2 * axis + (is_upper ? 1 : 0);
} // get_location_index
} // namespace

/*!
 * The ghost values outside the physical boundaries of one patch. Their faces are grouped by the boundaries that they
 * lie beyond, given by side[d], which is -1 or +1 beyond the lower or upper boundary of axis d and 0 otherwise. The
 * fill and its transpose run the same loops, and each ghost value is defined by one function for both: begin(), the
 * terms of add() and addData(), and end().
 */
class PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension
{
public:
    // Prepare to fill the ghost values within ghost_width_to_fill of the patch data data_idx on patch, and evaluate the
    // boundary condition coefficients. The patch must outlive this object.
    PatchExtension(const INSHierarchyIntegrator& fluid_solver,
                   const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                   bool homogeneous_bc,
                   double fill_time,
                   Patch<NDIM>& patch,
                   int data_idx,
                   const IntVector<NDIM>& ghost_width_to_fill,
                   int mu_interp_idx);

    void setGhostValues();

    void setGhostValuesTranspose();

private:
    // The coefficients of a component on a boundary that the patch data extend beyond.
    struct VelocityBoundaryConditionCoefficients
    {
        Pointer<ArrayData<NDIM, double>> acoef_data, bcoef_data, gcoef_data;
    };

    // Evaluate the coefficients of each tangential component on each boundary that the patch data extend to or beyond.
    void evaluateBcCoefficients();

    // Double the values of the normal velocity at the boundary faces in the filled data that have a traction condition.
    void doubleNormalValuesAtTractionFaces();

    // Run the fill, or its transpose, on the arrays d_u.
    void apply(bool transpose, bool homogeneous_bc);

    // Set the values of the faces beyond the n boundaries of side.
    void applyBeyondBoundaries(const std::array<int, NDIM>& side, int n);

    // Set the values of the faces beyond the boundaries of side from the values across the boundary normal to axis a.
    void applyAcross(unsigned int a, const std::array<int, NDIM>& side);

    // Set the values of component a, normal to the boundary, one layer at a time.
    void applyNormalComponent(unsigned int a, const std::array<int, NDIM>& side);

    // Return the faces of component c beyond the boundaries of side, within the filled ghost width.
    Box<NDIM> getFaceBox(unsigned int c, const std::array<int, NDIM>& side) const;

    // Define the value of the face i of component a across the boundary normal to it: the value for which the ghost
    // cell has zero divergence, or that of the interior cell next to the boundary with the same tangential indices.
    void applyNormalValue(unsigned int a, const hier::Index<NDIM>& i, bool is_upper);

    // Define the value of the face i of a tangential component t across the boundary normal to axis a: the LINEAR Robin
    // rule, which for a TRACTION condition includes the tangential derivative of the normal velocity.
    void
    applyTangentialValue(unsigned int a, unsigned int t, const hier::Index<NDIM>& i, const std::array<int, NDIM>& side);

    // Add scale times dx[a] times the divergence of the cell, without component a if with_normal is false.
    void addCellDivergence(unsigned int a, const hier::Index<NDIM>& cell, double scale, bool with_normal);

    // Add weight times the normal velocity of component a at the boundary face f. Beyond a corner that side does not
    // contain, it is 2 u_b - u if the adjacent boundary prescribes the velocity u_b, and an extrapolation otherwise.
    void addNormalVelocity(unsigned int a,
                           unsigned int t,
                           const hier::Index<NDIM>& f,
                           const std::array<int, NDIM>& side,
                           double weight);

    // Start the definition of the value of the face i of component c.
    void begin(unsigned int c, const hier::Index<NDIM>& i);

    // Add weight times the value of the face i of component c. A value that uses a face outside the filled ghost width
    // is NaN, and the transpose adds nothing to such a face.
    void add(unsigned int c, const hier::Index<NDIM>& i, double weight);

    // Add weight times g of component c at the face i of the boundary location_index, divided by the viscosity if
    // divide_by_mu is true.
    void
    addData(unsigned int c, unsigned int location_index, const hier::Index<NDIM>& i, double weight, bool divide_by_mu);

    // Finish the definition of the value of the face i of component c.
    void end(unsigned int c, const hier::Index<NDIM>& i);

    // Return the viscosity at the node (2D) or edge (3D) of the boundary location_index nearest the face i of component
    // c.
    double getViscosity(unsigned int c, unsigned int location_index, const hier::Index<NDIM>& i);

    // Return how component c is determined across the boundary location_index at the boundary face i.
    TangentialRule getRule(unsigned int c, unsigned int location_index, const hier::Index<NDIM>& i) const;

    const std::vector<RobinBcCoefStrategy<NDIM>*>& d_bc_coefs;
    double d_fill_time;
    Patch<NDIM>& d_patch;
    Pointer<SideData<NDIM, double>> d_u_data;
    Pointer<Variable<NDIM>> d_u_var;
    TractionBcType d_traction_bc_type;
    bool d_has_source;
    bool d_homogeneous_bc;
    double d_mu;
    int d_mu_interp_idx;
#if (NDIM == 2)
    Pointer<NodeData<NDIM, double>> d_mu_data;
#elif (NDIM == 3)
    Pointer<EdgeData<NDIM, double>> d_mu_data;
#endif

    // The boxes of the faces that the fill uses and sets.
    std::array<Box<NDIM>, NDIM> d_fill_box;
    std::array<double, NDIM> d_dx;
    IntVector<NDIM> d_fill_ghost_width;
    std::array<int, NDIM> d_domain_lower, d_domain_upper;
    std::array<bool, NDIM> d_periodic;

    std::array<std::array<VelocityBoundaryConditionCoefficients, 2 * NDIM>, NDIM> d_bc_coefficients;

    // The arrays that apply() works on, its direction and data, and the value of the face between begin() and end().
    std::array<ArrayData<NDIM, double>*, NDIM> d_u;
    bool d_transpose = false;
    bool d_use_zero_data = false;
    double d_value = 0.0;
};

/////////////////////////////// PATCH EXTENSION //////////////////////////////

PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::PatchExtension(
    const INSHierarchyIntegrator& fluid_solver,
    const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
    const bool homogeneous_bc,
    const double fill_time,
    Patch<NDIM>& patch,
    const int data_idx,
    const IntVector<NDIM>& ghost_width_to_fill,
    const int mu_interp_idx)
    : d_bc_coefs(bc_coefs),
      d_fill_time(fill_time),
      d_patch(patch),
      d_u_data(patch.getPatchData(data_idx)),
      d_traction_bc_type(fluid_solver.getTractionBoundaryConditionType()),
      d_has_source(fluid_solver.hasVelocityDivergenceFunction()),
      d_homogeneous_bc(homogeneous_bc),
      d_mu(fluid_solver.getStokesSpecifications()->getMu()),
      d_mu_interp_idx(mu_interp_idx)
{
    if (!d_u_data)
    {
        TBOX_ERROR("PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::PatchExtension():\n"
                   << "  patch data index " << data_idx
                   << " does not correspond to a side-centered double precision variable\n");
    }
    if (d_u_data->getDepth() != 1)
    {
        TBOX_ERROR("PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::PatchExtension():\n"
                   << "  patch data index " << data_idx << " has depth " << d_u_data->getDepth() << ", not 1\n");
    }
    d_fill_ghost_width = IntVector<NDIM>::min(d_u_data->getGhostCellWidth(), ghost_width_to_fill);
    const IntVector<NDIM>& gcw_to_fill = d_fill_ghost_width;
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    var_db->mapIndexToVariable(data_idx, d_u_var);
    if (d_mu_interp_idx != invalid_index)
    {
        const IntVector<NDIM>& mu_gcw =
            var_db->getPatchDescriptor()->getPatchDataFactory(d_mu_interp_idx)->getGhostCellWidth();
        if (IntVector<NDIM>::min(gcw_to_fill, mu_gcw) != gcw_to_fill)
        {
            TBOX_ERROR("PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::PatchExtension():\n"
                       << "  the fill ghost width " << gcw_to_fill << " exceeds the ghost width " << mu_gcw
                       << " of the viscosity patch data " << d_mu_interp_idx << "\n"
                       << "  give the viscosity patch data at least the fill ghost width\n");
        }
    }

    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        d_fill_box[axis] = SideGeometry<NDIM>::toSideBox(Box<NDIM>::grow(patch.getBox(), gcw_to_fill), axis);
        d_dx[axis] = pgeom->getDx()[axis];
    }

    // The domain must be a single box.
    const Pointer<PatchHierarchy<NDIM>> hierarchy = fluid_solver.getPatchHierarchy();
    if (!hierarchy)
    {
        TBOX_ERROR("PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::PatchExtension():\n"
                   << "  the fluid solver has no patch hierarchy\n"
                   << "  call initializePatchHierarchy() on the fluid solver before filling ghost cells\n");
    }
    const Pointer<GridGeometry<NDIM>> grid_geometry = hierarchy->getGridGeometry();
    if (!grid_geometry->getDomainIsSingleBox())
    {
        TBOX_ERROR("PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::PatchExtension():\n"
                   << "  the physical domain is not a single rectangular box\n"
                   << "  use a physical domain that consists of one box\n");
    }
    // In a periodic direction, the domain box includes the adjacent periodic images.
    const IntVector<NDIM> periodic_shift = grid_geometry->getPeriodicShift(pgeom->getRatio());
    Box<NDIM> domain_box = grid_geometry->getPhysicalDomain()[0];
    domain_box.refine(pgeom->getRatio());
    domain_box.grow(periodic_shift);
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        d_domain_lower[d] = domain_box.lower(d);
        d_domain_upper[d] = domain_box.upper(d);
        d_periodic[d] = periodic_shift(d) != 0;
        if (!d_periodic[d] && d_domain_upper[d] - d_domain_lower[d] + 1 < gcw_to_fill.max())
        {
            TBOX_ERROR("PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::PatchExtension():\n"
                       << "  the physical domain is " << d_domain_upper[d] - d_domain_lower[d] + 1
                       << " cells wide along axis " << d << ", less than the fill ghost width, " << gcw_to_fill.max()
                       << "\n"
                       << "  the domain must be at least as wide as the fill ghost width\n");
        }
        // The scheme declares the stencil width zero, so SAMRAI sets no ghost faces on a temporary coarse patch, and
        // the fill reads faces up to the fill ghost width inward from a physical boundary.
        if (!d_periodic[d] &&
            (IBTK::detail::touches_physical_boundary(patch, d, 0) ||
             IBTK::detail::touches_physical_boundary(patch, d, 1)) &&
            patch.getBox().numberCells(d) < gcw_to_fill(d))
        {
            TBOX_ERROR("PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::PatchExtension():\n"
                       << "  the patch is " << patch.getBox().numberCells(d) << " cells wide along axis " << d
                       << ", less than the fill ghost width at a physical boundary, " << gcw_to_fill(d) << "\n"
                       << "  a patch that touches a physical boundary must be at least as wide as the fill ghost "
                          "width\n");
        }
    }
    evaluateBcCoefficients();
} // PatchExtension

void
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::setGhostValues()
{
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        d_u[axis] = &d_u_data->getArrayData(axis);
    }
    apply(/*transpose*/ false, d_homogeneous_bc);
    return;
} // setGhostValues

void
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::setGhostValuesTranspose()
{
    // A patch whose filled ghost cells are inside the domain has nothing to accumulate, but at a distance of the filled
    // ghost width from a boundary, its data contain the boundary faces.
    const Box<NDIM> fill_cell_box = Box<NDIM>::grow(d_patch.getBox(), d_fill_ghost_width);
    bool is_inside_domain = true;
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        is_inside_domain = is_inside_domain && (d_periodic[d] || (fill_cell_box.lower(d) >= d_domain_lower[d] &&
                                                                  fill_cell_box.upper(d) <= d_domain_upper[d]));
    }
    if (is_inside_domain)
    {
        doubleNormalValuesAtTractionFaces();
        return;
    }

    // A homogeneous fill of zero data is NaN exactly at the faces that the fill cannot compute. The fill never defines
    // these faces and interpolation never reads them, so zero is their exact adjoint. Their values come from spreading
    // into the outermost ghost layer.
    SideData<NDIM, double> zero_data(d_patch.getBox(), 1, d_u_data->getGhostCellWidth());
    zero_data.fillAll(0.0);
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        d_u[axis] = &zero_data.getArrayData(axis);
    }
    apply(/*transpose*/ false, /*homogeneous_bc*/ true);
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        ArrayData<NDIM, double>& u_array = d_u_data->getArrayData(axis);
        for (Box<NDIM>::Iterator b(d_fill_box[axis]); b; b++)
        {
            if (std::isnan(zero_data.getArrayData(axis)(b(), 0)))
            {
                u_array(b(), 0) = 0.0;
            }
        }
        d_u[axis] = &u_array;
    }
    apply(/*transpose*/ true, /*homogeneous_bc*/ true);

    // The weight comes after the transpose: the result is the inverse of the face weights times the transpose. Each
    // patch doubles its own values, before the sum over patches.
    doubleNormalValuesAtTractionFaces();
    return;
} // setGhostValuesTranspose

void
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::evaluateBcCoefficients()
{
    Box<NDIM> cell_box = d_u_data->getGhostBox();
    cell_box.grow(1);

    for (unsigned int normal_axis = 0; normal_axis < NDIM; ++normal_axis)
    {
        if (d_periodic[normal_axis])
        {
            continue;
        }
        for (int side = 0; side < 2; ++side)
        {
            const bool is_upper = side == 1;
            const unsigned int location_index = get_location_index(normal_axis, is_upper);
            if (is_upper ? cell_box.upper(normal_axis) <= d_domain_upper[normal_axis] :
                           cell_box.lower(normal_axis) >= d_domain_lower[normal_axis])
            {
                continue;
            }
            for (unsigned int axis = 0; axis < NDIM; ++axis)
            {
                if (axis == normal_axis)
                {
                    continue;
                }
                if (d_bc_coefs.size() != NDIM || !d_bc_coefs[axis])
                {
                    TBOX_ERROR("PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::evaluateBcCoefficients():\n"
                               << "  the fluid solver has no velocity boundary conditions for component " << axis
                               << "\n"
                               << "  register them with registerPhysicalBoundaryConditions()\n");
                }
                Box<NDIM> coef_box = SideGeometry<NDIM>::toSideBox(cell_box, axis);
                const int plane = is_upper ? d_domain_upper[normal_axis] + 1 : d_domain_lower[normal_axis];
                coef_box.lower()(normal_axis) = plane;
                coef_box.upper()(normal_axis) = plane;
                VelocityBoundaryConditionCoefficients& bc_coefficients = d_bc_coefficients[axis][location_index];
                bc_coefficients.acoef_data = new ArrayData<NDIM, double>(coef_box, 1);
                bc_coefficients.bcoef_data = new ArrayData<NDIM, double>(coef_box, 1);
                bc_coefficients.gcoef_data = new ArrayData<NDIM, double>(coef_box, 1);
                Box<NDIM> bdry_cell_box = coef_box;
                if (!is_upper)
                {
                    bdry_cell_box.shift(normal_axis, -1);
                }
                const BoundaryBox<NDIM> bdry_box(bdry_cell_box, 1, location_index);
                // Evaluate the coefficients at the faces of the component, with the geometry shifted by half a cell.
                std::array<double, NDIM> shift{};
                shift[axis] = -0.5 * d_dx[axis];
                const IBTK::detail::ScopedShiftedPatchGeometry shifted_geometry(d_patch, shift);
                d_bc_coefs[axis]->setBcCoefs(bc_coefficients.acoef_data,
                                             bc_coefficients.bcoef_data,
                                             bc_coefficients.gcoef_data,
                                             d_u_var,
                                             d_patch,
                                             bdry_box,
                                             d_fill_time);
            }
        }
    }
    return;
} // evaluateBcCoefficients

void
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::doubleNormalValuesAtTractionFaces()
{
    // The momentum equation of the normal velocity at a face on a boundary with a traction condition has half the
    // control volume of a cell. The faces are those of the filled data on the boundary, with tangential indices in the
    // domain, so a patch at a distance of the filled ghost width from the boundary has them too.
    const std::array<int, NDIM> inside{};
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        if (d_periodic[axis])
        {
            continue;
        }
        for (int side = 0; side < 2; ++side)
        {
            const bool is_upper = side == 1;
            const int plane = is_upper ? d_domain_upper[axis] + 1 : d_domain_lower[axis];
            Box<NDIM> face_box = getFaceBox(axis, inside);
            if (plane < face_box.lower(axis) || plane > face_box.upper(axis))
            {
                continue;
            }
            face_box.lower()(axis) = plane;
            face_box.upper()(axis) = plane;
            if (d_bc_coefs.size() != NDIM || !d_bc_coefs[axis])
            {
                TBOX_ERROR(
                    "PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::doubleNormalValuesAtTractionFaces():\n"
                    << "  the fluid solver has no velocity boundary conditions for component " << axis << "\n"
                    << "  register them with registerPhysicalBoundaryConditions()\n");
            }
            // Only a and b are needed. The faces of the normal component lie on the boundary, so the geometry is not
            // shifted.
            Pointer<ArrayData<NDIM, double>> acoef_data = new ArrayData<NDIM, double>(face_box, 1);
            Pointer<ArrayData<NDIM, double>> bcoef_data = new ArrayData<NDIM, double>(face_box, 1);
            Pointer<ArrayData<NDIM, double>> gcoef_data;
            Box<NDIM> bdry_cell_box = face_box;
            if (!is_upper)
            {
                bdry_cell_box.shift(axis, -1);
            }
            const BoundaryBox<NDIM> bdry_box(bdry_cell_box, 1, get_location_index(axis, is_upper));
            d_bc_coefs[axis]->setBcCoefs(acoef_data, bcoef_data, gcoef_data, d_u_var, d_patch, bdry_box, d_fill_time);
            ArrayData<NDIM, double>& u_array = d_u_data->getArrayData(axis);
            for (Box<NDIM>::Iterator b(face_box); b; b++)
            {
                if (classify_velocity_boundary_condition((*acoef_data)(b(), 0), (*bcoef_data)(b(), 0)) ==
                    VelocityBoundaryConditionType::TRACTION)
                {
                    u_array(b(), 0) *= 2.0;
                }
            }
        }
    }
    return;
} // doubleNormalValuesAtTractionFaces

void
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::apply(const bool transpose, const bool homogeneous_bc)
{
    d_transpose = transpose;
    d_use_zero_data = homogeneous_bc;
    for (int m = 1; m <= NDIM; ++m)
    {
        // The transpose takes the numbers of boundaries in reverse order.
        const int n = transpose ? NDIM + 1 - m : m;
        for (int code = 0; code < NUM_SIDE_CODES; ++code)
        {
            std::array<int, NDIM> side;
            int num_boundaries = 0;
            bool is_periodic = false;
            for (unsigned int d = 0, c = code; d < NDIM; ++d, c /= 3)
            {
                side[d] = static_cast<int>(c % 3) - 1;
                num_boundaries += side[d] != 0 ? 1 : 0;
                is_periodic = is_periodic || (side[d] != 0 && d_periodic[d]);
            }
            if (num_boundaries == n && !is_periodic)
            {
                applyBeyondBoundaries(side, n);
            }
        }
    }
    return;
} // apply

void
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::applyBeyondBoundaries(const std::array<int, NDIM>& side,
                                                                                const int n)
{
    if (n == 1)
    {
        for (unsigned int a = 0; a < NDIM; ++a)
        {
            if (side[a] != 0)
            {
                applyAcross(a, side);
            }
        }
        return;
    }

    // The value is the average over the boundaries. The values across one boundary are set in place, and sum
    // accumulates them.
    std::size_t num_faces = 0;
    for (unsigned int c = 0; c < NDIM; ++c)
    {
        num_faces += getFaceBox(c, side).size();
    }
    if (num_faces == 0)
    {
        return;
    }
    std::vector<double> sum(num_faces, 0.0);
    const auto for_each_face = [&](const auto& f)
    {
        std::size_t k = 0;
        for (unsigned int c = 0; c < NDIM; ++c)
        {
            for (Box<NDIM>::Iterator b(getFaceBox(c, side)); b; b++, ++k)
            {
                f((*d_u[c])(b(), 0), sum[k]);
            }
        }
    };
    if (d_transpose)
    {
        for_each_face([n](double& u, double& s) { s = u / n; });
    }
    for (unsigned int a = 0; a < NDIM; ++a)
    {
        if (side[a] == 0)
        {
            continue;
        }
        if (d_transpose)
        {
            for_each_face([](double& u, double& s) { u = s; });
        }
        applyAcross(a, side);
        if (!d_transpose)
        {
            for_each_face([](double& u, double& s) { s += u; });
        }
    }
    if (!d_transpose)
    {
        for_each_face([n](double& u, double& s) { u = s / n; });
    }
    return;
} // applyBeyondBoundaries

void
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::applyAcross(const unsigned int a,
                                                                      const std::array<int, NDIM>& side)
{
    if (d_transpose)
    {
        applyNormalComponent(a, side);
    }
    for (unsigned int t = 0; t < NDIM; ++t)
    {
        if (t == a)
        {
            continue;
        }
        for (Box<NDIM>::Iterator b(getFaceBox(t, side)); b; b++)
        {
            applyTangentialValue(a, t, b(), side);
        }
    }
    if (!d_transpose)
    {
        applyNormalComponent(a, side);
    }
    return;
} // applyAcross

void
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::applyNormalComponent(const unsigned int a,
                                                                               const std::array<int, NDIM>& side)
{
    const Box<NDIM> box = getFaceBox(a, side);
    const bool is_upper = side[a] > 0;
    for (int m = box.lower(a); m <= box.upper(a); ++m)
    {
        // The fill moves away from the boundary, and the transpose toward it.
        const int index = is_upper != d_transpose ? m : box.lower(a) + box.upper(a) - m;
        Box<NDIM> layer_box = box;
        layer_box.lower()(a) = index;
        layer_box.upper()(a) = index;
        for (Box<NDIM>::Iterator b(layer_box); b; b++)
        {
            applyNormalValue(a, b(), is_upper);
        }
    }
    return;
} // applyNormalComponent

Box<NDIM>
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::getFaceBox(const unsigned int c,
                                                                     const std::array<int, NDIM>& side) const
{
    Box<NDIM> box = d_fill_box[c];
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        if (d_periodic[d])
        {
            continue;
        }
        const int last_inside = d_domain_upper[d] + (d == c ? 1 : 0);
        if (side[d] < 0)
        {
            box.upper()(d) = std::min(box.upper(d), d_domain_lower[d] - 1);
        }
        else if (side[d] > 0)
        {
            box.lower()(d) = std::max(box.lower(d), last_inside + 1);
        }
        else
        {
            box.lower()(d) = std::max(box.lower(d), d_domain_lower[d]);
            box.upper()(d) = std::min(box.upper(d), last_inside);
        }
    }
    return box;
} // getFaceBox

void
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::applyNormalValue(const unsigned int a,
                                                                           const hier::Index<NDIM>& i,
                                                                           const bool is_upper)
{
    hier::Index<NDIM> cell = i;
    hier::Index<NDIM> inner = i;
    if (is_upper)
    {
        cell(a) -= 1;
        inner(a) -= 1;
    }
    else
    {
        inner(a) += 1;
    }
    begin(a, i);
    add(a, inner, 1.0);
    addCellDivergence(a, cell, is_upper ? -1.0 : +1.0, /*with_normal*/ false);
    if (d_has_source)
    {
        // The ghost cell has the divergence of the interior cell next to the boundary with the same tangential
        // indices.
        cell(a) = is_upper ? d_domain_upper[a] : d_domain_lower[a];
        addCellDivergence(a, cell, is_upper ? +1.0 : -1.0, /*with_normal*/ true);
    }
    end(a, i);
    return;
} // applyNormalValue

void
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::applyTangentialValue(const unsigned int a,
                                                                               const unsigned int t,
                                                                               const hier::Index<NDIM>& i,
                                                                               const std::array<int, NDIM>& side)
{
    const bool is_upper = side[a] > 0;
    const unsigned int location_index = get_location_index(a, is_upper);
    const int k = is_upper ? i(a) - d_domain_upper[a] - 1 : d_domain_lower[a] - 1 - i(a);
    hier::Index<NDIM> mirror = i;
    mirror(a) = is_upper ? d_domain_upper[a] - k : d_domain_lower[a] + k;
    hier::Index<NDIM> boundary_face = i;
    boundary_face(a) = is_upper ? d_domain_upper[a] + 1 : d_domain_lower[a];
    const TangentialRule rule = getRule(t, location_index, boundary_face);

    // The LINEAR Robin rule with the coefficients (a, b) = (1, 0) of a prescribed velocity or (0, 1) of a traction, the
    // only ones that classify_velocity_boundary_condition() accepts. The traction datum divided by the viscosity, times
    // sgn, is the coefficient g of the Robin condition.
    const bool is_prescribed = rule == TangentialRule::PRESCRIBED;
    const IBTK::detail::GhostValueWeights weights = IBTK::detail::linear_robin_ghost_value_weights(
        is_prescribed ? 1.0 : 0.0, is_prescribed ? 0.0 : 1.0, d_dx[a], k);
    const double sgn = is_upper ? +1.0 : -1.0;
    const double data_weight = is_prescribed ? weights.g_weight : sgn * weights.g_weight;

    begin(t, i);
    add(t, mirror, weights.interior_weight);
    addData(t, location_index, boundary_face, data_weight, /*divide_by_mu*/ !is_prescribed);
    if (rule == TangentialRule::TRACTION)
    {
        hier::Index<NDIM> boundary_face_below = boundary_face;
        boundary_face_below(t) -= 1;

        // Beyond a domain corner, use the nearest pair of normal faces within the filled ghost width of the domain. The
        // pair depends only on the domain and that width, not on the patch.
        if (!d_periodic[t])
        {
            const int lower_end = d_domain_lower[t] - d_fill_ghost_width(t);
            const int upper_end = d_domain_upper[t] + d_fill_ghost_width(t);
            int shift = 0;
            if (boundary_face_below(t) < lower_end)
            {
                shift = lower_end - boundary_face_below(t);
            }
            else if (boundary_face(t) > upper_end)
            {
                shift = upper_end - boundary_face(t);
            }
            boundary_face(t) += shift;
            boundary_face_below(t) += shift;
        }
        const double weight = data_weight / d_dx[t];
        addNormalVelocity(a, t, boundary_face, side, -weight);
        addNormalVelocity(a, t, boundary_face_below, side, +weight);
    }
    end(t, i);
    return;
} // applyTangentialValue

void
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::addCellDivergence(const unsigned int a,
                                                                            const hier::Index<NDIM>& cell,
                                                                            const double scale,
                                                                            const bool with_normal)
{
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        if (d == a && !with_normal)
        {
            continue;
        }
        hier::Index<NDIM> upper = cell;
        upper(d) += 1;
        const double weight = scale * d_dx[a] / d_dx[d];
        add(d, upper, weight);
        add(d, cell, -weight);
    }
    return;
} // addCellDivergence

void
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::addNormalVelocity(const unsigned int a,
                                                                            const unsigned int t,
                                                                            const hier::Index<NDIM>& f,
                                                                            const std::array<int, NDIM>& side,
                                                                            const double weight)
{
    // The face is at most one cell beyond a corner that side does not contain.
    int step = 0;
    if (!d_periodic[t] && side[t] == 0)
    {
        step = (f(t) < d_domain_lower[t] ? 1 : 0) - (f(t) > d_domain_upper[t] ? 1 : 0);
    }
    if (step == 0)
    {
        add(a, f, weight);
        return;
    }

    // A boundary segment of one face has no second face to extrapolate from.
    const int j_next = f(t) + 2 * step;
    const bool can_extrapolate = j_next >= d_domain_lower[t] && j_next <= d_domain_upper[t];
    NormalVelocityStencil stencil = get_corner_normal_velocity_stencil(f, a, t, step, can_extrapolate);
    hier::Index<NDIM> adjacent_boundary_face = f;
    adjacent_boundary_face(t) = stencil.adjacent_location_index % 2 == 1 ? d_domain_upper[t] + 1 : d_domain_lower[t];
    if (getRule(a, stencil.adjacent_location_index, adjacent_boundary_face) == TangentialRule::PRESCRIBED)
    {
        stencil.useAdjacentBoundaryValue();
    }
    for (int n = 0; n < 2; ++n)
    {
        if (stencil.weight[n] != 0.0)
        {
            add(a, stencil.idx[n], weight * stencil.weight[n]);
        }
    }
    if (stencil.uses_adjacent_boundary_value)
    {
        addData(a, stencil.adjacent_location_index, adjacent_boundary_face, 2.0 * weight, /*divide_by_mu*/ false);
    }
    return;
} // addNormalVelocity

void
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::begin(const unsigned int c, const hier::Index<NDIM>& i)
{
    d_value = 0.0;
    if (d_transpose)
    {
        d_value = (*d_u[c])(i, 0);
        (*d_u[c])(i, 0) = 0.0;
    }
    return;
} // begin

void
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::add(const unsigned int c,
                                                              const hier::Index<NDIM>& i,
                                                              const double weight)
{
    if (!d_fill_box[c].contains(i))
    {
        if (!d_transpose)
        {
            d_value = std::numeric_limits<double>::quiet_NaN();
        }
    }
    else if (d_transpose)
    {
        (*d_u[c])(i, 0) += weight * d_value;
    }
    else
    {
        d_value += weight * (*d_u[c])(i, 0);
    }
    return;
} // add

void
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::addData(const unsigned int c,
                                                                  const unsigned int location_index,
                                                                  const hier::Index<NDIM>& i,
                                                                  const double weight,
                                                                  const bool divide_by_mu)
{
    if (d_transpose || d_use_zero_data)
    {
        return;
    }
    double g = (*d_bc_coefficients[c][location_index].gcoef_data)(i, 0);
    if (divide_by_mu && g != 0.0)
    {
        g /= getViscosity(c, location_index, i);
    }
    d_value += weight * g;
    return;
} // addData

void
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::end(const unsigned int c, const hier::Index<NDIM>& i)
{
    if (!d_transpose)
    {
        (*d_u[c])(i, 0) = d_value;
    }
    return;
} // end

double
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::getViscosity(const unsigned int c,
                                                                       const unsigned int location_index,
                                                                       const hier::Index<NDIM>& i)
{
    if (d_mu_interp_idx == invalid_index)
    {
        return d_mu;
    }
    // The viscosity data are looked up at the first nonzero traction datum.
    if (!d_mu_data)
    {
        d_mu_data = d_patch.getPatchData(d_mu_interp_idx);
        if (!d_mu_data)
        {
            TBOX_ERROR("PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::getViscosity():\n"
                       << "  the viscosity patch data " << d_mu_interp_idx << " are not allocated on patch "
                       << d_patch.getPatchNumber() << " of level " << d_patch.getPatchLevelNumber() << "\n"
                       << "  fill the ghost cells only on patches of the hierarchy of the fluid solver\n");
        }
    }
    hier::Index<NDIM> mu_index = i;
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        // Along the boundary, the node (edge) index is clamped to the domain's nodes, except that an edge along the
        // third direction is clamped to the cells.
        if (!d_periodic[d] && d != location_index / 2)
        {
            const int last = d_domain_upper[d] + ((NDIM == 3 && d != c) ? 0 : 1);
            mu_index(d) = std::max(d_domain_lower[d], std::min(last, i(d)));
        }
    }
#if (NDIM == 2)
    const ArrayData<NDIM, double>& mu_array = d_mu_data->getArrayData();
#elif (NDIM == 3)
    const ArrayData<NDIM, double>& mu_array = d_mu_data->getArrayData(3 - c - location_index / 2);
#endif
#if !defined(NDEBUG)
    // The constructor checks that the fill ghost width is at most the ghost width of the viscosity data.
    TBOX_ASSERT(mu_array.getBox().contains(mu_index));
#endif
    const double value = mu_array(mu_index, 0);
    if (!(value > 0.0))
    {
        TBOX_ERROR(
            "PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::getViscosity():\n"
            << "  the viscosity " << value << " at index " << mu_index << " of patch " << d_patch.getPatchNumber()
            << " of level " << d_patch.getPatchLevelNumber() << " is not positive\n"
            << "  register initial conditions for the viscosity if only reset functions set it at the new time\n");
    }
    return value;
} // getViscosity

TangentialRule
PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::getRule(const unsigned int c,
                                                                  const unsigned int location_index,
                                                                  const hier::Index<NDIM>& i) const
{
    const VelocityBoundaryConditionCoefficients& bc_coefficients = d_bc_coefficients[c][location_index];
#if !defined(NDEBUG)
    TBOX_ASSERT(bc_coefficients.acoef_data && bc_coefficients.acoef_data->getBox().contains(i));
#endif
    const double alpha = (*bc_coefficients.acoef_data)(i, 0);
    const double beta = (*bc_coefficients.bcoef_data)(i, 0);
    if (classify_velocity_boundary_condition(alpha, beta) == VelocityBoundaryConditionType::VELOCITY)
    {
        return TangentialRule::PRESCRIBED;
    }
    switch (d_traction_bc_type)
    {
    case TRACTION:
        return TangentialRule::TRACTION;
    case PSEUDO_TRACTION:
        return TangentialRule::PSEUDO_TRACTION;
    default:
        TBOX_ERROR("PhysicalBoundarySchemeDivergenceFreeSide::PatchExtension::getRule():\n"
                   << "  unsupported traction boundary condition type: "
                   << enum_to_string<TractionBcType>(d_traction_bc_type) << "\n"
                   << "  use TRACTION or PSEUDO_TRACTION\n");
    }
    return TangentialRule::TRACTION;
} // getRule

/////////////////////////////// PUBLIC ///////////////////////////////////////

PhysicalBoundarySchemeDivergenceFreeSide::PhysicalBoundarySchemeDivergenceFreeSide(
    const INSHierarchyIntegrator& fluid_solver)
    : d_fluid_solver(fluid_solver)
{
    // intentionally blank
    return;
} // PhysicalBoundarySchemeDivergenceFreeSide

void
PhysicalBoundarySchemeDivergenceFreeSide::setMuPatchDataIndex(const int mu_interp_idx)
{
    d_mu_interp_idx = mu_interp_idx;
    return;
} // setMuPatchDataIndex

int
PhysicalBoundarySchemeDivergenceFreeSide::getMuPatchDataIndex() const
{
    return d_mu_interp_idx;
} // getMuPatchDataIndex

void
PhysicalBoundarySchemeDivergenceFreeSide::setGhostValues(Patch<NDIM>& patch,
                                                         const int data_idx,
                                                         const IBTK::detail::PhysicalBoundaryConditions& conditions,
                                                         const IntVector<NDIM>& ghost_width_to_fill) const
{
    PatchExtension extension(d_fluid_solver,
                             conditions.bc_coefs,
                             conditions.homogeneous_bc,
                             conditions.fill_time,
                             patch,
                             data_idx,
                             ghost_width_to_fill,
                             d_mu_interp_idx);
    extension.setGhostValues();
    return;
} // setGhostValues

void
PhysicalBoundarySchemeDivergenceFreeSide::setGhostValuesTranspose(
    Patch<NDIM>& patch,
    const int data_idx,
    const IBTK::detail::PhysicalBoundaryConditions& conditions,
    const IntVector<NDIM>& ghost_width_to_fill) const
{
    PatchExtension extension(d_fluid_solver,
                             conditions.bc_coefs,
                             conditions.homogeneous_bc,
                             conditions.fill_time,
                             patch,
                             data_idx,
                             ghost_width_to_fill,
                             d_mu_interp_idx);
    extension.setGhostValuesTranspose();
    return;
} // setGhostValuesTranspose

int
PhysicalBoundarySchemeDivergenceFreeSide::getRefineOpStencilWidth(const int /*smallest_ghost_width*/,
                                                                  const int /*largest_ghost_width*/) const
{
    return REFINE_OP_STENCIL_WIDTH;
} // getRefineOpStencilWidth

bool
PhysicalBoundarySchemeDivergenceFreeSide::usesCoefficients() const
{
    return true;
} // usesCoefficients

bool
PhysicalBoundarySchemeDivergenceFreeSide::appliesTo(const PatchData<NDIM>& data) const
{
    return dynamic_cast<const SideData<NDIM, double>*>(&data) != nullptr;
} // appliesTo

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace detail
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
