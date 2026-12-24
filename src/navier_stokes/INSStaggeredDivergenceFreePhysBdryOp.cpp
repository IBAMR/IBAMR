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
#include <ibamr/INSStaggeredDivergenceFreePhysBdryOp.h>
#include <ibamr/StokesSpecifications.h>
#include <ibamr/ibamr_enums.h>
#include <ibamr/private/ins_staggered_traction_stencil.h>
#include <ibamr/private/ins_velocity_bc.h>

#include <ibtk/PhysicalBoundaryUtilities.h>
#include <ibtk/ibtk_utilities.h>
#include <ibtk/private/ScopedShiftedPatchGeometry.h>
#include <ibtk/private/physical_boundary_geometry.h>

#include <tbox/Pointer.h>
#include <tbox/Utilities.h>

#include <ArrayData.h>
#include <BoundaryBox.h>
#include <Box.h>
#include <BoxArray.h>
#include <BoxList.h>
#include <CartesianPatchGeometry.h>
#include <EdgeData.h>
#include <GridGeometry.h>
#include <Index.h>
#include <IntVector.h>
#include <NodeData.h>
#include <Patch.h>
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
#include <iterator>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <set>
#include <utility>
#include <vector>

#include <ibamr/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBAMR
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
constexpr int REFINE_OP_STENCIL_WIDTH = 0;

// A value id is id >= 0 for the temporary with number id, and id < 0 for the face with index -id - 1 of the patch data.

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

// The number of boundaries in region, which is true at the location index of each boundary in the set.
inline int
count_boundaries(const std::array<bool, 2 * NDIM>& region)
{
    return static_cast<int>(std::count(region.begin(), region.end(), true));
} // count_boundaries

// The refinement ratio and the box of a patch, the leading part of the keys of its extension maps. A std::array key:
// IBSAMRAI2's IntVector operator< is componentwise, not a strict weak order.
inline std::array<int, 3 * NDIM>
get_patch_key(const IntVector<NDIM>& ratio, const Box<NDIM>& box)
{
    std::array<int, 3 * NDIM> key;
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        key[d] = ratio(d);
        key[NDIM + d] = box.lower(d);
        key[2 * NDIM + d] = box.upper(d);
    }
    return key;
} // get_patch_key
} // namespace

/*!
 * The assignments that set the ghost values, in dependence order. Each sets a temporary or a face of the patch data to
 * a weighted sum of values and boundary data.
 */
struct INSStaggeredDivergenceFreePhysBdryOp::ExtensionMap
{
    // A face of the patch data: the component and the offset in the data array.
    struct Face
    {
        unsigned int axis;
        int offset;
    };

    // weight times the value with the id value_id.
    struct Term
    {
        int value_id;
        double weight;
    };

    // weight times the value of a data point.
    struct DataTerm
    {
        int point;
        double weight;
    };

    // The assignment to the value id target of the terms and data terms that start at first_term and first_data_term.
    struct Assignment
    {
        int target;
        std::size_t first_term;
        std::size_t num_terms;
        std::size_t first_data_term;
        std::size_t num_data_terms;
    };

    // The coefficient g of component axis at the boundary face index of the boundary location_index. mu_index is the
    // index of the nearest interpolated viscosity node (2D) or edge (3D) in the domain.
    struct DataPoint
    {
        unsigned int axis;
        unsigned int location_index;
        hier::Index<NDIM> index;
        hier::Index<NDIM> mu_index;
        bool divide_by_mu;
    };

    // The points evaluated by one call to the coefficient object.
    struct Batch
    {
        unsigned int axis;
        unsigned int location_index;
        Box<NDIM> box;
        std::vector<int> points;
    };

    // Return the values of the data points on patch at fill_time, from g of bc_coefs (zero if homogeneous_bc). Traction
    // data are divided by mu, or by the viscosity in the patch data mu_idx unless it is invalid_index.
    std::vector<double> evaluateDataPoints(Patch<NDIM>& patch,
                                           const Pointer<Variable<NDIM>>& u_var,
                                           const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                                           double fill_time,
                                           double mu,
                                           int mu_idx,
                                           bool homogeneous_bc) const;

    // Assign the ghost values of the patch data u from its values in the domain and the values of the data points.
    void apply(const std::array<double*, NDIM>& u, const std::vector<double>& point_values) const;

    // Apply the transpose of apply() with zero data points to the patch data u.
    void applyTranspose(const std::array<double*, NDIM>& u) const;

    // Set the values of the patch data u at the faces that apply() cannot compute to zero.
    void zeroNotComputableFaces(const std::array<double*, NDIM>& u) const;

    // Multiply the values of the patch data u at the traction normal faces by two.
    void scaleTractionNormalFaces(const std::array<double*, NDIM>& u) const;

    std::vector<Face> faces;
    int num_temporaries = 0;
    std::vector<Assignment> assignments;
    std::vector<Term> terms;
    std::vector<DataTerm> data_terms;
    std::vector<int> not_computable_faces;

    // The faces of the patch data on a physical boundary, in the domain along the other axes, at which the normal
    // velocity has a traction condition.
    std::vector<Face> traction_normal_faces;

    std::vector<DataPoint> points;
    std::vector<Batch> batches;

    // The types of the boundary conditions that the extension map was built for.
    std::vector<detail::VelocityBcType> bc_types;
};

/*!
 * Construction of an ExtensionMap by the recursion that defines the ghost values.
 */
class INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder
{
public:
    // Prepare to build the extension map of patch for the patch data u_data, filling the ghost values within
    // ghost_width_to_fill at fill_time. The patch must outlive the builder.
    ExtensionMapBuilder(const INSHierarchyIntegrator& fluid_solver,
                        const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                        Patch<NDIM>& patch,
                        const Pointer<Variable<NDIM>>& u_var,
                        const SideData<NDIM, double>& u_data,
                        const IntVector<NDIM>& ghost_width_to_fill,
                        double fill_time);

    std::shared_ptr<ExtensionMap> build();

    // Return the type of the boundary condition at each boundary face that the extension can use; stop with an error
    // for unsupported coefficients.
    std::vector<detail::VelocityBcType> evaluateBcTypes();

private:
    // A weighted sum of values and data points.
    struct LinearCombination
    {
        std::vector<ExtensionMap::Term> terms;
        std::vector<ExtensionMap::DataTerm> data_terms;
    };

    // The coefficients a and b of a component on a boundary.
    struct BcCoefficients
    {
        Box<NDIM> box;
        Pointer<ArrayData<NDIM, double>> acoef_data, bcoef_data;
    };

    // Add weight times the value with the id value_id to terms, combining it with an existing term for that value.
    static void addTerm(std::vector<ExtensionMap::Term>& terms, int value_id, double weight);

    // Add weight times the data point to data_terms, combining it with an existing term for that point.
    static void addDataTerm(std::vector<ExtensionMap::DataTerm>& data_terms, int point, double weight);

    // Return the set of boundaries that the face i of component axis lies beyond.
    std::array<bool, 2 * NDIM> getRegion(unsigned int axis, const hier::Index<NDIM>& i) const;

    // Return the value id of the face i of component axis in the patch data, or nothing if it is not in the data.
    std::optional<int> getFaceValueId(unsigned int axis, const hier::Index<NDIM>& i);

    // Return the value id of the value of the face i of component axis, adding the assignments that compute it to the
    // extension map, or nothing if it is not computable.
    std::optional<int> getValue(unsigned int axis, const hier::Index<NDIM>& i);

    // Return the value id of the value of the face i across the boundary location_index, adding its assignments to the
    // extension map, or nothing if it is not computable.
    std::optional<int> getValueAcross(unsigned int location_index, unsigned int axis, const hier::Index<NDIM>& i);

    // Return the value id of the value of the face i of a cell in region: the value across the boundary location_index
    // if the face lies beyond the same boundaries as the cell, and the value of the face itself otherwise.
    std::optional<int> getValueInRegion(unsigned int location_index,
                                        const std::array<bool, 2 * NDIM>& region,
                                        unsigned int axis,
                                        const hier::Index<NDIM>& i);

    // Add scale times h_axis times the divergence of the cell to value. Return false if it is not computable.
    bool addCellDivergence(LinearCombination& value, unsigned int axis, const hier::Index<NDIM>& cell, double scale);

    // Set value to the value across the boundary location_index of the face i of the component normal to it, which
    // determines the divergence of the adjacent ghost cell. Return false if it is not computable.
    bool setNormalValue(unsigned int location_index,
                        unsigned int axis,
                        const hier::Index<NDIM>& i,
                        LinearCombination& value);

    // Set value to the value across the boundary location_index of the face i of a tangential component. Return false
    // if it is not computable.
    bool setTangentialValue(unsigned int location_index,
                            unsigned int axis,
                            const hier::Index<NDIM>& i,
                            LinearCombination& value);

    // Add weight times the normal velocity at the face f across the boundary location_index to value. Return false if
    // it is not computable.
    bool addNormalVelocity(LinearCombination& value,
                           const hier::Index<NDIM>& f,
                           unsigned int location_index,
                           unsigned int axis,
                           const std::array<bool, 2 * NDIM>& region,
                           double weight);

    // Return how component axis is determined across the boundary location_index at the boundary face index.
    TangentialRule getRule(unsigned int axis, unsigned int location_index, const hier::Index<NDIM>& index) const;

    // Return the index of the data point of component axis at the boundary face index of location_index, adding it if
    // needed.
    int getDataPoint(unsigned int axis, unsigned int location_index, const hier::Index<NDIM>& index, bool divide_by_mu);

    // Evaluate the coefficients a and b of the boundary conditions.
    void evaluateBcCoefficients();

    // Add the faces of the patch data with a traction condition on the normal velocity to the extension map.
    void findTractionNormalFaces();

    // Add the assignment of value to the value id target.
    void addAssignment(LinearCombination& value, int target);

    // Group the data points into batches that one call to a coefficient object evaluates.
    void groupDataPoints();

    int newTemporary();

    const std::vector<RobinBcCoefStrategy<NDIM>*>& d_bc_coefs;
    Patch<NDIM>& d_patch;
    Pointer<Variable<NDIM>> d_u_var;
    TractionBcType d_traction_bc_type;
    bool d_has_source;
    double d_fill_time;

    // The boxes of the faces of the patch data, and of the faces that the fill uses and sets.
    std::array<Box<NDIM>, NDIM> d_data_box, d_fill_box;
    Box<NDIM> d_data_cell_box;
    std::array<double, NDIM> d_dx;
    std::array<int, NDIM> d_fill_ghost_width, d_domain_lower, d_domain_upper;
    std::array<bool, NDIM> d_periodic;

    std::map<std::pair<unsigned int, unsigned int>, BcCoefficients> d_bc_coefficients;
    std::map<std::array<int, NDIM + 1>, int> d_face_ids;
    std::map<std::array<int, NDIM + 2>, int> d_point_ids;
    // The cached values, by the key of a value: which value, the axis, and the index of the face.
    std::map<std::array<int, NDIM + 2>, std::optional<int>> d_cached_ids;
    std::shared_ptr<ExtensionMap> d_extension_map;
};

/////////////////////////////// EXTENSION MAP BUILDER ////////////////////////

INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::ExtensionMapBuilder(
    const INSHierarchyIntegrator& fluid_solver,
    const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
    Patch<NDIM>& patch,
    const Pointer<Variable<NDIM>>& u_var,
    const SideData<NDIM, double>& u_data,
    const IntVector<NDIM>& ghost_width_to_fill,
    const double fill_time)
    : d_bc_coefs(bc_coefs),
      d_patch(patch),
      d_u_var(u_var),
      d_traction_bc_type(fluid_solver.getTractionBcType()),
      d_has_source(fluid_solver.hasVelocityDivergenceFunction()),
      d_fill_time(fill_time),
      d_extension_map(std::make_shared<ExtensionMap>())
{
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
    const IntVector<NDIM> gcw_to_fill = IntVector<NDIM>::min(u_data.getGhostCellWidth(), ghost_width_to_fill);
    d_data_cell_box = u_data.getGhostBox();
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        d_data_box[axis] = u_data.getArrayData(axis).getBox();
        d_fill_box[axis] = SideGeometry<NDIM>::toSideBox(Box<NDIM>::grow(patch.getBox(), gcw_to_fill), axis);
        d_dx[axis] = pgeom->getDx()[axis];
        d_fill_ghost_width[axis] = gcw_to_fill(axis);
    }

    // The domain must be a single box.
    const Pointer<PatchHierarchy<NDIM>> hierarchy = fluid_solver.getPatchHierarchy();
    if (!hierarchy)
    {
        TBOX_ERROR("INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::ExtensionMapBuilder():\n"
                   << "  the fluid solver has no patch hierarchy\n"
                   << "  call initializePatchHierarchy() on the fluid solver before filling ghost cells\n");
    }
    const BoxArray<NDIM> domain =
        IBTK::detail::get_periodic_physical_domain(hierarchy->getGridGeometry(), pgeom->getRatio());
    Box<NDIM> domain_box = domain[0];
    for (int n = 1; n < domain.size(); ++n)
    {
        domain_box += domain[n];
    }
    BoxList<NDIM> uncovered(domain_box);
    uncovered.removeIntersections(BoxList<NDIM>(domain));
    if (uncovered.getNumberOfItems() != 0)
    {
        TBOX_ERROR("INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::ExtensionMapBuilder():\n"
                   << "  the physical domain is not a single rectangular box\n"
                   << "  use a physical domain that consists of one box\n");
    }
    const IntVector<NDIM> periodic_shift =
        fluid_solver.getPatchHierarchy()->getGridGeometry()->getPeriodicShift(pgeom->getRatio());
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        d_domain_lower[d] = domain_box.lower(d);
        d_domain_upper[d] = domain_box.upper(d);
        d_periodic[d] = periodic_shift(d) != 0;
        if (!d_periodic[d] && d_domain_upper[d] - d_domain_lower[d] + 1 < gcw_to_fill.max())
        {
            TBOX_ERROR("INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::ExtensionMapBuilder():\n"
                       << "  the physical domain is " << d_domain_upper[d] - d_domain_lower[d] + 1
                       << " cells wide along axis " << d << ", less than the fill ghost width, " << gcw_to_fill.max()
                       << "\n"
                       << "  the domain must be at least as wide as the fill ghost width\n");
        }
        // The operator declares the stencil width zero, so SAMRAI sets no ghost faces on a temporary coarse patch, and
        // the fill reads faces up to the fill ghost width inward from a physical boundary.
        if (!d_periodic[d] && (pgeom->getTouchesRegularBoundary(d, 0) || pgeom->getTouchesRegularBoundary(d, 1)) &&
            patch.getBox().numberCells(d) < gcw_to_fill(d))
        {
            TBOX_ERROR("INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::ExtensionMapBuilder():\n"
                       << "  the patch is " << patch.getBox().numberCells(d) << " cells wide along axis " << d
                       << ", less than the fill ghost width at a physical boundary, " << gcw_to_fill(d) << "\n"
                       << "  a patch that touches a physical boundary must be at least as wide as the fill ghost "
                          "width\n");
        }
    }
} // ExtensionMapBuilder

std::shared_ptr<INSStaggeredDivergenceFreePhysBdryOp::ExtensionMap>
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::build()
{
    d_extension_map->bc_types = evaluateBcTypes();
    for (unsigned int axis = 0; axis < NDIM; ++axis)
    {
        for (Box<NDIM>::Iterator b(d_fill_box[axis]); b; b++)
        {
            const hier::Index<NDIM>& i = b();
            if (count_boundaries(getRegion(axis, i)) != 0 && !getValue(axis, i))
            {
                d_extension_map->not_computable_faces.push_back(-*getFaceValueId(axis, i) - 1);
            }
        }
    }
    findTractionNormalFaces();
    groupDataPoints();
    return d_extension_map;
} // build

std::vector<detail::VelocityBcType>
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::evaluateBcTypes()
{
    evaluateBcCoefficients();
    std::vector<detail::VelocityBcType> types;
    for (const auto& entry : d_bc_coefficients)
    {
        const BcCoefficients& bc_coefficients = entry.second;
        for (Box<NDIM>::Iterator b(bc_coefficients.box); b; b++)
        {
            const double alpha = (*bc_coefficients.acoef_data)(b(), 0);
            const double beta = (*bc_coefficients.bcoef_data)(b(), 0);
            types.push_back(detail::classify_velocity_bc(alpha, beta));
        }
    }
    return types;
} // evaluateBcTypes

void
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::addTerm(std::vector<ExtensionMap::Term>& terms,
                                                                   const int value_id,
                                                                   const double weight)
{
    for (auto& term : terms)
    {
        if (term.value_id == value_id)
        {
            term.weight += weight;
            return;
        }
    }
    terms.push_back({ value_id, weight });
} // addTerm

void
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::addDataTerm(std::vector<ExtensionMap::DataTerm>& data_terms,
                                                                       const int point,
                                                                       const double weight)
{
    for (auto& term : data_terms)
    {
        if (term.point == point)
        {
            term.weight += weight;
            return;
        }
    }
    data_terms.push_back({ point, weight });
} // addDataTerm

std::array<bool, 2 * NDIM>
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::getRegion(const unsigned int axis,
                                                                     const hier::Index<NDIM>& i) const
{
    std::array<bool, 2 * NDIM> region{};
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        if (d_periodic[d])
        {
            continue;
        }
        if (i(d) < d_domain_lower[d])
        {
            region[get_location_index(d, false)] = true;
        }
        else if (i(d) > d_domain_upper[d] + (d == axis ? 1 : 0))
        {
            region[get_location_index(d, true)] = true;
        }
    }
    return region;
} // getRegion

std::optional<int>
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::getFaceValueId(const unsigned int axis,
                                                                          const hier::Index<NDIM>& i)
{
    if (!d_fill_box[axis].contains(i))
    {
        return std::nullopt;
    }
    std::array<int, NDIM + 1> key;
    key[0] = static_cast<int>(axis);
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        key[d + 1] = i(d);
    }
    const auto it = d_face_ids.find(key);
    if (it != d_face_ids.end())
    {
        return -it->second - 1;
    }
    const int id = static_cast<int>(d_extension_map->faces.size());
    d_extension_map->faces.push_back({ axis, d_data_box[axis].offset(i) });
    d_face_ids[key] = id;
    return -id - 1;
} // getFaceValueId

std::optional<int>
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::getValue(const unsigned int axis, const hier::Index<NDIM>& i)
{
    if (!d_fill_box[axis].contains(i))
    {
        return std::nullopt;
    }
    const std::array<bool, 2 * NDIM> region = getRegion(axis, i);
    if (count_boundaries(region) == 0)
    {
        return getFaceValueId(axis, i);
    }
    std::array<int, NDIM + 2> key;
    key[0] = 0;
    key[1] = static_cast<int>(axis);
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        key[d + 2] = i(d);
    }
    const auto it = d_cached_ids.find(key);
    if (it != d_cached_ids.end())
    {
        return it->second;
    }

    const int target = *getFaceValueId(axis, i);
    const int n = count_boundaries(region);
    LinearCombination value;
    bool computable = true;
    for (unsigned int location_index = 0; location_index < 2 * NDIM && computable; ++location_index)
    {
        if (!region[location_index])
        {
            continue;
        }
        if (n == 1)
        {
            computable = (location_index / 2 == axis) ? setNormalValue(location_index, axis, i, value) :
                                                        setTangentialValue(location_index, axis, i, value);
        }
        else
        {
            const std::optional<int> across_id = getValueAcross(location_index, axis, i);
            computable = across_id.has_value();
            if (computable)
            {
                addTerm(value.terms, *across_id, 1.0 / n);
            }
        }
    }
    std::optional<int> result;
    if (computable)
    {
        addAssignment(value, target);
        result = target;
    }
    d_cached_ids[key] = result;
    return result;
} // getValue

std::optional<int>
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::getValueAcross(const unsigned int location_index,
                                                                          const unsigned int axis,
                                                                          const hier::Index<NDIM>& i)
{
    const std::array<bool, 2 * NDIM> region = getRegion(axis, i);
    if (count_boundaries(region) == 1)
    {
        return getValue(axis, i);
    }
    if (!d_fill_box[axis].contains(i))
    {
        return std::nullopt;
    }
    std::array<int, NDIM + 2> key;
    key[0] = 1 + static_cast<int>(location_index);
    key[1] = static_cast<int>(axis);
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        key[d + 2] = i(d);
    }
    const auto it = d_cached_ids.find(key);
    if (it != d_cached_ids.end())
    {
        return it->second;
    }
    const int target = newTemporary();
    LinearCombination value;
    const bool computable = (location_index / 2 == axis) ? setNormalValue(location_index, axis, i, value) :
                                                           setTangentialValue(location_index, axis, i, value);
    std::optional<int> result;
    if (computable)
    {
        addAssignment(value, target);
        result = target;
    }
    d_cached_ids[key] = result;
    return result;
} // getValueAcross

std::optional<int>
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::getValueInRegion(const unsigned int location_index,
                                                                            const std::array<bool, 2 * NDIM>& region,
                                                                            const unsigned int axis,
                                                                            const hier::Index<NDIM>& i)
{
    return getRegion(axis, i) == region ? getValueAcross(location_index, axis, i) : getValue(axis, i);
} // getValueInRegion

bool
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::addCellDivergence(LinearCombination& value,
                                                                             const unsigned int axis,
                                                                             const hier::Index<NDIM>& cell,
                                                                             const double scale)
{
    hier::Index<NDIM> upper = cell;
    upper(axis) += 1;
    const std::optional<int> hi = getValue(axis, upper);
    const std::optional<int> lo = getValue(axis, cell);
    if (!hi || !lo)
    {
        return false;
    }
    addTerm(value.terms, *hi, scale);
    addTerm(value.terms, *lo, -scale);
    for (unsigned int t = 0; t < NDIM; ++t)
    {
        if (t == axis)
        {
            continue;
        }
        hier::Index<NDIM> cell_t = cell;
        cell_t(t) += 1;
        const std::optional<int> t_hi = getValue(t, cell_t);
        const std::optional<int> t_lo = getValue(t, cell);
        if (!t_hi || !t_lo)
        {
            return false;
        }
        const double weight = scale * d_dx[axis] / d_dx[t];
        addTerm(value.terms, *t_hi, weight);
        addTerm(value.terms, *t_lo, -weight);
    }
    return true;
} // addCellDivergence

bool
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::setNormalValue(const unsigned int location_index,
                                                                          const unsigned int axis,
                                                                          const hier::Index<NDIM>& i,
                                                                          LinearCombination& value)
{
    const bool is_upper = location_index % 2 == 1;
    const std::array<bool, 2 * NDIM> region = getRegion(axis, i);
    hier::Index<NDIM> cell = i;
    hier::Index<NDIM> inner = i;
    if (is_upper)
    {
        cell(axis) -= 1;
        inner(axis) -= 1;
    }
    else
    {
        inner(axis) += 1;
    }
    const std::optional<int> inner_id = getValueInRegion(location_index, region, axis, inner);
    if (!inner_id)
    {
        return false;
    }
    addTerm(value.terms, *inner_id, 1.0);
    for (unsigned int t = 0; t < NDIM; ++t)
    {
        if (t == axis)
        {
            continue;
        }
        hier::Index<NDIM> cell_hi = cell;
        cell_hi(t) += 1;
        const std::optional<int> hi_id = getValueInRegion(location_index, region, t, cell_hi);
        const std::optional<int> lo_id = getValueInRegion(location_index, region, t, cell);
        if (!hi_id || !lo_id)
        {
            return false;
        }
        const double weight = (is_upper ? -1.0 : 1.0) * d_dx[axis] / d_dx[t];
        addTerm(value.terms, *hi_id, weight);
        addTerm(value.terms, *lo_id, -weight);
    }
    if (d_has_source)
    {
        // The ghost cell has the divergence of the interior cell next to the boundary with the same tangential
        // indices.
        hier::Index<NDIM> nearest = cell;
        nearest(axis) = is_upper ? d_domain_upper[axis] : d_domain_lower[axis];
        return addCellDivergence(value, axis, nearest, is_upper ? +1.0 : -1.0);
    }
    return true;
} // setNormalValue

bool
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::setTangentialValue(const unsigned int location_index,
                                                                              const unsigned int axis,
                                                                              const hier::Index<NDIM>& i,
                                                                              LinearCombination& value)
{
    const unsigned int normal_axis = location_index / 2;
    const bool is_upper = location_index % 2 == 1;
    const std::array<bool, 2 * NDIM> region = getRegion(axis, i);
    const int k =
        is_upper ? i(normal_axis) - d_domain_upper[normal_axis] - 1 : d_domain_lower[normal_axis] - 1 - i(normal_axis);
    hier::Index<NDIM> mirror = i;
    mirror(normal_axis) = is_upper ? d_domain_upper[normal_axis] - k : d_domain_lower[normal_axis] + k;
    const std::optional<int> mirror_id = getValue(axis, mirror);
    if (!mirror_id)
    {
        return false;
    }
    hier::Index<NDIM> boundary_face = i;
    boundary_face(normal_axis) = is_upper ? d_domain_upper[normal_axis] + 1 : d_domain_lower[normal_axis];
    const double sgn = is_upper ? +1.0 : -1.0;
    const double gamma_weight = (2.0 * k + 1.0) * d_dx[normal_axis] * sgn;
    switch (getRule(axis, location_index, boundary_face))
    {
    case TangentialRule::PRESCRIBED:
        addTerm(value.terms, *mirror_id, -1.0);
        addDataTerm(value.data_terms, getDataPoint(axis, location_index, boundary_face, false), 2.0);
        break;
    case TangentialRule::PSEUDO_TRACTION:
        addTerm(value.terms, *mirror_id, 1.0);
        addDataTerm(value.data_terms, getDataPoint(axis, location_index, boundary_face, true), gamma_weight);
        break;
    case TangentialRule::TRACTION:
    {
        addTerm(value.terms, *mirror_id, 1.0);
        addDataTerm(value.data_terms, getDataPoint(axis, location_index, boundary_face, true), gamma_weight);
        hier::Index<NDIM> boundary_face_below = boundary_face;
        boundary_face_below(axis) -= 1;

        // Beyond a domain corner, use the nearest pair of normal faces within the filled ghost width of the domain. The
        // pair depends only on the domain and that width, not on the patch.
        if (!d_periodic[axis])
        {
            const int lower_end = d_domain_lower[axis] - d_fill_ghost_width[axis];
            const int upper_end = d_domain_upper[axis] + d_fill_ghost_width[axis];
            int shift = 0;
            if (boundary_face_below(axis) < lower_end)
            {
                shift = lower_end - boundary_face_below(axis);
            }
            else if (boundary_face(axis) > upper_end)
            {
                shift = upper_end - boundary_face(axis);
            }
            boundary_face(axis) += shift;
            boundary_face_below(axis) += shift;
        }
        const double weight = gamma_weight / d_dx[axis];
        if (!addNormalVelocity(value, boundary_face, location_index, axis, region, -weight) ||
            !addNormalVelocity(value, boundary_face_below, location_index, axis, region, +weight))
        {
            return false;
        }
        break;
    }
    }
    return true;
} // setTangentialValue

bool
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::addNormalVelocity(LinearCombination& value,
                                                                             const hier::Index<NDIM>& f,
                                                                             const unsigned int location_index,
                                                                             const unsigned int axis,
                                                                             const std::array<bool, 2 * NDIM>& region,
                                                                             const double weight)
{
    const unsigned int normal_axis = location_index / 2;
    std::array<bool, 2 * NDIM> other_region = region;
    other_region[location_index] = false;
    const std::array<bool, 2 * NDIM> f_region = getRegion(normal_axis, f);
    std::array<bool, 2 * NDIM> extra_region{};
    for (unsigned int l = 0; l < 2 * NDIM; ++l)
    {
        extra_region[l] = f_region[l] && !other_region[l];
    }

    // One cell beyond a corner, the value is 2*u_b - u (u at the nearest face on the adjacent boundary B) if the
    // condition on B prescribes the normal velocity u_b, and an extrapolation along B otherwise.
    if (count_boundaries(extra_region) == 0)
    {
        const std::optional<int> id = getValue(normal_axis, f);
        if (!id)
        {
            return false;
        }
        addTerm(value.terms, *id, weight);
        return true;
    }
    const unsigned int adjacent_lower_location_index = get_location_index(axis, false);
    const unsigned int adjacent_upper_location_index = get_location_index(axis, true);
    const auto is_only_extra = [&](const unsigned int l)
    { return extra_region[l] && count_boundaries(extra_region) == 1; };
    if (!is_only_extra(adjacent_lower_location_index) && !is_only_extra(adjacent_upper_location_index))
    {
        TBOX_ERROR("INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::addNormalVelocity():\n"
                   << "  the normal velocity face " << f << " is not one cell beyond a corner of the boundary "
                   << location_index << "\n");
    }
    const int step = is_only_extra(adjacent_lower_location_index) ? +1 : -1;

    // A boundary segment of one face has no second face to extrapolate from.
    const int j_next = f(axis) + 2 * step;
    const bool can_extrapolate = j_next >= d_domain_lower[axis] && j_next <= d_domain_upper[axis];
    detail::NormalVelocityStencil stencil =
        detail::get_corner_normal_velocity_stencil(f, normal_axis, axis, step, can_extrapolate);
    hier::Index<NDIM> adjacent_boundary_face = f;
    adjacent_boundary_face(axis) =
        stencil.adjacent_location_index % 2 == 1 ? d_domain_upper[axis] + 1 : d_domain_lower[axis];
    if (getRule(normal_axis, stencil.adjacent_location_index, adjacent_boundary_face) == TangentialRule::PRESCRIBED)
    {
        stencil.useAdjacentBoundaryValue();
    }
    for (int n = 0; n < 2; ++n)
    {
        if (stencil.weight[n] == 0.0)
        {
            continue;
        }
        const std::optional<int> id = getValue(normal_axis, stencil.idx[n]);
        if (!id)
        {
            return false;
        }
        addTerm(value.terms, *id, weight * stencil.weight[n]);
    }
    if (stencil.uses_adjacent_boundary_value)
    {
        addDataTerm(value.data_terms,
                    getDataPoint(normal_axis, stencil.adjacent_location_index, adjacent_boundary_face, false),
                    2.0 * weight);
    }
    return true;
} // addNormalVelocity

TangentialRule
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::getRule(const unsigned int axis,
                                                                   const unsigned int location_index,
                                                                   const hier::Index<NDIM>& index) const
{
    const auto it = d_bc_coefficients.find(std::make_pair(axis, location_index));
    if (it == d_bc_coefficients.end() || !it->second.box.contains(index))
    {
        TBOX_ERROR("INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::getRule():\n"
                   << "  the boundary condition of component " << axis << " on the boundary " << location_index
                   << " has no coefficients at the boundary face " << index << "\n");
    }
    const double alpha = (*it->second.acoef_data)(index, 0);
    const double beta = (*it->second.bcoef_data)(index, 0);
    if (detail::classify_velocity_bc(alpha, beta) == detail::VelocityBcType::VELOCITY)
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
        TBOX_ERROR("INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::getRule():\n"
                   << "  unsupported traction boundary condition type: "
                   << enum_to_string<TractionBcType>(d_traction_bc_type) << "\n"
                   << "  use TRACTION or PSEUDO_TRACTION\n");
    }
    return TangentialRule::TRACTION;
} // getRule

int
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::getDataPoint(const unsigned int axis,
                                                                        const unsigned int location_index,
                                                                        const hier::Index<NDIM>& index,
                                                                        const bool divide_by_mu)
{
    std::array<int, NDIM + 2> key;
    key[0] = static_cast<int>(axis);
    key[1] = static_cast<int>(location_index);
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        key[d + 2] = index(d);
    }
    const auto it = d_point_ids.find(key);
    if (it != d_point_ids.end())
    {
        return it->second;
    }
    const int id = static_cast<int>(d_extension_map->points.size());
    hier::Index<NDIM> mu_index = index;
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        // Along the boundary, the node (edge) index is clamped to the domain's nodes, except that an edge along the
        // third direction is clamped to the cells.
        if (!d_periodic[d] && d != location_index / 2)
        {
            const int last = d_domain_upper[d] + ((NDIM == 3 && d != axis) ? 0 : 1);
            mu_index(d) = std::max(d_domain_lower[d], std::min(last, index(d)));
        }
    }
    d_extension_map->points.push_back({ axis, location_index, index, mu_index, divide_by_mu });
    d_point_ids[key] = id;
    return id;
} // getDataPoint

void
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::evaluateBcCoefficients()
{
    const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs = d_bc_coefs;
    Box<NDIM> cell_box = d_data_cell_box;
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
                if (bc_coefs.size() != NDIM || !bc_coefs[axis])
                {
                    TBOX_ERROR("INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::evaluateBcCoefficients():\n"
                               << "  the fluid solver has no velocity boundary conditions for component " << axis
                               << "\n"
                               << "  register them with registerPhysicalBoundaryConditions()\n");
                }
                BcCoefficients bc_coefficients;
                bc_coefficients.box = SideGeometry<NDIM>::toSideBox(cell_box, axis);
                const int plane = is_upper ? d_domain_upper[normal_axis] + 1 : d_domain_lower[normal_axis];
                bc_coefficients.box.lower()(normal_axis) = plane;
                bc_coefficients.box.upper()(normal_axis) = plane;
                bc_coefficients.acoef_data = new ArrayData<NDIM, double>(bc_coefficients.box, 1);
                bc_coefficients.bcoef_data = new ArrayData<NDIM, double>(bc_coefficients.box, 1);
                // setBcCoefs() requires all three arrays, though only a and b are used.
                Pointer<ArrayData<NDIM, double>> gcoef_data = new ArrayData<NDIM, double>(bc_coefficients.box, 1);
                Box<NDIM> bdry_cell_box = bc_coefficients.box;
                if (!is_upper)
                {
                    bdry_cell_box.shift(normal_axis, -1);
                }
                const BoundaryBox<NDIM> bdry_box(bdry_cell_box, 1, location_index);
                {
                    // Evaluate the coefficients at the faces of the component, with the geometry shifted by half a
                    // cell along a tangential component. The faces of the normal component lie on the boundary.
                    std::array<double, NDIM> shift{};
                    if (axis != normal_axis) shift[axis] = -0.5 * d_dx[axis];
                    const IBTK::detail::ScopedShiftedPatchGeometry shifted_geometry(d_patch, shift);
                    bc_coefs[axis]->setBcCoefs(bc_coefficients.acoef_data,
                                               bc_coefficients.bcoef_data,
                                               gcoef_data,
                                               d_u_var,
                                               d_patch,
                                               bdry_box,
                                               d_fill_time);
                }
                d_bc_coefficients[std::make_pair(axis, location_index)] = bc_coefficients;
            }
        }
    }
} // evaluateBcCoefficients

void
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::findTractionNormalFaces()
{
    for (const auto& entry : d_bc_coefficients)
    {
        const unsigned int axis = entry.first.first;
        const unsigned int location_index = entry.first.second;
        if (location_index / 2 != axis)
        {
            continue;
        }
        const BcCoefficients& bc_coefficients = entry.second;
        for (Box<NDIM>::Iterator b(bc_coefficients.box); b; b++)
        {
            const hier::Index<NDIM>& i = b();
            const double alpha = (*bc_coefficients.acoef_data)(i, 0);
            const double beta = (*bc_coefficients.bcoef_data)(i, 0);
            if (d_data_box[axis].contains(i) && count_boundaries(getRegion(axis, i)) == 0 &&
                detail::classify_velocity_bc(alpha, beta) == detail::VelocityBcType::TRACTION)
            {
                d_extension_map->traction_normal_faces.push_back({ axis, d_data_box[axis].offset(i) });
            }
        }
    }
} // findTractionNormalFaces

void
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::addAssignment(LinearCombination& value, const int target)
{
    ExtensionMap::Assignment assignment;
    assignment.target = target;
    assignment.first_term = d_extension_map->terms.size();
    assignment.num_terms = value.terms.size();
    assignment.first_data_term = d_extension_map->data_terms.size();
    assignment.num_data_terms = value.data_terms.size();
    d_extension_map->terms.insert(d_extension_map->terms.end(), value.terms.begin(), value.terms.end());
    d_extension_map->data_terms.insert(
        d_extension_map->data_terms.end(), value.data_terms.begin(), value.data_terms.end());
    d_extension_map->assignments.push_back(assignment);
} // addAssignment

void
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::groupDataPoints()
{
    std::map<std::pair<unsigned int, unsigned int>, std::size_t> batch_ids;
    for (int p = 0; p < static_cast<int>(d_extension_map->points.size()); ++p)
    {
        const ExtensionMap::DataPoint& point = d_extension_map->points[p];
        const auto key = std::make_pair(point.axis, point.location_index);
        auto it = batch_ids.find(key);
        if (it == batch_ids.end())
        {
            it = batch_ids.insert(std::make_pair(key, d_extension_map->batches.size())).first;
            d_extension_map->batches.push_back(
                { point.axis, point.location_index, Box<NDIM>(point.index, point.index), {} });
        }
        ExtensionMap::Batch& batch = d_extension_map->batches[it->second];
        batch.box += Box<NDIM>(point.index, point.index);
        batch.points.push_back(p);
    }
} // groupDataPoints

int
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMapBuilder::newTemporary()
{
    return d_extension_map->num_temporaries++;
} // newTemporary

/////////////////////////////// EXTENSION MAP ////////////////////////////////

std::vector<double>
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMap::evaluateDataPoints(
    Patch<NDIM>& patch,
    const Pointer<Variable<NDIM>>& u_var,
    const std::vector<RobinBcCoefStrategy<NDIM>*>& bc_coefs,
    const double fill_time,
    const double mu,
    const int mu_idx,
    const bool homogeneous_bc) const
{
    std::vector<double> values(points.size(), 0.0);
    if (homogeneous_bc)
    {
        return values;
    }
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
#if (NDIM == 2)
    Pointer<NodeData<NDIM, double>> mu_data;
#elif (NDIM == 3)
    Pointer<EdgeData<NDIM, double>> mu_data;
#endif
    // The viscosity at the boundary node (2D) or edge (3D) of a data point. The viscosity data are looked up at the
    // first nonzero traction datum.
    const auto viscosity = [&](const DataPoint& point)
    {
        if (mu_idx == invalid_index)
        {
            return mu;
        }
        if (!mu_data)
        {
            mu_data = patch.getPatchData(mu_idx);
            if (!mu_data)
            {
                TBOX_ERROR("INSStaggeredDivergenceFreePhysBdryOp::ExtensionMap::evaluateDataPoints():\n"
                           << "  the viscosity patch data " << mu_idx << " are not allocated on patch "
                           << patch.getPatchNumber() << " of level " << patch.getPatchLevelNumber() << "\n"
                           << "  fill the ghost cells only on patches of the hierarchy of the fluid solver\n");
            }
        }
#if (NDIM == 2)
        const ArrayData<NDIM, double>& mu_array = mu_data->getArrayData();
#elif (NDIM == 3)
        const ArrayData<NDIM, double>& mu_array = mu_data->getArrayData(3 - point.axis - point.location_index / 2);
#endif
#if !defined(NDEBUG)
        // getExtensionMap() checks that the fill ghost width is at most the ghost width of the viscosity data.
        TBOX_ASSERT(mu_array.getBox().contains(point.mu_index));
#endif
        const double value = mu_array(point.mu_index, 0);
        if (!(value > 0.0))
        {
            TBOX_ERROR(
                "INSStaggeredDivergenceFreePhysBdryOp::Extension::evaluateDataPoints():\n"
                << "  the viscosity " << value << " at index " << point.mu_index << " of patch "
                << patch.getPatchNumber() << " of level " << patch.getPatchLevelNumber() << " is not positive\n"
                << "  register initial conditions for the viscosity if only reset functions set it at the new time\n");
        }
        return value;
    };
    for (const auto& batch : batches)
    {
        Box<NDIM> bdry_cell_box = batch.box;
        if (batch.location_index % 2 == 0)
        {
            bdry_cell_box.shift(batch.location_index / 2, -1);
        }
        const BoundaryBox<NDIM> bdry_box(bdry_cell_box, 1, batch.location_index);

        // setBcCoefs() requires all three arrays, though only g is used.
        Pointer<ArrayData<NDIM, double>> acoef_data = new ArrayData<NDIM, double>(batch.box, 1);
        Pointer<ArrayData<NDIM, double>> bcoef_data = new ArrayData<NDIM, double>(batch.box, 1);
        Pointer<ArrayData<NDIM, double>> gcoef_data = new ArrayData<NDIM, double>(batch.box, 1);
        {
            // Evaluate the coefficients at the faces of the component, with the geometry shifted by half a cell.
            std::array<double, NDIM> shift{};
            shift[batch.axis] = -0.5 * pgeom->getDx()[batch.axis];
            const IBTK::detail::ScopedShiftedPatchGeometry shifted_geometry(patch, shift);
            bc_coefs[batch.axis]->setBcCoefs(acoef_data, bcoef_data, gcoef_data, u_var, patch, bdry_box, fill_time);
        }
        for (const int p : batch.points)
        {
            const double g = (*gcoef_data)(points[p].index, 0);
            values[p] = points[p].divide_by_mu ? (g == 0.0 ? 0.0 : g / viscosity(points[p])) : g;
        }
    }
    return values;
} // evaluateDataPoints

void
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMap::apply(const std::array<double*, NDIM>& u,
                                                          const std::vector<double>& point_values) const
{
    std::vector<double> temporaries(num_temporaries, 0.0);
    const auto value = [&](const int value_id) -> double&
    {
        if (value_id >= 0)
        {
            return temporaries[value_id];
        }
        const Face& face = faces[-value_id - 1];
        return u[face.axis][face.offset];
    };
    for (const auto& assignment : assignments)
    {
        double sum = 0.0;
        for (std::size_t n = assignment.first_term; n < assignment.first_term + assignment.num_terms; ++n)
        {
            sum += terms[n].weight * value(terms[n].value_id);
        }
        for (std::size_t n = assignment.first_data_term; n < assignment.first_data_term + assignment.num_data_terms;
             ++n)
        {
            sum += data_terms[n].weight * point_values[data_terms[n].point];
        }
        value(assignment.target) = sum;
    }
    for (const int id : not_computable_faces)
    {
        u[faces[id].axis][faces[id].offset] = std::numeric_limits<double>::quiet_NaN();
    }
} // apply

void
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMap::applyTranspose(const std::array<double*, NDIM>& u) const
{
    std::vector<double> temporaries(num_temporaries, 0.0);
    const auto value = [&](const int value_id) -> double&
    {
        if (value_id >= 0)
        {
            return temporaries[value_id];
        }
        const Face& face = faces[-value_id - 1];
        return u[face.axis][face.offset];
    };
    for (auto it = assignments.rbegin(); it != assignments.rend(); ++it)
    {
        const double accumulated = value(it->target);
        value(it->target) = 0.0;
        for (std::size_t n = it->first_term; n < it->first_term + it->num_terms; ++n)
        {
            value(terms[n].value_id) += terms[n].weight * accumulated;
        }
    }
} // applyTranspose

void
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMap::zeroNotComputableFaces(const std::array<double*, NDIM>& u) const
{
    for (const int id : not_computable_faces)
    {
        u[faces[id].axis][faces[id].offset] = 0.0;
    }
} // zeroNotComputableFaces

void
INSStaggeredDivergenceFreePhysBdryOp::ExtensionMap::scaleTractionNormalFaces(const std::array<double*, NDIM>& u) const
{
    for (const Face& face : traction_normal_faces)
    {
        u[face.axis][face.offset] *= 2.0;
    }
} // scaleTractionNormalFaces

/////////////////////////////// PUBLIC ///////////////////////////////////////

INSStaggeredDivergenceFreePhysBdryOp::INSStaggeredDivergenceFreePhysBdryOp(
    const INSHierarchyIntegrator* const fluid_solver,
    const bool homogeneous_bc)
    : d_fluid_solver(fluid_solver)
{
    setPhysicalBcCoefs(fluid_solver->getRegisteredVelocityBoundaryConditions());
    setHomogeneousBc(homogeneous_bc);
    return;
} // INSStaggeredDivergenceFreePhysBdryOp

void
INSStaggeredDivergenceFreePhysBdryOp::initializeOperatorState(const int mu_interp_idx)
{
#if !defined(NDEBUG)
    TBOX_ASSERT(mu_interp_idx == invalid_index ||
                (mu_interp_idx >= 0 &&
                 VariableDatabase<NDIM>::getDatabase()->getPatchDescriptor()->getPatchDataFactory(mu_interp_idx)));
#endif
    d_mu_interp_idx = mu_interp_idx;
    d_is_initialized = true;
    return;
} // initializeOperatorState

void
INSStaggeredDivergenceFreePhysBdryOp::resetHierarchyConfiguration(const Pointer<PatchHierarchy<NDIM>> hierarchy)
{
    std::set<std::array<int, 3 * NDIM>> patch_keys;
    for (int ln = 0; ln <= hierarchy->getFinestLevelNumber(); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(ln);
        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            patch_keys.insert(get_patch_key(level->getRatio(), level->getPatch(p())->getBox()));
        }
    }
    for (auto it = d_extension_map_cache.begin(); it != d_extension_map_cache.end();)
    {
        std::array<int, 3 * NDIM> patch_key;
        std::copy_n(it->first.begin(), patch_key.size(), patch_key.begin());
        it = patch_keys.count(patch_key) ? std::next(it) : d_extension_map_cache.erase(it);
    }
    return;
} // resetHierarchyConfiguration

void
INSStaggeredDivergenceFreePhysBdryOp::setPhysicalBoundaryConditions(Patch<NDIM>& patch,
                                                                    const double fill_time,
                                                                    const IntVector<NDIM>& ghost_width_to_fill)
{
    if (ghost_width_to_fill == IntVector<NDIM>(0))
    {
        return;
    }
    const double mu = d_fluid_solver->getStokesSpecifications()->getMu();
    for (const auto& patch_data_idx : d_patch_data_indices)
    {
        const std::shared_ptr<const ExtensionMap> extension_map =
            getExtensionMap(patch, patch_data_idx, ghost_width_to_fill, fill_time);
        Pointer<SideData<NDIM, double>> u_data = patch.getPatchData(patch_data_idx);
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<Variable<NDIM>> u_var;
        var_db->mapIndexToVariable(patch_data_idx, u_var);
        const std::vector<double> point_values = extension_map->evaluateDataPoints(
            patch, u_var, d_bc_coefs, fill_time, mu, d_mu_interp_idx, d_homogeneous_bc);
        std::array<double*, NDIM> u;
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            u[axis] = u_data->getPointer(axis, 0);
        }
        extension_map->apply(u, point_values);
    }
    return;
} // setPhysicalBoundaryConditions

IntVector<NDIM>
INSStaggeredDivergenceFreePhysBdryOp::getRefineOpStencilWidth() const
{
    return REFINE_OP_STENCIL_WIDTH;
} // getRefineOpStencilWidth

void
INSStaggeredDivergenceFreePhysBdryOp::accumulateFromPhysicalBoundaryData(Patch<NDIM>& patch,
                                                                         const double fill_time,
                                                                         const IntVector<NDIM>& ghost_width_to_fill)
{
    if (ghost_width_to_fill == IntVector<NDIM>(0))
    {
        return;
    }
    for (const auto& patch_data_idx : d_patch_data_indices)
    {
        const std::shared_ptr<const ExtensionMap> extension_map =
            getExtensionMap(patch, patch_data_idx, ghost_width_to_fill, fill_time);
        Pointer<SideData<NDIM, double>> u_data = patch.getPatchData(patch_data_idx);
        std::array<double*, NDIM> u;
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            u[axis] = u_data->getPointer(axis, 0);
        }
        // The forward fill never defines these faces and interpolation never reads them, so zero is their exact
        // adjoint. Their values come from spreading into the outermost ghost layer.
        extension_map->zeroNotComputableFaces(u);
        extension_map->applyTranspose(u);
    }
    return;
} // accumulateFromPhysicalBoundaryData

void
INSStaggeredDivergenceFreePhysBdryOp::scaleSpreadDataAtPhysicalBoundaries(Patch<NDIM>& patch,
                                                                          const double fill_time,
                                                                          const IntVector<NDIM>& ghost_width_to_fill)
{
    for (const auto& patch_data_idx : d_patch_data_indices)
    {
        const std::shared_ptr<const ExtensionMap> extension_map =
            getExtensionMap(patch, patch_data_idx, ghost_width_to_fill, fill_time);
        Pointer<SideData<NDIM, double>> u_data = patch.getPatchData(patch_data_idx);
        std::array<double*, NDIM> u;
        for (unsigned int axis = 0; axis < NDIM; ++axis)
        {
            u[axis] = u_data->getPointer(axis, 0);
        }
        extension_map->scaleTractionNormalFaces(u);
    }
    return;
} // scaleSpreadDataAtPhysicalBoundaries

std::set<int>
INSStaggeredDivergenceFreePhysBdryOp::getOperatorCoefficientPatchDataIndices() const
{
    if (!d_is_initialized)
    {
        TBOX_ERROR("INSStaggeredDivergenceFreePhysBdryOp::getOperatorCoefficientPatchDataIndices():\n"
                   << "  the operator is not initialized\n"
                   << "  call initializeOperatorState() with the viscosity patch data index first\n");
    }
    return d_mu_interp_idx == invalid_index ? std::set<int>() : std::set<int>{ d_mu_interp_idx };
} // getOperatorCoefficientPatchDataIndices

/////////////////////////////// PRIVATE //////////////////////////////////////

std::shared_ptr<const INSStaggeredDivergenceFreePhysBdryOp::ExtensionMap>
INSStaggeredDivergenceFreePhysBdryOp::getExtensionMap(Patch<NDIM>& patch,
                                                      const int patch_data_idx,
                                                      const IntVector<NDIM>& ghost_width_to_fill,
                                                      const double fill_time)
{
    if (!d_is_initialized)
    {
        TBOX_ERROR("INSStaggeredDivergenceFreePhysBdryOp::getExtensionMap():\n"
                   << "  the operator is not initialized\n"
                   << "  call initializeOperatorState() with the viscosity patch data index first\n");
    }
    Pointer<SideData<NDIM, double>> u_data = patch.getPatchData(patch_data_idx);
    if (!u_data)
    {
        TBOX_ERROR("INSStaggeredDivergenceFreePhysBdryOp::getExtensionMap():\n"
                   << "  patch data index " << patch_data_idx
                   << " does not correspond to a side-centered double precision variable\n");
    }
    if (u_data->getDepth() != 1)
    {
        TBOX_ERROR("INSStaggeredDivergenceFreePhysBdryOp::getExtensionMap():\n"
                   << "  patch data index " << patch_data_idx << " has depth " << u_data->getDepth() << ", not 1\n");
    }
    const IntVector<NDIM> gcw_to_fill = IntVector<NDIM>::min(u_data->getGhostCellWidth(), ghost_width_to_fill);

    // With the domain and the boundary conditions, the refinement ratio, the patch box, and the ghost widths determine
    // an ExtensionMap, which the operator reuses on any hierarchy with this domain until resetHierarchyConfiguration()
    // discards it.
    Pointer<CartesianPatchGeometry<NDIM>> pgeom = patch.getPatchGeometry();
    std::array<int, 5 * NDIM> key;
    const std::array<int, 3 * NDIM> patch_key = get_patch_key(pgeom->getRatio(), patch.getBox());
    std::copy(patch_key.begin(), patch_key.end(), key.begin());
    for (unsigned int d = 0; d < NDIM; ++d)
    {
        key[3 * NDIM + d] = u_data->getGhostCellWidth()(d);
        key[4 * NDIM + d] = gcw_to_fill(d);
    }
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<Variable<NDIM>> u_var;
    var_db->mapIndexToVariable(patch_data_idx, u_var);
    // The extension map depends on the boundary conditions only through their types. Evaluate them once for each fill
    // time, and keep only the extension map of the latest types for each layout.
    CachedExtensionMap& cached = d_extension_map_cache[key];
    if (cached.extension_map && cached.fill_time == fill_time)
    {
        return cached.extension_map;
    }
    if (cached.extension_map)
    {
        const auto bc_types =
            ExtensionMapBuilder(*d_fluid_solver, d_bc_coefs, patch, u_var, *u_data, gcw_to_fill, fill_time)
                .evaluateBcTypes();
        if (cached.extension_map->bc_types == bc_types)
        {
            cached.fill_time = fill_time;
            return cached.extension_map;
        }
    }
    if (d_mu_interp_idx != invalid_index)
    {
        const IntVector<NDIM>& mu_gcw =
            var_db->getPatchDescriptor()->getPatchDataFactory(d_mu_interp_idx)->getGhostCellWidth();
        if (IntVector<NDIM>::min(gcw_to_fill, mu_gcw) != gcw_to_fill)
        {
            TBOX_ERROR("INSStaggeredDivergenceFreePhysBdryOp::getExtensionMap():\n"
                       << "  the fill ghost width " << gcw_to_fill << " exceeds the ghost width " << mu_gcw
                       << " of the viscosity patch data " << d_mu_interp_idx << "\n"
                       << "  give the viscosity patch data at least the fill ghost width\n");
        }
    }
    ExtensionMapBuilder builder(*d_fluid_solver, d_bc_coefs, patch, u_var, *u_data, gcw_to_fill, fill_time);
    cached.extension_map = builder.build();
    cached.fill_time = fill_time;
    return cached.extension_map;
} // getExtensionMap

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////
