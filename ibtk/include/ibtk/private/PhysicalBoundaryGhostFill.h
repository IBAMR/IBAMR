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

#ifndef included_IBTK_private_PhysicalBoundaryGhostFill
#define included_IBTK_private_PhysicalBoundaryGhostFill

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/PhysicalBoundaryScheme.h>

#include <tbox/Array.h>

#include <BoundaryBox.h>
#include <Box.h>
#include <IntVector.h>
#include <Patch.h>
#include <RefinePatchStrategy.h>
#include <RobinBcCoefStrategy.h>

#include <memory>
#include <set>
#include <string>
#include <vector>

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief The centerings of the patch data to which a PhysicalBoundaryGhostFill that uses coefficients applies.
 */
enum class CoefficientDataCentering
{
    CELL,
    SIDE,
    CELL_OR_SIDE
};

/*!
 * \brief Class PhysicalBoundaryGhostFill fills the ghost values of a patch at physical boundaries with a
 * PhysicalBoundaryScheme.
 *
 * The class walks the boundary boxes of the patch in order of increasing codimension and calls the scheme for each
 * boundary fill box. For a scheme that uses boundary condition coefficients, the class evaluates the coefficients
 * before each call, with the target patch data index and the homogeneous flag set on an ExtendedRobinBcCoefStrategy,
 * and with the patch geometry shifted to the faces of the tangential components of side-centered data. The class also
 * stops with an error if a patch is too narrow for the scheme to read the layers that it needs, with the widths that
 * the scheme declares.
 *
 * The class fills cell-centered and side-centered data with a scheme that uses coefficients, and data of any centering
 * that the scheme supports with a scheme that does not use them. Cell-centered data has one coefficient object for each
 * depth, and side-centered data has NDIM, one for each axis, for each depth. The centering argument of the constructor
 * restricts the data to one of the two centerings, and the class stops with an error for data of the other. The class
 * is the RefinePatchStrategy of schedules that fill the data, and each call on a patch fills all the patch data
 * indices. The class stores the coefficient objects but does not own them.
 *
 * The error messages name the object that owns the component, which is the \a object_name of the constructor.
 */
class PhysicalBoundaryGhostFill : public SAMRAI::xfer::RefinePatchStrategy<NDIM>
{
public:
    /*!
     * \brief Constructor. The component fills no patch data until the patch data indices are set. The centering
     * restricts the patch data that a scheme that uses coefficients fills.
     */
    PhysicalBoundaryGhostFill(std::string object_name,
                              PhysicalBoundaryScheme scheme,
                              CoefficientDataCentering centering = CoefficientDataCentering::CELL_OR_SIDE);

    /*!
     * \brief Destructor.
     */
    ~PhysicalBoundaryGhostFill() = default;

    /*!
     * \brief Set the scheme.
     */
    void setScheme(PhysicalBoundaryScheme scheme);

    /*!
     * \brief Set the patch data index that the component fills.
     */
    void setPatchDataIndex(int patch_data_index);

    /*!
     * \brief Set the patch data indices that the component fills.
     */
    void setPatchDataIndices(const std::set<int>& patch_data_indices);

    /*!
     * \brief Set the boundary condition coefficient objects. None of them can be nullptr.
     */
    void setPhysicalBcCoefs(const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs);

    /*!
     * \brief Set whether the homogeneous form of the boundary conditions is used. By default, it is not.
     */
    void setHomogeneousBc(bool homogeneous_bc);

    /*!
     * \brief Set the patch data indices, the boundary condition coefficient objects, and the homogeneous flag.
     */
    void setState(const std::set<int>& patch_data_indices,
                  const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                  bool homogeneous_bc);

    /*!
     * \name Implementation of SAMRAI::xfer::RefinePatchStrategy interface.
     */
    //\{

    void setPhysicalBoundaryConditions(SAMRAI::hier::Patch<NDIM>& patch,
                                       double fill_time,
                                       const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill) override;

    SAMRAI::hier::IntVector<NDIM> getRefineOpStencilWidth() const override;

    void preprocessRefine(SAMRAI::hier::Patch<NDIM>& fine,
                          const SAMRAI::hier::Patch<NDIM>& coarse,
                          const SAMRAI::hier::Box<NDIM>& fine_box,
                          const SAMRAI::hier::IntVector<NDIM>& ratio) override;

    void postprocessRefine(SAMRAI::hier::Patch<NDIM>& fine,
                           const SAMRAI::hier::Patch<NDIM>& coarse,
                           const SAMRAI::hier::Box<NDIM>& fine_box,
                           const SAMRAI::hier::IntVector<NDIM>& ratio) override;

    //\}

    /*!
     * \brief Accumulate the ghost values into the interior values with the transpose of the scheme. The scheme must
     * provide the transpose.
     */
    void accumulateFromPhysicalBoundaryData(SAMRAI::hier::Patch<NDIM>& patch,
                                            double fill_time,
                                            const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill);

private:
    PhysicalBoundaryGhostFill(const PhysicalBoundaryGhostFill& from) = delete;
    PhysicalBoundaryGhostFill& operator=(const PhysicalBoundaryGhostFill& that) = delete;

    void checkPatchData(const char* function_name, const SAMRAI::hier::Patch<NDIM>& patch) const;

    void fillUsingCoefficients(SAMRAI::hier::Patch<NDIM>& patch,
                               double fill_time,
                               const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill,
                               bool transpose);

    void fillWithoutCoefficients(SAMRAI::hier::Patch<NDIM>& patch,
                                 const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill);

    void fillCodim1Normal(int patch_data_idx,
                          const SAMRAI::tbox::Array<SAMRAI::hier::BoundaryBox<NDIM>>& physical_codim1_boxes,
                          double fill_time,
                          const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill,
                          SAMRAI::hier::Patch<NDIM>& patch,
                          bool transpose);

    void fillCodim1Transverse(int patch_data_idx,
                              const SAMRAI::tbox::Array<SAMRAI::hier::BoundaryBox<NDIM>>& physical_codim1_boxes,
                              double fill_time,
                              const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill,
                              SAMRAI::hier::Patch<NDIM>& patch,
                              bool transpose);

    void fillCodim2Or3(int patch_data_idx,
                       const SAMRAI::tbox::Array<SAMRAI::hier::BoundaryBox<NDIM>>& physical_boxes,
                       int codim,
                       const SAMRAI::hier::IntVector<NDIM>& ghost_width_to_fill,
                       SAMRAI::hier::Patch<NDIM>& patch,
                       bool transpose);

    std::string d_object_name;
    PhysicalBoundaryScheme d_scheme;
    CoefficientDataCentering d_centering;
    std::set<int> d_patch_data_indices;
    std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*> d_bc_coefs;
    bool d_homogeneous_bc = false;
};

/*!
 * \brief Return a component named \a object_name that fills data of the given centering with the Robin scheme of
 * interpolation type \a type, which is \p "LINEAR" or \p "QUADRATIC".
 */
std::unique_ptr<PhysicalBoundaryGhostFill>
make_robin_ghost_fill(std::string object_name, const std::string& type, CoefficientDataCentering centering);
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_PhysicalBoundaryGhostFill
