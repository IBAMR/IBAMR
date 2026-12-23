// ---------------------------------------------------------------------
//
// Copyright (c) 2008 - 2026 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

/////////////////////////////// INCLUDE GUARD ////////////////////////////////

#ifndef included_IBAMR_INSStaggeredVelocityBcCoef
#define included_IBAMR_INSStaggeredVelocityBcCoef

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibamr/config.h>

#include <ibamr/StokesBcCoefStrategy.h>
#include <ibamr/ibamr_enums.h>

#include <tbox/Pointer.h>

#include <IntVector.h>

#include <vector>

namespace IBAMR
{
class INSStaggeredHierarchyIntegrator;
class StokesSpecifications;
} // namespace IBAMR
namespace SAMRAI
{
namespace hier
{
template <int DIM>
class BoundaryBox;
template <int DIM>
class Patch;
template <int DIM>
class Variable;
} // namespace hier
namespace pdat
{
template <int DIM, class TYPE>
class ArrayData;
} // namespace pdat
namespace solv
{
template <int DIM>
class RobinBcCoefStrategy;
} // namespace solv
} // namespace SAMRAI

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBAMR
{
/*!
 * \brief Class INSStaggeredVelocityBcCoef is a concrete StokesBcCoefStrategy
 * that is used to specify velocity boundary conditions for the staggered grid
 * incompressible Navier-Stokes solver.
 *
 * This class interprets pure Dirichlet boundary conditions on the velocity as
 * prescribed velocity boundary conditions, whereas pure Neumann boundary
 * conditions are interpreted as prescribed traction (stress) boundary
 * conditions.  These are translated into Dirichlet and generalized Neumann
 * boundary conditions, respectively, for the velocity.
 *
 * Dirichlet, true traction, and pseudo-traction boundary conditions are
 * all supported.
 *
 * The tangential velocity ghost values at the ends of the ghost box beside a
 * TRACTION boundary are NaN, because the condition requires normal velocities
 * outside the ghost box. The fluid solver must have initialized its patch
 * hierarchy before the coefficients are set.
 */
class INSStaggeredVelocityBcCoef : public StokesBcCoefStrategy
{
public:
    /*!
     * \brief Constructor.
     */
    INSStaggeredVelocityBcCoef(unsigned int comp_idx,
                               const INSStaggeredHierarchyIntegrator* fluid_solver,
                               const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs,
                               TractionBcType traction_bc_type,
                               bool homogeneous_bc = false);

    /*!
     * \brief Destructor.
     */
    ~INSStaggeredVelocityBcCoef() = default;

    /*!
     * \brief Set the SAMRAI::solv::RobinBcCoefStrategy objects used to specify
     * physical boundary conditions.
     *
     * \param bc_coefs  IBTK::Vector of boundary condition specification objects
     */
    void setPhysicalBcCoefs(const std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*>& bc_coefs);

    /*!
     * \brief Set the time at which the solution is to be evaluated.
     */
    void setSolutionTime(double solution_time);

    /*!
     * \brief Set the current time interval.
     */
    void setTimeInterval(double current_time, double new_time);

    /*!
     * \name StokesBcCoefStrategy interface.
     */
    //\{

    /*!
     * \brief Set the StokesSpecifications object used by this boundary condition
     * specification object.
     *
     * \param problem_coefs   Problem coefficients
     */
    void setStokesSpecifications(const StokesSpecifications* problem_coefs) override;

    /*!
     * \brief Set the target velocity data index to use when setting physical
     * boundary conditions and the time at which it is defined.
     */
    void setTargetVelocityPatchDataIndex(int u_target_data_idx) override;

    /*!
     * \brief Clear the target velocity data index used when setting physical
     * boundary conditions.
     */
    void clearTargetVelocityPatchDataIndex() override;

    /*!
     * \brief Set the target pressure data index to use when setting physical
     * boundary conditions and the time at which it is defined.
     */
    void setTargetPressurePatchDataIndex(int p_target_data_idx) override;

    /*!
     * \brief Clear the target pressure data index used when setting physical
     * boundary conditions.
     */
    void clearTargetPressurePatchDataIndex() override;

    //\}

    /*!
     * \name Extended SAMRAI::solv::RobinBcCoefStrategy interface.
     */
    //\{

    /*!
     * \brief Set the target data index.
     */
    void setTargetPatchDataIndex(int target_idx) override;

    /*!
     * \brief Clear the target data index.
     */
    void clearTargetPatchDataIndex() override;

    /*!
     * \brief Set whether the class is filling homogeneous or inhomogeneous
     * boundary conditions.
     */
    void setHomogeneousBc(bool homogeneous_bc) override;

    /*!
     * \brief Return whether the boundary data on the boundary box \a bdry_box of \a patch depend on the target patch
     * data: true if the boundary condition object of the component depends on it, or if the type of the traction
     * conditions is TRACTION, the component is tangential to the box, and a face of the box has TRACTION coefficients
     * at \a fill_time.
     */
    bool dependsOnTargetPatchData(const SAMRAI::hier::Patch<NDIM>& patch,
                                  const SAMRAI::hier::BoundaryBox<NDIM>& bdry_box,
                                  double fill_time) const override;

    /*!
     * \brief Return whether the fluid solver uses the ghost cell width of TRACTION conditions with b != 0
     * (INSHierarchyIntegrator::usesTractionGhostCellWidth()), on every boundary box. The normal stress term of such
     * conditions reads the normal velocity two cells beyond a patch face. The answer holds for the whole run, so the
     * fills of the velocity set two ghost layers of the temporary coarse patches on every side if it is true; the
     * other conditions have the same values with two layers as with one.
     */
    bool requiresTwoGhostLayers(const SAMRAI::hier::Patch<NDIM>& patch,
                                const SAMRAI::hier::BoundaryBox<NDIM>& bdry_box) const override;

    //\}

    /*!
     * \brief Return the TRACTION stencils; they are empty unless this object imposes TRACTION conditions on a
     * tangential component.
     *
     * \see StokesBcCoefStrategy::getTractionStencils
     */
    std::vector<std::vector<std::pair<SAMRAI::pdat::SideIndex<NDIM>, double>>>
    getTractionStencils(const SAMRAI::hier::Patch<NDIM>& patch,
                        const SAMRAI::hier::BoundaryBox<NDIM>& bdry_box,
                        const SAMRAI::hier::Box<NDIM>& bc_coef_box,
                        const SAMRAI::hier::Box<NDIM>& ghost_box,
                        double fill_time) const override;

    /*!
     * \name Implementation of SAMRAI::solv::RobinBcCoefStrategy interface.
     */
    //\{

    /*!
     * \brief Function to fill arrays of Robin boundary condition coefficients
     * at a patch boundary.
     *
     * \note In the original SAMRAI::solv::RobinBcCoefStrategy interface, it was
     * assumed that \f$ b = (1-a) \f$.  In the new interface, \f$a\f$ and
     * \f$b\f$ are independent.
     *
     * \see SAMRAI::solv::RobinBcCoefStrategy::setBcCoefs()
     *
     * \param acoef_data  Boundary coefficient data.
     *        The array will have been defined to include index range for
     *        corresponding to the boundary box \a bdry_box and appropriate for
     *        the alignment of the given variable.  If this is a null pointer,
     *        then the calling function is not interested in a, and you can
     *        disregard it.
     * \param bcoef_data  Boundary coefficient data.
     *        This array is exactly like \a acoef_data, except that it is to be
     *        filled with the b coefficient.
     * \param gcoef_data  Boundary coefficient data.
     *        This array is exactly like \a acoef_data, except that it is to be
     *        filled with the g coefficient.
     * \param variable    Variable to set the coefficients for.
     *        If implemented for multiple variables, this parameter can be used
     *        to determine which variable's coefficients are being sought.
     * \param patch       Patch requiring bc coefficients.
     * \param bdry_box    Boundary box showing where on the boundary the coefficient data is
     *needed.
     * \param fill_time   Solution time corresponding to filling, for use when coefficients are
     *time-dependent.
     */
    void setBcCoefs(SAMRAI::tbox::Pointer<SAMRAI::pdat::ArrayData<NDIM, double>>& acoef_data,
                    SAMRAI::tbox::Pointer<SAMRAI::pdat::ArrayData<NDIM, double>>& bcoef_data,
                    SAMRAI::tbox::Pointer<SAMRAI::pdat::ArrayData<NDIM, double>>& gcoef_data,
                    const SAMRAI::tbox::Pointer<SAMRAI::hier::Variable<NDIM>>& variable,
                    const SAMRAI::hier::Patch<NDIM>& patch,
                    const SAMRAI::hier::BoundaryBox<NDIM>& bdry_box,
                    double fill_time = 0.0) const override;

    /*
     * \brief Return how many cells past the edge or corner of the patch the
     * object can fill.
     *
     * The "extension" used here is the number of cells that a boundary box
     * extends past the patch in the direction parallel to the boundary.
     *
     * Note that the inability to fill the sufficient number of cells past the
     * edge or corner of the patch may preclude the child class from being used
     * in data refinement operations that require the extra data, such as linear
     * refinement.
     *
     * The boundary box that setBcCoefs() is required to fill should not extend
     * past the limits returned by this function.
     */
    SAMRAI::hier::IntVector<NDIM> numberOfExtensionsFillable() const override;

    //\}

protected:
private:
    /*!
     * \brief Default constructor.
     *
     * \note This constructor is not implemented and should not be used.
     */
    INSStaggeredVelocityBcCoef() = delete;

    /*!
     * \brief Copy constructor.
     *
     * \note This constructor is not implemented and should not be used.
     *
     * \param from The value to copy to this object.
     */
    INSStaggeredVelocityBcCoef(const INSStaggeredVelocityBcCoef& from) = delete;

    /*!
     * \brief Assignment operator.
     *
     * \note This operator is not implemented and should not be used.
     *
     * \param that The value to assign to this object.
     *
     * \return A reference to this object.
     */
    INSStaggeredVelocityBcCoef& operator=(const INSStaggeredVelocityBcCoef& that) = delete;

    /*
     * Component of the velocity which this boundary condition specification is
     * to operate on.
     */
    const unsigned int d_comp_idx;

    /*
     * The fluid solver.
     */
    const INSStaggeredHierarchyIntegrator* d_fluid_solver;

    /*
     * The boundary condition specification objects for the velocity.
     */
    std::vector<SAMRAI::solv::RobinBcCoefStrategy<NDIM>*> d_bc_coefs;
};
} // namespace IBAMR

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBAMR_INSStaggeredVelocityBcCoef
