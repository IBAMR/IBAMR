// ---------------------------------------------------------------------
//
// Copyright (c) 2011 - 2026 by the IBAMR developers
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

#ifndef included_IBTK_CartSideDoubleLinearRefine
#define included_IBTK_CartSideDoubleLinearRefine

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <tbox/Pointer.h>

#include <Box.h>
#include <IntVector.h>
#include <RefineOperator.h>

#include <string>

namespace SAMRAI
{
namespace hier
{
template <int DIM>
class Patch;
template <int DIM>
class Variable;
} // namespace hier
} // namespace SAMRAI

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
/*!
 * \brief Class CartSideDoubleLinearRefine is a concrete
 * SAMRAI::xfer::RefineOperator object that prolongs side-centered double
 * precision patch data via linear interpolation in the normal direction and
 * linear interpolation between the nearest coarse side values in each
 * tangential direction.
 *
 * The interpolation weights are nonnegative and independent of the data, so the
 * operator is linear in the data, does not create new extrema, and is second
 * order accurate. It does not preserve the divergence of the coarse data; use
 * CartSideDoubleRT0Refine for that.
 *
 * findRefineOperator() accepts only side variables that have an array for
 * every axis. refine() stops with an error if the ghost cell widths of the fine
 * or the coarse data differ between axes.
 *
 * Call addSpatialRefineOperator() on the grid geometry to register this
 * operator before looking it up.
 */
class CartSideDoubleLinearRefine : public SAMRAI::xfer::RefineOperator<NDIM>
{
public:
    /*!
     * \brief Default constructor.
     */
    CartSideDoubleLinearRefine() = default;

    /*!
     * \brief Destructor.
     */
    ~CartSideDoubleLinearRefine() = default;

    /*!
     * \name Implementation of SAMRAI::xfer::RefineOperator interface.
     */
    //\{

    /*!
     * Return true if the refining operation matches the variable and name
     * string identifier request; false, otherwise.
     */
    bool findRefineOperator(const SAMRAI::tbox::Pointer<SAMRAI::hier::Variable<NDIM>>& var,
                            const std::string& op_name) const override;

    /*!
     * Return name string identifier of the refining operation.
     */
    const std::string& getOperatorName() const override;

    /*!
     * Return the priority of this operator relative to other refining
     * operators.  The SAMRAI transfer routines guarantee that refining
     * operations with lower priority are performed before those with higher
     * priority.
     */
    int getOperatorPriority() const override;

    /*!
     * Return the stencil width associated with the refining operator.  The
     * SAMRAI transfer routines guarantee that the source patch contains
     * sufficient ghost cell data surrounding the interior to satisfy the
     * stencil width requirements for each refining operator.
     */
    SAMRAI::hier::IntVector<NDIM> getStencilWidth() const override;

    /*!
     * Refine the source component on the coarse patch to the destination
     * component on the fine patch, on every side of \a fine_box. The ghost
     * box of the destination data contains \a fine_box, and the coarse patch
     * contains enough ghost data for the stencil width.
     */
    void refine(SAMRAI::hier::Patch<NDIM>& fine,
                const SAMRAI::hier::Patch<NDIM>& coarse,
                int dst_component,
                int src_component,
                const SAMRAI::hier::Box<NDIM>& fine_box,
                const SAMRAI::hier::IntVector<NDIM>& ratio) const override;

    //\}

protected:
private:
    /*!
     * \brief Copy constructor.
     *
     * \note This constructor is not implemented and should not be used.
     *
     * \param from The value to copy to this object.
     */
    CartSideDoubleLinearRefine(const CartSideDoubleLinearRefine& from) = delete;

    /*!
     * \brief Assignment operator.
     *
     * \note This operator is not implemented and should not be used.
     *
     * \param that The value to assign to this object.
     *
     * \return A reference to this object.
     */
    CartSideDoubleLinearRefine& operator=(const CartSideDoubleLinearRefine& that) = delete;

    /*!
     * The operator name.
     */
    static const std::string s_op_name;
};
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_CartSideDoubleLinearRefine
