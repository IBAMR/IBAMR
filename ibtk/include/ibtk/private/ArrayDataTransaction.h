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

/////////////////////////////// INCLUDE GUARD ////////////////////////////////

#ifndef included_IBTK_ArrayDataTransaction
#define included_IBTK_ArrayDataTransaction

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <tbox/Pointer.h>
#include <tbox/Transaction.h>

#include <ArrayData.h>
#include <Box.h>
#include <IntVector.h>

#include <functional>
#include <iosfwd>

namespace SAMRAI
{
namespace tbox
{
class AbstractStream;
} // namespace tbox
} // namespace SAMRAI

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
namespace detail
{
/*!
 * \brief Class ArrayDataTransaction is a concrete implementation of the abstract base class SAMRAI::tbox::Transaction.
 * It copies the values of a box of double precision array data from one process to another: the destination array
 * gets the values of the source array at the box shifted by -src_shift. Functions return the arrays when the
 * transaction runs, so that the transaction can copy data whose patch data index changes.
 */
class ArrayDataTransaction : public SAMRAI::tbox::Transaction
{
public:
    using ArrayAccessor = std::function<SAMRAI::pdat::ArrayData<NDIM, double>&()>;

    /*!
     * \brief Constructor. Only the process src_proc calls src_array, and only the process dst_proc calls dst_array.
     */
    ArrayDataTransaction(int src_proc,
                         int dst_proc,
                         const SAMRAI::hier::Box<NDIM>& dst_box,
                         const SAMRAI::hier::IntVector<NDIM>& src_shift,
                         int depth,
                         ArrayAccessor src_array,
                         ArrayAccessor dst_array);

    /*!
     * Return a boolean indicating whether this transaction can estimate the
     * size of an incoming message.
     */
    bool canEstimateIncomingMessageSize() override;

    /*!
     * Return the amount of buffer space needed for the incoming message.
     */
    int computeIncomingMessageSize() override;

    /*!
     * Return the buffer space needed for the outgoing message.
     */
    int computeOutgoingMessageSize() override;

    /*!
     * Return the sending processor for the communications transaction.
     */
    int getSourceProcessor() override;

    /*!
     * Return the receiving processor for the communications transaction.
     */
    int getDestinationProcessor() override;

    /*!
     * Pack the transaction data into the message stream.
     */
    void packStream(SAMRAI::tbox::AbstractStream& stream) override;

    /*!
     * Unpack the transaction data from the message stream.
     */
    void unpackStream(SAMRAI::tbox::AbstractStream& stream) override;

    /*!
     * Perform the local data copy for the transaction.
     */
    void copyLocalData() override;

    /*!
     * Print out transaction information.
     */
    void printClassData(std::ostream& stream) const override;

private:
    ArrayDataTransaction() = delete;
    ArrayDataTransaction(const ArrayDataTransaction& from) = delete;
    ArrayDataTransaction& operator=(const ArrayDataTransaction& that) = delete;

    const int d_src_proc, d_dst_proc;
    const SAMRAI::hier::Box<NDIM> d_dst_box;
    const SAMRAI::hier::IntVector<NDIM> d_src_shift;
    const int d_depth;
    const ArrayAccessor d_src_array, d_dst_array;
};
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_ArrayDataTransaction
