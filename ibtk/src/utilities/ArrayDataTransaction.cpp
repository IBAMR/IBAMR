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

#include <ibtk/private/ArrayDataTransaction.h>

#include <tbox/AbstractStream.h>
#include <tbox/Utilities.h>

#include <ostream>
#include <utility>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
namespace detail
{
/////////////////////////////// PUBLIC ///////////////////////////////////////

ArrayDataTransaction::ArrayDataTransaction(const int src_proc,
                                           const int dst_proc,
                                           const Box<NDIM>& dst_box,
                                           const IntVector<NDIM>& src_shift,
                                           const int depth,
                                           ArrayAccessor src_array,
                                           ArrayAccessor dst_array)
    : d_src_proc(src_proc),
      d_dst_proc(dst_proc),
      d_dst_box(dst_box),
      d_src_shift(src_shift),
      d_depth(depth),
      d_src_array(std::move(src_array)),
      d_dst_array(std::move(dst_array))
{
    // intentionally blank
} // ArrayDataTransaction

bool
ArrayDataTransaction::canEstimateIncomingMessageSize()
{
    return true;
} // canEstimateIncomingMessageSize

int
ArrayDataTransaction::computeIncomingMessageSize()
{
    return AbstractStream::sizeofDouble(d_dst_box.size() * d_depth);
} // computeIncomingMessageSize

int
ArrayDataTransaction::computeOutgoingMessageSize()
{
    return AbstractStream::sizeofDouble(d_dst_box.size() * d_depth);
} // computeOutgoingMessageSize

int
ArrayDataTransaction::getSourceProcessor()
{
    return d_src_proc;
} // getSourceProcessor

int
ArrayDataTransaction::getDestinationProcessor()
{
    return d_dst_proc;
} // getDestinationProcessor

void
ArrayDataTransaction::packStream(AbstractStream& stream)
{
    d_src_array().packStream(stream, d_dst_box, d_src_shift);
} // packStream

void
ArrayDataTransaction::unpackStream(AbstractStream& stream)
{
    d_dst_array().unpackStream(stream, d_dst_box, d_src_shift);
} // unpackStream

void
ArrayDataTransaction::copyLocalData()
{
    d_dst_array().copy(d_src_array(), d_dst_box, d_src_shift);
} // copyLocalData

void
ArrayDataTransaction::printClassData(std::ostream& stream) const
{
    stream << "ArrayDataTransaction: " << d_src_proc << " -> " << d_dst_proc << ", box " << d_dst_box << ", shift "
           << d_src_shift << ", depth " << d_depth << "\n";
} // printClassData

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
