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

// Check that tbox::MessageStream accepts zero-length pack() and unpack() calls at
// the end of a full stream, and getBufferStart() on an empty stream.

#include <tbox/MessageStream.h>

#include <cstring>
#include <fstream>

#include <ibtk/app_namespaces.h>

int
main()
{
    std::ofstream output("output");

    const double values[2] = { 1.0, 2.0 };
    tbox::MessageStream full(sizeof(values), tbox::MessageStream::Write);
    full.pack(values, 2);
    full.pack(values, 0);
    output << "bytes in a full stream after packing no values: " << full.getCurrentSize() << '\n';

    tbox::MessageStream incoming(sizeof(values), tbox::MessageStream::Read);
    std::memcpy(incoming.getBufferStart(), values, sizeof(values));
    double received[2] = { 0.0, 0.0 };
    incoming.unpack(received, 2);
    incoming.unpack(received, 0);
    output << "values unpacked from a full stream: " << received[0] << ' ' << received[1] << '\n';

    tbox::MessageStream empty(0, tbox::MessageStream::Write);
    const bool no_buffer = empty.getBufferStart() == nullptr;
    output << "buffer of an empty stream is a null pointer: " << (no_buffer ? "yes" : "no") << '\n';
}
