// ---------------------------------------------------------------------
//
// Copyright (c) 2026 - 2026 by the IBAMR developers
// All rights reserved.
//
// This file is part of IBAMR.
//
// IBAMR is free software and is distributed under the 3-clause BSD
// license. The full text of the license can be found in the file
// COPYRIGHT at the top level directory of IBAMR.
//
// ---------------------------------------------------------------------

// Check that BinaryTree::buildParticipatingCommunicator() adds the root of the tree, process 0, to the new group once
// when the root is not the first process of the old communicator. Berger-Rigoutsos clustering only passes
// communicators whose first process is the root, so this test lists the processes in reverse order.

#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>

#include <BinaryTree.h>
#include <Box.h>
#include <BoxArray.h>
#include <Index.h>
#include <ProcessorMapping.h>

#include <fstream>
#include <vector>

#include <ibtk/app_namespaces.h>

int
main(int argc, char** argv)
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    const int rank = IBTK_MPI::getRank();
    const int nodes = IBTK_MPI::getNodes();
    std::ofstream output;
    if (rank == 0) output.open("output");

    // One box of one cell for each process, in a row along the x axis.
    BoxArray<NDIM> boxes(nodes);
    ProcessorMapping mapping(nodes);
    for (int k = 0; k < nodes; ++k)
    {
        hier::Index<NDIM> cell(0);
        cell(0) = k;
        boxes[k] = Box<NDIM>(cell, cell);
        mapping.setProcessorAssignment(k, k);
    }
    BinaryTree<NDIM> tree(mapping, boxes);

    // The old communicator lists the processes in reverse order, so the root is last.
    MPI_Comm old_comm;
    MPI_Comm_split(MPI_COMM_WORLD, 0, nodes - rank, &old_comm);

    // Each process's box meets no other process's box, so the new group for that box should contain that process and
    // the root, in the order of the old communicator.
    MPI_Group world_group;
    MPI_Comm_group(MPI_COMM_WORLD, &world_group);
    for (int k = 0; k < nodes; ++k)
    {
        MPI_Group new_group;
        MPI_Comm new_comm;
        tree.buildParticipatingCommunicator(boxes[k], old_comm, new_group, new_comm);

        int size = 0;
        MPI_Group_size(new_group, &size);
        std::vector<int> group_ranks(size), world_ranks(size);
        for (int i = 0; i < size; ++i) group_ranks[i] = i;
        MPI_Group_translate_ranks(new_group, size, group_ranks.data(), world_group, world_ranks.data());
        const int members = IBTK_MPI::sumReduction(new_comm != MPI_COMM_NULL ? 1 : 0);
        if (rank == 0)
        {
            output << "box of process " << k << ": processes in the new group:";
            for (const int world_rank : world_ranks) output << " " << world_rank;
            output << "; processes in the new communicator: " << members << "\n";
        }

        if (new_comm != MPI_COMM_NULL) MPI_Comm_free(&new_comm);
        MPI_Group_free(&new_group);
    }
    MPI_Group_free(&world_group);
    MPI_Comm_free(&old_comm);
}
