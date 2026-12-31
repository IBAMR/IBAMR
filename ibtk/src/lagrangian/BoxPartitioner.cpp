// ---------------------------------------------------------------------
//
// Copyright (c) 2019 - 2026 by the IBAMR developers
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
#include <ibtk/BoxPartitioner.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/IndexUtilities.h>
#include <ibtk/PartitioningBox.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/PIO.h>
#include <tbox/Utilities.h>

#include <libmesh/elem.h>
#include <libmesh/id_types.h>
#include <libmesh/libmesh_config.h>
#include <libmesh/mesh_base.h>
#include <libmesh/node.h>
#include <libmesh/numeric_vector.h>
#include <libmesh/partitioner.h>
#include <libmesh/point.h>
#include <libmesh/system.h>
#include <libmesh/type_vector.h>
#include <libmesh/variant_filter_iterator.h>

#include <CartesianGridGeometry.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <mpi.h>

#include <algorithm>
#include <cstdio>
#include <sstream>

#include <ibtk/namespaces.h> // IWYU pragma: keep

/////////////////////////////// NAMESPACE ////////////////////////////////////

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////

/////////////////////////////// PUBLIC ///////////////////////////////////////

BoxPartitioner::BoxPartitioner(const PatchHierarchy<NDIM>& hierarchy)
    : d_partitioning_boxes(hierarchy), d_patch_level(hierarchy.getPatchLevel(hierarchy.getFinestLevelNumber()))
{
} // BoxPartitioner

BoxPartitioner::BoxPartitioner(const PatchHierarchy<NDIM>& hierarchy, const System& position_system)
    : d_partitioning_boxes(hierarchy),
      d_patch_level(hierarchy.getPatchLevel(hierarchy.getFinestLevelNumber())),
      d_position_system(&position_system)
{
} // BoxPartitioner

BoxPartitioner::BoxPartitioner(const PartitioningBoxes& bounding_boxes) : d_partitioning_boxes(bounding_boxes)
{
} // BoxPartitioner

BoxPartitioner::BoxPartitioner(const PartitioningBoxes& bounding_boxes, const System& position_system)
    : d_partitioning_boxes(bounding_boxes), d_position_system(&position_system)
{
} // BoxPartitioner

std::unique_ptr<Partitioner>
BoxPartitioner::clone() const
{
    return std::make_unique<BoxPartitioner>(*this);
} // clone

void
BoxPartitioner::setLoggingEnabled(bool enable_logging)
{
    d_enable_logging = enable_logging;
    return;
} // setLoggingEnabled

bool
BoxPartitioner::getLoggingEnabled() const
{
    return d_enable_logging;
} // getLoggingEnabled

void
BoxPartitioner::writePartitioning(const std::string& file_name) const
{
    std::stringstream current_processor_output;

    const int current_rank = IBTK_MPI::getRank();
    for (const PartitioningBox& box : d_partitioning_boxes)
    {
        const Point bottom = box.bottom();
        const Point top = box.top();

        // This reference value is chosen so that the plots look good when the
        // domain is a square or cube with edge length 1
        const double ref_dx = 0.0025;
        const double dx = top[0] - bottom[0];
        const double dy = top[1] - bottom[1];
        const double dz = NDIM == 3 ? top[NDIM - 1] - bottom[NDIM - 1] : 0.0;

        const unsigned int n_x_points = dx / ref_dx;
        const unsigned int n_y_points = dy / ref_dx;
        const unsigned int n_z_points = NDIM == 3 ? dz / ref_dx : 1;
        for (unsigned int i = 0; i < n_x_points; ++i)
        {
            for (unsigned int j = 0; j < n_y_points; ++j)
            {
                for (unsigned int k = 0; k < n_z_points; ++k)
                {
                    const double z = NDIM == 3 ? bottom[NDIM - 1] + k / double(n_z_points) * dz : 0.0;
                    current_processor_output << bottom[0] + i / double(n_x_points) * dx << ','
                                             << bottom[1] + j / double(n_y_points) * dy << ',' << z << ','
                                             << current_rank << '\n';
                }
            }
        }
    }

    // clear the file before we append to it
    if (current_rank == 0)
    {
        std::remove(file_name.c_str());
    }
    const int n_processes = IBTK_MPI::getNodes();
    for (int rank = 0; rank < n_processes; ++rank)
    {
        if (rank == current_rank)
        {
            std::ofstream out(file_name, std::ios_base::app);
            if (rank == 0)
            {
                out << "x,y,z,r\n";
            }
            out << current_processor_output.rdbuf();
        }
        IBTK_MPI::barrier();
    }
} // writePartitioning

/////////////////////////////// PROTECTED ////////////////////////////////////

void
BoxPartitioner::_do_partition(MeshBase& mesh, const unsigned int n)
{
    // We assume every cell is on every processor: this function is only in
    // libMesh 1.2.0 and newer
#if 1 < LIBMESH_MINOR_VERSION
    TBOX_ASSERT(mesh.is_replicated());
#endif
    // only implemented when we use SAMRAI's partitioning
    TBOX_ASSERT(n == static_cast<unsigned int>(IBTK_MPI::getNodes()));

    // convert the libMesh type to an MPI type
    MPI_Datatype pid_integral_type = 0;
    switch (sizeof(processor_id_type))
    {
    case 1:
        pid_integral_type = MPI_UNSIGNED_CHAR;
        break;
    case 2:
        pid_integral_type = MPI_UNSIGNED_SHORT;
        break;
    case 4:
        pid_integral_type = MPI_UNSIGNED;
        break;
    case 8:
        pid_integral_type = MPI_UNSIGNED_LONG;
        break;
    }

    const int current_rank = IBTK_MPI::getRank();
    auto to_ibtk_point = [](const libMesh::Point& p) -> IBTK::Point
    {
        IBTK::Point point;
        for (unsigned int d = 0; d < NDIM; ++d) point[d] = p(d);
        return point;
    };
    auto is_local = [&](const libMesh::Point& p) -> bool
    {
        const IBTK::Point X = to_ibtk_point(p);
        if (!d_patch_level) return d_partitioning_boxes.contains(X);
        const Pointer<CartesianGridGeometry<NDIM>> grid_geom = d_patch_level->getGridGeometry();
        const hier::Index<NDIM> i = IndexUtilities::getAssignedCellIndex(X, grid_geom, d_patch_level->getRatio());
        for (PatchLevel<NDIM>::Iterator patch_it(d_patch_level); patch_it; patch_it++)
        {
            if (d_patch_level->getPatch(patch_it())->getBox().contains(i)) return true;
        }
        return false;
    };

    // TODO this partitioning algorithm is not scalable since every processor
    // looks at every cell. This will ultimately be replaced by an approach
    // driven by SAMRAI, where SAMRAI propagates nodes and cells in a
    // particle-like fashion.
    //
    // Step 0: determine the current location of the Mesh nodes.
    const bool use_position_vector = d_position_system != nullptr;
    const unsigned int position_system_n = use_position_vector ? d_position_system->number() : 0;
    std::vector<double> position;
    if (use_position_vector)
    {
        TBOX_ASSERT(&d_position_system->get_mesh() == &mesh);
        NumericVector<double>* position_solution = d_position_system->solution.get();
        position.resize(position_solution->size());
        position_solution->localize(position);
    }
    std::vector<libMesh::Point> node_positions(mesh.parallel_n_nodes());
    std::size_t node_n = 0;
    const auto node_end = mesh.nodes_end();
    for (auto node_it = mesh.nodes_begin(); node_it != node_end; ++node_it)
    {
        const Node* const node = *node_it;
        TBOX_ASSERT(node->id() == node_n);
        libMesh::Point node_position;
        if (use_position_vector)
        {
            if (node->n_vars(position_system_n))
            {
                TBOX_ASSERT(node->n_vars(position_system_n) == NDIM);
                for (unsigned int d = 0; d < NDIM; ++d)
                {
                    node_position(d) = position[node->dof_number(position_system_n, d, 0)];
                }
            }
        }
        else
        {
            node_position = *node;
        }
        node_positions[node_n] = node_position;
        ++node_n;
    }
    TBOX_ASSERT(node_n == node_positions.size());

    // Step 1: determine which elements belong to which processor and
    // communicate the partitioning information across the network.
    //
    // We offset the processor ids by 1 so that we can check, by summation,
    // that each Elem and Node is given exactly one processor id.
    std::vector<processor_id_type> elem_ids(mesh.parallel_n_elem());
    std::vector<libMesh::Point> centroids;
    std::vector<dof_id_type> local_elem_ids;
    std::size_t elem_n = 0;
    const auto end_elem = mesh.active_elements_end();
    for (auto elem = mesh.active_elements_begin(); elem != end_elem; ++elem)
    {
        libMesh::Point centroid;
        const unsigned int n_nodes = (*elem)->n_nodes();
        for (unsigned int node_n = 0; node_n < n_nodes; ++node_n)
        {
            centroid += node_positions[(*elem)->node_id(node_n)];
        }
        centroid *= 1.0 / n_nodes;

        centroids.push_back(centroid);
        if (is_local(centroid))
        {
            local_elem_ids.push_back(elem_n);
            TBOX_ASSERT(elem_n < elem_ids.size());
            elem_ids[elem_n] = current_rank + 1;
        }
        ++elem_n;
    }

    std::vector<processor_id_type> node_ids(mesh.parallel_n_nodes());
    std::vector<dof_id_type> local_node_ids;
    std::size_t n_local_nodes = 0;
    node_n = 0;
    const auto end_node = mesh.active_nodes_end();
    for (auto node = mesh.active_nodes_begin(); node != end_node; ++node)
    {
        if (is_local(node_positions[node_n]))
        {
            local_node_ids.push_back(node_n);
            TBOX_ASSERT(node_n < node_ids.size());
            node_ids[node_n] = current_rank + 1;
            ++n_local_nodes;
        }
        ++node_n;
    }

    // step 1.5: log the current state of affairs:
    if (d_enable_logging)
    {
        const int n_processes = IBTK_MPI::getNodes();
        std::vector<unsigned long> nodes_on_processors(n_processes);
        nodes_on_processors[current_rank] = n_local_nodes;
        const int ierr = MPI_Allreduce(MPI_IN_PLACE,
                                       nodes_on_processors.data(),
                                       nodes_on_processors.size(),
                                       MPI_UNSIGNED_LONG,
                                       MPI_SUM,
                                       IBTK_MPI::getCommunicator());
        TBOX_ASSERT(ierr == 0);
        if (current_rank == 0)
        {
            for (int rank = 0; rank < n_processes; ++rank)
            {
                plog << "nodes on processor " << rank << " = " << nodes_on_processors[rank] << '\n';
            }
        }
    }

    // step 2: communicate the partitioning across all processors:
    std::vector<processor_id_type> ids(elem_ids);
    ids.insert(ids.end(), node_ids.begin(), node_ids.end());
    const int ierr =
        MPI_Allreduce(MPI_IN_PLACE, ids.data(), ids.size(), pid_integral_type, MPI_SUM, IBTK_MPI::getCommunicator());
    TBOX_ASSERT(ierr == 0);
    std::copy(ids.begin(), ids.begin() + elem_ids.size(), elem_ids.begin());
    std::copy(ids.begin() + elem_ids.size(), ids.end(), node_ids.begin());

    // step 3: verify that we partitioned each elem and node exactly once:
    for (const dof_id_type id : local_elem_ids)
    {
        TBOX_ASSERT(id < elem_ids.size());
        TBOX_ASSERT(elem_ids[id] == dof_id_type(current_rank + 1));
    }
    for (const dof_id_type id : local_node_ids)
    {
        TBOX_ASSERT(id < node_ids.size());
        TBOX_ASSERT(node_ids[id] == dof_id_type(current_rank + 1));
    }

    // All processors have the same ids now, so all of them stop here if a point has no processor.
    auto unassigned_error = [&](const std::string& name, const dof_id_type id, const libMesh::Point& p)
    {
        std::ostringstream position;
        for (unsigned int d = 0; d < NDIM; ++d) position << (d == 0 ? "" : ", ") << p(d);
        TBOX_ERROR("BoxPartitioner::_do_partition():\n"
                   << "  " << name << " " << id << " at (" << position.str() << ") is in no "
                   << (d_patch_level ? "patch of the finest level" : "partitioning box") << ".\n"
                   << "  The whole structure must be inside the domain and on the finest level.\n"
                   << "  If parts of it are on coarser levels, set\n"
                   << "  libmesh_partitioner_type = \"LIBMESH_DEFAULT\" in the input of IBFEMethod.\n");
    };

    // Step 4: label all elements and nodes with the correct processor id.
    elem_n = 0;
    for (auto elem = mesh.active_elements_begin(); elem != end_elem; ++elem)
    {
        TBOX_ASSERT(elem_n < elem_ids.size());
        if (elem_ids[elem_n] == 0) unassigned_error("element", (*elem)->id(), centroids[elem_n]);
        (*elem)->processor_id() = elem_ids[elem_n] - 1;
        ++elem_n;
    }

    node_n = 0;
    for (auto node = mesh.active_nodes_begin(); node != end_node; ++node)
    {
        TBOX_ASSERT(node_n < node_ids.size());
        if (node_ids[node_n] == 0) unassigned_error("node", (*node)->id(), node_positions[node_n]);
        (*node)->processor_id() = node_ids[node_n] - 1;
        ++node_n;
    }
} // _do_partition

/////////////////////////////// PRIVATE //////////////////////////////////////

/////////////////////////////// NAMESPACE ////////////////////////////////////

} // namespace IBTK

/////////////////////////////////////////////////////////////////////////////
