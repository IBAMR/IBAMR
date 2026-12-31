// ---------------------------------------------------------------------
//
// Copyright (c) 2019 - 2023 by the IBAMR developers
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

#ifndef included_IBTK_boxpartitioner
#define included_IBTK_boxpartitioner

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#ifdef IBTK_HAVE_LIBMESH

#include <ibtk/PartitioningBox.h>

IBTK_DISABLE_EXTRA_WARNINGS
#include <libmesh/mesh_base.h>
#include <libmesh/partitioner.h>
#include <libmesh/system.h>
IBTK_ENABLE_EXTRA_WARNINGS

#include <tbox/Pointer.h>

#include <PatchLevel.h>

#include <memory>
#include <string>

namespace libMesh
{
class MeshBase;
class System;
} // namespace libMesh
namespace SAMRAI
{
namespace hier
{
template <int DIM>
class PatchHierarchy;
} // namespace hier
} // namespace SAMRAI

/////////////////////////////// CLASS DEFINITION /////////////////////////////
namespace IBTK
{
/*!
 * @brief A libMesh partitioner that partitions a mesh based on
 * the patches of the finest level, or on PartitioningBox objects, owned by each
 * processor.
 *
 * This partitioner assumes that the whole structure is on the finest level of
 * the fluid mesh. The patches of that level partition the part of the domain
 * that contains the structure, so they also partition the libMesh Mesh object
 * across the MPI network. Put another way: this Partitioner uses Eulerian grid
 * data to partition the structural meshes.
 *
 * Each Elem (via its centroid) and Node must be in one of the patches or boxes.
 * Otherwise, the program stops with an error.
 */
class BoxPartitioner : public libMesh::Partitioner
{
public:
    /*!
     * Constructor. Uses the patches on the finest level of the hierarchy, and
     * IndexUtilities::getAssignedCellIndex() to find the patch of each point.
     * Points on a boundary of the domain, lower or upper, belong to the patch
     * inside the domain.
     */
    BoxPartitioner(const SAMRAI::hier::PatchHierarchy<NDIM>& hierarchy);

    /*!
     * Constructor. This is like the other constructor that takes a
     * PatchHierarchy object, but the positions of the nodes are the current
     * solution of @p position_system.
     */
    BoxPartitioner(const SAMRAI::hier::PatchHierarchy<NDIM>& hierarchy, const libMesh::System& position_system);

    /*!
     * Constructor from a PartitioningBoxes instance. A point on the upper bound
     * of a box is not in that box, even on the boundary of the domain.
     */
    BoxPartitioner(const PartitioningBoxes& partitioning_boxes);

    /*!
     * Constructor. This is like the other constructor that takes a
     * PartitioningBoxes object, but it permits the use of a background mesh
     * that is displaced by a vector finite element field. A point on the upper
     * bound of a box is not in that box, even on the boundary of the domain.
     *
     * @param partitioning_boxes the boxes comprising the partition.
     *
     * @param position_system the libMesh::System object whose current
     * solution is the position of the Mesh which will subsequently be
     * partitioned.
     */
    BoxPartitioner(const PartitioningBoxes& partitioning_boxes, const libMesh::System& position_system);

    /*!
     * \brief Enable or disable logging.
     */
    void setLoggingEnabled(bool enable_logging = true);

    /*!
     * \brief Determine whether logging is enabled or disabled.
     */
    bool getLoggingEnabled() const;

    /*!
     * Write the partitioning to a file in a simple point-based format: for
     * each patch several points are printed to the specified file in the
     * format
     *
     * x,y,z,r
     *
     * format.
     */
    void writePartitioning(const std::string& file_name) const;

    virtual std::unique_ptr<libMesh::Partitioner> clone() const override;

protected:
    /// The function used to actually do the partitioning.
    virtual void _do_partition(libMesh::MeshBase& mesh, const unsigned int n) override;

    /// Logging configuration.
    bool d_enable_logging = false;

    /// The PartitioningBoxes object used to establish whether or not an Elem
    /// (via its centroid) or Node is owned by the current processor, unless
    /// d_patch_level is set.
    PartitioningBoxes d_partitioning_boxes;

    /// The patch level used for the same purpose, or null if this object was
    /// created from a PartitioningBoxes object.
    SAMRAI::tbox::Pointer<SAMRAI::hier::PatchLevel<NDIM>> d_patch_level;

    /// Pointer, if relevant, to the libMesh mesh position system.
    const libMesh::System* const d_position_system = nullptr;
};
} // namespace IBTK
//////////////////////////////////////////////////////////////////////////////
#endif // #ifdef IBTK_HAVE_LIBMESH
#endif // #ifndef included_IBTK_boxpartitioner
