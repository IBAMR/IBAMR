// ---------------------------------------------------------------------
//
// Copyright (c) 2023 - 2026 by the IBAMR developers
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

#ifndef included_IBTK_MarkerPatchHierarchy
#define included_IBTK_MarkerPatchHierarchy

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/ibtk_utilities.h>

#include <tbox/Database.h>

#include <Box.h>
#include <CartesianGridGeometry.h>
#include <PatchHierarchy.h>

#include <deque>
#include <iosfwd>
#include <string>
#include <vector>

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
class MarkerPatchHierarchy;

/*!
 * Structure containing all relevant data to store markers on a Patch.
 */
class MarkerPatch
{
public:
    /*!
     * Constructor.
     *
     * @param[in] patch_box Box, defined over the patch's level's index space,
     *            for the present Patch.
     * @param[in] nonoverlapping_patch_boxes The subset of @p patch_box which is
     *            uniquely indexed by this Patch.
     * @param[in] grid_geom The grid geometry.
     * @param[in] ratio The ratio of the Path's level to the coarsest level.
     */
    MarkerPatch(const SAMRAI::hier::Box<NDIM>& patch_box,
                const std::vector<SAMRAI::hier::Box<NDIM>>& nonoverlapping_patch_boxes,
                const SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianGridGeometry<NDIM>>& grid_geom,
                const SAMRAI::hier::IntVector<NDIM>& ratio);

    /**
     * Add a marker point.
     */
    void insert(const int& index, const IBTK::Point& position, const IBTK::Vector& velocity);

    /*!
     * Return whether or not the point should be uniquely assigned to this Patch.
     */
    bool contains(const IBTK::Point& position) const;

    /*!
     * Return the @p index-th marker point stored by the present Patch.
     */
    std::tuple<int, IBTK::Point, IBTK::Vector> operator[](const unsigned int index) const;

    /*!
     * Return the number of marker points presently stored by this object.
     *
     * @note Between calls to MarkerPatchHierarchy::reinit(), this may include
     * markers outside the cells uniquely owned by this patch.
     */
    std::size_t size() const;

private:
    // Marker data. Stored in a packed format so we can directly call
    // Fortran routines on it.
    std::vector<int> d_indices;
    std::vector<double> d_positions;
    std::vector<double> d_velocities;

    // The positions of the markers when they were assigned to this patch.
    std::vector<double> d_assigned_positions;

    // Box for the patch itself.
    SAMRAI::hier::Box<NDIM> d_patch_box;

    // The unique subset of index space assigned to this Patch.
    std::vector<SAMRAI::hier::Box<NDIM>> d_nonoverlapping_patch_boxes;

    // Data for computing cell indices. Passed along to IndexUtilities::getCellIndex();
    SAMRAI::hier::Box<NDIM> d_domain_box;
    std::array<double, NDIM> d_x_lo;
    std::array<double, NDIM> d_x_up;
    std::array<double, NDIM> d_dx;

    // Allow MarkerPatchHierarchy to directly manipulate the arrays owned by this
    // class for timestepping.
    friend class MarkerPatchHierarchy;
};

/*!
 * Implementation of marker points, also sometimes called particles. These
 * points are akin to IB points except they are advected by the fluid
 * and do not apply any force upon it.
 *
 * A marker is stored by one patch and level until reinit() is called, for
 * example at a regrid, and must move less than one cell of its level in that
 * time. getMaxPointDisplacement() measures how far the markers have moved, so
 * the caller can collect them with collectAllMarkers() and assign them again
 * with reinit() in time. IBExplicitHierarchyIntegrator does this before a
 * step once a marker has moved half a cell, which suffices if no step moves a
 * marker more than half a cell. Until reinit(), the position of a marker is not
 * wrapped at a periodic boundary, and a marker outside the domain in a
 * non-periodic direction has velocity zero. Positions given to the
 * constructor and reinit() are wrapped by at most one period.
 *
 * Marker velocities are independent of the patch layout only if the caller
 * fills the ghost cells of the velocity with the refine operator alone,
 * without coarse-fine interpolation.
 */
class MarkerPatchHierarchy : public SAMRAI::tbox::Serializable
{
public:
    /**
     * Constructor.
     *
     * @p positions and @p velocities should be the positions and velocities
     * of the markers. These vectors should contain the complete (i.e., the
     * same on each processor) list of markers and are implicitly numbered by
     * their array index.
     */
    MarkerPatchHierarchy(const std::string& name,
                         SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>> patch_hierarchy,
                         const std::vector<IBTK::Point>& positions,
                         const std::vector<IBTK::Point>& velocities,
                         const bool register_for_restart = true);

    virtual ~MarkerPatchHierarchy();

    /**
     * Assign the markers to the patches of the current hierarchy. A marker
     * that is outside the domain in a periodic direction is moved into the
     * domain by one period. Every processor must call this function with the
     * same markers.
     */
    void reinit(const std::vector<IBTK::Point>& positions, const std::vector<IBTK::Point>& velocities);

    /**
     * Save the present state of the object (i.e., the marker point data) to a
     * SAMRAI database.
     *
     * @note Since the constructor requires a pointer to the PatchHierarchy this
     * function relies on the constructor to set up all geometric and index
     * space data and only saves the markers themselves.
     */
    void putToDatabase(SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> db) override;

    /*!
     * Write the particles to a single H5Part file.
     *
     * H5Part is a simple HDF5 schema for particles which VisIt understands. You
     * should either use the file suffix .h5part or use the VisIt H5Part reader
     * explicitly. To visualize, select 'Mesh -> particles'.
     */
    void writeH5Part(const std::string& filename,
                     const int time_step,
                     const double simulation_time,
                     const bool write_velocities = true) const;

    /**
     * Load the marker points from a database.
     */
    virtual void getFromDatabase(SAMRAI::tbox::Pointer<SAMRAI::tbox::Database> db);

    /**
     * Get the MarkerPatch associated with the present level and local patch number.
     */
    const MarkerPatch& getMarkerPatch(const int ln, const int local_patch_num) const;

    /**
     * Get the total number of marker points stored across all processors.
     */
    std::size_t getNumberOfMarkers() const;

    /**
     * Return the largest distance, in any direction, that a marker has moved
     * since it was last assigned to a patch, divided by the cell width in that
     * direction of the level that stores it. This call is collective.
     */
    double getMaxPointDisplacement() const;

    /**
     * Collect all markers on all processors in a single array. Between calls to
     * reinit(), the positions are not wrapped at periodic boundaries, and the
     * position of a marker outside the physical domain is the first position
     * at which it was outside.
     */
    std::pair<std::vector<IBTK::Point>, std::vector<IBTK::Vector>> collectAllMarkers() const;

    /**
     * Set marker velocities with some given velocity field @p u_idx and
     * interaction kernel @p kernel.
     */
    void setVelocities(const int u_idx, const std::string& kernel);

    /**
     * Advect the markers with their present velocity values with the forward
     * Euler method. After the markers are moved their velocities are reset to
     * values interpolated from @p u_new_idx via the IB kernel @p kernel.
     *
     * @note This function assumes that @p u_new_idx has up-to-date ghost
     * values with sufficient width for @p kernel. See LEInteractor for kernel
     * names.
     */
    void forwardEulerStep(const double dt, const int u_new_idx, const std::string& kernel);

    /**
     * Advect the markers with their present velocity values with the explicit
     * backward Euler method (i.e., a forward Euler prediction step followed by
     * a backward Euler correction step). After the markers are moved their
     * velocities are reset to values interpolated from @p u_new_idx via the IB
     * kernel @p kernel.
     *
     * @note This function assumes that @p u_new_idx has up-to-date ghost
     * values with sufficient width for @p kernel. See LEInteractor for kernel
     * names.
     */
    void backwardEulerStep(const double dt, const int u_new_idx, const std::string& kernel);

    /**
     * Advect the markers by some given velocity field at half and new times
     * and the interaction kernel @p kernel.
     *
     * This time integrator is the 'explicit midpoint' method, which uses the
     * present velocity to predict a midpoint position and then uses the
     * midpoint velocity to compute the new position.
     *
     * @note This function assumes that @p u_half_idx and @p u_new_idx have
     * up-to-date ghost values with sufficient width for @p kernel. See
     * LEInteractor for kernel names.
     */
    void midpointStep(const double dt, const int u_half_idx, const int u_new_idx, const std::string& kernel);

    /**
     * Advect the markers by some given velocity field at the end of a timestep
     * and the interaction kernel @p kernel.
     *
     * This time integrator is the 'explicit trapezoid' method, which uses the
     * present velocity to predict a new position and then uses the
     * trapezoid rule to correct that position.
     *
     * @note This function assumes that @p u_new_idx has up-to-date ghost values
     * with sufficient width for @p kernel. See LEInteractor for kernel names.
     */
    void trapezoidalStep(const double dt, const int u_new_idx, const std::string& kernel);

protected:
    std::string d_object_name;

    bool d_register_for_restart;

    std::size_t d_num_markers;

    SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM>> d_hierarchy;

    std::vector<std::deque<MarkerPatch>> d_marker_patches;

    MarkerPatch d_markers_outside_domain;
};
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_MarkerPatchHierarchy
