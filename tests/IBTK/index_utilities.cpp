#include <ibtk/AppInitializer.h>
#include <ibtk/HierarchyMathOps.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IndexUtilities.h>

#include <tbox/Database.h>
#include <tbox/Pointer.h>

#include <HierarchyDataOpsManager.h>

#include <array>
#include <cmath>
#include <fstream>
#include <vector>

#include "../tests.h"

// Test some functions in IndexUtilities by computing cells and cell centers.

int
main(int argc, char** argv)
{
    using namespace SAMRAI;
    using namespace IBTK;

    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    tbox::Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv);

    if (app_initializer->getInputDatabase()->getBoolWithDefault("test_mapping", false))
    {
        hier::Index<NDIM> lower(-3), extent(4);
        lower(1) = 2;
        extent(1) = 3;
        const hier::Index<NDIM> upper = lower + extent - 1;
        const int offset = 17;
        const int depth = 2;
        auto map_index = [&](const hier::Index<NDIM>& i, const hier::IntVector<NDIM>& periodic_shift)
        { return IndexUtilities::mapIndexToInteger(i, lower, extent, depth, offset, periodic_shift); };
        const hier::IntVector<NDIM> no_shift(0);
        tbox::pout << "lower = " << map_index(lower, no_shift) << '\n'
                   << "upper = " << map_index(upper, no_shift) << '\n';
        for (int axis = 0; axis < NDIM; ++axis)
        {
            hier::Index<NDIM> below = lower, above = upper;
            --below(axis);
            ++above(axis);
            hier::IntVector<NDIM> periodic_shift(0);
            periodic_shift(axis) = extent(axis);
            tbox::pout << "axis " << axis << ":\n"
                       << "  below = " << map_index(below, no_shift) << '\n'
                       << "  above = " << map_index(above, no_shift) << '\n'
                       << "  below, periodic = " << map_index(below, periodic_shift) << '\n'
                       << "  above, periodic = " << map_index(above, periodic_shift) << '\n';
            // An index that is also outside the array along a nonperiodic axis.
            --below((axis + 1) % NDIM);
            tbox::pout << "  below along two axes, periodic = " << map_index(below, periodic_shift) << '\n';
        }
        const hier::IntVector<NDIM> periodic_shift(extent);
        tbox::pout << "lower - 1, periodic = " << map_index(lower - 1, periodic_shift) << '\n'
                   << "upper + 1, periodic = " << map_index(upper + 1, periodic_shift) << '\n';
        return 0;
    }

    if (app_initializer->getInputDatabase()->getBoolWithDefault("test_clamp", false))
    {
        // Check that clampToDomain() returns a point of [x_lower, x_upper) in an interior cell. In the last three
        // domains, the offset of clampToDomain() is smaller than the spacing of the floating-point values near x_upper.
        const double domains[][2] = { { 0.0, 1.0 },
                                      { -4.0, 4.0 },
                                      { 1.0e9, 1.0e9 + 1.0 },
                                      { -1.0e9 - 1.0, -1.0e9 },
                                      { 1.0, std::nextafter(1.0, 2.0) } };
        const int n_cells = 16;
        const hier::Index<NDIM> ilower(0), iupper(n_cells - 1);
        auto in_domain = [](const double x, const double x_lower, const double x_upper)
        { return x_lower <= x && x < x_upper; };
        int domain_n = 0;
        for (const auto& domain : domains)
        {
            const double x_lower = domain[0], x_upper = domain[1];
            const double x_below = IndexUtilities::clampToDomain(x_lower - 1.0, x_lower, x_upper);
            const double x_on_lower = IndexUtilities::clampToDomain(x_lower, x_lower, x_upper);
            const double x_on_upper = IndexUtilities::clampToDomain(x_upper, x_lower, x_upper);
            const double x_above = IndexUtilities::clampToDomain(x_upper + 1.0, x_lower, x_upper);
            std::array<double, NDIM> X, X_lower, X_upper, dx;
            X.fill(x_on_upper);
            X_lower.fill(x_lower);
            X_upper.fill(x_upper);
            dx.fill((x_upper - x_lower) / n_cells);
            const hier::Index<NDIM> index =
                IndexUtilities::getCellIndex(X, X_lower.data(), X_upper.data(), dx.data(), ilower, iupper);
            tbox::pout << "domain " << domain_n++ << ":\n"
                       << "  a point below the domain is moved to the lower boundary = " << (x_below == x_lower) << '\n'
                       << "  a point on the lower boundary is unchanged = " << (x_on_lower == x_lower) << '\n'
                       << "  a point on the upper boundary is moved into the domain = "
                       << in_domain(x_on_upper, x_lower, x_upper) << '\n'
                       << "  a point above the domain is moved into the domain = "
                       << in_domain(x_above, x_lower, x_upper) << '\n'
                       << "  the cell of the upper boundary is interior = "
                       << (ilower(0) <= index(0) && index(0) <= iupper(0)) << '\n';
        }
        return 0;
    }

    auto tuple = setup_hierarchy<NDIM>(app_initializer);
    auto patch_hierarchy = std::get<0>(tuple);

    // The patch form of getCellIndex is not globally consistent at faces, so the exact comparison with the
    // grid-geometry form is for points away from cell faces.
    tbox::Pointer<tbox::Database> test_db = app_initializer->getInputDatabase()->getDatabase("test");
    const bool compare_grid_forms = test_db->getBoolWithDefault("compare_grid_forms", false);

    auto print_index = [&](const IBTK::Point& p)
    {
        tbox::pout << "Point = " << p << '\n';
        for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
        {
            tbox::pout << "  Level = " << ln << '\n';
            tbox::Pointer<hier::PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            for (hier::PatchLevel<NDIM>::Iterator it(level); it; it++)
            {
                tbox::Pointer<hier::Patch<NDIM>> patch = level->getPatch(it());
                const auto index = IndexUtilities::getCellIndex(p, patch->getPatchGeometry(), patch->getBox());
                IBTK::Vector c0, c1;
                c0 = IndexUtilities::getCellCenter(*patch, index);
                c1 = IndexUtilities::getCellCenter<IBTK::Vector>(
                    patch_hierarchy->getGridGeometry(), level->getRatio(), index);
                if (c0 != c1) TBOX_ERROR("main():\n  the patch and grid geometry forms of getCellCenter differ\n");
                if (compare_grid_forms &&
                    index != IndexUtilities::getCellIndex(p, patch_hierarchy->getGridGeometry(), level->getRatio()))
                {
                    TBOX_ERROR("main():\n  the patch and grid geometry forms of getCellIndex differ\n");
                }
                for (int axis = 0; axis < NDIM; ++axis)
                {
                    const pdat::SideIndex<NDIM> side_index(index, axis, pdat::SideIndex<NDIM>::Lower);
                    const IBTK::Vector s0 = IndexUtilities::getSideCenter(*patch, side_index);
                    const IBTK::Vector s1 = IndexUtilities::getSideCenter<IBTK::Vector>(
                        patch_hierarchy->getGridGeometry(), level->getRatio(), side_index);
                    if (s0 != s1) TBOX_ERROR("main():\n  the patch and grid geometry forms of getSideCenter differ\n");
                }
                tbox::pout << "    Box         = " << patch->getBox() << '\n'
                           << "    Index       = " << index << '\n'
                           << "    cell center = " << c0.transpose() << '\n'
                           << "    cell center = " << c1.transpose() << '\n'
                           << "    contains    = " << patch->getBox().contains(index) << '\n';
            }
        }
    };

    // Each point is an x and y coordinate, with the others zero.
    const tbox::Array<double> points = test_db->getDoubleArray("points");
    const std::vector<double> coordinates(points.getPointer(), points.getPointer() + points.size());
    TBOX_ASSERT(coordinates.size() % 2 == 0);
    for (std::size_t k = 0; k + 1 < coordinates.size(); k += 2)
    {
        IBTK::Point p;
        p.setZero();
        p[0] = coordinates[k];
        p[1] = coordinates[k + 1];

        print_index(p);
    }

    // Each assigned point is an x and y coordinate on an upper face of the physical domain. getAssignedCellIndex() must
    // give a cell inside the domain on every level.
    if (test_db->keyExists("assigned_points"))
    {
        const tbox::Array<double> assigned = test_db->getDoubleArray("assigned_points");
        if (assigned.size() % 2 != 0) TBOX_ERROR("main():\n  assigned_points needs an even number of values\n");
        tbox::Pointer<geom::CartesianGridGeometry<NDIM>> grid_geom = patch_hierarchy->getGridGeometry();
        for (int k = 0; k + 1 < assigned.size(); k += 2)
        {
            IBTK::Point p;
            p.setZero();
            p[0] = assigned[k];
            p[1] = assigned[k + 1];
            tbox::pout << "Assigned point = " << p << '\n';
            for (int ln = 0; ln <= patch_hierarchy->getFinestLevelNumber(); ++ln)
            {
                const hier::IntVector<NDIM>& ratio = patch_hierarchy->getPatchLevel(ln)->getRatio();
                const hier::Index<NDIM> index = IndexUtilities::getAssignedCellIndex(p, grid_geom, ratio);
                hier::BoxArray<NDIM> domain(grid_geom->getPhysicalDomain());
                domain.refine(ratio);
                tbox::pout << "  Level = " << ln << ", index = " << index << '\n';
                if (!domain.contains(index))
                {
                    TBOX_ERROR("main():\n  getAssignedCellIndex() gave the cell " << index << " on level " << ln
                                                                                  << ", outside the physical domain\n");
                }
            }
        }
    }

    app_initializer->getVisItDataWriter()->writePlotData(patch_hierarchy, 0, 0.0);
}
