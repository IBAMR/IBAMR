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
#include <limits>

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

    const tbox::Pointer<tbox::Database> input_db = app_initializer->getInputDatabase();
    if (input_db->isDatabase("test") && input_db->getDatabase("test")->getBoolWithDefault("assigned_cells", false))
    {
        // Check that both versions of getAssignedCellIndex() assign each point to the same patch, for points on the
        // bounds of the patches, the neighboring floating-point values, and points inside the patches.
        struct Domain
        {
            double x_lower, x_upper;
            int lower, n_cells;
            bool periodic;
        };
        const Domain domains[] = { { 0.0, 1.0, 0, 16, false },    { 0.0, 0.41, 0, 20, false },
                                   { -0.3, 0.7, -15, 30, false }, { 0.1, 0.8, 3, 7, false },
                                   { 0.0, 2.2, 0, 22, false },    { 0.0, 0.41, 0, 20, true } };
        tbox::Pointer<hier::PatchDescriptor<NDIM>> descriptor = new hier::PatchDescriptor<NDIM>();
        int domain_n = 0;
        for (const Domain& domain : domains)
        {
            std::array<double, NDIM> x_lower, x_upper;
            x_lower.fill(domain.x_lower);
            x_upper.fill(domain.x_upper);
            const hier::Box<NDIM> domain_box(hier::Index<NDIM>(domain.lower),
                                             hier::Index<NDIM>(domain.lower + domain.n_cells - 1));
            tbox::Pointer<geom::CartesianGridGeometry<NDIM>> grid_geom =
                new geom::CartesianGridGeometry<NDIM>("domain_" + std::to_string(domain_n),
                                                      x_lower.data(),
                                                      x_upper.data(),
                                                      hier::BoxArray<NDIM>(domain_box),
                                                      /*register_for_restart*/ false);
            grid_geom->initializePeriodicShift(hier::IntVector<NDIM>(domain.periodic ? 1 : 0));
            int n_points = 0, n_different_patches = 0, n_outside = 0, n_wrong = 0;
            for (const int r : { 1, 2, 3, 4, 8, 16 })
            {
                const hier::IntVector<NDIM> ratio(r);
                const hier::Box<NDIM> level_box = hier::Box<NDIM>::refine(domain_box, ratio);
                for (int axis = 0; axis < NDIM; ++axis)
                {
                    // Divide the level into patches that are 1, 2, 3, ... cells wide along the axis.
                    std::vector<tbox::Pointer<hier::Patch<NDIM>>> patches;
                    int lower = level_box.lower(axis);
                    while (lower <= level_box.upper(axis))
                    {
                        hier::Box<NDIM> box = level_box;
                        box.lower(axis) = lower;
                        box.upper(axis) = std::min<int>(lower + patches.size(), level_box.upper(axis));
                        tbox::Array<tbox::Array<bool>> touches_regular(NDIM), touches_periodic(NDIM);
                        for (int d = 0; d < NDIM; ++d)
                        {
                            touches_regular[d].resizeArray(2);
                            touches_periodic[d].resizeArray(2);
                            const bool touches[2] = { box.lower(d) == level_box.lower(d),
                                                      box.upper(d) == level_box.upper(d) };
                            for (int side = 0; side < 2; ++side)
                            {
                                touches_regular[d][side] = touches[side] && !domain.periodic;
                                touches_periodic[d][side] = touches[side] && domain.periodic;
                            }
                        }
                        patches.push_back(new hier::Patch<NDIM>(box, descriptor));
                        grid_geom->setGeometryDataOnPatch(*patches.back(), ratio, touches_regular, touches_periodic);
                        lower = box.upper(axis) + 1;
                    }

                    const double dx = (domain.x_upper - domain.x_lower) / (domain.n_cells * r);
                    const double tol = std::sqrt(std::numeric_limits<double>::epsilon()) * dx;
                    // Points farther outside the domain than round-off do not belong to any patch.
                    const std::array<double, 2> outside_coordinates = { domain.x_lower - 10.0 * tol,
                                                                        domain.x_upper + 10.0 * tol };
                    std::vector<double> coordinates = { outside_coordinates[0],
                                                        domain.x_lower - 0.1 * tol,
                                                        std::nextafter(domain.x_lower, domain.x_lower - 1.0),
                                                        domain.x_lower,
                                                        domain.x_upper,
                                                        std::nextafter(domain.x_upper, domain.x_lower),
                                                        std::nextafter(domain.x_upper, domain.x_upper + 1.0),
                                                        domain.x_upper + 0.1 * tol,
                                                        outside_coordinates[1] };
                    for (const auto& patch : patches)
                    {
                        const tbox::Pointer<geom::CartesianPatchGeometry<NDIM>> patch_geom = patch->getPatchGeometry();
                        const double lo = patch_geom->getXLower()[axis], up = patch_geom->getXUpper()[axis];
                        coordinates.insert(coordinates.end(),
                                           { lo,
                                             std::nextafter(lo, up),
                                             0.3 * lo + 0.7 * up,
                                             std::nextafter(up, lo),
                                             up,
                                             std::nextafter(up, up + 1.0) });
                        if (lo > domain.x_lower)
                        {
                            coordinates.push_back(std::nextafter(lo, domain.x_lower));
                        }
                    }
                    for (const double x : coordinates)
                    {
                        std::array<double, NDIM> X;
                        X.fill(0.6 * domain.x_lower + 0.4 * domain.x_upper);
                        X[axis] = x;
                        const hier::Index<NDIM> grid_index = IndexUtilities::getAssignedCellIndex(X, grid_geom, ratio);
                        int n_patches = 0;
                        for (const auto& patch : patches)
                        {
                            const tbox::Pointer<geom::CartesianPatchGeometry<NDIM>> patch_geom =
                                patch->getPatchGeometry();
                            const hier::Box<NDIM>& box = patch->getBox();
                            const bool in_patch =
                                box.contains(IndexUtilities::getAssignedCellIndex(X, *patch_geom, box));
                            n_patches += in_patch;
                            n_different_patches += (in_patch != box.contains(grid_index));
                        }
                        ++n_points;
                        const bool outside = x == outside_coordinates[0] || x == outside_coordinates[1];
                        n_outside += outside;
                        n_wrong += (n_patches != (outside ? 0 : 1));
                    }
                }
            }
            tbox::pout << "domain " << domain_n++ << ":\n"
                       << "  points = " << n_points << '\n'
                       << "  points that the two versions assign to different patches = " << n_different_patches << '\n'
                       << "  points outside the domain = " << n_outside << '\n'
                       << "  points with the wrong number of patches = " << n_wrong << '\n';
        }
        return 0;
    }

    auto tuple = setup_hierarchy<NDIM>(app_initializer);
    auto patch_hierarchy = std::get<0>(tuple);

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
                TBOX_ASSERT(c0 == c1);
                tbox::pout << "    Box         = " << patch->getBox() << '\n'
                           << "    Index       = " << index << '\n'
                           << "    cell center = " << c0.transpose() << '\n'
                           << "    cell center = " << c1.transpose() << '\n'
                           << "    contains    = " << patch->getBox().contains(index) << '\n';
            }
        }
    };

    {
        IBTK::Point p0;
        p0.setZero();
        p0[0] = -0.35355339059327373086;
        p0[1] = -0.35355339059327373086;

        print_index(p0);
    }
    {
        IBTK::Point p0;
        p0.setZero();
        p0[0] = -5.5511151231257827e-17;
        p0[1] = -0.49999999999999994;

        print_index(p0);
    }
    {
        IBTK::Point p0;
        p0.setZero();
        p0[0] = -0.25;
        p0[1] = -0.25;

        print_index(p0);
    }
    {
        IBTK::Point p0;
        p0.setZero();
        p0[0] = -2.7755575615628914e-17;
        p0[1] = -0.32322330470336308;

        print_index(p0);
    }
    {
        IBTK::Point p0;
        p0.setZero();
        p0[0] = -4.163336342344337e-17;
        p0[1] = -0.41161165235168151;

        print_index(p0);
    }

    app_initializer->getVisItDataWriter()->writePlotData(patch_hierarchy, 0, 0.0);
}
