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

#include <ibtk/IBTKInit.h>
#include <ibtk/private/BoxArrayIndex.h>

#include <tbox/Utilities.h>

#include <BoxArray.h>

#include <algorithm>
#include <cstdint>
#include <fstream>
#include <string>
#include <vector>

using namespace SAMRAI;

// Compare IBTK::detail::BoxArrayIndex with a scan of all boxes and offsets for random boxes, which may be empty and may
// overlap, and for query boxes inside, outside, and straddling the boxes. Two unit boxes far apart, with the number of
// cells between them close to the largest int, check that the sizes of the buckets and their counts do not overflow.

namespace
{
// A small generator with the same sequence on every platform.
class Random
{
public:
    int next(const int lower, const int upper)
    {
        d_state = d_state * 6364136223846793005ULL + 1442695040888963407ULL;
        return lower + static_cast<int>((d_state >> 33) % static_cast<std::uint64_t>(upper - lower + 1));
    }

private:
    std::uint64_t d_state = 12345;
};

hier::Box<NDIM>
random_box(Random& random, const int lower_min, const int lower_max, const int extent_max)
{
    hier::Index<NDIM> lower, upper;
    for (int d = 0; d < NDIM; ++d)
    {
        lower(d) = random.next(lower_min, lower_max);
        upper(d) = lower(d) + random.next(-1, extent_max - 1);
    }
    return hier::Box<NDIM>(lower, upper);
}

// Compare the results of index for query with a scan of all boxes and offsets, and add the numbers of results.
void
compare_with_scan(const IBTK::detail::BoxArrayIndex& index,
                  const hier::BoxArray<NDIM>& boxes,
                  const std::vector<hier::IntVector<NDIM>>& offsets,
                  const hier::Box<NDIM>& query,
                  long& num_indices,
                  long& num_intersections,
                  const std::string& label)
{
    std::vector<int> expected_indices;
    std::vector<hier::Box<NDIM>> expected_intersections;
    for (const hier::IntVector<NDIM>& offset : offsets)
    {
        for (int i = 0; i < boxes.getNumberOfBoxes(); ++i)
        {
            const hier::Box<NDIM> image = hier::Box<NDIM>::shift(boxes[i], offset);
            if (query.intersects(image))
            {
                expected_indices.push_back(i);
                expected_intersections.push_back(query * image);
            }
        }
    }
    std::sort(expected_indices.begin(), expected_indices.end());
    expected_indices.erase(std::unique(expected_indices.begin(), expected_indices.end()), expected_indices.end());

    std::vector<int> indices;
    index.findOverlapIndices(indices, query);
    std::vector<hier::Box<NDIM>> intersections;
    index.findIntersections(intersections, query);
    bool same = indices == expected_indices && intersections.size() == expected_intersections.size();
    for (std::size_t j = 0; same && j < intersections.size(); ++j)
    {
        same = intersections[j] == expected_intersections[j];
    }
    if (!same)
    {
        TBOX_ERROR("BoxArrayIndex differs from a scan of the boxes in " << label << ": " << query << "\n");
    }
    num_indices += static_cast<long>(indices.size());
    num_intersections += static_cast<long>(intersections.size());
}
} // namespace

int
main(int argc, char** argv)
{
    IBTK::IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    std::ofstream out("output");

    Random random;
    const int period = 30;
    long num_queries = 0, num_indices = 0, num_intersections = 0;
    for (int trial = 0; trial < 60; ++trial)
    {
        // Boxes in [0, period) and their images along each axis, along one axis only, or no images.
        const int num_boxes = random.next(0, 40);
        hier::BoxArray<NDIM> boxes(num_boxes);
        for (int i = 0; i < num_boxes; ++i)
        {
            boxes[i] = random_box(random, 0, period - 1, 9);
        }
        std::vector<hier::IntVector<NDIM>> offsets(1, hier::IntVector<NDIM>(0));
        const int images = trial % 3;
        for (int d = 0; d < NDIM && images > 0; ++d)
        {
            if (images == 1 && d > 0)
            {
                break;
            }
            for (int sgn = -1; sgn <= 1; sgn += 2)
            {
                hier::IntVector<NDIM> offset(0);
                offset(d) = sgn * period;
                offsets.push_back(offset);
            }
        }
        const IBTK::detail::BoxArrayIndex index(boxes, offsets);

        for (int q = 0; q < 50; ++q)
        {
            hier::Box<NDIM> query;
            switch (q % 5)
            {
            case 0: // inside
                query = random_box(random, 0, period - 1, 4);
                break;
            case 1: // outside the boxes and their images
                query = random_box(random, 3 * period, 4 * period, 6);
                break;
            case 2: // straddling the edge of the region of the boxes
                query = random_box(random, -6, 2, 12);
                break;
            case 3: // large, over many boxes and images
                query = random_box(random, -period, period, 3 * period);
                break;
            default: // possibly empty
                query = random_box(random, -period, 2 * period, 3);
                break;
            }

            compare_with_scan(index,
                              boxes,
                              offsets,
                              query,
                              num_indices,
                              num_intersections,
                              "trial " + std::to_string(trial) + ", query " + std::to_string(q));
            ++num_queries;
        }
    }

    // Two unit boxes, at the origin and at the far corner, with the number of cells between them close to the largest
    // int along one axis in two dimensions, and a few million along each axis in three.
    hier::Index<NDIM> far_corner;
    for (int d = 0; d < NDIM; ++d)
    {
        far_corner(d) = NDIM == 2 ? (d == 0 ? 2113929216 : 0) : 2097151;
    }
    hier::BoxArray<NDIM> far_boxes(2);
    far_boxes[0] = hier::Box<NDIM>(hier::Index<NDIM>(0), hier::Index<NDIM>(0));
    far_boxes[1] = hier::Box<NDIM>(far_corner, far_corner);
    const std::vector<hier::IntVector<NDIM>> far_offsets(1, hier::IntVector<NDIM>(0));
    const IBTK::detail::BoxArrayIndex far_index(far_boxes, far_offsets);
    long num_far_indices = 0, num_far_intersections = 0;
    const std::vector<hier::Box<NDIM>> far_queries = { far_boxes[0],
                                                       far_boxes[1],
                                                       hier::Box<NDIM>(hier::Index<NDIM>(0), far_corner),
                                                       hier::Box<NDIM>(hier::Index<NDIM>(1),
                                                                       far_corner - hier::IntVector<NDIM>(1)),
                                                       hier::Box<NDIM>(hier::Index<NDIM>(-5), hier::Index<NDIM>(5)) };
    for (std::size_t q = 0; q < far_queries.size(); ++q)
    {
        compare_with_scan(far_index,
                          far_boxes,
                          far_offsets,
                          far_queries[q],
                          num_far_indices,
                          num_far_intersections,
                          "far query " + std::to_string(q));
    }
    out << "queries " << num_queries << "\n"
        << "indices " << num_indices << "\n"
        << "intersections " << num_intersections << "\n"
        << "far indices " << num_far_indices << "\n"
        << "far intersections " << num_far_intersections << "\n";
    return 0;
}
