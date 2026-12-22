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

#ifndef included_IBTK_private_CoarseFineInterpolationScheme_inl
#define included_IBTK_private_CoarseFineInterpolationScheme_inl

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/CoarseFineInterpolationScheme.h>

#include <tbox/Utilities.h>

#include <memory>
#include <type_traits>
#include <utility>

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
namespace detail
{
template <class Scheme, class = void>
struct has_cell_coarse_fine_operations : std::false_type
{
};

template <class Scheme>
struct has_cell_coarse_fine_operations<
    Scheme,
    std::void_t<
        decltype(std::declval<const Scheme&>().widths(std::declval<const SAMRAI::pdat::CellVariable<NDIM, double>&>())),
        decltype(std::declval<const Scheme&>().coarsePart(std::declval<const SAMRAI::pdat::CellData<NDIM, double>&>(),
                                                          std::declval<SAMRAI::pdat::CellData<NDIM, double>&>(),
                                                          std::declval<const CoarseFineBoundaryFillBox&>())),
        decltype(std::declval<const Scheme&>().complete(std::declval<const SAMRAI::pdat::CellData<NDIM, double>&>(),
                                                        std::declval<const SAMRAI::pdat::CellData<NDIM, double>&>(),
                                                        std::declval<SAMRAI::pdat::CellData<NDIM, double>&>(),
                                                        std::declval<const CoarseFineBoundaryFillBox&>()))>>
    : std::true_type
{
};

template <class Scheme, class = void>
struct has_side_coarse_fine_operations : std::false_type
{
};

template <class Scheme>
struct has_side_coarse_fine_operations<
    Scheme,
    std::void_t<
        decltype(std::declval<const Scheme&>().widths(std::declval<const SAMRAI::pdat::SideVariable<NDIM, double>&>())),
        decltype(std::declval<const Scheme&>().coarsePart(std::declval<const SAMRAI::pdat::SideData<NDIM, double>&>(),
                                                          std::declval<SAMRAI::pdat::SideData<NDIM, double>&>(),
                                                          std::declval<const SAMRAI::pdat::SideData<NDIM, int>&>(),
                                                          std::declval<const CoarseFineBoundaryFillBox&>())),
        decltype(std::declval<const Scheme&>().complete(std::declval<const SAMRAI::pdat::SideData<NDIM, double>&>(),
                                                        std::declval<const SAMRAI::pdat::SideData<NDIM, double>&>(),
                                                        std::declval<SAMRAI::pdat::SideData<NDIM, double>&>(),
                                                        std::declval<const SAMRAI::pdat::SideData<NDIM, int>&>(),
                                                        std::declval<const CoarseFineBoundaryFillBox&>()))>>
    : std::true_type
{
};
} // namespace detail

class CoarseFineInterpolationScheme::Operations
{
public:
    virtual ~Operations() = default;

    virtual bool supports(const SAMRAI::hier::Variable<NDIM>& var) const = 0;

    virtual CoarseFineStencilWidths widths(const SAMRAI::pdat::CellVariable<NDIM, double>& var) const = 0;

    virtual CoarseFineStencilWidths widths(const SAMRAI::pdat::SideVariable<NDIM, double>& var) const = 0;

    virtual void coarsePart(const SAMRAI::pdat::CellData<NDIM, double>& coarse_data,
                            SAMRAI::pdat::CellData<NDIM, double>& ghost_data,
                            const CoarseFineBoundaryFillBox& boundary_fill_box) const = 0;

    virtual void coarsePart(const SAMRAI::pdat::SideData<NDIM, double>& coarse_data,
                            SAMRAI::pdat::SideData<NDIM, double>& ghost_data,
                            const SAMRAI::pdat::SideData<NDIM, int>& fine_face_indicator,
                            const CoarseFineBoundaryFillBox& boundary_fill_box) const = 0;

    virtual void complete(const SAMRAI::pdat::CellData<NDIM, double>& coarse_part_data,
                          const SAMRAI::pdat::CellData<NDIM, double>& fine_data,
                          SAMRAI::pdat::CellData<NDIM, double>& ghost_data,
                          const CoarseFineBoundaryFillBox& boundary_fill_box) const = 0;

    virtual void complete(const SAMRAI::pdat::SideData<NDIM, double>& coarse_part_data,
                          const SAMRAI::pdat::SideData<NDIM, double>& fine_data,
                          SAMRAI::pdat::SideData<NDIM, double>& ghost_data,
                          const SAMRAI::pdat::SideData<NDIM, int>& fine_face_indicator,
                          const CoarseFineBoundaryFillBox& boundary_fill_box) const = 0;
};

template <class Scheme>
class CoarseFineInterpolationScheme::Model final : public CoarseFineInterpolationScheme::Operations
{
public:
    template <class... Args>
    explicit Model(Args&&... args) : d_scheme(std::forward<Args>(args)...)
    {
    }

    bool supports(const SAMRAI::hier::Variable<NDIM>& var) const override
    {
        if (dynamic_cast<const SAMRAI::pdat::CellVariable<NDIM, double>*>(&var))
        {
            return detail::has_cell_coarse_fine_operations<Scheme>::value;
        }
        if (dynamic_cast<const SAMRAI::pdat::SideVariable<NDIM, double>*>(&var))
        {
            return detail::has_side_coarse_fine_operations<Scheme>::value;
        }
        return false;
    }

    CoarseFineStencilWidths widths(const SAMRAI::pdat::CellVariable<NDIM, double>& var) const override
    {
        if constexpr (detail::has_cell_coarse_fine_operations<Scheme>::value)
        {
            return d_scheme.widths(var);
        }
        else
        {
            unsupported("cell");
            return CoarseFineStencilWidths();
        }
    }

    CoarseFineStencilWidths widths(const SAMRAI::pdat::SideVariable<NDIM, double>& var) const override
    {
        if constexpr (detail::has_side_coarse_fine_operations<Scheme>::value)
        {
            return d_scheme.widths(var);
        }
        else
        {
            unsupported("side");
            return CoarseFineStencilWidths();
        }
    }

    void coarsePart(const SAMRAI::pdat::CellData<NDIM, double>& coarse_data,
                    SAMRAI::pdat::CellData<NDIM, double>& ghost_data,
                    const CoarseFineBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_cell_coarse_fine_operations<Scheme>::value)
        {
            d_scheme.coarsePart(coarse_data, ghost_data, boundary_fill_box);
        }
        else
        {
            unsupported("cell");
        }
    }

    void coarsePart(const SAMRAI::pdat::SideData<NDIM, double>& coarse_data,
                    SAMRAI::pdat::SideData<NDIM, double>& ghost_data,
                    const SAMRAI::pdat::SideData<NDIM, int>& fine_face_indicator,
                    const CoarseFineBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_side_coarse_fine_operations<Scheme>::value)
        {
            d_scheme.coarsePart(coarse_data, ghost_data, fine_face_indicator, boundary_fill_box);
        }
        else
        {
            unsupported("side");
        }
    }

    void complete(const SAMRAI::pdat::CellData<NDIM, double>& coarse_part_data,
                  const SAMRAI::pdat::CellData<NDIM, double>& fine_data,
                  SAMRAI::pdat::CellData<NDIM, double>& ghost_data,
                  const CoarseFineBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_cell_coarse_fine_operations<Scheme>::value)
        {
            d_scheme.complete(coarse_part_data, fine_data, ghost_data, boundary_fill_box);
        }
        else
        {
            unsupported("cell");
        }
    }

    void complete(const SAMRAI::pdat::SideData<NDIM, double>& coarse_part_data,
                  const SAMRAI::pdat::SideData<NDIM, double>& fine_data,
                  SAMRAI::pdat::SideData<NDIM, double>& ghost_data,
                  const SAMRAI::pdat::SideData<NDIM, int>& fine_face_indicator,
                  const CoarseFineBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_side_coarse_fine_operations<Scheme>::value)
        {
            d_scheme.complete(coarse_part_data, fine_data, ghost_data, fine_face_indicator, boundary_fill_box);
        }
        else
        {
            unsupported("side");
        }
    }

private:
    static void unsupported(const char* centering)
    {
        TBOX_ERROR("CoarseFineInterpolationScheme:\n"
                   << "  the scheme does not fill " << centering << "-centered data" << std::endl);
    }

    Scheme d_scheme;
};

template <class Scheme, class... Args>
CoarseFineInterpolationScheme::CoarseFineInterpolationScheme(std::in_place_type_t<Scheme>, Args&&... args)
    : d_operations(std::make_shared<const Model<Scheme>>(std::forward<Args>(args)...))
{
    static_assert(detail::has_cell_coarse_fine_operations<Scheme>::value ||
                      detail::has_side_coarse_fine_operations<Scheme>::value,
                  "a coarse-fine_data interpolation scheme must provide the operations for cell or side data");
}
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_CoarseFineInterpolationScheme_inl
