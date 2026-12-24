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

#ifndef included_IBTK_private_PhysicalBoundaryScheme_inl
#define included_IBTK_private_PhysicalBoundaryScheme_inl

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/config.h>

#include <ibtk/PhysicalBoundaryScheme.h>

#include <tbox/Utilities.h>

#include <memory>
#include <string>
#include <type_traits>
#include <utility>

/////////////////////////////// CLASS DEFINITION /////////////////////////////

namespace IBTK
{
namespace detail
{
template <class Scheme, class = void>
struct has_physical_boundary_scheme_members : std::false_type
{
};

template <class Scheme>
struct has_physical_boundary_scheme_members<
    Scheme,
    std::void_t<decltype(std::declval<const Scheme&>().name()),
                decltype(std::declval<const Scheme&>().widths(std::declval<int>(), std::declval<int>())),
                decltype(std::declval<const Scheme&>().usesCoefficients())>> : std::true_type
{
};

// Detect complete() and compose() for data D, which is cell-, edge-, face-, or node-centered.
template <class Scheme, class D, class = void>
struct has_data_physical_boundary_operations : std::false_type
{
};

template <class Scheme, class D>
struct has_data_physical_boundary_operations<
    Scheme,
    D,
    std::void_t<decltype(std::declval<const Scheme&>().complete(std::declval<const BoundaryConditionCoefficients*>(),
                                                                std::declval<D&>(),
                                                                std::declval<int>(),
                                                                std::declval<const PhysicalBoundaryFillBox&>())),
                decltype(std::declval<const Scheme&>().compose(std::declval<D&>(),
                                                               std::declval<int>(),
                                                               std::declval<const PhysicalBoundaryFillBox&>()))>>
    : std::true_type
{
};

template <class Scheme, class = void>
struct has_side_physical_boundary_operations : std::false_type
{
};

template <class Scheme>
struct has_side_physical_boundary_operations<
    Scheme,
    std::void_t<decltype(std::declval<const Scheme&>().complete(std::declval<const BoundaryConditionCoefficients*>(),
                                                                std::declval<SAMRAI::pdat::SideData<NDIM, double>&>(),
                                                                std::declval<int>(),
                                                                std::declval<int>(),
                                                                std::declval<const PhysicalBoundaryFillBox&>())),
                decltype(std::declval<const Scheme&>().compose(std::declval<SAMRAI::pdat::SideData<NDIM, double>&>(),
                                                               std::declval<int>(),
                                                               std::declval<const PhysicalBoundaryFillBox&>()))>>
    : std::true_type
{
};

template <class Scheme>
using has_cell_physical_boundary_operations =
    has_data_physical_boundary_operations<Scheme, SAMRAI::pdat::CellData<NDIM, double>>;

template <class Scheme>
using has_edge_physical_boundary_operations =
    has_data_physical_boundary_operations<Scheme, SAMRAI::pdat::EdgeData<NDIM, double>>;

template <class Scheme>
using has_face_physical_boundary_operations =
    has_data_physical_boundary_operations<Scheme, SAMRAI::pdat::FaceData<NDIM, double>>;

template <class Scheme>
using has_node_physical_boundary_operations =
    has_data_physical_boundary_operations<Scheme, SAMRAI::pdat::NodeData<NDIM, double>>;

template <class Scheme, class = void>
struct has_cell_physical_boundary_transpose : std::false_type
{
};

template <class Scheme>
struct has_cell_physical_boundary_transpose<
    Scheme,
    std::void_t<
        decltype(std::declval<const Scheme&>().completeTranspose(std::declval<const BoundaryConditionCoefficients*>(),
                                                                 std::declval<SAMRAI::pdat::CellData<NDIM, double>&>(),
                                                                 std::declval<int>(),
                                                                 std::declval<const PhysicalBoundaryFillBox&>())),
        decltype(std::declval<const Scheme&>().composeTranspose(std::declval<SAMRAI::pdat::CellData<NDIM, double>&>(),
                                                                std::declval<int>(),
                                                                std::declval<const PhysicalBoundaryFillBox&>()))>>
    : std::true_type
{
};

template <class Scheme, class = void>
struct has_side_physical_boundary_transpose : std::false_type
{
};

template <class Scheme>
struct has_side_physical_boundary_transpose<
    Scheme,
    std::void_t<
        decltype(std::declval<const Scheme&>().completeTranspose(std::declval<const BoundaryConditionCoefficients*>(),
                                                                 std::declval<SAMRAI::pdat::SideData<NDIM, double>&>(),
                                                                 std::declval<int>(),
                                                                 std::declval<int>(),
                                                                 std::declval<const PhysicalBoundaryFillBox&>())),
        decltype(std::declval<const Scheme&>().composeTranspose(std::declval<SAMRAI::pdat::SideData<NDIM, double>&>(),
                                                                std::declval<int>(),
                                                                std::declval<const PhysicalBoundaryFillBox&>()))>>
    : std::true_type
{
};

template <class Scheme, class = void>
struct has_physical_boundary_ghost_value_weights : std::false_type
{
};

template <class Scheme>
struct has_physical_boundary_ghost_value_weights<
    Scheme,
    std::void_t<decltype(std::declval<const Scheme&>().ghostValueWeights(std::declval<double>(),
                                                                         std::declval<double>(),
                                                                         std::declval<double>(),
                                                                         std::declval<int>()))>> : std::true_type
{
};
} // namespace detail

class PhysicalBoundaryScheme::Operations
{
public:
    virtual ~Operations() = default;

    virtual std::string name() const = 0;

    virtual PhysicalBoundaryStencilWidths widths(int smallest_ghost_width, int largest_ghost_width) const = 0;

    virtual bool usesCoefficients() const = 0;

    virtual bool hasTranspose() const = 0;

    virtual GhostValueWeights ghostValueWeights(double a, double b, double dx, int ghost_layer) const = 0;

    virtual void complete(const BoundaryConditionCoefficients* coefficients,
                          SAMRAI::pdat::CellData<NDIM, double>& data,
                          int depth,
                          const PhysicalBoundaryFillBox& boundary_fill_box) const = 0;

    virtual void complete(const BoundaryConditionCoefficients* coefficients,
                          SAMRAI::pdat::SideData<NDIM, double>& data,
                          int depth,
                          int data_axis,
                          const PhysicalBoundaryFillBox& boundary_fill_box) const = 0;

    virtual void complete(const BoundaryConditionCoefficients* coefficients,
                          SAMRAI::pdat::EdgeData<NDIM, double>& data,
                          int depth,
                          const PhysicalBoundaryFillBox& boundary_fill_box) const = 0;

    virtual void complete(const BoundaryConditionCoefficients* coefficients,
                          SAMRAI::pdat::FaceData<NDIM, double>& data,
                          int depth,
                          const PhysicalBoundaryFillBox& boundary_fill_box) const = 0;

    virtual void complete(const BoundaryConditionCoefficients* coefficients,
                          SAMRAI::pdat::NodeData<NDIM, double>& data,
                          int depth,
                          const PhysicalBoundaryFillBox& boundary_fill_box) const = 0;

    virtual void compose(SAMRAI::pdat::CellData<NDIM, double>& data,
                         int depth,
                         const PhysicalBoundaryFillBox& boundary_fill_box) const = 0;

    virtual void compose(SAMRAI::pdat::SideData<NDIM, double>& data,
                         int depth,
                         const PhysicalBoundaryFillBox& boundary_fill_box) const = 0;

    virtual void compose(SAMRAI::pdat::EdgeData<NDIM, double>& data,
                         int depth,
                         const PhysicalBoundaryFillBox& boundary_fill_box) const = 0;

    virtual void compose(SAMRAI::pdat::FaceData<NDIM, double>& data,
                         int depth,
                         const PhysicalBoundaryFillBox& boundary_fill_box) const = 0;

    virtual void compose(SAMRAI::pdat::NodeData<NDIM, double>& data,
                         int depth,
                         const PhysicalBoundaryFillBox& boundary_fill_box) const = 0;

    virtual void completeTranspose(const BoundaryConditionCoefficients* coefficients,
                                   SAMRAI::pdat::CellData<NDIM, double>& data,
                                   int depth,
                                   const PhysicalBoundaryFillBox& boundary_fill_box) const = 0;

    virtual void completeTranspose(const BoundaryConditionCoefficients* coefficients,
                                   SAMRAI::pdat::SideData<NDIM, double>& data,
                                   int depth,
                                   int data_axis,
                                   const PhysicalBoundaryFillBox& boundary_fill_box) const = 0;

    virtual void composeTranspose(SAMRAI::pdat::CellData<NDIM, double>& data,
                                  int depth,
                                  const PhysicalBoundaryFillBox& boundary_fill_box) const = 0;

    virtual void composeTranspose(SAMRAI::pdat::SideData<NDIM, double>& data,
                                  int depth,
                                  const PhysicalBoundaryFillBox& boundary_fill_box) const = 0;
};

template <class Scheme>
class PhysicalBoundaryScheme::Model final : public PhysicalBoundaryScheme::Operations
{
public:
    template <class... Args>
    explicit Model(Args&&... args) : d_scheme(std::forward<Args>(args)...)
    {
    }

    std::string name() const override
    {
        return d_scheme.name();
    }

    PhysicalBoundaryStencilWidths widths(int smallest_ghost_width, int largest_ghost_width) const override
    {
        return d_scheme.widths(smallest_ghost_width, largest_ghost_width);
    }

    bool usesCoefficients() const override
    {
        return d_scheme.usesCoefficients();
    }

    bool hasTranspose() const override
    {
        return detail::has_cell_physical_boundary_transpose<Scheme>::value &&
               detail::has_side_physical_boundary_transpose<Scheme>::value;
    }

    void complete(const BoundaryConditionCoefficients* coefficients,
                  SAMRAI::pdat::CellData<NDIM, double>& data,
                  int depth,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_cell_physical_boundary_operations<Scheme>::value)
        {
            d_scheme.complete(coefficients, data, depth, boundary_fill_box);
        }
        else
        {
            unsupported("the operations for cell-centered data");
        }
    }

    void complete(const BoundaryConditionCoefficients* coefficients,
                  SAMRAI::pdat::SideData<NDIM, double>& data,
                  int depth,
                  int data_axis,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_side_physical_boundary_operations<Scheme>::value)
        {
            d_scheme.complete(coefficients, data, depth, data_axis, boundary_fill_box);
        }
        else
        {
            unsupported("the operations for side-centered data");
        }
    }

    void complete(const BoundaryConditionCoefficients* coefficients,
                  SAMRAI::pdat::EdgeData<NDIM, double>& data,
                  int depth,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_edge_physical_boundary_operations<Scheme>::value)
        {
            d_scheme.complete(coefficients, data, depth, boundary_fill_box);
        }
        else
        {
            unsupported("the operations for edge-centered data");
        }
    }

    void complete(const BoundaryConditionCoefficients* coefficients,
                  SAMRAI::pdat::FaceData<NDIM, double>& data,
                  int depth,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_face_physical_boundary_operations<Scheme>::value)
        {
            d_scheme.complete(coefficients, data, depth, boundary_fill_box);
        }
        else
        {
            unsupported("the operations for face-centered data");
        }
    }

    void complete(const BoundaryConditionCoefficients* coefficients,
                  SAMRAI::pdat::NodeData<NDIM, double>& data,
                  int depth,
                  const PhysicalBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_node_physical_boundary_operations<Scheme>::value)
        {
            d_scheme.complete(coefficients, data, depth, boundary_fill_box);
        }
        else
        {
            unsupported("the operations for node-centered data");
        }
    }

    void compose(SAMRAI::pdat::CellData<NDIM, double>& data,
                 int depth,
                 const PhysicalBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_cell_physical_boundary_operations<Scheme>::value)
        {
            d_scheme.compose(data, depth, boundary_fill_box);
        }
        else
        {
            unsupported("the operations for cell-centered data");
        }
    }

    void compose(SAMRAI::pdat::SideData<NDIM, double>& data,
                 int depth,
                 const PhysicalBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_side_physical_boundary_operations<Scheme>::value)
        {
            d_scheme.compose(data, depth, boundary_fill_box);
        }
        else
        {
            unsupported("the operations for side-centered data");
        }
    }

    void compose(SAMRAI::pdat::EdgeData<NDIM, double>& data,
                 int depth,
                 const PhysicalBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_edge_physical_boundary_operations<Scheme>::value)
        {
            d_scheme.compose(data, depth, boundary_fill_box);
        }
        else
        {
            unsupported("the operations for edge-centered data");
        }
    }

    void compose(SAMRAI::pdat::FaceData<NDIM, double>& data,
                 int depth,
                 const PhysicalBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_face_physical_boundary_operations<Scheme>::value)
        {
            d_scheme.compose(data, depth, boundary_fill_box);
        }
        else
        {
            unsupported("the operations for face-centered data");
        }
    }

    void compose(SAMRAI::pdat::NodeData<NDIM, double>& data,
                 int depth,
                 const PhysicalBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_node_physical_boundary_operations<Scheme>::value)
        {
            d_scheme.compose(data, depth, boundary_fill_box);
        }
        else
        {
            unsupported("the operations for node-centered data");
        }
    }

    void completeTranspose(const BoundaryConditionCoefficients* coefficients,
                           SAMRAI::pdat::CellData<NDIM, double>& data,
                           int depth,
                           const PhysicalBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_cell_physical_boundary_transpose<Scheme>::value)
        {
            d_scheme.completeTranspose(coefficients, data, depth, boundary_fill_box);
        }
        else
        {
            unsupported("the transposes for cell-centered data");
        }
    }

    void completeTranspose(const BoundaryConditionCoefficients* coefficients,
                           SAMRAI::pdat::SideData<NDIM, double>& data,
                           int depth,
                           int data_axis,
                           const PhysicalBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_side_physical_boundary_transpose<Scheme>::value)
        {
            d_scheme.completeTranspose(coefficients, data, depth, data_axis, boundary_fill_box);
        }
        else
        {
            unsupported("the transposes for side-centered data");
        }
    }

    void composeTranspose(SAMRAI::pdat::CellData<NDIM, double>& data,
                          int depth,
                          const PhysicalBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_cell_physical_boundary_transpose<Scheme>::value)
        {
            d_scheme.composeTranspose(data, depth, boundary_fill_box);
        }
        else
        {
            unsupported("the transposes for cell-centered data");
        }
    }

    void composeTranspose(SAMRAI::pdat::SideData<NDIM, double>& data,
                          int depth,
                          const PhysicalBoundaryFillBox& boundary_fill_box) const override
    {
        if constexpr (detail::has_side_physical_boundary_transpose<Scheme>::value)
        {
            d_scheme.composeTranspose(data, depth, boundary_fill_box);
        }
        else
        {
            unsupported("the transposes for side-centered data");
        }
    }

    GhostValueWeights ghostValueWeights(double a, double b, double dx, int ghost_layer) const override
    {
        if constexpr (detail::has_physical_boundary_ghost_value_weights<Scheme>::value)
        {
            return d_scheme.ghostValueWeights(a, b, dx, ghost_layer);
        }
        else
        {
            unsupported("ghostValueWeights()");
            return {};
        }
    }

private:
    static void unsupported(const char* operations)
    {
        TBOX_ERROR("PhysicalBoundaryScheme:\n"
                   << "  the scheme does not provide " << operations << "\n");
    }

    Scheme d_scheme;
};

template <class Scheme, class... Args>
PhysicalBoundaryScheme::PhysicalBoundaryScheme(std::in_place_type_t<Scheme>, Args&&... args)
    : d_operations(std::make_shared<const Model<Scheme>>(std::forward<Args>(args)...))
{
    static_assert(detail::has_physical_boundary_scheme_members<Scheme>::value,
                  "a physical boundary scheme must provide name(), widths(), and usesCoefficients()");
    static_assert(detail::has_cell_physical_boundary_operations<Scheme>::value ||
                      detail::has_side_physical_boundary_operations<Scheme>::value ||
                      detail::has_edge_physical_boundary_operations<Scheme>::value ||
                      detail::has_face_physical_boundary_operations<Scheme>::value ||
                      detail::has_node_physical_boundary_operations<Scheme>::value,
                  "a physical boundary scheme must provide the operations for at least one centering");
}
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////

#endif // #ifndef included_IBTK_private_PhysicalBoundaryScheme_inl
