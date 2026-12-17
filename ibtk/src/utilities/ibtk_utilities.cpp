// ---------------------------------------------------------------------
//
// Copyright (c) 2020 - 2026 by the IBAMR developers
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

#include <ibtk/CartCellDoubleCubicCoarsen.h>
#include <ibtk/CartSideDoubleCubicCoarsen.h>
#include <ibtk/CartSideDoubleRT0Coarsen.h>
#include <ibtk/CartSideDoubleRT0Refine.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/ibtk_utilities.h>

#include <tbox/ShutdownRegistry.h>

#include <Box.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellVariable.h>
#include <CoarsenOperator.h>
#include <IntVector.h>
#include <Patch.h>
#include <PatchLevel.h>
#include <Variable.h>
#include <VariableDatabase.h>

#include <algorithm>
#include <cmath>
#include <string>

#include <ibtk/app_namespaces.h>

namespace IBTK
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// The variable type and operator name that identify a geometry that has received the transfer operators. A geometry has
// an operator for CONSERVATIVE_COARSEN of cell data, so looking it up for a RegistrationVariable never fails, and it
// returns the RegistrationSentinel if the geometry has one.
const std::string REGISTRATION_OPERATOR_NAME = "CONSERVATIVE_COARSEN";

// A variable type that no other code can create, so only the registration check matches the sentinel.
class RegistrationVariable : public CellVariable<NDIM, double>
{
public:
    RegistrationVariable() : CellVariable<NDIM, double>("IBTK_TRANSFER_OPERATORS_REGISTRATION")
    {
    }
};

// Coarsen operator that matches only that variable type and name. The geometry owns it, so destroying the geometry also
// removes the record of its registration.
class RegistrationSentinel : public CoarsenOperator<NDIM>
{
public:
    bool findCoarsenOperator(const Pointer<Variable<NDIM>>& var, const std::string& op_name) const override
    {
        const Pointer<RegistrationVariable> registration_var = var;
        return !registration_var.isNull() && op_name == REGISTRATION_OPERATOR_NAME;
    }

    const std::string& getOperatorName() const override
    {
        return d_name;
    }

    int getOperatorPriority() const override
    {
        return 0;
    }

    IntVector<NDIM> getStencilWidth() const override
    {
        return IntVector<NDIM>(0);
    }

    void coarsen(Patch<NDIM>& /*coarse*/,
                 const Patch<NDIM>& /*fine*/,
                 int /*dst_component*/,
                 int /*src_component*/,
                 const Box<NDIM>& /*coarse_box*/,
                 const IntVector<NDIM>& /*ratio*/) const override
    {
    }

private:
    const std::string d_name = "REGISTRATION_SENTINEL";
};

// The variable that looks up the sentinel, created on first use and released at shutdown, before SAMRAI shuts down.
Pointer<Variable<NDIM>> s_registration_variable;

void
free_registration_variable()
{
    s_registration_variable.setNull();
} // free_registration_variable

// Whether the geometry has received the transfer operators.
bool
has_transfer_operators(const CartesianGridGeometry<NDIM>& geometry)
{
    if (s_registration_variable.isNull())
    {
        s_registration_variable = new RegistrationVariable();
        ShutdownRegistry::registerShutdownRoutine(free_registration_variable, 200);
    }
    Pointer<CoarsenOperator<NDIM>> op =
        geometry.lookupCoarsenOperator(s_registration_variable, REGISTRATION_OPERATOR_NAME);
    return dynamic_cast<const RegistrationSentinel*>(op.getPointer()) != nullptr;
}
} // namespace

/////////////////////////////// PUBLIC ///////////////////////////////////////

void
register_ibtk_transfer_operators(CartesianGridGeometry<NDIM>& geometry)
{
    if (has_transfer_operators(geometry))
    {
        return;
    }

    geometry.addSpatialCoarsenOperator(new CartCellDoubleCubicCoarsen());
    geometry.addSpatialCoarsenOperator(new CartSideDoubleCubicCoarsen());
    geometry.addSpatialCoarsenOperator(new CartSideDoubleRT0Coarsen());
    geometry.addSpatialRefineOperator(new CartSideDoubleRT0Refine());
    // The geometry searches operators from the most recently added, so the sentinel is found before the operators that
    // the geometry has by default. Add it last.
    geometry.addSpatialCoarsenOperator(new RegistrationSentinel());
} // register_ibtk_transfer_operators

double
get_min_patch_dx(const PatchLevel<NDIM>& patch_level)
{
    double result = std::numeric_limits<double>::max();

    // Some processors might not have any patches so its easier to just quit
    // after one loop operation than to check
    for (PatchLevel<NDIM>::Iterator p(patch_level); p; p++)
    {
        Pointer<Patch<NDIM>> patch = patch_level.getPatch(p());
        const Pointer<CartesianPatchGeometry<NDIM>> patch_geom = patch->getPatchGeometry();
        const double* const patch_dx = patch_geom->getDx();
        const double patch_dx_min = *std::min_element(patch_dx, patch_dx + NDIM);
        result = std::min(result, patch_dx_min);
        break; // all patches on the same level have the same dx values
    }

    result = IBTK_MPI::minReduction(result);

    return result;
} // get_min_patch_dx

double
wrap_into_periodic_interval(double x, const double x_lo, const double x_up)
{
    const double length = x_up - x_lo;
    if (!std::isfinite(x) || x + length == x || x - length == x)
    {
        TBOX_ERROR("wrap_into_periodic_interval():\n"
                   << "  cannot wrap the position " << x << " into the periodic interval [" << x_lo << ", " << x_up
                   << ")\n"
                   << "  the position must be finite and the period must change it\n");
    }
    // Reduce by whole periods once, so that the cost of the loops below does not depend on the distance.
    if (x < x_lo - length || x >= x_up + length)
    {
        x -= length * std::floor((x - x_lo) / length);
    }
    while (x < x_lo)
    {
        x += length;
    }
    while (x >= x_up)
    {
        x -= length;
    }
    // Shifting by the rounded period can leave x just below x_lo, e.g. x = x_up on [0.3, 3.0].
    return std::max(x, x_lo);
} // wrap_into_periodic_interval

namespace detail
{
bool
has_uniform_ghost_cell_width(const int patch_data_idx)
{
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    const IntVector<NDIM>& gcw = var_db->getPatchDescriptor()->getPatchDataFactory(patch_data_idx)->getGhostCellWidth();
    return gcw.min() == gcw.max();
} // has_uniform_ghost_cell_width
} // namespace detail
} // namespace IBTK
