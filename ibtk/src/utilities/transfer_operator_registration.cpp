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

/////////////////////////////// INCLUDES /////////////////////////////////////

#include <ibtk/CartCellDoubleCubicCoarsen.h>
#include <ibtk/CartSideDoubleCubicCoarsen.h>
#include <ibtk/CartSideDoubleRT0Coarsen.h>
#include <ibtk/CartSideDoubleRT0Refine.h>
#include <ibtk/private/transfer_operator_registration.h>

#include <CartesianGridGeometry.h>
#include <CoarsenOperator.h>
#include <IntVector.h>
#include <OuterfaceVariable.h>
#include <Patch.h>
#include <Variable.h>
#include <VariableDatabase.h>

#include <string>

#include <ibtk/app_namespaces.h>

namespace IBTK
{
namespace detail
{
/////////////////////////////// STATIC ///////////////////////////////////////

namespace
{
// The variable type and operator name that identify a geometry that has received the transfer operators. Every
// CartesianGridGeometry has a CONSERVATIVE_COARSEN operator for outer-face data of double values by default, so
// looking it up for a RegistrationVariable never fails, and it returns the RegistrationSentinel if the geometry has
// one. The geometry searches its operators from the most recently added, so a CONSERVATIVE_COARSEN operator for
// outer-face data of double values that is added after the sentinel hides it. The transfer operators are then
// registered again, but no lookup returns a wrong operator.
const std::string REGISTRATION_OPERATOR_NAME = "CONSERVATIVE_COARSEN";
const std::string REGISTRATION_VARIABLE_NAME = "IBTK_TRANSFER_OPERATORS_REGISTRATION";

// A variable type that no other code can create, so only the registration check matches the sentinel. It is never
// allocated.
class RegistrationVariable : public OuterfaceVariable<NDIM, double>
{
public:
    RegistrationVariable() : OuterfaceVariable<NDIM, double>(REGISTRATION_VARIABLE_NAME)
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

// Whether the geometry has received the transfer operators.
bool
has_transfer_operators(const CartesianGridGeometry<NDIM>& geometry)
{
    // The variable database keeps the one variable that looks up the sentinel. Creating a variable for each lookup
    // instead would give each one a new instance number, which SAMRAI never reuses and by which it sizes its tables.
    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<Variable<NDIM>> registration_var = var_db->getVariable(REGISTRATION_VARIABLE_NAME);
    if (registration_var.isNull())
    {
        registration_var = new RegistrationVariable();
        var_db->addVariable(registration_var);
    }
    Pointer<CoarsenOperator<NDIM>> op = geometry.lookupCoarsenOperator(registration_var, REGISTRATION_OPERATOR_NAME);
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
} // namespace detail
} // namespace IBTK

//////////////////////////////////////////////////////////////////////////////
