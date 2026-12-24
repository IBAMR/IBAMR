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

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_CHKERRQ.h>
#include <ibtk/PETScSAMRAIVectorReal.h>

#include <petscvec.h>

#include <Box.h>
#include <BoxArray.h>
#include <CartesianGridGeometry.h>
#include <CellVariable.h>
#include <EdgeVariable.h>
#include <FaceVariable.h>
#include <IntVector.h>
#include <NodeVariable.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <ProcessorMapping.h>
#include <SAMRAIVectorReal.h>
#include <SideVariable.h>
#include <Variable.h>
#include <VariableContext.h>
#include <VariableDatabase.h>

#include <cmath>
#include <iomanip>
#include <utility>
#include <vector>

#include <ibtk/app_namespaces.h>

// Compute the L1 and L2 norms with VecNorm() of a PETSc vector that wraps a SAMRAI vector of cell, node, side, face, or
// edge data on a level with a single patch. Every value is 2, so the L1 norm is twice the number of values and the L2
// norm is twice its square root.
int
main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "petsc_vector_norms.log");
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        const Box<NDIM> domain_box = grid_geometry->getPhysicalDomain()[0];
        ProcessorMapping mapping(1);
        mapping.setProcessorAssignment(0, 0);
        hierarchy->makeNewPatchLevel(0, IntVector<NDIM>(1), BoxArray<NDIM>(domain_box), mapping);
        Pointer<PatchLevel<NDIM>> level = hierarchy->getPatchLevel(0);

        // The numbers of cells, nodes, sides (as many as faces), and edges of the patch.
        const IntVector<NDIM> n = domain_box.numberCells();
        int num_cells = 1, num_nodes = 1, num_sides = 0, num_edges = 0;
        for (int d = 0; d < NDIM; ++d)
        {
            num_cells *= n(d);
            num_nodes *= n(d) + 1;
            int sides = 1, edges = 1;
            for (int e = 0; e < NDIM; ++e)
            {
                sides *= (e == d ? n(e) + 1 : n(e));
                edges *= (e == d ? n(e) : n(e) + 1);
            }
            num_sides += sides;
            num_edges += edges;
        }

        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<VariableContext> ctx = var_db->getContext("ctx");
        const std::vector<std::pair<Pointer<Variable<NDIM>>, int>> vars = {
            { new CellVariable<NDIM, double>("cell"), num_cells },
            { new NodeVariable<NDIM, double>("node"), num_nodes },
            { new SideVariable<NDIM, double>("side"), num_sides },
            { new FaceVariable<NDIM, double>("face"), num_sides },
            { new EdgeVariable<NDIM, double>("edge"), num_edges }
        };
        const double value = 2.0;
        plog << std::setprecision(12);
        for (const auto& var_and_count : vars)
        {
            const Pointer<Variable<NDIM>>& var = var_and_count.first;
            const int num_values = var_and_count.second;
            const int idx = var_db->registerVariableAndContext(var, ctx);
            level->allocatePatchData(idx);
            Pointer<SAMRAIVectorReal<NDIM, double>> vec =
                new SAMRAIVectorReal<NDIM, double>(var->getName(), hierarchy, 0, 0);
            vec->addComponent(var, idx);
            vec->setToScalar(value, /*interior_only*/ false);

            Vec petsc_vec = PETScSAMRAIVectorReal::createPETScVector(vec);
            double l1_norm = 0.0, l2_norm = 0.0;
            PetscErrorCode ierr = VecNorm(petsc_vec, NORM_1, &l1_norm);
            IBTK_CHKERRQ(ierr);
            ierr = VecNorm(petsc_vec, NORM_2, &l2_norm);
            IBTK_CHKERRQ(ierr);
            PETScSAMRAIVectorReal::destroyPETScVector(petsc_vec);
            plog << var->getName() << " data: L1 norm = " << l1_norm << " (exact " << value * num_values
                 << "), L2 norm = " << l2_norm << " (exact " << value * std::sqrt(static_cast<double>(num_values))
                 << ")\n";
        }
    }
    return 0;
}
