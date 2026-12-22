// ---------------------------------------------------------------------
//
// Copyright (c) 2019 - 2026 by the IBAMR developers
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
#include <ibtk/CCLaplaceOperator.h>
#include <ibtk/CoarseFineInterpolationScheme.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_CHKERRQ.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/PETScSAMRAIVectorReal.h>
#include <ibtk/SAMRAIScopedVectorCopy.h>
#include <ibtk/SAMRAIScopedVectorDuplicate.h>
#include <ibtk/muParserCartGridFunction.h>

#include <petscvec.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <GriddingAlgorithm.h>
#include <LoadBalancer.h>
#include <StandardTagAndInitialize.h>

#include <algorithm>
#include <array>
#include <string>
#include <utility>

#include "../tests.h"

#include <ibtk/app_namespaces.h>

namespace
{
// Compare PETSc vector operations applied to wrapped SAMRAI vectors to the
// corresponding SAMRAI vector operations. Coefficients that differ from +/-1 by
// less than sqrt(machine epsilon) must be applied exactly, not as +/-1.
void
check_petsc_vector_ops(SAMRAIVectorReal<NDIM, double>& u_vec, SAMRAIVectorReal<NDIM, double>& f_vec)
{
    SAMRAIScopedVectorDuplicate<double> x_vec(u_vec);
    SAMRAIScopedVectorDuplicate<double> z_vec(f_vec);
    SAMRAIScopedVectorDuplicate<double> y_vec(f_vec);
    SAMRAIScopedVectorDuplicate<double> w_vec(f_vec);
    SAMRAIScopedVectorDuplicate<double> r_vec(f_vec);
    SAMRAIScopedVectorDuplicate<double> e_vec(f_vec);
    Pointer<SAMRAIVectorReal<NDIM, double>> x = x_vec;
    Pointer<SAMRAIVectorReal<NDIM, double>> z = z_vec;
    Pointer<SAMRAIVectorReal<NDIM, double>> y = y_vec;
    Pointer<SAMRAIVectorReal<NDIM, double>> w = w_vec;
    Pointer<SAMRAIVectorReal<NDIM, double>> r = r_vec;
    Pointer<SAMRAIVectorReal<NDIM, double>> e = e_vec;
    x->copyVector(Pointer<SAMRAIVectorReal<NDIM, double>>(&u_vec, false), false);
    z->copyVector(Pointer<SAMRAIVectorReal<NDIM, double>>(&f_vec, false), false);
    const double x_norm = x->maxNorm();
    const double z_norm = z->maxNorm();

    Vec x_petsc = PETScSAMRAIVectorReal::createPETScVector(x);
    Vec z_petsc = PETScSAMRAIVectorReal::createPETScVector(z);
    Vec y_petsc = PETScSAMRAIVectorReal::createPETScVector(y);
    Vec w_petsc = PETScSAMRAIVectorReal::createPETScVector(w);
    std::array<Vec, 2> maxpy_vecs = { x_petsc, z_petsc };

    // Report the error in the PETSc result relative to the operand that is
    // multiplied by the coefficient under test.
    const auto report = [&](const std::string& op,
                            const std::string& coef_name,
                            const Pointer<SAMRAIVectorReal<NDIM, double>>& result,
                            const double operand_norm)
    {
        e->subtract(result, r);
        plog << op << " with coefficient " << coef_name << ": relative error = " << e->maxNorm() / operand_norm << "\n";
    };

    const double delta = 1.0e-8;
    const std::array<std::pair<std::string, double>, 4> coefs = {
        { { "1", 1.0 }, { "-1", -1.0 }, { "1 + delta", 1.0 + delta }, { "-(1 - delta)", -(1.0 - delta) } }
    };
    PetscErrorCode ierr;
    for (const auto& coef : coefs)
    {
        const std::string& name = coef.first;
        const double c = coef.second;
        const std::array<double, 2> maxpy_coefs = { c, c };

        // y = y + c*x
        y->copyVector(z, false);
        r->linearSum(c, x, 1.0, z);
        ierr = VecAXPY(y_petsc, c, x_petsc);
        IBTK_CHKERRQ(ierr);
        report("VecAXPY", name, y, x_norm);

        // y = c*x + 2*y
        y->copyVector(z, false);
        r->linearSum(c, x, 2.0, z);
        ierr = VecAXPBY(y_petsc, c, 2.0, x_petsc);
        IBTK_CHKERRQ(ierr);
        report("VecAXPBY (alpha)", name, y, x_norm);

        // y = 2*x + c*y
        y->copyVector(z, false);
        r->linearSum(2.0, x, c, z);
        ierr = VecAXPBY(y_petsc, 2.0, c, x_petsc);
        IBTK_CHKERRQ(ierr);
        report("VecAXPBY (beta)", name, y, z_norm);

        // y = y + c*x + c*z
        y->copyVector(z, false);
        r->linearSum(c, x, 1.0, z);
        r->axpy(c, z, r);
        ierr = VecMAXPY(y_petsc, 2, maxpy_coefs.data(), maxpy_vecs.data());
        IBTK_CHKERRQ(ierr);
        report("VecMAXPY", name, y, std::max(x_norm, z_norm));

        // y = x + c*y
        y->copyVector(z, false);
        r->linearSum(1.0, x, c, z);
        ierr = VecAYPX(y_petsc, c, x_petsc);
        IBTK_CHKERRQ(ierr);
        report("VecAYPX", name, y, z_norm);

        // w = c*x + y
        y->copyVector(z, false);
        r->linearSum(c, x, 1.0, z);
        ierr = VecWAXPY(w_petsc, c, x_petsc, y_petsc);
        IBTK_CHKERRQ(ierr);
        report("VecWAXPY", name, w, x_norm);
    }

    PETScSAMRAIVectorReal::destroyPETScVector(x_petsc);
    PETScSAMRAIVectorReal::destroyPETScVector(z_petsc);
    PETScSAMRAIVectorReal::destroyPETScVector(y_petsc);
    PETScSAMRAIVectorReal::destroyPETScVector(w_petsc);
}
} // namespace

/*******************************************************************************
 * For each run, the input filename must be given on the command line.  In all *
 * cases, the command line is:                                                 *
 *                                                                             *
 *    executable <input file name>                                             *
 *                                                                             *
 *******************************************************************************/
int
main(int argc, char* argv[])
{
    // Initialize IBAMR and libraries. Deinitialization is handled by this object as well.
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);

    // prevent a warning about timer initializations
    TimerManager::createManager(nullptr);
    {
        // Parse command line options, set some standard options from the input
        // file, and enable file logging.
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "cc_laplace.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();
        const bool test_copied_vector = input_db->getBoolWithDefault("test_copied_vector", false);
        const bool test_duplicated_vector = input_db->getBoolWithDefault("test_duplicated_vector", false);
        const bool test_standard_vector = !test_copied_vector && !test_duplicated_vector;
        const bool test_petsc_vector_ops = input_db->getBoolWithDefault("test_petsc_vector_ops", false);

        // Create major algorithm and data objects that comprise the
        // application. These objects are configured from the input
        // database. Nearly all SAMRAI applications (at least those in IBAMR)
        // start by setting up the same half-dozen objects.
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        Pointer<StandardTagAndInitialize<NDIM>> error_detector = new StandardTagAndInitialize<NDIM>(
            "StandardTagAndInitialize", nullptr, app_initializer->getComponentDatabase("StandardTagAndInitialize"));
        Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
        Pointer<LoadBalancer<NDIM>> load_balancer =
            new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
        Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm =
            new GriddingAlgorithm<NDIM>("GriddingAlgorithm",
                                        app_initializer->getComponentDatabase("GriddingAlgorithm"),
                                        error_detector,
                                        box_generator,
                                        load_balancer);

        // Create variables and register them with the variable database.
        VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
        Pointer<VariableContext> ctx = var_db->getContext("context");

        // We create a variable for every vector we ultimately declare,
        // instead of creating and then cloning vectors. The rationale for
        // this is given below.
        Pointer<CellVariable<NDIM, double>> u_cc_var = new CellVariable<NDIM, double>("u_cc");
        Pointer<CellVariable<NDIM, double>> f_cc_var = new CellVariable<NDIM, double>("f_cc");
        Pointer<CellVariable<NDIM, double>> e_cc_var = new CellVariable<NDIM, double>("e_cc");
        Pointer<CellVariable<NDIM, double>> f_approx_cc_var = new CellVariable<NDIM, double>("f_approx_cc");

        // Internally, SAMRAI keeps track of variables (and their
        // corresponding vectors, data, etc.) by converting them to
        // indices. Here we get the indices after notifying the variable
        // database about them.
        const int u_cc_idx = var_db->registerVariableAndContext(u_cc_var, ctx, IntVector<NDIM>(1));
        const int f_cc_idx = var_db->registerVariableAndContext(f_cc_var, ctx, IntVector<NDIM>(1));
        const int e_cc_idx = var_db->registerVariableAndContext(e_cc_var, ctx, IntVector<NDIM>(1));
        const int f_approx_cc_idx = var_db->registerVariableAndContext(f_approx_cc_var, ctx, IntVector<NDIM>(1));

        gridding_algorithm->makeCoarsestLevel(patch_hierarchy, 0.0);
        const int tag_buffer = std::numeric_limits<int>::max();
        int level_number = 0;
        while ((gridding_algorithm->levelCanBeRefined(level_number)))
        {
            gridding_algorithm->makeFinerLevel(patch_hierarchy, 0.0, 0.0, tag_buffer);
            ++level_number;
        }

        const int finest_level = patch_hierarchy->getFinestLevelNumber();

        // Allocate data for each variable on each level of the patch
        // hierarchy.
        for (int ln = 0; ln <= finest_level; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            level->allocatePatchData(u_cc_idx, 0.0);
            level->allocatePatchData(f_cc_idx, 0.0);
            level->allocatePatchData(e_cc_idx, 0.0);
            level->allocatePatchData(f_approx_cc_idx, 0.0);
        }

        // By default, the norms defined on SAMRAI vectors are vectors in R^n:
        // however, in IBAMR we almost always want to use a norm that
        // corresponds to a numerical quadrature. To do this we have to
        // associate each vector with a set of cell-centered volumes. Rather
        // than set this up manually, we rely on an IBTK utility class that
        // computes this (as well as many other things!). These values are
        // known as `cell weights' in this context, so we get the ID of the
        // associated data by asking for that. Behind the scenes
        // HierarchyMathOps sets up the necessary cell-centered variables and
        // registers them with the usual SAMRAI objects: all we need to do is
        // ask for the ID. Due to the way SAMRAI works these calls must occur
        HierarchyMathOps hier_math_ops("hier_math_ops", patch_hierarchy);
        const int cv_cc_idx = hier_math_ops.getCellWeightPatchDescriptorIndex();

        // SAMRAI patches do not store data as a single contiguous arrays;
        // instead, each hierarchy contains several contiguous arrays. Hence,
        // to do linear algebra, we rely on SAMRAI's own vector class which
        // understands these relationships. We begin by initializing each
        // vector with the patch hierarchy:
        SAMRAIVectorReal<NDIM, double> u_vec("u", patch_hierarchy, 0, finest_level);
        SAMRAIVectorReal<NDIM, double> f_vec("f", patch_hierarchy, 0, finest_level);
        SAMRAIVectorReal<NDIM, double> f_standard("f_approx", patch_hierarchy, 0, finest_level);

        f_vec.addComponent(f_cc_var, f_cc_idx, cv_cc_idx);
        SAMRAIScopedVectorDuplicate<double> f_duplicated(f_vec);
        SAMRAIScopedVectorCopy<double> f_copied(f_vec);
        SAMRAIVectorReal<NDIM, double>* f_approx_vec_ptr = nullptr;

        if (test_copied_vector)
        {
            f_approx_vec_ptr = &static_cast<SAMRAIVectorReal<NDIM, double>&>(f_copied);
        }
        else if (test_duplicated_vector)
        {
            f_approx_vec_ptr = &static_cast<SAMRAIVectorReal<NDIM, double>&>(f_duplicated);
        }
        else if (test_standard_vector)
        {
            f_standard.addComponent(f_approx_cc_var, f_approx_cc_idx, cv_cc_idx);
            f_approx_vec_ptr = &f_standard;
        }
        else
        {
            TBOX_ERROR("unknown test configuration - should be copied, duplicated, or standard");
        }

        SAMRAIVectorReal<NDIM, double> e_vec("e", patch_hierarchy, 0, finest_level);

        u_vec.addComponent(u_cc_var, u_cc_idx, cv_cc_idx);
        e_vec.addComponent(e_cc_var, e_cc_idx, cv_cc_idx);

        u_vec.setToScalar(0.0, false);
        f_vec.setToScalar(0.0, false);
        if (!test_duplicated_vector)
        {
            f_approx_vec_ptr->setToScalar(0.0, false);
        }
        e_vec.setToScalar(0.0, false);

        // Next, we use functions defined with muParser to set up the right
        // hand side and solution. These functions are read from the input
        // database and can be changed without recompiling.
        {
            muParserCartGridFunction u_fcn("u", app_initializer->getComponentDatabase("u"), grid_geometry);
            muParserCartGridFunction f_fcn("f", app_initializer->getComponentDatabase("f"), grid_geometry);

            u_fcn.setDataOnPatchHierarchy(u_cc_idx, u_cc_var, patch_hierarchy, 0.0);
            f_fcn.setDataOnPatchHierarchy(f_cc_idx, f_cc_var, patch_hierarchy, 0.0);
        }

        if (test_petsc_vector_ops) check_petsc_vector_ops(u_vec, f_vec);

        // Compute -L*u + C*u = f.
        PoissonSpecifications poisson_spec("poisson_spec");
        poisson_spec.setCConstant(input_db->getDoubleWithDefault("C", 0.0));
        poisson_spec.setDConstant(-1.0);
        RobinBcCoefStrategy<NDIM>* bc_coef = nullptr;
        Pointer<Database> laplace_db =
            input_db->isDatabase("CCLaplaceOperator") ? input_db->getDatabase("CCLaplaceOperator") : nullptr;
        CCLaplaceOperator laplace_op("laplace op", laplace_db);
        laplace_op.setPoissonSpecifications(poisson_spec);
        laplace_op.setPhysicalBcCoef(bc_coef);
        if (input_db->isDatabase("test") &&
            input_db->getDatabase("test")->getBoolWithDefault("refine_operator_only_cf_scheme", false))
        {
            laplace_op.setCoarseFineInterpolationScheme(make_refine_operator_only_coarse_fine_interpolation_scheme());
        }
        laplace_op.initializeOperatorState(u_vec, f_vec);
        if (test_copied_vector)
        {
            laplace_op.apply(u_vec, f_copied);
        }
        else if (test_duplicated_vector)
        {
            laplace_op.apply(u_vec, f_duplicated);
        }
        else
        {
            laplace_op.apply(u_vec, f_standard);
        }

        // Compute error and print error norms. Here we create temporary smart
        // pointers that will not delete the underlying object since the
        // second argument to the constructor is false.
        if (test_copied_vector)
        {
            e_vec.subtract(Pointer<SAMRAIVectorReal<NDIM, double>>(&f_vec, false), f_copied);
        }
        else if (test_duplicated_vector)
        {
            e_vec.subtract(Pointer<SAMRAIVectorReal<NDIM, double>>(&f_vec, false), f_duplicated);
        }
        else
        {
            e_vec.subtract(Pointer<SAMRAIVectorReal<NDIM, double>>(&f_vec, false),
                           Pointer<SAMRAIVectorReal<NDIM, double>>(&f_standard, false));
        }
        const double max_norm = e_vec.maxNorm();
        const double l2_norm = e_vec.L2Norm();
        const double l1_norm = e_vec.L1Norm();

        plog << "|e|_oo = " << max_norm << "\n";
        plog << "|e|_2  = " << l2_norm << "\n";
        plog << "|e|_1  = " << l1_norm << "\n";

        {
            std::ostringstream out;
            for (int ln = 0; ln <= finest_level; ++ln)
            {
                tbox::Pointer<hier::PatchLevel<NDIM>> patch_level = patch_hierarchy->getPatchLevel(ln);
                out << std::setprecision(20);
                out << "rank: " << IBTK_MPI::getRank() << " level: " << ln << " boxes:\n";
                for (typename hier::PatchLevel<NDIM>::Iterator p(patch_level); p; p++)
                {
                    const hier::Box<NDIM> box = patch_level->getPatch(p())->getBox();
                    Pointer<CartesianPatchGeometry<NDIM>> patch_geometry =
                        patch_level->getPatch(p())->getPatchGeometry();
                    out << "  " << box << '\n';

                    out << "  x_lo = ";
                    for (int d = 0; d < NDIM - 1; ++d) out << patch_geometry->getXLower()[d] << ", ";
                    out << patch_geometry->getXLower()[NDIM - 1] << std::endl;

                    out << "  x_up = ";
                    for (int d = 0; d < NDIM - 1; ++d) out << patch_geometry->getXUpper()[d] << ", ";
                    out << patch_geometry->getXUpper()[NDIM - 1] << std::endl;

                    out << "  dx   = ";
                    for (int d = 0; d < NDIM - 1; ++d) out << patch_geometry->getDx()[d] << ", ";
                    out << patch_geometry->getDx()[NDIM - 1] << std::endl;
                }

                if (ln != finest_level) out << std::endl;
            }
            print_strings_on_plog_0(out.str());
        }

        // Finally, we clean up the output by setting error values on patches
        // on coarser levels which are covered by finer levels to zero.
        for (int ln = 0; ln < finest_level; ++ln)
        {
            Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
            Pointer<PatchLevel<NDIM>> next_finer_level = patch_hierarchy->getPatchLevel(ln + 1);
            BoxArray<NDIM> refined_region_boxes = next_finer_level->getBoxes();
            refined_region_boxes.coarsen(next_finer_level->getRatioToCoarserLevel());
            for (PatchLevel<NDIM>::Iterator p(level); p; p++)
            {
                const Patch<NDIM>& patch = *level->getPatch(p());
                const Box<NDIM>& patch_box = patch.getBox();
                Pointer<CellData<NDIM, double>> e_cc_data = patch.getPatchData(e_cc_idx);
                for (int i = 0; i < refined_region_boxes.getNumberOfBoxes(); ++i)
                {
                    const Box<NDIM>& refined_box = refined_region_boxes[i];
                    // Box::operator* returns the intersection of two boxes.
                    const Box<NDIM>& intersection = patch_box * refined_box;
                    if (!intersection.empty())
                    {
                        e_cc_data->fillAll(0.0, intersection);
                    }
                }
            }
        }

        Pointer<VisItDataWriter<NDIM>> visit_data_writer = app_initializer->getVisItDataWriter();
        visit_data_writer->registerPlotQuantity(u_cc_var->getName(), "SCALAR", u_cc_idx);
        visit_data_writer->registerPlotQuantity(f_cc_var->getName(), "SCALAR", f_cc_idx);
        visit_data_writer->registerPlotQuantity(f_approx_cc_var->getName(), "SCALAR", f_approx_cc_idx);
        visit_data_writer->registerPlotQuantity(e_cc_var->getName(), "SCALAR", e_cc_idx);
        visit_data_writer->writePlotData(patch_hierarchy, 0, 0.0);
    }
} // run_example
