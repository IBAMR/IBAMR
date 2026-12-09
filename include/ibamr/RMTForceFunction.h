#ifndef included_ibamr_RMTForceFunction
#define included_ibamr_RMTForceFunction

#include <ibamr/config.h>

#include <ibtk/CartGridFunction.h>
#include <ibtk/HierarchyGhostCellInterpolation.h>

#include <CellVariable.h>
#include <Patch.h>
#include <PatchHierarchy.h>
#include <PatchLevel.h>
#include <SideVariable.h>
#include <VariableContext.h>

#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include <ibamr/app_namespaces.h>

// #if (NDIM != 2)
// #error "RMTForceFunction is currently implemented only for 2D."
// #endif

#if (NDIM == 2)
class RMTForceFunction : public IBTK::CartGridFunction
{
public:
    void initializeGhostFill(SAMRAI::tbox::Pointer<SAMRAI::hier::PatchHierarchy<NDIM> > hierarchy)
    {
        d_hierarchy = hierarchy;

        using ITC = IBTK::HierarchyGhostCellInterpolation::InterpolationTransactionComponent;

        std::vector<ITC> comps;
        comps.emplace_back(d_phi_scr,
                           "CONSERVATIVE_LINEAR_REFINE",
                           /*use_cf_bdry_interpolation*/ false,
                           "CONSERVATIVE_COARSEN",
                           /*phys_bdry_extrap_type*/ "LINEAR",
                           /*consistent_type_2_bdry*/ false);

        comps.emplace_back(d_xi0_scr, "LINEAR_REFINE", true, "CONSERVATIVE_COARSEN", "NONE", false);

        comps.emplace_back(d_xi1_scr, "LINEAR_REFINE", true, "CONSERVATIVE_COARSEN", "NONE", false);

        d_fill_op = new IBTK::HierarchyGhostCellInterpolation();
        d_fill_op->initializeOperatorState(comps, d_hierarchy);
        d_fill_inited = true;

        pout << "[RMTForce] initializeGhostFill DONE\n";
    }

    using StressFcnPtr = void (*)(double g1,
                                  double g2,
                                  double g3,
                                  double g4,
                                  double GGS,
                                  double& Txx,
                                  double& Txy,
                                  double& Tyx,
                                  double& Tyy);

    void setStressFunction(StressFcnPtr stress_fcn)
    {
        d_stress_fcn = stress_fcn;
    }

    RMTForceFunction(const std::string& name,
                     Pointer<CellVariable<NDIM, double> > phi_var,
                     Pointer<CellVariable<NDIM, double> > xi0_var,
                     Pointer<CellVariable<NDIM, double> > xi1_var,
                     double GGS,
                     double rho_s,
                     double g0y,
                     double Tramp)
        : d_name(name),
          d_phi_var(phi_var),
          d_xi0_var(xi0_var),
          d_xi1_var(xi1_var),
          d_GGS(GGS),
          d_rho_s(rho_s),
          d_g0y(g0y),
          d_Tramp(Tramp)
    {
        auto* vdb = SAMRAI::hier::VariableDatabase<NDIM>::getDatabase();
        d_ctx = vdb->getContext("RMT_FORCE_SCRATCH");

        const SAMRAI::hier::IntVector<NDIM> gcw_cc(1);

        d_H_var = new SAMRAI::pdat::CellVariable<NDIM, double>(d_name + "::H", 1);
        d_F_var = new SAMRAI::pdat::CellVariable<NDIM, double>(d_name + "::F", 4);
        d_Ts_var = new SAMRAI::pdat::CellVariable<NDIM, double>(d_name + "::Ts", 4);

        d_div_var = new SAMRAI::pdat::SideVariable<NDIM, double>(d_name + "::divT", 1);
        d_div_idx = vdb->registerVariableAndContext(d_div_var, d_ctx, gcw_cc);

        d_H_idx = vdb->registerVariableAndContext(d_H_var, d_ctx, gcw_cc);
        d_F_idx = vdb->registerVariableAndContext(d_F_var, d_ctx, gcw_cc);
        d_Ts_idx = vdb->registerVariableAndContext(d_Ts_var, d_ctx, gcw_cc);
    }

    void setPhi0AndWIndices(int phi0_idx, int w_idx)
    {
        d_phi0_idx = phi0_idx;
        d_w_idx = w_idx;
    }

    void setIndices(int phi_cur,
                    int phi_new,
                    int phi_scr,
                    int xi0_cur,
                    int xi0_new,
                    int xi0_scr,
                    int xi1_cur,
                    int xi1_new,
                    int xi1_scr)
    {
        d_phi_cur = phi_cur;
        d_phi_new = phi_new;
        d_phi_scr = phi_scr;
        d_xi0_cur = xi0_cur;
        d_xi0_new = xi0_new;
        d_xi0_scr = xi0_scr;
        d_xi1_cur = xi1_cur;
        d_xi1_new = xi1_new;
        d_xi1_scr = xi1_scr;
    }

    bool isTimeDependent() const override
    {
        return true;
    }

    void setDataOnPatch(int data_idx,
                        SAMRAI::tbox::Pointer<SAMRAI::hier::Variable<NDIM> >,
                        SAMRAI::tbox::Pointer<SAMRAI::hier::Patch<NDIM> > patch,
                        double data_time,
                        bool initial_time,
                        SAMRAI::tbox::Pointer<SAMRAI::hier::PatchLevel<NDIM> >) override
    {
        if (initial_time) return; // IMPORTANT: avoid calls during hierarchy init
        computePatchForce(data_idx, patch, data_time);
    }

private:
    int d_phi0_idx = IBTK::invalid_index;
    int d_w_idx = IBTK::invalid_index;

    Pointer<PatchHierarchy<NDIM> > d_hierarchy;
    Pointer<HierarchyGhostCellInterpolation> d_fill_op;
    bool d_fill_inited = false;

    void computePatchForce(int data_idx, SAMRAI::tbox::Pointer<SAMRAI::hier::Patch<NDIM> > patch, double data_time);

    std::string d_name;

    Pointer<CellVariable<NDIM, double> > d_phi_var, d_xi0_var, d_xi1_var;

    int d_phi_cur = -1, d_phi_new = -1, d_phi_scr = -1;
    int d_xi0_cur = -1, d_xi0_new = -1, d_xi0_scr = -1;
    int d_xi1_cur = -1, d_xi1_new = -1, d_xi1_scr = -1;

    mutable double d_last_print_time = -1.0;

    mutable double d_last_fill_time = std::numeric_limits<double>::quiet_NaN();

    double d_GGS;
    double d_rho_s;
    double d_g0y;
    double d_Tramp;

    StressFcnPtr d_stress_fcn = nullptr;

    SAMRAI::tbox::Pointer<SAMRAI::hier::VariableContext> d_ctx;

    Pointer<SAMRAI::pdat::CellVariable<NDIM, double> > d_phi_s_var, d_xi0_s_var, d_xi1_s_var;
    int d_phi_s_idx = IBTK::invalid_index;
    int d_xi0_s_idx = IBTK::invalid_index;
    int d_xi1_s_idx = IBTK::invalid_index;

    Pointer<SAMRAI::pdat::CellVariable<NDIM, double> > d_H_var, d_F_var, d_Ts_var;
    int d_H_idx = IBTK::invalid_index;
    int d_F_idx = IBTK::invalid_index;
    int d_Ts_idx = IBTK::invalid_index;

    Pointer<SAMRAI::pdat::SideVariable<NDIM, double> > d_div_var;
    int d_div_idx = IBTK::invalid_index;
};
#endif // NDIM == 2
#endif // included_ibamr_RMTForceFunction
