#include "ibamr/RMTForceFunction.h"

#if (NDIM == 2)
#define DIV_T_FC IBAMR_FC_FUNC_(div_tmain2d, DIV_TMAIN2D)

extern "C"
{
    void DIV_T_FC(
                   const double& GGS,
                  double* Txx_s,
                  double* Txy_s,
                  double* Tyx_s,
                  double* Tyy_s,
                  const int& ts_gcw,
                  const double* phi,
                  const int& phi_gcw,
                  double* H_phi,
                  const int& H_phi_gcw,
                  const double* xi0,
                  const double* xi1,
                  const int& xi_gcw,
                  const int& ilower0,
                  const int& iupper0,
                  const int& ilower1,
                  const int& iupper1,
                  const double* dx,
                  const int& div_t_gcw,
                  double* div_t1,
                  double* div_t2);
}
#endif

#if (NDIM == 2)
void
RMTForceFunction::computePatchForce(int data_idx,
                                    SAMRAI::tbox::Pointer<SAMRAI::hier::Patch<NDIM> > patch,
                                    double data_time)
{
    // ---------- geometry ----------
    auto geom = SAMRAI::tbox::Pointer<SAMRAI::geom::CartesianPatchGeometry<NDIM> >(patch->getPatchGeometry());
    TBOX_ASSERT(!geom.isNull());
    const double* dx = geom->getDx();
    const SAMRAI::hier::Box<NDIM>& box = patch->getBox();

    if ((d_phi_cur < 0 || d_phi_new < 0 || d_phi_scr < 0) || (d_xi0_cur < 0 || d_xi0_new < 0 || d_xi0_scr < 0) ||
        (d_xi1_cur < 0 || d_xi1_new < 0 || d_xi1_scr < 0))
    {
        pout << "[RMTForce] indices not set yet t=" << data_time << "\n";
        return;
    }


//******* ////*/
       const auto grid_geom = d_hierarchy->getGridGeometry();
    const auto& domain_box = grid_geom->getPhysicalDomain()[0];
    SAMRAI::pdat::CellIndex<NDIM> global_center((domain_box.lower() + domain_box.upper()) / 2);

    const bool do_print_patch = box.contains(global_center);
    const double eps_t = 1e-12;
    const bool do_print_time =
        do_print_patch && (!std::isfinite(d_last_print_time) || std::abs(data_time - d_last_print_time) > eps_t);
//******* ////*/


    TBOX_ASSERT(d_xi0_scr >= 0);
    TBOX_ASSERT(d_xi1_scr >= 0);
    TBOX_ASSERT(d_phi_scr >= 0);

    // ---------- output force (SideData) ----------
    auto F_data = SAMRAI::tbox::Pointer<SAMRAI::pdat::SideData<NDIM, double> >(patch->getPatchData(data_idx));
    TBOX_ASSERT(!F_data.isNull());
    F_data->fillAll(0.0);

    auto phi_data = SAMRAI::tbox::Pointer<SAMRAI::pdat::CellData<NDIM, double> >(patch->getPatchData(d_phi_scr));
    auto xi0_data = SAMRAI::tbox::Pointer<SAMRAI::pdat::CellData<NDIM, double> >(patch->getPatchData(d_xi0_scr));
    auto xi1_data = SAMRAI::tbox::Pointer<SAMRAI::pdat::CellData<NDIM, double> >(patch->getPatchData(d_xi1_scr));

    // =====================================================
    auto phi_cur_data = SAMRAI::tbox::Pointer<SAMRAI::pdat::CellData<NDIM, double> >(patch->getPatchData(d_phi_cur));
    auto xi0_cur_data = SAMRAI::tbox::Pointer<SAMRAI::pdat::CellData<NDIM, double> >(patch->getPatchData(d_xi0_cur));
    auto xi1_cur_data = SAMRAI::tbox::Pointer<SAMRAI::pdat::CellData<NDIM, double> >(patch->getPatchData(d_xi1_cur));

TBOX_ASSERT(!xi0_cur_data.isNull() && !xi1_cur_data.isNull());
    TBOX_ASSERT(!xi0_data.isNull() && !xi1_data.isNull());

    // copy CUR -> SCR (interior + ghosts that exist in SCR allocation)
    xi0_data->copy(*xi0_cur_data);
    xi1_data->copy(*xi1_cur_data);
    phi_data->copy(*phi_cur_data);

//******* ////*/
double phi_min = 1.0e20;
    double phi_max = -1.0e20;
    int nneg = 0;

    for (SAMRAI::hier::Box<NDIM>::Iterator it(box); it; it++)
    {
        const SAMRAI::pdat::CellIndex<NDIM> ci(it());

        const double phiv = (*phi_data)(ci);

        phi_min = std::min(phi_min, phiv);
        phi_max = std::max(phi_max, phiv);

        if (phiv < 0.0) ++nneg;
    }

    pout << "[AFTER COPY] phi_min=" << phi_min << " phi_max=" << phi_max << " nneg=" << nneg << "\n";

     //---- ensure SCRATCH ghost cells are filled (once per time) ----
    if (!d_fill_inited)
    {
        if (do_print_time) pout << "[RMTForce] ghost fill not initialized\n";
    }
    else
    {
        const double eps = 1e-12;
        if (!std::isfinite(d_last_fill_time) || std::abs(data_time - d_last_fill_time) > eps)
        {
            d_last_fill_time = data_time;
            d_fill_op->fillData(data_time);
            if (do_print_time) pout << "[RMTForce] fillData DONE t=" << data_time << "\n";
        }
    }


    
//******* ////*/

    const int phi_gcw = phi_data->getGhostCellWidth().max();
    const int xi_gcw = xi0_data->getGhostCellWidth().max();

    const double* phi = phi_data->getPointer();
    const double* xi0 = xi0_data->getPointer();
    const double* xi1 = xi1_data->getPointer();

    if (patch->getPatchData(d_H_idx).isNull()) patch->allocatePatchData(d_H_idx, data_time);
    if (patch->getPatchData(d_Ts_idx).isNull()) patch->allocatePatchData(d_Ts_idx, data_time);
    if (patch->getPatchData(d_div_idx).isNull()) patch->allocatePatchData(d_div_idx, data_time);

    auto H_data = SAMRAI::tbox::Pointer<SAMRAI::pdat::CellData<NDIM, double> >(patch->getPatchData(d_H_idx));
    auto Ts = SAMRAI::tbox::Pointer<SAMRAI::pdat::CellData<NDIM, double> >(patch->getPatchData(d_Ts_idx));
    auto div_data = SAMRAI::tbox::Pointer<SAMRAI::pdat::SideData<NDIM, double> >(patch->getPatchData(d_div_idx));

    TBOX_ASSERT(!H_data.isNull() && !Ts.isNull() && !div_data.isNull());

    H_data->fillAll(0.0);
    Ts->fillAll(0.0);
    div_data->fillAll(0.0);

  const double margin = std::max(dx[0], dx[1]);


// Compute grad(xi) and evaluate the selected constitutive law.
for (SAMRAI::hier::Box<NDIM>::Iterator it(box); it; it++)
{
    const SAMRAI::pdat::CellIndex<NDIM> ci(it());

      (*Ts)(ci, 0) = 0.0; // Txx
    (*Ts)(ci, 1) = 0.0; // Txy
    (*Ts)(ci, 2) = 0.0; // Tyx
    (*Ts)(ci, 3) = 0.0; // Tyy

    // Preserve the behavior of the original working example.
    // phi < 0 is solid, but stress is evaluated one cell farther
    // inside the solid to avoid unreliable derivatives near interface.
    if ((*phi_data)(ci) > -margin)
    {
        continue;
    }

    SAMRAI::hier::IntVector<NDIM> ex(0), ey(0);
    ex(0) = 1;
    ey(1) = 1;

    const SAMRAI::pdat::CellIndex<NDIM> ip = ci + ex;
    const SAMRAI::pdat::CellIndex<NDIM> im = ci - ex;
    const SAMRAI::pdat::CellIndex<NDIM> jp = ci + ey;
    const SAMRAI::pdat::CellIndex<NDIM> jm = ci - ey;

    // Keep the same patch-interior restriction as the old example
    // for now. Do not change the ghost-cell treatment in this test.
    if (!box.contains(ip) ||
        !box.contains(im) ||
        !box.contains(jp) ||
        !box.contains(jm))
    {
        continue;
    }

    const double xi0_x =
        0.5 * ((*xi0_data)(ip) - (*xi0_data)(im)) / dx[0];

    const double xi0_y =
        0.5 * ((*xi0_data)(jp) - (*xi0_data)(jm)) / dx[1];

    const double xi1_x =
        0.5 * ((*xi1_data)(ip) - (*xi1_data)(im)) / dx[0];

    const double xi1_y =
        0.5 * ((*xi1_data)(jp) - (*xi1_data)(jm)) / dx[1];

    const double det_grad_xi =
        xi0_x * xi1_y - xi0_y * xi1_x;

    if (!std::isfinite(xi0_x) ||
        !std::isfinite(xi0_y) ||
        !std::isfinite(xi1_x) ||
        !std::isfinite(xi1_y) ||
        !std::isfinite(det_grad_xi))
    {
        TBOX_ERROR(
            "RMTForceFunction: non-finite grad(xi) detected.\n");
    }

    // if (det_grad_xi <= 1.0e-12)
    // {
    //     TBOX_ERROR(
    //         "RMTForceFunction: invalid det(grad(xi)) detected.\n");
    // }

    double Txx_val = 0.0;
    double Txy_val = 0.0;
    double Tyx_val = 0.0;
    double Tyy_val = 0.0;

    // The callback receives grad(xi), not inverse(grad(xi)).
    d_stress_fcn(xi0_x,
                 xi0_y,
                 xi1_x,
                 xi1_y,
                 d_GGS,
                 Txx_val,
                 Txy_val,
                 Tyx_val,
                 Tyy_val);


    // if (!std::isfinite(Txx_val) ||
    //     !std::isfinite(Txy_val) ||
    //     !std::isfinite(Tyx_val) ||
    //     !std::isfinite(Tyy_val))
//     {
//        std::cout << "\n========== BAD CELL ==========\n";
// std::cout << "time = " << data_time << std::endl;
// std::cout << "cell = " << ci << std::endl;

// std::cout << "xi0_x = " << xi0_x << std::endl;
// std::cout << "xi0_y = " << xi0_y << std::endl;
// std::cout << "xi1_x = " << xi1_x << std::endl;
// std::cout << "xi1_y = " << xi1_y << std::endl;

// std::cout << "det = " << det_grad_xi << std::endl;

// TBOX_ERROR("invalid det\n");
//     }

    (*Ts)(ci, 0) = Txx_val;
    (*Ts)(ci, 1) = Txy_val;
    (*Ts)(ci, 2) = Tyx_val;
    (*Ts)(ci, 3) = Tyy_val;
}
    // ---------- pointers/GCWs (use SCRATCH phi/xi!) ----------
    double* Hphi = H_data->getPointer();
    const int H_gcw = H_data->getGhostCellWidth().max();

    double* Txx_s = Ts->getPointer(0);
    double* Txy_s = Ts->getPointer(1);
    double* Tyx_s = Ts->getPointer(2);
    double* Tyy_s = Ts->getPointer(3);
    const int ts_gcw = Ts->getGhostCellWidth().max();

    double* Fx_rmt = div_data->getPointer(0, 0);
    double* Fy_rmt = div_data->getPointer(1, 0);
    const int div_gcw = div_data->getGhostCellWidth().max();

    // ---------- call Fortran (compute divT into div_data) ----------
    DIV_T_FC(
            d_GGS,
             Txx_s,
             Txy_s,
             Tyx_s,
             Tyy_s,
             ts_gcw,
             phi,
             phi_gcw,
             Hphi,
             H_gcw,
             xi0,
             xi1,
             xi_gcw,
             box.lower(0),
             box.upper(0),
             box.lower(1),
             box.upper(1),
             dx,
             div_gcw,
             Fx_rmt,
             Fy_rmt);

    // ---------- add masked divT to output force ----------
    for (int axis = 0; axis < NDIM; ++axis)
    {
        const SAMRAI::hier::Box<NDIM> sbox = SAMRAI::pdat::SideGeometry<NDIM>::toSideBox(box, axis);

        for (SAMRAI::hier::Box<NDIM>::Iterator it(sbox); it; it++)
        {
            const SAMRAI::hier::Index<NDIM>& sidx = it();
            const SAMRAI::pdat::SideIndex<NDIM> si(sidx, axis, 0);

            // Two cells adjacent to this face:
            SAMRAI::pdat::CellIndex<NDIM> c_up(sidx);
            SAMRAI::hier::IntVector<NDIM> e(0);
            e(axis) = 1;
            SAMRAI::pdat::CellIndex<NDIM> c_dn = c_up - e;

            if (!box.contains(c_up) || !box.contains(c_dn)) continue;

            {
    const double div_val = (*div_data)(si, 0);

    if (!std::isfinite(div_val))
    {
        TBOX_ERROR(
            "RMTForceFunction: non-finite div(T) returned by Fortran.\n");
    }

    (*F_data)(si, 0) += div_val;
}
        }
    }

    // ---------- gravity ramp ONLY in solid (via H_phi) ----------
    double factor = (d_Tramp > 0.0) ? (data_time / d_Tramp) : 1.0;
    factor = std::max(0.0, std::min(1.0, factor));
    const double gy = d_g0y * factor;

    const int axis = 1; // y-faces
    const SAMRAI::hier::Box<NDIM> sbox_y = SAMRAI::pdat::SideGeometry<NDIM>::toSideBox(box, axis);

    for (SAMRAI::hier::Box<NDIM>::Iterator it(sbox_y); it; it++)
    {
        const SAMRAI::hier::Index<NDIM>& sidx = it();
        SAMRAI::pdat::SideIndex<NDIM> si(sidx, axis, 0);

        SAMRAI::pdat::CellIndex<NDIM> c_up(sidx);
        SAMRAI::pdat::CellIndex<NDIM> c_dn(sidx - SAMRAI::hier::IntVector<NDIM>(0, 1));

        if (!box.contains(c_up) || !box.contains(c_dn)) continue;

        double Hface = 0.5 * ((*H_data)(c_up) + (*H_data)(c_dn));
        Hface = std::max(0.0, std::min(1.0, Hface));

        (*F_data)(si, 0) += d_rho_s * gy * Hface;
    }
}
#endif
