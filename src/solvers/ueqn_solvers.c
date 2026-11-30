//! \file  ueqn_solvers.c
//! \brief Momentum-equation solver function implementations.

#include "ueqn_solvers.h"  

struct MomentumFaceWorkspace
{
    Cmpnts *dc, *de, *dz, *velocity;
    PetscReal *flux, *nuRho;

    PetscErrorCode get(DM da, PetscInt capacity)
    {
        capacity = PetscMax(capacity, 1);
        size = 14*capacity;
        PetscErrorCode error = DMGetWorkArray(da, size, MPIU_REAL, &storage);
        CHKERRQ(error);
        dc = reinterpret_cast<Cmpnts*>(storage);
        de = reinterpret_cast<Cmpnts*>(storage + 3*capacity);
        dz = reinterpret_cast<Cmpnts*>(storage + 6*capacity);
        velocity = reinterpret_cast<Cmpnts*>(storage + 9*capacity);
        flux = storage + 12*capacity;
        nuRho = storage + 13*capacity;
        return 0;
    }

    PetscErrorCode restore(DM da)
    {
        return DMRestoreWorkArray(da, size, MPIU_REAL, &storage);
    }

private:
    PetscInt size;
    PetscReal *storage;
};

static inline void centralMomentumFaceRow
(
    PetscInt count, Cmpnts * __restrict divRow,
    const Cmpnts *leftRow, const Cmpnts *rightRow, const PetscReal *fluxRow
)
{
    for (PetscInt cell=0; cell<count; cell++)
    {
        Cmpnts velocity = centralVec(leftRow[cell], rightRow[cell]);
        divRow[cell].x = fluxRow[cell] * velocity.x;
        divRow[cell].y = fluxRow[cell] * velocity.y;
        divRow[cell].z = fluxRow[cell] * velocity.z;
    }
}

static inline void scaleMomentumFaceRow
(
    PetscInt count, Cmpnts * __restrict divRow,
    const Cmpnts *velocityRow, const PetscReal *fluxRow
)
{
    for (PetscInt cell=0; cell<count; cell++)
    {
        divRow[cell].x = fluxRow[cell] * velocityRow[cell].x;
        divRow[cell].y = fluxRow[cell] * velocityRow[cell].y;
        divRow[cell].z = fluxRow[cell] * velocityRow[cell].z;
    }
}

template<PetscInt direction>
static inline void addMomentumViscousFaceRow
(
    PetscInt count, Cmpnts * __restrict viscRow,
    const Cmpnts *dcRow, const Cmpnts *deRow, const Cmpnts *dzRow,
    const Cmpnts *csiRow, const Cmpnts *etaRow, const Cmpnts *zetRow,
    const PetscReal *jacobianRow, const PetscReal *nuRhoRow
)
{
    for (PetscInt cell=0; cell<count; cell++)
    {
        const Cmpnts &csi = csiRow[cell], &eta = etaRow[cell], &zet = zetRow[cell];
        const Cmpnts &dc = dcRow[cell], &de = deRow[cell], &dz = dzRow[cell];
        const Cmpnts &normal = direction==0 ? csi : (direction==1 ? eta : zet);
        PetscReal g11 = csi.x * normal.x + csi.y * normal.y + csi.z * normal.z;
        PetscReal g21 = eta.x * normal.x + eta.y * normal.y + eta.z * normal.z;
        PetscReal g31 = zet.x * normal.x + zet.y * normal.y + zet.z * normal.z;
        PetscReal r11 = dc.x * csi.x + de.x * eta.x + dz.x * zet.x;
        PetscReal r21 = dc.y * csi.x + de.y * eta.x + dz.y * zet.x;
        PetscReal r31 = dc.z * csi.x + de.z * eta.x + dz.z * zet.x;
        PetscReal r12 = dc.x * csi.y + de.x * eta.y + dz.x * zet.y;
        PetscReal r22 = dc.y * csi.y + de.y * eta.y + dz.y * zet.y;
        PetscReal r32 = dc.z * csi.y + de.z * eta.y + dz.z * zet.y;
        PetscReal r13 = dc.x * csi.z + de.x * eta.z + dz.x * zet.z;
        PetscReal r23 = dc.y * csi.z + de.y * eta.z + dz.y * zet.z;
        PetscReal r33 = dc.z * csi.z + de.z * eta.z + dz.z * zet.z;
        viscRow[cell].x += (g11 * dc.x + g21 * de.x + g31 * dz.x + r11 * normal.x + r21 * normal.y + r31 * normal.z) * jacobianRow[cell] * nuRhoRow[cell];
        viscRow[cell].y += (g11 * dc.y + g21 * de.y + g31 * dz.y + r12 * normal.x + r22 * normal.y + r32 * normal.z) * jacobianRow[cell] * nuRhoRow[cell];
        viscRow[cell].z += (g11 * dc.z + g21 * de.z + g31 * dz.z + r13 * normal.x + r23 * normal.y + r33 * normal.z) * jacobianRow[cell] * nuRhoRow[cell];
    }
}

static inline void addMomentumFluxDivergenceRow
(
    PetscInt count, Cmpnts * __restrict fpRow,
    const Cmpnts *fluxIRow,
    const Cmpnts *fluxJRow, const Cmpnts *fluxPrevJRow,
    const Cmpnts *fluxKRow, const Cmpnts *fluxPrevKRow
)
{
    for (PetscInt cell=0; cell<count; cell++)
    {
        fpRow[cell].x += fluxIRow[cell].x - fluxIRow[cell-1].x
                      + fluxJRow[cell].x - fluxPrevJRow[cell].x
                      + fluxKRow[cell].x - fluxPrevKRow[cell].x;
        fpRow[cell].y += fluxIRow[cell].y - fluxIRow[cell-1].y
                      + fluxJRow[cell].y - fluxPrevJRow[cell].y
                      + fluxKRow[cell].y - fluxPrevKRow[cell].y;
        fpRow[cell].z += fluxIRow[cell].z - fluxIRow[cell-1].z
                      + fluxJRow[cell].z - fluxPrevJRow[cell].z
                      + fluxKRow[cell].z - fluxPrevKRow[cell].z;
    }
}

static inline void interpolateMomentumRhsRow
(
    PetscInt count, PetscReal scale,
    Cmpnts * __restrict rhsRow,
    const Cmpnts *fpRow, const Cmpnts *fpNextJRow, const Cmpnts *fpNextKRow,
    const Cmpnts *csiRow, const Cmpnts *etaRow, const Cmpnts *etaNextJRow,
    const Cmpnts *zetRow, const Cmpnts *zetNextKRow,
    const PetscReal *iajRow, const PetscReal *jajRow, const PetscReal *kajRow
)
{
    for (PetscInt cell=0; cell<count; cell++)
    {
        PetscReal v1, v2;

        v1 = csiRow[cell].x * fpRow[cell].x + csiRow[cell].y * fpRow[cell].y + csiRow[cell].z * fpRow[cell].z;
        v2 = csiRow[cell+1].x * fpRow[cell+1].x + csiRow[cell+1].y * fpRow[cell+1].y + csiRow[cell+1].z * fpRow[cell+1].z;
        rhsRow[cell].x += scale * iajRow[cell] * central(v1, v2);

        v1 = etaRow[cell].x * fpRow[cell].x + etaRow[cell].y * fpRow[cell].y + etaRow[cell].z * fpRow[cell].z;
        v2 = etaNextJRow[cell].x * fpNextJRow[cell].x + etaNextJRow[cell].y * fpNextJRow[cell].y + etaNextJRow[cell].z * fpNextJRow[cell].z;
        rhsRow[cell].y += scale * jajRow[cell] * central(v1, v2);

        v1 = zetRow[cell].x * fpRow[cell].x + zetRow[cell].y * fpRow[cell].y + zetRow[cell].z * fpRow[cell].z;
        v2 = zetNextKRow[cell].x * fpNextKRow[cell].x + zetNextKRow[cell].y * fpNextKRow[cell].y + zetNextKRow[cell].z * fpNextKRow[cell].z;
        rhsRow[cell].z += scale * kajRow[cell] * central(v1, v2);
    }
}

struct MomentumFaceContext
{
    ueqn_ *ueqn;
    DivSchemeAccess divAccs;
    Cmpnts ***ucont_o, ***rhoFace, ***divAlpha;
    Cmpnts ***viscIBM1, ***viscIBM2, ***viscIBM3;
    PetscReal ***alpha, ***lnu_t;
    bool computeConvection, computeViscosity;
    bool centralScheme[3], leftWall[3], rightWall[3], leftSlip[3], rightSlip[3];

    MomentumFaceContext(ueqn_ *equation, const DivSchemeAccess &scheme, PetscInt formMode)
    : ueqn(equation), divAccs(scheme),
      computeConvection(formMode != 2), computeViscosity(formMode != 1),
    centralScheme{equation->divSchemeCsi==divScheme_central,
              equation->divSchemeEta==divScheme_central,
              equation->divSchemeZet==divScheme_central},
      leftWall{scheme.mesh->boundaryU.iLeft=="velocityWallFunction",
               scheme.mesh->boundaryU.jLeft=="velocityWallFunction", false},
      rightWall{scheme.mesh->boundaryU.iRight=="velocityWallFunction",
                scheme.mesh->boundaryU.jRight=="velocityWallFunction", false},
      leftSlip{scheme.mesh->boundaryU.iLeft=="slip",
               scheme.mesh->boundaryU.jLeft=="slip",
               scheme.mesh->boundaryU.kLeft=="slip"},
      rightSlip{scheme.mesh->boundaryU.iRight=="slip",
                scheme.mesh->boundaryU.jRight=="slip",
                scheme.mesh->boundaryU.kRight=="slip"}
    {}

    void prepareIFaceRow(PetscInt k, PetscInt j, PetscInt begin, PetscInt end,
        Cmpnts *viscRow, MomentumFaceWorkspace &work);
    void prepareJFaceRow(PetscInt k, PetscInt j, PetscInt begin, PetscInt end,
        Cmpnts *viscRow, MomentumFaceWorkspace &work);
    void prepareKFaceRow(PetscInt k, PetscInt j, PetscInt begin, PetscInt end,
        Cmpnts *viscRow, MomentumFaceWorkspace &work);
};

void MomentumFaceContext::prepareIFaceRow
(
    PetscInt k, PetscInt j, PetscInt begin, PetscInt end,
    Cmpnts *viscRow, MomentumFaceWorkspace &work
)
{
    flags_ *flags = ueqn->access->flags;
    constants_ *cst = ueqn->access->constants;
    const DMDALocalInfo &info = divAccs.mesh->info;
    PetscReal dudc, dude, dudz, dvdc, dvde, dvdz, dwdc, dwde, dwdz;
    PetscScalar rho_f = 1.0, flux;

    for (PetscInt i=begin; i<end; i++)
    {
        const PetscInt cell = i-begin;
        // i faces
        // viscous setup (skip when conv-only: fields only needed for visc)
        if(computeViscosity)
        {
            // compute cartesian velocity derivatives w.r.t. curvilinear coords
            Compute_du_i (divAccs.mesh, i, j, k, divAccs.mx, divAccs.my, divAccs.mz, divAccs.ucat, divAccs.nvert, divAccs.meshTag, &dudc, &dvdc, &dwdc, &dude, &dvde, &dwde, &dudz, &dvdz, &dwdz);
            work.dc[cell] = {dudc, dvdc, dwdc};
            work.de[cell] = {dude, dvde, dwde};
            work.dz[cell] = {dudz, dvdz, dwdz};
        }

        if(flags->isAeqnActive)
        {
            rho_f = rhoFace[k][j][i].x;
            flux  = (-divAlpha[k][j][i].x - ucont_o[k][j][i].x) * cst->rho + cst->rhoWater * divAlpha[k][j][i].x;
        }
        else
        {
            flux  = - divAccs.ucont[k][j][i].x;
        }

        if(computeConvection) work.flux[cell] = flux;

        // divergence (skip when visc-only)
        if(computeConvection && !centralScheme[0])
        {
            PetscInt    iL, iR;
            PetscReal denom;
            getFace2Cell4StencilCsi(divAccs.mesh, k, j, i, divAccs.mx, &iL, &iR, &denom, divAccs.nvert, divAccs.meshTag);

            // Update context for this face
            divAccs.k    = k;  divAccs.j  = j; divAccs.i = i;
            divAccs.iL   = iL; divAccs.iR = iR;
            divAccs.wavespeed = divAccs.ucont[k][j][i].x;
            divAccs.flux = flux;

            // always use 2-point central differencing at overset interpolated faces
            if(isOversetIFace(k, j, i, i+1, divAccs.meshTag))
            {
                work.velocity[cell] = centralVec(divAccs.ucat[k][j][i], divAccs.ucat[k][j][i+1]);
            }
            else
            {
                work.velocity[cell] = ueqn->divSchemeCsi(&divAccs, 0);
            }
        }

        // viscous accumulation (skip when conv-only)
        if(computeViscosity)
        {
            PetscReal nuEff, nut, nu;
            if(flags->isAeqnActive)
            {
                PetscReal alpha_face = central(alpha[k][j][i], alpha[k][j][i+1]);
                nu                   = alpha_face * cst->nuWater + (1.0 - alpha_face) * cst->nu;
            }
            else
            {
                nu = cst->nu;
            }

            // viscous terms
            if
            (
                ueqn->access->flags->isLesActive
            )
            {

                nut   = 0.5 * (lnu_t[k][j][i] + lnu_t[k][j][i+1]);

                // wall model i-left patch
                if
                (
                        (leftWall[0] && i==0) ||
                        (rightWall[0] && i==divAccs.mx-2)
                )
                {
                    viscRow[i].x = - ueqn->iLWM->tauWall.x[k-info.zs][j-info.ys];
                    viscRow[i].y = - ueqn->iLWM->tauWall.y[k-info.zs][j-info.ys];
                    viscRow[i].z = - ueqn->iLWM->tauWall.z[k-info.zs][j-info.ys];

                    nuEff = nu;
                }
                // slip boundary condition on U (set nuEff to 0)
                else if
                (
                    (leftSlip[0] && i==0) ||
                    (rightSlip[0] && i==divAccs.mx-2)
                )
                {
                    nuEff = 0.0;
                }
                else
                {
                    nuEff = nu + nut;
                }

                if(isIBMFluidIFace(k, j, i, i+1, divAccs.nvert))
                {
                    if(ueqn->access->ibm->wallShearOn)
                    {
                        if(isIBMFluidCell(k, j, i, divAccs.nvert))
                        {
                            viscRow[i] = nSet(viscIBM1[k][j][i]);
                        }
                        else if(isIBMFluidCell(k, j, i+1, divAccs.nvert))
                        {
                            viscRow[i] = nSet(viscIBM1[k][j][i+1]);
                        }

                        nuEff = 0;
                    }
                    else
                    {
                        nuEff = nu + nut;
                    }

                }
            }
            else
            {
                nuEff = nu;
            }

            work.nuRho[cell] = nuEff*rho_f;
        }
    }
}

void MomentumFaceContext::prepareJFaceRow
(
    PetscInt k, PetscInt j, PetscInt begin, PetscInt end,
    Cmpnts *viscRow, MomentumFaceWorkspace &work
)
{
    flags_ *flags = ueqn->access->flags;
    constants_ *cst = ueqn->access->constants;
    const DMDALocalInfo &info = divAccs.mesh->info;
    PetscReal dudc, dude, dudz, dvdc, dvde, dvdz, dwdc, dwde, dwdz;
    PetscScalar rho_f = 1.0, flux;

    for (PetscInt i=begin; i<end; i++)
    {
        const PetscInt cell = i-begin;
        // j faces
        // viscous setup (skip when conv-only)
        if(computeViscosity)
        {
            // compute cartesian velocity derivatives w.r.t. curvilinear coords
            Compute_du_j (divAccs.mesh, i, j, k, divAccs.mx, divAccs.my, divAccs.mz, divAccs.ucat, divAccs.nvert, divAccs.meshTag, &dudc, &dvdc, &dwdc, &dude, &dvde, &dwde, &dudz, &dvdz, &dwdz);
            work.dc[cell] = {dudc, dvdc, dwdc};
            work.de[cell] = {dude, dvde, dwde};
            work.dz[cell] = {dudz, dvdz, dwdz};
        }

        if(flags->isAeqnActive)
        {
            rho_f = rhoFace[k][j][i].y;
            flux  = ((-divAlpha[k][j][i].y - ucont_o[k][j][i].y) * cst->rho + cst->rhoWater * divAlpha[k][j][i].y);
        }
        else
        {
            flux  = - divAccs.ucont[k][j][i].y;
        }

        if(computeConvection) work.flux[cell] = flux;

        // divergence (skip when visc-only)
        if(computeConvection && !centralScheme[1])
        {
            PetscInt    jL, jR;
            PetscReal denom;
            getFace2Cell4StencilEta(divAccs.mesh, k, j, i, divAccs.my, &jL, &jR, &denom, divAccs.nvert, divAccs.meshTag);

            // Update context for this face
            divAccs.k = k;   divAccs.j  = j; divAccs.i = i;
            divAccs.jL = jL; divAccs.jR = jR;
            divAccs.wavespeed = divAccs.ucont[k][j][i].y;
            divAccs.flux = flux;

            // always use 2-point central differencing at overset interpolated faces
            if(isOversetJFace(k, j, i, j+1, divAccs.meshTag))
            {
                work.velocity[cell] = centralVec(divAccs.ucat[k][j][i], divAccs.ucat[k][j+1][i]);
            }
            else
            {
                work.velocity[cell] = ueqn->divSchemeEta(&divAccs, 1);
            }
        }

        // viscous accumulation (skip when conv-only)
        if(computeViscosity)
        {
            PetscReal nuEff, nut, nu;
            if(flags->isAeqnActive)
            {
                PetscReal alpha_face = 0.5 * (alpha[k][j][i] + alpha[k][j+1][i]);
                nu                   = alpha_face * cst->nuWater + (1.0 - alpha_face) * cst->nu;
            }
            else
            {
                nu = cst->nu;
            }

            if
            (
                ueqn->access->flags->isLesActive
            )
            {

                nut = 0.5 * (lnu_t[k][j][i] + lnu_t[k][j+1][i]);

                // wall model j-left patch
                if
                (
                        (leftWall[1] && j==0) ||
                        (rightWall[1] && j==divAccs.my-2)
                )
                {
                    viscRow[i].x = - ueqn->jLWM->tauWall.x[k-info.zs][i-info.xs];
                    viscRow[i].y = - ueqn->jLWM->tauWall.y[k-info.zs][i-info.xs];
                    viscRow[i].z = - ueqn->jLWM->tauWall.z[k-info.zs][i-info.xs];

                    nuEff = nu;
                }
                // slip boundary condition on U (set nuEff to 0)
                else if
                (
                    (leftSlip[1] && j==0) ||
                    (rightSlip[1] && j==divAccs.my-2)
                )
                {
                    nuEff = 0.0;
                }
                else
                {
                    nuEff = nu + nut;
                }

                if(isIBMFluidJFace(k, j, i, j+1, divAccs.nvert))
                {
                    if(ueqn->access->ibm->wallShearOn)
                    {

                        if(isIBMFluidCell(k, j, i, divAccs.nvert))
                        {
                            viscRow[i] = nSet(viscIBM2[k][j][i]);
                        }
                        else if(isIBMFluidCell(k, j+1, i, divAccs.nvert))
                        {
                            viscRow[i] = nSet(viscIBM2[k][j+1][i]);
                        }

                        nuEff = 0;
                    }
                    else
                    {
                        nuEff = nu + nut;
                    }

                }
            }
            else
            {
                nuEff = nu;
            }

            work.nuRho[cell] = nuEff*rho_f;
        }
    }
}

void MomentumFaceContext::prepareKFaceRow
(
    PetscInt k, PetscInt j, PetscInt begin, PetscInt end,
    Cmpnts *viscRow, MomentumFaceWorkspace &work
)
{
    flags_ *flags = ueqn->access->flags;
    constants_ *cst = ueqn->access->constants;
    const DMDALocalInfo &info = divAccs.mesh->info;
    PetscReal dudc, dude, dudz, dvdc, dvde, dvdz, dwdc, dwde, dwdz;
    PetscScalar rho_f = 1.0, flux;

    for (PetscInt i=begin; i<end; i++)
    {
        const PetscInt cell = i-begin;
        // k faces
        // viscous setup (skip when conv-only)
        if(computeViscosity)
        {
            // compute cartesian velocity derivatives w.r.t. curvilinear coords
            Compute_du_k (divAccs.mesh, i, j, k, divAccs.mx, divAccs.my, divAccs.mz, divAccs.ucat, divAccs.nvert, divAccs.meshTag, &dudc, &dvdc, &dwdc, &dude, &dvde, &dwde, &dudz, &dvdz, &dwdz);
            work.dc[cell] = {dudc, dvdc, dwdc};
            work.de[cell] = {dude, dvde, dwde};
            work.dz[cell] = {dudz, dvdz, dwdz};
        }

        if(flags->isAeqnActive)
        {
            rho_f = rhoFace[k][j][i].z;
            flux  = ((-divAlpha[k][j][i].z - ucont_o[k][j][i].z) * cst->rho + cst->rhoWater * divAlpha[k][j][i].z);
        }
        else
        {
            flux  = - divAccs.ucont[k][j][i].z;
        }

        if(computeConvection) work.flux[cell] = flux;

        // divergence (skip when visc-only)
        if(computeConvection && !centralScheme[2])
        {
            PetscInt    kL, kR;
            PetscReal denom;
            getFace2Cell4StencilZet(divAccs.mesh, k, j, i, divAccs.mz, &kL, &kR, &denom, divAccs.nvert, divAccs.meshTag);

            // Update context for this face
            divAccs.k = k;   divAccs.j  = j; divAccs.i = i;
            divAccs.kL = kL; divAccs.kR = kR;
            divAccs.wavespeed = divAccs.ucont[k][j][i].z;
            divAccs.flux = flux;

            // always use 2-point central differencing at overset interpolated faces
            if(isOversetKFace(k, j, i, k+1, divAccs.meshTag))
            {
                work.velocity[cell] = centralVec(divAccs.ucat[k][j][i], divAccs.ucat[k+1][j][i]);
            }
            else
            {
                work.velocity[cell] = ueqn->divSchemeZet(&divAccs, 2);
            }
        }

        // viscous accumulation (skip when conv-only)
        if(computeViscosity)
        {
            PetscReal nuEff, nut, nu;
            if(flags->isAeqnActive)
            {
                PetscReal alpha_face = 0.5 * (alpha[k][j][i] + alpha[k+1][j][i]);
                nu                   = alpha_face * cst->nuWater + (1.0 - alpha_face) * cst->nu;
            }
            else
            {
                nu = cst->nu;
            }

            if
            (
                ueqn->access->flags->isLesActive
            )
            {
                nut = 0.5 * (lnu_t[k][j][i] + lnu_t[k+1][j][i]);

                // slip boundary condition on U (set nuEff to 0)
                if
                (
                    (leftSlip[2] && k==0) ||
                    (rightSlip[2] && k==divAccs.mz-2)
                )
                {
                    nuEff = 0.0;
                }
                else
                {
                    nuEff = nu + nut;
                }

                if(isIBMFluidKFace(k, j, i, k+1, divAccs.nvert))
                {
                    if(ueqn->access->ibm->wallShearOn)
                    {
                        if(isIBMFluidCell(k, j, i, divAccs.nvert))
                        {
                            viscRow[i] = nSet(viscIBM3[k][j][i]);
                        }
                        else if(isIBMFluidCell(k+1, j, i, divAccs.nvert))
                        {
                            viscRow[i] = nSet(viscIBM3[k+1][j][i]);
                        }

                        nuEff = 0;
                    }
                    else
                    {
                        nuEff = nu + nut;
                    }

                }
            }
            else
            {
                nuEff = nu;
            }

            work.nuRho[cell] = nuEff*rho_f;
        }
    }
}

PetscErrorCode FormU(ueqn_ *ueqn, Vec &Rhs, PetscReal scale, PetscInt formMode)
{
    // Diffusion + convection terms of the momentum right hand side at cell faces. 
    // The Rhs is staggered, i.e. components of each ikj are not at the same location.
    // 1. Diffusion and convection fluxes in cartesian coordinates are evaluated at 
    //    every cell face along each curvilinear directions.  
    // 2. divergence in cartesian coordinates is calculated at cell centers by cumulating fluxes on each cell face. 
    // 3. The cell centered flux in cartesian coordinates is interpolated at the faces and dotted with the face area vectors,
    //    for each curvilinear direction.

    // Notes: 
    // A: formMode: 0 = conv+visc (default), 1 = conv-only, 2 = visc-only
    // B: non-periodic boundaries: only internal faces are solved (0 and m-2 excluded)
    // C: periodic boundaries: contravariant velocity at the right boundary faces is solved for (m-2). 
    //    Since 0 is coincident with m-2 in this case, velocity at m-2 is copied to 0 after the solve. 
    //    right boundaries were the same boundary) 

    mesh_            *mesh   = ueqn->access->mesh;
    les_             *les    = ueqn->access->les;
    constants_       *cst    = ueqn->access->constants;
    flags_           *flags  = ueqn->access->flags;
    DM               da      = mesh->da, fda = mesh->fda;
    DMDALocalInfo    info    = mesh->info;
    PetscInt         xs      = info.xs, xe = info.xs + info.xm;
    PetscInt         ys      = info.ys, ye = info.ys + info.ym;
    PetscInt         zs      = info.zs, ze = info.zs + info.zm;
    PetscInt         mx      = info.mx, my = info.my, mz = info.mz;

    PetscInt         lxs, lxe, lys, lye, lzs, lze;
    PetscInt         i, j, k;

    Cmpnts           ***ucont, ***ucat, ***ucont_o = nullptr;

    Cmpnts           ***csi,  ***eta,  ***zet;
    Cmpnts           ***icsi, ***ieta, ***izet;
    Cmpnts           ***jcsi, ***jeta, ***jzet;
    Cmpnts           ***kcsi, ***keta, ***kzet;
    Cmpnts           ***cent;

    PetscReal        ***nvert, ***lnu_t = nullptr,  ***alpha = nullptr, ***meshTag;

    Cmpnts           ***div1,  ***div2,  ***div3, ***divAlpha = nullptr;
    Cmpnts           ***visc1, ***visc2, ***visc3;
    Cmpnts           ***viscIBM1 = nullptr, ***viscIBM2 = nullptr, ***viscIBM3 = nullptr;
    Cmpnts           ***rhs,   ***fp,    ***limiter, ***rhoFace = nullptr, ***rhoFace_o;
    PetscReal        ***aj,    ***iaj,   ***jaj, ***kaj;

    const bool computeConvection = formMode != 2;
    const bool computeViscosity = formMode != 1;

    // indices for internal cells
    lxs = xs; if (lxs==0) lxs++; lxe = xe; if (lxe==mx) lxe--;
    lys = ys; if (lys==0) lys++; lye = ye; if (lye==my) lye--;
    lzs = zs; if (lzs==0) lzs++; lze = ze; if (lze==mz) lze--;

    DMDAVecGetArray(fda, ueqn->lUcont, &ucont);
    DMDAVecGetArray(fda, ueqn->lUcat,  &ucat);
    DMDAVecGetArray(fda, Rhs,  &rhs);

    // get fundamental distributed arrays
    DMDAVecGetArray(fda, mesh->lCsi, &csi);
    DMDAVecGetArray(fda, mesh->lEta, &eta);
    DMDAVecGetArray(fda, mesh->lZet, &zet);

    DMDAVecGetArray(fda, mesh->lICsi, &icsi);
    DMDAVecGetArray(fda, mesh->lIEta, &ieta);
    DMDAVecGetArray(fda, mesh->lIZet, &izet);

    DMDAVecGetArray(fda, mesh->lJCsi, &jcsi);
    DMDAVecGetArray(fda, mesh->lJEta, &jeta);
    DMDAVecGetArray(fda, mesh->lJZet, &jzet);

    DMDAVecGetArray(fda, mesh->lKCsi, &kcsi);
    DMDAVecGetArray(fda, mesh->lKEta, &keta);
    DMDAVecGetArray(fda, mesh->lKZet, &kzet);

    DMDAVecGetArray(da,  mesh->lAj,  &aj);
    DMDAVecGetArray(da,  mesh->lIAj, &iaj);
    DMDAVecGetArray(da,  mesh->lJAj, &jaj);
    DMDAVecGetArray(da,  mesh->lKAj, &kaj);

    DMDAVecGetArray(fda, mesh->lCent,  &cent);

    DMDAVecGetArray(da,  mesh->lNvert, &nvert);
    DMDAVecGetArray(da,  mesh->lmeshTag, &meshTag);
    DMDAVecGetArray(fda, mesh->fluxLimiter, &limiter);

    // ---------------------------------------------------------------------- //
    // FORM DIVERGENCE AND VISCOUS FLUXES AT CELL FACES                       //
    // ---------------------------------------------------------------------- //

    VecSet(ueqn->lFp,   0.0);
    if(computeConvection) { VecSet(ueqn->lDiv1,  0.0); VecSet(ueqn->lDiv2,  0.0); VecSet(ueqn->lDiv3,  0.0); }
    if(computeViscosity) { VecSet(ueqn->lVisc1, 0.0); VecSet(ueqn->lVisc2, 0.0); VecSet(ueqn->lVisc3, 0.0); }

    // get distributed arrays
    DMDAVecGetArray(fda, ueqn->lDiv1, &div1);
    DMDAVecGetArray(fda, ueqn->lDiv2, &div2);
    DMDAVecGetArray(fda, ueqn->lDiv3, &div3);

    DMDAVecGetArray(fda, ueqn->lVisc1, &visc1);
    DMDAVecGetArray(fda, ueqn->lVisc2, &visc2);
    DMDAVecGetArray(fda, ueqn->lVisc3, &visc3);

    if(flags->isIBMActive)
    {
        DMDAVecGetArray(fda, ueqn->lViscIBM1, &viscIBM1);
        DMDAVecGetArray(fda, ueqn->lViscIBM2, &viscIBM2);
        DMDAVecGetArray(fda, ueqn->lViscIBM3, &viscIBM3);
    }

    if(ueqn->access->flags->isLesActive)
    {
        DMDAVecGetArray(da, les->lNu_t, &lnu_t);
    }

    if(flags->isAeqnActive)
    {
        DMDAVecGetArray(da,  ueqn->access->aeqn->lAlpha,       &alpha);
        DMDAVecGetArray(fda, ueqn->access->aeqn->lRhoFace_o,   &rhoFace_o);
        DMDAVecGetArray(fda, ueqn->access->aeqn->lRhoFace,     &rhoFace);
        DMDAVecGetArray(fda,  ueqn->access->aeqn->lDivMean,    &divAlpha);
        DMDAVecGetArray(fda,  ueqn->Ucont_o,                   &ucont_o);
    }

    // damping viscosity for fringe region advection damping
    PetscReal nuD, nuDY;

    // fringe region parameters (set only if active)
    PetscReal xS, yS;
    PetscReal xE, yE;
    PetscReal xDS, yDS;
    PetscReal xDE, yDE;

    PetscInt  advectionDamping = 0, advectionDampingY = 0;
	PetscReal advDampH = 0, advDampYH = 0;

    if(ueqn->access->flags->isAdvectionDampingXActive)
    {
        xS     = ueqn->access->abl->advDampingXStart;
        xE     = ueqn->access->abl->advDampingXEnd;
        xDE    = ueqn->access->abl->advDampingXDeltaEnd;
        xDS    = ueqn->access->abl->advDampingXDeltaStart;

        advectionDamping = 1;

        advDampH = ueqn->access->abl->hInv - 0.5*ueqn->access->abl->dInv;
    }
    else
    {
        nuD = 1.0;
    }

    if(ueqn->access->flags->isAdvectionDampingYActive)
    {
        yS     = ueqn->access->abl->advDampingYStart;
        yE     = ueqn->access->abl->advDampingYEnd;
        yDE    = ueqn->access->abl->advDampingYDeltaEnd;
        yDS    = ueqn->access->abl->advDampingYDeltaStart;

        advectionDampingY = 1;

        advDampYH = ueqn->access->abl->hInv - 0.5*ueqn->access->abl->dInv;
    }
    else
    {
        nuDY = 1.0;
    }

    // Setup divergence scheme context (initialize once to avoid runtime branching)
    DivSchemeAccess divAccs{};
    divAccs.mesh      = mesh;
    divAccs.ucat      = ucat;
    divAccs.ucont     = ucont;
    divAccs.nvert     = nvert;
    divAccs.meshTag   = meshTag;
    divAccs.limiter   = limiter;
    divAccs.aj        = aj;         
    divAccs.csi       = csi;
    divAccs.eta       = eta;
    divAccs.zet       = zet;
    divAccs.mx        = mx;
    divAccs.my        = my;
    divAccs.mz        = mz;
    divAccs.hyperVisc = ueqn->hyperVisc;

    MomentumFaceWorkspace work;
    PetscErrorCode error = work.get(da, lxe-xs);
    CHKERRQ(error);

    MomentumFaceContext faces(ueqn, divAccs, formMode);
    faces.ucont_o = ucont_o;
    faces.rhoFace = rhoFace;
    faces.divAlpha = divAlpha;
    faces.viscIBM1 = viscIBM1;
    faces.viscIBM2 = viscIBM2;
    faces.viscIBM3 = viscIBM3;
    faces.alpha = alpha;
    faces.lnu_t = lnu_t;

    for (k=lzs; k<lze; k++)
    {
        for (j=lys; j<lye; j++)
        {
            faces.prepareIFaceRow(k, j, xs, lxe, visc1[k][j], work);
            if(computeConvection)
            {
                if(faces.centralScheme[0])
                    centralMomentumFaceRow(lxe-xs, &div1[k][j][xs],
                        &ucat[k][j][xs], &ucat[k][j][xs+1], work.flux);
                else
                    scaleMomentumFaceRow(lxe-xs, &div1[k][j][xs], work.velocity, work.flux);
            }
            if(computeViscosity)
                addMomentumViscousFaceRow<0>(lxe-xs, &visc1[k][j][xs], work.dc, work.de, work.dz,
                    &icsi[k][j][xs], &ieta[k][j][xs], &izet[k][j][xs], &iaj[k][j][xs], work.nuRho);
        }
    }

    for (k=lzs; k<lze; k++)
    {
        for (j=ys; j<lye; j++)
        {
            faces.prepareJFaceRow(k, j, lxs, lxe, visc2[k][j], work);
            if(computeConvection)
            {
                if(faces.centralScheme[1])
                    centralMomentumFaceRow(lxe-lxs, &div2[k][j][lxs],
                        &ucat[k][j][lxs], &ucat[k][j+1][lxs], work.flux);
                else
                    scaleMomentumFaceRow(lxe-lxs, &div2[k][j][lxs], work.velocity, work.flux);
            }
            if(computeViscosity)
                addMomentumViscousFaceRow<1>(lxe-lxs, &visc2[k][j][lxs], work.dc, work.de, work.dz,
                    &jcsi[k][j][lxs], &jeta[k][j][lxs], &jzet[k][j][lxs], &jaj[k][j][lxs], work.nuRho);
        }
    }

    for (k=zs; k<lze; k++)
    {
        for (j=lys; j<lye; j++)
        {
            faces.prepareKFaceRow(k, j, lxs, lxe, visc3[k][j], work);
            if(computeConvection)
            {
                if(faces.centralScheme[2])
                    centralMomentumFaceRow(lxe-lxs, &div3[k][j][lxs],
                        &ucat[k][j][lxs], &ucat[k+1][j][lxs], work.flux);
                else
                    scaleMomentumFaceRow(lxe-lxs, &div3[k][j][lxs], work.velocity, work.flux);
            }
            if(computeViscosity)
                addMomentumViscousFaceRow<2>(lxe-lxs, &visc3[k][j][lxs], work.dc, work.de, work.dz,
                    &kcsi[k][j][lxs], &keta[k][j][lxs], &kzet[k][j][lxs], &kaj[k][j][lxs], work.nuRho);
        }
    }

    error = work.restore(da);
    CHKERRQ(error);

    // restore distributed arrays and scatter local to local
    DMDAVecRestoreArray(fda, ueqn->lDiv1, &div1);
    DMDAVecRestoreArray(fda, ueqn->lDiv2, &div2);
    DMDAVecRestoreArray(fda, ueqn->lDiv3, &div3);

    // restore all arrays before posting scatters so all 6 can be pipelined
    DMDAVecRestoreArray(fda, ueqn->lVisc1, &visc1);
    DMDAVecRestoreArray(fda, ueqn->lVisc2, &visc2);
    DMDAVecRestoreArray(fda, ueqn->lVisc3, &visc3);

    if(flags->isIBMActive)
    {
        DMDAVecRestoreArray(fda, ueqn->lViscIBM1, &viscIBM1);
        DMDAVecRestoreArray(fda, ueqn->lViscIBM2, &viscIBM2);
        DMDAVecRestoreArray(fda, ueqn->lViscIBM3, &viscIBM3);
    }

    // update inter-processor ghost values for divergence and viscous contributions 
    DMLocalToLocalBegin(fda, ueqn->lDiv1,  INSERT_VALUES, ueqn->lDiv1);
    DMLocalToLocalEnd  (fda, ueqn->lDiv1,  INSERT_VALUES, ueqn->lDiv1);
    DMLocalToLocalBegin(fda, ueqn->lDiv2,  INSERT_VALUES, ueqn->lDiv2);
    DMLocalToLocalEnd  (fda, ueqn->lDiv2,  INSERT_VALUES, ueqn->lDiv2);
    DMLocalToLocalBegin(fda, ueqn->lDiv3,  INSERT_VALUES, ueqn->lDiv3);
    DMLocalToLocalEnd  (fda, ueqn->lDiv3,  INSERT_VALUES, ueqn->lDiv3);
    DMLocalToLocalBegin(fda, ueqn->lVisc1, INSERT_VALUES, ueqn->lVisc1);
    DMLocalToLocalEnd  (fda, ueqn->lVisc1, INSERT_VALUES, ueqn->lVisc1);
    DMLocalToLocalBegin(fda, ueqn->lVisc2, INSERT_VALUES, ueqn->lVisc2);
    DMLocalToLocalEnd  (fda, ueqn->lVisc2, INSERT_VALUES, ueqn->lVisc2);
    DMLocalToLocalBegin(fda, ueqn->lVisc3, INSERT_VALUES, ueqn->lVisc3);
    DMLocalToLocalEnd  (fda, ueqn->lVisc3, INSERT_VALUES, ueqn->lVisc3);

    // add LES strucural model contribution in contravariant form
    if(computeViscosity && ueqn->access->flags->isLesActive && (les->model == BAMD || les->model == BV))
    {
        updateLESStructuralModelContravariantForm(les); 
    }

    // ---------------------------------------------------------------------- //
    // FORM THE RIGHT HAND SIDE AT CELL CENTERS                               //
    // ---------------------------------------------------------------------- //

    resetFacePeriodicFluxesVector(mesh, ueqn->lDiv1,   ueqn->lDiv1,   "localToLocal");
    resetFacePeriodicFluxesVector(mesh, ueqn->lDiv2,   ueqn->lDiv2,   "localToLocal");
    resetFacePeriodicFluxesVector(mesh, ueqn->lDiv3,   ueqn->lDiv3,   "localToLocal");
    resetFacePeriodicFluxesVector(mesh, ueqn->lVisc1,  ueqn->lVisc1,  "localToLocal");
    resetFacePeriodicFluxesVector(mesh, ueqn->lVisc2,  ueqn->lVisc2,  "localToLocal");
    resetFacePeriodicFluxesVector(mesh, ueqn->lVisc3,  ueqn->lVisc3,  "localToLocal");

    // get the arrays
    DMDAVecGetArray(fda, ueqn->lDiv1, &div1);
    DMDAVecGetArray(fda, ueqn->lDiv2, &div2);
    DMDAVecGetArray(fda, ueqn->lDiv3, &div3);

    DMDAVecGetArray(fda, ueqn->lVisc1, &visc1);
    DMDAVecGetArray(fda, ueqn->lVisc2, &visc2);
    DMDAVecGetArray(fda, ueqn->lVisc3, &visc3);

    DMDAVecGetArray(fda, ueqn->lFp, &fp);

    // loop over cells and compute fp (viscous + divergence contributions)
    for (k=lzs; k<lze; k++)
    {
        for (j=lys; j<lye; j++)
        {
            if(computeConvection)
            {
                addMomentumFluxDivergenceRow
                (
                    lxe-lxs, &fp[k][j][lxs], &div1[k][j][lxs],
                    &div2[k][j][lxs], &div2[k][j-1][lxs],
                    &div3[k][j][lxs], &div3[k-1][j][lxs]
                );

                if(advectionDamping || advectionDampingY)
                {
                    for (i=lxs; i<lxe; i++)
                    {
                        PetscReal height = cent[k][j][i].z - mesh->grndLevel;
                        if(advectionDamping)
                        {
                            nuD = viscStipaDelta(xS, xE, xDS, xDE, cent[k][j][i].x, height, advDampH);
                            fp[k][j][i].z = nuD * fp[k][j][i].z;
                        }
                        if(advectionDampingY)
                        {
                            nuDY = viscStipaDelta(yS, yE, yDS, yDE, cent[k][j][i].y, height, advDampYH);
                            fp[k][j][i].z = nuDY * fp[k][j][i].z;
                        }
                    }
                }
            }

            if(computeViscosity && !ueqn->inviscid)
            {
                addMomentumFluxDivergenceRow
                (
                    lxe-lxs, &fp[k][j][lxs], &visc1[k][j][lxs],
                    &visc2[k][j][lxs], &visc2[k][j-1][lxs],
                    &visc3[k][j][lxs], &visc3[k-1][j][lxs]
                );
            }
        }
    }

    if(!mesh->i_periodic && !mesh->ii_periodic)
    {
        if(lxs <= 1 && lxe > 1)
            for (k=lzs; k<lze; k++)
                for (j=lys; j<lye; j++)
                    fp[k][j][0] = fp[k][j][1];
        if(lxs <= mx-2 && lxe > mx-2)
            for (k=lzs; k<lze; k++)
                for (j=lys; j<lye; j++)
                    fp[k][j][mx-1] = fp[k][j][mx-2];
    }
    if(!mesh->j_periodic && !mesh->jj_periodic)
    {
        if(lys <= 1 && lye > 1)
            for (k=lzs; k<lze; k++)
                for (i=lxs; i<lxe; i++)
                    fp[k][0][i] = fp[k][1][i];
        if(lys <= my-2 && lye > my-2)
            for (k=lzs; k<lze; k++)
                for (i=lxs; i<lxe; i++)
                    fp[k][my-1][i] = fp[k][my-2][i];
    }
    if(!mesh->k_periodic && !mesh->kk_periodic)
    {
        if(lzs <= 1 && lze > 1)
            for (j=lys; j<lye; j++)
                for (i=lxs; i<lxe; i++)
                    fp[0][j][i] = fp[1][j][i];
        if(lzs <= mz-2 && lze > mz-2)
            for (j=lys; j<lye; j++)
                for (i=lxs; i<lxe; i++)
                    fp[mz-1][j][i] = fp[mz-2][j][i];
    }

    DMDAVecRestoreArray(fda, ueqn->lFp, &fp);

    DMLocalToLocalBegin(fda, ueqn->lFp, INSERT_VALUES, ueqn->lFp);
    DMLocalToLocalEnd  (fda, ueqn->lFp, INSERT_VALUES, ueqn->lFp);

    resetCellPeriodicFluxes(mesh, ueqn->lFp, ueqn->lFp, "vector", "localToLocal");

    // ---------------------------------------------------------------------- //
    // INTERPOLATE AT CELL FACES AND DOT WITH FACE AREA VECTORS               //
    // ---------------------------------------------------------------------- //

    DMDAVecGetArray(fda, ueqn->lFp, &fp);

    for (k=lzs; k<lze; k++)
    {
        for (j=lys; j<lye; j++)
        {
            interpolateMomentumRhsRow
            (
                lxe-lxs, scale, &rhs[k][j][lxs],
                &fp[k][j][lxs], &fp[k][j+1][lxs], &fp[k+1][j][lxs],
                &csi[k][j][lxs], &eta[k][j][lxs], &eta[k][j+1][lxs],
                &zet[k][j][lxs], &zet[k+1][j][lxs],
                &iaj[k][j][lxs], &jaj[k][j][lxs], &kaj[k][j][lxs]
            );
        }
    }

    DMDAVecRestoreArray(fda, ueqn->lUcont, &ucont);
    DMDAVecRestoreArray(fda, ueqn->lUcat,  &ucat);
    DMDAVecRestoreArray(fda, Rhs,  &rhs);

    // restore fundamental distributed arrays
    DMDAVecRestoreArray(fda, mesh->lCsi, &csi);
    DMDAVecRestoreArray(fda, mesh->lEta, &eta);
    DMDAVecRestoreArray(fda, mesh->lZet, &zet);

    DMDAVecRestoreArray(fda, mesh->lICsi, &icsi);
    DMDAVecRestoreArray(fda, mesh->lIEta, &ieta);
    DMDAVecRestoreArray(fda, mesh->lIZet, &izet);

    DMDAVecRestoreArray(fda, mesh->lJCsi, &jcsi);
    DMDAVecRestoreArray(fda, mesh->lJEta, &jeta);
    DMDAVecRestoreArray(fda, mesh->lJZet, &jzet);

    DMDAVecRestoreArray(fda, mesh->lKCsi, &kcsi);
    DMDAVecRestoreArray(fda, mesh->lKEta, &keta);
    DMDAVecRestoreArray(fda, mesh->lKZet, &kzet);

    DMDAVecRestoreArray(da, mesh->lAj, &aj);
    DMDAVecRestoreArray(da, mesh->lIAj, &iaj);
    DMDAVecRestoreArray(da, mesh->lJAj, &jaj);
    DMDAVecRestoreArray(da, mesh->lKAj, &kaj);

    DMDAVecRestoreArray(fda, mesh->lCent,  &cent);

    DMDAVecRestoreArray(da,  mesh->lNvert, &nvert);
    DMDAVecRestoreArray(da,  mesh->lmeshTag, &meshTag);
    DMDAVecRestoreArray(fda, mesh->fluxLimiter, &limiter);

    DMDAVecRestoreArray(fda, ueqn->lFp, &fp);

    DMDAVecRestoreArray(fda, ueqn->lDiv1, &div1);
    DMDAVecRestoreArray(fda, ueqn->lDiv2, &div2);
    DMDAVecRestoreArray(fda, ueqn->lDiv3, &div3);

    DMDAVecRestoreArray(fda, ueqn->lVisc1, &visc1);
    DMDAVecRestoreArray(fda, ueqn->lVisc2, &visc2);
    DMDAVecRestoreArray(fda, ueqn->lVisc3, &visc3);

    if(ueqn->access->flags->isLesActive)
    {
        DMDAVecRestoreArray(da, les->lNu_t, &lnu_t);
    }

    if(flags->isAeqnActive)
    {
        DMDAVecRestoreArray(da,  ueqn->access->aeqn->lAlpha,       &alpha);
        DMDAVecRestoreArray(fda, ueqn->access->aeqn->lRhoFace_o,   &rhoFace_o);
        DMDAVecRestoreArray(fda, ueqn->access->aeqn->lRhoFace,     &rhoFace);
        DMDAVecRestoreArray(fda,  ueqn->access->aeqn->lDivMean,    &divAlpha);
        DMDAVecRestoreArray(fda,  ueqn->Ucont_o,                   &ucont_o);
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode UeqnSNES(ueqn_ *ueqn)
{
    mesh_  *mesh  = ueqn->access->mesh;
    clock_ *clock = ueqn->access->clock;

    PetscReal     norm;
    PetscInt      iter;
    PetscReal     ts,te;

    PetscTime(&ts);
    PetscPrintf(mesh->MESH_COMM, "CN%s: Solving for Ucont, Initial residual = ", ueqn->solverType.c_str());

    // build the constant-RHS buffer for this time step
    VecSet(ueqn->bU, 0.0);

    /*
    // BUOYANCY AND PRESSURE GRADIENT ARE MOVED TO POISSON SOLVE

    // 1. pressure gradient
    VecCopy(ueqn->dP, ueqn->bU);

    // 1.1 density gradient for multiphase
    if(ueqn->access->flags->isAeqnActive)
    {
        VecAXPY(ueqn->bU, -1.0, ueqn->access->aeqn->lGradRho);
    }

    VecScale(ueqn->bU, -1.0);

    // 2. buoyancy (explicit for first step, AB2 for subsequent steps)
    if(ueqn->access->flags->isTeqnActive)
    {
        teqn_ *teqn = ueqn->access->teqn;
        
        if(clock->it > clock->itStart)
        {
            VecAXPY(ueqn->bU,  3.0/2.0, teqn->lGradRhoK);
            VecAXPY(ueqn->bU,  -1.0/2.0, teqn->lGradRhoK_o);
        }
        else
        {
            VecAXPY(ueqn->bU, 1.0, teqn->lGradRhoK);
        }
    }

    // 3. explicit filtering (will be removed in future versions)
    if
    (
        ueqn->hyperVisc4i > 0.0 || 
        ueqn->hyperVisc4j > 0.0 || 
        ueqn->hyperVisc4k > 0.0
    )
    {
        hyperViscosityU(ueqn, ueqn->bU, 1.0);
    }
    */
    
    // 4. half Rhs for Crank-Nicolson time stepping 
    if(clock->it > clock->itStart)
        VecAXPY(ueqn->bU, 0.5, ueqn->Rhs_o);

    // 5. wind farm source
    if(ueqn->access->flags->isWindFarmActive)
        VecAXPY(ueqn->bU, 1.0, ueqn->access->farm->sourceFarmCont);

    // 6. source terms 
    if(ueqn->access->flags->isAblActive)
        if(ueqn->access->abl->controllerActive)
            sourceU(ueqn, ueqn->bU, 1.0);
    
    // initial guess is old velocity (might change that in the future but it doesnt make a big difference)
    VecCopy(ueqn->Ucont_o, ueqn->Utmp);

    // solve momentum equation 
    SNESSolve(ueqn->snesU, PETSC_NULL, ueqn->Utmp);
    SNESGetFunctionNorm(ueqn->snesU, &norm);
    SNESGetIterationNumber(ueqn->snesU, &iter);

    // report total inner linear iterations (= total MatMFFD FormU calls for J*v)
    PetscInt linIter = 0;
    SNESGetLinearSolveIterations(ueqn->snesU, &linIter);

    // store the solution and global to local scatter
    VecCopy(ueqn->Utmp, ueqn->Ucont);
    DMGlobalToLocalBegin(mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);
    DMGlobalToLocalEnd  (mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);

    PetscTime(&te);
    PetscPrintf(mesh->MESH_COMM,"Final residual = %e, Iterations = %ld (linear = %ld), Elapsed Time = %lf\n", norm, iter, linIter, te-ts);

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode SNESFuncEval(SNES snes, Vec Ucont, Vec Rhs, void *ptr)
{
    ueqn_  *ueqn  = (ueqn_*)ptr;
    mesh_  *mesh  = ueqn->access->mesh;
    clock_ *clock = ueqn->access->clock;

    VecCopy(Ucont, ueqn->Ucont);

    // scatter new contravariant velocity values
    DMGlobalToLocalBegin(mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);
    DMGlobalToLocalEnd  (mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);

    // reset no penetration fluxes to zero (override numerical errors)
    resetNoPenetrationFluxes(ueqn);

    // reset contravariant periodic fluxes to be consistent if the flow is periodic
    resetFacePeriodicFluxesVector(mesh, ueqn->Ucont, ueqn->lUcont, "globalToLocal");

    // transform to cartesian
    contravariantToCartesian(ueqn);

    // reset cartesian periodic fluxes to be consistent if the flow is periodic
    resetCellPeriodicFluxes(ueqn->access->mesh, ueqn->Ucat, ueqn->lUcat, "vector", "globalToLocal");

    /*
    ALL BOUNDARY FLUXES SHOULD BE FIXED (will be removed in future versions)
    if(ueqn->access->flags->isIBMActive)
    {
        UpdateImmersedBCs(ueqn->access->ibm);
    }

    if(ueqn->access->flags->isOversetActive)
    {
        setBackgroundBC(mesh);
    }
    */

    // initialize Rhs from the prebuilt constant-RHS buffer (bU).
    VecCopy(ueqn->bU, Rhs);

    // scaling factotor (scale is 1 for the first time step (BDF1), 0.5 for subsequent steps CN)
    PetscReal scale = (clock->it > clock->itStart) ? 0.5 : 1.0;

    // implicit convection and diffusion terms 
    FormU(ueqn, Rhs, scale);

    // implicit Coriolis term
    if(ueqn->access->flags->isAblActive && ueqn->access->abl->coriolisActive)
        Coriolis(ueqn, Rhs, 1.0);

    // implicit canopy term
    if(ueqn->access->flags->isCanopyActive)
        CanopyForce(ueqn, Rhs, 1.0);

    // implicit damping terms 
    if
    (
        ueqn->access->flags->isXDampingActive ||
        ueqn->access->flags->isYDampingActive ||
        ueqn->access->flags->isZDampingActive ||
        ueqn->access->flags->isKLeftRayleighDampingActive ||
        ueqn->access->flags->isKRightRayleighDampingActive ||
        ueqn->access->flags->isKLeftAlphaDampingActive ||
        ueqn->access->flags->isKRightAlphaDampingActive
    )
    {
        dampingSourceU(ueqn, Rhs, 1.0);  
    }

    // bulk-gradient pressure forcing
    if(ueqn->access->flags->isBulkGradPForcingActive)
    {
        bulkGradPForcing(ueqn, Rhs, 1.0);
    } 

    // mean pressure gradient forcing
    if(ueqn->access->flags->isMeanGradPForcingActive)
    {
        meanGradPForcing(ueqn, Rhs, 1.0);
    }

    // multiply for dt
    VecScale(Rhs, clock->dt);
    
    // set the Rhs to zero at non-resolved cell faces (override numerical errors)
    resetNonResolvedCellFaces(mesh, Rhs);

    // divide Rhs by rho and add density source term
    if(ueqn->access->flags->isAeqnActive)
    {
        RhsByRho(ueqn, Rhs, ueqn->access->aeqn->lRhoFace);
        UdRhoDt(ueqn, Rhs, ueqn->Ucont_o, ueqn->access->aeqn->lRhoFace, ueqn->access->aeqn->lRhoFace_o, 1.0);
    }

    // add time derivative contribution
    VecAXPY(Rhs, -1.0, Ucont);
    VecAXPY(Rhs,  1.0, ueqn->Ucont_o);
    
    return(0);
}

//***************************************************************************************************************//

PetscErrorCode ExplicitRhsU(ueqn_ *ueqn, PetscInt formMode)
{
    mesh_  *mesh  = ueqn->access->mesh;
    clock_ *clock = ueqn->access->clock;

    // reset no penetration fluxes to zero (override numerical errors)
    resetNoPenetrationFluxes(ueqn);

    // reset contravariant periodic fluxes to be consistent if the flow is periodic
    resetFacePeriodicFluxesVector(mesh, ueqn->Ucont, ueqn->lUcont, "globalToLocal");

    // transform to cartesian
    contravariantToCartesian(ueqn);

    // reset cartesian periodic fluxes to be consistent if the flow is periodic
    resetCellPeriodicFluxes(ueqn->access->mesh, ueqn->Ucat, ueqn->lUcat, "vector", "globalToLocal");

    VecSet(ueqn->Rhs, 0.0);

    /*
    ALL BOUNDARY FLUXES SHOULD BE FIXED (will be removed in future versions)
    if(ueqn->access->flags->isOversetActive)
    {
        setBackgroundBC(mesh);;
    }

    if(ueqn->access->flags->isIBMActive)
    {
        UpdateImmersedBCs(ueqn->access->ibm);
    }
    */

    /*
    // BUOYANCY AND PRESSURE GRADIENT ARE MOVED TO POISSON SOLVE

    // 1. pressure gradient
    VecCopy(ueqn->dP, ueqn->Rhs);

    // 1.1 density gradient for multiphase
    if(ueqn->access->flags->isAeqnActive)
    {
        VecAXPY(ueqn->Rhs, -1.0, ueqn->access->aeqn->lGradRho);
    }

    VecScale(ueqn->Rhs, -1.0);

    // 2. buoyancy (explicit for first step, AB2 for subsequent steps)
    if(ueqn->access->flags->isTeqnActive)
    {
        teqn_ *teqn = ueqn->access->teqn;
        
        if(clock->it > clock->itStart)
        {
            VecAXPY(ueqn->Rhs, 3.0/2.0, teqn->lGradRhoK);
            VecAXPY(ueqn->Rhs, -1.0/2.0, teqn->lGradRhoK_o);
        }
        else
        {
            VecAXPY(ueqn->Rhs, 1.0, teqn->lGradRhoK);
        }
    }

    // 3. explicit filtering (will be removed in future versions)
    if
    (
        ueqn->hyperVisc4i > 0.0 || 
        ueqn->hyperVisc4j > 0.0 || 
        ueqn->hyperVisc4k > 0.0
    )
    {
        hyperViscosityU(ueqn, ueqn->Rhs, 1.0);
    }
    */

    // 4. wind farm source
    if(ueqn->access->flags->isWindFarmActive)
    {
        VecAXPY(ueqn->Rhs, 1.0, ueqn->access->farm->sourceFarmCont);
    }

    // 5. convection and diffusion terms
    FormU(ueqn, ueqn->Rhs, 1.0, formMode);

    // 6. coriolis term
    if(ueqn->access->flags->isAblActive)
    {
        if(ueqn->access->abl->coriolisActive)
        {
            Coriolis(ueqn, ueqn->Rhs, 1.0);
        }
    }

    // 7. canopy force
    if(ueqn->access->flags->isCanopyActive)
    {
        CanopyForce(ueqn, ueqn->Rhs, 1.0);
    }

    // 8. add driving source terms
    if(ueqn->access->flags->isAblActive)
    {
        if(ueqn->access->abl->controllerActive)
        {
            sourceU(ueqn, ueqn->Rhs, 1.0);
        }
    }

    // 9. sponge/Rayleigh damping
    if
    (
        ueqn->access->flags->isXDampingActive ||
        ueqn->access->flags->isYDampingActive ||
        ueqn->access->flags->isZDampingActive ||
        ueqn->access->flags->isKLeftRayleighDampingActive ||
        ueqn->access->flags->isKRightRayleighDampingActive ||
        ueqn->access->flags->isKLeftAlphaDampingActive ||
        ueqn->access->flags->isKRightAlphaDampingActive
    )
    {
        dampingSourceU(ueqn, ueqn->Rhs, 1.0);
    }

    // 10. bulk-gradient pressure forcing
    if(ueqn->access->flags->isBulkGradPForcingActive)
    {
        bulkGradPForcing(ueqn, ueqn->Rhs, 1.0);
    }

    // 11. mean pressure gradient forcing
    if(ueqn->access->flags->isMeanGradPForcingActive)
    {
        meanGradPForcing(ueqn, ueqn->Rhs, 1.0);
    }

    // set the Rhs to zero at non-resolved cell faces (override numerical errors)
    resetNonResolvedCellFaces(mesh, ueqn->Rhs);

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode UeqnFE(ueqn_ *ueqn)
{
    mesh_  *mesh  = ueqn->access->mesh;
    clock_ *clock = ueqn->access->clock;

    PetscReal ts,te;

    PetscTime(&ts);
    PetscPrintf(mesh->MESH_COMM, "FE%s: Solving for Ucont, ", ueqn->solverType.c_str());

    // compute the right hand side
    ExplicitRhsU(ueqn);

    // multiply by dt
    VecScale(ueqn->Rhs, clock->dt);

    // divide Rhs by rho and add density source term
    if(ueqn->access->flags->isAeqnActive)
    {
        RhsByRho(ueqn, ueqn->Rhs, ueqn->access->aeqn->lRhoFace);
        UdRhoDt(ueqn, ueqn->Rhs, ueqn->Ucont_o, ueqn->access->aeqn->lRhoFace, ueqn->access->aeqn->lRhoFace_o, 1.0);
    }

    // add time derivative term
    VecAXPY(ueqn->Rhs, 1, ueqn->Ucont_o);

    // store the solution
    VecCopy(ueqn->Rhs,  ueqn->Ucont);

    // scatter to local values
    DMGlobalToLocalBegin(mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);
    DMGlobalToLocalEnd(mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);

    // compute elapsed time
    PetscTime(&te);
    PetscPrintf(mesh->MESH_COMM,"Elapsed Time = %f\n", te-ts);

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode UeqnRK4(ueqn_ *ueqn)
{
    mesh_  *mesh  = ueqn->access->mesh;
    clock_ *clock = ueqn->access->clock;

    PetscReal ts,te;

    PetscTime(&ts);
    PetscPrintf(mesh->MESH_COMM, "RK4%s: Solving for Ucont, Stage ",ueqn->solverType.c_str());

    PetscInt  s = 4;
    PetscReal b[4];
    PetscReal a[4];

    b[0] = 1.0 / 6.0;
    b[1] = 1.0 / 3.0;
    b[2] = 1.0 / 3.0;
    b[3] = 1.0 / 6.0;

    a[0] = 0.0;
    a[1] = 0.5;
    a[2] = 0.5;
    a[3] = 1.0;

    PetscReal dt = clock->dt;

    // Ucont_o contribution
    VecCopy(ueqn->Ucont_o, ueqn->Utmp);

    // contribution from K2, K3, K4
    for (PetscInt i=0; i<s; i++)
    {
        PetscPrintf(mesh->MESH_COMM, "%ld, ", i+1);

        // compute intermediate U guess and evaluate RHS
        if(i!=0)
        {
            VecWAXPY(ueqn->Ucont, a[i] * dt, ueqn->Rhs, ueqn->Ucont_o);
            DMGlobalToLocalBegin(mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);
            DMGlobalToLocalEnd(mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);
        }

        // compute function guess
        ExplicitRhsU(ueqn);

        // add contribution from K1, K2, K3, K4
        VecAXPY(ueqn->Utmp, dt * b[i], ueqn->Rhs);
    }

    VecCopy(ueqn->Utmp, ueqn->Ucont);
    DMGlobalToLocalBegin(mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);
    DMGlobalToLocalEnd(mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);

    // compute elapsed time
    PetscTime(&te);
    PetscPrintf(mesh->MESH_COMM,"Elapsed Time = %f\n", te-ts);

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode UeqnRK3CN_W(ueqn_ *ueqn)
{
    mesh_  *mesh  = ueqn->access->mesh;
    aeqn_  *aeqn;
    clock_ *clock = ueqn->access->clock;

    Vec rhoStage_o;
    
    PetscReal ts, te;
    PetscTime(&ts);
    PetscPrintf(mesh->MESH_COMM, "RK3WCN%s: Solving for Ucont, Stage ",ueqn->solverType.c_str());

    PetscInt  s = 3;
    PetscReal beta[3]   = {8.0/15.0,  5.0/12.0, 3.0/4.0 };
    PetscReal gamma[3]  = {4.0/15.0,  1.0/15.0, 1.0/6.0 };
    PetscReal delta[3]  = {0.0     , 17.0/60.0, 5.0/12.0};
    PetscReal dtf[3]    = {8.0/15.0,    2.0/3.0, 1.0};

    PetscReal dt = clock->dt;

    // initialize old explicit convective terms (and others)
    VecSet(ueqn->Rhs_o, 0.0); 

    if(ueqn->access->flags->isAeqnActive)
    {
        aeqn  = ueqn->access->aeqn;

        // calculate rhoStage for multiphase
        VecDuplicate(aeqn->lRhoFace, &rhoStage_o);
        
        // set rho stage new to old density
        VecCopy     (aeqn->lRhoFace_o, aeqn->lRhoFaceStage); 
    }

    for (PetscInt i=0; i<s; i++)
    {
        PetscPrintf(mesh->MESH_COMM, "%ld, ", i+1);

        if(ueqn->access->flags->isAeqnActive)
        {
            // transfer new stage density to old stage density
            VecCopy(aeqn->lRhoFaceStage, rhoStage_o); 
            
            // linear combination of old and new density current stage
            VecCopy(aeqn->lRhoFace_o, aeqn->lRhoFaceStage); 
            VecAXPBY(aeqn->lRhoFaceStage, dtf[i], 1.0 - dtf[i], aeqn->lRhoFace);
        }

        // compute advection and other explicit using Ucont from previous stage (U^n at stage 1)
        ExplicitRhsU(ueqn, 1); 

        // compute viscous and other explicit using Ucont from previous stage (U^n at stage 1)
        VecSet(ueqn->RhsVisc, 0.0); 
        FormU(ueqn, ueqn->RhsVisc, 1.0, 2);
        resetNonResolvedCellFaces(mesh, ueqn->RhsVisc);

        // initialize the right hand side for the linear system
        VecSet(ueqn->bU, 0.0);

        // divide Rhs by rho and add density source term
        if(ueqn->access->flags->isAeqnActive)
        {
            RhsByRho(ueqn, ueqn->Rhs, aeqn->lRhoFaceStage);
            RhsByRho(ueqn, ueqn->RhsVisc, aeqn->lRhoFaceStage);
            UdRhoDt(ueqn, ueqn->bU, ueqn->Ucont, aeqn->lRhoFaceStage, rhoStage_o, 1.0);
        }

        // contribution from previous stage solution (U^n at stage 1, alpha = 1 for all stages) - contains BCs
        VecAXPY(ueqn->bU, 1.0, ueqn->Ucont);

        // contribution from beta * dt * advection (and other explicit terms)
        VecAXPY(ueqn->bU, dt * beta[i], ueqn->Rhs); // explicit part 

        // contribution from delta * dt * advection_old (and other explicit terms)
        VecAXPY(ueqn->bU, -1.0 * dt * delta[i], ueqn->Rhs_o); // explicit part 
        
        // conntribution from gamma * dt * viscosity (already divided by rhoStage if multiphase)
        VecAXPY(ueqn->bU, dt * gamma[i], ueqn->RhsVisc); // explicit part

		// initial guess for KSP solve: explicit Euler 
        VecCopy(ueqn->bU, ueqn->Utmp);  

        // add contribution from gamma * dt * viscosity (implicit part)
        VecAXPY(ueqn->Utmp, dt * gamma[i], ueqn->RhsVisc); 

        // change dt 
        clock->dt = dt * gamma[i];

		// solve linear system
        KSPSolve(ueqn->kspIMEX, ueqn->bU, ueqn->Utmp);

        // reset dt 
        clock->dt = dt;  

        // store the solution 
        VecCopy(ueqn->Utmp, ueqn->Ucont);
        DMGlobalToLocalBegin(mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);
        DMGlobalToLocalEnd(mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);

        // save explicit convective terms (and others) for next stage
        VecCopy(ueqn->Rhs, ueqn->Rhs_o);     
	}

    PetscReal norm;  PetscInt iter;
    KSPGetResidualNorm(ueqn->kspIMEX, &norm);
    KSPGetIterationNumber(ueqn->kspIMEX, &iter);

    if(ueqn->access->flags->isAeqnActive)
    {
        VecDestroy(&rhoStage_o);
    }

    // compute elapsed time
    PetscTime(&te);
    PetscPrintf(mesh->MESH_COMM, "Final Residual = %e, Iterations = %ld, Elapsed Time = %f\n", norm, iter, te-ts);
    
    return(0);
}

//***************************************************************************************************************//

PetscErrorCode UeqnRK3CN_SO(ueqn_ *ueqn)
{
    mesh_  *mesh  = ueqn->access->mesh;
    clock_ *clock = ueqn->access->clock;
    
    PetscReal ts, te;
    PetscTime(&ts);
    PetscPrintf(mesh->MESH_COMM, "RK3SOCN%s: Solving for Ucont, Stage ",ueqn->solverType.c_str());

    PetscInt  s = 3;
    PetscReal alpha[3]  = {1.0, 3.0/4.0, 1.0/3.0};
    PetscReal beta[3]   = {1.0, 1.0/4.0, 2.0/3.0};
    PetscReal gamma[3]  = {1.0/2.0, 1.0/8.0, 1.0/3.0};

    PetscReal dt = clock->dt;

    for (PetscInt i=0; i<s; i++)
    {
        
        PetscPrintf(mesh->MESH_COMM, "%ld, ", i+1);

        // compute advection and other explicit using Ucont from previous stage (U^n at stage 1)
        ExplicitRhsU(ueqn, 1);   

        // compute viscous and other explicit using Ucont from previous stage (U^n at stage 1)
        VecSet(ueqn->RhsVisc, 0.0); 
        FormU(ueqn, ueqn->RhsVisc, 1.0, 2);
        resetNonResolvedCellFaces(mesh, ueqn->RhsVisc);

        // contribution from alpha * U^n
        VecCopy(ueqn->Ucont_o, ueqn->bU); 
        VecScale(ueqn->bU, alpha[i]);

        // contribution from previous stage solution
        if(i > 0)
        {   
            PetscReal om_alpha = 1.0 - alpha[i];
            VecAXPY (ueqn->bU, om_alpha, ueqn->Ucont);
        }  

        // contribution from beta * dt * advection (and other explicit terms)
        VecAXPY(ueqn->bU, dt * beta[i], ueqn->Rhs); // explicit part 
        
        // conntribution from gamma * dt * viscosity
        VecAXPY(ueqn->bU, dt * gamma[i], ueqn->RhsVisc); 

		// initial guess for KSP solve: explicit Euler 
        VecCopy(ueqn->bU, ueqn->Utmp);  
        VecAXPY(ueqn->Utmp, dt * gamma[i], ueqn->RhsVisc); 

        // change dt 
        clock->dt = dt * gamma[i];

		// solve linear system
        KSPSolve(ueqn->kspIMEX, ueqn->bU, ueqn->Utmp);

        // reset dt 
        clock->dt = dt;

        // store the solution 
        VecCopy(ueqn->Utmp, ueqn->Ucont);
        DMGlobalToLocalBegin(mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);
        DMGlobalToLocalEnd(mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);

	}

    PetscReal norm;  PetscInt iter;
    KSPGetResidualNorm(ueqn->kspIMEX, &norm);
    KSPGetIterationNumber(ueqn->kspIMEX, &iter);

    // compute elapsed time
    PetscTime(&te);
    PetscPrintf(mesh->MESH_COMM, "Final Residual = %e, Iterations = %ld, Elapsed Time = %f\n", norm, iter, te-ts);
	
	return(0);
}

//***************************************************************************************************************//

PetscErrorCode UeqnABCN(ueqn_ *ueqn)
{
    mesh_  *mesh  = ueqn->access->mesh;
    clock_ *clock = ueqn->access->clock;

    PetscReal ts, te;
    PetscTime(&ts);
    PetscPrintf(mesh->MESH_COMM, "ABCN%s: Solving for Ucont, ",ueqn->solverType.c_str());

    ExplicitRhsU(ueqn, 1);

    // set convective and viscous RHS at U^n then build the right and side
    VecSet(ueqn->RhsVisc, 0.0); FormU(ueqn, ueqn->RhsVisc, 1.0, 2);
    VecSet(ueqn->RhsConv, 0.0); FormU(ueqn, ueqn->RhsConv, 1.0, 1);
    resetNonResolvedCellFaces(mesh, ueqn->RhsVisc);
    resetNonResolvedCellFaces(mesh, ueqn->RhsConv);
    
    // form explicit rhs 
    VecCopy(ueqn->Rhs, ueqn->bU);
    
    // add convection
    if(clock->it > clock->itStart)
    {
        // AB2: c1=3/2 (1.0 is already added by ExplicitRhsU), c2=-1/2 
        VecAXPY(ueqn->bU,  0.5, ueqn->RhsConv);   
        VecAXPY(ueqn->bU, -0.5, ueqn->RhsConv_o);
    }
    else
    {
        // forward Euler on first step 
        VecAXPY(ueqn->bU, 1.0, ueqn->Rhs);   
    }

    // add Crank-Nicolson viscous half (at the start this is fully implicit)
    if(clock->it > clock->itStart)
        VecAXPY(ueqn->bU, 0.5, ueqn->RhsVisc);

    // multiply by dt
    VecScale(ueqn->bU, clock->dt);

    // add U^n contribution: bU = U^n + dt * bU
    VecAXPY(ueqn->bU, 1.0, ueqn->Ucont_o);

    // form initial guess as explicit Euler estimate
    VecSet(ueqn->Utmp, 0.0); 
    if(clock->it > clock->itStart)
        VecAXPY(ueqn->Utmp, 0.5*clock->dt, ueqn->RhsVisc);
    else 
        VecAXPY(ueqn->Utmp, clock->dt, ueqn->RhsVisc);
    VecAXPY(ueqn->Utmp, 1.0, ueqn->bU);

    // solve linear system
    KSPSolve(ueqn->kspIMEX, ueqn->bU, ueqn->Utmp);

    PetscReal norm;  PetscInt iter;
    KSPGetResidualNorm(ueqn->kspIMEX, &norm);
    KSPGetIterationNumber(ueqn->kspIMEX, &iter);

    // Step 6: copy solution and scatter 
    VecCopy(ueqn->Utmp, ueqn->Ucont);
    DMGlobalToLocalBegin(mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);
    DMGlobalToLocalEnd  (mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);

    PetscTime(&te);
    PetscPrintf(mesh->MESH_COMM, "Final residual = %e, Iterations = %ld, Elapsed Time = %lf\n", norm, iter, te-ts);

    // save convection terms for next step (if using the most up to date after pressure and T it crashes)
    VecCopy(ueqn->RhsConv, ueqn->RhsConv_o);

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode IMEXMatVec(Mat A, Vec v, Vec Av)
{

    // IMEX MatShell operator: A*v = v - dt*scale*Visc(v)
    // Called by kspIMEX to solve the linear IMEX system A*U^{n+1} = U^n + dt*bU for every matrix-vector product during the iterative solve

    ueqn_  *ueqn;
    MatShellGetContext(A, (void**)&ueqn);

    mesh_  *mesh    = ueqn->access->mesh;
    clock_ *clock   = ueqn->access->clock;
    PetscReal dt    = clock->dt;
    PetscReal scale = 1.0;

    if 
    (
        clock->it > clock->itStart && 
        ueqn->ddtScheme != "RK3WCN" &&  // already scaled in clock->dt for RK3Wray/Spalart
        ueqn->ddtScheme != "RK3SOCN"    // already scaled in clock->dt for RK3 Shu-Osher
    )
    {
        scale = 0.5;   // Crank-Nicolson implicit half for subsequent steps
    }

    VecCopy(v, ueqn->Ucont);

    // scatter new contravariant velocity values
    DMGlobalToLocalBegin(mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);
    DMGlobalToLocalEnd  (mesh->fda, ueqn->Ucont, INSERT_VALUES, ueqn->lUcont);

    // reset no penetration fluxes to zero (override numerical errors)
    resetNoPenetrationFluxes(ueqn);

    // reset contravariant periodic fluxes to be consistent if the flow is periodic
    resetFacePeriodicFluxesVector(mesh, ueqn->Ucont, ueqn->lUcont, "globalToLocal");

    
    // transform to cartesian
    contravariantToCartesian(ueqn);

    // if(ueqn->access->flags->isIBMActive)
    // {
    //     UpdateImmersedBCs(ueqn->access->ibm);  
    // }

    if(ueqn->access->flags->isOversetActive)
    {
        setBackgroundBC(mesh);
    }

    // Av = v - dt*scale*Visc(v)
    VecSet(Av, 0.0); 
    FormU(ueqn, Av, -1.0*scale*dt, 2); 

    // divide RHS by rho for multiphase
    if(ueqn->access->flags->isAeqnActive)
    {
        RhsByRho(ueqn, Av, ueqn->access->aeqn->lRhoFaceStage);
    }

    resetNonResolvedCellFaces(mesh, Av);
    VecAXPY(Av, 1.0, v);
    
    return(0);
}

//***************************************************************************************************************//

PetscErrorCode IMEXMatGetDiagonal(Mat A, Vec diag)
{
    // this is a placeholder, this function is supposed to return the diagonal 
    // of the IMEX operator A, which is needed for the Jacobi preconditioner.
    ueqn_ *ueqn;
    MatShellGetContext(A, (void**)&ueqn);

    mesh_ *mesh = ueqn->access->mesh;
    clock_ *clock = ueqn->access->clock;
    PetscReal dt = clock->dt;
    PetscReal scale = 1.0;

    if (clock->it > clock->itStart &&
        ueqn->ddtScheme != "RK3WCN" &&
        ueqn->ddtScheme != "RK3SOCN")
    {
        scale = 0.5;
    }

    // Esempio: viscosità effettiva costante (puoi sostituire con un campo locale)
    PetscReal nu_eff = 1.0; // Sostituisci con la tua stima di viscosità

    PetscInt nlocal, i;
    VecGetLocalSize(diag, &nlocal);
    PetscScalar *d;
    VecGetArray(diag, &d);

    for (i = 0; i < nlocal; ++i)
    {
        // Diagonale: 1 + dt*scale*nu_eff (adatta se hai una stima locale)
        d[i] = 1.0 - dt * nu_eff;
    }

    VecRestoreArray(diag, &d);
    return 0;
}
