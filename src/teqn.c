//! \file  teqn.c
//! \brief Contains T equation function definitions

#include "include/base.h"
#include "include/domain.h"
#include "include/io.h"
#include "include/inline.h"

#include "sources/teqn_sources.h"
#include "solvers/teqn_solvers.h"

//***************************************************************************************************************//

PetscErrorCode SNESMonitorT(SNES snes, PetscInt iter, PetscReal rnorm, void* comm)
{
    MPI_Comm SNES_COMM = *(MPI_Comm*)comm;
    if(iter==1)
    {
        PetscPrintf(SNES_COMM,"%e, ", rnorm);
    }
    return(0);
}

//***************************************************************************************************************//

PetscErrorCode InitializeTEqn(teqn_ *teqn)
{
    if(teqn != NULL)
    {
        // set pointer to mesh
        mesh_  *mesh  = teqn->access->mesh;
        flags_ *flags = teqn->access->flags;

        // input file
        PetscOptionsInsertFile(mesh->MESH_COMM, PETSC_NULL, "control.dat", PETSC_TRUE);

        VecDuplicate(mesh->Nvert, &(teqn->TmprtTmp));    VecSet(teqn->TmprtTmp, 0.0);
        VecDuplicate(mesh->Nvert, &(teqn->Tmprt));       VecSet(teqn->Tmprt,    0.0);
        VecDuplicate(mesh->Nvert, &(teqn->Tmprt_o));     VecSet(teqn->Tmprt_o,  0.0);
        VecDuplicate(mesh->Nvert, &(teqn->bT));          VecSet(teqn->bT,        0.0);
        VecDuplicate(mesh->Nvert, &(teqn->Rhs));         VecSet(teqn->Rhs,      0.0);
        VecDuplicate(mesh->lAj,   &(teqn->lTmprt));      VecSet(teqn->lTmprt,   0.0);
        VecDuplicate(mesh->lAj,   &(teqn->lTmprt_o));    VecSet(teqn->lTmprt_o, 0.0);

        VecDuplicate(mesh->lCent, &(teqn->lDivT));       VecSet(teqn->lDivT,    0.0);
        VecDuplicate(mesh->lCent, &(teqn->lViscT));      VecSet(teqn->lViscT,   0.0);
        VecDuplicate(mesh->Nvert, &(teqn->sourceT));     VecSet(teqn->sourceT,  0.0);

        VecDuplicate(mesh->lAj,   &(teqn->lRhoK));        VecSet(teqn->lRhoK,   0.0);
        VecDuplicate(mesh->lCent,  &(teqn->lGradRhoK));  VecSet(teqn->lGradRhoK,   0.0);

        if(flags->isIBMActive)
        {
            VecDuplicate(mesh->lCent, &(teqn->lViscIBMT));   VecSet(teqn->lViscIBMT,  0.0);
        }

        // read time discretization scheme
        readDictWord("control.dat", "-dTdtScheme", &(teqn->ddtScheme));

        // create the SNES solver
        if(teqn->ddtScheme=="BE" || teqn->ddtScheme=="BDF2")
        {
            // default parameters
            teqn->solverType       = "SNES";
            teqn->absExitTol        = 1e-5;
            teqn->relExitTol        = 1e-30;

            PetscOptionsGetReal(PETSC_NULL, PETSC_NULL, "-absTolT",  &(teqn->absExitTol), PETSC_NULL);
            PetscOptionsGetReal(PETSC_NULL, PETSC_NULL, "-relTolT",  &(teqn->relExitTol), PETSC_NULL);

            SNESCreate    (mesh->MESH_COMM,&(teqn->snesT));
            SNESMonitorSet(teqn->snesT, SNESMonitorT, (void*)&(mesh->MESH_COMM), PETSC_NULL);

            // set the SNES evaluating function
            SNESSetFunction(teqn->snesT, teqn->Rhs, SNESFuncEvalT, (void *)teqn);

            // create jacobian matrix
            MatCreateSNESMF(teqn->snesT, &(teqn->JT));
            MatMFFDSetType (teqn->JT, MATMFFD_WP);
            SNESSetJacobian(teqn->snesT, teqn->JT, teqn->JT, MatMFFDComputeJacobian, (void *)teqn);

            // set SNES solver type
            SNESSetType(teqn->snesT, SNESNEWTONTR);           //SNESTR
            //SNESSetType(teqn->snesT, SNESNEWTONLS);         //SNESLS is better for stiff PDEs such as the one including IB but slower

            // set SNES solve and step failures
            SNESSetMaxLinearSolveFailures  (teqn->snesT,10000);
            SNESSetMaxNonlinearStepFailures(teqn->snesT,10000);
            SNESKSPSetUseEW(teqn->snesT, PETSC_TRUE);

            // set SNES Krylov Sub-Space parameters
            SNESKSPSetParametersEW(teqn->snesT,3,PETSC_DEFAULT,PETSC_DEFAULT,PETSC_DEFAULT,PETSC_DEFAULT,PETSC_DEFAULT,PETSC_DEFAULT);

            // SNES tolerances
            // 2nd arg: absolute tolerance
            // 3rd arg: relative tolerance
            // 4th arg: convergene tolerance in terms of the norm of the change in the solution |deltaU| / |U| < tol
            // 5th arg: maximum number of iterations
            // 6th arg: maximum function evaluations
            SNESSetTolerances(teqn->snesT, teqn->absExitTol, teqn->relExitTol, 1e-30, 20, 1000);

            SNESGetKSP(teqn->snesT, &(teqn->ksp));
            KSPGetPC  (teqn->ksp,&(teqn->pc));

            // set KSP solver type (default to GMRES)
            KSPSetType(teqn->ksp, KSPGMRES);

            //KSPSetInitialGuessNonzero(ksp, PETSC_TRUE);    //2009.09.22 poor performance
            //KSPSetInitialGuessKnoll(ksp, PETSC_TRUE);      //2009.09.22

            //KSPFischerGuess itg;
            //KSPFischerGuessCreate(ksp,1,100,&itg);
            //KSPSetFischerGuess(ksp, itg);                  //2009.09.22

            //KSPGMRESSetPreAllocateVectors(ksp);            --> crazy thing consumes memory

            // maybe one day add a preconditioner (at least Jacobi)
            PCSetType(teqn->pc, PCNONE);
            PetscReal rtol=teqn->relExitTol, atol=teqn->absExitTol, dtol=PETSC_DEFAULT;
            KSPSetTolerances(teqn->ksp, rtol, atol, dtol, 1000);

            // previous solution for BDF2
            if(teqn->ddtScheme == "BDF2")
            {
                VecDuplicate(mesh->Nvert, &(teqn->Tmprt_oo));  VecSet(teqn->Tmprt_oo, 0.0);
            }

            // print info
            PetscPrintf(mesh->MESH_COMM, "selected %s time scheme for T equation\n", teqn->ddtScheme.c_str());
            PetscPrintf(mesh->MESH_COMM, " > relTolT = %e\n", teqn->relExitTol);
            PetscPrintf(mesh->MESH_COMM, " > absTolT = %e\n", teqn->absExitTol);
        }
        else if (teqn->ddtScheme=="RK4")
        {
            teqn->solverType       = "EXP";
        }
        else if (teqn->ddtScheme=="ABBE")
        {
            // KSP type: BiCGStab or GMRES — optional, defaults to GMRES
            //           BiCGStab is less stable
        
            PetscBool found;
            char kspTypeBuf[256] = "GMRES";
            PetscOptionsGetString(PETSC_NULL, PETSC_NULL, "-kspTypeT", kspTypeBuf, sizeof(kspTypeBuf), &found);
            teqn->kspType      = kspTypeBuf;
            teqn->solverType   = teqn->kspType;
            teqn->gmresRestart = 30;

            PetscOptionsGetInt(PETSC_NULL, PETSC_NULL, "-kspGMRESRestartT", &(teqn->gmresRestart), PETSC_NULL);

            if(teqn->kspType != "BiCGStab" && teqn->kspType != "GMRES")
            {
                char error[512];
                sprintf(error,
                    "unknown kspTypeT %s for T equation, available types are\n"
                    "    BiCGStab\n"
                    "    GMRES (default)",
                    teqn->kspType.c_str());
                fatalErrorInFunction("InitializeTEqn", error);
            }

            // read KSP exit tolerances
            teqn->relExitTol = 1e-30;
            teqn->absExitTol = 1e-5;
            PetscOptionsGetReal(PETSC_NULL, PETSC_NULL, "-relTolT", &(teqn->relExitTol), PETSC_NULL);
            PetscOptionsGetReal(PETSC_NULL, PETSC_NULL, "-absTolT", &(teqn->absExitTol), PETSC_NULL);

            // Create standalone KSP for the linear system A*T^{n+1} = b.
            PetscInt n, N;
            VecGetLocalSize(teqn->Tmprt, &n);
            VecGetSize(teqn->Tmprt, &N);
            MatCreateShell(mesh->MESH_COMM, n, n, N, N, (void*)teqn, &(teqn->JvIMEX));
            MatShellSetOperation(teqn->JvIMEX, MATOP_MULT, (void(*)(void))ABBEMatVec);

            KSPCreate(mesh->MESH_COMM, &(teqn->kspIMEX));
            KSPSetOperators(teqn->kspIMEX, teqn->JvIMEX, teqn->JvIMEX);

            PC pcIMEX;
            KSPGetPC(teqn->kspIMEX, &pcIMEX);
            PCSetType(pcIMEX, PCNONE);

            if(teqn->kspType == "BiCGStab")
            {
                KSPSetType(teqn->kspIMEX, KSPBCGSL);
                KSPBCGSLSetEll(teqn->kspIMEX, 2);
            }
            else
            {
                KSPSetType(teqn->kspIMEX, KSPGMRES);
                KSPGMRESSetRestart(teqn->kspIMEX, teqn->gmresRestart);
            }

            // use explicit-Euler estimate as non-zero initial guess
            KSPSetInitialGuessNonzero(teqn->kspIMEX, PETSC_TRUE);
            KSPSetTolerances(teqn->kspIMEX, teqn->relExitTol, teqn->absExitTol, 1e30, 1000);

            // allocate buffers
            VecDuplicate(mesh->Nvert, &(teqn->RhsConv));   VecSet(teqn->RhsConv,   0.0);
            VecDuplicate(mesh->Nvert, &(teqn->RhsConv_o)); VecSet(teqn->RhsConv_o, 0.0);

            // print info
            PetscPrintf(mesh->MESH_COMM, "selected %s time scheme for T equation\n", teqn->ddtScheme.c_str());
            PetscPrintf(mesh->MESH_COMM, " > relTolT  = %e\n", teqn->relExitTol);
            PetscPrintf(mesh->MESH_COMM, " > absTolT  = %e\n", teqn->absExitTol);
            PetscPrintf(mesh->MESH_COMM, " > kspTypeT = %s\n", teqn->kspType.c_str());
            if(teqn->kspType == "GMRES")
            {
                PetscPrintf(mesh->MESH_COMM, " > kspGMRESRestartT = %d\n", teqn->gmresRestart);
            }
        }
        else
        {
            char error[512];
            sprintf(error,  "unknown ddtScheme %s for T equation, available schemes are\n"
                            "    - RK4 (Runge Kutta 4)\n"
                            "    - BE (Backward Euler - BDF1)\n"
                            "    - BDF2 (2nd order Backward Differentiation Formula)\n"
                            "    - ABBE (AB2 convection + backward Euler diffusion)\n",
                            teqn->ddtScheme.c_str());
            fatalErrorInFunction("InitializeTEqn", error);
        }

        // Explicit 6th order hyperviscosity.
        teqn->hyperVisc4i = 0.0; teqn->hyperVisc4j = 0.0; teqn->hyperVisc4k = 0.0;
        PetscOptionsGetReal(PETSC_NULL, PETSC_NULL, "-hyperViscT_i", &(teqn->hyperVisc4i), PETSC_NULL);
        PetscOptionsGetReal(PETSC_NULL, PETSC_NULL, "-hyperViscT_j", &(teqn->hyperVisc4j), PETSC_NULL);
        PetscOptionsGetReal(PETSC_NULL, PETSC_NULL, "-hyperViscT_k", &(teqn->hyperVisc4k), PETSC_NULL);
        if
        (
            teqn->hyperVisc4i < 0.0 || teqn->hyperVisc4j < 0.0 || teqn->hyperVisc4k < 0.0 ||
            teqn->hyperVisc4i >= 1.0 || teqn->hyperVisc4j >= 1.0 || teqn->hyperVisc4k >= 1.0
        )
        {
            char error[512];
            sprintf(error, "-hyperViscT_{i,j,k} must be > 0 and < 1\n");
            fatalErrorInFunction("InitializeTEqn", error);
        }
        if(teqn->hyperVisc4i > 0.0 || teqn->hyperVisc4j > 0.0 || teqn->hyperVisc4k > 0.0)
        {
            PetscPrintf(mesh->MESH_COMM, "explicit hyperviscosity factor for T equation:\n");
            if(teqn->hyperVisc4i > 0.0) { PetscPrintf(mesh->MESH_COMM, " > hyperViscT_i = %e\n", teqn->hyperVisc4i); }
            if(teqn->hyperVisc4j > 0.0) { PetscPrintf(mesh->MESH_COMM, " > hyperViscT_j = %e\n", teqn->hyperVisc4j); }
            if(teqn->hyperVisc4k > 0.0) { PetscPrintf(mesh->MESH_COMM, " > hyperViscT_k = %e\n", teqn->hyperVisc4k); }
        }
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode SolveTEqn(teqn_ *teqn)
{
    mesh_          *mesh  = teqn->access->mesh;
    clock_         *clock = teqn->access->clock;

    if(teqn->ddtScheme=="BE" || teqn->ddtScheme=="BDF2")
        TeqnSNES(teqn);
    else if (teqn->ddtScheme=="RK4")
        TeqnRK4(teqn);
    else if (teqn->ddtScheme=="ABBE")
        TeqnABBE(teqn);

    resetCellPeriodicFluxes(mesh, teqn->Tmprt, teqn->lTmprt, "scalar", "globalToLocal");

    return(0);
}

//***************************************************************************************************************//

#define PHIG(k,j,i) (nMag(gravity) * (nDot(vertical, cent[k][j][i]) - Href))

PetscErrorCode ghGradRhoK(teqn_ *teqn)
{
    mesh_         *mesh  = teqn->access->mesh;
    clock_        *clock = teqn->access->clock;
    ueqn_         *ueqn  = teqn->access->ueqn;
    DM            da     = mesh->da, fda = mesh->fda;
    DMDALocalInfo info   = mesh->info;
    PetscInt      xs     = info.xs, xe = info.xs + info.xm;
    PetscInt      ys     = info.ys, ye = info.ys + info.ym;
    PetscInt      zs     = info.zs, ze = info.zs + info.zm;
    PetscInt      mx     = info.mx, my = info.my, mz = info.mz;

    Cmpnts        ***icsi, ***ieta, ***izet,
                  ***jcsi, ***jeta, ***jzet,
                  ***kcsi, ***keta, ***kzet,
                  ***coor, ***db, ***cent;

    PetscReal     ***tmprt, ***tmprt_o, ***rhok, ***nvert, ***meshTag;

    PetscReal     ***iaj, ***jaj, ***kaj;

    PetscInt      i, j, k;
    PetscInt      lxs, lxe, lys, lye, lzs, lze;

    PetscReal     drdc, drde, drdz;
    PetscReal     phi1, phi2, diff1, diff2;

    lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
    lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
    lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

    Cmpnts        gravity  = nSet(teqn->access->constants->gravity);
    Cmpnts        vertical = nUnit(nScale(-1.0, gravity));
    PetscReal     Href     = teqn->access->constants->Href;

    PetscReal     tRef;
    if (teqn->access->flags->isAblActive) 
        tRef = teqn->access->abl->tRef;
    else
        tRef = teqn->access->constants->tRef;

    VecSet(teqn->lGradRhoK, 0.0);

    DMDAVecGetArray(fda, mesh->lICsi, &icsi);
    DMDAVecGetArray(fda, mesh->lIEta, &ieta);
    DMDAVecGetArray(fda, mesh->lIZet, &izet);
    DMDAVecGetArray(fda, mesh->lJCsi, &jcsi);
    DMDAVecGetArray(fda, mesh->lJEta, &jeta);
    DMDAVecGetArray(fda, mesh->lJZet, &jzet);
    DMDAVecGetArray(fda, mesh->lKCsi, &kcsi);
    DMDAVecGetArray(fda, mesh->lKEta, &keta);
    DMDAVecGetArray(fda, mesh->lKZet, &kzet);
    DMDAVecGetArray(da,  mesh->lNvert,&nvert);
    DMDAVecGetArray(da,  mesh->lmeshTag,&meshTag);
    DMDAVecGetArray(da,  mesh->lIAj,  &iaj);
    DMDAVecGetArray(da,  mesh->lJAj,  &jaj);
    DMDAVecGetArray(da,  mesh->lKAj,  &kaj);
    DMDAVecGetArray(fda, mesh->lCent, &cent);

    DMDAVecGetArray(da,  teqn->Tmprt, &tmprt);
    DMDAVecGetArray(da,  teqn->Tmprt_o, &tmprt_o);
    DMDAVecGetArray(fda, teqn->lGradRhoK,&db);

    DMDAVecGetArray(da, teqn->lRhoK,  &rhok);

    PetscInt periodic_i = mesh->i_periodic + mesh->ii_periodic,
             periodic_j = mesh->j_periodic + mesh->jj_periodic,
             periodic_k = mesh->k_periodic + mesh->kk_periodic;

    // create the field ghrhok = (rhok/rho)
    for (k=zs; k<ze; k++)
    {
        for (j=ys; j<ye; j++)
        {
            for (i=xs; i<xe; i++)
            {
                PetscReal t = 3.0/2.0 * tmprt[k][j][i] - 0.5 * tmprt_o[k][j][i];
                
                rhok[k][j][i]
                =
                (t - tRef) / tRef;
            }
        }
    }

    DMDAVecRestoreArray(da, teqn->lRhoK,  &rhok);
    DMLocalToLocalBegin(da, teqn->lRhoK, INSERT_VALUES, teqn->lRhoK);
    DMLocalToLocalEnd(da, teqn->lRhoK, INSERT_VALUES, teqn->lRhoK);
    DMDAVecGetArray(da, teqn->lRhoK,  &rhok);

    for (k=zs; k<lze; k++)
    {
        for (j=ys; j<lye; j++)
        {
            for (i=xs; i<lxe; i++)
            {
                PetscInt isValidIFace = isFluidIFace(k, j, i, i+1, nvert) && !isZeroedIFace(k, j, i, i+1, meshTag);
                PetscInt isValidJFace = isFluidJFace(k, j, i, j+1, nvert) && !isZeroedJFace(k, j, i, j+1, meshTag);
                PetscInt isValidKFace = isFluidKFace(k, j, i, k+1, nvert) && !isZeroedKFace(k, j, i, k+1, meshTag);

                if(j > 0 && k > 0 && isValidIFace)
                {
                    // density gradient in the i-direction
                    drdc = (rhok[k][j][i+1] - rhok[k][j][i]) * 0.5 * (PHIG(k,j,i+1) + PHIG(k,j,i));   

                    if
                    (
                        // j-right boundary -> use upwind only at the corner faces
                        (j==my-2) || isIBMIFace(k, j+1, i, i+1, nvert) || isOversetIFace(k, j+1, i, i+1, meshTag)
                    )
                    {
                        phi1  = 0.5 * (PHIG(k,j,i)   + PHIG(k,j-1,i));
                        phi2  = 0.5 * (PHIG(k,j,i+1) + PHIG(k,j-1,i+1));
                        diff1 = (rhok[k][j  ][i  ] - rhok[k][j-1][i  ]) * phi1;
                        diff2 = (rhok[k][j  ][i+1] - rhok[k][j-1][i+1]) * phi2;
                        drde  = (diff1 + diff2) * 0.5;
                    }
                    else if
                    (
                        // j-left boundary -> use upwind  only at the corner faces
                        (j == 1) || isIBMIFace(k, j-1, i, i+1, nvert) || isOversetIFace(k, j-1, i, i+1, meshTag)
                    )
                    {
                        phi1  = 0.5 * (PHIG(k,j,i)   + PHIG(k,j+1,i));
                        phi2  = 0.5 * (PHIG(k,j,i+1) + PHIG(k,j+1,i+1));
                        diff1 = (rhok[k][j+1][i  ] - rhok[k][j  ][i  ]) * phi1;
                        diff2 = (rhok[k][j+1][i+1] - rhok[k][j  ][i+1]) * phi2;
                        drde  = (diff1 + diff2) * 0.5;
                        //drde = (rhok[k][j+1][i  ] - rhok[k][j  ][i  ] + rhok[k][j+1][i+1] - rhok[k][j  ][i+1]) * 0.5;
                    }
                    else
                    {
                        phi1  = 0.5 * (PHIG(k,j+1,i)   + PHIG(k,j-1,i));
                        phi2  = 0.5 * (PHIG(k,j+1,i+1) + PHIG(k,j-1,i+1));
                        diff1 = (rhok[k][j+1][i  ] - rhok[k][j-1][i  ]) * phi1;
                        diff2 = (rhok[k][j+1][i+1] - rhok[k][j-1][i+1]) * phi2;
                        drde  = (diff1 + diff2) * 0.25;
                        //drde = (rhok[k][j+1][i] - rhok[k][j-1][i] + rhok[k][j+1][i+1] - rhok[k][j-1][i+1]) * 0.25;
                    }

                    if
                    (
                        // k-right boundary -> use upwind  only at the corner faces
                        (k == mz-2) || isIBMIFace(k+1, j, i, i+1, nvert) || isOversetIFace(k+1, j, i, i+1, meshTag)
                    )
                    {
                        phi1  = 0.5 * (PHIG(k,j,i)   + PHIG(k-1,j,i));
                        phi2  = 0.5 * (PHIG(k,j,i+1) + PHIG(k-1,j,i+1));
                        diff1 = (rhok[k  ][j][i  ] - rhok[k-1][j][i  ]) * phi1;
                        diff2 = (rhok[k  ][j][i+1] - rhok[k-1][j][i+1]) * phi2;
                        drdz  = (diff1 + diff2) * 0.5;
                        //drdz = (rhok[k][j][i  ] - rhok[k-1][j][i  ] + rhok[k][j][i+1] - rhok[k-1][j][i+1]) * 0.5;
                    }
                    else if
                    (
                        // k-left boundary  -> use upwind  only at the corner faces
                        (k == 1) || isIBMIFace(k-1, j, i, i+1, nvert) || isOversetIFace(k-1, j, i, i+1, meshTag)
                    )
                    {
                        phi1  = 0.5 * (PHIG(k,j,i)   + PHIG(k+1,j,i));
                        phi2  = 0.5 * (PHIG(k,j,i+1) + PHIG(k+1,j,i+1));
                        diff1 = (rhok[k+1][j][i  ] - rhok[k][j][i  ]) * phi1;
                        diff2 = (rhok[k+1][j][i+1] - rhok[k][j][i+1]) * phi2;
                        drdz  = (diff1 + diff2) * 0.5;
                        //drdz = (rhok[k+1][j][i  ] - rhok[k][j][i  ] + rhok[k+1][j][i+1] - rhok[k][j][i+1]) * 0.5;
                    }
                    else
                    {
                        phi1  = 0.5 * (PHIG(k+1,j,i)   + PHIG(k-1,j,i));
                        phi2  = 0.5 * (PHIG(k+1,j,i+1) + PHIG(k-1,j,i+1));
                        diff1 = (rhok[k+1][j][i  ] - rhok[k-1][j][i  ]) * phi1;
                        diff2 = (rhok[k+1][j][i+1] - rhok[k-1][j][i+1]) * phi2;
                        drdz  = (diff1 + diff2) * 0.25;
                        //drdz = (rhok[k+1][j][i] - rhok[k-1][j][i] + rhok[k+1][j][i+1] - rhok[k-1][j][i+1]) * 0.25;
                    }  

                    if((i > 0 && i < mx-2 ) || periodic_i)
                    {
                        PetscReal g11_i = (icsi[k][j][i].x * icsi[k][j][i].x + icsi[k][j][i].y * icsi[k][j][i].y + icsi[k][j][i].z * icsi[k][j][i].z);
                        PetscReal g12_i = (ieta[k][j][i].x * icsi[k][j][i].x + ieta[k][j][i].y * icsi[k][j][i].y + ieta[k][j][i].z * icsi[k][j][i].z);
                        PetscReal g13_i = (izet[k][j][i].x * icsi[k][j][i].x + izet[k][j][i].y * icsi[k][j][i].y + izet[k][j][i].z * icsi[k][j][i].z);

                        db[k][j][i].x = (drdc * g11_i + drde *  g12_i + drdz * g13_i) * iaj[k][j][i];
                    }
                }

                if(i > 0 && k > 0 && isValidJFace)
                {
                    // pressure gradient in the j-direction
                    if
                    (
                        // i-right boundary -> use upwind  only at the corner faces
                        (i == mx-2) || isIBMJFace(k, j, i+1, j+1, nvert) || isOversetJFace(k, j, i+1, j+1, meshTag)
                    )
                    {
                        phi1  = 0.5 * (PHIG(k,j,i)   + PHIG(k,j,i-1));
                        phi2  = 0.5 * (PHIG(k,j+1,i) + PHIG(k,j+1,i-1));
                        diff1 = (rhok[k][j  ][i  ] - rhok[k][j  ][i-1]) * phi1;
                        diff2 = (rhok[k][j+1][i  ] - rhok[k][j+1][i-1]) * phi2;
                        drdc  = (diff1 + diff2) * 0.5; 
                        //drdc = (rhok[k][j  ][i] - rhok[k][j  ][i-1] + rhok[k][j+1][i] - rhok[k][j+1][i-1]) * 0.5;
                    }
                    else if
                    (
                        // i-left boundary -> use upwind  only at the corner faces
                        (i == 1) || isIBMJFace(k, j, i-1, j+1, nvert) || isOversetJFace(k, j, i-1, j+1, meshTag)
                    )
                    {
                        phi1  = 0.5 * (PHIG(k,j,i+1)   + PHIG(k,j,i));
                        phi2  = 0.5 * (PHIG(k,j+1,i+1) + PHIG(k,j+1,i));
                        diff1 = (rhok[k][j  ][i+1] - rhok[k][j  ][i  ]) * phi1;
                        diff2 = (rhok[k][j+1][i+1] - rhok[k][j+1][i  ]) * phi2;
                        drdc  = (diff1 + diff2) * 0.5;
                        //drdc = (rhok[k][j  ][i+1] - rhok[k][j  ][i] + rhok[k][j+1][i+1] - rhok[k][j+1][i]) * 0.5;
                    }
                    else
                    {
                        phi1  = 0.5 * (PHIG(k,j,i+1)   + PHIG(k,j,i-1));
                        phi2  = 0.5 * (PHIG(k,j+1,i+1) + PHIG(k,j+1,i-1));
                        diff1 = (rhok[k][j  ][i+1] - rhok[k][j  ][i-1]) * phi1;
                        diff2 = (rhok[k][j+1][i+1] - rhok[k][j+1][i-1]) * phi2;
                        drdc  = (diff1 + diff2) * 0.25;
                        //drdc = (rhok[k][j  ][i+1] - rhok[k][j  ][i-1] + rhok[k][j+1][i+1] - rhok[k][j+1][i-1]) * 0.25;
                    }

                    drde = (rhok[k][j+1][i] - rhok[k][j][i]) * 0.5 * (PHIG(k,j+1,i) + PHIG(k,j,i));

                    if
                    (
                        // k-right boundary -> use upwind  only at the corner faces
                        (k == mz-2) || isIBMJFace(k+1, j, i, j+1, nvert) || isOversetJFace(k+1, j, i, j+1, meshTag)
                    )
                    {
                        phi1  = 0.5 * (PHIG(k,j,i)   + PHIG(k-1,j,i));
                        phi2  = 0.5 * (PHIG(k,j+1,i) + PHIG(k-1,j+1,i));
                        diff1 = (rhok[k  ][j  ][i  ] - rhok[k-1][j  ][i  ]) * phi1;
                        diff2 = (rhok[k  ][j+1][i  ] - rhok[k-1][j+1][i  ]) * phi2;
                        drdz  = (diff1 + diff2) * 0.5;
                        //drdz = (rhok[k][j  ][i] - rhok[k-1][j  ][i] + rhok[k][j+1][i] - rhok[k-1][j+1][i]) * 0.5;
                    }
                    else if
                    (
                        // k-left boundary -> use upwind  only at the corner faces
                        (k == 1) || isIBMJFace(k-1, j, i, j+1, nvert) || isOversetJFace(k-1, j, i, j+1, meshTag)
                    )
                    {
                        phi1  = 0.5 * (PHIG(k,j,i)   + PHIG(k+1,j,i));
                        phi2  = 0.5 * (PHIG(k,j+1,i) + PHIG(k+1,j+1,i));
                        diff1 = (rhok[k+1][j  ][i  ] - rhok[k][j  ][i  ]) * phi1;
                        diff2 = (rhok[k+1][j+1][i  ] - rhok[k][j+1][i  ]) * phi2;
                        drdz  = (diff1 + diff2) * 0.5;
                        //drdz = (rhok[k+1][j  ][i] - rhok[k][j  ][i] + rhok[k+1][j+1][i] - rhok[k][j+1][i]) * 0.5;
                    }
                    else
                    {
                        phi1  = 0.5 * (PHIG(k+1,j,i)   + PHIG(k-1,j,i));
                        phi2  = 0.5 * (PHIG(k+1,j+1,i) + PHIG(k-1,j+1,i));
                        diff1 = (rhok[k+1][j  ][i  ] - rhok[k-1][j  ][i  ]) * phi1;
                        diff2 = (rhok[k+1][j+1][i  ] - rhok[k-1][j+1][i  ]) * phi2;
                        drdz  = (diff1 + diff2) * 0.25;
                        //drdz = (rhok[k+1][j  ][i] - rhok[k-1][j  ][i] + rhok[k+1][j+1][i] - rhok[k-1][j+1][i]) * 0.25;
                    }

                    if((j > 0 && j < my-2) || periodic_j)
                    {
                        PetscReal g21_j = (jcsi[k][j][i].x * jeta[k][j][i].x + jcsi[k][j][i].y * jeta[k][j][i].y + jcsi[k][j][i].z * jeta[k][j][i].z);
                        PetscReal g22_j = (jeta[k][j][i].x * jeta[k][j][i].x + jeta[k][j][i].y * jeta[k][j][i].y + jeta[k][j][i].z * jeta[k][j][i].z);
                        PetscReal g23_j = (jzet[k][j][i].x * jeta[k][j][i].x + jzet[k][j][i].y * jeta[k][j][i].y + jzet[k][j][i].z * jeta[k][j][i].z);

                        db[k][j][i].y = (drdc * g21_j + drde * g22_j + drdz * g23_j) * jaj[k][j][i];
                    }
                }

                // pressure gradient in the k-direction
                if(i > 0 && j > 0 && isValidKFace)
                {
                    if
                    (
                        // i-right boundary -> use upwind  only at the corner faces
                        (i == mx-2) || isIBMKFace(k, j, i+1, k+1, nvert) || isOversetKFace(k, j, i+1, k+1, meshTag)
                    )
                    {
                        phi1  = 0.5 * (PHIG(k,j,i)   + PHIG(k,j,i-1));
                        phi2  = 0.5 * (PHIG(k+1,j,i) + PHIG(k+1,j,i-1));
                        diff1 = (rhok[k  ][j][i  ] - rhok[k  ][j][i-1]) * phi1;
                        diff2 = (rhok[k+1][j][i  ] - rhok[k+1][j][i-1]) * phi2;
                        drdc  = (diff1 + diff2) * 0.5;
                        //drdc = (rhok[k  ][j][i] - rhok[k  ][j][i-1] + rhok[k+1][j][i] - rhok[k+1][j][i-1]) * 0.5;
                    }
                    else if
                    (
                        // i-left boundary -> use upwind  only at the corner faces
                        (i == 1) || isIBMKFace(k, j, i-1, k+1, nvert) || isOversetKFace(k, j, i-1, k+1, meshTag)
                    )
                    {
                        phi1  = 0.5 * (PHIG(k,j,i)   + PHIG(k,j,i+1));
                        phi2  = 0.5 * (PHIG(k+1,j,i) + PHIG(k+1,j,i+1));
                        diff1 = (rhok[k  ][j][i+1] - rhok[k  ][j][i  ]) * phi1;
                        diff2 = (rhok[k+1][j][i+1] - rhok[k+1][j][i  ]) * phi2;
                        drdc  = (diff1 + diff2) * 0.5;
                        //drdc = (rhok[k  ][j][i+1] - rhok[k  ][j][i] + rhok[k+1][j][i+1] - rhok[k+1][j][i]) * 0.5;
                    }
                    else
                    {
                        phi1  = 0.5 * (PHIG(k,j,i+1)   + PHIG(k,j,i-1));
                        phi2  = 0.5 * (PHIG(k+1,j,i+1) + PHIG(k+1,j,i-1));
                        diff1 = (rhok[k  ][j][i+1] - rhok[k  ][j][i-1]) * phi1;
                        diff2 = (rhok[k+1][j][i+1] - rhok[k+1][j][i-1]) * phi2;
                        drdc  = (diff1 + diff2) * 0.25;
                        //drdc = (rhok[k  ][j][i+1] - rhok[k  ][j][i-1] + rhok[k+1][j][i+1] - rhok[k+1][j][i-1]) * 0.25;
                    }

                    if
                    (
                        // j-right boundary -> use upwind  only at the corner faces
                        (j == my-2) || isIBMKFace(k, j+1, i, k+1, nvert) || isOversetKFace(k, j+1, i, k+1, meshTag)
                    )
                    {
                        phi1  = 0.5 * (PHIG(k,j,i)   + PHIG(k,j-1,i));
                        phi2  = 0.5 * (PHIG(k+1,j,i) + PHIG(k+1,j-1,i));
                        diff1 = (rhok[k  ][j  ][i  ] - rhok[k  ][j-1][i  ]) * phi1;
                        diff2 = (rhok[k+1][j  ][i  ] - rhok[k+1][j-1][i  ]) * phi2;
                        drde  = (diff1 + diff2) * 0.5;
                        //drde = (rhok[k  ][j][i] - rhok[k  ][j-1][i] + rhok[k+1][j][i] - rhok[k+1][j-1][i]) * 0.5;
                    }
                    else if
                    (
                        // j-left boundary -> use upwind  only at the corner faces
                        (j == 1) || isIBMKFace(k, j-1, i, k+1, nvert) || isOversetKFace(k, j-1, i, k+1, meshTag)
                    )
                    {
                        phi1  = 0.5 * (PHIG(k,j,i)   + PHIG(k,j+1,i));
                        phi2  = 0.5 * (PHIG(k+1,j,i) + PHIG(k+1,j+1,i));
                        diff1 = (rhok[k  ][j+1][i  ] - rhok[k  ][j  ][i  ]) * phi1;
                        diff2 = (rhok[k+1][j+1][i  ] - rhok[k+1][j  ][i  ]) * phi2;
                        drde  = (diff1 + diff2) * 0.5;
                        //drde = (rhok[k  ][j+1][i] - rhok[k  ][j][i] + rhok[k+1][j+1][i] - rhok[k+1][j][i]) * 0.5;
                    }
                    else
                    {
                        phi1  = 0.5 * (PHIG(k,j+1,i)   + PHIG(k,j-1,i));
                        phi2  = 0.5 * (PHIG(k+1,j+1,i) + PHIG(k+1,j-1,i));
                        diff1 = (rhok[k  ][j+1][i  ] - rhok[k  ][j-1][i  ]) * phi1;
                        diff2 = (rhok[k+1][j+1][i  ] - rhok[k+1][j-1][i  ]) * phi2;
                        drde  = (diff1 + diff2) * 0.25;
                        //drde = (rhok[k  ][j+1][i] - rhok[k  ][j-1][i] + rhok[k+1][j+1][i] - rhok[k+1][j-1][i]) * 0.25;
                    }

                    drdz = (rhok[k+1][j][i] - rhok[k][j][i]) * 0.5 * (PHIG(k+1,j,i) + PHIG(k,j,i));

                    if((k > 0 && k < mz-2) || periodic_k)
                    {
                        PetscReal g31_k = (kcsi[k][j][i].x * kzet[k][j][i].x + kcsi[k][j][i].y * kzet[k][j][i].y + kcsi[k][j][i].z * kzet[k][j][i].z);
                        PetscReal g32_k = (keta[k][j][i].x * kzet[k][j][i].x + keta[k][j][i].y * kzet[k][j][i].y + keta[k][j][i].z * kzet[k][j][i].z);
                        PetscReal g33_k = (kzet[k][j][i].x * kzet[k][j][i].x + kzet[k][j][i].y * kzet[k][j][i].y + kzet[k][j][i].z * kzet[k][j][i].z);

                        db[k][j][i].z = (drdc * g31_k + drde * g32_k + drdz * g33_k) * kaj[k][j][i];
                    }
                }
            }
        }
    }

    DMDAVecRestoreArray(da, teqn->lRhoK,  &rhok);

    DMDAVecRestoreArray(fda, mesh->lICsi, &icsi);
    DMDAVecRestoreArray(fda, mesh->lIEta, &ieta);
    DMDAVecRestoreArray(fda, mesh->lIZet, &izet);
    DMDAVecRestoreArray(fda, mesh->lJCsi, &jcsi);
    DMDAVecRestoreArray(fda, mesh->lJEta, &jeta);
    DMDAVecRestoreArray(fda, mesh->lJZet, &jzet);
    DMDAVecRestoreArray(fda, mesh->lKCsi, &kcsi);
    DMDAVecRestoreArray(fda, mesh->lKEta, &keta);
    DMDAVecRestoreArray(fda, mesh->lKZet, &kzet);
    DMDAVecRestoreArray(da,  mesh->lNvert,   &nvert);
    DMDAVecRestoreArray(da,  mesh->lmeshTag, &meshTag);
    DMDAVecRestoreArray(da,  mesh->lIAj,  &iaj);
    DMDAVecRestoreArray(da,  mesh->lJAj,  &jaj);
    DMDAVecRestoreArray(da,  mesh->lKAj,  &kaj);
    DMDAVecRestoreArray(fda, mesh->lCent, &cent);

    DMDAVecRestoreArray(da,  teqn->Tmprt,      &tmprt);
    DMDAVecRestoreArray(da,  teqn->Tmprt_o,    &tmprt_o);
    DMDAVecRestoreArray(fda, teqn->lGradRhoK,  &db);

    DMLocalToLocalBegin(mesh->fda, teqn->lGradRhoK, INSERT_VALUES, teqn->lGradRhoK);
    DMLocalToLocalEnd  (mesh->fda, teqn->lGradRhoK, INSERT_VALUES, teqn->lGradRhoK);

    return(0);

}

//***************************************************************************************************************//
