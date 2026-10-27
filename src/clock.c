//! \file  clock.c
//! \brief Contains simulation time function definitions

#include "include/base.h"
#include "include/domain.h"
#include "include/io.h"
#include "include/inline.h"

PetscErrorCode adjustTimeStep (domain_ *domain)
{
    PetscInt nDomains = domain[0].info.nDomains;
    flags_   *flags   = domain[0].access.flags;

    // minimum distance to write time
    PetscReal distanceToNextWrite = 1e10;

    // initialize flow time step to huge
    PetscReal flowDt = 1e10;

    // momentum info
    PetscInt  flag       = 0;
    PetscReal cfl        = 1e10;
    PetscReal maxU       = 0.0;
    PetscReal dxByU_min  = 1e10;
    cellIds   maxUCell;

    // multiphase info
    PetscReal minVByA = 1e10;
    cellIds   maxDivACell;
    PetscInt  multiphaseAdjusted = 0;

    clock_        *clock = domain[0].clock;

    // save old time step
    clock->dtOld = clock->dt;

    // initialize frozen time step to zero
    if(clock->it == 0)
        clock->isFrozenTimeStep = 0;

    // check if must write at this iteration
    for(PetscInt d=0; d<nDomains; d++)
    {
        acquisition_  *acquisition = domain->acquisition;

        // set cfl
        cfl = PetscMin(cfl, clock->cfl);

        // time step imposed by the flow on this domain
        timeStepInfo(&domain[d], clock, dxByU_min, maxU, maxUCell);

        if(domain[d].flags.isAeqnActive)
        {
            timeStepInfoMultiphase(&domain[d], clock, minVByA, maxDivACell);
        }

        // time step imposed by the precursor on this domain (must be corrected to syncronize time steps)
        if(domain[d].flags.isConcurrentPrecursorActive)
        {
            //timeStepInfo(domain[d].abl->precursor->domain, clock, dxByU_min, maxU, maxUCell);
        }

        // output fields
        if(flags->isAdjustableTime)
        {
            // set time step due to flow constraint
            clock->dt = clock->cfl * dxByU_min;
            
            // set time step due to volume fraction emptying/filling
            if(domain[d].flags.isAeqnActive)
            {
                if(minVByA < clock->dt)
                {
                    clock->dt = minVByA;
                    multiphaseAdjusted = 1;
                }
            }

            flowDt = PetscMin(clock->dt,flowDt);

            PetscReal timeStart    = clock->startTime;
            PetscReal timeInterval = domain[d].io->timeInterval;

            timeStepSet(clock, timeStart, timeInterval, dxByU_min, flag, cfl);
            distanceToNextWrite  = currentDistanceToWriteTime(clock, timeStart, timeInterval);

            // averaged fields
            if(domain[d].io->averaging)
            {
                timeStart    = domain[d].io->avgStartTime;
                timeInterval = domain[d].io->avgPrd;

                timeStepSet(clock, timeStart, timeInterval, dxByU_min, flag, cfl);
                distanceToNextWrite  = PetscMin(distanceToNextWrite, currentDistanceToWriteTime(clock, timeStart, timeInterval));
            }   

            // phase averaged fields
            if(domain[d].io->phaseAveraging)
            {
                timeStart    = domain[d].io->phAvgStartTime;
                timeInterval = domain[d].io->phAvgPrd;

                timeStepSet(clock, timeStart, timeInterval, dxByU_min, flag, cfl);
                distanceToNextWrite  = PetscMin(distanceToNextWrite, currentDistanceToWriteTime(clock, timeStart, timeInterval));
            }

            // ke budgets
            if(domain[d].io->keBudgets)
            {
                timeStart    = acquisition->keBudFields->avgStartTime;
                timeInterval = acquisition->keBudFields->avgPrd;

                timeStepSet(clock, timeStart, timeInterval, dxByU_min, flag, cfl);
                distanceToNextWrite  = PetscMin(distanceToNextWrite, currentDistanceToWriteTime(clock, timeStart, timeInterval));
            }

            if(domain[d].flags.isIBMActive)
            {
                ibm_ *ibm = domain[d].ibm;

                if(domain[d].ibm->intervalType == "adjustableTime")
                {
                    timeStart    = ibm->timeStart;
                    timeInterval = ibm->timeInterval;

                    timeStepSet(clock, timeStart, timeInterval, dxByU_min, flag, cfl);
                    distanceToNextWrite  = PetscMin(distanceToNextWrite, currentDistanceToWriteTime(clock, timeStart, timeInterval));
                }
            }

            if(domain[d].flags.isWindFarmActive)
            {
                if(domain[d].farm->intervalType == "adjustableTime")
                {
                    timeStart    = domain[d].farm->timeStart;
                    timeInterval = domain[d].farm->timeInterval;

                    timeStepSet(clock, timeStart, timeInterval, dxByU_min, flag, cfl);
                    distanceToNextWrite  = PetscMin(distanceToNextWrite, currentDistanceToWriteTime(clock, timeStart, timeInterval));
                }
            }

            // catalyst
            if(flags->isPvCatalystActive)
            {
                #ifdef USE_CATALYST
                if(domain[d].io->outputTypeCatalyst == "adjustableTime")
                {
                    timeStart    = domain[d].io->startTimeCatalyst;
                    timeInterval = domain[d].io->timeIntervalCatalyst;

                    timeStepSet(clock, timeStart, timeInterval, dxByU_min, flag, cfl);
                    distanceToNextWrite  = PetscMin(distanceToNextWrite, currentDistanceToWriteTime(clock, timeStart, timeInterval));
                }
                #endif
            }

            if(flags->isAquisitionActive)
            {
                // 3LM averaging for background domain only
                if(acquisition->isAverage3LMActive)
                {
                    timeStart    = domain[0].acquisition->LM3->avgStartTime;
                    timeInterval = domain[0].acquisition->LM3->avgPrd;

                    timeStepSet(clock, timeStart, timeInterval, dxByU_min, flag, cfl);
                    distanceToNextWrite  = PetscMin(distanceToNextWrite, currentDistanceToWriteTime(clock, timeStart, timeInterval));
                }

                // ABL perturbations
                if(acquisition->isPerturbABLActive)
                {
                    timeStart    = domain[0].acquisition->perturbABL->avgStartTime;
                    timeInterval = domain[0].acquisition->perturbABL->avgPrd;

                    timeStepSet(clock, timeStart, timeInterval, dxByU_min, flag, cfl);
                    distanceToNextWrite  = PetscMin(distanceToNextWrite, currentDistanceToWriteTime(clock, timeStart, timeInterval));
                }

                // ABL averaging for background domain only
                if(acquisition->isAverageABLActive)
                {
                    timeStart    = domain[0].acquisition->statisticsABL->avgStartTime;
                    timeInterval = domain[0].acquisition->statisticsABL->avgPrd;

                    timeStepSet(clock, timeStart, timeInterval, dxByU_min, flag, cfl);
                    distanceToNextWrite  = PetscMin(distanceToNextWrite, currentDistanceToWriteTime(clock, timeStart, timeInterval));
                }

                if(acquisition->isProbesActive)
                {
                    for(PetscInt r=0; r<acquisition->probes->nRakes; r++)
                    {
                        if(acquisition->probes->rakes[r].intervalType == "adjustableTime")
                        {
                            timeStart    = acquisition->probes->rakes[r].timeStart;
                            timeInterval = acquisition->probes->rakes[r].timeInterval;

                            timeStepSet(clock, timeStart, timeInterval, dxByU_min, flag, cfl);
                            distanceToNextWrite  = PetscMin(distanceToNextWrite, currentDistanceToWriteTime(clock, timeStart, timeInterval));

                            if(acquisition->probes->allSameIO) break;
                        }
                    }
                }

                if(acquisition->isSectionsActive)
                {
                    // iSections
                    if(acquisition->iSections->available)
                    {
                        if(acquisition->iSections->intervalType == "adjustableTime")
                        {
                            timeStart    = acquisition->iSections->timeStart;
                            timeInterval = acquisition->iSections->timeInterval;

                            timeStepSet(clock, timeStart, timeInterval, dxByU_min, flag, cfl);
                            distanceToNextWrite  = PetscMin(distanceToNextWrite, currentDistanceToWriteTime(clock, timeStart, timeInterval));
                        }
                    }

                    // iSections
                    if(acquisition->jSections->available)
                    {
                        if(acquisition->jSections->intervalType == "adjustableTime")
                        {
                            timeStart    = acquisition->jSections->timeStart;
                            timeInterval = acquisition->jSections->timeInterval;

                            timeStepSet(clock, timeStart, timeInterval, dxByU_min, flag, cfl);
                            distanceToNextWrite  = PetscMin(distanceToNextWrite, currentDistanceToWriteTime(clock, timeStart, timeInterval));
                        }
                    }

                    // kSections
                    if(acquisition->kSections->available)
                    {
                        if(acquisition->kSections->intervalType == "adjustableTime")
                        {
                            timeStart    = acquisition->kSections->timeStart;
                            timeInterval = acquisition->kSections->timeInterval;

                            timeStepSet(clock, timeStart, timeInterval, dxByU_min, flag, cfl);
                            distanceToNextWrite  = PetscMin(distanceToNextWrite, currentDistanceToWriteTime(clock, timeStart, timeInterval));
                        }
                    }
                }

                // water level active
                if(acquisition->isWaterLevelActive)
                {
                    if(acquisition->dataAeqn->intervalType == "adjustableTime")
                    {
                        timeStart    = domain[0].acquisition->dataAeqn->timeStart;
                        timeInterval = domain[0].acquisition->dataAeqn->timeInterval;

                        timeStepSet(clock, timeStart, timeInterval, dxByU_min, flag, cfl);
                        distanceToNextWrite  = PetscMin(distanceToNextWrite, currentDistanceToWriteTime(clock, timeStart, timeInterval));
                    }
                }
            }

            // concurrent precursor
            if(domain[d].flags.isConcurrentPrecursorActive)
            {
                /*
                if(domain[d].abl->precursor->domain->flags.isAquisitionActive)
                {
                    if(domain[d].abl->precursor->domain->acquisition->isAverageABLActive)
                    {
                        timeStart    = domain[d].abl->precursor->domain->acquisition->statisticsABL->avgStartTime;
                        timeInterval = domain[d].abl->precursor->domain->acquisition->statisticsABL->avgPrd;

                        timeStepSet(clock, timeStart, timeInterval, dxByU_min, flag, cfl);
                        distanceToNextWrite  = PetscMin(distanceToNextWrite, currentDistanceToWriteTime(clock, timeStart, timeInterval));
                    }
                }
                */
            }

            // set time step as the gcd of all constraints
            if(clock->it == 0)
            {
                PetscReal acquisitionDt = distanceToNextWrite;
                // scale max uniform dt due to acquisition so that it complies the CFL
                while(acquisitionDt / dxByU_min > clock->cfl)
                {
                    acquisitionDt /= 2.0;
                }

                // save
                clock->acquisitionDt = acquisitionDt;
            }

            // check if must limit dt due to ALM rotation
            if(domain[d].flags.isWindFarmActive)
            {
                farm_ *farm = domain[d].farm;

                // set checkCFL flag
                if(clock->it == 0)
                {
                    // loop over each wind turbine
                    for(PetscInt t=0; t<farm->size; t++)
                    {
                        if((*farm->turbineModels[t]) == "ALM")
                        {
                            farm->checkCFL = 1;
                        }
                    }
                }

                if(farm->checkCFL)
                {
                    computeMaxTipSpeed(domain[d].farm);

                    PetscReal dtFarm = clock->dxMin / farm->maxTipSpeed;

                    clock->dt    = std::min(clock->dt, dtFarm);
                }
            }

            // check cfl limit for rotating ibm
            if(domain[d].flags.isIBMActive)
            {
                ibm_ *ibm = domain[d].ibm;

                for (PetscInt i=0; i < ibm->numBodies; i++)
                {
                    ibmObject   *ibmBody = ibm->ibmBody[i];

                    if(ibm->dynamic)
                    {
                        if(ibmBody->bodyMotion == "rotation")
                        {
                            ibmRotation *ibmRot  = ibmBody->ibmRot;

                            PetscReal maxSpeed   = ibmRot->maxR * ibmRot->angSpeed;

                            PetscReal dtIBM      = dxByU_min*maxU / maxSpeed;

                            clock->dt    = std::min(clock->dt, dtIBM);
                        }
                    }
                }
            }
        }
        else
        {
            if(clock->it>clock->itStart) clock->cfl =  clock->dt / dxByU_min;
        }
    }

    // peroform adjustment
    if(flags->isAdjustableTime)
    {
        // set write time
        clock->timeWrite = clock->time + distanceToNextWrite;

        // limit time step increase
        if(clock->dt > 1.1 * clock->dtOld)
            clock->dt = 1.1 * clock->dtOld;

        // freeze time step if about to write
        if
        (
            clock->isFrozenTimeStep == 0 &&
            distanceToNextWrite <= 10.0 * flowDt
        )
        {
            clock->isFrozenTimeStep = 1;
            clock->dtFrozen         = distanceToNextWrite / 10.0;
        }

        // see if must apply frozen time step
        if(clock->isFrozenTimeStep)
        {
            clock->dt = clock->dtFrozen;

            // if flow accelerated too much divide by half so will still hit write time
            if(clock->dt / dxByU_min > clock->cfl)
            {
                clock->dtFrozen = clock->dtFrozen / 2.0;
                clock->dt = clock->dtFrozen;
            }
        }
    }

    // compute CFL
    cfl = clock->dt / dxByU_min;

    // make sure to hit last time step
    if(clock->time + clock->dt > clock->endTime)
    {
        clock->dt = clock->endTime - clock->time;
    }

    // update simulation time
    if(flags->isAdjustableTime)
    {
        clock->time = clock->time + clock->dt;

        // unfreeze the timestep if writes in this step
        if
        (
            fabs(clock->time - clock->timeWrite) < 1e-10 ||
            distanceToNextWrite > 10.0 * flowDt  
        )
        {
            clock->isFrozenTimeStep = 0;
        }
    }
    else 
    {
        // make sure to exit when reaching end time 
        if(clock->time + clock->dtOld > clock->endTime)
        {
            clock->time = clock->time + clock->dt;
        }
        else 
        {
            // make sure there is no floating point addition error
            clock->time = clock->startTime + (clock->it) * clock->dtOld  + clock->dt;     
        }
    }

    PetscPrintf(PETSC_COMM_WORLD, "\n====================================================================================================================================\n\n");

    PetscPrintf(PETSC_COMM_WORLD, "Time: %lf\n\n", clock->time);

    if(clock->it==clock->itStart)
    {
        PetscPrintf(PETSC_COMM_WORLD, "Iteration = %ld, CFL = %lf, uMax = %.6f, dt = %.6f, dtMaxCFL = %.6f\n", clock->it, cfl, maxU, clock->dt, dxByU_min);
    }
    else
    {
        if(multiphaseAdjusted)
        {
            PetscPrintf(PETSC_COMM_WORLD, "Iteration = %ld, CFL = %lf, uMax = %.6f (i,j,k = %ld, %ld, %ld), dt = %.6f, dtMaxCFL = %.6f, dtMaxVolFrac = %.6f, dtFrozen = %ld\n", clock->it, cfl, maxU, maxUCell.i, maxUCell.j, maxUCell.k, clock->dt, dxByU_min, minVByA, clock->isFrozenTimeStep);
        }
        else
        {
            PetscPrintf(PETSC_COMM_WORLD, "Iteration = %ld, CFL = %lf, uMax = %.6f (i,j,k = %ld, %ld, %ld), dt = %.6f, dtMaxCFL = %.6f, dtFrozen = %ld\n", clock->it, cfl, maxU, maxUCell.i, maxUCell.j, maxUCell.k, clock->dt, dxByU_min, clock->isFrozenTimeStep);
        }
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode timeStepInfo(domain_ *domain, clock_ *clock, PetscReal &dxByU_min, PetscReal &maxU, cellIds &maxUCell)
{
    flags_        *flags = domain->access.flags;
    mesh_         *mesh  = domain->mesh;
    ueqn_         *ueqn  = domain->ueqn;
    DM            da = mesh->da, fda = mesh->fda;
    DMDALocalInfo info = mesh->info;
    PetscInt      xs = info.xs, xe = info.xs + info.xm;
    PetscInt      ys = info.ys, ye = info.ys + info.ym;
    PetscInt      zs = info.zs, ze = info.zs + info.zm;
    PetscInt      mx = info.mx, my = info.my, mz = info.mz;

    Cmpnts        ***ucat, ***ucont;
    Cmpnts        ***csi, ***eta, ***zet;
    PetscReal     ***nvert, ***aj;

    PetscInt      i, j, k;
    PetscInt      lxs, lxe, lys, lye, lzs, lze;

    lxs = xs; if (xs==0) lxs = xs+1; lxe = xe; if (xe==mx) lxe = xe-1;
    lys = ys; if (ys==0) lys = ys+1; lye = ye; if (ye==my) lye = ye-1;
    lzs = zs; if (zs==0) lzs = zs+1; lze = ze; if (ze==mz) lze = ze-1;

    PetscReal lmaxU      = 0.0,  gmaxU      = 0.0;
    PetscReal ldx        = 1e10;
    PetscReal ldi_min    = 1e10, ldj_min    = 1e10, ldk_min = 1e10;
    PetscReal ldxByU_min = 1e10, gdxByU_min = 1e10;
    cellIds   lmaxUCell; lmaxUCell.i = 0; lmaxUCell.j = 0; lmaxUCell.k = 0;
    cellIds   gmaxUCell; gmaxUCell.i = 0; gmaxUCell.j = 0; gmaxUCell.k = 0;

    DMDAVecGetArray(fda, ueqn->Ucat,   &ucat);
    DMDAVecGetArray(fda, ueqn->lUcont, &ucont);
    DMDAVecGetArray(fda, mesh->lCsi,   &csi);
    DMDAVecGetArray(fda, mesh->lEta,   &eta);
    DMDAVecGetArray(fda, mesh->lZet,   &zet);
    DMDAVecGetArray(da,  mesh->lAj,    &aj);
    DMDAVecGetArray(da,  mesh->lNvert, &nvert);

    // time step due to flow restrictions
    for (k=lzs; k<lze; k++)
    {
        for (j=lys; j<lye; j++)
        {
            for (i=lxs; i<lxe; i++)
            {
                // cartesian velocity magnitude
                PetscReal Umag = nMag(ucat[k][j][i]);

                // maximum overall velocity in this proc
                if(Umag > lmaxU)
                {
                    lmaxU = Umag;
                    lmaxUCell.i = i;
                    lmaxUCell.j = j;
                    lmaxUCell.k = k;
                }

                // compute cell sizes
                PetscReal ldi = 1./aj[k][j][i]/nMag(csi[k][j][i]);
                PetscReal ldj = 1./aj[k][j][i]/nMag(eta[k][j][i]);
                PetscReal ldk = 1./aj[k][j][i]/nMag(zet[k][j][i]);

                // minimum overall GCC sizes in this proc
                if(clock->it == clock->itStart)
                {
                    ldi_min = PetscMin(ldi_min, ldi);
                    ldj_min = PetscMin(ldj_min, ldj);
                    ldk_min = PetscMin(ldk_min, ldk);
                }

                // compute directional velocity in curvilinear coordinates
                PetscReal Vi = fabs(0.5 * (ucont[k][j][i].x + ucont[k][j][i-1].x) / nMag(csi[k][j][i])),
                          Vj = fabs(0.5 * (ucont[k][j][i].y + ucont[k][j-1][i].y) / nMag(eta[k][j][i])),
                          Vk = fabs(0.5 * (ucont[k][j][i].z + ucont[k-1][j][i].z) / nMag(zet[k][j][i]));

                // compute dxByU
                PetscReal ldxByU = PetscMin(ldi/Vi, PetscMin(ldj/Vj, ldk/Vk));

                if(isFluidCell(k, j, i, nvert))
                {
                    // min overall cell size
                    if(clock->it == clock->itStart)
                    {
                        ldx = PetscMin(ldi_min, PetscMin(ldj_min, ldk_min));
                    }

                    // min overall dxByU
                    ldxByU_min = PetscMin(ldxByU_min, ldxByU);
                }

            }
        }
    }

    if(clock->it == clock->itStart)
    {
        ldx = PetscMin(ldx, clock->dxMin);
        MPI_Allreduce(&ldx, &clock->dxMin, 1, MPIU_REAL, MPIU_MIN, mesh->MESH_COMM);
    }

    // max in this domain
    MPI_Allreduce(&lmaxU,        &gmaxU,      1, MPIU_REAL, MPIU_MAX, mesh->MESH_COMM);
    MPI_Allreduce(&ldxByU_min,   &gdxByU_min, 1, MPIU_REAL, MPIU_MIN, mesh->MESH_COMM);

    // check if maxU is in this processor and print where it is
    if(lmaxU != gmaxU)
    {
        lmaxUCell.i = 0; lmaxUCell.j = 0; lmaxUCell.k = 0;
    }

    MPI_Allreduce(&lmaxUCell, &gmaxUCell, 3, MPIU_INT, MPIU_MAX, mesh->MESH_COMM);

    // max in all domains and save ids
    if(gmaxU > maxU)
    {
        maxU     = gmaxU;
        maxUCell = gmaxUCell;
    }
    if(gdxByU_min < dxByU_min)
    {
        dxByU_min = gdxByU_min;
    }

    DMDAVecRestoreArray(fda, ueqn->Ucat,  &ucat);
    DMDAVecRestoreArray(fda, ueqn->lUcont, &ucont);
    DMDAVecRestoreArray(fda, mesh->lCsi, &csi);
    DMDAVecRestoreArray(fda, mesh->lEta, &eta);
    DMDAVecRestoreArray(fda, mesh->lZet, &zet);
    DMDAVecRestoreArray(da,  mesh->lAj, &aj);
    DMDAVecRestoreArray(da,  mesh->lNvert, &nvert);


    return(0);
}

//***************************************************************************************************************//

PetscErrorCode timeStepInfoMultiphase(domain_ *domain, clock_ *clock, PetscReal &minVByA, cellIds &maxDivACell)
{
    flags_        *flags = domain->access.flags;
    mesh_         *mesh  = domain->mesh;
    aeqn_         *aeqn  = domain->aeqn;
    DM            da = mesh->da, fda = mesh->fda;
    DMDALocalInfo info = mesh->info;
    PetscInt      xs = info.xs, xe = info.xs + info.xm;
    PetscInt      ys = info.ys, ye = info.ys + info.ym;
    PetscInt      zs = info.zs, ze = info.zs + info.zm;
    PetscInt      mx = info.mx, my = info.my, mz = info.mz;

    PetscReal     ***nvert, ***aj;

    Cmpnts        ***divAlpha;

    PetscReal     deltaAlphaMax = 0.2;

    PetscInt      i, j, k;
    PetscInt      lxs, lxe, lys, lye, lzs, lze;

    lxs = xs; if (xs==0) lxs = xs+1; lxe = xe; if (xe==mx) lxe = xe-1;
    lys = ys; if (ys==0) lys = ys+1; lye = ye; if (ye==my) lye = ye-1;
    lzs = zs; if (zs==0) lzs = zs+1; lze = ze; if (ze==mz) lze = ze-1;

    PetscReal lminVbyDivAlpha = 1e10, gminVbyDivAlpha = 1e10;
    cellIds   lmaxDivACell; lmaxDivACell.i = 0; lmaxDivACell.j = 0; lmaxDivACell.k = 0;
    cellIds   gmaxDivACell; gmaxDivACell.i = 0; gmaxDivACell.j = 0; gmaxDivACell.k = 0;

    DMDAVecGetArray(da,  mesh->lNvert, &nvert);
    DMDAVecGetArray(da,  mesh->lAj, &aj);
    DMDAVecGetArray(fda, aeqn->lDivMean, &divAlpha);

    // time step due to flow restrictions
    for (k=lzs; k<lze; k++)
    {
        for (j=lys; j<lye; j++)
        {
            for (i=lxs; i<lxe; i++)
            {
                if(isFluidCell(k, j, i, nvert))
                {
                    PetscReal VbyDivAlpha = (1.0 / aj[k][j][i]) / fabs
                                            (
                                                    divAlpha[k][j][i].x - divAlpha[k][j][i-1].x +
                                                    divAlpha[k][j][i].y - divAlpha[k][j-1][i].y +
                                                    divAlpha[k][j][i].z - divAlpha[k-1][j][i].z
                                            );

                    if(VbyDivAlpha <  lminVbyDivAlpha)
                    {
                        lminVbyDivAlpha = VbyDivAlpha;
                        lmaxDivACell.i  = i;
                        lmaxDivACell.j  = j;
                        lmaxDivACell.k  = k;
                    }
                }
            }
        }
    }

    MPI_Allreduce(&lminVbyDivAlpha, &gminVbyDivAlpha, 1, MPIU_REAL, MPIU_MIN, mesh->MESH_COMM);

    if(lminVbyDivAlpha != gminVbyDivAlpha)
    {
        lmaxDivACell.i = 0; lmaxDivACell.j = 0; lmaxDivACell.k = 0;
    }

    MPI_Allreduce(&lmaxDivACell, &gmaxDivACell, 3, MPIU_INT, MPIU_MAX, mesh->MESH_COMM);

    // max in all domains and save ids
    if(gminVbyDivAlpha < minVByA)
    {
        minVByA      = gminVbyDivAlpha * deltaAlphaMax;
        maxDivACell  = gmaxDivACell;
    }

    DMDAVecRestoreArray(da,  mesh->lAj, &aj);
    DMDAVecRestoreArray(da,  mesh->lNvert, &nvert);
    DMDAVecRestoreArray(fda, aeqn->lDivMean, &divAlpha);

    return(0);
}
