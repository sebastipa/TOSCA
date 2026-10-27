//! \file  acquisition.c
//! \brief Acquisition functions definition

#include "include/base.h"
#include "include/domain.h"
#include "include/io.h"
#include "include/inline.h"
#include "sources/ueqn_sources.h"

//***************************************************************************************************************//

PetscErrorCode InitializeAcquisition(domain_ *domain)
{
    // read from control file
    PetscOptionsInsertFile(PETSC_COMM_WORLD, PETSC_NULL, "control.dat", PETSC_TRUE);

    // get number of domains and flags (same for all domains)
    PetscInt nDomains = domain[0].info.nDomains;
    flags_   *flags   = domain[0].access.flags;
    clock_   *clock   = domain[0].clock;

    // domain folder flag
    PetscInt createDomainFolder = 0;

    for(PetscInt d=0; d<nDomains; d++)
    {
        flags_   *flags   = domain[d].access.flags;

        // test if some post processing is present
        if(flags->isAquisitionActive || flags->isWindFarmActive || flags->isIBMActive)
        {
            // create post processing folder
            PetscMPIInt rank;
            MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

            if(!rank)
            {
                errno = 0;
                PetscInt dirRes = mkdir("./postProcessing", 0777);
                if(dirRes != 0 && errno != EEXIST)
                {
                    char error[512];
                    sprintf(error, "could not create postProcessing directory\n");
                    fatalErrorInFunction("InitializeAcquisition",  error);
                }
            }

            // read/allocate acquisition objects
            if(flags->isAquisitionActive)
            {

                acquisition_ *acquisition = domain[d].acquisition;

                // read acquisition flags
                acquisition->isProbesActive     = 0;
                acquisition->isSectionsActive   = 0;
                acquisition->isAverageABLActive = 0;
                acquisition->isAverage3LMActive = 0;
                acquisition->isPerturbABLActive = 0;
                acquisition->isWaterLevelActive = 0;

                PetscOptionsGetInt(PETSC_NULL, PETSC_NULL, "-probes",        &(acquisition->isProbesActive),     PETSC_NULL);
                PetscOptionsGetInt(PETSC_NULL, PETSC_NULL, "-sections",      &(acquisition->isSectionsActive),   PETSC_NULL);
                PetscOptionsGetInt(PETSC_NULL, PETSC_NULL, "-averageABL",    &(acquisition->isAverageABLActive), PETSC_NULL);
                PetscOptionsGetInt(PETSC_NULL, PETSC_NULL, "-average3LM",    &(acquisition->isAverage3LMActive), PETSC_NULL);
                PetscOptionsGetInt(PETSC_NULL, PETSC_NULL, "-perturbABL",    &(acquisition->isPerturbABLActive), PETSC_NULL);
                PetscOptionsGetInt(PETSC_NULL, PETSC_NULL, "-waterLevel",    &(acquisition->isWaterLevelActive), PETSC_NULL);

                // set domain folder flag to 1 is sections are active
                if(acquisition->isSectionsActive || acquisition->isWaterLevelActive) createDomainFolder = 1;
            }

            // set domain folder flag to 1 if wind farm is active
            if(flags->isWindFarmActive) createDomainFolder = 1;

            // create domain folders
            if(createDomainFolder)
            {
                for(PetscInt d=0; d<nDomains; d++)
                {
                    if(!rank)
                    {
                        errno = 0;
                        word domainFolderName = "./postProcessing/" + domain[d].mesh->meshName;
                        PetscInt dirRes = mkdir(domainFolderName.c_str(), 0777);
                        if(dirRes != 0 && errno != EEXIST)
                        {
                            char error[512];
                            sprintf(error, "could not create %s directory", domainFolderName.c_str());
                            fatalErrorInFunction("InitializeAcquisition",  error);
                        }
                    }
                }
            }
        }
    }


    if(flags->isAquisitionActive)
    {
        for(PetscInt d=0; d<nDomains; d++)
        {
            acquisition_ *acquisition = domain[d].acquisition;

            // initialize sections
            sectionsInitialize(acquisition);

            // initialize averages
            averageFieldsInitialize(acquisition);

            // initialize MKE budgets
            averageKEBudgetsInitialize(acquisition);

            // initialize ABL perturbation fields (must go after sections)
            perturbationABLInitialize(acquisition);

            // initialize water level calculation
            waterLevelInitialize(acquisition);

        }

        // initialize probes
        ProbesInitialize(domain);

        // initialize 3LM averaging
        averaging3LMInitialize(domain);

        // initialize ABL averaging
        averagingABLInitialize(domain);
    }

    // sync processors
    MPI_Barrier(PETSC_COMM_WORLD);

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode InitializeAcquisitionPrecursor(domain_ *domain)
{
    // get mesh communicator (precursor has always single domain)
    mesh_ *mesh = domain->mesh;

    // read from control file
    PetscOptionsInsertFile(mesh->MESH_COMM, PETSC_NULL, "control.dat", PETSC_TRUE);

    // get number of domains and flags (same for all domains)
    PetscInt nDomains = domain->info.nDomains;
    flags_ *flags     = domain->access.flags;
    clock_ *clock     = domain->clock;

    // test if some post processing is present
    if(flags->isAquisitionActive)
    {
        PetscMPIInt rank;
        MPI_Comm_rank(mesh->MESH_COMM, &rank);

        if(!rank)
        {
            errno = 0;
            PetscInt dirRes = mkdir("./postProcessing", 0777);
            if(dirRes != 0 && errno != EEXIST)
            {
                char error[512];
                sprintf(error, "could not create postProcessing directory\n");
                fatalErrorInFunction("InitializeAcquisition",  error);
            }
        }

        // read/allocate acquisition objects
        if(flags->isAquisitionActive)
        {
            acquisition_ *acquisition = domain->acquisition;

            // read acquisition flags
            acquisition->isProbesActive     = 0;
            acquisition->isSectionsActive   = 0;
            acquisition->isAverageABLActive = 1;
            acquisition->isAverage3LMActive = 0;
            acquisition->isPerturbABLActive = 0;
            acquisition->isWaterLevelActive = 0;

            PetscOptionsGetInt(PETSC_NULL, PETSC_NULL, "-sections",      &(acquisition->isSectionsActive),   PETSC_NULL);
            PetscOptionsGetInt(PETSC_NULL, PETSC_NULL, "-waterLevel",    &(acquisition->isWaterLevelActive), PETSC_NULL);
        }

        // create meshname folder 
        std::string meshName = domain->mesh->meshName;

        // Remove leading "./" if present
        if (meshName.rfind("./", 0) == 0) { // if meshName starts with "./"
            meshName = meshName.substr(2);
        }

        // Find the first '/'
        std::size_t pos = meshName.find('/');

        std::string baseFolderName;
        std::string subFolderName;

        if (pos != std::string::npos) {
            baseFolderName = meshName.substr(0, pos);
            subFolderName = meshName.substr(pos + 1);
        } else {
            baseFolderName = meshName;
        }
        
        // Create the base folder
        if(!rank)
        {
            std::string basePath = "./postProcessing/" + baseFolderName;
            PetscInt dirRes = mkdir(basePath.c_str(), 0777);
            if (dirRes != 0 && errno != EEXIST) {
                char error[512];
                sprintf(error, "could not create %s directory", basePath.c_str());
                fatalErrorInFunction("InitializeAcquisition", error);
            }
        }

        // create precursor folders
        if(!rank)
        {
            errno = 0;
            word domainFolderName = "./postProcessing/" + domain->mesh->meshName;
            PetscInt dirRes = mkdir(domainFolderName.c_str(), 0777);
            if(dirRes != 0 && errno != EEXIST)
            {
                char error[512];
                sprintf(error, "could not create %s directory", domainFolderName.c_str());
                fatalErrorInFunction("InitializeAcquisition",  error);
            }
        }
    }

    if(flags->isAquisitionActive)
    {
        acquisition_ *acquisition = domain->acquisition;

        // initialize sections
        sectionsInitialize(acquisition);

        /*
        // initialize averages:
        averageFieldsInitialize(acquisition); <- there is a bug since pvCatayst makes it active also for concurent precursor, should stay off

        // initialize ke budgets
        averageKEBudgetsInitialize(acquisition);

        // initialize ABL perturbation fields (must go after sections)
        perturbationABLInitialize(acquisition);

        // initialize probes
        ProbesInitialize(domain);

        // initialize 3LM averaging
        averaging3LMInitialize(domain);
        */

        // initialize ABL averaging
        averagingABLInitialize(domain);

        // initialize water level calculation
        waterLevelInitialize(acquisition);

    }

    // sync processors
    MPI_Barrier(mesh->MESH_COMM);

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode WriteAcquisition(domain_ *domain)
{
    // get number of domains and flags (same for all domains)
    PetscInt nDomains = domain[0].info.nDomains;
    flags_   flags    = domain[0].flags;

    for(PetscInt d=0; d<nDomains; d++)
    {
        // set domain specific flags
        flags_   flags    = domain[d].flags;

        // initialize checkpoint directory 
        initializeTimeDir(domain[d].io);

        if(flags.isAquisitionActive)
        {
            acquisition_ *acquisition = domain[d].acquisition;

            // write sections
            writeSections(acquisition);

            // average fields
            averageFields(acquisition);

            // average ke budgets
            averageKEBudgets(acquisition);

            // average perturbation fields
            averagePerturbationABL(acquisition);

            // compute water level
            writeWaterLevel(acquisition);
        }

        // write the fields
        writeFields(domain[d].io);

        // finalize checkpoint directory 
        finalizeTimeDir(domain[d].io);
    }

    if(flags.isAquisitionActive)
    {
        // write probe data
        writeProbes(domain);

        // write 3LM data
        writeAveraging3LM(domain);

        // write ABL data
        writeAveragingABL(domain);
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode averageFieldsInitialize(acquisition_ *acquisition)
{
    io_    *io    = acquisition->access->io;
    mesh_  *mesh  = acquisition->access->mesh;
    flags_ *flags = acquisition->access->flags;

    if(io->averaging || io->phaseAveraging || io->qCrit || io->vgtQg|| io->vgtRg|| io->vgtQs|| io->vgtRs || io->vgtQr || io->l2Crit || io->sources || io->windFarmForce || flags->isPvCatalystActive || io->continuity)
    {
        PetscMalloc(sizeof(avgFields), &(acquisition->fields));
        avgFields *avg = acquisition->fields;

        if(io->qCrit || flags->isPvCatalystActive)
        {
            VecDuplicate(mesh->Nvert, &(avg->Q));  VecSet(avg->Q,0.);
        }

        if(io->l2Crit)
        {
            VecDuplicate(mesh->Nvert, &(avg->L2));  VecSet(avg->L2,0.);
        }

        if(io->vgtQg)
        {
            VecDuplicate(mesh->Nvert, &(avg->Qg));  VecSet(avg->Qg,0.);
        }

        if(io->vgtRg)
        {
            VecDuplicate(mesh->Nvert, &(avg->Rg));  VecSet(avg->Rg,0.);
        }

        if(io->vgtQs)
        {
            VecDuplicate(mesh->Nvert, &(avg->Qs));  VecSet(avg->Qs,0.);
        }

        if(io->vgtRs)
        {
            VecDuplicate(mesh->Nvert, &(avg->Rs));  VecSet(avg->Rs,0.);
        }

        if(io->vgtQr)
        {
            VecDuplicate(mesh->Nvert, &(avg->Qr));  VecSet(avg->Qr,0.);
        }

        if(io->windFarmForce)
        {
            VecDuplicate(mesh->Cent, &(avg->windFarmForce)); VecSet(avg->windFarmForce, 0.);
        }

        if(io->sources)
        {
            VecDuplicate(mesh->Cent, &(avg->Coriolis)); VecSet(avg->Coriolis, 0.);
            VecDuplicate(mesh->Cent, &(avg->Driving));  VecSet(avg->Driving,  0.);
            VecDuplicate(mesh->Cent, &(avg->xDamping)); VecSet(avg->xDamping, 0.);
            VecDuplicate(mesh->Cent, &(avg->CanopyForce));VecSet(avg->CanopyForce,0.);
            VecDuplicate(mesh->Cent, &(avg->yDampMappedU));VecSet(avg->yDampMappedU,0.);
        }

        if(io->continuity)
        {
            VecDuplicate(mesh->Nvert, &(avg->divU));        VecSet(avg->divU,0.);
        }

        // allocate averaging vectors
        if(io->averaging)
        {
            // allocate memory and set to zero
            VecDuplicate(mesh->Cent,  &(avg->avgU));        VecSet(avg->avgU,0.);
            VecDuplicate(mesh->Nvert, &(avg->avgP));        VecSet(avg->avgP,0.);
            
            DMCreateGlobalVector(mesh->sda, &(avg->avgUU)); VecSet(avg->avgUU,0.);
            VecDuplicate(avg->avgUU,  &(avg->avgDUU));      VecSet(avg->avgDUU,0.);

            if(io->averaging > 1)
            {
                VecDuplicate(mesh->Cent, &(avg->avgOmega)); VecSet(avg->avgOmega,0.);

                if(io->averaging > 2)
                {
                    VecDuplicate(mesh->Nvert, &(avg->avgP2));        VecSet(avg->avgP2,0.);
                    VecDuplicate(mesh->Nvert, &(avg->avgUdotGradP)); VecSet(avg->avgUdotGradP,0.);
                    VecDuplicate(mesh->Nvert, &(avg->avgMagGradU));  VecSet(avg->avgMagGradU,0.);
                    VecDuplicate(mesh->Cent,  &(avg->avgMagUU));     VecSet(avg->avgMagUU,0.);

                    DMCreateGlobalVector(mesh->sda, &(avg->avgOmegaOmega));  VecSet(avg->avgOmegaOmega,0.);
                }
            }

            if(flags->isLesActive)
            {
                VecDuplicate(mesh->Nvert, &(avg->avgNut)); VecSet(avg->avgNut, 0.);
                VecDuplicate(mesh->Nvert, &(avg->avgCs));  VecSet(avg->avgCs, 0.);
            }

        }

        // allocate phase averaging vectors
        if(io->phaseAveraging)
        {

            // allocate memory and set to zero
            VecDuplicate(mesh->Cent,  &(avg->pAvgU));        VecSet(avg->pAvgU,0.);
            VecDuplicate(mesh->Nvert, &(avg->pAvgP));        VecSet(avg->pAvgP,0.);
            DMCreateGlobalVector(mesh->sda, &(avg->pAvgUU)); VecSet(avg->pAvgUU,0.);

            if(io->phaseAveraging > 1)
            {
                VecDuplicate(mesh->Cent, &(avg->pAvgOmega)); VecSet(avg->pAvgOmega,0.);

                if(io->phaseAveraging > 2)
                {
                    VecDuplicate(mesh->Nvert, &(avg->pAvgP2));        VecSet(avg->pAvgP2,0.);
                    VecDuplicate(mesh->Nvert, &(avg->pAvgUdotGradP)); VecSet(avg->pAvgUdotGradP,0.);
                    VecDuplicate(mesh->Nvert, &(avg->pAvgMagGradU));  VecSet(avg->pAvgMagGradU,0.);
                    VecDuplicate(mesh->Cent,  &(avg->pAvgMagUU));     VecSet(avg->pAvgMagUU,0.);

                    DMCreateGlobalVector(mesh->sda, &(avg->pAvgOmegaOmega));  VecSet(avg->pAvgOmegaOmega,0.);
                }
            }

            if(flags->isLesActive)
            {
                VecDuplicate(mesh->Nvert, &(avg->pAvgNut)); VecSet(avg->pAvgNut, 0.);
                VecDuplicate(mesh->Nvert, &(avg->pAvgCs));  VecSet(avg->pAvgCs, 0.);
            }
        }
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode averageKEBudgetsInitialize(acquisition_ *acquisition)
{
    io_    *io    = acquisition->access->io;
    mesh_  *mesh  = acquisition->access->mesh;
    flags_ *flags = acquisition->access->flags;

    if(io->keBudgets)
    {
        PetscMalloc(sizeof(keFields), &(acquisition->keBudFields));
        keFields *ke = acquisition->keBudFields;

        // read flags
        readDictInt("sampling/keBudgets", "cartesian", &(ke->cartesian));
        readDictInt("sampling/keBudgets", "debug", &(ke->debug));

        // read time properties
        readDictDouble("sampling/keBudgets", "avgStartTime",  &(ke->avgStartTime));
        readDictDouble("sampling/keBudgets", "avgPeriod",     &(ke->avgPrd));

        // read box array properties
        readKeBoxArray(ke);

        // set bounds and create comms
        setKeBoundsAndComms(mesh, ke);

        VecDuplicate(mesh->Nvert,   &(ke->Error)); VecSet(ke->Error,0.);
        VecDuplicate(mesh->Nvert,   &(ke->D));     VecSet(ke->D, 0.);
        VecDuplicate(mesh->Nvert,   &(ke->F));     VecSet(ke->F, 0.);
        VecDuplicate(mesh->Nvert,   &(ke->Eps));   VecSet(ke->Eps,0.);

        VecDuplicate(mesh->lNvert,  &(ke->lEm));   VecSet(ke->lEm,0.);
        VecDuplicate(mesh->lCent,   &(ke->lF));     VecSet(ke->lF,0.);
        VecDuplicate(mesh->lCent,   &(ke->lDum));   VecSet(ke->lDum,0.);
        VecDuplicate(mesh->lCent,   &(ke->lDup));   VecSet(ke->lDup,0.);

        if(ke->cartesian)
        {
            // these are local vectors because we need to interpolate them at cell faces
            VecDuplicate(mesh->lNvert, &(ke->lPm));          VecSet(ke->lPm,0.);
            VecDuplicate(mesh->lCent,  &(ke->lUm));          VecSet(ke->lUm,0.);
            VecDuplicate(mesh->lCent,  &(ke->lVmTauSGS));    VecSet(ke->lVmTauSGS,0.);
            VecDuplicate(mesh->lCent,  &(ke->lVm));          VecSet(ke->lVm,0.);
            VecDuplicate(mesh->lCent,  &(ke->lVpVpVp));      VecSet(ke->lVpVpVp,0.);
            VecDuplicate(mesh->lCent,  &(ke->lDpm));         VecSet(ke->lDpm,0.);
            VecDuplicate(mesh->lCent,  &(ke->lDpp));         VecSet(ke->lDpp,0.);
            DMCreateLocalVector(mesh->sda, &(ke->lVpVp   )); VecSet(ke->lVpVp   ,0.);

            VecDuplicate(mesh->lNvert, &(ke->lPturb));       VecSet(ke->lPturb,0.);
            VecDuplicate(mesh->lNvert, &(ke->lPsgs));        VecSet(ke->lPsgs,0.);
        }
        else
        {
            // these are the local vectors for the budget in GCC
            VecDuplicate(mesh->lCent,  &(ke->lVmVpVp)); VecSet(ke->lVmVpVp,0.);
            VecDuplicate(mesh->lCent,  &(ke->lVpVpVp)); VecSet(ke->lVpVpVp,0.);
            VecDuplicate(mesh->lCent,  &(ke->lVDm));    VecSet(ke->lVDm,0.);
            VecDuplicate(mesh->lCent,  &(ke->lVmPmG));  VecSet(ke->lVmPmG,0.);
            VecDuplicate(mesh->lCent,  &(ke->lVpPpG));  VecSet(ke->lVpPpG,0.);
            VecDuplicate(mesh->lCent,  &(ke->lDdVm));   VecSet(ke->lDdVm,0.);
            VecDuplicate(mesh->lCent,  &(ke->lVmCsi));  VecSet(ke->lVmCsi,0.);
            VecDuplicate(mesh->lCent,  &(ke->lVmEta));  VecSet(ke->lVmEta,0.);
            VecDuplicate(mesh->lCent,  &(ke->lVmZet));  VecSet(ke->lVmZet,0.);
            VecDuplicate(mesh->lCent,  &(ke->lVm));     VecSet(ke->lVm,0.);
            VecDuplicate(mesh->lCent,  &(ke->lPm));     VecSet(ke->lPm,0.);
            DMCreateLocalVector(mesh->sda, &(ke->lVpVpCsi)); VecSet(ke->lVpVpCsi,0.);
            DMCreateLocalVector(mesh->sda, &(ke->lVpVpEta)); VecSet(ke->lVpVpEta,0.);
            DMCreateLocalVector(mesh->sda, &(ke->lVpVpZet)); VecSet(ke->lVpVpZet,0.);
            DMCreateLocalVector(mesh->sda, &(ke->lVpVp   )); VecSet(ke->lVpVp   ,0.);
        }

        if(flags->isWindFarmActive)
        {
            VecDuplicate(mesh->Nvert, &(ke->Pf));     VecSet(ke->Pf,0.);
        }

        if(flags->isAblActive && flags->isTeqnActive)
        {
            VecDuplicate(mesh->Nvert, &(ke->Ptheta)); VecSet(ke->Ptheta,0.);
        }

        if(flags->isAblActive)
        {
            VecDuplicate(mesh->Nvert, &(ke->Pinf));   VecSet(ke->Pinf,0.);
        }
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode setKeBoundsAndComms(mesh_ *mesh, keFields *ke)
{
    // search the min and max faces in the i,j,k directions and
    // define communicators

    if(mesh->meshFileType == "cartesian")
    {
        flags_ *flags = mesh->access->flags;

        DMDALocalInfo info = mesh->info;
        DM            da = mesh->da, fda = mesh->fda, sda = mesh->sda;

        PetscInt       xs = info.xs, xe = info.xs + info.xm;
        PetscInt       ys = info.ys, ye = info.ys + info.ym;
        PetscInt       zs = info.zs, ze = info.zs + info.zm;
        PetscInt       mx = info.mx, my = info.my, mz = info.mz;

        PetscInt       i, j, k, b;
        PetscInt       lxs, lxe, lys, lye, lzs, lze;

        Vec            Coor;
        Cmpnts         ***coor;

        // max perturbation amplitude
        PetscReal maxPerturb  = 1e-10;

        // get global parallel info
        PetscMPIInt nprocs; MPI_Comm_size(mesh->MESH_COMM, &nprocs);
        PetscMPIInt rank;   MPI_Comm_rank(mesh->MESH_COMM, &rank);

        // processor perturbation for search (changes between processors)
        PetscReal procContrib = maxPerturb * ((PetscReal)rank + 1) / (PetscReal)nprocs;

        // indices for internal cells
        lxs = xs; if (lxs==0) lxs++; lxe = xe; if (lxe==mx) lxe--;
        lys = ys; if (lys==0) lys++; lye = ye; if (lye==my) lye--;
        lzs = zs; if (lzs==0) lzs++; lze = ze; if (lze==mz) lze--;

        DMGetCoordinatesLocal(da, &Coor);
        DMDAVecGetArray(fda, Coor, &coor);

        // do 1D search of each box
        for(b=0; b<ke->nBox; b++)
        {
            keBox *box = ke->box[b];

            PetscInt commColor;

            PetscReal xmin_b = box->center.x - 0.5 * box->sizeX,
                      xmax_b = box->center.x + 0.5 * box->sizeX,
                      ymin_b = box->center.y - 0.5 * box->sizeY,
                      ymax_b = box->center.y + 0.5 * box->sizeY,
                      zmin_b = box->center.z - 0.5 * box->sizeZ,
                      zmax_b = box->center.z + 0.5 * box->sizeZ;

            // exclusion region
            if
            (
                coor[zs ][ys ][xs ].x > xmax_b ||
                coor[lze-1][lye-1][lxe-1].x < xmin_b ||
                coor[zs ][ys ][xs ].y > ymax_b ||
                coor[lze-1][lye-1][lxe-1].y < ymin_b ||
                coor[zs ][ys ][xs ].z > zmax_b ||
                coor[lze-1][lye-1][lxe-1].z < zmin_b
            )
            {
                commColor = 0;
                box->thisBoxControlled = 0;
            }
            else
            {
                commColor = 1;
                box->thisBoxControlled = 1;
            }

            // create communicator
            MPI_Comm_split(mesh->MESH_COMM, commColor, rank, &(box->KEBOX_COMM));

            // find writer rank number as seen in the MESH_COMM
            PetscMPIInt thisBoxRank = 10, lwriterRank;
            MPI_Comm_rank(box->KEBOX_COMM, &thisBoxRank);

            if(!thisBoxRank && commColor == 1) lwriterRank = rank;
            else                               lwriterRank = 0;

            // scatter this info among all processors in the box->KEBOX_COMM
            MPI_Allreduce(&lwriterRank, &(box->writerRank), 1, MPI_INT, MPI_MAX, mesh->MESH_COMM);

            if(rank == box->writerRank && ke->debug)
            {
                printf(" > box %s writer rank global/local ordering: %d/%d\n", (*box->name).c_str(), box->writerRank, thisBoxRank);
            }

            PetscInt  iS = 0, jS = 0, kS = 0, iE = 0, jE = 0, kE = 0;

            // now find start and ending face indices
            if(commColor)
            {
                PetscReal lstartDist, gstartDist;
                PetscReal lendDist, gendDist;

                // k start/end: x direction
                lstartDist = 1e30, gstartDist = 1e30;
                lendDist   = 1e30, gendDist   = 1e30;

                for (k = lzs; k < lze; k++)
                {
                    PetscReal startDist = fabs(coor[k][ys][xs].x - xmin_b);
                    PetscReal endDist   = fabs(coor[k][ys][xs].x - xmax_b);

                    if(startDist < lstartDist)
                    {
                        lstartDist = startDist + procContrib;
                        kS = k;
                    }

                    if(endDist < lendDist)
                    {
                        lendDist = endDist + procContrib;
                        kE = k;
                    }
                }

                MPI_Allreduce(&lstartDist, &gstartDist, 1, MPIU_REAL, MPIU_MIN, box->KEBOX_COMM);
                MPI_Allreduce(&lendDist, &gendDist, 1, MPIU_REAL, MPIU_MIN, box->KEBOX_COMM);

                // compare global and local, where they agree this processor contains start/end faces
                if(lstartDist != gstartDist) kS = 0;
                if(lendDist != gendDist) kE = 0;

                // j start/end: z direction
                lstartDist = 1e30, gstartDist = 1e30;
                lendDist   = 1e30, gendDist   = 1e30;

                for (j = lys; j < lye; j++)
                {
                    PetscReal startDist = fabs(coor[zs][j][xs].z - zmin_b);
                    PetscReal endDist   = fabs(coor[zs][j][xs].z - zmax_b);

                    if(startDist < lstartDist)
                    {
                        lstartDist = startDist + procContrib;
                        jS = j;
                    }

                    if(endDist < lendDist)
                    {
                        lendDist = endDist + procContrib;
                        jE = j;
                    }
                }

                MPI_Allreduce(&lstartDist, &gstartDist, 1, MPIU_REAL, MPIU_MIN, box->KEBOX_COMM);
                MPI_Allreduce(&lendDist, &gendDist, 1, MPIU_REAL, MPIU_MIN, box->KEBOX_COMM);

                // compare global and local, where they agree this processor contains start/end faces
                if(lstartDist != gstartDist) jS = 0;
                if(lendDist != gendDist) jE = 0;

                // j start/end: z direction
                lstartDist = 1e30, gstartDist = 1e30;
                lendDist   = 1e30, gendDist   = 1e30;

                for (i = lxs; i < lxe; i++)
                {
                    PetscReal startDist = fabs(coor[zs][ys][i].y - ymin_b);
                    PetscReal endDist   = fabs(coor[zs][ys][i].y - ymax_b);

                    if(startDist < lstartDist)
                    {
                        lstartDist = startDist + procContrib;
                        iS = i;
                    }

                    if(endDist < lendDist)
                    {
                        lendDist = endDist + procContrib;
                        iE = i;
                    }
                }

                MPI_Allreduce(&lstartDist, &gstartDist, 1, MPIU_REAL, MPIU_MIN, box->KEBOX_COMM);
                MPI_Allreduce(&lendDist, &gendDist, 1, MPIU_REAL, MPIU_MIN, box->KEBOX_COMM);

                // compare global and local, where they agree this processor contains start/end faces
                if(lstartDist != gstartDist) iS = 0;
                if(lendDist != gendDist) iE = 0;

                // scatter indices to all processors belonging to the KEBOX_COMM
                MPI_Allreduce(&kS, &(box->minKFace), 1, MPIU_INT, MPI_MAX, box->KEBOX_COMM);
                MPI_Allreduce(&kE, &(box->maxKFace), 1, MPIU_INT, MPI_MAX, box->KEBOX_COMM);
                MPI_Allreduce(&jS, &(box->minJFace), 1, MPIU_INT, MPI_MAX, box->KEBOX_COMM);
                MPI_Allreduce(&jE, &(box->maxJFace), 1, MPIU_INT, MPI_MAX, box->KEBOX_COMM);
                MPI_Allreduce(&iS, &(box->minIFace), 1, MPIU_INT, MPI_MAX, box->KEBOX_COMM);
                MPI_Allreduce(&iE, &(box->maxIFace), 1, MPIU_INT, MPI_MAX, box->KEBOX_COMM);

            }

            if(ke->debug && rank==box->writerRank)
            {
                printf(" > start k face idx = %ld, end k face idx = %ld\n", box->minKFace, box->maxKFace);
                printf(" > start j face idx = %ld, end j face idx = %ld\n", box->minJFace, box->maxJFace);
                printf(" > start i face idx = %ld, end i face idx = %ld\n", box->minIFace, box->maxIFace);
                printf("\n");
            }
        }

        DMDAVecRestoreArray(fda, Coor, &coor);

    }
    else
    {
        char error[512];
        sprintf(error, "keBudgets on box geometries is only defined for cartesian meshes\n");
        fatalErrorInFunction("setKeBoundsAndComms",  error);
    }


    return(0);
}

//***************************************************************************************************************//

PetscErrorCode readKeBoxArray(keFields *ke)
{
    // define the local variables
    std::vector<std::string>   boxName;
    std::vector<Cmpnts>        center;
    std::vector<Cmpnts>        dimXYZ;

    std::string boxName_i;
    Cmpnts      center_i, dimXYZ_i;

    PetscInt    nBox = 0;

    // pointer for strtod and strtol
    char        *eptr;

    // file stream
    std::ifstream indata;

    // word by word read
    char word[256];
    std::string token;

    // dictionary name
    std::string dictName("./sampling/keBudgets");

    // open dictionary
    indata.open(dictName);

    if(!indata)
    {
        char error[512];
        sprintf(error, "could not open %s dictionary\n", dictName.c_str());
        fatalErrorInFunction("readBoxArray",  error);
    }
    else
    {
        // get word by word till end of dictionary
        while(!indata.eof())
        {
            indata >> word;

            // test if found subdictionary
            if
            (
                strcmp
                (
                    "boxArray",
                    word
                ) == 0
            )
            {
                // read the first "{"
                indata >> word;

                std::string token1(word);

                // test if braket is the first word after the subdictionary entry
                if(trim(token1)=="{")
                {
                    // read all boxes until end of file (should find "}" before eof)
                    while(!indata.eof())
                    {
                        // from here start to read the boxes

                        // read box ID
                        indata >> word;
                        boxName_i = word;

                        // check if have hit the end of the list
                        if(trim(boxName_i)=="}")
                        {
                            if(nBox>0)
                            {
                                // close the file
                                indata.close();

                                // allocate memory and store the variables
                                PetscMalloc(nBox * sizeof(keBox*), &(ke->box));

                                // center locations
                                for(PetscInt p=0; p<nBox; p++)
                                {
                                    ke->box[p] = new keBox;
                                    ke->box[p]->name = new std::string;

                                    // assign the pointers to the singly created variables in memory
                                    *(ke->box[p]->name)   = boxName[p];
                                    ke->box[p]->center = nSet(center[p]);
                                    ke->box[p]->sizeX  = dimXYZ[p].x;
                                    ke->box[p]->sizeY  = dimXYZ[p].y;
                                    ke->box[p]->sizeZ  = dimXYZ[p].z;

                                    if(ke->debug)
                                    {
                                        PetscPrintf(PETSC_COMM_WORLD,"keDebug: Box %s\n",(*ke->box[p]->name).c_str());
                                        PetscPrintf(PETSC_COMM_WORLD," > center  (%f %f %f)\n",ke->box[p]->center.x, ke->box[p]->center.y, ke->box[p]->center.z);
                                        PetscPrintf(PETSC_COMM_WORLD," > sizeXYZ (%f %f %f)\n",ke->box[p]->sizeX, ke->box[p]->sizeY, ke->box[p]->sizeZ);
                                    }
                                }

                                // wind farm size
                                ke->nBox = nBox;

                                // clear the local variables
                                std::vector<std::string>   ().swap(boxName);
                                std::vector<Cmpnts>        ().swap(center);
                                std::vector<Cmpnts>        ().swap(dimXYZ);

                                return(0);
                            }
                            else
                            {
                                char error[512];
                                sprintf(error, "expected at least one box in subdictionary boxArray of %s dictionary\n", dictName.c_str());
                                fatalErrorInFunction("readBoxArray",  error);
                            }
                        }

                        // check if have hit another list (this was not closed with "}")
                        if(trim(boxName_i)=="{")
                        {
                            char error[512];
                            sprintf(error, "missing '}' token in subdictionary boxArray of %s dictionary\n", dictName.c_str());
                            fatalErrorInFunction("readBoxArray",  error);
                        }

                        // store the box name
                        boxName.push_back(boxName_i);

                        // parameters are enclosed by '()', so read the first
                        indata >> word;
                        token = word;
                        if(trim(token)=="(")
                        {
                            // read boxCenter keyword
                            indata >> word;
                            token = word;
                            if(trim(token)=="boxCenter")
                            {
                                // read the turbine base vector

                                // start reading vector ------------------------------------------------------------------------------------------------------------------------------------------------

                                // the vector is in (x y z) format, so
                                // 1. read the first parenthesis
                                // 2. read the 3 doubles
                                // 3. look for the closing parethesis

                                // read the first component (contains "(" character)
                                indata >> word;

                                std::string first(word);
                                if (first.find ("(") != std::string::npos)
                                {
                                    // remove "("" character from the first component
                                    PetscInt l1 = first.size();
                                    for(PetscInt i=0;i<l1;i++)
                                    {
                                        // save the first component
                                        word[i] = word[i+1];
                                    }

                                    center_i.x = std::strtod(word, &eptr);

                                    // check if the first component is a PetscReal, throw error otherwise
                                    std::string cmp1(word);

                                    if(isNumber(cmp1))
                                    {
                                        if (cmp1.find ('.') == std::string::npos)
                                        {
                                            char error[512];
                                            sprintf(error, "expected <PetscReal> in vector defined by keyword baseLocation in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                            fatalErrorInFunction("readBoxArray",  error);
                                        }
                                    }
                                    else
                                    {
                                        char error[512];
                                        sprintf(error, "expected <PetscReal> in vector defined by keyword baseLocation in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                        fatalErrorInFunction("readBoxArray",  error);
                                    }

                                    // read the second component
                                    indata >> word;
                                    center_i.y = std::strtod(word, &eptr);

                                    // check if the second component is a PetscReal, throw error otherwise
                                    std::string cmp2(word);

                                    if(isNumber(cmp2))
                                    {
                                        if (cmp2.find ('.') == std::string::npos)
                                        {
                                            char error[512];
                                            sprintf(error, "expected <PetscReal> in vector defined by keyword baseLocation in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                            fatalErrorInFunction("readBoxArray",  error);
                                        }
                                    }
                                    else
                                    {
                                        char error[512];
                                        sprintf(error, "expected <PetscReal> in vector defined by keyword baseLocation in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                        fatalErrorInFunction("readBoxArray",  error);
                                    }

                                    // read the third component (contains ")" character)
                                    indata >> word;

                                    std::string last(word);
                                    if (last.find (")") != std::string::npos)
                                    {
                                        // remove ") character from the last component and store
                                        center_i.z = std::strtod(word, &eptr);

                                        // check if the first component is a PetscReal, throw error otherwise
                                        std::string cmp3(word);

                                        if(isNumber(cmp3))
                                        {
                                            if (cmp3.find ('.') == std::string::npos)
                                            {
                                                char error[512];
                                                sprintf(error, "expected <PetscReal> in vector defined by keyword baseLocation in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                                fatalErrorInFunction("readBoxArray",  error);
                                            }
                                        }
                                        else
                                        {
                                           char error[512];
                                           sprintf(error, "expected <PetscReal> in vector defined by keyword baseLocation in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                           fatalErrorInFunction("readBoxArray",  error);
                                        }

                                        // save the base location
                                        center.push_back(center_i);

                                        // read the size of the box
                                        // read sizeXYZ keyword
                                        indata >> word;
                                        token = word;
                                        if(trim(token)=="sizeXYZ")
                                        {
                                            // read the box size vector

                                            // the vector is in (x y z) format, so
                                            // 1. read the first parenthesis
                                            // 2. read the 3 doubles
                                            // 3. look for the closing parethesis

                                            // read the first component (contains "(" character)
                                            indata >> word;

                                            std::string first(word);
                                            if (first.find ("(") != std::string::npos)
                                            {
                                               // remove "("" character from the first component
                                               PetscInt l1 = first.size();
                                               for(PetscInt i=0;i<l1;i++)
                                               {
                                                   // save the first component
                                                   word[i] = word[i+1];
                                               }

                                               dimXYZ_i.x = std::strtod(word, &eptr);

                                               // check if the first component is a PetscReal, throw error otherwise
                                               std::string cmp1(word);

                                               if(isNumber(cmp1))
                                               {
                                                   if (cmp1.find ('.') == std::string::npos)
                                                   {
                                                       char error[512];
                                                       sprintf(error, "expected <PetscReal> in vector defined by keyword baseLocation in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                                       fatalErrorInFunction("readBoxArray",  error);
                                                   }
                                               }
                                               else
                                               {
                                                   char error[512];
                                                   sprintf(error, "expected <PetscReal> in vector defined by keyword baseLocation in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                                   fatalErrorInFunction("readBoxArray",  error);
                                               }

                                               // read the second component
                                               indata >> word;
                                               dimXYZ_i.y = std::strtod(word, &eptr);

                                               // check if the second component is a PetscReal, throw error otherwise
                                               std::string cmp2(word);

                                               if(isNumber(cmp2))
                                               {
                                                   if (cmp2.find ('.') == std::string::npos)
                                                   {
                                                       char error[512];
                                                       sprintf(error, "expected <PetscReal> in vector defined by keyword baseLocation in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                                       fatalErrorInFunction("readBoxArray",  error);
                                                   }
                                               }
                                               else
                                               {
                                                   char error[512];
                                                   sprintf(error, "expected <PetscReal> in vector defined by keyword baseLocation in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                                   fatalErrorInFunction("readBoxArray",  error);
                                               }

                                               // read the third component (contains ")" character)
                                               indata >> word;

                                               std::string last(word);
                                               if (last.find (")") != std::string::npos)
                                               {
                                                   // remove ") character from the last component and store
                                                   dimXYZ_i.z = std::strtod(word, &eptr);

                                                   // check if the first component is a PetscReal, throw error otherwise
                                                   std::string cmp3(word);

                                                   if(isNumber(cmp3))
                                                   {
                                                       if (cmp3.find ('.') == std::string::npos)
                                                       {
                                                           char error[512];
                                                           sprintf(error, "expected <PetscReal> in vector defined by keyword baseLocation in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                                           fatalErrorInFunction("readBoxArray",  error);
                                                       }
                                                   }
                                                   else
                                                   {
                                                       char error[512];
                                                       sprintf(error, "expected <PetscReal> in vector defined by keyword baseLocation in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                                       fatalErrorInFunction("readBoxArray",  error);
                                                   }

                                                   // save the base location
                                                   dimXYZ.push_back(dimXYZ_i);

                                                   // increate turbine counter
                                                   nBox++;

                                                   // read the closing ')'
                                                   indata >> word;
                                                   token = word;
                                                   if(trim(token)!=")")
                                                   {
                                                       char error[512];
                                                       sprintf(error, "expected <)>  at end of subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                                       fatalErrorInFunction("readBoxArray",  error);
                                                   }
                                               }
                                               else
                                               {
                                                   char error[512];
                                                   sprintf(error, "expected <)>  after vector defined by keyword sizeXYZ in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                                   fatalErrorInFunction("readBoxArray",  error);
                                               }
                                           }
                                           else
                                           {
                                               char error[512];
                                               sprintf(error, "expected <(>  after keyword sizeXYZ in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                               fatalErrorInFunction("readBoxArray",  error);
                                           }
                                       }
                                       else
                                       {
                                           char error[512];
                                           sprintf(error, "expected sizeXYZ keyword in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                           fatalErrorInFunction("readBoxArray",  error);
                                       }
                                   }
                                   else
                                   {
                                       char error[512];
                                       sprintf(error, "expected <)>  after vector defined by keyword boxCenter in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                       fatalErrorInFunction("readBoxArray",  error);
                                   }
                               }
                               else
                               {
                                   char error[512];
                                   sprintf(error, "expected <(>  after keyword boxCenter in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                   fatalErrorInFunction("readBoxArray",  error);
                               }
                               // End of reading vector ------------------------------------------------------------------------------------------------------------------------------------------------
                            }
                            else
                            {
                                char error[512];
                                sprintf(error, "expected boxCenter keyword in subdictionary %s of %s dictionary, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                                fatalErrorInFunction("readBoxArray",  error);
                            }
                        }
                        else
                        {
                            char error[512];
                            sprintf(error, "expected <(> token after keyword %s in dictionary %s, found '%s'\n", boxName_i.c_str(), dictName.c_str(), word);
                            fatalErrorInFunction("readBoxArray",  error);
                        }
                    }
                    // have reached this point without finding }: throws error
                    char error[512];
                    sprintf(error, "missing '}' token at end of boxArray subdictionary in %s dictionary\n", dictName.c_str());
                    fatalErrorInFunction("readBoxArray",  error);
                }
                else
                {
                    char error[512];
                    sprintf(error, "expected '{' token after keyword boxArray in dictionary %s, found '%s'\n", dictName.c_str(), word);
                    fatalErrorInFunction("readBoxArray",  error);
                }
            }
        }
        char error[512];
        sprintf(error, "could not find subdictionary boxArray in dictionary %s\n", dictName.c_str());
        fatalErrorInFunction("readBoxArray",  error);
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode averageFields(acquisition_ *acquisition)
{
    io_    *io    = acquisition->access->io;
    clock_ *clock  = acquisition->access->clock;

    if(io->averaging || io->phaseAveraging)
    {
        // accumulation flags for current time step
        PetscInt    accumulate         = 0;
        PetscInt    accumulateAvg      = 0;
        PetscInt    accumulatePhaseAvg = 0;
        PetscReal   epsilon            = 1e-8;

        if(io->averaging)
        {
            PetscReal startTimeAvg         = io->avgStartTime;
            PetscReal timeIntervalAvg      = io->avgPrd;
            // check if must accumulate averaged fields
            if(mustWrite(clock->time, startTimeAvg, timeIntervalAvg))
            {
                accumulateAvg = 1;
            }
        }

        if(io->phaseAveraging)
        {
            PetscReal startTimePhaseAvg    = io->phAvgStartTime;
            PetscReal timeIntervalPhaseAvg = io->phAvgPrd;

            // check if must accumulate phase averaged fields
            if(mustWrite(clock->time, startTimePhaseAvg, timeIntervalPhaseAvg))
            {
                accumulatePhaseAvg = 1;
            }
        }

        accumulate = accumulateAvg + accumulatePhaseAvg;

        if(accumulate)
        {
            mesh_  *mesh   = acquisition->access->mesh;
            flags_ *flags  = acquisition->access->flags;

            ueqn_  *ueqn   = acquisition->access->ueqn;
            peqn_  *peqn   = acquisition->access->peqn;
            les_   *les    = NULL;

            avgFields *avg = acquisition->fields;

            DMDALocalInfo info = mesh->info;
            DM            da = mesh->da, fda = mesh->fda, sda = mesh->sda;

            PetscInt       xs = info.xs, xe = info.xs + info.xm;
            PetscInt       ys = info.ys, ye = info.ys + info.ym;
            PetscInt       zs = info.zs, ze = info.zs + info.zm;
            PetscInt       mx = info.mx, my = info.my, mz = info.mz;

            PetscInt       i, j, k;
            PetscInt       lxs, lxe, lys, lye, lzs, lze;

            Cmpnts         ***ucat, ***csi, ***eta, ***zet;
            PetscReal      ***p, ***nut, ***cs, ***nvert, ***meshTag, ***aj;

            Cmpnts         ***u_mean, ***maguu_mean, ***w_mean,
                           ***u_phase, ***maguu_phase, ***w_phase;

            PetscReal      ***p_mean, ***p2_mean, ***udgp_mean, ***maggradu_mean, ***nut_mean, ***cs_mean,
                           ***p_phase, ***p2_phase, ***udgp_phase, ***maggradu_phase, ***nut_phase, ***cs_phase;

            symmTensor     ***uu_mean, ***uu_phase, ***ww_mean, ***ww_phase;

            PetscReal      ts, te;

            // averaging weights
            PetscReal       aN, pN;
            PetscReal       m1, m2, p1, p2;

            PetscTime(&ts);

            // indices for internal cells
            lxs = xs; if (lxs==0) lxs++; lxe = xe; if (lxe==mx) lxe--;
            lys = ys; if (lys==0) lys++; lye = ye; if (lye==my) lye--;
            lzs = zs; if (lzs==0) lzs++; lze = ze; if (lze==mz) lze--;

            // get solution arrays
            DMDAVecGetArray(fda, ueqn->lUcat,  &ucat);
            DMDAVecGetArray(da,  mesh->lAj,    &aj);
            DMDAVecGetArray(da,  mesh->lNvert, &nvert);
            DMDAVecGetArray(da,  mesh->lmeshTag, &meshTag);
            DMDAVecGetArray(fda, mesh->lCsi,   &csi);
            DMDAVecGetArray(fda, mesh->lEta,   &eta);
            DMDAVecGetArray(fda, mesh->lZet,   &zet);
            DMDAVecGetArray(da,  peqn->lP,     &p);

            if(flags->isLesActive)
            {
                les = acquisition->access->les;

                DMDAVecGetArray(da, les->lNu_t, &nut);
                DMDAVecGetArray(da, les->lCs, &cs);
            }

            // get averaged arrays
            if(accumulateAvg)
            {
                aN = (PetscReal)io->avgWeight;
                m1 = aN  / (aN + 1.0);
                m2 = 1.0 / (aN + 1.0);

                DMDAVecGetArray(fda, avg->avgU,  &u_mean);
                DMDAVecGetArray(da,  avg->avgP,  &p_mean);
                DMDAVecGetArray(sda, avg->avgUU, &uu_mean);

                if(io->averaging > 1)
                {
                    DMDAVecGetArray(fda, avg->avgOmega, &w_mean);

                    if(io->averaging > 2)
                    {
                        DMDAVecGetArray(da,  avg->avgP2,        &p2_mean);
                        DMDAVecGetArray(da,  avg->avgUdotGradP, &udgp_mean);
                        DMDAVecGetArray(da,  avg->avgMagGradU,  &maggradu_mean);
                        DMDAVecGetArray(fda, avg->avgMagUU,     &maguu_mean);

                        DMDAVecGetArray(sda, avg->avgOmegaOmega, &ww_mean);
                    }
                }

                if(flags->isLesActive)
                {
                    DMDAVecGetArray(da, avg->avgNut, &nut_mean);
                    DMDAVecGetArray(da, avg->avgCs,  &cs_mean);
                }
            }

            // get phase averaged arrays
            if (accumulatePhaseAvg)
            {
                pN = (PetscReal)io->pAvgWeight;
                p1 = pN  / (pN + 1.0);
                p2 = 1.0 / (pN + 1.0);

                DMDAVecGetArray(fda, avg->pAvgU,  &u_phase);
                DMDAVecGetArray(da,  avg->pAvgP,  &p_phase);
                DMDAVecGetArray(sda, avg->pAvgUU, &uu_phase);

                if(io->phaseAveraging > 1)
                {
                    DMDAVecGetArray(fda, avg->pAvgOmega, &w_phase);

                    if(io->phaseAveraging > 2)
                    {
                        DMDAVecGetArray(da,  avg->pAvgP2,        &p2_phase);
                        DMDAVecGetArray(da,  avg->pAvgUdotGradP, &udgp_phase);
                        DMDAVecGetArray(da,  avg->pAvgMagGradU,  &maggradu_phase);
                        DMDAVecGetArray(fda, avg->pAvgMagUU,     &maguu_phase);

                        DMDAVecGetArray(sda, avg->pAvgOmegaOmega, &ww_phase);
                    }
                }

                if(flags->isLesActive)
                {
                    DMDAVecGetArray(da, avg->pAvgNut, &nut_phase);
                    DMDAVecGetArray(da, avg->pAvgCs,  &cs_phase);
                }
            }

            for (k = lzs; k < lze; k++)
            {
                for (j = lys; j < lye; j++)
                {
                    for (i = lxs; i < lxe; i++)
                    {
                        // pre-set base variables for speed
                        PetscReal U = ucat[k][j][i].x,
                                  V = ucat[k][j][i].y,
                                  W = ucat[k][j][i].z,
                                  P = p[k][j][i];

                        PetscReal dudc, dvdc, dwdc,
                                  dude, dvde, dwde,
                                  dudz, dvdz, dwdz;
                        PetscReal du_dx, du_dy, du_dz,
                                  dv_dx, dv_dy, dv_dz,
                                  dw_dx, dw_dy, dw_dz;
                        PetscReal dpdc, dpde, dpdz;
                        PetscReal dp_dx, dp_dy, dp_dz;

                        PetscReal csi0 = csi[k][j][i].x,
                                  csi1 = csi[k][j][i].y,
                                  csi2 = csi[k][j][i].z;
                        PetscReal eta0 = eta[k][j][i].x,
                                  eta1 = eta[k][j][i].y,
                                  eta2 = eta[k][j][i].z;
                        PetscReal zet0 = zet[k][j][i].x,
                                  zet1 = zet[k][j][i].y,
                                  zet2 = zet[k][j][i].z;
                        PetscReal ajc  = aj[k][j][i];

                        Compute_du_center
                        (
                            mesh,
                            i, j, k, mx, my, mz, ucat, nvert, meshTag, &dudc,
                            &dvdc, &dwdc, &dude, &dvde, &dwde, &dudz, &dvdz, &dwdz
                        );

                        Compute_dscalar_center
                        (
                            mesh,
                            i, j, k, mx, my, mz, p, nvert, meshTag, &dpdc, &dpde, &dpdz
                        );

                        Compute_du_dxyz
                        (
                            mesh,
                            csi0, csi1, csi2, eta0, eta1, eta2, zet0,
                            zet1, zet2, ajc, dudc, dvdc, dwdc, dude, dvde, dwde,
                            dudz, dvdz, dwdz, &du_dx, &dv_dx, &dw_dx, &du_dy,
                            &dv_dy, &dw_dy, &du_dz, &dv_dz, &dw_dz
                        );

                        Compute_dscalar_dxyz
                        (
                            mesh,
                            csi0, csi1, csi2, eta0, eta1, eta2,
                            zet0, zet1, zet2, ajc, dpdc, dpde, dpdz, &dp_dx,
                            &dp_dy, &dp_dz
                        );

                        PetscReal omega_x = dw_dy - dv_dz,
                                  omega_y = du_dz - dw_dx,
                                  omega_z = dv_dx - du_dy;

                        // cumulate the averaged fields
                        if(accumulateAvg)
                        {
                            // cumulate avgU
                            u_mean[k][j][i].x = m1 * u_mean[k][j][i].x + m2 * U;
                            u_mean[k][j][i].y = m1 * u_mean[k][j][i].y + m2 * V;
                            u_mean[k][j][i].z = m1 * u_mean[k][j][i].z + m2 * W;

                            // cumulate avgP
                            p_mean[k][j][i] = m1 * p_mean[k][j][i] + m2 * P;

                            // cumulate avgUU
                            uu_mean[k][j][i].xx = m1 * uu_mean[k][j][i].xx + m2 * (U-u_mean[k][j][i].x) * (U-u_mean[k][j][i].x);
                            uu_mean[k][j][i].yy = m1 * uu_mean[k][j][i].yy + m2 * (V-u_mean[k][j][i].y) * (V-u_mean[k][j][i].y);
                            uu_mean[k][j][i].zz = m1 * uu_mean[k][j][i].zz + m2 * (W-u_mean[k][j][i].z) * (W-u_mean[k][j][i].z);

                            uu_mean[k][j][i].xy = m1 * uu_mean[k][j][i].xy + m2 * (U-u_mean[k][j][i].x) * (V-u_mean[k][j][i].y);
                            uu_mean[k][j][i].xz = m1 * uu_mean[k][j][i].xz + m2 * (U-u_mean[k][j][i].x) * (W-u_mean[k][j][i].z);
                            uu_mean[k][j][i].yz = m1 * uu_mean[k][j][i].yz + m2 * (V-u_mean[k][j][i].y) * (W-u_mean[k][j][i].z);

                            if (flags->isLesActive)
                            {
                                // cumulate avgNut and avgCs
                                nut_mean[k][j][i] = m1 * nut_mean[k][j][i] + m2 * nut[k][j][i];
                                cs_mean[k][j][i]  = m1 * cs_mean[k][j][i]  + m2 * cs[k][j][i];
                            }

                            if(io->averaging > 1)
                            {
                                // cumulate avgOmega
                                w_mean[k][j][i].x = m1 * w_mean[k][j][i].x + m2 * omega_x;
                                w_mean[k][j][i].y = m1 * w_mean[k][j][i].y + m2 * omega_y;
                                w_mean[k][j][i].z = m1 * w_mean[k][j][i].z + m2 * omega_z;

                                if(io->averaging > 2)
                                {
                                    // cumulate avgOmegaOmega
                                    ww_mean[k][j][i].xx = m1 * ww_mean[k][j][i].xx + m2 * (omega_x-w_mean[k][j][i].x) * (omega_x-w_mean[k][j][i].x);
                                    ww_mean[k][j][i].yy = m1 * ww_mean[k][j][i].yy + m2 * (omega_y-w_mean[k][j][i].y) * (omega_y-w_mean[k][j][i].y);
                                    ww_mean[k][j][i].zz = m1 * ww_mean[k][j][i].zz + m2 * (omega_z-w_mean[k][j][i].z) * (omega_z-w_mean[k][j][i].z);

                                    ww_mean[k][j][i].xy = m1 * ww_mean[k][j][i].xy + m2 * (omega_x-w_mean[k][j][i].x) * (omega_y-w_mean[k][j][i].y);
                                    ww_mean[k][j][i].xz = m1 * ww_mean[k][j][i].xz + m2 * (omega_x-w_mean[k][j][i].x) * (omega_z-w_mean[k][j][i].z);
                                    ww_mean[k][j][i].yz = m1 * ww_mean[k][j][i].yz + m2 * (omega_y-w_mean[k][j][i].y) * (omega_z-w_mean[k][j][i].z);

                                    // cumulate avgP2
                                    p2_mean[k][j][i] = m1 * p2_mean[k][j][i] + m2 * P * P;

                                    // cumulate avgUdotGradP
                                    udgp_mean[k][j][i] = m1 * udgp_mean[k][j][i] + m2 * (U * dp_dx + V * dp_dy + W * dp_dz);

                                    // cumulate avgMagGradU
                                    maggradu_mean[k][j][i]
                                    =
                                    m1 * maggradu_mean[k][j][i] +
                                    m2 * sqrt
                                    (
                                        2.0*
                                        (
                                            pow(du_dx, 2.) + pow(du_dy, 2.) + pow(du_dz, 2.) +
                                            pow(dv_dx, 2.) + pow(dv_dy, 2.) + pow(dv_dz, 2.) +
                                            pow(dw_dx, 2.) + pow(dw_dy, 2.) + pow(dw_dz, 2.)
                                        )
                                    );

                                    // cumulate avgMagUU
                                    maguu_mean[k][j][i].x = m1 * maguu_mean[k][j][i].x + m2 * (U * U + V * V + W * W) * U;
                                    maguu_mean[k][j][i].y = m1 * maguu_mean[k][j][i].y + m2 * (U * U + V * V + W * W) * V;
                                    maguu_mean[k][j][i].z = m1 * maguu_mean[k][j][i].z + m2 * (U * U + V * V + W * W) * W;
                                }
                            }
                        }

                        // cumulate the phase averaged fields
                        if(accumulatePhaseAvg)
                        {
                            // cumulate avgU
                            u_phase[k][j][i].x = p1 * u_phase[k][j][i].x + p2 * U;
                            u_phase[k][j][i].y = p1 * u_phase[k][j][i].y + p2 * V;
                            u_phase[k][j][i].z = p1 * u_phase[k][j][i].z + p2 * W;

                            // cumulate avgP
                            p_phase[k][j][i] = p1 * p_phase[k][j][i] + p2 * P;

                            // cumulate pAvgUU
                            uu_phase[k][j][i].xx = p1 * uu_phase[k][j][i].xx + p2 * (U-u_phase[k][j][i].x) * (U-u_phase[k][j][i].x);
                            uu_phase[k][j][i].yy = p1 * uu_phase[k][j][i].yy + p2 * (V-u_phase[k][j][i].y) * (V-u_phase[k][j][i].y);
                            uu_phase[k][j][i].zz = p1 * uu_phase[k][j][i].zz + p2 * (W-u_phase[k][j][i].z) * (W-u_phase[k][j][i].z);

                            uu_phase[k][j][i].xy = p1 * uu_phase[k][j][i].xy + p2 * (U-u_phase[k][j][i].x) * (V-u_phase[k][j][i].y);
                            uu_phase[k][j][i].xz = p1 * uu_phase[k][j][i].xz + p2 * (U-u_phase[k][j][i].x) * (W-u_phase[k][j][i].z);
                            uu_phase[k][j][i].yz = p1 * uu_phase[k][j][i].yz + p2 * (V-u_phase[k][j][i].y) * (W-u_phase[k][j][i].z);

                            if(flags->isLesActive)
                            {
                                // cumulate pAvgNut and pAvgCs
                                nut_phase[k][j][i] = p1 * nut_phase[k][j][i] + p2 * nut[k][j][i];
                                cs_phase[k][j][i]  = p1 * cs_phase[k][j][i]  + p2 * cs[k][j][i];
                            }

                            if(io->phaseAveraging > 1)
                            {
                                // cumulate pAvgOmega
                                w_phase[k][j][i].x = p1 * w_phase[k][j][i].x + p2 * omega_x;
                                w_phase[k][j][i].y = p1 * w_phase[k][j][i].y + p2 * omega_y;
                                w_phase[k][j][i].z = p1 * w_phase[k][j][i].z + p2 * omega_z;

                                if(io->phaseAveraging > 2)
                                {
                                    // cumulate pAvgOmegaOmega
                                    ww_phase[k][j][i].xx = p1 * ww_phase[k][j][i].xx + p2 * (omega_x-w_phase[k][j][i].x) * (omega_x-w_phase[k][j][i].x);
                                    ww_phase[k][j][i].yy = p1 * ww_phase[k][j][i].yy + p2 * (omega_y-w_phase[k][j][i].y) * (omega_y-w_phase[k][j][i].y);
                                    ww_phase[k][j][i].zz = p1 * ww_phase[k][j][i].zz + p2 * (omega_z-w_phase[k][j][i].z) * (omega_z-w_phase[k][j][i].z);

                                    ww_phase[k][j][i].xy = p1 * ww_phase[k][j][i].xy + p2 * (omega_x-w_phase[k][j][i].x) * (omega_y-w_phase[k][j][i].y);
                                    ww_phase[k][j][i].xz = p1 * ww_phase[k][j][i].xz + p2 * (omega_x-w_phase[k][j][i].x) * (omega_z-w_phase[k][j][i].z);
                                    ww_phase[k][j][i].yz = p1 * ww_phase[k][j][i].yz + p2 * (omega_y-w_phase[k][j][i].y) * (omega_z-w_phase[k][j][i].z);

                                    // cumulate pAvgP2
                                    p2_phase[k][j][i] = p1 * p2_phase[k][j][i] + p2 * P * P;

                                    // cumulate pAvgUdotGradP
                                    udgp_phase[k][j][i] = p1 * udgp_phase[k][j][i] + p2 * (U * dp_dx + V * dp_dy + W * dp_dz);

                                    // cumulate pAvgMagGradU
                                    maggradu_phase[k][j][i]
                                    =
                                    p1 * maggradu_phase[k][j][i] +
                                    p2 * sqrt
                                    (
                                        2.0*
                                        (
                                            pow(du_dx, 2.) + pow(du_dy, 2.) + pow(du_dz, 2.) +
                                            pow(dv_dx, 2.) + pow(dv_dy, 2.) + pow(dv_dz, 2.) +
                                            pow(dw_dx, 2.) + pow(dw_dy, 2.) + pow(dw_dz, 2.)
                                        )
                                    );

                                    // cumulate pAvgMagUU
                                    maguu_phase[k][j][i].x = p1 * maguu_phase[k][j][i].x + p2 * (U * U + V * V + W * W) * U;
                                    maguu_phase[k][j][i].y = p1 * maguu_phase[k][j][i].y + p2 * (U * U + V * V + W * W) * V;
                                    maguu_phase[k][j][i].z = p1 * maguu_phase[k][j][i].z + p2 * (U * U + V * V + W * W) * W;
                                }
                            }
                        }
                    }
                }
            }

            // restore solution arrays
            DMDAVecRestoreArray(fda, ueqn->lUcat,  &ucat);
            DMDAVecRestoreArray(da,  mesh->lAj,    &aj);
            DMDAVecRestoreArray(da,  mesh->lNvert, &nvert);
            DMDAVecRestoreArray(da,  mesh->lmeshTag, &meshTag);
            DMDAVecRestoreArray(fda, mesh->lCsi,   &csi);
            DMDAVecRestoreArray(fda, mesh->lEta,   &eta);
            DMDAVecRestoreArray(fda, mesh->lZet,   &zet);
            DMDAVecRestoreArray(da,  peqn->lP,     &p);

            if(flags->isLesActive)
            {
                DMDAVecRestoreArray(da, les->lNu_t, &nut);
                DMDAVecRestoreArray(da, les->lCs, &cs);
            }

            // restore averaged arrays
            if(accumulateAvg)
            {
                DMDAVecRestoreArray(fda, avg->avgU,  &u_mean);
                DMDAVecRestoreArray(da,  avg->avgP,  &p_mean);
                DMDAVecRestoreArray(sda, avg->avgUU, &uu_mean);

                if(io->averaging > 1)
                {
                    DMDAVecRestoreArray(fda, avg->avgOmega, &w_mean);

                    if(io->averaging > 2)
                    {
                        DMDAVecRestoreArray(da,  avg->avgP2,        &p2_mean);
                        DMDAVecRestoreArray(da,  avg->avgUdotGradP, &udgp_mean);
                        DMDAVecRestoreArray(da,  avg->avgMagGradU,  &maggradu_mean);
                        DMDAVecRestoreArray(fda, avg->avgMagUU,     &maguu_mean);

                        DMDAVecRestoreArray(sda, avg->avgOmegaOmega, &ww_mean);
                    }
                }

                if(flags->isLesActive)
                {
                    DMDAVecRestoreArray(da, avg->avgNut, &nut_mean);
                    DMDAVecRestoreArray(da, avg->avgCs,  &cs_mean);
                }

                // increase snapshot weighting
                io->avgWeight++;
            }

            // restore phase averaged arrays
            if(accumulatePhaseAvg)
            {
                DMDAVecRestoreArray(fda, avg->pAvgU,  &u_phase);
                DMDAVecRestoreArray(da,  avg->pAvgP,  &p_phase);
                DMDAVecRestoreArray(sda, avg->pAvgUU, &uu_phase);

                if(io->phaseAveraging > 1)
                {
                    DMDAVecRestoreArray(fda, avg->pAvgOmega, &w_phase);

                    if(io->phaseAveraging > 2)
                    {
                        DMDAVecRestoreArray(da,  avg->pAvgP2,        &p2_phase);
                        DMDAVecRestoreArray(da,  avg->pAvgUdotGradP, &udgp_phase);
                        DMDAVecRestoreArray(da,  avg->pAvgMagGradU,  &maggradu_phase);
                        DMDAVecRestoreArray(fda, avg->pAvgMagUU,     &maguu_phase);

                        DMDAVecRestoreArray(sda, avg->pAvgOmegaOmega, &ww_phase);
                    }
                }

                if(flags->isLesActive)
                {
                    DMDAVecRestoreArray(da, avg->pAvgNut, &nut_phase);
                    DMDAVecRestoreArray(da, avg->pAvgCs,  &cs_phase);
                }

                // increase snapshot weighting
                io->pAvgWeight++;
            }

            PetscTime(&te);
            PetscPrintf(mesh->MESH_COMM, "Averaged fields in %lf s\n", te-ts);
        }
    }

    //now compute the dispersive stresses once we have the time average
    if(io->averaging)
    {
        // accumulation flags for current time step
        PetscInt    accumulateAvg      = 0;
        PetscReal   epsilon            = 1e-8;
        PetscReal   startTimeAvg         = io->avgStartTime;
        PetscReal   timeIntervalAvg      = io->avgPrd;

        // check if must accumulate averaged fields
        if(mustWrite(clock->time, startTimeAvg, timeIntervalAvg))
        {
            accumulateAvg = 1;
        }
        
        if(accumulateAvg)
        {
            mesh_  *mesh   = acquisition->access->mesh;
            ueqn_  *ueqn   = acquisition->access->ueqn;

            avgFields *avg = acquisition->fields;

            DMDALocalInfo info = mesh->info;
            DM            da = mesh->da, fda = mesh->fda, sda = mesh->sda;

            PetscInt       xs = info.xs, xe = info.xs + info.xm;
            PetscInt       ys = info.ys, ye = info.ys + info.ym;
            PetscInt       zs = info.zs, ze = info.zs + info.zm;
            PetscInt       mx = info.mx, my = info.my, mz = info.mz;

            PetscInt       i, j, k, l;
            PetscInt       lxs, lxe, lys, lye, lzs, lze;

            symmTensor     ***uud_mean;
            Cmpnts         ***umean;
            PetscReal      ***aj, ***nvert;

            // the vertical direction is the j direction in curvilinear coordinates
            PetscInt nLevels = my-2;

            //horizontal plane mean of the time averaged velocity
            std::vector<Cmpnts> lVelocity(nLevels);
            std::vector<Cmpnts> gVelocity(nLevels);
            std::vector<PetscReal> lVolumes(nLevels);
            std::vector<PetscReal> gVolumes(nLevels);

            // indices for internal cells
            lxs = xs; if (lxs==0) lxs++; lxe = xe; if (lxe==mx) lxe--;
            lys = ys; if (lys==0) lys++; lye = ye; if (lye==my) lye--;
            lzs = zs; if (lzs==0) lzs++; lze = ze; if (lze==mz) lze--;

            for(l=0; l<nLevels; l++)
            {
                lVelocity[l] = {0., 0., 0.};
                gVelocity[l] = {0., 0., 0.};
                lVolumes[l] = 0.0;
                gVolumes[l] = 0.0;
            }

            DMDAVecGetArray(fda, avg->avgU,  &umean);
            DMDAVecGetArray(da,  mesh->lAj,  &aj);

            //compute space average of the time averaged fields
            for (k=lzs; k<lze; k++)
            {
                for (j=lys; j<lye; j++)
                {
                    for (i=lxs; i<lxe; i++)
                    {
                        lVelocity[j-1].x  += umean[k][j][i].x / aj[k][j][i];
                        lVelocity[j-1].y  += umean[k][j][i].y / aj[k][j][i];
                        lVelocity[j-1].z  += umean[k][j][i].z / aj[k][j][i];
                        lVolumes[j-1] += 1 / aj[k][j][i];
                    }
                }
            }

            MPI_Allreduce(&lVelocity[0], &gVelocity[0], 3*nLevels, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);
            MPI_Allreduce(&lVolumes[0], &gVolumes[0], nLevels, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);

            for(l=0; l<nLevels; l++)
            {
                if(gVolumes[l] > epsilon)
                {
                    gVelocity[l].x /= gVolumes[l];
                    gVelocity[l].y /= gVolumes[l];
                    gVelocity[l].z /= gVolumes[l];
                }
                else
                {
                    gVelocity[l].x = 0.0;
                    gVelocity[l].y = 0.0;
                    gVelocity[l].z = 0.0;
                }
            }

            DMDAVecRestoreArray(da,  mesh->lAj, &aj);

            DMDAVecGetArray(sda, avg->avgDUU, &uud_mean);
            DMDAVecGetArray(da, mesh->lNvert, &nvert);

            //compute the dispersive stress tensor
            for (k=lzs; k<lze; k++)
            {
                for (j=lys; j<lye; j++)
                {
                    for (i=lxs; i<lxe; i++)
                    {
                        if(isFluidCell(k, j, i, nvert))
                        {
                            // dispersive stress tensor
                            uud_mean[k][j][i].xx = (umean[k][j][i].x - gVelocity[j-1].x) * (umean[k][j][i].x - gVelocity[j-1].x);
                            uud_mean[k][j][i].yy = (umean[k][j][i].y - gVelocity[j-1].y) * (umean[k][j][i].y - gVelocity[j-1].y);
                            uud_mean[k][j][i].zz = (umean[k][j][i].z - gVelocity[j-1].z) * (umean[k][j][i].z - gVelocity[j-1].z);

                            uud_mean[k][j][i].xy = (umean[k][j][i].x - gVelocity[j-1].x) * (umean[k][j][i].y - gVelocity[j-1].y);
                            uud_mean[k][j][i].xz = (umean[k][j][i].x - gVelocity[j-1].x) * (umean[k][j][i].z - gVelocity[j-1].z);
                            uud_mean[k][j][i].yz = (umean[k][j][i].y - gVelocity[j-1].y) * (umean[k][j][i].z - gVelocity[j-1].z);
                        }
                        else
                        {
                            uud_mean[k][j][i].xx = 0.0;
                            uud_mean[k][j][i].yy = 0.0;
                            uud_mean[k][j][i].zz = 0.0;

                            uud_mean[k][j][i].xy = 0.0;
                            uud_mean[k][j][i].xz = 0.0;
                            uud_mean[k][j][i].yz = 0.0;
                        }
                    }
                }
            }

            DMDAVecRestoreArray(sda, avg->avgDUU, &uud_mean);
            DMDAVecRestoreArray(fda, avg->avgU,  &umean);
            DMDAVecRestoreArray(da, mesh->lNvert, &nvert);

        }
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode averageKEBudgets(acquisition_ *acquisition)
{
    io_    *io     = acquisition->access->io;

    if(io->keBudgets)
    {
        keFields *ke   = acquisition->keBudFields;

        if(ke->cartesian)
        {
            averageKEBudgetsCat(acquisition);
        }
        else
        {
            averageKEBudgetsCont(acquisition);
        }

        boxCumulateKEBudgets(acquisition);
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode boxCumulateKEBudgets(acquisition_ *acquisition)
{
    mesh_    *mesh   = acquisition->access->mesh;
    flags_   *flags  = acquisition->access->flags;
    keFields *ke     = acquisition->keBudFields;
    io_      *io     = acquisition->access->io;
    clock_   *clock  = acquisition->access->clock;

    word     boxFolderName         = "./postProcessing/" + mesh->meshName + "/keBoxes";
    word     boxFolderTimeName     = "./postProcessing/" + mesh->meshName + "/keBoxes/" + getStartTimeName(clock);

    PetscMPIInt rank; MPI_Comm_rank(mesh->MESH_COMM, &rank);

    // create/initialize keBoxes directory (at simulation start only)
    if
    (
        clock->it == clock->itStart && !rank
    )
    {
        errno = 0;
        PetscInt dirRes;

        dirRes = mkdir(boxFolderName.c_str(), 0777);
        if(dirRes != 0 && errno != EEXIST)
        {
            char error[512];
            sprintf(error, "could not create %s directory\n", boxFolderName.c_str());
            fatalErrorInFunction("boxCumulateKEBudgets",  error);
        }

        dirRes = mkdir(boxFolderTimeName.c_str(), 0777);
        if(dirRes != 0 && errno != EEXIST)
        {
            char error[512];
            sprintf(error, "could not create %s directory\n", boxFolderTimeName.c_str());
            fatalErrorInFunction("boxCumulateKEBudgets",  error);
        }

        // if directory already exist remove everything inside
        if(errno == EEXIST)
        {
            remove_subdirs(mesh->MESH_COMM, boxFolderTimeName.c_str());
        }
    }

    // ensure folder is there for every processor
    MPI_Barrier(mesh->MESH_COMM);

    if(io->runTimeWrite && clock->time >= ke->avgStartTime)
    {
        DMDALocalInfo info = mesh->info;
        DM            da = mesh->da, fda = mesh->fda, sda = mesh->sda;

        PetscInt       xs = info.xs, xe = info.xs + info.xm;
        PetscInt       ys = info.ys, ye = info.ys + info.ym;
        PetscInt       zs = info.zs, ze = info.zs + info.zm;
        PetscInt       mx = info.mx, my = info.my, mz = info.mz;

        PetscInt       i, j, k, b;
        PetscInt       lxs, lxe, lys, lye, lzs, lze;

        Cmpnts         ***kef, ***kedum, ***kedup,  ***kedpm, ***kedpp, ***vmpmg, ***vpppg;

        PetscReal      ***pinf, ***pf, ***ptheta, ***keeps, ***em, ***error, ***aj, ***pturb, ***psgs;

        // indices for internal cells
        lxs = xs; if (lxs==0) lxs++; lxe = xe; if (lxe==mx) lxe--;
        lys = ys; if (lys==0) lys++; lye = ye; if (lye==my) lye--;
        lzs = zs; if (lzs==0) lzs++; lze = ze; if (lze==mz) lze--;

        DMDAVecGetArray(fda, ke->lDum,    &kedum);
        DMDAVecGetArray(fda, ke->lDup,    &kedup);
        DMDAVecGetArray(fda, ke->lF,      &kef);
        DMDAVecGetArray(da,  ke->Error,   &error);
        DMDAVecGetArray(da,  ke->Eps,     &keeps);
        DMDAVecGetArray(da,  ke->lEm,     &em);
        DMDAVecGetArray(da,  mesh->lAj,   &aj);

        if(ke->cartesian)
        {
            DMDAVecGetArray(fda, ke->lDpm,    &kedpm);
            DMDAVecGetArray(fda, ke->lDpp,    &kedpp);
            DMDAVecGetArray(da,  ke->lPturb,  &pturb);
            DMDAVecGetArray(da,  ke->lPsgs,   &psgs);
        }
        else
        {
            DMDAVecGetArray(fda, ke->lVmPmG,  &vmpmg);
            DMDAVecGetArray(fda, ke->lVpPpG,  &vpppg);
        }

        if(flags->isWindFarmActive)
        {
            DMDAVecGetArray(da, ke->Pf,  &pf);
        }

        if(flags->isAblActive && flags->isTeqnActive)
        {
            DMDAVecGetArray(da, ke->Ptheta, &ptheta);
        }

        if(flags->isAblActive)
        {
            DMDAVecGetArray(da, ke->Pinf,   &pinf);
        }

        for(b=0; b<ke->nBox; b++)
        {
            keBox *box = ke->box[b];

            PetscReal lavgDumK   = 0.0,
                      lavgDupK   = 0.0,
                      lavgDpmK   = 0.0,
                      lavgDppK   = 0.0,
                      lavgDumJ   = 0.0,
                      lavgDupJ   = 0.0,
                      lavgDpmJ   = 0.0,
                      lavgDppJ   = 0.0,
                      lavgDumI   = 0.0,
                      lavgDupI   = 0.0,
                      lavgDpmI   = 0.0,
                      lavgDppI   = 0.0,
                      lavgFK     = 0.0,
                      lavgFJ     = 0.0,
                      lavgFI     = 0.0,
                      lavgEps    = 0.0,
                      lavgPf     = 0.0,
                      lavgPtheta = 0.0,
                      lavgPinf   = 0.0,
                      lavgPturb  = 0.0,
                      lavgPsgs   = 0.0;

            // this processor has cells inside the box
            if(box->thisBoxControlled)
            {
                for (k = lzs; k < lze; k++)
                {
                    for (j = lys; j < lye; j++)
                    {
                        for (i = lxs; i < lxe; i++)
                        {
                            // test if this cell is inside the box
                            if
                            (
                                k > box->minKFace && k <= box->maxKFace &&
                                j > box->minJFace && j <= box->maxJFace &&
                                i > box->minIFace && i <= box->maxIFace
                            )
                            {
                                // kmax box face
                                if(k==box->maxKFace)
                                {
                                    lavgDumK += kedum[k][j][i].z;
                                    lavgDupK += kedup[k][j][i].z;
                                    if(ke->cartesian)
                                    {
                                        lavgDpmK += kedpm[k][j][i].z;
                                        lavgDppK += kedpp[k][j][i].z;
                                    }
                                    else
                                    {
                                        lavgDpmK += vmpmg[k][j][i].z;
                                        lavgDppK += vpppg[k][j][i].z;
                                    }
                                    lavgFK   += kef[k][j][i].z;
                                }

                                // kmin box face
                                if(k-1==box->minKFace)
                                {
                                    lavgDumK -= kedum[k][j][i].z;
                                    lavgDupK -= kedup[k][j][i].z;
                                    if(ke->cartesian)
                                    {
                                        lavgDpmK -= kedpm[k][j][i].z;
                                        lavgDppK -= kedpp[k][j][i].z;
                                    }
                                    else
                                    {
                                        lavgDpmK -= vmpmg[k][j][i].z;
                                        lavgDppK -= vpppg[k][j][i].z;
                                    }
                                    lavgFK -= kef[k][j][i].z;
                                }

                                // jmax box face
                                if(j==box->maxJFace)
                                {
                                    lavgDumJ += kedum[k][j][i].y;
                                    lavgDupJ += kedup[k][j][i].y;
                                    if(ke->cartesian)
                                    {
                                        lavgDpmJ += kedpm[k][j][i].y;
                                        lavgDppJ += kedpp[k][j][i].y;
                                    }
                                    else
                                    {
                                        lavgDpmJ += vmpmg[k][j][i].y;
                                        lavgDppJ += vpppg[k][j][i].y;
                                    }
                                    lavgFJ += kef[k][j][i].y;
                                }

                                // jmin box face
                                if(j-1==box->minJFace)
                                {
                                    lavgDumJ -= kedum[k][j][i].y;
                                    lavgDupJ -= kedup[k][j][i].y;
                                    if(ke->cartesian)
                                    {
                                        lavgDpmJ -= kedpm[k][j][i].y;
                                        lavgDppJ -= kedpp[k][j][i].y;
                                    }
                                    else
                                    {
                                        lavgDpmJ -= vmpmg[k][j][i].y;
                                        lavgDppJ -= vpppg[k][j][i].y;
                                    }
                                    lavgFJ -= kef[k][j][i].y;
                                }

                                // imax box face
                                if(i==box->maxIFace)
                                {
                                    lavgDumI += kedum[k][j][i].x;
                                    lavgDupI += kedup[k][j][i].x;
                                    if(ke->cartesian)
                                    {
                                        lavgDpmI += kedpm[k][j][i].x;
                                        lavgDppI += kedpp[k][j][i].x;
                                    }
                                    else
                                    {
                                        lavgDpmI += vmpmg[k][j][i].x;
                                        lavgDppI += vpppg[k][j][i].x;
                                    }
                                    lavgFI += kef[k][j][i].x;
                                }

                                // imin box face
                                if(i-1==box->minIFace)
                                {
                                    lavgDumI -= kedum[k][j][i].x;
                                    lavgDupI -= kedup[k][j][i].x;
                                    if(ke->cartesian)
                                    {
                                        lavgDpmI -= kedpm[k][j][i].x;
                                        lavgDppI -= kedpp[k][j][i].x;
                                    }
                                    else
                                    {
                                        lavgDpmI -= vmpmg[k][j][i].x;
                                        lavgDppI -= vpppg[k][j][i].x;
                                    }
                                    lavgFI -= kef[k][j][i].x;
                                }

                                // volume terms
                                PetscReal cellVolume = 1.0 / aj[k][j][i];

                                lavgEps    += keeps[k][j][i] * cellVolume;

                                // turbulence production terms
                                if(ke->cartesian)
                                {
                                    lavgPturb  += pturb[k][j][i] * cellVolume;
                                    lavgPsgs   += psgs[k][j][i]  * cellVolume;
                                }

                                if(flags->isWindFarmActive)
                                {
                                    lavgPf     += pf[k][j][i] * cellVolume;
                                }

                                if(flags->isAblActive && flags->isTeqnActive)
                                {
                                    lavgPtheta += ptheta[k][j][i] * cellVolume;
                                }
                                if(flags->isAblActive)
                                {
                                    lavgPinf   += pinf[k][j][i] * cellVolume;
                                }
                            }
                        }
                    }
                }

                MPI_Reduce(&lavgDumK, &(box->avgDumK), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                MPI_Reduce(&lavgDupK, &(box->avgDupK), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                MPI_Reduce(&lavgDpmK, &(box->avgDpmK), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                MPI_Reduce(&lavgDppK, &(box->avgDppK), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                MPI_Reduce(&lavgDumJ, &(box->avgDumJ), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                MPI_Reduce(&lavgDupJ, &(box->avgDupJ), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                MPI_Reduce(&lavgDpmJ, &(box->avgDpmJ), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                MPI_Reduce(&lavgDppJ, &(box->avgDppJ), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                MPI_Reduce(&lavgDumI, &(box->avgDumI), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                MPI_Reduce(&lavgDupI, &(box->avgDupI), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                MPI_Reduce(&lavgDpmI, &(box->avgDpmI), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                MPI_Reduce(&lavgDppI, &(box->avgDppI), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                MPI_Reduce(&lavgFI,  &(box->avgFI),  1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                MPI_Reduce(&lavgFJ,  &(box->avgFJ),  1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                MPI_Reduce(&lavgFK,  &(box->avgFK),  1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                MPI_Reduce(&lavgEps, &(box->avgEps), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);

                MPI_Reduce(&lavgPturb, &(box->avgPturb), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                MPI_Reduce(&lavgPsgs,  &(box->avgPsgs ), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);

                box->avgErr = box->avgDumK + box->avgDupK + box->avgDpmK + box->avgDppK +
                              box->avgDumJ + box->avgDupJ + box->avgDpmJ + box->avgDppJ +
                              box->avgDumI + box->avgDupI + box->avgDpmI + box->avgDppI +
                              box->avgFI + box->avgFJ + box->avgFK + box->avgEps;

                if(flags->isWindFarmActive)
                {
                    MPI_Reduce(&lavgPf, &(box->avgPf), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                    box->avgErr += box->avgPf;
                }

                if(flags->isAblActive && flags->isTeqnActive)
                {
                    MPI_Reduce(&lavgPtheta, &(box->avgPtheta), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                    box->avgErr += box->avgPtheta;
                }
                if(flags->isAblActive)
                {
                    MPI_Reduce(&lavgPinf, &(box->avgPinf), 1, MPIU_REAL, MPIU_SUM, 0, box->KEBOX_COMM);
                    box->avgErr += box->avgPinf;
                }

                // write down the budgets
                if(rank == box->writerRank)
                {
                    word           fileName = boxFolderTimeName + "/" + *(box->name);
                    FILE           *f = fopen(fileName.c_str(), "w");

                    fprintf(f, "name        %s\n",                 (*box->name).c_str());
                    fprintf(f, "center      (%.4f %.4f %.4f)\n",   box->center.x,box->center.y,box->center.z);
                    fprintf(f, "size        (%.4f %.4f %.4f)\n",   box->sizeX,box->sizeY,box->sizeZ);
                    fprintf(f, "Dum         %.10f\n",              box->avgDumK+box->avgDumJ+box->avgDumI);
                    fprintf(f, "Dup         %.10f\n",              box->avgDupK+box->avgDupJ+box->avgDupI);
                    fprintf(f, "Dpm         %.10f\n",              box->avgDpmK+box->avgDpmJ+box->avgDpmI);
                    fprintf(f, "Dpp         %.10f\n",              box->avgDppK+box->avgDppJ+box->avgDppI);
                    fprintf(f, "Dumx        %.10f\n",              box->avgDumK);
                    fprintf(f, "Dupx        %.10f\n",              box->avgDupK);
                    fprintf(f, "Dpmx        %.10f\n",              box->avgDpmK);
                    fprintf(f, "Dppx        %.10f\n",              box->avgDppK);
                    fprintf(f, "Dumy        %.10f\n",              box->avgDumI);
                    fprintf(f, "Dupy        %.10f\n",              box->avgDupI);
                    fprintf(f, "Dpmy        %.10f\n",              box->avgDpmI);
                    fprintf(f, "Dppy        %.10f\n",              box->avgDppI);
                    fprintf(f, "Dumz        %.10f\n",              box->avgDumJ);
                    fprintf(f, "Dupz        %.10f\n",              box->avgDupJ);
                    fprintf(f, "Dpmz        %.10f\n",              box->avgDpmJ);
                    fprintf(f, "Dppz        %.10f\n",              box->avgDppJ);
                    fprintf(f, "Fx          %.10f\n",              box->avgFK);
                    fprintf(f, "Fy          %.10f\n",              box->avgFI);
                    fprintf(f, "Fz          %.10f\n",              box->avgFJ);
                    fprintf(f, "eps         %.10f\n",              box->avgEps);

                    if(flags->isAblActive && flags->isTeqnActive)
                    {
                        fprintf(f, "Ptheta      %.10f\n",              box->avgPtheta);
                    }

                    if(flags->isAblActive)
                    {
                        fprintf(f, "Pinf        %.10f\n",              box->avgPinf);
                    }

                    if(flags->isWindFarmActive)
                    {
                        fprintf(f, "Pfarm       %.10f\n",              box->avgPf);
                    }

                    fprintf(f, "err         %.10f\n",              box->avgErr);

                    if(ke->cartesian)
                    {
                        fprintf(f, "Pturb       %.10f\n",              box->avgPturb);
                        fprintf(f, "Psgs        %.10f\n",              box->avgPsgs);
                    }

                    fclose(f);
                }
            }
        }

        DMDAVecRestoreArray(fda, ke->lDum,    &kedum);
        DMDAVecRestoreArray(fda, ke->lDup,    &kedup);
        DMDAVecRestoreArray(fda, ke->lF,      &kef);
        DMDAVecRestoreArray(da,  ke->Error,   &error);
        DMDAVecRestoreArray(da,  ke->Eps,     &keeps);
        DMDAVecRestoreArray(da,  ke->lEm,     &em);
        DMDAVecRestoreArray(da,  mesh->lAj,  &aj);

        if(ke->cartesian)
        {
            DMDAVecRestoreArray(fda, ke->lDpm,    &kedpm);
            DMDAVecRestoreArray(fda, ke->lDpp,    &kedpp);
            DMDAVecRestoreArray(da,  ke->lPturb,  &pturb);
            DMDAVecRestoreArray(da,  ke->lPsgs,   &psgs);
        }
        else
        {
            DMDAVecRestoreArray(fda, ke->lVmPmG,  &vmpmg);
            DMDAVecRestoreArray(fda, ke->lVpPpG,  &vpppg);
        }

        if(flags->isWindFarmActive)
        {
            DMDAVecRestoreArray(da, ke->Pf,  &pf);
        }

        if(flags->isAblActive && flags->isTeqnActive)
        {
            DMDAVecRestoreArray(da, ke->Ptheta, &ptheta);
        }

        if(flags->isAblActive)
        {
            DMDAVecRestoreArray(da, ke->Pinf,   &pinf);
        }
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode averageKEBudgetsCat(acquisition_ *acquisition)
{
    io_    *io     = acquisition->access->io;
    clock_ *clock  = acquisition->access->clock;

    if(io->keBudgets)
    {
        keFields *ke   = acquisition->keBudFields;

        // accumulation flags for current time step
        PetscInt    accumulate         = 0;

        PetscReal startTimeAvg         = ke->avgStartTime;
        PetscReal timeIntervalAvg      = ke->avgPrd;

        // check if must accumulate
        if(mustWrite(clock->time, startTimeAvg, timeIntervalAvg))
        {
            accumulate = 1;
        }

        if(accumulate)
        {
            mesh_  *mesh   = acquisition->access->mesh;
            flags_ *flags  = acquisition->access->flags;

            ueqn_  *ueqn   = acquisition->access->ueqn;
            peqn_  *peqn   = acquisition->access->peqn;
            les_   *les    = NULL;
            teqn_  *teqn   = NULL;
            abl_   *abl    = NULL;
            farm_  *farm   = NULL;

            DMDALocalInfo info = mesh->info;
            DM            da = mesh->da, fda = mesh->fda, sda = mesh->sda;

            PetscInt       xs = info.xs, xe = info.xs + info.xm;
            PetscInt       ys = info.ys, ye = info.ys + info.ym;
            PetscInt       zs = info.zs, ze = info.zs + info.zm;
            PetscInt       mx = info.mx, my = info.my, mz = info.mz;

            PetscInt       i, j, k;
            PetscInt       lxs, lxe, lys, lye, lzs, lze;

            PetscReal      ***p,    ***nut,   ***cs, ***nvert, ***meshTag, ***t,
                           ***aj;

            Cmpnts         ***ucat, ***ucont, ***bf,
                           ***csi,  ***eta,   ***zet,
                           ***icsi, ***jeta,  ***kzet,
                           ***cent;

            Cmpnts         ***kef, ***kedum, ***kedup,  ***kedpm, ***kedpp,
                           ***um,  ***vm,    ***upupup, ***umtau, ***sources;

            PetscReal      ***pinf, ***pf, ***ptheta, ***keeps, ***pm, ***em, ***error, ***kedc, ***kefc;
            PetscReal      ***pturb, ***psgs;
            symmTensor     ***upup;

            PetscReal      ts, te;

            PetscReal      nu = acquisition->access->constants->nu;
            PetscReal      gMag, thetaRef; // abl variables

            // averaging weights
            PetscReal       aN, pN;
            PetscReal       m1, m2, p1, p2;

            // local vectors
            Vec             lSourcesCont, lSourcesCat;

            PetscTime(&ts);

            // indices for internal cells
            lxs = xs; if (lxs==0) lxs++; lxe = xe; if (lxe==mx) lxe--;
            lys = ys; if (lys==0) lys++; lye = ye; if (lye==my) lye--;
            lzs = zs; if (lzs==0) lzs++; lze = ze; if (lze==mz) lze--;

            // get solution arrays
            DMDAVecGetArray(fda, mesh->lCent,  &cent);
            DMDAVecGetArray(fda, ueqn->lUcat,  &ucat);
            DMDAVecGetArray(fda, ueqn->lUcont, &ucont);
            DMDAVecGetArray(da,  mesh->lAj,    &aj);
            DMDAVecGetArray(da,  mesh->lNvert, &nvert);
            DMDAVecGetArray(da,  mesh->lmeshTag, &meshTag);
            DMDAVecGetArray(fda, mesh->lCsi,   &csi);
            DMDAVecGetArray(fda, mesh->lEta,   &eta);
            DMDAVecGetArray(fda, mesh->lZet,   &zet);
            DMDAVecGetArray(fda, mesh->lICsi,  &icsi);
            DMDAVecGetArray(fda, mesh->lJEta,  &jeta);
            DMDAVecGetArray(fda, mesh->lKZet,  &kzet);
            DMDAVecGetArray(da,  peqn->lP,     &p);

            if(flags->isLesActive)
            {
                les = acquisition->access->les;

                DMDAVecGetArray(da, les->lNu_t, &nut);
                DMDAVecGetArray(da, les->lCs, &cs);
            }

            if(flags->isWindFarmActive)
            {
                farm = acquisition->access->farm;

                DMDAVecGetArray(da, ke->Pf,  &pf);
                DMDAVecGetArray(fda, farm->lsourceFarmCat,  &bf);
            }

            if(flags->isAblActive && flags->isTeqnActive)
            {
                teqn = acquisition->access->teqn;
                abl  = acquisition->access->abl;

                DMDAVecGetArray(da, ke->Ptheta, &ptheta);
                DMDAVecGetArray(da, teqn->Tmprt, &t);

                gMag     = 9.81;
                thetaRef = abl->tRef;
            }

            if(flags->isAblActive)
            {
                DMDAVecGetArray(da, ke->Pinf,   &pinf);

                // compute sources
                VecDuplicate(mesh->lCent,  &lSourcesCont); VecSet(lSourcesCont,0.);
                VecDuplicate(mesh->lCent,  &lSourcesCat);  VecSet(lSourcesCat,0.);

                if(flags->isXDampingActive || flags->isZDampingActive || flags->isKLeftRayleighDampingActive || flags->isKRightRayleighDampingActive)
                {
                    dampingSourceU(ueqn, lSourcesCont, 1.0);
                }

                sourceU (ueqn, lSourcesCont, 1.0 / clock->dt);

                DMLocalToLocalBegin (fda,  lSourcesCont, INSERT_VALUES, lSourcesCont);
                DMLocalToLocalEnd   (fda,  lSourcesCont, INSERT_VALUES, lSourcesCont);

                contravariantToCartesianGeneric(mesh, lSourcesCont, lSourcesCat);

                DMDAVecGetArray(fda, lSourcesCat, &sources);
            }

            DMDAVecGetArray(da,  ke->Error,   &error);
            DMDAVecGetArray(da,  ke->Eps,     &keeps);
            DMDAVecGetArray(da,  ke->lEm,     &em);
            DMDAVecGetArray(fda, ke->lDum,    &kedum);
            DMDAVecGetArray(fda, ke->lDup,    &kedup);
            DMDAVecGetArray(fda, ke->lDpm,    &kedpm);
            DMDAVecGetArray(fda, ke->lDpp,    &kedpp);

            DMDAVecGetArray(da,  ke->lPm,       &pm);
            DMDAVecGetArray(fda, ke->lF,        &kef);
            DMDAVecGetArray(fda, ke->lVm,       &vm);
            DMDAVecGetArray(fda, ke->lUm,       &um);
            DMDAVecGetArray(sda, ke->lVpVp,     &upup);
            DMDAVecGetArray(fda, ke->lVpVpVp,   &upupup);
            DMDAVecGetArray(fda, ke->lVmTauSGS, &umtau);
            DMDAVecGetArray(da,  ke->lPturb,    &pturb);
            DMDAVecGetArray(da,  ke->lPsgs,     &psgs);

            // compute averaging weights
            aN = (PetscReal)io->keAvgWeight;
            m1 = aN  / (aN + 1.0);
            m2 = 1.0 / (aN + 1.0);

            for (k = lzs; k < lze; k++)
            {
                for (j = lys; j < lye; j++)
                {
                    for (i = lxs; i < lxe; i++)
                    {
                        // pre-set base variables for speed
                        PetscReal U = ucat[k][j][i].x,
                                  V = ucat[k][j][i].y,
                                  W = ucat[k][j][i].z,
                                  P = p[k][j][i];

                        PetscReal dudc, dvdc, dwdc,
                                  dude, dvde, dwde,
                                  dudz, dvdz, dwdz;
                        PetscReal du_dx, du_dy, du_dz,
                                  dv_dx, dv_dy, dv_dz,
                                  dw_dx, dw_dy, dw_dz;

                        PetscReal csi0 = csi[k][j][i].x,
                                  csi1 = csi[k][j][i].y,
                                  csi2 = csi[k][j][i].z;
                        PetscReal eta0 = eta[k][j][i].x,
                                  eta1 = eta[k][j][i].y,
                                  eta2 = eta[k][j][i].z;
                        PetscReal zet0 = zet[k][j][i].x,
                                  zet1 = zet[k][j][i].y,
                                  zet2 = zet[k][j][i].z;
                        PetscReal ajc  = aj[k][j][i];

                        Compute_du_center
                        (
                            mesh,
                            i, j, k, mx, my, mz, ucat, nvert, meshTag, &dudc,
                            &dvdc, &dwdc, &dude, &dvde, &dwde, &dudz, &dvdz, &dwdz
                        );

                        Compute_du_dxyz
                        (
                            mesh,
                            csi0, csi1, csi2, eta0, eta1, eta2, zet0,
                            zet1, zet2, ajc, dudc, dvdc, dwdc, dude, dvde, dwde,
                            dudz, dvdz, dwdz, &du_dx, &dv_dx, &dw_dx, &du_dy,
                            &dv_dy, &dw_dy, &du_dz, &dv_dz, &dw_dz
                        );

                        // velocity and pressure averages
                        um[k][j][i].x = m1 * um[k][j][i].x + m2 * U;
                        um[k][j][i].y = m1 * um[k][j][i].y + m2 * V;
                        um[k][j][i].z = m1 * um[k][j][i].z + m2 * W;
                        pm[k][j][i]   = m1 * pm[k][j][i]   + m2 * P;

                        // fluctuations
                        PetscReal Uprime = U - um[k][j][i].x,
                                  Vprime = V - um[k][j][i].y,
                                  Wprime = W - um[k][j][i].z,
                                  Pprime = P - pm[k][j][i];

                        // Reynolds stresses averages
                        upup[k][j][i].xx = m1 * upup[k][j][i].xx + m2 * Uprime * Uprime;
                        upup[k][j][i].yy = m1 * upup[k][j][i].yy + m2 * Vprime * Vprime;
                        upup[k][j][i].zz = m1 * upup[k][j][i].zz + m2 * Wprime * Wprime;

                        upup[k][j][i].xy = m1 * upup[k][j][i].xy + m2 * Uprime * Vprime;
                        upup[k][j][i].xz = m1 * upup[k][j][i].xz + m2 * Uprime * Wprime;
                        upup[k][j][i].yz = m1 * upup[k][j][i].yz + m2 * Vprime * Wprime;

                        // triple correlation average
                        upupup[k][j][i].x = m1 * upupup[k][j][i].x + m2 * 0.5 * (Uprime*Uprime*Uprime + Vprime*Vprime*Uprime + Wprime*Wprime*Uprime);
                        upupup[k][j][i].y = m1 * upupup[k][j][i].y + m2 * 0.5 * (Uprime*Uprime*Vprime + Vprime*Vprime*Vprime + Wprime*Wprime*Vprime);
                        upupup[k][j][i].z = m1 * upupup[k][j][i].z + m2 * 0.5 * (Uprime*Uprime*Wprime + Vprime*Vprime*Wprime + Wprime*Wprime*Wprime);

                        // Tau_ij
                        PetscReal tau11_SGS, tau12_SGS, tau13_SGS,
                                  tau21_SGS, tau22_SGS, tau23_SGS,
                                  tau31_SGS, tau32_SGS, tau33_SGS;
                        PetscReal nuEff = nu;

                        if(flags->isLesActive) nuEff += nut[k][j][i];

                        tau11_SGS = - nuEff*(2.0*du_dx);
                        tau12_SGS = - nuEff*(du_dy + dv_dx);
                        tau13_SGS = - nuEff*(du_dz + dw_dx);
                        tau21_SGS =   tau12_SGS;
                        tau22_SGS = - nuEff*(2.0*dv_dy);
                        tau23_SGS = - nuEff*(dv_dz + dw_dy);
                        tau31_SGS =   tau13_SGS;
                        tau32_SGS =   tau23_SGS;
                        tau33_SGS = - nuEff*(2.0*dw_dz);

                        // velocity-SGS stresses average
                        umtau[k][j][i].x = m1 * umtau[k][j][i].x + m2 * (U*tau11_SGS + V*tau21_SGS + W*tau31_SGS);
                        umtau[k][j][i].y = m1 * umtau[k][j][i].y + m2 * (U*tau12_SGS + V*tau22_SGS + W*tau32_SGS);
                        umtau[k][j][i].z = m1 * umtau[k][j][i].z + m2 * (U*tau13_SGS + V*tau23_SGS + W*tau33_SGS);

                        // resolved production term
                        PetscReal upupGradij =
                        (
                            Uprime*Uprime*du_dx + Uprime*Vprime*du_dy + Uprime*Wprime*du_dz  +
                            Vprime*Uprime*dv_dx + Vprime*Vprime*dv_dy + Vprime*Wprime*dv_dz +
                            Wprime*Uprime*dw_dx + Wprime*Vprime*dw_dy + Wprime*Wprime*dw_dz
                        );

                        pturb[k][j][i] = m1 * pturb[k][j][i] + m2 * upupGradij;

                        // sgs production term
                        PetscReal TauijGradij =
                        (
                            tau11_SGS*du_dx + tau12_SGS*du_dy + tau13_SGS*du_dz  +
                            tau21_SGS*dv_dx + tau22_SGS*dv_dy + tau23_SGS*dv_dz +
                            tau31_SGS*dw_dx + tau32_SGS*dw_dy + tau33_SGS*dw_dz
                        );

                        psgs[k][j][i] = m1 * psgs[k][j][i] + m2 * TauijGradij;

                        // dissipation average
                        PetscReal TauijSij  = 0.5 *
                        (
                            tau11_SGS*(2.0*du_dx) + tau12_SGS*(du_dy + dv_dx) + tau13_SGS*(du_dz + dw_dx) +
                            tau21_SGS*(du_dy + dv_dx) + tau22_SGS*(2.0*dv_dy) + tau23_SGS*(dv_dz + dw_dy) +
                            tau31_SGS*(du_dz + dw_dx) + tau32_SGS*(dv_dz + dw_dy) + tau33_SGS*(2.0*dw_dz)
                        );

                        // dissipation (on LHS)
                        keeps[k][j][i] = m1 * keeps[k][j][i] - m2 * TauijSij;

                        // mechanical energy
                        em[k][j][i] = computeEm(um[k][j][i], upup[k][j][i], pm[k][j][i]);

                        // kinetic to potential energy conversion average (on LHS)
                        if(flags->isAblActive && flags->isTeqnActive)
                        {
                            ptheta[k][j][i] = m1 * ptheta[k][j][i] - m2 * (gMag / thetaRef * W * (thetaRef - t[k][j][i]));
                        }

                        // wind farm power average (on LHS)
                        if(flags->isWindFarmActive)
                        {
                            pf[k][j][i] = m1 * pf[k][j][i] - m2 * (bf[k][j][i].x*U + bf[k][j][i].y*V + bf[k][j][i].z*W);
                        }

                        // mean background contribution (on LHS)
                        if(flags->isAblActive)
                        {
                            pinf[k][j][i] = m1 * pinf[k][j][i] - m2 * nDot(um[k][j][i], sources[k][j][i]);
                        }
                    }
                }
            }

            DMDAVecRestoreArray(da,  ke->lPm,       &pm);
            DMDAVecRestoreArray(fda, ke->lUm,       &um);
            DMDAVecRestoreArray(sda, ke->lVpVp,     &upup);
            DMDAVecRestoreArray(fda, ke->lVpVpVp,   &upupup);
            DMDAVecRestoreArray(fda, ke->lVmTauSGS, &umtau);
            DMDAVecRestoreArray(da,  ke->lPturb,    &pturb);
            DMDAVecRestoreArray(da,  ke->lPsgs,     &psgs);

            // scatter local to local for subsequent interpolations
            DMLocalToLocalBegin (da,  ke->lPm, INSERT_VALUES, ke->lPm);
            DMLocalToLocalEnd   (da,  ke->lPm, INSERT_VALUES, ke->lPm);
            DMLocalToLocalBegin (fda, ke->lUm, INSERT_VALUES, ke->lUm);
            DMLocalToLocalEnd   (fda, ke->lUm, INSERT_VALUES, ke->lUm);
            DMLocalToLocalBegin (sda, ke->lVpVp, INSERT_VALUES, ke->lVpVp);
            DMLocalToLocalEnd   (sda, ke->lVpVp, INSERT_VALUES, ke->lVpVp);
            DMLocalToLocalBegin (fda, ke->lVpVpVp, INSERT_VALUES, ke->lVpVpVp);
            DMLocalToLocalEnd   (fda, ke->lVpVpVp, INSERT_VALUES, ke->lVpVpVp);
            DMLocalToLocalBegin (fda, ke->lVmTauSGS, INSERT_VALUES, ke->lVmTauSGS);
            DMLocalToLocalEnd   (fda, ke->lVmTauSGS, INSERT_VALUES, ke->lVmTauSGS);
            DMLocalToLocalBegin (da, ke->lPturb, INSERT_VALUES, ke->lPturb);
            DMLocalToLocalEnd   (da, ke->lPturb, INSERT_VALUES, ke->lPturb);
            DMLocalToLocalBegin (da, ke->lPsgs, INSERT_VALUES, ke->lPsgs);
            DMLocalToLocalEnd   (da, ke->lPsgs, INSERT_VALUES, ke->lPsgs);

            DMDAVecGetArray(da,  ke->lPm,       &pm);
            DMDAVecGetArray(fda, ke->lUm,       &um);
            DMDAVecGetArray(sda, ke->lVpVp,     &upup);
            DMDAVecGetArray(fda, ke->lVpVpVp,   &upupup);
            DMDAVecGetArray(fda, ke->lVmTauSGS, &umtau);

            for (k = lzs; k < lze; k++)
            {
                for (j = lys; j < lye; j++)
                {
                    for (i = lxs; i < lxe; i++)
                    {
                        Cmpnts umupupL;
                        umupupL.x = um[k][j][i].x * upup[k][j][i].xx + um[k][j][i].y * upup[k][j][i].xy + um[k][j][i].z * upup[k][j][i].xz;
                        umupupL.y = um[k][j][i].x * upup[k][j][i].xy + um[k][j][i].y * upup[k][j][i].yy + um[k][j][i].z * upup[k][j][i].yz;
                        umupupL.z = um[k][j][i].x * upup[k][j][i].xz + um[k][j][i].y * upup[k][j][i].yz + um[k][j][i].z * upup[k][j][i].zz;

                        // i-faces
                        if(j>0 && k>0 && i < mx-2)
                        {
                            vm[k][j][i].x = m1 * vm[k][j][i].x + m2 * ucont[k][j][i].x;

                            PetscReal Vprime = vm[k][j][i].x - ucont[k][j][i].x,
                                      Pprime = 0.5 * (pm[k][j][i]-p[k][j][i] + pm[k][j][i+1]-p[k][j][i+1]);

                            Cmpnts umupupR;
                            umupupR.x = um[k][j][i+1].x * upup[k][j][i+1].xx + um[k][j][i+1].y * upup[k][j][i+1].xy + um[k][j][i+1].z * upup[k][j][i+1].xz;
                            umupupR.y = um[k][j][i+1].x * upup[k][j][i+1].xy + um[k][j][i+1].y * upup[k][j][i+1].yy + um[k][j][i+1].z * upup[k][j][i+1].yz;
                            umupupR.z = um[k][j][i+1].x * upup[k][j][i+1].xz + um[k][j][i+1].y * upup[k][j][i+1].yz + um[k][j][i+1].z * upup[k][j][i+1].zz;

                            // mean kinetic energy flux
                            kedum[k][j][i].x = vm[k][j][i].x * 0.5 * (computeMKE(um[k][j][i]) + computeMKE(um[k][j][i+1]));

                            // turbulent kinetic enegy flux
                            kedup[k][j][i].x = vm[k][j][i].x * 0.5 * (computeTKE(upup[k][j][i]) + computeTKE(upup[k][j][i+1]));

                            // mean pressure flux
                            kedpm[k][j][i].x = vm[k][j][i].x * 0.5 * (pm[k][j][i] + pm[k][j][i+1]);

                            // fluctuating pressure flux
                            kedpp[k][j][i].x = m1 * kedpp[k][j][i].x + m2 * Vprime * Pprime;

                            Cmpnts flux_i = nSetZero();
                            mSum(flux_i, nScale(0.5, nSum(upupup[k][j][i], upupup[k][j][i+1])));
                            mSum(flux_i, nScale(0.5, nSum(umtau[k][j][i], umtau[k][j][i+1])));
                            mSum(flux_i, nScale(0.5, nSum(umupupL, umupupR)));

                            // turbulent fluxes
                            kef[k][j][i].x   = nDot(icsi[k][j][i], flux_i);
                        }

                        // j-faces
                        if(i>0 && k>0 && j < my-2)
                        {
                            vm[k][j][i].y = m1 * vm[k][j][i].y + m2 * ucont[k][j][i].y;

                            PetscReal Vprime = vm[k][j][i].y - ucont[k][j][i].y,
                                      Pprime = 0.5 * (pm[k][j][i]-p[k][j][i] + pm[k][j+1][i]-p[k][j+1][i]);

                            Cmpnts umupupR;
                            umupupR.x = um[k][j+1][i].x * upup[k][j+1][i].xx + um[k][j+1][i].y * upup[k][j+1][i].xy + um[k][j+1][i].z * upup[k][j+1][i].xz;
                            umupupR.y = um[k][j+1][i].x * upup[k][j+1][i].xy + um[k][j+1][i].y * upup[k][j+1][i].yy + um[k][j+1][i].z * upup[k][j+1][i].yz;
                            umupupR.z = um[k][j+1][i].x * upup[k][j+1][i].xz + um[k][j+1][i].y * upup[k][j+1][i].yz + um[k][j+1][i].z * upup[k][j+1][i].zz;

                            // mean kinetic energy flux
                            kedum[k][j][i].y = vm[k][j][i].y * 0.5 * (computeMKE(um[k][j][i]) + computeMKE(um[k][j+1][i]));

                            // turbulent kinetic energy flux
                            kedup[k][j][i].y = vm[k][j][i].y * 0.5 * (computeTKE(upup[k][j][i]) + computeTKE(upup[k][j+1][i]));

                            // mean pressure flux
                            kedpm[k][j][i].y = vm[k][j][i].y * 0.5 * (pm[k][j][i] + pm[k][j+1][i]);

                            // fluctuating pressure flux
                            kedpp[k][j][i].y = m1 * kedpp[k][j][i].y + m2 * Vprime * Pprime;

                            Cmpnts flux_j = nSetZero();
                            mSum(flux_j, nScale(0.5, nSum(upupup[k][j][i], upupup[k][j+1][i])));
                            mSum(flux_j, nScale(0.5, nSum(umtau[k][j][i], umtau[k][j+1][i])));
                            mSum(flux_j, nScale(0.5, nSum(umupupL, umupupR)));

                            // turbulent fluxes
                            kef[k][j][i].y   = nDot(jeta[k][j][i], flux_j);
                        }

                        // k-faces
                        if(i>0 && j>0 && k < mz-2)
                        {
                            vm[k][j][i].z = m1 * vm[k][j][i].z + m2 * ucont[k][j][i].z;

                            PetscReal Vprime = vm[k][j][i].z - ucont[k][j][i].z,
                                      Pprime = 0.5 * (pm[k][j][i]-p[k][j][i] + pm[k+1][j][i]-p[k+1][j][i]);

                            Cmpnts umupupR;
                            umupupR.x = um[k+1][j][i].x * upup[k+1][j][i].xx + um[k+1][j][i].y * upup[k+1][j][i].xy + um[k+1][j][i].z * upup[k+1][j][i].xz;
                            umupupR.y = um[k+1][j][i].x * upup[k+1][j][i].xy + um[k+1][j][i].y * upup[k+1][j][i].yy + um[k+1][j][i].z * upup[k+1][j][i].yz;
                            umupupR.z = um[k+1][j][i].x * upup[k+1][j][i].xz + um[k+1][j][i].y * upup[k+1][j][i].yz + um[k+1][j][i].z * upup[k+1][j][i].zz;

                            // mean kinetic energy flux
                            kedum[k][j][i].z = vm[k][j][i].z * 0.5 * (computeMKE(um[k][j][i]) + computeMKE(um[k+1][j][i]));

                            // turbulent kinetic energy flux
                            kedup[k][j][i].z = vm[k][j][i].z * 0.5 * (computeTKE(upup[k][j][i]) + computeTKE(upup[k+1][j][i]));

                            // mean pressure flux
                            kedpm[k][j][i].z = vm[k][j][i].z * 0.5 * (pm[k][j][i] + pm[k+1][j][i]);

                            // fluctuating pressure flux
                            kedpp[k][j][i].z = m1 * kedpp[k][j][i].z + m2 * Vprime * Pprime;

                            Cmpnts flux_k = nSetZero();
                            mSum(flux_k, nScale(0.5, nSum(upupup[k][j][i], upupup[k+1][j][i])));
                            mSum(flux_k, nScale(0.5, nSum(umtau[k][j][i], umtau[k+1][j][i])));
                            mSum(flux_k, nScale(0.5, nSum(umupupL, umupupR)));

                            // turbulent fluxes
                            kef[k][j][i].z   = nDot(kzet[k][j][i], flux_k);
                        }
                    }
                }
            }

            DMDAVecRestoreArray(fda, ke->lDum,    &kedum);
            DMDAVecRestoreArray(fda, ke->lDup,    &kedup);
            DMDAVecRestoreArray(fda, ke->lDpm,    &kedpm);
            DMDAVecRestoreArray(fda, ke->lDpp,    &kedpp);
            DMDAVecRestoreArray(fda, ke->lF,      &kef);

            DMLocalToLocalBegin (fda, ke->lDum, INSERT_VALUES, ke->lDum);
            DMLocalToLocalEnd   (fda, ke->lDum, INSERT_VALUES, ke->lDum);
            DMLocalToLocalBegin (fda, ke->lDup, INSERT_VALUES, ke->lDup);
            DMLocalToLocalEnd   (fda, ke->lDup, INSERT_VALUES, ke->lDup);
            DMLocalToLocalBegin (fda, ke->lDpm, INSERT_VALUES, ke->lDpm);
            DMLocalToLocalEnd   (fda, ke->lDpm, INSERT_VALUES, ke->lDpm);
            DMLocalToLocalBegin (fda, ke->lDpp, INSERT_VALUES, ke->lDpp);
            DMLocalToLocalEnd   (fda, ke->lDpp, INSERT_VALUES, ke->lDpp);
            DMLocalToLocalBegin (fda, ke->lF,   INSERT_VALUES, ke->lF);
            DMLocalToLocalEnd   (fda, ke->lF,   INSERT_VALUES, ke->lF);

            DMDAVecGetArray(fda, ke->lDum,    &kedum);
            DMDAVecGetArray(fda, ke->lDup,    &kedup);
            DMDAVecGetArray(fda, ke->lDpm,    &kedpm);
            DMDAVecGetArray(fda, ke->lDpp,    &kedpp);
            DMDAVecGetArray(fda, ke->lF,      &kef);

            // compute cell-cumulated fluxes D and F and error
            DMDAVecGetArray(da,  ke->D,       &kedc);
            DMDAVecGetArray(da,  ke->F,       &kefc);

            PetscReal lmaxErr = 0.0, gmaxErr = 0.0;
            PetscInt  imax, jmax, kmax;

            for (k = lzs; k < lze; k++)
            {
                for (j = lys; j < lye; j++)
                {
                    for (i = lxs; i < lxe; i++)
                    {
                        if(i>1 && j>1 && k>1 && i<mx-2 && j<my-2 && k<mz-2)
                        {
                            PetscReal cellVolume = 1.0 / aj[k][j][i];

                            kedc[k][j][i] =
                            (
                                kedum[k][j][i].x - kedum[k][j][i-1].x +
                                kedum[k][j][i].y - kedum[k][j-1][i].y +
                                kedum[k][j][i].z - kedum[k-1][j][i].z +
                                kedup[k][j][i].x - kedup[k][j][i-1].x +
                                kedup[k][j][i].y - kedup[k][j-1][i].y +
                                kedup[k][j][i].z - kedup[k-1][j][i].z +
                                kedpm[k][j][i].x - kedpm[k][j][i-1].x +
                                kedpm[k][j][i].y - kedpm[k][j-1][i].y +
                                kedpm[k][j][i].z - kedpm[k-1][j][i].z
                            );

                            kefc[k][j][i] =
                            (
                                kef[k][j][i].x   - kef[k][j][i-1].x   +
                                kef[k][j][i].y   - kef[k][j-1][i].y   +
                                kef[k][j][i].z   - kef[k-1][j][i].z   +
                                kedpp[k][j][i].x - kedpp[k][j][i-1].x +
                                kedpp[k][j][i].y - kedpp[k][j-1][i].y +
                                kedpp[k][j][i].z - kedpp[k-1][j][i].z
                            );

                            error[k][j][i] = kedc[k][j][i] + kefc[k][j][i];

                            error[k][j][i] += keeps[k][j][i] * cellVolume;

                            if(flags->isAblActive && flags->isTeqnActive)
                            {
                                error[k][j][i] += ptheta[k][j][i] * cellVolume;
                            }

                            if(flags->isWindFarmActive)
                            {
                                error[k][j][i] += pf[k][j][i] * cellVolume;
                            }

                            if(flags->isAblActive)
                            {
                                error[k][j][i] += pinf[k][j][i] * cellVolume;
                            }

                            if(fabs(error[k][j][i]) > lmaxErr)
                            {
                                lmaxErr = fabs(error[k][j][i]);
                                imax = i; jmax = j; kmax = k;
                            }
                        }
                    }
                }
            }

            if(ke->debug)
            {
                if(flags->isWindFarmActive)
                {
                    PetscPrintf(PETSC_COMM_SELF, " > keDebug: maxErr = %f, D = %f, F = %f, Pf = %f, Eps = %f\n", lmaxErr, kedc[kmax][jmax][imax], kefc[kmax][jmax][imax], pf[kmax][jmax][imax] / aj[kmax][jmax][imax], keeps[kmax][jmax][imax] / aj[kmax][jmax][imax]);
                }
                else
                {
                    PetscPrintf(PETSC_COMM_SELF, " > keDebug: maxErr = %f, D = %f, F = %f, Eps = %f\n", lmaxErr, kedc[kmax][jmax][imax], kefc[kmax][jmax][imax], keeps[kmax][jmax][imax] / aj[kmax][jmax][imax]);
                }
            }

            DMDAVecRestoreArray(da,  ke->D,       &kedc);
            DMDAVecRestoreArray(da,  ke->F,       &kefc);

            MPI_Reduce(&lmaxErr, &gmaxErr, 1, MPIU_REAL, MPIU_MAX, 0, mesh->MESH_COMM);

            // restore solution arrays
            DMDAVecRestoreArray(fda, mesh->lCent,  &cent);
            DMDAVecRestoreArray(fda, ueqn->lUcat,  &ucat);
            DMDAVecRestoreArray(fda, ueqn->lUcont, &ucont);
            DMDAVecRestoreArray(da,  mesh->lAj,    &aj);
            DMDAVecRestoreArray(da,  mesh->lNvert, &nvert);
            DMDAVecRestoreArray(da,  mesh->lmeshTag, &meshTag);
            DMDAVecRestoreArray(fda, mesh->lCsi,   &csi);
            DMDAVecRestoreArray(fda, mesh->lEta,   &eta);
            DMDAVecRestoreArray(fda, mesh->lZet,   &zet);
            DMDAVecRestoreArray(fda, mesh->lICsi,  &icsi);
            DMDAVecRestoreArray(fda, mesh->lJEta,  &jeta);
            DMDAVecRestoreArray(fda, mesh->lKZet,  &kzet);
            DMDAVecRestoreArray(da,  peqn->lP,     &p);

            if(flags->isLesActive)
            {
                les = acquisition->access->les;

                DMDAVecRestoreArray(da, les->lNu_t, &nut);
                DMDAVecRestoreArray(da, les->lCs,   &cs);
            }

            // get working arrays
            if(flags->isWindFarmActive)
            {
                DMDAVecRestoreArray(da, ke->Pf,  &pf);
                DMDAVecRestoreArray(fda, farm->lsourceFarmCat,  &bf);
            }

            if(flags->isAblActive && flags->isTeqnActive)
            {
                DMDAVecRestoreArray(da, ke->Ptheta, &ptheta);
                DMDAVecRestoreArray(da, teqn->Tmprt, &t);
            }

            if(flags->isAblActive)
            {
                DMDAVecRestoreArray(da, ke->Pinf,   &pinf);
                DMDAVecRestoreArray(fda, lSourcesCat, &sources);
                VecDestroy(&lSourcesCont);
                VecDestroy(&lSourcesCat);
            }

            DMDAVecRestoreArray(da,  ke->Error,   &error);
            DMDAVecRestoreArray(da,  ke->Eps,     &keeps);
            DMDAVecRestoreArray(da,  ke->lEm,     &em);
            DMDAVecRestoreArray(fda, ke->lDum,    &kedum);
            DMDAVecRestoreArray(fda, ke->lDup,    &kedup);
            DMDAVecRestoreArray(fda, ke->lDpm,    &kedpm);
            DMDAVecRestoreArray(fda, ke->lDpp,    &kedpp);

            DMDAVecRestoreArray(da,  ke->lPm,       &pm);
            DMDAVecRestoreArray(fda, ke->lF,        &kef);
            DMDAVecRestoreArray(fda, ke->lVm,       &vm);
            DMDAVecRestoreArray(fda, ke->lUm,       &um);
            DMDAVecRestoreArray(sda, ke->lVpVp,     &upup);
            DMDAVecRestoreArray(fda, ke->lVpVpVp,   &upupup);
            DMDAVecRestoreArray(fda, ke->lVmTauSGS, &umtau);

            io->keAvgWeight++;

            PetscTime(&te);
            PetscPrintf(mesh->MESH_COMM, "Averaged KE budgets in %lf s, maxCellError: %.4f\n", te-ts,gmaxErr);
            MPI_Barrier(mesh->MESH_COMM);
        }
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode averageKEBudgetsCont(acquisition_ *acquisition)
{
    // Note: these function evaluates the budjets in curvilinear coordinates

    io_    *io     = acquisition->access->io;
    clock_ *clock  = acquisition->access->clock;

    if(io->keBudgets)
    {
        keFields *ke   = acquisition->keBudFields;

        // accumulation flags for current time step
        PetscInt    accumulate         = 0;

        PetscReal startTimeAvg         = ke->avgStartTime;
        PetscReal timeIntervalAvg      = ke->avgPrd;

        // check if must accumulate
        if(mustWrite(clock->time, startTimeAvg, timeIntervalAvg))
        {
            accumulate = 1;
        }

        if(accumulate)
        {
            mesh_  *mesh   = acquisition->access->mesh;
            flags_ *flags  = acquisition->access->flags;

            ueqn_  *ueqn   = acquisition->access->ueqn;
            peqn_  *peqn   = acquisition->access->peqn;
            les_   *les    = NULL;
            teqn_  *teqn   = NULL;
            abl_   *abl    = NULL;
            farm_  *farm   = NULL;

            avgFields *avg = acquisition->fields;

            DMDALocalInfo info = mesh->info;
            DM            da = mesh->da, fda = mesh->fda, sda = mesh->sda;

            PetscInt       xs = info.xs, xe = info.xs + info.xm;
            PetscInt       ys = info.ys, ye = info.ys + info.ym;
            PetscInt       zs = info.zs, ze = info.zs + info.zm;
            PetscInt       mx = info.mx, my = info.my, mz = info.mz;

            PetscInt       i, j, k;
            PetscInt       lxs, lxe, lys, lye, lzs, lze;

            Cmpnts         ***ucat, ***ucont, ***bf, ***cent;

            Cmpnts         ***csi,  ***eta,  ***zet;
            Cmpnts         ***icsi, ***ieta, ***izet;
            Cmpnts         ***jcsi, ***jeta, ***jzet;
            Cmpnts         ***kcsi, ***keta, ***kzet;
            PetscReal      ***aj,   ***iaj,  ***jaj, ***kaj;

            PetscReal      ***p,    ***nut,   ***cs,     ***nvert, ***meshTag, ***t;
            PetscReal      ***pinf, ***pf,    ***ptheta, ***keeps, ***em, ***error, ***kedc, ***kefc;
            Cmpnts         ***kef,  ***kedum, ***kedup,  ***kedpm, ***kedpp;

            Cmpnts         ***vmvpvp, ***vpvpvp, ***vdm,   ***vmpmg, ***vpppg, ***ddvm,
                           ***vmc,    ***vme,    ***vmz,   ***vm,    ***pm, ***sources;
            symmTensor     ***vpvpc,  ***vpvpe,  ***vpvpz, ***vpvp;

            PetscReal      ts, te;

            PetscReal      nu = acquisition->access->constants->nu;
            PetscReal      gMag, thetaRef; // abl variables

            // averaging weights
            PetscReal       aN, pN;
            PetscReal       m1, m2, p1, p2;

            PetscReal       dudc, dude, dudz, dvdc, dvde, dvdz, dwdc, dwde, dwdz;      // velocity der. w.r.t. curvil. coords
            PetscReal       csi0, csi1, csi2, eta0, eta1, eta2, zet0, zet1, zet2;      // surface area vectors components
            PetscReal       g11, g21, g31;                                             // metric tensor components
            PetscReal       r11, r21, r31,
                            r12, r22, r32,
                            r13, r23, r33;

            // local vectors (contrav. sources and body force)
            Vec             lSourcesCont, lB;

            PetscTime(&ts);

            // indices for internal cells
            lxs = xs; if (lxs==0) lxs++; lxe = xe; if (lxe==mx) lxe--;
            lys = ys; if (lys==0) lys++; lye = ye; if (lye==my) lye--;
            lzs = zs; if (lzs==0) lzs++; lze = ze; if (lze==mz) lze--;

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

            // get solution arrays
            DMDAVecGetArray(fda, mesh->lCent,  &cent);
            DMDAVecGetArray(fda, ueqn->lUcat,  &ucat);
            DMDAVecGetArray(fda, ueqn->lUcont, &ucont);
            DMDAVecGetArray(da,  mesh->lNvert, &nvert);
            DMDAVecGetArray(da,  mesh->lmeshTag, &meshTag);
            DMDAVecGetArray(da,  peqn->lP,     &p);

            if(flags->isLesActive)
            {
                les = acquisition->access->les;

                DMDAVecGetArray(da, les->lNu_t, &nut);
                DMDAVecGetArray(da, les->lCs, &cs);
            }

            if(flags->isWindFarmActive)
            {
                farm = acquisition->access->farm;

                VecDuplicate(mesh->lCent,  &lB); VecSet(lB,0.);
                DMGlobalToLocalBegin (fda,  farm->sourceFarmCont, INSERT_VALUES, lB);
                DMGlobalToLocalEnd   (fda,  farm->sourceFarmCont, INSERT_VALUES, lB);

                DMDAVecGetArray(da, ke->Pf,  &pf);
                DMDAVecGetArray(fda, lB,  &bf);
            }

            if(flags->isAblActive && flags->isTeqnActive)
            {
                teqn = acquisition->access->teqn;
                abl  = acquisition->access->abl;

                DMDAVecGetArray(da, ke->Ptheta, &ptheta);
                DMDAVecGetArray(da, teqn->Tmprt, &t);

                gMag     = 9.81;
                thetaRef = abl->tRef;
            }

            if(flags->isAblActive)
            {
                DMDAVecGetArray(da, ke->Pinf,   &pinf);

                // compute sources
                VecDuplicate(mesh->lCent,  &lSourcesCont); VecSet(lSourcesCont,0.);
                if(flags->isXDampingActive || flags->isZDampingActive || flags->isKLeftRayleighDampingActive || flags->isKRightRayleighDampingActive)
                {
                    dampingSourceU(ueqn, lSourcesCont, 1.0);
                }
                sourceU (ueqn, lSourcesCont, 1.0 / clock->dt);
                DMLocalToLocalBegin (fda,  lSourcesCont, INSERT_VALUES, lSourcesCont);
                DMLocalToLocalEnd   (fda,  lSourcesCont, INSERT_VALUES, lSourcesCont);

                DMDAVecGetArray(fda, lSourcesCont, &sources);
            }

            DMDAVecGetArray(da,  ke->Error,  &error);
            DMDAVecGetArray(da,  ke->Eps,    &keeps);
            DMDAVecGetArray(fda, ke->lF,     &kef);
            DMDAVecGetArray(fda, ke->lDum,   &kedum);
            DMDAVecGetArray(fda, ke->lDup,   &kedup);

            // working vectors in GCC
            DMDAVecGetArray(da,  ke->lEm,     &em);
            DMDAVecGetArray(fda, ke->lVmVpVp, &vmvpvp);
            DMDAVecGetArray(fda, ke->lVpVpVp, &vpvpvp);
            DMDAVecGetArray(fda, ke->lVDm,    &vdm);
            DMDAVecGetArray(fda, ke->lVmPmG,  &vmpmg);
            DMDAVecGetArray(fda, ke->lVpPpG,  &vpppg);
            DMDAVecGetArray(fda, ke->lVmCsi,  &vmc);
            DMDAVecGetArray(fda, ke->lVmEta,  &vme);
            DMDAVecGetArray(fda, ke->lVmZet,  &vmz);
            DMDAVecGetArray(fda, ke->lVm,     &vm);
            DMDAVecGetArray(fda, ke->lPm,     &pm);
            DMDAVecGetArray(sda, ke->lVpVpCsi,&vpvpc);
            DMDAVecGetArray(sda, ke->lVpVpEta,&vpvpe);
            DMDAVecGetArray(sda, ke->lVpVpZet,&vpvpz);
            DMDAVecGetArray(sda, ke->lVpVp,   &vpvp);

            // compute averaging weights
            aN = (PetscReal)io->keAvgWeight;
            m1 = aN  / (aN + 1.0);
            m2 = 1.0 / (aN + 1.0);

            for (k = lzs; k < lze; k++)
            {
                for (j = lys; j < lye; j++)
                {
                    for (i = lxs; i < lxe; i++)
                    {
                        // compute cell centered contravariant flux average
                        vm[k][j][i].x = m1 * vm[k][j][i].x + m2 * 0.5 * (ucont[k][j][i].x + ucont[k][j][i-1].x);
                        vm[k][j][i].y = m1 * vm[k][j][i].y + m2 * 0.5 * (ucont[k][j][i].y + ucont[k][j-1][i].y);
                        vm[k][j][i].z = m1 * vm[k][j][i].z + m2 * 0.5 * (ucont[k][j][i].z + ucont[k-1][j][i].z);

                        // fluctuation fluxes
                        PetscReal UprimeC = 0.5 * (ucont[k][j][i].x + ucont[k][j][i-1].x) - vm[k][j][i].x,
                                  VprimeC = 0.5 * (ucont[k][j][i].y + ucont[k][j-1][i].y) - vm[k][j][i].y,
                                  WprimeC = 0.5 * (ucont[k][j][i].z + ucont[k-1][j][i].z) - vm[k][j][i].z;

                        // cell centered average of Reynolds stress tensor
                        vpvp[k][j][i].xx = m1 * vpvp[k][j][i].xx + m2 * (UprimeC*UprimeC);
                        vpvp[k][j][i].yy = m1 * vpvp[k][j][i].yy + m2 * (VprimeC*VprimeC);
                        vpvp[k][j][i].zz = m1 * vpvp[k][j][i].zz + m2 * (WprimeC*WprimeC);
                        vpvp[k][j][i].xy = m1 * vpvp[k][j][i].xy + m2 * (UprimeC*VprimeC);
                        vpvp[k][j][i].xz = m1 * vpvp[k][j][i].xz + m2 * (UprimeC*WprimeC);
                        vpvp[k][j][i].yz = m1 * vpvp[k][j][i].yz + m2 * (VprimeC*WprimeC);

                        // compute cell centered tilde kinetic energy
                        em[k][j][i] = computeEmTilde(vm[k][j][i], vpvp[k][j][i]);

                        // i-faces
                        if(j>0 && k>0 && i < mx-2)
                        {
                            // pre-set base variables for speed
                            PetscReal U = ucont[k][j][i].x,
                                      V = 0.25 * (ucont[k][j][i+1].y + ucont[k][j][i].y + ucont[k][j-1][i].y + ucont[k][j-1][i+1].y),
                                      W = 0.25 * (ucont[k][j][i+1].z + ucont[k][j][i].z + ucont[k-1][j][i].z + ucont[k-1][j][i+1].z),
                                      P = 0.5  * (p[k][j][i] + p[k][j][i+1]);

                            // average of contravariant fluxes at the i-faces
                            vmc[k][j][i].x = m1 * vmc[k][j][i].x + m2 * U;
                            vmc[k][j][i].y = m1 * vmc[k][j][i].y + m2 * V;
                            vmc[k][j][i].z = m1 * vmc[k][j][i].z + m2 * W;

                            // average of pressure at i-faces
                            pm[k][j][i].x  = m1 * pm[k][j][i].x  + m2 * P;

                            // fluctuation fluxes
                            PetscReal Uprime = U - vmc[k][j][i].x,
                                      Vprime = V - vmc[k][j][i].y,
                                      Wprime = W - vmc[k][j][i].z,
                                      Pprime = P - pm[k][j][i].x;

                            // average of Reynolds stress tensor
                            vpvpc[k][j][i].xx = m1 * vpvpc[k][j][i].xx + m2 * (Uprime*Uprime);
                            vpvpc[k][j][i].yy = m1 * vpvpc[k][j][i].yy + m2 * (Vprime*Vprime);
                            vpvpc[k][j][i].zz = m1 * vpvpc[k][j][i].zz + m2 * (Wprime*Wprime);
                            vpvpc[k][j][i].xy = m1 * vpvpc[k][j][i].xy + m2 * (Uprime*Vprime);
                            vpvpc[k][j][i].xz = m1 * vpvpc[k][j][i].xz + m2 * (Uprime*Wprime);
                            vpvpc[k][j][i].yz = m1 * vpvpc[k][j][i].yz + m2 * (Vprime*Wprime);

                            // advection of reynold stresses
                            vmvpvp[k][j][i].x =
                            (
                                vmc[k][j][i].x * vpvpc[k][j][i].xx +
                                vmc[k][j][i].y * vpvpc[k][j][i].xy +
                                vmc[k][j][i].z * vpvpc[k][j][i].xz
                            );

                            // turbulent fluxes
                            vpvpvp[k][j][i].x = m1 * vpvpvp[k][j][i].x + m2 * 0.5 *
                            (
                                Uprime*Uprime*Uprime +
                                Vprime*Vprime*Uprime +
                                Wprime*Wprime*Uprime
                            );

                            // viscous fluxes
                            PetscReal Dcsicsi, Detacsi, Dzetcsi,
                                      Pxcsi, Pycsi, Pzcsi;
                            PetscReal ajc = iaj[k][j][i];

                            // get face normals
                            csi0 = icsi[k][j][i].x, csi1 = icsi[k][j][i].y, csi2 = icsi[k][j][i].z;
                            eta0 = ieta[k][j][i].x, eta1 = ieta[k][j][i].y, eta2 = ieta[k][j][i].z;
                            zet0 = izet[k][j][i].x, zet1 = izet[k][j][i].y, zet2 = izet[k][j][i].z;

                            // compute cartesian velocity derivatives w.r.t. curvilinear coords
                            Compute_du_i (mesh, i, j, k, mx, my, mz, ucat, nvert, meshTag, &dudc, &dvdc, &dwdc, &dude, &dvde, &dwde, &dudz, &dvdz, &dwdz);

                            g11 = csi0 * csi0 + csi1 * csi1 + csi2 * csi2;
                            g21 = eta0 * csi0 + eta1 * csi1 + eta2 * csi2;
                            g31 = zet0 * csi0 + zet1 * csi1 + zet2 * csi2;

                            r11 = dudc * csi0 + dude * eta0 + dudz * zet0;
                            r21 = dvdc * csi0 + dvde * eta0 + dvdz * zet0;
                            r31 = dwdc * csi0 + dwde * eta0 + dwdz * zet0;

                            r12 = dudc * csi1 + dude * eta1 + dudz * zet1;
                            r22 = dvdc * csi1 + dvde * eta1 + dvdz * zet1;
                            r32 = dwdc * csi1 + dwde * eta1 + dwdz * zet1;

                            r13 = dudc * csi2 + dude * eta2 + dudz * zet2;
                            r23 = dvdc * csi2 + dvde * eta2 + dvdz * zet2;
                            r33 = dwdc * csi2 + dwde * eta2 + dwdz * zet2;

                            PetscReal nuEff = nu; if(flags->isLesActive) nuEff += 0.5 * (nut[k][j][i] + nut[k][j][i+1]);

                            Pxcsi = (g11 * dudc + g21 * dude + g31 * dudz + r11 * csi0 + r21 * csi1 + r31 * csi2) * ajc * (nuEff);
                            Pycsi = (g11 * dvdc + g21 * dvde + g31 * dvdz + r12 * csi0 + r22 * csi1 + r32 * csi2) * ajc * (nuEff);
                            Pzcsi = (g11 * dwdc + g21 * dwde + g31 * dwdz + r13 * csi0 + r23 * csi1 + r33 * csi2) * ajc * (nuEff);

                            Dcsicsi   = csi0 * Pxcsi + csi1 * Pycsi + csi2 * Pzcsi;
                            Detacsi   = eta0 * Pxcsi + eta1 * Pycsi + eta2 * Pzcsi;
                            Dzetcsi   = zet0 * Pxcsi + zet1 * Pycsi + zet2 * Pzcsi;

                            // beware the minus sign
                            vdm[k][j][i].x = m1 * vdm[k][j][i].x - m2 *
                            (
                                U*Dcsicsi +
                                V*Detacsi +
                                W*Dzetcsi
                            );

                            // actual terms of the equations

                            // mean pressure flux
                            vmpmg[k][j][i].x =
                            (
                                vmc[k][j][i].x * pm[k][j][i].x * g11 +
                                vmc[k][j][i].y * pm[k][j][i].x * g21 +
                                vmc[k][j][i].z * pm[k][j][i].x * g31
                            );

                            // fluctuating pressure flux
                            vpppg[k][j][i].x = m1 * vpppg[k][j][i].x + m2 *
                            (
                                Uprime * Pprime * g11 +
                                Vprime * Pprime * g21 +
                                Wprime * Pprime * g31
                            );

                            // mean kinetic energy flux
                            kedum[k][j][i].x = vmc[k][j][i].x * computeMKE(vmc[k][j][i]);

                            // turbulent kinetic energy flux
                            kedup[k][j][i].x = vmc[k][j][i].x * computeTKE(vpvpc[k][j][i]);

                            // turbulent fluxes
                            kef[k][j][i].x   = (vmvpvp[k][j][i].x + vpvpvp[k][j][i].x + vdm[k][j][i].x);
                        }

                        // j-faces
                        if(i>0 && k>0 && j < my-2)
                        {
                            // pre-set base variables for speed
                            PetscReal U = 0.25 * (ucont[k][j+1][i].x + ucont[k][j][i].x + ucont[k][j][i-1].x + ucont[k][j+1][i-1].x),
                                      V = ucont[k][j][i].y,
                                      W = 0.25 * (ucont[k][j+1][i].z + ucont[k][j][i].z + ucont[k-1][j][i].z + ucont[k-1][j+1][i].z),
                                      P = 0.5  * (p[k][j][i] + p[k][j+1][i]);

                            // average of contravariant fluxes at the j-faces
                            vme[k][j][i].x = m1 * vme[k][j][i].x + m2 * U;
                            vme[k][j][i].y = m1 * vme[k][j][i].y + m2 * V;
                            vme[k][j][i].z = m1 * vme[k][j][i].z + m2 * W;

                            // average of pressure at j-faces
                            pm[k][j][i].y  = m1 * pm[k][j][i].y  + m2 * P;

                            // fluctuation fluxes
                            PetscReal Uprime = U - vme[k][j][i].x,
                                      Vprime = V - vme[k][j][i].y,
                                      Wprime = W - vme[k][j][i].z,
                                      Pprime = P - pm[k][j][i].y;

                            // average of Reynolds stress tensor
                            vpvpe[k][j][i].xx = m1 * vpvpe[k][j][i].xx + m2 * (Uprime*Uprime);
                            vpvpe[k][j][i].yy = m1 * vpvpe[k][j][i].yy + m2 * (Vprime*Vprime);
                            vpvpe[k][j][i].zz = m1 * vpvpe[k][j][i].zz + m2 * (Wprime*Wprime);
                            vpvpe[k][j][i].xy = m1 * vpvpe[k][j][i].xy + m2 * (Uprime*Vprime);
                            vpvpe[k][j][i].xz = m1 * vpvpe[k][j][i].xz + m2 * (Uprime*Wprime);
                            vpvpe[k][j][i].yz = m1 * vpvpe[k][j][i].yz + m2 * (Vprime*Wprime);

                            // advection of reynold stresses
                            vmvpvp[k][j][i].y =
                            (
                                vme[k][j][i].x * vpvpe[k][j][i].xy +
                                vme[k][j][i].y * vpvpe[k][j][i].yy +
                                vme[k][j][i].z * vpvpe[k][j][i].yz
                            );

                            // turbulent fluxes
                            vpvpvp[k][j][i].y = m1 * vpvpvp[k][j][i].y + m2 * 0.5 *
                            (
                                Uprime*Uprime*Vprime +
                                Vprime*Vprime*Vprime +
                                Wprime*Wprime*Vprime
                            );

                            // viscous fluxes
                            PetscReal Dcsieta, Detaeta, Dzeteta,
                                      Pxeta, Pyeta, Pzeta;
                            PetscReal ajc = jaj[k][j][i];

                            // get face normals
                            csi0 = jcsi[k][j][i].x, csi1 = jcsi[k][j][i].y, csi2 = jcsi[k][j][i].z;
                            eta0 = jeta[k][j][i].x, eta1 = jeta[k][j][i].y, eta2 = jeta[k][j][i].z;
                            zet0 = jzet[k][j][i].x, zet1 = jzet[k][j][i].y, zet2 = jzet[k][j][i].z;

                            // compute cartesian velocity derivatives w.r.t. curvilinear coords
                            Compute_du_j (mesh, i, j, k, mx, my, mz, ucat, nvert, meshTag, &dudc, &dvdc, &dwdc, &dude, &dvde, &dwde, &dudz, &dvdz, &dwdz);

                            // compute metric tensor
                            g11 = csi0 * eta0 + csi1 * eta1 + csi2 * eta2;
                            g21 = eta0 * eta0 + eta1 * eta1 + eta2 * eta2;
                            g31 = zet0 * eta0 + zet1 * eta1 + zet2 * eta2;

                            // compute cartesian velocity derivatives w.r.t. cartesian coords
                            r11 = dudc * csi0 + dude * eta0 + dudz * zet0;
                            r21 = dvdc * csi0 + dvde * eta0 + dvdz * zet0;
                            r31 = dwdc * csi0 + dwde * eta0 + dwdz * zet0;

                            r12 = dudc * csi1 + dude * eta1 + dudz * zet1;
                            r22 = dvdc * csi1 + dvde * eta1 + dvdz * zet1;
                            r32 = dwdc * csi1 + dwde * eta1 + dwdz * zet1;

                            r13 = dudc * csi2 + dude * eta2 + dudz * zet2;
                            r23 = dvdc * csi2 + dvde * eta2 + dvdz * zet2;
                            r33 = dwdc * csi2 + dwde * eta2 + dwdz * zet2;

                            PetscReal nuEff = nu; if(flags->isLesActive) nuEff += 0.5 * (nut[k][j][i] + nut[k][j+1][i]);

                            Pxeta = (g11 * dudc + g21 * dude + g31 * dudz + r11 * eta0 + r21 * eta1 + r31 * eta2) * ajc * (nuEff);
                            Pyeta = (g11 * dvdc + g21 * dvde + g31 * dvdz + r12 * eta0 + r22 * eta1 + r32 * eta2) * ajc * (nuEff);
                            Pzeta = (g11 * dwdc + g21 * dwde + g31 * dwdz + r13 * eta0 + r23 * eta1 + r33 * eta2) * ajc * (nuEff);

                            Dcsieta   = csi0 * Pxeta + csi1 * Pyeta + csi2 * Pzeta;
                            Detaeta   = eta0 * Pxeta + eta1 * Pyeta + eta2 * Pzeta;
                            Dzeteta   = zet0 * Pxeta + zet1 * Pyeta + zet2 * Pzeta;

                            // beware the minus sign
                            vdm[k][j][i].y = m1 * vdm[k][j][i].y - m2 *
                            (
                                U*Dcsieta +
                                V*Detaeta +
                                W*Dzeteta
                            );

                            // actual terms of the equation

                            // mean pressure flux
                            vmpmg[k][j][i].y =
                            (
                                vme[k][j][i].x * pm[k][j][i].y * g11 +
                                vme[k][j][i].y * pm[k][j][i].y * g21 +
                                vme[k][j][i].z * pm[k][j][i].y * g31
                            );

                            // fluctuating pressure flux
                            vpppg[k][j][i].y = m1 * vpppg[k][j][i].y + m2 *
                            (
                                Uprime * Pprime * g11 +
                                Vprime * Pprime * g21 +
                                Wprime * Pprime * g31
                            );

                            // mean kinetic energy flux
                            kedum[k][j][i].y = vme[k][j][i].y * computeMKE(vme[k][j][i]);

                            // turbulent kinetic energy flux
                            kedup[k][j][i].y = vme[k][j][i].y * computeTKE(vpvpe[k][j][i]);

                            // turbulent fluxes
                            kef[k][j][i].y   = (vmvpvp[k][j][i].y + vpvpvp[k][j][i].y + vdm[k][j][i].y);
                        }

                        // k-faces
                        if(i>0 && j>0 && k < mz-2)
                        {
                            // pre-set base variables for speed
                            PetscReal U = 0.25 * (ucont[k+1][j][i].x + ucont[k][j][i].x + ucont[k][j][i-1].x + ucont[k+1][j][i-1].x),
                                      V = 0.25 * (ucont[k+1][j][i].y + ucont[k][j][i].y + ucont[k][j-1][i].y + ucont[k+1][j-1][i].y),
                                      W = ucont[k][j][i].z,
                                      P = 0.5  * (p[k][j][i] + p[k+1][j][i]);

                            // average of contravariant fluxes at the i-faces
                            vmz[k][j][i].x = m1 * vmz[k][j][i].x + m2 * U;
                            vmz[k][j][i].y = m1 * vmz[k][j][i].y + m2 * V;
                            vmz[k][j][i].z = m1 * vmz[k][j][i].z + m2 * W;

                            // average of pressure at i-faces
                            pm[k][j][i].z  = m1 * pm[k][j][i].z  + m2 * P;

                            // fluctuation fluxes
                            PetscReal Uprime = U - vmz[k][j][i].x,
                                      Vprime = V - vmz[k][j][i].y,
                                      Wprime = W - vmz[k][j][i].z,
                                      Pprime = P - pm[k][j][i].z;

                            // average of Reynolds stress tensor
                            vpvpz[k][j][i].xx = m1 * vpvpz[k][j][i].xx + m2 * (Uprime*Uprime);
                            vpvpz[k][j][i].yy = m1 * vpvpz[k][j][i].yy + m2 * (Vprime*Vprime);
                            vpvpz[k][j][i].zz = m1 * vpvpz[k][j][i].zz + m2 * (Wprime*Wprime);
                            vpvpz[k][j][i].xy = m1 * vpvpz[k][j][i].xy + m2 * (Uprime*Vprime);
                            vpvpz[k][j][i].xz = m1 * vpvpz[k][j][i].xz + m2 * (Uprime*Wprime);
                            vpvpz[k][j][i].yz = m1 * vpvpz[k][j][i].yz + m2 * (Vprime*Wprime);

                            // advection of reynold stresses
                            vmvpvp[k][j][i].z =
                            (
                                vmz[k][j][i].x * vpvpz[k][j][i].xz +
                                vmz[k][j][i].y * vpvpz[k][j][i].yz +
                                vmz[k][j][i].z * vpvpz[k][j][i].zz
                            );

                            // turbulent fluxes
                            vpvpvp[k][j][i].z = m1 * vpvpvp[k][j][i].z + m2 * 0.5 *
                            (
                                Uprime*Uprime*Wprime +
                                Vprime*Vprime*Wprime +
                                Wprime*Wprime*Wprime
                            );

                            // viscous fluxes
                            PetscReal Dcsizet, Detazet, Dzetzet,
                                      Pxzet, Pyzet, Pzzet;
                            PetscReal ajc = kaj[k][j][i];

                            // get face normals
                            csi0 = kcsi[k][j][i].x, csi1 = kcsi[k][j][i].y, csi2 = kcsi[k][j][i].z;
                            eta0 = keta[k][j][i].x, eta1 = keta[k][j][i].y, eta2 = keta[k][j][i].z;
                            zet0 = kzet[k][j][i].x, zet1 = kzet[k][j][i].y, zet2 = kzet[k][j][i].z;

                            // compute cartesian velocity derivatives w.r.t. curvilinear coords
                            Compute_du_k (mesh, i, j, k, mx, my, mz, ucat, nvert, meshTag, &dudc, &dvdc, &dwdc, &dude, &dvde, &dwde, &dudz, &dvdz, &dwdz);

                            // compute metric tensor
                            g11 = csi0 * zet0 + csi1 * zet1 + csi2 * zet2;
                            g21 = eta0 * zet0 + eta1 * zet1 + eta2 * zet2;
                            g31 = zet0 * zet0 + zet1 * zet1 + zet2 * zet2;

                            // compute cartesian velocity derivatives w.r.t. cartesian coords
                            r11 = dudc * csi0 + dude * eta0 + dudz * zet0;
                            r21 = dvdc * csi0 + dvde * eta0 + dvdz * zet0;
                            r31 = dwdc * csi0 + dwde * eta0 + dwdz * zet0;

                            r12 = dudc * csi1 + dude * eta1 + dudz * zet1;
                            r22 = dvdc * csi1 + dvde * eta1 + dvdz * zet1;
                            r32 = dwdc * csi1 + dwde * eta1 + dwdz * zet1;

                            r13 = dudc * csi2 + dude * eta2 + dudz * zet2;
                            r23 = dvdc * csi2 + dvde * eta2 + dvdz * zet2;
                            r33 = dwdc * csi2 + dwde * eta2 + dwdz * zet2;

                            PetscReal nuEff = nu; if(flags->isLesActive) nuEff += 0.5 * (nut[k][j][i] + nut[k+1][j][i]);

                            Pxzet = (g11 * dudc + g21 * dude + g31 * dudz + r11 * zet0 + r21 * zet1 + r31 * zet2) * ajc * (nuEff);
                            Pyzet = (g11 * dvdc + g21 * dvde + g31 * dvdz + r12 * zet0 + r22 * zet1 + r32 * zet2) * ajc * (nuEff);
                            Pzzet = (g11 * dwdc + g21 * dwde + g31 * dwdz + r13 * zet0 + r23 * zet1 + r33 * zet2) * ajc * (nuEff);

                            Dcsizet   = csi0 * Pxzet + csi1 * Pyzet + csi2 * Pzzet;
                            Detazet   = eta0 * Pxzet + eta1 * Pyzet + eta2 * Pzzet;
                            Dzetzet   = zet0 * Pxzet + zet1 * Pyzet + zet2 * Pzzet;

                            // beware the minus sign
                            vdm[k][j][i].z = m1 * vdm[k][j][i].z - m2 *
                            (
                                U*Dcsizet +
                                V*Detazet +
                                W*Dzetzet
                            );

                            // actual terms of the equation

                            // mean pressure flux
                            vmpmg[k][j][i].z =
                            (
                                vmz[k][j][i].x * pm[k][j][i].z * g11 +
                                vmz[k][j][i].y * pm[k][j][i].z * g21 +
                                vmz[k][j][i].z * pm[k][j][i].z * g31
                            );

                            // fluctuating pressure flux
                            vpppg[k][j][i].z = m1 * vpppg[k][j][i].z + m2 *
                            (
                                Uprime * Pprime * g11 +
                                Vprime * Pprime * g21 +
                                Wprime * Pprime * g31
                            );

                            // mean kinetic energy flux
                            kedum[k][j][i].z = vmz[k][j][i].z * computeMKE(vmz[k][j][i]);

                            // turbulent kinetic energy flux
                            kedup[k][j][i].z = vmz[k][j][i].z * computeTKE(vpvpz[k][j][i]);

                            // turbulent fluxes
                            kef[k][j][i].z   = (vmvpvp[k][j][i].z + vpvpvp[k][j][i].z + vdm[k][j][i].z);
                        }

                        // dissipation at cell centers (on left hand side)

                        // get face normals eat cell centers
                        csi0 = csi[k][j][i].x, csi1 = csi[k][j][i].y, csi2 = csi[k][j][i].z;
                        eta0 = eta[k][j][i].x, eta1 = eta[k][j][i].y, eta2 = eta[k][j][i].z;
                        zet0 = zet[k][j][i].x, zet1 = zet[k][j][i].y, zet2 = zet[k][j][i].z;

                        PetscReal Dcsicsi, Detacsi, Dzetcsi,
                                  Dcsieta, Detaeta, Dzeteta,
                                  Dcsizet, Detazet, Dzetzet,
                                  Pxcsi, Pycsi, Pzcsi,
                                  Pxeta, Pyeta, Pzeta,
                                  Pxzet, Pyzet, Pzzet;

                        Compute_du_center
                        (
                            mesh,
                            i, j, k, mx, my, mz, ucat, nvert, meshTag, &dudc,
                            &dvdc, &dwdc, &dude, &dvde, &dwde, &dudz, &dvdz, &dwdz
                        );

                        symmTensor G;
                        G.xx = csi0 * csi0 + csi1 * csi1 + csi2 * csi2;
                        G.xy = eta0 * csi0 + eta1 * csi1 + eta2 * csi2;
                        G.xz = zet0 * csi0 + zet1 * csi1 + zet2 * csi2;
                        G.yy = eta0 * eta0 + eta1 * eta1 + eta2 * eta2;
                        G.yz = zet0 * eta0 + zet1 * eta1 + zet2 * eta2;
                        G.zz = zet0 * zet0 + zet1 * zet1 + zet2 * zet2;

                        r11 = dudc * csi0 + dude * eta0 + dudz * zet0;
                        r21 = dvdc * csi0 + dvde * eta0 + dvdz * zet0;
                        r31 = dwdc * csi0 + dwde * eta0 + dwdz * zet0;

                        r12 = dudc * csi1 + dude * eta1 + dudz * zet1;
                        r22 = dvdc * csi1 + dvde * eta1 + dvdz * zet1;
                        r32 = dwdc * csi1 + dwde * eta1 + dwdz * zet1;

                        r13 = dudc * csi2 + dude * eta2 + dudz * zet2;
                        r23 = dvdc * csi2 + dvde * eta2 + dvdz * zet2;
                        r33 = dwdc * csi2 + dwde * eta2 + dwdz * zet2;

                        PetscReal nuEff = nu; if(flags->isLesActive) nuEff += nut[k][j][i];
                        PetscReal ajc   = aj[k][j][i];

                        Pxcsi = (G.xx * dudc + G.xy * dude + G.xz * dudz + r11 * csi0 + r21 * csi1 + r31 * csi2) * ajc * (nuEff);
                        Pycsi = (G.xx * dvdc + G.xy * dvde + G.xz * dvdz + r12 * csi0 + r22 * csi1 + r32 * csi2) * ajc * (nuEff);
                        Pzcsi = (G.xx * dwdc + G.xy * dwde + G.xz * dwdz + r13 * csi0 + r23 * csi1 + r33 * csi2) * ajc * (nuEff);

                        Pxeta = (G.xy * dudc + G.yy * dude + G.yz * dudz + r11 * eta0 + r21 * eta1 + r31 * eta2) * ajc * (nuEff);
                        Pyeta = (G.xy * dvdc + G.yy * dvde + G.yz * dvdz + r12 * eta0 + r22 * eta1 + r32 * eta2) * ajc * (nuEff);
                        Pzeta = (G.xy * dwdc + G.yy * dwde + G.yz * dwdz + r13 * eta0 + r23 * eta1 + r33 * eta2) * ajc * (nuEff);

                        Pxzet = (G.xz * dudc + G.yz * dude + G.zz * dudz + r11 * zet0 + r21 * zet1 + r31 * zet2) * ajc * (nuEff);
                        Pyzet = (G.xz * dvdc + G.yz * dvde + G.zz * dvdz + r12 * zet0 + r22 * zet1 + r32 * zet2) * ajc * (nuEff);
                        Pzzet = (G.xz * dwdc + G.yz * dwde + G.zz * dwdz + r13 * zet0 + r23 * zet1 + r33 * zet2) * ajc * (nuEff);

                        Dcsicsi   = csi0 * Pxcsi + csi1 * Pycsi + csi2 * Pzcsi;
                        Detacsi   = eta0 * Pxcsi + eta1 * Pycsi + eta2 * Pzcsi;
                        Dzetcsi   = zet0 * Pxcsi + zet1 * Pycsi + zet2 * Pzcsi;

                        Dcsieta   = csi0 * Pxeta + csi1 * Pyeta + csi2 * Pzeta;
                        Detaeta   = eta0 * Pxeta + eta1 * Pyeta + eta2 * Pzeta;
                        Dzeteta   = zet0 * Pxeta + zet1 * Pyeta + zet2 * Pzeta;

                        Dcsizet   = csi0 * Pxzet + csi1 * Pyzet + csi2 * Pzzet;
                        Detazet   = eta0 * Pxzet + eta1 * Pyzet + eta2 * Pzzet;
                        Dzetzet   = zet0 * Pxzet + zet1 * Pyzet + zet2 * Pzzet;

                        keeps[k][j][i] = m1 * keeps[k][j][i] + m2 * ajc *
                        (
                            Dcsicsi * (ucont[k][j][i].x - ucont[k][j][i-1].x) +
                            Dcsieta * 0.5 * (ucont[k][j+1][i].x - ucont[k][j+1][i-1].x + ucont[k][j-1][i].x - ucont[k][j-1][i-1].x) +
                            Dcsizet * 0.5 * (ucont[k+1][j][i].x - ucont[k+1][j][i-1].x + ucont[k-1][j][i].x - ucont[k-1][j][i-1].x) +
                            Detacsi * 0.5 * (ucont[k][j][i+1].y - ucont[k][j-1][i+1].y + ucont[k][j][i-1].y - ucont[k][j-1][i-1].x) +
                            Detaeta * (ucont[k][j][i].y - ucont[k][j-1][i].y) +
                            Detazet * 0.5 * (ucont[k+1][j][i].y - ucont[k+1][j-1][i].y + ucont[k-1][j][i].y - ucont[k-1][j-1][i].x) +
                            Dzetcsi * 0.5 * (ucont[k][j][i+1].z - ucont[k-1][j][i+1].z + ucont[k][j][i-1].z - ucont[k-1][j][i-1].z) +
                            Dzeteta * 0.5 * (ucont[k][j+1][i].z - ucont[k-1][j+1][i].z + ucont[k][j-1][i].z - ucont[k-1][j-1][i].z) +
                            Dzetzet * (ucont[k][j][i].z - ucont[k-1][j][i].z)
                        );

                        // kinetic to potential energy conversion average
                        if(flags->isAblActive && flags->isTeqnActive)
                        {
                            ptheta[k][j][i] = m1 * ptheta[k][j][i] - m2 *
                            (
                                vm[k][j][i].x * csi[k][j][i].z * (gMag / thetaRef * (thetaRef - t[k][j][i])) +
                                vm[k][j][i].y * eta[k][j][i].z * (gMag / thetaRef * (thetaRef - t[k][j][i])) +
                                vm[k][j][i].z * zet[k][j][i].z * (gMag / thetaRef * (thetaRef - t[k][j][i]))
                            );
                        }

                        // wind farm power average (at the left hand side)
                        if(flags->isWindFarmActive)
                        {
                            pf[k][j][i] = m1 * pf[k][j][i] - m2 *
                            (
                                0.5 * vm[k][j][i].x * (bf[k][j][i].x + bf[k][j][i-1].x) +
                                0.5 * vm[k][j][i].y * (bf[k][j][i].y + bf[k][j-1][i].y) +
                                0.5 * vm[k][j][i].z * (bf[k][j][i].z + bf[k-1][j][i].z)
                            );
                        }

                        // mean background contribution
                        if(flags->isAblActive)
                        {
                            pinf[k][j][i] = m1 * pinf[k][j][i] - m2 *
                            (
                                0.5 * vm[k][j][i].x * (sources[k][j][i].x + sources[k][j][i-1].x) +
                                0.5 * vm[k][j][i].y * (sources[k][j][i].y + sources[k][j-1][i].y) +
                                0.5 * vm[k][j][i].z * (sources[k][j][i].z + sources[k-1][j][i].z)
                            );
                        }
                    }
                }
            }

            DMDAVecRestoreArray(fda, ke->lDum,    &kedum);
            DMDAVecRestoreArray(fda, ke->lDup,    &kedup);
            DMDAVecRestoreArray(fda, ke->lF,      &kef);
            DMDAVecRestoreArray(fda, ke->lVmPmG,  &vmpmg);
            DMDAVecRestoreArray(fda, ke->lVpPpG,  &vpppg);

            // scatter local to local for subsequent interpolations

            DMLocalToLocalBegin (fda, ke->lDum,   INSERT_VALUES,  ke->lDum);
            DMLocalToLocalEnd   (fda, ke->lDum,   INSERT_VALUES,  ke->lDum);
            DMLocalToLocalBegin (fda, ke->lDup,   INSERT_VALUES,  ke->lDup);
            DMLocalToLocalEnd   (fda, ke->lDup,   INSERT_VALUES,  ke->lDup);
            DMLocalToLocalBegin (fda, ke->lF,     INSERT_VALUES,  ke->lF);
            DMLocalToLocalEnd   (fda, ke->lF,     INSERT_VALUES,  ke->lF);
            DMLocalToLocalBegin (fda, ke->lVmPmG, INSERT_VALUES,  ke->lVmPmG);
            DMLocalToLocalEnd   (fda, ke->lVmPmG, INSERT_VALUES,  ke->lVmPmG);
            DMLocalToLocalBegin (fda, ke->lVpPpG, INSERT_VALUES,  ke->lVpPpG);
            DMLocalToLocalEnd   (fda, ke->lVpPpG, INSERT_VALUES,  ke->lVpPpG);


            DMDAVecGetArray(fda, ke->lDum,    &kedum);
            DMDAVecGetArray(fda, ke->lDup,    &kedup);
            DMDAVecGetArray(fda, ke->lF,      &kef);
            DMDAVecGetArray(fda, ke->lVmPmG,  &vmpmg);
            DMDAVecGetArray(fda, ke->lVpPpG,  &vpppg);

            // compute cell-cumulated fluxes D and F and error
            DMDAVecGetArray(da,  ke->D,       &kedc);
            DMDAVecGetArray(da,  ke->F,       &kefc);

            PetscReal lmaxErr = 0.0, gmaxErr = 0.0;
            PetscInt  imax, jmax, kmax;

            for (k = lzs; k < lze; k++)
            {
                for (j = lys; j < lye; j++)
                {
                    for (i = lxs; i < lxe; i++)
                    {
                        // exclude cells belonging to boundary faces
                        if(i>1 && j>1 && k>1 && i<mx-2 && j<my-2 && k<mz-2)
                        {
                            kedc[k][j][i] = aj[k][j][i] *
                            (
                                kedum[k][j][i].x - kedum[k][j][i-1].x +
                                kedum[k][j][i].y - kedum[k][j-1][i].y +
                                kedum[k][j][i].z - kedum[k-1][j][i].z +
                                kedup[k][j][i].x - kedup[k][j][i-1].x +
                                kedup[k][j][i].y - kedup[k][j-1][i].y +
                                kedup[k][j][i].z - kedup[k-1][j][i].z +
                                vmpmg[k][j][i].x - vmpmg[k][j][i-1].x +
                                vmpmg[k][j][i].y - vmpmg[k][j-1][i].y +
                                vmpmg[k][j][i].z - vmpmg[k-1][j][i].z
                            );

                            kefc[k][j][i] = aj[k][j][i] *
                            (
                                kef[k][j][i].x   - kef[k][j][i-1].x   +
                                kef[k][j][i].y   - kef[k][j-1][i].y   +
                                kef[k][j][i].z   - kef[k-1][j][i].z   +
                                vpppg[k][j][i].x - vpppg[k][j][i-1].x +
                                vpppg[k][j][i].y - vpppg[k][j-1][i].y +
                                vpppg[k][j][i].z - vpppg[k-1][j][i].z
                            );

                            error[k][j][i] = kedc[k][j][i] + kefc[k][j][i];

                            error[k][j][i] += keeps[k][j][i];

                            if(flags->isAblActive && flags->isTeqnActive)
                            {
                                error[k][j][i] += ptheta[k][j][i];
                            }

                            if(flags->isWindFarmActive)
                            {
                                error[k][j][i] += pf[k][j][i];
                            }

                            if(flags->isAblActive)
                            {
                                error[k][j][i] += pinf[k][j][i];
                            }

                            if(fabs(error[k][j][i]) > lmaxErr)
                            {
                                lmaxErr = fabs(error[k][j][i]);
                                imax = i; jmax = j; kmax = k;
                            }
                        }
                    }
                }
            }

            if(ke->debug)
            {
                if(flags->isWindFarmActive)
                {
                    PetscPrintf(PETSC_COMM_SELF, " > keDebug: maxErr = %f, D = %f, F = %f, Pf = %f, Eps = %f\n", lmaxErr, kedc[kmax][jmax][imax], kefc[kmax][jmax][imax], pf[kmax][jmax][imax], keeps[kmax][jmax][imax]);
                }
                else
                {
                    PetscPrintf(PETSC_COMM_SELF, " > keDebug: maxErr = %f, D = %f, F = %f, Eps = %f\n", lmaxErr, kedc[kmax][jmax][imax], kefc[kmax][jmax][imax], keeps[kmax][jmax][imax]);
                }
            }

            DMDAVecRestoreArray(da,  ke->D,       &kedc);
            DMDAVecRestoreArray(da,  ke->F,       &kefc);

            MPI_Reduce(&lmaxErr, &gmaxErr, 1, MPIU_REAL, MPIU_MAX, 0, mesh->MESH_COMM);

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

            DMDAVecRestoreArray(da,  mesh->lAj,  &aj);
            DMDAVecRestoreArray(da,  mesh->lIAj, &iaj);
            DMDAVecRestoreArray(da,  mesh->lJAj, &jaj);
            DMDAVecRestoreArray(da,  mesh->lKAj, &kaj);

            // restore solution arrays
            DMDAVecRestoreArray(fda, mesh->lCent,  &cent);
            DMDAVecRestoreArray(fda, ueqn->lUcat,  &ucat);
            DMDAVecRestoreArray(fda, ueqn->lUcont, &ucont);
            DMDAVecRestoreArray(da,  mesh->lNvert, &nvert);
            DMDAVecRestoreArray(da,  mesh->lmeshTag, &meshTag);
            DMDAVecRestoreArray(da,  peqn->lP,     &p);

            if(flags->isLesActive)
            {
                les = acquisition->access->les;

                DMDAVecRestoreArray(da, les->lNu_t, &nut);
                DMDAVecRestoreArray(da, les->lCs,   &cs);
            }

            if(flags->isWindFarmActive)
            {
                DMDAVecRestoreArray(da, ke->Pf,  &pf);
                DMDAVecRestoreArray(fda, lB,  &bf);
                VecDestroy(&lB);
            }

            if(flags->isAblActive && flags->isTeqnActive)
            {
                DMDAVecRestoreArray(da, ke->Ptheta, &ptheta);
                DMDAVecRestoreArray(da, teqn->Tmprt, &t);
            }

            if(flags->isAblActive)
            {
                DMDAVecRestoreArray(da, ke->Pinf,   &pinf);
                VecDestroy(&lSourcesCont);
            }

            DMDAVecRestoreArray(da,  ke->Error,   &error);
            DMDAVecRestoreArray(da,  ke->Eps,     &keeps);
            DMDAVecRestoreArray(fda, ke->lF,      &kef);
            DMDAVecRestoreArray(fda, ke->lDum,    &kedum);
            DMDAVecRestoreArray(fda, ke->lDup,    &kedup);

            DMDAVecRestoreArray(da,  ke->lEm,     &em);
            DMDAVecRestoreArray(fda, ke->lVmVpVp, &vmvpvp);
            DMDAVecRestoreArray(fda, ke->lVpVpVp, &vpvpvp);
            DMDAVecRestoreArray(fda, ke->lVDm,    &vdm);
            DMDAVecRestoreArray(fda, ke->lVmPmG,  &vmpmg);
            DMDAVecRestoreArray(fda, ke->lVpPpG,  &vpppg);
            DMDAVecRestoreArray(fda, ke->lVmCsi,  &vmc);
            DMDAVecRestoreArray(fda, ke->lVmEta,  &vme);
            DMDAVecRestoreArray(fda, ke->lVmZet,  &vmz);
            DMDAVecRestoreArray(fda, ke->lVm,     &vm);
            DMDAVecRestoreArray(fda, ke->lPm,     &pm);
            DMDAVecRestoreArray(sda, ke->lVpVpCsi,&vpvpc);
            DMDAVecRestoreArray(sda, ke->lVpVpEta,&vpvpe);
            DMDAVecRestoreArray(sda, ke->lVpVpZet,&vpvpz);
            DMDAVecRestoreArray(sda, ke->lVpVp,   &vpvp);

            io->keAvgWeight++;

            PetscTime(&te);
            PetscPrintf(mesh->MESH_COMM, "Averaged KE budgets in %lf s, maxCellError: %.4f\n", te-ts,gmaxErr);
            MPI_Barrier(mesh->MESH_COMM);
        }
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode waterLevelInitialize(acquisition_ *acquisition)
{
    flags_        *flags = acquisition->access->flags;
    mesh_         *mesh  = acquisition->access->mesh;
    clock_        *clock = acquisition->access->clock;
    constants_    *cst   = acquisition->access->constants;

    if(acquisition->isWaterLevelActive)
    {
        PetscPrintf(mesh->MESH_COMM, "waterLevel: yes\n\n");

        PetscMalloc(sizeof(multiphase), &(acquisition->dataAeqn));

        // read the write settings
        readSubDictDouble("waveProperties","writeSettings","timeStart",    &(acquisition->dataAeqn->timeStart));
        readSubDictWord  ("waveProperties","writeSettings","intervalType", &(acquisition->dataAeqn->intervalType));
        readSubDictDouble("waveProperties","writeSettings","timeInterval", &(acquisition->dataAeqn->timeInterval));

        // check that the gravitational acceleration is defined along the z direction
        if(cst->gravity.x || cst->gravity.y)
        {
            char error[512];
            sprintf(error, "Gravitational acceleration must be defined along the z direction when -waterLevel is active");
            fatalErrorInFunction("waterLevelInitialize", error);
        }

        // create directories for water level data
        word waterLevelFolder = "./postProcessing/" + mesh->meshName + "/waterLevel";
        word timeLevelFolder  = "./postProcessing/" + mesh->meshName + "/waterLevel/" + getTimeName(clock);
        PetscInt dirRes = mkdir(waterLevelFolder.c_str(), 0777);
        if (dirRes != 0 && errno != EEXIST)
        {
            char error[512];
            sprintf(error, "could not create %s directory", waterLevelFolder.c_str());
            fatalErrorInFunction("waterLevelInitialize", error);
        }
        dirRes = mkdir(timeLevelFolder.c_str(), 0777);
        if (dirRes != 0 && errno != EEXIST)
        {
            char error[512];
            sprintf(error, "could not create %s directory", timeLevelFolder.c_str());
            fatalErrorInFunction("waterLevelInitialize", error);
        }
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode sectionsInitialize(acquisition_ *acquisition)
{
    flags_        *flags = acquisition->access->flags;
    mesh_         *mesh = acquisition->access->mesh;
    DMDALocalInfo info = mesh->info;
    PetscInt           xs = info.xs, xe = info.xs + info.xm;
    PetscInt           ys = info.ys, ye = info.ys + info.ym;
    PetscInt           zs = info.zs, ze = info.zs + info.zm;
    PetscInt           mx = info.mx, my = info.my, mz = info.mz;

    Cmpnts        ***cent;
    PetscReal     ***aj;

    PetscInt           i, j, k;
    PetscInt           lxs, lxe, lys, lye, lzs, lze;
    PetscMPIInt        rank, nprocs;

    lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
    lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
    lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

    MPI_Comm_rank(mesh->MESH_COMM, &rank);
    MPI_Comm_size(mesh->MESH_COMM, &nprocs);

    // max perturbation amplitude
    PetscReal maxPerturb  = 1e-10;

    // processor perturbation for search (changes between processors)
    PetscReal procContrib = maxPerturb * ((PetscReal)rank + 1) / (PetscReal)nprocs;

    // initialize sections to save and create directories
    if(acquisition->isSectionsActive)
    {
        // surface location is specified with the index of the generalized direction
        // normal to the plane. E.g. the surface normal to the k-direction storing the
        // velocity at the k-left face is specified with 1.
        // Files must be located inside "sampling/surfaces/kSections" for k-normal,
        // "sampling/surfaces/jSections" for j-normal, "sampling/surfaces/iSections" for i-normal.

        PetscPrintf(mesh->MESH_COMM, "Reading surfaces in sampling/surfaces/...");

        DMDAVecGetArray(mesh->fda, mesh->lCent, &cent);
        DMDAVecGetArray(mesh->da,  mesh->lAj, &aj);

        PetscInt iskavail = 0, isjavail = 0, isiavail = 0;
        PetscInt nSurfaces = 0;

        word dataLoc, kSecName, jSecName, iSecName, userSecPath, userSecName;

        dataLoc = "sampling/surfaces/";

        kSecName    = dataLoc + "kSections";
        jSecName    = dataLoc + "jSections";
        iSecName    = dataLoc + "iSections";

        userSecPath = dataLoc + "userSections";

        // see which sections are available
        FILE *fp;

        fp = fopen(kSecName.c_str(), "r");
        if(fp!=NULL)
        {
            iskavail = 1;
            fclose(fp);
        }

        fp = fopen(jSecName.c_str(), "r");
        if(fp!=NULL)
        {
            isjavail = 1;
            fclose(fp);
        }

        fp = fopen(iSecName.c_str(), "r");
        if(fp!=NULL)
        {
            isiavail = 1;
            fclose(fp);
        }

        // read k-section input file
        if(iskavail)
        {
            PetscInt atLeastOneVector = 0;
            PetscInt atLeastOneScalar = 0;

            // read number of sections
            PetscInt nkSec;
            readDictInt(kSecName.c_str(), "surfaceNumber" ,&nkSec);

            // allocate memory
            PetscMalloc(sizeof(sections), &(acquisition->kSections));
            PetscMalloc(sizeof(PetscInt) * nkSec,  &(acquisition->kSections->indices));
            PetscMalloc(sizeof(PetscReal) * nkSec,  &(acquisition->kSections->coordinates));

            sections *kSections = acquisition->kSections;

            // store number of sections
            kSections->nSections = nkSec;

            // set available to 1
            kSections->available = iskavail;

            // read acquisition start time and type of interval
            readDictDouble(kSecName.c_str(), "timeStart", &(kSections->timeStart));
            readDictWord(kSecName.c_str(),   "intervalType", &(kSections->intervalType));
            readDictDouble(kSecName.c_str(), "timeInterval", &(kSections->timeInterval));

            // check if intervalType is known
            if(kSections->intervalType != "timeStep" && kSections->intervalType != "adjustableTime")
            {
                char error[512];
                sprintf(error, "unknown interval type %s. Known types are timeStep and adjustableTime\n", kSections->intervalType.c_str());
                fatalErrorInFunction("sectionsInitialize",  error);
            }

            // read section indices
            std::ifstream indata;

            indata.open(kSecName.c_str());

            char buffer[256];

            while(!indata.eof())
            {
                indata >> buffer;

                if
                (
                    strcmp
                    (
                        "coordinates",
                        buffer
                    ) == 0
                )
                {
                    for(PetscInt s=0; s<nkSec; s++)
                    {
                        indata >> buffer;
                        std::sscanf(buffer, "%lf", &(kSections->coordinates[s]));
                    }
                }
            }
            indata.close();

            // find the closest point, then take is k index
            for(PetscInt s=0; s<nkSec; s++)
            {
                Cmpnts surfacePoint;
                       surfacePoint.x = kSections->coordinates[s];
                       surfacePoint.y = (mesh->bounds.ymax + mesh->bounds.ymin) / 2.0;
                       surfacePoint.z = (mesh->bounds.zmax + mesh->bounds.zmin) / 2.0;

                PetscReal  lminDist = 1e30,  gminDist = 1e30;
                cellIds closestIds;
                PetscInt     lclosestK = 0;

                for (k=lzs; k<lze; k++)
                {
                    for (j=lys; j<lye; j++)
                    {
                        for (i=lxs; i<lxe; i++)
                        {
                            Cmpnts distVec = nSub(surfacePoint, cent[k][j][i]);
                            PetscReal distMag = nMag(distVec) + procContrib;

                            if(distMag < lminDist)
                            {
                                lminDist = distMag;
                                closestIds.i = i;
                                closestIds.j = j;
                                closestIds.k = k;
                            }

                        }
                    }
                }

                MPI_Allreduce(&lminDist, &gminDist, 1, MPIU_REAL, MPIU_MIN, mesh->MESH_COMM);

                if(lminDist == gminDist)
                {
                    lclosestK = closestIds.k;

                    // exclude section if coordinate is greater than 5*cellWidth
                    PetscReal cellWidth = 5.0*pow(1.0/aj[closestIds.k][(PetscInt)(std::floor(0.5*(lys+lye)))][(PetscInt)(std::floor(0.5*(lxs+lxe)))], 1.0/3.0);

                    if(gminDist > cellWidth)
                    {
                        lclosestK = -1;
                    }
                }

                MPI_Allreduce(&lclosestK, &(kSections->indices[s]), 1, MPIU_INT, MPI_SUM, mesh->MESH_COMM);
            }

            // make directories for saving
            errno = 0;

            // kSurfaces directory
            word kslicesFolder = "./postProcessing/" + mesh->meshName + "/kSurfaces";
            PetscInt dirRes = mkdir(kslicesFolder.c_str(), 0777);
            if (dirRes != 0 && errno != EEXIST)
            {
                char error[512];
                sprintf(error, "could not create %s directory", kslicesFolder.c_str());
                fatalErrorInFunction("sectionsInitialize", error);
            }
            else
            {
                // each k-slice directory
                for(PetscInt s=0; s<kSections->nSections; s++)
                {
                    // slice is in bounds
                    if(kSections->indices[s] > -1)
                    {
                        char ksliceName[256];
                        sprintf(ksliceName, "%s/%ld", kslicesFolder.c_str(), kSections->indices[s]);

                        errno = 0;
                        PetscInt dirRes = mkdir(ksliceName, 0777);
                        if (dirRes != 0 && errno != EEXIST)
                        {
                            char error[512];
                            sprintf(error, "could not create %s directory\n", ksliceName);
                            fatalErrorInFunction("sectionsInitialize", error);
                        }
                        else
                        {
                            // create U directory in which time snapshots are saved
                            PetscInt dirRes;
                            char ksliceNameU[260];
                            sprintf(ksliceNameU, "%s/U", ksliceName);

                            errno = 0;
                            dirRes = mkdir(ksliceNameU, 0777);
                            if (dirRes != 0 && errno != EEXIST)
                            {
                               char error[512];
                                sprintf(error, "could not create %s directory\n", ksliceNameU);
                                fatalErrorInFunction("sectionsInitialize", error);
                            }
                            else
                            {
                                //remove_subdirs(mesh->MESH_COMM, ksliceNameU);
                                atLeastOneVector++;
                            }

                            char ksliceNameP[260];
                            sprintf(ksliceNameP, "%s/p", ksliceName);

                            errno = 0;
                            dirRes = mkdir(ksliceNameP, 0777);
                            if (dirRes != 0 && errno != EEXIST)
                            {
                               char error[512];
                                sprintf(error, "could not create %s directory\n", ksliceNameP);
                                fatalErrorInFunction("sectionsInitialize", error);
                            }
                            else
                            {
                                //remove_subdirs(mesh->MESH_COMM, ksliceNameP);
                                atLeastOneScalar++;
                            }

                            // create T directory in which time snapshots are saved
                            if(flags->isTeqnActive)
                            {
                                char ksliceNameT[260];
                                sprintf(ksliceNameT, "%s/T", ksliceName);

                                errno = 0;
                                dirRes = mkdir(ksliceNameT, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                   char error[512];
                                    sprintf(error, "could not create %s directory\n", ksliceNameT);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    //remove_subdirs(mesh->MESH_COMM, ksliceNameT);
                                    atLeastOneScalar++;
                                }
                            }

                            // create nut directory in which time snapshots are saved
                            if(flags->isLesActive)
                            {
                                char ksliceNameNut[260];
                                sprintf(ksliceNameNut, "%s/nut", ksliceName);

                                errno = 0;
                                dirRes = mkdir(ksliceNameNut, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                    char error[512];
                                    sprintf(error, "could not create %s directory\n", ksliceNameNut);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    //remove_subdirs(mesh->MESH_COMM, ksliceNameNut);
                                    atLeastOneScalar++;
                                }
                            }

                            // create nv directory in which time snapshots are saved
                            if(flags->isIBMActive)
                            {
                                char ksliceNameNv[260];
                                sprintf(ksliceNameNv, "%s/nv", ksliceName);

                                errno = 0;
                                dirRes = mkdir(ksliceNameNv, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                    char error[512];
                                    sprintf(error, "could not create %s directory\n", ksliceNameNv);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    //remove_subdirs(mesh->MESH_COMM, ksliceNameNut);
                                    atLeastOneScalar++;
                                }
                            }

                            if(flags->isAeqnActive)
                            {
                                char ksliceNameA[512];
                                sprintf(ksliceNameA, "%s/AlphaWater", ksliceName);

                                errno = 0;
                                dirRes = mkdir(ksliceNameA, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                    char error[1024];
                                    sprintf(error, "could not create %s directory\n", ksliceNameA);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    //remove_subdirs(mesh->MESH_COMM, ksliceNameA);
                                    atLeastOneScalar++;
                                }
                            }

                            if(acquisition->isPerturbABLActive)
                            {
                                char ksliceNameUpABL[512];
                                char ksliceNamePpABL[512];
                                char ksliceNameTpABL[512];

                                sprintf(ksliceNameUpABL, "%s/UpABL", ksliceName);
                                sprintf(ksliceNamePpABL, "%s/PpABL", ksliceName);
                                sprintf(ksliceNameTpABL, "%s/TpABL", ksliceName);

                                errno = 0;
                                dirRes = mkdir(ksliceNameUpABL, 0777);

                                if (dirRes != 0 && errno != EEXIST)
                                {
                                    char error[600];
                                    sprintf(error, "could not create %s directory\n", ksliceNameUpABL);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    atLeastOneVector++;
                                }

                                errno = 0;
                                dirRes = mkdir(ksliceNamePpABL, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                    char error[600];
                                    sprintf(error, "could not create %s directory\n", ksliceNamePpABL);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    atLeastOneScalar++;
                                }

                                errno = 0;
                                dirRes = mkdir(ksliceNameTpABL, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                    char error[600];
                                    sprintf(error, "could not create %s directory\n", ksliceNameTpABL);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    atLeastOneScalar++;
                                }
                            }
                        }
                    }
                }
            }

            kSections->vectorSec = NULL;
            kSections->scalarSec = NULL;
        }
        else
        {
            // allocate memory
            PetscMalloc(sizeof(sections), &(acquisition->kSections));

            // set available to 0
            acquisition->kSections->available = 0;
        }

        // read j-section input file
        if(isjavail)
        {
            PetscInt atLeastOneVector = 0;
            PetscInt atLeastOneScalar = 0;

            // read number of sections
            PetscInt njSec;
            readDictInt(jSecName.c_str(), "surfaceNumber" ,&njSec);

            // allocate memory
            PetscMalloc(sizeof(sections), &(acquisition->jSections));
            PetscMalloc(sizeof(PetscInt) * njSec,  &(acquisition->jSections->indices));
            PetscMalloc(sizeof(PetscReal) * njSec,  &(acquisition->jSections->coordinates));

            sections *jSections = acquisition->jSections;

            // store number of sections
            jSections->nSections = njSec;

            // set available to 1
            jSections->available = isjavail;

            // read acquisition start time and type of interval
            readDictDouble(jSecName.c_str(), "timeStart", &(jSections->timeStart));
            readDictWord(jSecName.c_str(),   "intervalType", &(jSections->intervalType));
            readDictDouble(jSecName.c_str(), "timeInterval", &(jSections->timeInterval));

            // check if intervalType is known
            if(jSections->intervalType != "timeStep" && jSections->intervalType != "adjustableTime")
            {
               char error[512];
                sprintf(error, "unknown interval type %s. Known types are timeStep and adjustableTime\n", jSections->intervalType.c_str());
                fatalErrorInFunction("sectionsInitialize",  error);
            }

            // read section indices
            std::ifstream indata;

            indata.open(jSecName.c_str());

            char buffer[256];

            while(!indata.eof())
            {
                indata >> buffer;

                if
                (
                    strcmp
                    (
                        "coordinates",
                        buffer
                    ) == 0
                )
                {
                    for(PetscInt s=0; s<njSec; s++)
                    {
                        indata >> buffer;
                        std::sscanf(buffer, "%lf", &(jSections->coordinates[s]));
                    }
                }
            }
            indata.close();

            // find the closest point, then take is k index
            for(PetscInt s=0; s<njSec; s++)
            {
                Cmpnts surfacePoint;
                       surfacePoint.x = (mesh->bounds.xmax + mesh->bounds.xmin) / 2.0;
                       surfacePoint.y = (mesh->bounds.ymax + mesh->bounds.ymin) / 2.0;
                       surfacePoint.z = jSections->coordinates[s];

                PetscReal  lminDist = 1e30,  gminDist = 1e30;
                cellIds closestIds;
                PetscInt     lclosestJ = 0;

                for (k=lzs; k<lze; k++)
                {
                    for (j=lys; j<lye; j++)
                    {
                        for (i=lxs; i<lxe; i++)
                        {
                            Cmpnts distVec = nSub(surfacePoint, cent[k][j][i]);
                            PetscReal distMag = nMag(distVec) + procContrib;

                            if(distMag < lminDist)
                            {
                                lminDist = distMag;
                                closestIds.i = i;
                                closestIds.j = j;
                                closestIds.k = k;
                            }

                        }
                    }
                }

                MPI_Allreduce(&lminDist, &gminDist, 1, MPIU_REAL, MPIU_MIN, mesh->MESH_COMM);

                if(lminDist == gminDist)
                {
                    lclosestJ = closestIds.j;

                    // exclude section if coordinate is greater than 5*cellWidth
                    PetscReal cellWidth = 5.0*pow(1.0/aj[(PetscInt)(std::floor(0.5*(lzs+lze)))][closestIds.j][(PetscInt)(std::floor(0.5*(lxs+lxe)))], 1.0/3.0);

                    if(gminDist > cellWidth)
                    {
                        lclosestJ = -1;
                    }
                }

                MPI_Allreduce(&lclosestJ, &(jSections->indices[s]), 1, MPIU_INT, MPI_SUM, mesh->MESH_COMM);
            }

            // make directories for saving
            errno = 0;


            // kSurfaces directory
            word jslicesFolder = "./postProcessing/" + mesh->meshName + "/jSurfaces";
            PetscInt dirRes = mkdir(jslicesFolder.c_str(), 0777);
            if (dirRes != 0 && errno != EEXIST)
            {
               char error[512];
                sprintf(error, "could not create %s directory", jslicesFolder.c_str());
                fatalErrorInFunction("sectionsInitialize", error);
            }
            else
            {
                // each k-slice directory
                for(PetscInt s=0; s<jSections->nSections; s++)
                {
                    // slice is in bounds
                    if(jSections->indices[s] > -1)
                    {
                        char jsliceName[256];
                        sprintf(jsliceName, "%s/%ld", jslicesFolder.c_str(), jSections->indices[s]);

                        errno = 0;
                        PetscInt dirRes = mkdir(jsliceName, 0777);
                        if (dirRes != 0 && errno != EEXIST)
                        {
                           char error[512];
                            sprintf(error, "could not create %s directory\n", jsliceName);
                            fatalErrorInFunction("sectionsInitialize", error);
                        }
                        else
                        {
                            // create U directory in which time snapshots are saved
                            PetscInt dirRes;
                            char jsliceNameU[260];
                            sprintf(jsliceNameU, "%s/U", jsliceName);

                            errno = 0;
                            dirRes = mkdir(jsliceNameU, 0777);
                            if (dirRes != 0 && errno != EEXIST)
                            {
                               char error[512];
                                sprintf(error, "could not create %s directory\n", jsliceNameU);
                                fatalErrorInFunction("sectionsInitialize", error);
                            }
                            else
                            {
                                //remove_subdirs(mesh->MESH_COMM, jsliceNameU);
                                atLeastOneVector++;
                            }

                            char jsliceNameP[260];
                            sprintf(jsliceNameP, "%s/p", jsliceName);

                            errno = 0;
                            dirRes = mkdir(jsliceNameP, 0777);
                            if (dirRes != 0 && errno != EEXIST)
                            {
                               char error[512];
                                sprintf(error, "could not create %s directory\n", jsliceNameP);
                                fatalErrorInFunction("sectionsInitialize", error);
                            }
                            else
                            {
                                //remove_subdirs(mesh->MESH_COMM, jsliceNameP);
                                atLeastOneScalar++;
                            }

                            // create T directory in which time snapshots are saved
                            if(flags->isTeqnActive)
                            {
                                char jsliceNameT[260];
                                sprintf(jsliceNameT, "%s/T", jsliceName);

                                errno = 0;
                                dirRes = mkdir(jsliceNameT, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                   char error[512];
                                    sprintf(error, "could not create %s directory\n", jsliceNameT);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    //remove_subdirs(mesh->MESH_COMM, jsliceNameT);
                                    atLeastOneScalar++;
                                }
                            }

                            // create nut directory in which time snapshots are saved
                            if(flags->isLesActive)
                            {
                                char jsliceNameNut[260];
                                sprintf(jsliceNameNut, "%s/nut", jsliceName);

                                errno = 0;
                                dirRes = mkdir(jsliceNameNut, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                   char error[512];
                                    sprintf(error, "could not create %s directory\n", jsliceNameNut);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    //remove_subdirs(mesh->MESH_COMM, jsliceNameNut);
                                    atLeastOneScalar++;
                                }
                            }

                            // create AlphaWater directory in which time snapshots are saved
                            if(flags->isAeqnActive)
                            {
                                char jsliceNameA[512];
                                sprintf(jsliceNameA, "%s/AlphaWater", jsliceName);

                                errno = 0;
                                dirRes = mkdir(jsliceNameA, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                   char error[1024];
                                    sprintf(error, "could not create %s directory\n", jsliceNameA);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    //remove_subdirs(mesh->MESH_COMM, jsliceNameNut);
                                    atLeastOneScalar++;
                                }
                            }

                            // create nv directory in which time snapshots are saved
                            if(flags->isIBMActive)
                            {
                                char jsliceNameNv[260];
                                sprintf(jsliceNameNv, "%s/nv", jsliceName);

                                errno = 0;
                                dirRes = mkdir(jsliceNameNv, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                    char error[512];
                                    sprintf(error, "could not create %s directory\n", jsliceNameNv);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    //remove_subdirs(mesh->MESH_COMM, ksliceNameNut);
                                    atLeastOneScalar++;
                                }
                            }

                            if(acquisition->isPerturbABLActive)
                            {
                                char jsliceNameUpABL[512];
                                char jsliceNamePpABL[512];
                                char jsliceNameTpABL[512];
                                sprintf(jsliceNameUpABL, "%s/UpABL", jsliceName);
                                sprintf(jsliceNamePpABL, "%s/PpABL", jsliceName);
                                sprintf(jsliceNameTpABL, "%s/TpABL", jsliceName);

                                errno = 0;
                                dirRes = mkdir(jsliceNameUpABL, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                    char error[600];
                                    sprintf(error, "could not create %s directory\n", jsliceNameUpABL);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    //remove_subdirs(mesh->MESH_COMM, jsliceNameNut);
                                    atLeastOneVector++;
                                }

                                errno = 0;
                                dirRes = mkdir(jsliceNamePpABL, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                    char error[600];
                                    sprintf(error, "could not create %s directory\n", jsliceNamePpABL);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    //remove_subdirs(mesh->MESH_COMM, jsliceNameNut);
                                    atLeastOneScalar++;
                                }

                                errno = 0;
                                dirRes = mkdir(jsliceNameTpABL, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                    char error[600];
                                    sprintf(error, "could not create %s directory\n", jsliceNameTpABL);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    //remove_subdirs(mesh->MESH_COMM, jsliceNameNut);
                                    atLeastOneScalar++;
                                }
                            }
                        }
                    }
                }
            }

            jSections->vectorSec = NULL;
            jSections->scalarSec = NULL;
        }
        else
        {
            // allocate memory
            PetscMalloc(sizeof(sections), &(acquisition->jSections));

            // set available to 0
            acquisition->jSections->available = 0;
        }

        // read i-section input file
        if(isiavail)
        {
            PetscInt atLeastOneVector = 0;
            PetscInt atLeastOneScalar = 0;

            // read number of sections
            PetscInt niSec;
            readDictInt(iSecName.c_str(), "surfaceNumber" ,&niSec);

            // allocate memory
            PetscMalloc(sizeof(sections), &(acquisition->iSections));
            PetscMalloc(sizeof(PetscInt) * niSec,  &(acquisition->iSections->indices));
            PetscMalloc(sizeof(PetscReal) * niSec,  &(acquisition->iSections->coordinates));

            sections *iSections = acquisition->iSections;

            // store number of sections
            iSections->nSections = niSec;

            // set available to 1
            iSections->available = isiavail;

            // read acquisition start time and type of interval
            readDictDouble(iSecName.c_str(), "timeStart", &(iSections->timeStart));
            readDictWord(iSecName.c_str(),   "intervalType", &(iSections->intervalType));
            readDictDouble(iSecName.c_str(), "timeInterval", &(iSections->timeInterval));

            // check if intervalType is known
            if(iSections->intervalType != "timeStep" && iSections->intervalType != "adjustableTime")
            {
               char error[512];
                sprintf(error, "unknown interval type %s. Known types are timeStep and adjustableTime\n", iSections->intervalType.c_str());
                fatalErrorInFunction("sectionsInitialize",  error);
            }

            // read section indices
            std::ifstream indata;

            indata.open(iSecName.c_str());

            char buffer[256];

            while(!indata.eof())
            {
                indata >> buffer;

                if
                (
                    strcmp
                    (
                        "coordinates",
                        buffer
                    ) == 0
                )
                {
                    for(PetscInt s=0; s<niSec; s++)
                    {
                        indata >> buffer;
                        std::sscanf(buffer, "%lf", &(iSections->coordinates[s]));
                    }
                }
            }
            indata.close();

            // find the closest point, then take is k index
            for(PetscInt s=0; s<niSec; s++)
            {
                Cmpnts surfacePoint;
                       surfacePoint.x = (mesh->bounds.xmax + mesh->bounds.xmin) / 2.0;
                       surfacePoint.y = iSections->coordinates[s];
                       surfacePoint.z = (mesh->bounds.zmax + mesh->bounds.zmin) / 2.0;

                PetscReal  lminDist = 1e30,  gminDist = 1e30;
                cellIds closestIds;
                PetscInt     lclosestI = 0;

                for (k=lzs; k<lze; k++)
                {
                    for (j=lys; j<lye; j++)
                    {
                        for (i=lxs; i<lxe; i++)
                        {
                            Cmpnts distVec = nSub(surfacePoint, cent[k][j][i]);
                            PetscReal distMag = nMag(distVec) + procContrib;

                            if(distMag < lminDist)
                            {
                                lminDist = distMag;
                                closestIds.i = i;
                                closestIds.j = j;
                                closestIds.k = k;
                            }

                        }
                    }
                }

                MPI_Allreduce(&lminDist, &gminDist, 1, MPIU_REAL, MPIU_MIN, mesh->MESH_COMM);

                if(lminDist == gminDist)
                {
                    lclosestI = closestIds.i;

                    // exclude section if coordinate is greater than 5*cellWidth
                    PetscReal cellWidth = 5.0*pow(1.0/aj[(PetscInt)(std::floor(0.5*(lzs+lze)))][(PetscInt)(std::floor(0.5*(lys+lye)))][closestIds.i], 1.0/3.0);

                    if(gminDist > cellWidth)
                    {
                        lclosestI = -1;
                    }
                }

                MPI_Allreduce(&lclosestI, &(iSections->indices[s]), 1, MPIU_INT, MPI_SUM, mesh->MESH_COMM);
            }

            // make directories for saving
            errno = 0;

            // kSurfaces directory
            word islicesFolder = "./postProcessing/" + mesh->meshName + "/iSurfaces";
            PetscInt dirRes = mkdir(islicesFolder.c_str(), 0777);
            if (dirRes != 0 && errno != EEXIST)
            {
               char error[512];
                sprintf(error, "could not create %s directory", islicesFolder.c_str());
                fatalErrorInFunction("sectionsInitialize", error);
            }
            else
            {
                // each k-slice directory
                for(PetscInt s=0; s<iSections->nSections; s++)
                {
                    // slice is in bounds
                    if(iSections->indices[s] > -1)
                    {
                        char isliceName[256];
                        sprintf(isliceName, "%s/%ld", islicesFolder.c_str(), iSections->indices[s]);

                        errno = 0;
                        PetscInt dirRes = mkdir(isliceName, 0777);
                        if (dirRes != 0 && errno != EEXIST)
                        {
                           char error[512];
                            sprintf(error, "could not create %s directory\n", isliceName);
                            fatalErrorInFunction("sectionsInitialize", error);
                        }
                        else
                        {
                            // create U directory in which time snapshots are saved
                            PetscInt dirRes;
                            char isliceNameU[260];
                            sprintf(isliceNameU, "%s/U", isliceName);

                            errno = 0;
                            dirRes = mkdir(isliceNameU, 0777);
                            if (dirRes != 0 && errno != EEXIST)
                            {
                               char error[512];
                                sprintf(error, "could not create %s directory\n", isliceNameU);
                                fatalErrorInFunction("sectionsInitialize", error);
                            }
                            else
                            {
                                //remove_subdirs(mesh->MESH_COMM, isliceNameU);
                                atLeastOneVector++;
                            }

                            char isliceNameP[260];
                            sprintf(isliceNameP, "%s/p", isliceName);

                            errno = 0;
                            dirRes = mkdir(isliceNameP, 0777);
                            if (dirRes != 0 && errno != EEXIST)
                            {
                               char error[512];
                                sprintf(error, "could not create %s directory\n", isliceNameP);
                                fatalErrorInFunction("sectionsInitialize", error);
                            }
                            else
                            {
                                //remove_subdirs(mesh->MESH_COMM, isliceNameP);
                                atLeastOneScalar++;
                            }

                            // create T directory in which time snapshots are saved
                            if(flags->isTeqnActive)
                            {
                                char isliceNameT[260];
                                sprintf(isliceNameT, "%s/T", isliceName);

                                errno = 0;
                                dirRes = mkdir(isliceNameT, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                   char error[512];
                                    sprintf(error, "could not create %s directory\n", isliceNameT);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    //remove_subdirs(mesh->MESH_COMM, isliceNameT);
                                    atLeastOneScalar++;
                                }
                            }

                            // create nut directory in which time snapshots are saved
                            if(flags->isLesActive)
                            {
                                char isliceNameNut[260];
                                sprintf(isliceNameNut, "%s/nut", isliceName);

                                errno = 0;
                                dirRes = mkdir(isliceNameNut, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                   char error[512];
                                    sprintf(error, "could not create %s directory\n", isliceNameNut);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    //remove_subdirs(mesh->MESH_COMM, isliceNameNut);
                                    atLeastOneScalar++;
                                }
                            }

                            // create AlphaWater directory in which time snapshots are saved
                            if(flags->isAeqnActive)
                            {
                                char isliceNameA[512];
                                sprintf(isliceNameA, "%s/AlphaWater", isliceName);

                                errno = 0;
                                dirRes = mkdir(isliceNameA, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                   char error[1024];
                                    sprintf(error, "could not create %s directory\n", isliceNameA);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    //remove_subdirs(mesh->MESH_COMM, isliceNameNut);
                                    atLeastOneScalar++;
                                }
                            }

                            // create nv directory in which time snapshots are saved
                            if(flags->isIBMActive)
                            {
                                char isliceNameNv[260];
                                sprintf(isliceNameNv, "%s/nv", isliceName);

                                errno = 0;
                                dirRes = mkdir(isliceNameNv, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                    char error[512];
                                    sprintf(error, "could not create %s directory\n", isliceNameNv);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    //remove_subdirs(mesh->MESH_COMM, ksliceNameNut);
                                    atLeastOneScalar++;
                                }
                            }

                            if(acquisition->isPerturbABLActive)
                            {
                                char isliceNameUpABL[512];
                                char isliceNamePpABL[512];
                                char isliceNameTpABL[512];
                                sprintf(isliceNameUpABL, "%s/UpABL", isliceName);
                                sprintf(isliceNamePpABL, "%s/PpABL", isliceName);
                                sprintf(isliceNameTpABL, "%s/TpABL", isliceName);

                                errno = 0;
                                dirRes = mkdir(isliceNameUpABL, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                    char error[600];
                                    sprintf(error, "could not create %s directory\n", isliceNameUpABL);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    atLeastOneVector++;
                                }

                                errno = 0;
                                dirRes = mkdir(isliceNamePpABL, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                    char error[600];
                                    sprintf(error, "could not create %s directory\n", isliceNamePpABL);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    atLeastOneScalar++;
                                }

                                errno = 0;
                                dirRes = mkdir(isliceNameTpABL, 0777);
                                if (dirRes != 0 && errno != EEXIST)
                                {
                                    char error[600];
                                    sprintf(error, "could not create %s directory\n", isliceNameTpABL);
                                    fatalErrorInFunction("sectionsInitialize", error);
                                }
                                else
                                {
                                    atLeastOneScalar++;
                                }
                            }
                        }
                    }
                }
            }

            iSections->vectorSec = NULL;
            iSections->scalarSec = NULL;
        }
        else
        {
            // allocate memory
            PetscMalloc(sizeof(sections), &(acquisition->iSections));

            // set available to 0
            acquisition->iSections->available = 0;
        }

        // get list of times from the fieldsPath of the current domain
        std::vector<word> surfaceSeries;
        getFileList(userSecPath.c_str(), surfaceSeries, nSurfaces);

        // read userDefined Sections input file
        if(nSurfaces)
        {
            acquisition->userSections = new udSections;

            // store number of sections
            acquisition->userSections->nSections = nSurfaces;

            acquisition->userSections->available = 1;

            acquisition->userSections->uSection = new uSections*[nSurfaces];

            // userSurface Directory 
            word userslicesFolder = "./postProcessing/" + mesh->meshName + "/userSurfaces";
            PetscInt dirRes = mkdir(userslicesFolder.c_str(), 0777);
            if (dirRes != 0 && errno != EEXIST)
            {
                char error[512];
                sprintf(error, "could not create %s directory", userslicesFolder.c_str());
                fatalErrorInFunction("sectionsInitialize", error);
            }
            else 
            {
                for(PetscInt s=0; s<nSurfaces; s++)
                {

                    PetscInt atLeastOneVector     = 0;
                    PetscInt atLeastOneScalar     = 0;

                    //reverses the number of cells in the two surface directions - test feature needs to be removed
                    PetscInt flipIndexOrder;

                    // allocate memory
                    acquisition->userSections->uSection[s] = new uSections;
                    
                    uSections *uSection = acquisition->userSections->uSection[s];
                    
                    userSecName = userSecPath + "/" + surfaceSeries[s];

                    //set surface name 
                    uSection->sectionName = surfaceSeries[s]; 

                    // read acquisition start time and type of interval
                    readDictDouble(userSecName.c_str(), "timeStart", &(uSection->timeStart));
                    readDictWord(userSecName.c_str(),   "intervalType", &(uSection->intervalType));
                    readDictDouble(userSecName.c_str(), "timeInterval", &(uSection->timeInterval));
                    readDictInt(userSecName.c_str(), "flipIndexOrder", &(flipIndexOrder));

                    // check if intervalType is known
                    if(uSection->intervalType != "timeStep" && uSection->intervalType != "adjustableTime")
                    {
                        char error[512];
                        sprintf(error, "unknown interval type %s. Known types are timeStep and adjustableTime\n", uSection->intervalType.c_str());
                        fatalErrorInFunction("sectionsInitialize",  error);
                    }

                    // read section indices
                    std::ifstream indata;

                    indata.open(userSecName.c_str());

                    char buffer[256];

                    while(!indata.eof())
                    {
                        indata >> buffer;

                        if
                        (
                            strcmp
                            (
                                "meshPoints",
                                buffer
                            ) == 0
                        )
                        {
                            indata >> buffer;
                            std::sscanf(buffer, "%ld", &(uSection->ny));

                            indata >> buffer;
                            std::sscanf(buffer, "%ld", &(uSection->nx));

                            break;
                        }

                    }

                    if(flipIndexOrder == 1)
                    { 
                        PetscInt tempIndex;
                        tempIndex = uSection->ny;
                        uSection->ny = uSection->nx;
                        uSection->nx = tempIndex;
                    }

                    // allocate memory for the co-ordinates of the points in the user defined surface
                    PetscInt nx = uSection->nx, ny = uSection->ny;

                    uSection->coor = (Cmpnts **)malloc( sizeof(Cmpnts *) * (ny) );

                    for(j=0; j<ny; j++)
                    {
                        uSection->coor[j] = (Cmpnts *)malloc( sizeof(Cmpnts) * (nx) );
                    }

                    for(j=0; j<ny; j++)
                    {
                        for(i=0; i<nx; i++)
                        {
                            indata >> buffer;
                            std::sscanf(buffer, "%le", &(uSection->coor[j][i].x));

                            indata >> buffer;
                            std::sscanf(buffer, "%le", &(uSection->coor[j][i].y));

                            indata >> buffer;
                            std::sscanf(buffer, "%le", &(uSection->coor[j][i].z));
                        }
                    }

                    indata.close();

                    //allocate memory 
                    uSection->closestId = (cellIds **)malloc( sizeof(cellIds *) * (ny) );

                    for(j=0; j<ny; j++)
                    {
                        uSection->closestId[j] = (cellIds *)malloc( sizeof(cellIds) * (nx) );
                    }

                    uSection->hasCoor = (PetscInt **)malloc( sizeof(PetscInt *) * (ny) );

                    for(j=0; j<ny; j++)
                    {
                        uSection->hasCoor[j] = (PetscInt *)malloc( sizeof(PetscInt) * (nx) );
                    }

                    cellIds **localId;
                    localId = (cellIds **)malloc( sizeof(cellIds *) * (ny) );

                    for(j=0; j<ny; j++)
                    {
                        localId[j] = (cellIds *)malloc( sizeof(cellIds) * (nx) );
                    }



                    for(j=0; j<ny; j++)
                    {
                        for(i=0; i<nx; i++)
                        {
                        localId[j][i].i = -100;
                        localId[j][i].j = -100;
                        localId[j][i].k = -100;

                        uSection->hasCoor[j][i] = 0;
                        }
                    }


                    for(PetscInt l=0; l<ny; l++)
                    {
                        for(PetscInt m=0; m<nx; m++)
                        {
                            Cmpnts surfacePoint = nSet(uSection->coor[l][m]);

                            PetscReal  lminDist = 1e30,  gminDist = 1e30;
                            cellIds closestIds;

                            for (k=lzs; k<lze; k++)
                            {
                                for (j=lys; j<lye; j++)
                                {
                                    for (i=lxs; i<lxe; i++)
                                    {
                                        Cmpnts distVec = nSub(surfacePoint, cent[k][j][i]);
                                        PetscReal distMag = nMag(distVec) + procContrib;

                                        if(distMag < lminDist)
                                        {
                                            lminDist = distMag;
                                            closestIds.i = i;
                                            closestIds.j = j;
                                            closestIds.k = k;
                                        }

                                    }
                                }
                            }   

                            MPI_Allreduce(&lminDist, &gminDist, 1, MPIU_REAL, MPIU_MIN, mesh->MESH_COMM);

                            if(lminDist == gminDist)
                            {
                                localId[l][m].i = closestIds.i;
                                localId[l][m].j = closestIds.j;
                                localId[l][m].k = closestIds.k;

                                PetscReal cellWidth = 5.0*pow(1.0/aj[closestIds.k][closestIds.j][closestIds.i], 1.0/3.0);

                                // if(gminDist > cellWidth)
                                // {
                                //     char warning[256];
                                //     sprintf(warning, "User defined section has parts outside the domain, consider redefining the surface");
                                //     warningInFunction("sectionsInitialize",  warning);
                                // }

                                uSection->hasCoor[l][m] = 1;
                            }
                        }

                        MPI_Allreduce(&(localId[l][0]), &(uSection->closestId[l][0]), 3*nx, MPIU_INT, MPIU_MAX, mesh->MESH_COMM);
                    }

                    // free the allocated memory for coorPts
                    for(j = 0; j<ny; j++)
                    {
                        free(localId[j]);
                    }

                    free(localId);  

                    char    usersliceName[256];
                    sprintf(usersliceName, "%s/%s", userslicesFolder.c_str(), uSection->sectionName.c_str());

                    errno = 0;
                    PetscInt dirRes = mkdir(usersliceName, 0777);
                    if (dirRes != 0 && errno != EEXIST)
                    {
                        char error[512];
                        sprintf(error, "could not create %s directory\n", usersliceName);
                        fatalErrorInFunction("sectionsInitialize", error);
                    }
                    else 
                    {
                        // create U directory in which time snapshots are saved
                        PetscInt dirRes;
                        char usersliceNameU[260];
                        sprintf(usersliceNameU, "%s/U", usersliceName);

                        errno = 0;
                        dirRes = mkdir(usersliceNameU, 0777);
                        if (dirRes != 0 && errno != EEXIST)
                        {
                            char error[512];
                            sprintf(error, "could not create %s directory\n", usersliceNameU);
                            fatalErrorInFunction("sectionsInitialize", error);
                        }
                        else
                        {
                            atLeastOneVector++;
                        }

                        char usersliceNameP[260];
                        sprintf(usersliceNameP, "%s/p", usersliceName);

                        errno = 0;
                        dirRes = mkdir(usersliceNameP, 0777);
                        if (dirRes != 0 && errno != EEXIST)
                        {
                            char error[512];
                            sprintf(error, "could not create %s directory\n", usersliceNameP);
                            fatalErrorInFunction("sectionsInitialize", error);
                        }
                        else
                        {
                            //remove_subdirs(mesh->MESH_COMM, ksliceNameP);
                            atLeastOneScalar++;
                        }

                        // create T directory in which time snapshots are saved
                        if(flags->isTeqnActive)
                        {
                            char usersliceNameT[260];
                            sprintf(usersliceNameT, "%s/T", usersliceName);

                            errno = 0;
                            dirRes = mkdir(usersliceNameT, 0777);
                            if (dirRes != 0 && errno != EEXIST)
                            {
                                char error[512];
                                sprintf(error, "could not create %s directory\n", usersliceNameT);
                                fatalErrorInFunction("sectionsInitialize", error);
                            }
                            else
                            {
                                //remove_subdirs(mesh->MESH_COMM, ksliceNameT);
                                atLeastOneScalar++;
                            }
                        }

                        // create nut directory in which time snapshots are saved
                        if(flags->isLesActive)
                        {
                            char usersliceNameNut[260];
                            sprintf(usersliceNameNut, "%s/nut", usersliceName);

                            errno = 0;
                            dirRes = mkdir(usersliceNameNut, 0777);
                            if (dirRes != 0 && errno != EEXIST)
                            {
                                char error[512];
                                sprintf(error, "could not create %s directory\n", usersliceNameNut);
                                fatalErrorInFunction("sectionsInitialize", error);
                            }
                            else
                            {
                                //remove_subdirs(mesh->MESH_COMM, ksliceNameNut);
                                atLeastOneScalar++;
                            }
                        }

                        // create AlphaWater directory in which time snapshots are saved
                        if(flags->isAeqnActive)
                        {
                            char usersliceNameA[512];
                            sprintf(usersliceNameA, "%s/AlphaWater", usersliceName);

                            errno = 0;
                            dirRes = mkdir(usersliceNameA, 0777);
                            if (dirRes != 0 && errno != EEXIST)
                            {
                                char error[1024];
                                sprintf(error, "could not create %s directory\n", usersliceNameA);
                                fatalErrorInFunction("sectionsInitialize", error);
                            }
                            else
                            {
                                //remove_subdirs(mesh->MESH_COMM, ksliceNameNut);
                                atLeastOneScalar++;
                            }
                        }

                        // create nv directory in which time snapshots are saved
                        if(flags->isIBMActive)
                        {
                            char usersliceNameNv[260];
                            sprintf(usersliceNameNv, "%s/nv", usersliceName);

                            errno = 0;
                            dirRes = mkdir(usersliceNameNv, 0777);
                            if (dirRes != 0 && errno != EEXIST)
                            {
                                char error[512];
                                sprintf(error, "could not create %s directory\n", usersliceNameNv);
                                fatalErrorInFunction("sectionsInitialize", error);
                            }
                            else
                            {
                                //remove_subdirs(mesh->MESH_COMM, ksliceNameNut);
                                atLeastOneScalar++;
                            }
                        }
                    }

                    if(atLeastOneVector)
                    {
                        // allocate memory for scalar and vector variables
                        uSection->vectorSec = (Cmpnts **)malloc( sizeof(Cmpnts *) * ny );

                        for(j=0; j<ny; j++)
                        {
                            uSection->vectorSec[j] = (Cmpnts *)malloc( sizeof(Cmpnts) * nx );
                        }
                    }

                    if(atLeastOneScalar)
                    {
                        uSection->scalarSec = (PetscReal **)malloc( sizeof(PetscReal *) * ny );

                        for(j=0; j<ny; j++)
                        {
                            uSection->scalarSec[j] = (PetscReal *)malloc( sizeof(PetscReal) * nx );
                        }
                    }
                }

            }            
        }
        else
        {
            // allocate memory
            acquisition->userSections = new udSections;
            // set available to 0
            acquisition->userSections->available = 0;
        }


        DMDAVecRestoreArray(mesh->fda, mesh->lCent, &cent);
        DMDAVecRestoreArray(mesh->da,  mesh->lAj, &aj);

        PetscPrintf(mesh->MESH_COMM, "done\n\n");
    }

    MPI_Barrier(mesh->MESH_COMM);

    return (0);
}

//***************************************************************************************************************//

PetscErrorCode writeWaterLevel(acquisition_ *acquisition)
{
    if(acquisition->isWaterLevelActive)
    {
        // get pointers
        clock_ *clock = acquisition->access->clock;
        mesh_  *mesh  = acquisition->access->mesh;
        flags_ *flags = acquisition->access->flags;
        io_    *io    = acquisition->access->io;
        aeqn_  *aeqn  = acquisition->access->aeqn;

        multiphase *dataAeqn = acquisition->dataAeqn;

        PetscMPIInt           rank;
        MPI_Comm_rank(mesh->MESH_COMM, &rank);

        PetscReal timeStart    = dataAeqn->timeStart;
        PetscReal timeInterval = dataAeqn->timeInterval;
        PetscReal epsilon      = 1e-8;
        // check the time and see if must write
        if
        (
            clock->time >= timeStart && // write only if past acquisition start
            (
                // adjustableTime: write only if clock->time is multiple of time interval
                (
                    dataAeqn->intervalType == "adjustableTime" &&
                    mustWrite(clock->time, timeStart, timeInterval)
                ) ||
                // timeStep: write every timeInterval iterations
                (
                    dataAeqn->intervalType == "timeStep" &&
                    (clock->it / timeInterval - std::floor(clock->it / timeInterval + epsilon) < 1e-10)
                )
            )

        )
        {
            DMDALocalInfo  info   = mesh->info;
            PetscInt       xs = info.xs, xe = info.xs + info.xm;
            PetscInt       ys = info.ys, ye = info.ys + info.ym; // Vertical direction (my)
            PetscInt       zs = info.zs, ze = info.zs + info.zm;
            PetscInt       mx = info.mx, mz = info.mz, my = info.my; 

            // --- CREATE A VERTICAL COMMUNICATOR FOR EACH COLUMN ---
            int color = (int)(info.xs + info.mx * info.zs);
            int rank;
            MPI_Comm_rank(mesh->MESH_COMM, &rank);
            
            MPI_Comm v_comm;
            MPI_Comm_split(mesh->MESH_COMM, color, rank, &v_comm);
            // ------------------------------------------------------

            PetscReal     ***alpha, ***aj;
            Cmpnts        ***eta;

            DMDAVecGetArray(mesh->fda, mesh->lJEta,        &eta);
            DMDAVecGetArray(mesh->da,  aeqn->lAlpha,       &alpha);
            DMDAVecGetArray(mesh->da,  mesh->lAj,          &aj);

            // Define the specific horizontal plane where the section will be saved (e.g., jplane = 1)
            PetscInt jplane     = 1;
            PetscBool ownsPlane = (jplane >= ys && jplane < ye) ? PETSC_TRUE : PETSC_FALSE;

            PetscInt slow_count = ze - zs; // mZ
            PetscInt fast_count = xe - xs; // mX

            std::vector<PetscReal> tile;
            PetscReal lWL_sum = 0.0, gWL = 0.0;
            
            if(slow_count > 0 && fast_count > 0)
            {
                size_t tileSize = (size_t)slow_count * (size_t)fast_count;
                tile.resize(tileSize, 0.0); 
                
                // 1. Local accumulation along the vertical direction j (my)
                for (PetscInt k = zs; k < ze; k++)
                {
                    for (PetscInt i = xs; i < xe; i++)
                    {
                        PetscReal lcolumn = 0.0;
                        for(PetscInt j = ys; j < ye; j++)
                        {
                            if (nMag(eta[k][j][i]) > 1e-12 && PetscAbsReal(aj[k][j][i]) > 1e-12) 
                            {
                                lcolumn += alpha[k][j][i] / (aj[k][j][i] * nMag(eta[k][j][i]));
                            }
                        }
                        size_t idx = (size_t)(k - zs) * (size_t)fast_count + (size_t)(i - xs);
                        tile[idx] = lcolumn;
                    }
                }

                // 2. VERTICAL REDUCTION: Sum column contributions across the vertical communicator
                std::vector<PetscReal> g_tile(tileSize);
                MPI_Allreduce(tile.data(), g_tile.data(), (int)tileSize, MPIU_REAL, MPIU_SUM, v_comm);

                // 3. Add geometric offset
                for (size_t idx = 0; idx < tileSize; idx++)
                {
                    g_tile[idx] += mesh->bounds.zmin;
                }

                // CRITICAL CORRECTION: Only the processors that physically own the target 'jplane'
                // keep the data for the upcoming Gather. All other processors clear their data
                // to perfectly match the expectations of writeSectionTileGatherv.
                if (ownsPlane)
                {
                    tile = std::move(g_tile);
                    
                    // 4. Compute local sum for global mean computation (Only counted once per column since only one proc owns the plane)
                    for (size_t idx = 0; idx < tile.size(); idx++) {
                        lWL_sum += tile[idx];
                    }
                }
                else
                {
                    std::fill(tile.begin(), tile.end(), 0.0);
                }
            }

            // Free the local communicator to prevent memory leaks
            MPI_Comm_free(&v_comm);

            // Reduce the local sum scalar across ALL global processors to calculate the mean
            PetscReal gWL_sum = 0.0;
            MPI_Allreduce(&lWL_sum, &gWL_sum, 1, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);
            gWL = gWL_sum / (PetscReal)(mx * mz);

            PetscPrintf(mesh->MESH_COMM, "Calculating and writing water level (mean = %e m)\n", (double)gWL);

            DMDAVecRestoreArray(mesh->fda, mesh->lJEta,         &eta);
            DMDAVecRestoreArray(mesh->da,  aeqn->lAlpha,       &alpha);
            DMDAVecRestoreArray(mesh->da,  mesh->lAj,          &aj);

            char fname[256];
            word timeName      = getTimeName(clock);
            word startTimeName = getStartTimeName(clock);
            sprintf(fname, "./postProcessing/%s/waterLevel/%s/%s",
                    mesh->meshName.c_str(), startTimeName.c_str(), timeName.c_str());

            // We pass back the original 'ownsPlane' flag. 
            // Now the shapes and offsets evaluated inside writeSectionTileGatherv will align 
            // perfectly with the rest of the TOSCA framework.
            writeSectionTileGatherv(mesh->MESH_COMM, fname, ownsPlane,
                            zs, slow_count, mz,
                            xs, fast_count, mx,
                            1, tile.data(),
                            "jSectionSaveWaterLevel");

        }
    }

    return (0);
}

//***************************************************************************************************************//

PetscErrorCode writeSections(acquisition_ *acquisition)
{
    if(acquisition->isSectionsActive)
    {
        // get pointers
        clock_ *clock = acquisition->access->clock;
        mesh_  *mesh  = acquisition->access->mesh;
        flags_ *flags = acquisition->access->flags;
        io_    *io    = acquisition->access->io;

        ueqn_  *ueqn  = acquisition->access->ueqn;
        peqn_  *peqn  = acquisition->access->peqn;
        teqn_  *teqn;
        les_   *les;
        aeqn_  *aeqn;

        if(flags->isTeqnActive) teqn = acquisition->access->teqn;
        if(flags->isLesActive)  les  = acquisition->access->les;
        if(flags->isAeqnActive) aeqn = acquisition->access->aeqn;

        DMDALocalInfo info = mesh->info;
        PetscInt      mx = info.mx, my = info.my, mz = info.mz;

        PetscMPIInt           rank;
        MPI_Comm_rank(mesh->MESH_COMM, &rank);

        // write i sections to file
        if(acquisition->iSections->available)
        {
            sections *iSections = acquisition->iSections;

            PetscReal timeStart    = iSections->timeStart;
            PetscReal timeInterval = iSections->timeInterval;
            PetscReal epsilon      = 1e-8;
            // check the time and see if must write
            if
            (
                clock->time >= timeStart && // write only if past acquisition start
                (
                    // adjustableTime: write only if clock->time is multiple of time interval
                    (
                        iSections->intervalType == "adjustableTime" &&
                        mustWrite(clock->time, timeStart, timeInterval)
                    ) ||
                    // timeStep: write every timeInterval iterations
                    (
                        iSections->intervalType == "timeStep" &&
                        (clock->it / timeInterval - std::floor(clock->it / timeInterval + epsilon) < 1e-10)
                    )
                )

            )
            {
                PetscPrintf(mesh->MESH_COMM, "Saving i-sections:\n");

                for(PetscInt i=0; i<iSections->nSections; i++)
                {
                    PetscInt iplane = iSections->indices[i];

                    // exclude ghost nodes
                    if (iplane<1 || iplane>mx-2) continue;

                    // store data
                    iSectionSaveVector(mesh, iSections, iplane, ueqn->Ucat, "U");
                    iSectionSaveScalar(mesh, iSections, iplane, peqn->P, "p");

                    if(flags->isTeqnActive) iSectionSaveScalar(mesh, iSections, iplane, teqn->Tmprt, "T");
                    if(flags->isLesActive)  iSectionSaveScalar(mesh, iSections, iplane, les->lNu_t, "nut");
                    if(flags->isIBMActive)  iSectionSaveScalar(mesh, iSections, iplane, mesh->lNvert, "nv");
                    if(flags->isAeqnActive) iSectionSaveScalar(mesh, iSections, iplane, aeqn->Alpha, "AlphaWater");
                }
            }
        }

        // write j sections to file
        if(acquisition->jSections->available)
        {
            sections *jSections = acquisition->jSections;

            PetscReal timeStart    = jSections->timeStart;
            PetscReal timeInterval = jSections->timeInterval;
            PetscReal epsilon      = 1e-8;
            // check the time and see if must write
            if
            (
                clock->time >= timeStart && // write only if past acquisition start
                (
                    // adjustableTime: write only if clock->time is multiple of time interval
                    (
                        jSections->intervalType == "adjustableTime" &&
                        mustWrite(clock->time, timeStart, timeInterval)
                    ) ||
                    // timeStep: write every timeInterval iterations
                    (
                        jSections->intervalType == "timeStep" &&
                        (clock->it / timeInterval - std::floor(clock->it / timeInterval + epsilon) < 1e-10)
                    )
                )

            )
            {
                PetscPrintf(mesh->MESH_COMM, "Saving j-sections:\n");

                for(PetscInt j=0; j<jSections->nSections; j++)
                {
                    PetscInt jplane = jSections->indices[j];

                    // exclude ghost nodes
                    if (jplane<1 || jplane>my-2) continue;

                    // store data
                    jSectionSaveVector(mesh, jSections, jplane, ueqn->Ucat, "U");
                    jSectionSaveScalar(mesh, jSections, jplane, peqn->P, "p");

                    if(flags->isTeqnActive) jSectionSaveScalar(mesh, jSections, jplane, teqn->Tmprt, "T");
                    if(flags->isLesActive)  jSectionSaveScalar(mesh, jSections, jplane, les->lNu_t, "nut");
                    if(flags->isIBMActive)  jSectionSaveScalar(mesh, jSections, jplane, mesh->lNvert, "nv");
                    if(flags->isAeqnActive) jSectionSaveScalar(mesh, jSections, jplane, aeqn->Alpha, "AlphaWater");
                }
            }
        }

        // write k sections to file
        if(acquisition->kSections->available)
        {
            sections *kSections = acquisition->kSections;

            PetscReal timeStart    = kSections->timeStart;
            PetscReal timeInterval = kSections->timeInterval;
            PetscReal epsilon      = 1e-8;

            // check the time and see if must write
            if
            (
                clock->time >= timeStart && // write only if past acquisition start
                (
                    // adjustableTime: write only if clock->time is multiple of time interval
                    (
                        kSections->intervalType == "adjustableTime" &&
                        mustWrite(clock->time, timeStart, timeInterval)
                    ) ||
                    // timeStep: write every timeInterval iterations
                    (
                        kSections->intervalType == "timeStep" &&
                        (clock->it / timeInterval - std::floor(clock->it / timeInterval + epsilon) < 1e-10)
                    )
                )

            )
            {
                PetscPrintf(mesh->MESH_COMM, "Saving k-sections:\n");

                for(PetscInt k=0; k<kSections->nSections; k++)
                {
                    PetscInt kplane = kSections->indices[k];

                    // exclude ghost nodes
                    if (kplane<1 || kplane>mz-2) continue;

                    // store data
                    kSectionSaveVector(mesh, kSections, kplane, ueqn->Ucat, "U");
                    kSectionSaveScalar(mesh, kSections, kplane, peqn->P, "p");

                    if(flags->isTeqnActive) kSectionSaveScalar(mesh, kSections, kplane, teqn->Tmprt, "T");
                    if(flags->isLesActive)  kSectionSaveScalar(mesh, kSections, kplane, les->lNu_t, "nut");
                    if(flags->isIBMActive)  kSectionSaveScalar(mesh, kSections, kplane, mesh->lNvert, "nv");
                    if(flags->isAeqnActive) kSectionSaveScalar(mesh, kSections, kplane, aeqn->Alpha, "AlphaWater");
                }
            }
        }

        // write user defined sections to file
        if(acquisition->userSections->available)
        {
            udSections *userSections = acquisition->userSections;

            for(PetscInt s=0; s<userSections->nSections; s++)
            {
                uSections *uSection = userSections->uSection[s];

                PetscReal timeStart    = uSection->timeStart;
                PetscReal timeInterval = uSection->timeInterval;
                PetscReal epsilon      = 1e-8;
                // check the time and see if must write
                if
                (
                    clock->time >= timeStart && // write only if past acquisition start
                    (
                        // adjustableTime: write only if clock->time is multiple of time interval
                        (
                            uSection->intervalType == "adjustableTime" &&
                            mustWrite(clock->time, timeStart, timeInterval)
                        ) ||
                        // timeStep: write every timeInterval iterations
                        (
                            uSection->intervalType == "timeStep" &&
                            (clock->it / timeInterval - std::floor(clock->it / timeInterval + epsilon) < 1e-10)
                        )
                    )

                )
                {
                    PetscPrintf(mesh->MESH_COMM, "Saving user defined section: %s\n", uSection->sectionName.c_str());

                    // store data
                    userSectionSaveVector(mesh, uSection, ueqn->lUcat, "U");
                    userSectionSaveScalar(mesh, uSection, peqn->lP, "p");

                    if(flags->isTeqnActive) userSectionSaveScalar(mesh, uSection, teqn->lTmprt, "T");
                    if(flags->isLesActive)  userSectionSaveScalar(mesh, uSection, les->lNu_t, "nut");
                    if(flags->isIBMActive)  userSectionSaveScalar(mesh, uSection, mesh->lNvert, "nv");
                    if(flags->isAeqnActive) userSectionSaveScalar(mesh, uSection, aeqn->lAlpha, "AlphaWater");
                }
            }
        }

        if(acquisition->isPerturbABLActive)
        {
            perturbFields *perturbABL = acquisition->perturbABL;

            // write i sections
            if(acquisition->iSections->available)
            {
                sections *iSections = acquisition->iSections;

                PetscReal timeStart    = iSections->timeStart;
                PetscReal timeInterval = iSections->timeInterval;
                PetscReal epsilon      = 1e-8;

                // check the time and see if must write
                if
                (
                    clock->time >= timeStart && // write only if past acquisition start
                    (
                        // adjustableTime: write only if clock->time is multiple of time interval
                        (
                            iSections->intervalType == "adjustableTime" &&
                            mustWrite(clock->time, timeStart, timeInterval)
                        ) ||
                        // timeStep: write every timeInterval iterations
                        (
                            iSections->intervalType == "timeStep" &&
                            (clock->it / timeInterval - std::floor(clock->it / timeInterval + epsilon) < 1e-10)
                        )
                    )

                )
                {
                    PetscPrintf(mesh->MESH_COMM, "Saving i-sections perturbation fields:\n");
                    
                    for(PetscInt i=0; i<iSections->nSections; i++)
                    {
                        PetscInt iplane = iSections->indices[i];
    
                        // exclude ghost nodes
                        if (iplane<1 || iplane>mx-2) continue;
    
                        // store data
                        iSectionSaveVector(mesh, iSections, iplane, perturbABL->pertU, "UpABL");
                        iSectionSaveScalar(mesh, iSections, iplane, perturbABL->pertP, "PpABL");
                        iSectionSaveScalar(mesh, iSections, iplane, perturbABL->pertT, "TpABL");
                    }
                }

            }

            // write j sections
            if(acquisition->jSections->available)
            {
                sections *jSections = acquisition->jSections;

                PetscReal timeStart    = jSections->timeStart;
                PetscReal timeInterval = jSections->timeInterval;
                PetscReal epsilon      = 1e-8;
                // check the time and see if must write
                if
                (
                    clock->time >= timeStart && // write only if past acquisition start
                    (
                        // adjustableTime: write only if clock->time is multiple of time interval
                        (
                            jSections->intervalType == "adjustableTime" &&
                            mustWrite(clock->time, timeStart, timeInterval)
                        ) ||
                        // timeStep: write every timeInterval iterations
                        (
                            jSections->intervalType == "timeStep" &&
                            (clock->it / timeInterval - std::floor(clock->it / timeInterval + epsilon) < 1e-10)
                        )
                    )
    
                )
                {
                    PetscPrintf(mesh->MESH_COMM, "Saving j-sections perturbation fields:\n");

                    for(PetscInt j=0; j<jSections->nSections; j++)
                    {
                        PetscInt jplane = jSections->indices[j];
    
                        // exclude ghost nodes
                        if (jplane<1 || jplane>my-2) continue;
    
                        // store data
                        jSectionSaveVector(mesh, jSections, jplane, perturbABL->pertU, "UpABL");
                        jSectionSaveScalar(mesh, jSections, jplane, perturbABL->pertP, "PpABL");
                        jSectionSaveScalar(mesh, jSections, jplane, perturbABL->pertT, "TpABL");
                    }
                }
            }

            // write k sections
            if(acquisition->kSections->available)
            {
                sections *kSections = acquisition->kSections;

                PetscReal timeStart    = kSections->timeStart;
                PetscReal timeInterval = kSections->timeInterval;
                PetscReal epsilon      = 1e-8;
    
                // check the time and see if must write
                if
                (
                    clock->time >= timeStart && // write only if past acquisition start
                    (
                        // adjustableTime: write only if clock->time is multiple of time interval
                        (
                            kSections->intervalType == "adjustableTime" &&
                            mustWrite(clock->time, timeStart, timeInterval)
                        ) ||
                        // timeStep: write every timeInterval iterations
                        (
                            kSections->intervalType == "timeStep" &&
                            (clock->it / timeInterval - std::floor(clock->it / timeInterval + epsilon) < 1e-10)
                        )
                    )
    
                )
                {
                    PetscPrintf(mesh->MESH_COMM, "Saving k-sections perturbation fields:\n");

                    for(PetscInt k=0; k<kSections->nSections; k++)
                    {
                        PetscInt kplane = kSections->indices[k];
    
                        // exclude ghost nodes
                        if (kplane<1 || kplane>mz-2) continue;
    
                        // store data
                        kSectionSaveVector(mesh, kSections, kplane, perturbABL->pertU, "UpABL");
                        kSectionSaveScalar(mesh, kSections, kplane, perturbABL->pertP, "PpABL");
                        kSectionSaveScalar(mesh, kSections, kplane, perturbABL->pertT, "TpABL");
                    }
                }
            }
        }
    }

    return(0);
}

//***************************************************************************************************************//

//! \brief Gathers per-rank section tiles onto rank 0 and writes the assembled slice.
PetscErrorCode writeSectionTileGatherv
(
    MPI_Comm     comm,
    const char  *fname,
    PetscBool    ownsPlane,
    PetscInt     slow_start,
    PetscInt     slow_count,
    PetscInt     slow_size_global,
    PetscInt     fast_start,
    PetscInt     fast_count,
    PetscInt     fast_size_global,
    PetscInt     elem_doubles,
    const void  *tile_buf,
    const char  *errLabel
)
{
    PetscMPIInt rank, size;
    MPI_Comm_rank(comm, &rank);
    MPI_Comm_size(comm, &size);

    PetscInt myShape[4];
    myShape[0] = slow_start;
    myShape[1] = (ownsPlane && slow_count > 0 && fast_count > 0) ? slow_count : 0;
    myShape[2] = fast_start;
    myShape[3] = (ownsPlane && slow_count > 0 && fast_count > 0) ? fast_count : 0;

    std::vector<PetscInt> allShape;
    if (rank == 0) allShape.resize((size_t)4 * (size_t)size);
    MPI_Gather(myShape, 4, MPIU_INT,
               rank == 0 ? allShape.data() : NULL, 4, MPIU_INT,
               0, comm);

    PetscInt myDoubles = myShape[1] * myShape[3] * elem_doubles;
    std::vector<int> counts, displs;
    PetscInt totalDoubles = 0;
    if (rank == 0)
    {
        counts.resize((size_t)size);
        displs.resize((size_t)size);
        PetscInt cum = 0;
        for (PetscMPIInt r = 0; r < size; r++)
        {
            counts[r] = (int)(allShape[4*r + 1] * allShape[4*r + 3] * elem_doubles);
            displs[r] = (int)cum;
            cum += counts[r];
        }
        totalDoubles = cum;
    }

    std::vector<double> recvBuf;
    if (rank == 0) recvBuf.resize((size_t)totalDoubles);

    MPI_Gatherv(tile_buf, (int)myDoubles, MPI_DOUBLE,
                rank == 0 ? recvBuf.data() : NULL,
                rank == 0 ? counts.data() : NULL,
                rank == 0 ? displs.data() : NULL,
                MPI_DOUBLE, 0, comm);

    if (rank == 0)
    {
        const size_t row_doubles  = (size_t)fast_size_global * (size_t)elem_doubles;
        const size_t slice_doubles = (size_t)slow_size_global * row_doubles;
        std::vector<double> slice(slice_doubles, 0.0);

        for (PetscMPIInt r = 0; r < size; r++)
        {
            PetscInt rSlowStart = allShape[4*r + 0];
            PetscInt rSlowCount = allShape[4*r + 1];
            PetscInt rFastStart = allShape[4*r + 2];
            PetscInt rFastCount = allShape[4*r + 3];
            if (rSlowCount == 0 || rFastCount == 0) continue;

            const double *src = recvBuf.data() + (size_t)displs[r];
            for (PetscInt s = 0; s < rSlowCount; s++)
            {
                size_t dstOff = ((size_t)(rSlowStart + s) * (size_t)fast_size_global
                                + (size_t)rFastStart) * (size_t)elem_doubles;
                size_t srcOff = (size_t)s * (size_t)rFastCount * (size_t)elem_doubles;
                size_t nBytes = (size_t)rFastCount * (size_t)elem_doubles * sizeof(double);
                memcpy(&slice[dstOff], src + srcOff, nBytes);
            }
        }

        FILE *fp = fopen(fname, "wb");
        if (!fp)
        {
            char error[1024];
            sprintf(error, "cannot open file %s in %s", fname, errLabel);
            fatalErrorInFunction("writeSectionTileGatherv", error);
        }
        fwrite(slice.data(), sizeof(double), slice_doubles, fp);
        fclose(fp);
    }

    return 0;
}

//***************************************************************************************************************//

PetscErrorCode iSectionSaveVector(mesh_ *mesh, sections *sec, PetscInt iplane, Vec &V, const char* fieldName)
{
    clock_         *clock = mesh->access->clock;
    DMDALocalInfo  info   = mesh->info;
    PetscInt       xs = info.xs, xe = info.xs + info.xm;
    PetscInt       ys = info.ys, ye = info.ys + info.ym;
    PetscInt       zs = info.zs, ze = info.zs + info.zm;
    PetscInt       my = info.my, mz = info.mz;

    PetscBool ownsPlane = (iplane >= xs && iplane < xe) ? PETSC_TRUE : PETSC_FALSE;
    PetscInt slow_count = ze - zs;
    PetscInt fast_count = ye - ys;

    std::vector<Cmpnts> tile;
    if (ownsPlane && slow_count > 0 && fast_count > 0)
    {
        tile.resize((size_t)slow_count * (size_t)fast_count);
        Cmpnts ***v;
        DMDAVecGetArray(mesh->fda, V, &v);
        for (PetscInt k = zs; k < ze; k++)
        {
            for (PetscInt j = ys; j < ye; j++)
            {
                tile[(size_t)(k - zs) * (size_t)fast_count + (size_t)(j - ys)] = v[k][j][iplane];
            }
        }
        DMDAVecRestoreArray(mesh->fda, V, &v);
    }

    char fname[256];
    word timeName = getTimeName(clock);
    sprintf(fname, "./postProcessing/%s/iSurfaces/%ld/%s/%s",
            mesh->meshName.c_str(), iplane, fieldName, timeName.c_str());

    PetscPrintf(mesh->MESH_COMM, "    %*d/%s to %*s\n", -5, iplane, fieldName, -50, fname);

    return writeSectionTileGatherv(mesh->MESH_COMM, fname, ownsPlane,
                               zs, slow_count, mz,
                               ys, fast_count, my,
                               3, tile.data(),
                               "iSectionSaveVector");
}

//***************************************************************************************************************//

PetscErrorCode jSectionSaveVector(mesh_ *mesh, sections *sec, PetscInt jplane, Vec &V, const char* fieldName)
{
    clock_         *clock = mesh->access->clock;
    DMDALocalInfo  info   = mesh->info;
    PetscInt       xs = info.xs, xe = info.xs + info.xm;
    PetscInt       ys = info.ys, ye = info.ys + info.ym;
    PetscInt       zs = info.zs, ze = info.zs + info.zm;
    PetscInt       mx = info.mx, mz = info.mz;

    PetscBool ownsPlane = (jplane >= ys && jplane < ye) ? PETSC_TRUE : PETSC_FALSE;
    PetscInt slow_count = ze - zs;
    PetscInt fast_count = xe - xs;

    std::vector<Cmpnts> tile;
    if (ownsPlane && slow_count > 0 && fast_count > 0)
    {
        tile.resize((size_t)slow_count * (size_t)fast_count);
        Cmpnts ***v;
        DMDAVecGetArray(mesh->fda, V, &v);
        for (PetscInt k = zs; k < ze; k++)
        {
            for (PetscInt i = xs; i < xe; i++)
            {
                tile[(size_t)(k - zs) * (size_t)fast_count + (size_t)(i - xs)] = v[k][jplane][i];
            }
        }
        DMDAVecRestoreArray(mesh->fda, V, &v);
    }

    char fname[256];
    word timeName = getTimeName(clock);
    sprintf(fname, "./postProcessing/%s/jSurfaces/%ld/%s/%s",
            mesh->meshName.c_str(), jplane, fieldName, timeName.c_str());

    PetscPrintf(mesh->MESH_COMM, "    %*d/%s to %*s\n", -5, jplane, fieldName, -50, fname);

    return writeSectionTileGatherv(mesh->MESH_COMM, fname, ownsPlane,
                               zs, slow_count, mz,
                               xs, fast_count, mx,
                               3, tile.data(),
                               "jSectionSaveVector");
}

//***************************************************************************************************************//

PetscErrorCode kSectionSaveVector(mesh_ *mesh, sections *sec, PetscInt kplane, Vec &V, const char* fieldName)
{
    clock_         *clock = mesh->access->clock;
    DMDALocalInfo  info   = mesh->info;
    PetscInt       xs = info.xs, xe = info.xs + info.xm;
    PetscInt       ys = info.ys, ye = info.ys + info.ym;
    PetscInt       zs = info.zs, ze = info.zs + info.zm;
    PetscInt       mx = info.mx, my = info.my;

    PetscBool ownsPlane = (kplane >= zs && kplane < ze) ? PETSC_TRUE : PETSC_FALSE;
    PetscInt slow_count = ye - ys;
    PetscInt fast_count = xe - xs;

    std::vector<Cmpnts> tile;
    if (ownsPlane && slow_count > 0 && fast_count > 0)
    {
        tile.resize((size_t)slow_count * (size_t)fast_count);
        Cmpnts ***v;
        DMDAVecGetArray(mesh->fda, V, &v);
        for (PetscInt j = ys; j < ye; j++)
        {
            for (PetscInt i = xs; i < xe; i++)
            {
                tile[(size_t)(j - ys) * (size_t)fast_count + (size_t)(i - xs)] = v[kplane][j][i];
            }
        }
        DMDAVecRestoreArray(mesh->fda, V, &v);
    }

    char fname[256];
    word timeName = getTimeName(clock);
    sprintf(fname, "./postProcessing/%s/kSurfaces/%ld/%s/%s",
            mesh->meshName.c_str(), kplane, fieldName, timeName.c_str());

    PetscPrintf(mesh->MESH_COMM, "    %*d/%s to %*s\n", -5, kplane, fieldName, -50, fname);

    return writeSectionTileGatherv(mesh->MESH_COMM, fname, ownsPlane,
                               ys, slow_count, my,
                               xs, fast_count, mx,
                               3, tile.data(),
                               "kSectionSaveVector");
}

//***************************************************************************************************************//

PetscErrorCode userSectionSaveVector(mesh_ *mesh, uSections *uSection, Vec &V, const char* fieldName)
{
    clock_        *clock = mesh->access->clock;
    DMDALocalInfo info = mesh->info;
    PetscInt      xs = info.xs, xe = info.xs + info.xm;
    PetscInt      ys = info.ys, ye = info.ys + info.ym;
    PetscInt      zs = info.zs, ze = info.zs + info.zm;
    PetscInt      mx = info.mx, my = info.my, mz = info.mz;

    PetscInt      i, j, k;
    PetscMPIInt   rank;

    Cmpnts        ***v, ***cent;

    // formatted print width
    PetscInt width1 = -5;
    PetscInt width2 = -50;

    MPI_Comm_rank(mesh->MESH_COMM, &rank);

    PetscInt nx = uSection->nx, ny = uSection->ny;

    // set to zero
    for(j=0; j<ny; j++)
    {
        for(i=0; i<nx; i++)
        {
            uSection->vectorSec[j][i].x = 0;
            uSection->vectorSec[j][i].y = 0;
            uSection->vectorSec[j][i].z = 0;
        }
    }

    DMDAVecGetArray(mesh->fda, V, &v);
    DMDAVecGetArray(mesh->fda, mesh->lCent, &cent);

    PetscInt ci, cj, ck;

    for(j=0; j<ny; j++)
    {
        for(i=0; i<nx; i++)
        {
            ci = uSection->closestId[j][i].i;
            cj = uSection->closestId[j][i].j;
            ck = uSection->closestId[j][i].k;

            Cmpnts cr = nSet(uSection->coor[j][i]);

            if(uSection->hasCoor[j][i])
            {
                vectorPointLocalVolumeInterpolation
                (
                        mesh,
                        cr.x, cr.y, cr.z,
                        ci, cj, ck,
                        cent,
                        v,
                        uSection->vectorSec[j][i]
                );
            }

        }
    }

    DMDAVecRestoreArray(mesh->fda, V, &v);
    DMDAVecRestoreArray(mesh->fda, mesh->lCent, &cent);

    // reduce the values by storing only on the master node
    // mpi operation is sum because the other values are zero
    // reduce the values by storing only on the master node
    if(!rank)
    {
        for(j=0; j<ny; j++)
        {
            MPI_Reduce(MPI_IN_PLACE, uSection->vectorSec[j], nx*3, MPIU_REAL, MPIU_SUM, 0, mesh->MESH_COMM);
        }
    }
    else
    {
        for(j=0; j<ny; j++)
        {
            MPI_Reduce(uSection->vectorSec[j], uSection->vectorSec[j], nx*3, MPIU_REAL, MPIU_SUM, 0, mesh->MESH_COMM);
        }
    }

    // apply periodic boundary conditions as average fields are only defined internally
    if(!rank)
    {
        for (j=0; j<ny; j++)
        {
            mSet(uSection->vectorSec[j][0],  uSection->vectorSec[j][1]);
            mSet(uSection->vectorSec[j][nx-1], uSection->vectorSec[j][nx-2]);
        }
        for (i=0; i<nx; i++)
        {
            mSet(uSection->vectorSec[0][i],  uSection->vectorSec[1][i]);
            mSet(uSection->vectorSec[ny-1][i], uSection->vectorSec[ny-2][i]);
        }
    }

    if(!rank)
    {
        word timeName = getTimeName(clock);

        char fname[256];
        sprintf(fname, "./postProcessing/%s/userSurfaces/%s/%s/%s", mesh->meshName.c_str(), uSection->sectionName.c_str(), fieldName, timeName.c_str());

        PetscPrintf(PETSC_COMM_WORLD, "fname = %s\n", fname);
        PetscPrintf(mesh->MESH_COMM, "    %*s/%s to %*s\n", width1, uSection->sectionName.c_str(), fieldName, width2, fname);

        FILE *fp=fopen(fname, "wb");
        if(!fp)
        {
           char error[512];
            sprintf(error, "cannot open file %s", fname);
            fatalErrorInFunction("userSectionSaveVector",  error);
        }

        for(j=0; j<ny; j++)
        {
            fwrite(&uSection->vectorSec[j][0], sizeof(Cmpnts), nx, fp);
        }
        fclose(fp);
    }

    return(0);
}


//***************************************************************************************************************//

PetscErrorCode iSectionSaveScalar(mesh_ *mesh, sections *sec, PetscInt iplane, Vec &V, const char* fieldName)
{
    clock_         *clock = mesh->access->clock;
    DMDALocalInfo  info   = mesh->info;
    PetscInt       xs = info.xs, xe = info.xs + info.xm;
    PetscInt       ys = info.ys, ye = info.ys + info.ym;
    PetscInt       zs = info.zs, ze = info.zs + info.zm;
    PetscInt       my = info.my, mz = info.mz;

    PetscBool ownsPlane = (iplane >= xs && iplane < xe) ? PETSC_TRUE : PETSC_FALSE;
    PetscInt slow_count = ze - zs;
    PetscInt fast_count = ye - ys;

    std::vector<PetscReal> tile;
    if (ownsPlane && slow_count > 0 && fast_count > 0)
    {
        tile.resize((size_t)slow_count * (size_t)fast_count);
        PetscReal ***v;
        DMDAVecGetArray(mesh->da, V, &v);
        for (PetscInt k = zs; k < ze; k++)
        {
            for (PetscInt j = ys; j < ye; j++)
            {
                tile[(size_t)(k - zs) * (size_t)fast_count + (size_t)(j - ys)] = v[k][j][iplane];
            }
        }
        DMDAVecRestoreArray(mesh->da, V, &v);
    }

    char fname[256];
    word timeName = getTimeName(clock);
    sprintf(fname, "./postProcessing/%s/iSurfaces/%ld/%s/%s",
            mesh->meshName.c_str(), iplane, fieldName, timeName.c_str());

    PetscPrintf(mesh->MESH_COMM, "    %*d/%s to %*s\n", -5, iplane, fieldName, -50, fname);

    return writeSectionTileGatherv(mesh->MESH_COMM, fname, ownsPlane,
                               zs, slow_count, mz,
                               ys, fast_count, my,
                               1, tile.data(),
                               "iSectionSaveScalar");
}

//***************************************************************************************************************//

PetscErrorCode jSectionSaveScalar(mesh_ *mesh, sections *sec, PetscInt jplane, Vec &V, const char* fieldName)
{
    clock_         *clock = mesh->access->clock;
    DMDALocalInfo  info   = mesh->info;
    PetscInt       xs = info.xs, xe = info.xs + info.xm;
    PetscInt       ys = info.ys, ye = info.ys + info.ym;
    PetscInt       zs = info.zs, ze = info.zs + info.zm;
    PetscInt       mx = info.mx, mz = info.mz;

    PetscBool ownsPlane = (jplane >= ys && jplane < ye) ? PETSC_TRUE : PETSC_FALSE;
    PetscInt slow_count = ze - zs;
    PetscInt fast_count = xe - xs;

    std::vector<PetscReal> tile;
    if (ownsPlane && slow_count > 0 && fast_count > 0)
    {
        tile.resize((size_t)slow_count * (size_t)fast_count);
        PetscReal ***v;
        DMDAVecGetArray(mesh->da, V, &v);
        for (PetscInt k = zs; k < ze; k++)
        {
            for (PetscInt i = xs; i < xe; i++)
            {
                tile[(size_t)(k - zs) * (size_t)fast_count + (size_t)(i - xs)] = v[k][jplane][i];
            }
        }
        DMDAVecRestoreArray(mesh->da, V, &v);
    }

    char fname[256];
    word timeName = getTimeName(clock);
    sprintf(fname, "./postProcessing/%s/jSurfaces/%ld/%s/%s",
            mesh->meshName.c_str(), jplane, fieldName, timeName.c_str());

    PetscPrintf(mesh->MESH_COMM, "    %*d/%s to %*s\n", -5, jplane, fieldName, -50, fname);

    return writeSectionTileGatherv(mesh->MESH_COMM, fname, ownsPlane,
                               zs, slow_count, mz,
                               xs, fast_count, mx,
                               1, tile.data(),
                               "jSectionSaveScalar");
}

//***************************************************************************************************************//

PetscErrorCode kSectionSaveScalar(mesh_ *mesh, sections *sec, PetscInt kplane, Vec &V, const char* fieldName)
{
    clock_         *clock = mesh->access->clock;
    DMDALocalInfo  info   = mesh->info;
    PetscInt       xs = info.xs, xe = info.xs + info.xm;
    PetscInt       ys = info.ys, ye = info.ys + info.ym;
    PetscInt       zs = info.zs, ze = info.zs + info.zm;
    PetscInt       mx = info.mx, my = info.my;

    PetscBool ownsPlane = (kplane >= zs && kplane < ze) ? PETSC_TRUE : PETSC_FALSE;
    PetscInt slow_count = ye - ys;
    PetscInt fast_count = xe - xs;

    std::vector<PetscReal> tile;
    if (ownsPlane && slow_count > 0 && fast_count > 0)
    {
        tile.resize((size_t)slow_count * (size_t)fast_count);
        PetscReal ***v;
        DMDAVecGetArray(mesh->da, V, &v);
        for (PetscInt j = ys; j < ye; j++)
        {
            for (PetscInt i = xs; i < xe; i++)
            {
                tile[(size_t)(j - ys) * (size_t)fast_count + (size_t)(i - xs)] = v[kplane][j][i];
            }
        }
        DMDAVecRestoreArray(mesh->da, V, &v);
    }

    char fname[256];
    word timeName = getTimeName(clock);
    sprintf(fname, "./postProcessing/%s/kSurfaces/%ld/%s/%s",
            mesh->meshName.c_str(), kplane, fieldName, timeName.c_str());

    PetscPrintf(mesh->MESH_COMM, "    %*d/%s to %*s\n", -5, kplane, fieldName, -50, fname);

    return writeSectionTileGatherv(mesh->MESH_COMM, fname, ownsPlane,
                               ys, slow_count, my,
                               xs, fast_count, mx,
                               1, tile.data(),
                               "kSectionSaveScalar");
}

//***************************************************************************************************************//

PetscErrorCode userSectionSaveScalar(mesh_ *mesh, uSections *uSection, Vec &V, const char* fieldName)
{
    clock_        *clock = mesh->access->clock;
    DMDALocalInfo info = mesh->info;
    PetscInt      xs = info.xs, xe = info.xs + info.xm;
    PetscInt      ys = info.ys, ye = info.ys + info.ym;
    PetscInt      zs = info.zs, ze = info.zs + info.zm;
    PetscInt      mx = info.mx, my = info.my, mz = info.mz;

    PetscInt      i, j, k;
    PetscMPIInt   rank;

    PetscReal    ***v;
    Cmpnts       ***cent;

    // formatted print width
    PetscInt width1 = -5;
    PetscInt width2 = -50;

    MPI_Comm_rank(mesh->MESH_COMM, &rank);

    PetscInt nx = uSection->nx, ny = uSection->ny;

    // set to zero
    for(j=0; j<ny; j++)
    {
        for(i=0; i<nx; i++)
        {
            uSection->scalarSec[j][i] = 0;
        }
    }

    DMDAVecGetArray(mesh->da, V, &v);
    DMDAVecGetArray(mesh->fda, mesh->lCent, &cent);

    PetscInt ci, cj, ck;

    for(j=0; j<ny; j++)
    {
        for(i=0; i<nx; i++)
        {
            ci = uSection->closestId[j][i].i;
            cj = uSection->closestId[j][i].j;
            ck = uSection->closestId[j][i].k;

            Cmpnts cr = nSet(uSection->coor[j][i]);

            if(uSection->hasCoor[j][i])
            {
                scalarPointLocalVolumeInterpolation
                (
                        mesh,
                        cr.x, cr.y, cr.z,
                        ci, cj, ck,
                        cent,
                        v,
                        uSection->scalarSec[j][i]
                );
            }

        }
    }

    DMDAVecRestoreArray(mesh->da, V, &v);
    DMDAVecRestoreArray(mesh->fda, mesh->lCent, &cent);

    // reduce the values by storing only on the master node
    // mpi operation is sum because the other values are zero
    // reduce the values by storing only on the master node
    if(!rank)
    {
        for(j=0; j<ny; j++)
        {
            MPI_Reduce(MPI_IN_PLACE, uSection->scalarSec[j], nx, MPIU_REAL, MPIU_SUM, 0, mesh->MESH_COMM);
        }
    }
    else
    {
        for(j=0; j<ny; j++)
        {
            MPI_Reduce(uSection->scalarSec[j], uSection->scalarSec[j], nx, MPIU_REAL, MPIU_SUM, 0, mesh->MESH_COMM);
        }
    }

    // apply periodic boundary conditions as average fields are only defined internally
    if(!rank)
    {
        for (j=0; j<ny; j++)
        {
            uSection->scalarSec[j][0]    = uSection->scalarSec[j][1];
            uSection->scalarSec[j][nx-1] = uSection->scalarSec[j][nx-2];
        }
        for (i=0; i<nx; i++)
        {
            uSection->scalarSec[0][i]     = uSection->scalarSec[1][i];
            uSection->scalarSec[ny-1][i]  = uSection->scalarSec[ny-2][i];
        }
    }

    if(!rank)
    {
        word timeName = getTimeName(clock);

        char fname[256];
        sprintf(fname, "./postProcessing/%s/userSurfaces/%s/%s/%s", mesh->meshName.c_str(), uSection->sectionName.c_str(), fieldName, timeName.c_str());

        PetscPrintf(PETSC_COMM_WORLD, "fname = %s\n", fname);
        PetscPrintf(mesh->MESH_COMM, "    %*s/%s to %*s\n", width1, uSection->sectionName.c_str(), fieldName, width2, fname);

        FILE *fp=fopen(fname, "wb");
        if(!fp)
        {
           char error[512];
            sprintf(error, "cannot open file %s", fname);
            fatalErrorInFunction("userSectionSaveScalar",  error);
        }

        for(j=0; j<ny; j++)
        {
            fwrite(&uSection->scalarSec[j][0], sizeof(PetscReal), nx, fp);
        }
        fclose(fp);
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode ProbesInitialize(domain_ *domain, PetscInt postProcessing)
{
    // indices for domain, rake and probes
    PetscInt       d, r, p;

    // get number of domains
    PetscInt       nDomains = domain[0].info.nDomains;

    // get clock anf flags from first domain (they are all the same)
    clock_        *clock  = domain[0].clock;
    flags_        *flags  = domain[0].access.flags;

    // get probes flag from first domain
    PetscInt isProbesActive = domain[0].acquisition->isProbesActive;

    if(isProbesActive)
    {
        PetscPrintf(PETSC_COMM_WORLD, "Creating probes acquisition system...\n\n");

        // locally initialize probe rakes
        rakes         *probes = new rakes;

        PetscInt           nRakes;
        char          dataLoc[256], fileName[500];
        PetscInt           readError;

        // read inside sampling/probes and determine how many rakes are present
        sprintf(dataLoc, "sampling/probes/");
        nRakes = count_files(dataLoc);

        // allocate top level data
        probes->rakes      = new probeRake[nRakes];
        probes->nRakes     = nRakes;
        probes->allSameIO  = 0;
        probes->verbose    = 1;

        // read optional inputs
        PetscOptionsInsertFile(domain[0].mesh->MESH_COMM, PETSC_NULL, "control.dat", PETSC_TRUE);
        PetscOptionsGetInt(PETSC_NULL, PETSC_NULL, "-probesVerbose", &(probes->verbose),  PETSC_NULL);
        PetscOptionsGetInt(PETSC_NULL, PETSC_NULL, "-probesSameIO",  &(probes->allSameIO), PETSC_NULL);

        // initialize rake counter to zero
        nRakes = 0;

        DIR *dir; struct dirent *diread;

        // loop through the rakes
        if((dir = opendir(dataLoc)) != nullptr)
        {
            while ((diread = readdir(dir)) != nullptr)
            {
                // get rake name
                char* rakeName = diread->d_name;
                if
                (
                    strcmp(rakeName, ".")  !=0 &&
                    strcmp(rakeName, "..") !=0
                )
                {
                    // allocate memory
                    char tmp[256];
                    char fields[256];

                    sprintf(fileName, "sampling/probes/%s", rakeName);
                    FILE *f = fopen(fileName, "r");

                    if(!f)
                    {
                        char error[530];
                        sprintf(error, "cannot open file %s\n", fileName);
                        fatalErrorInFunction("ProbesInitialize",  error);
                    }

                    // get number of probes in the rake
                    readError = fscanf(f, "%s %ld\n", tmp, &(probes->rakes[nRakes].probesNumber));

                    // set the total number of probes in rakes
                    PetscMalloc(sizeof(PetscReal*)   * probes->rakes[nRakes].probesNumber, &(probes->rakes[nRakes].locations));
                    PetscMalloc(sizeof(PetscInt*)    * probes->rakes[nRakes].probesNumber, &(probes->rakes[nRakes].cells));
                    PetscMalloc(sizeof(PetscInt)     * probes->rakes[nRakes].probesNumber, &(probes->rakes[nRakes].owner));
                    PetscMalloc(sizeof(PetscInt)     * probes->rakes[nRakes].probesNumber, &(probes->rakes[nRakes].domainID));

                    for(p=0; p<probes->rakes[nRakes].probesNumber; p++)
                    {
                        // set the dimension of data attributes (vector and indices set)
                        PetscMalloc(sizeof(PetscReal) * 3, &(probes->rakes[nRakes].locations[p]));
                        PetscMalloc(sizeof(PetscInt)  * 3, &(probes->rakes[nRakes].cells[p]));
                    }

                    // set rake name
                    probes->rakes[nRakes].rakeName = rakeName;

                    // set time name
                    probes->rakes[nRakes].timeName = "./postProcessing/" + probes->rakes[nRakes].rakeName + "/" + getTimeName(clock);

                    // get timeStart
                    readError = fscanf(f, "%s %lf\n", tmp, &(probes->rakes[nRakes].timeStart));

                    // get intervalType
                    char intervalType[256];
                    readError = fscanf(f, "%s %s\n", tmp, intervalType);
                    probes->rakes[nRakes].intervalType = intervalType;

                    // validate
                    if
                    (
                        probes->rakes[nRakes].intervalType != "adjustableTime" &&
                        probes->rakes[nRakes].intervalType != "timeStep"
                    )
                    {
                        char error[512];
                        sprintf(error, "probe rake %s has unknown intervalType %s", probes->rakes[nRakes].rakeName.c_str(), probes->rakes[nRakes].intervalType.c_str());
                        fatalErrorInFunction("ProbesInitialize",  error);
                    }

                    // get timeInterval
                    readError = fscanf(f, "%s %lf\n", tmp, &(probes->rakes[nRakes].timeInterval));

                    // get fields to gather
                    readError = fscanf(f, "%[^\n]", fields);
                    probes->rakes[nRakes].Uflag = foundInString(fields, "U");
                    probes->rakes[nRakes].Tflag = foundInString(fields, "T");
                    probes->rakes[nRakes].Pflag = foundInString(fields, "p");
                    probes->rakes[nRakes].Aflag = foundInString(fields, "AlphaWater");

                    // set T flag to zero if T equation is not active
                    if(!flags->isTeqnActive) probes->rakes[nRakes].Tflag = 0;

                    // set AlphaWater flag to zero if water equation is not active
                    if(!flags->isAeqnActive) probes->rakes[nRakes].Aflag = 0;

                    readError = fscanf(f, "\n");
                    readError = fscanf(f, "%s\n", tmp);
                    if(strcmp(tmp, "locations") != 0)
                    {
                        char error[512];
                        sprintf(error, "probe rake %s has an incorrect file format, the correct format is\n\nprobesNumber 2\nrakeName     A1\ntimeStart    10.0\nintervalType adjustableTime/timeStep\ntimeInterval 20.0\nfields       U,T\n\nlocations\n\n20.0 20.0 20.0\n23.1 45.1 45.9\n\n", probes->rakes[nRakes].rakeName.c_str());
                        fatalErrorInFunction("ProbesInitialize",  error);
                    }
                    readError = fscanf(f, "\n");

                    // initialize rake communicator color for this processor
                    PetscInt commColor = 0;

                    // loop over probes in the rake
                    for(p=0; p<probes->rakes[nRakes].probesNumber; p++)
                    {
                        PetscReal px, py, pz;
                        PetscInt  pi, pj, pk;

                        // read rake location
                        readError = fscanf(f, "%lf %lf %lf\n", &px, &py, &pz);
                        probes->rakes[nRakes].locations[p][0] = px;
                        probes->rakes[nRakes].locations[p][1] = py;
                        probes->rakes[nRakes].locations[p][2] = pz;

                        std::vector<cellIds>  cells(nDomains);
                        std::vector<PetscInt> owner(nDomains);
                        std::vector<PetscInt> domainID(nDomains);

                        // loop over domains and see which domain controls this probe
                        for(d=0; d<nDomains; d++)
                        {
                            mesh_         *mesh   = domain[d].mesh;
                            DM            da = mesh->da, fda = mesh->fda;
                            DMDALocalInfo info = mesh->info;

                            PetscInt           xs = info.xs, xe = info.xs + info.xm;
                            PetscInt           ys = info.ys, ye = info.ys + info.ym;
                            PetscInt           zs = info.zs, ze = info.zs + info.zm;
                            PetscInt           mx = info.mx, my = info.my, mz = info.mz;

                            PetscMPIInt        rank, nProcs;
                            PetscInt           i, j, k;
                            PetscInt           lxs, lxe, lys, lye, lzs, lze;

                            Cmpnts        ***cent;
                            PetscReal     ***aj;

                            lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
                            lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
                            lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

                            MPI_Comm_rank(mesh->MESH_COMM, &rank);
                            MPI_Comm_size(mesh->MESH_COMM, &nProcs);

                            DMDAVecGetArray(fda, mesh->lCent, &cent);
                            DMDAVecGetArray(da, mesh->lAj, &aj);

                            // max perturbation amplitude
                            PetscReal maxPerturb  = 1e-10;

                            // processor perturbation (changes between processors)
                            PetscReal procContrib = maxPerturb * ((PetscReal)rank + 1.0) / (PetscReal)nProcs;

                            // find the closest cell in this processor
                            PetscReal lminDist = 1e20;
                            PetscReal gminDist = 1e20;
                            std::vector<PetscInt> indices{0, 0, 0};

                            for (k=lzs; k<lze; k++)
                            {
                                for (j=lys; j<lye; j++)
                                {
                                    for (i=lxs; i<lxe; i++)
                                    {
                                        PetscReal dist
                                        =
                                        std::sqrt
                                        (
                                            (cent[k][j][i].x - px - procContrib) * (cent[k][j][i].x - px - procContrib) +
                                            (cent[k][j][i].y - py - procContrib) * (cent[k][j][i].y - py - procContrib) +
                                            (cent[k][j][i].z - pz - procContrib) * (cent[k][j][i].z - pz - procContrib)
                                        );

                                        if(dist < lminDist)
                                        {
                                            // save distance value
                                            lminDist = dist;

                                            // save indices
                                            indices[0] = k;
                                            indices[1] = j;
                                            indices[2] = i;
                                        }
                                    }
                                }
                            }

                            // scatter the local distance to global using MIN operator (take the minimum)
                            MPI_Allreduce(&lminDist, &gminDist, 1, MPIU_REAL, MPIU_MIN, mesh->MESH_COMM);

                            std::vector<PetscInt> lindices{0, 0, 0};
                            std::vector<PetscInt> gindices{0, 0, 0};
                            PetscInt lownerRank = 0;
                            PetscInt gownerRank = 0;
                            PetscInt ldomainID  = 0;
                            PetscInt gdomainID  = 0;;

                            // now compare the distances: where they agree, this processor controls the probe
                            if(lminDist == gminDist)
                            {
                                // if multiple domains are used, the probe could be outside of this domain but inside the
                                // biggest one. Test if is in the proximity of the closest cell.

                                // furthest possible distance as 5.0 * cellWidth (w have to make this check more precise for high AR cell)
                                PetscReal cellWidth = 20.0*pow(1.0/aj[indices[0]][indices[1]][indices[2]], 1.0/3.0);

                                // next to closest cell: is inside this domain
                                if(gminDist < cellWidth)
                                {
                                    // save indices
                                    lindices[0] = indices[0];
                                    lindices[1] = indices[1];
                                    lindices[2] = indices[2];

                                    // save owner rank
                                    lownerRank  = rank;

                                    // set domain ID
                                    ldomainID   = d;
                                }
                                // far from closest cell: is outside this domain
                                else
                                {
                                    // set everything to -1: it should happen only for the process containing the closest cell
                                    lindices[0] = -1;
                                    lindices[1] = -1;
                                    lindices[2] = -1;
                                    lownerRank  = -1;
                                    ldomainID   = -1;
                                }
                            }

                            // scatter indices and owner: if inside domain has values, if outside it is all -1
                            MPI_Allreduce(&lindices[0], &gindices[0], 3, MPIU_INT, MPI_SUM, mesh->MESH_COMM);
                            MPI_Allreduce(&lownerRank, &gownerRank, 1, MPIU_INT, MPI_SUM, mesh->MESH_COMM);
                            MPI_Allreduce(&ldomainID, &gdomainID, 1, MPIU_INT, MPI_SUM, mesh->MESH_COMM);

                            // save info for this domain
                            cells[d].k  = gindices[0]; // k index
                            cells[d].j  = gindices[1]; // j index
                            cells[d].i  = gindices[2]; // i index
                            owner[d]    = gownerRank;
                            domainID[d] = gdomainID;

                            DMDAVecRestoreArray(fda, mesh->lCent, &cent);
                            DMDAVecRestoreArray(da, mesh->lAj, &aj);

                        } // end of loop over domains

                        // probe can be in more than one domain, so choose the domain characterized
                        // by the finer mesh to be the one controlling this probe
                        PetscInt finerID = -1;

                        for(d=0; d<nDomains; d++)
                        {
                            finerID = PetscMax(finerID, domainID[d]);
                        }

                        probes->rakes[nRakes].cells[p][0] = cells[finerID].k; // k index
                        probes->rakes[nRakes].cells[p][1] = cells[finerID].j; // j index
                        probes->rakes[nRakes].cells[p][2] = cells[finerID].i; // i index
                        probes->rakes[nRakes].owner[p]    = owner[finerID];
                        probes->rakes[nRakes].domainID[p] = finerID;

                        if(finerID != -1)
                        {
                            // get this processor number from the communicator of the domain controlling this probe
                            PetscMPIInt rank; MPI_Comm_rank(domain[finerID].mesh->MESH_COMM, &rank);

                            // get the owner of this probe in the domain controlling this probe
                            PetscInt owner = probes->rakes[nRakes].owner[p];

                            // if this processor ownes this probe set color to 1
                            if(rank == owner)
                            {
                                commColor = 1;
                            }
                        }
                        else
                        {
                            char warning[256];
                            sprintf(warning, "Ignoring probe at location (%lf, %lf, %lf) in rake %s since it is outside the domain", probes->rakes[nRakes].locations[p][0], probes->rakes[nRakes].locations[p][1], probes->rakes[nRakes].locations[p][2], probes->rakes[nRakes].rakeName.c_str());
                            warningInFunction("ProbesInitialize",  warning);
                        }

                        MPI_Barrier(PETSC_COMM_WORLD);
                    }

                    // get this processor rank in the global communicator
                    PetscMPIInt rank; MPI_Comm_rank(PETSC_COMM_WORLD, &rank);

                    // create rake communicator
                    PetscSubcomm  psubcomm;
                    PetscSubcommCreate(PETSC_COMM_WORLD, &(psubcomm));
                    PetscSubcommSetTypeGeneral(psubcomm, commColor, rank);
                    probes->rakes[nRakes].RAKE_COMM  = PetscSubcommChild(psubcomm);
                    probes->rakes[nRakes].thisRakeControlled = commColor;

                    // increase rake count
                    nRakes++;

                    // close probe rake file
                    fclose(f);
                }
            }

            closedir(dir);
        }
        else
        {
            fatalErrorInFunction
            (
                "ProbesInitialize",
                "problem accessing acquisition data in sampling/probes/\n"
            );
        }

        // set domain probe pointers to the same memory location
        for(d=0; d<nDomains; d++)
        {
            domain[d].acquisition->probes = probes;
        }

        // set local probe rakes pointer (to be deleted, just for testing)
        probes = domain[0].acquisition->probes;

        PetscMPIInt rank;

        // initialize probe files in the created folders using the base processor of that probe
        for(r=0; r<probes->nRakes; r++)
        {
            if(probes->rakes[r].thisRakeControlled)
            {
                MPI_Comm_rank(probes->rakes[r].RAKE_COMM, &rank);

                if(!rank)
                {
                    // create rake folder
                    errno = 0;
                    word rakeFolderName = "./postProcessing/" + probes->rakes[r].rakeName;
                    PetscInt dirRes = mkdir(rakeFolderName.c_str(), 0777);
                    if(dirRes != 0 && errno != EEXIST)
                    {
                       char error[512];
                        sprintf(error, "could not create %s directory\n", rakeFolderName.c_str());
                        fatalErrorInFunction("ProbesInitialize",  error);
                    }
                    else
                    {
                        // create time folder
                        errno = 0;
                        dirRes = mkdir(probes->rakes[r].timeName.c_str(), 0777);
                        if(dirRes != 0 && errno != EEXIST)
                        {
                           char error[512];
                            sprintf(error, "could not create %s directory\n", probes->rakes[r].timeName.c_str());
                            fatalErrorInFunction("ProbesInitialize",  error);
                        }
                        // if the time name exists remove everything inside (not in post processing stage)
                        else if(errno == EEXIST)
                        {
                            if(!postProcessing)
                            {
                                remove_subdirs(probes->rakes[r].RAKE_COMM, probes->rakes[r].timeName.c_str());
                            }
                        }
                    
                        if(postProcessing)
                        {
                            if(domain[0].access.io->averaging)
                            {
                                // initialize average velocity file
                                InitRakeFile(&(probes->rakes[r]), "avgU");

                                // initialize average shear stress file
                                InitRakeFile(&(probes->rakes[r]), "avgUU");

                                // initialize average pressure file
                                InitRakeFile(&(probes->rakes[r]), "avgP");
                            }

                            if(domain[0].access.io->phaseAveraging)
                            {
                                // initialize average velocity file
                                InitRakeFile(&(probes->rakes[r]), "phAvgU");

                                // initialize average shear stress file
                                InitRakeFile(&(probes->rakes[r]), "phAvgUU");

                                // initialize average pressure file
                                InitRakeFile(&(probes->rakes[r]), "phAvgP");
                            }
                        }
                        else
                        {
                            // initialize velocity file
                            if(probes->rakes[r].Uflag) InitRakeFile(&(probes->rakes[r]), "U");

                            // initialize temperature file
                            if(probes->rakes[r].Tflag) InitRakeFile(&(probes->rakes[r]), "T");

                            // initialize alpha water file
                            if(probes->rakes[r].Aflag) InitRakeFile(&(probes->rakes[r]), "AlphaWater");

                            // initialize pressure file
                            if(probes->rakes[r].Pflag) InitRakeFile(&(probes->rakes[r]), "p");
                        }
                    }

                }

                // print acquisition system information
                if(probes->verbose)
                {
                    PetscPrintf(probes->rakes[r].RAKE_COMM, "   SAMPLING RAKE %ld\n",r);
                    PetscPrintf(probes->rakes[r].RAKE_COMM, "   number of probes                     : %ld\n", probes->rakes[r].probesNumber);
                    PetscPrintf(probes->rakes[r].RAKE_COMM, "   rake identification name             : %s\n", probes->rakes[r].rakeName.c_str());
                    PetscPrintf(probes->rakes[r].RAKE_COMM, "   path to rake data                    : %s\n", probes->rakes[r].timeName.c_str());
                    PetscPrintf(probes->rakes[r].RAKE_COMM, "   acq. interval type for this rake     : %s\n", probes->rakes[r].intervalType.c_str());
                    PetscPrintf(probes->rakes[r].RAKE_COMM, "   acq. starting time for this rake (s) : %lf\n", probes->rakes[r].timeStart);
                    PetscPrintf(probes->rakes[r].RAKE_COMM, "   acq. time interval for this rake (s) : %lf\n", probes->rakes[r].timeInterval);
                    if(probes->rakes[r].Uflag)
                    {
                        PetscPrintf(probes->rakes[r].RAKE_COMM, "   get U                                : yes\n");
                    }
                    else
                    {
                        PetscPrintf(probes->rakes[r].RAKE_COMM, "   get U                                : no\n");
                    }
                    if(probes->rakes[r].Tflag)
                    {
                        PetscPrintf(probes->rakes[r].RAKE_COMM, "   get T                                : yes\n");
                    }
                    else
                    {
                        PetscPrintf(probes->rakes[r].RAKE_COMM, "   get T                                : no\n");
                    }
                    if(probes->rakes[r].Aflag)
                    {
                        PetscPrintf(probes->rakes[r].RAKE_COMM, "   get AlphaWater                       : yes\n");
                    }
                    else
                    {
                        PetscPrintf(probes->rakes[r].RAKE_COMM, "   get AlphaWater                       : no\n");
                    }
                    if(probes->rakes[r].Pflag)
                    {
                        PetscPrintf(probes->rakes[r].RAKE_COMM, "   get p                                : yes\n");
                    }
                    else
                    {
                        PetscPrintf(probes->rakes[r].RAKE_COMM, "   get p                                : no\n");
                    }
                }

                for(p=0; p<probes->rakes[r].probesNumber; p++)
                {
                    if(probes->verbose) PetscPrintf(probes->rakes[r].RAKE_COMM, "   probe %ld location                     : (%.2lf %.2lf %.2lf)\n", p, probes->rakes[r].locations[p][0], probes->rakes[r].locations[p][1], probes->rakes[r].locations[p][2]);
                    if(probes->rakes[r].domainID[p] != -1)
                    {
                        Cmpnts        ***cent;
                        mesh_         *mesh = domain[probes->rakes[r].domainID[p]].mesh;

                        DMDAVecGetArray(mesh->fda, mesh->lCent, &cent);

                        // scatter the closest cell center to the master processor for screen messaging purposes
                        std::vector<PetscReal> lc{0.0, 0.0, 0.0};
                        std::vector<PetscReal> gc{0.0, 0.0, 0.0};

                        MPI_Comm_rank(mesh->MESH_COMM, &rank);

                        if(rank==probes->rakes[r].owner[p])
                        {
                            lc[0] = cent[probes->rakes[r].cells[p][0]][probes->rakes[r].cells[p][1]][probes->rakes[r].cells[p][2]].x;
                            lc[1] = cent[probes->rakes[r].cells[p][0]][probes->rakes[r].cells[p][1]][probes->rakes[r].cells[p][2]].y;
                            lc[2] = cent[probes->rakes[r].cells[p][0]][probes->rakes[r].cells[p][1]][probes->rakes[r].cells[p][2]].z;
                        }

                        MPI_Allreduce(&lc[0], &gc[0], 3, MPIU_REAL, MPIU_SUM, probes->rakes[r].RAKE_COMM);

                        if(probes->verbose) PetscPrintf(probes->rakes[r].RAKE_COMM, "   probe %ld closest cell center location : (%.2lf\t%.2lf\t%.2lf)\n", p, gc[0], gc[1], gc[2]);

                        DMDAVecRestoreArray(mesh->fda, mesh->lCent, &cent);
                    }

                    if(probes->verbose)
                    {
                        PetscPrintf(probes->rakes[r].RAKE_COMM, "   probe %ld closest cell center indices  : (%ld\t%ld\t%ld)\n", p, probes->rakes[r].cells[p][0], probes->rakes[r].cells[p][1], probes->rakes[r].cells[p][2]);
                        PetscPrintf(probes->rakes[r].RAKE_COMM, "   probe %ld is owned by processor        : %ld\n", p, probes->rakes[r].owner[p]);
                        PetscPrintf(probes->rakes[r].RAKE_COMM, "   probe %ld is contained by domain       : %ld\n", p, probes->rakes[r].domainID[p]);
                    }
                }

                PetscPrintf(probes->rakes[r].RAKE_COMM, "\n");
            }

            MPI_Barrier(PETSC_COMM_WORLD);
        }

        PetscPrintf(PETSC_COMM_WORLD, "done\n\n");
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode InitRakeFile(probeRake *rake, const char *fieldName)
{
    PetscInt p;
    char fileName[450];
    sprintf(fileName, "%s/%s", rake->timeName.c_str(), fieldName);
    FILE *f = fopen(fileName, "w");

    if(!f)
    {
        char error[512];
        sprintf(error, "cannot open file %s. Errno = %d (%s)\n", fileName, errno, strerror(errno));
        fatalErrorInFunction("ProbesInitialize",  error);
    }

    for(p=0; p<rake->probesNumber; p++)
    {
        if(rake->domainID[p] != -1)
        {
            PetscReal xp = rake->locations[p][0];
            PetscReal yp = rake->locations[p][1];
            PetscReal zp = rake->locations[p][2];
            fprintf(f, "# Probe %ld (%lf %lf %lf)\n", p, xp, yp, zp);
        }
    }

    fprintf(f, "#\tProbe\t\t\t\t\t\t");

    for(p=0; p<rake->probesNumber; p++)
    {
        if(rake->domainID[p] != -1)
        {
            fprintf(f, "%ld\t\t\t\t\t\t", p);
        }
    }

    fprintf(f, "\n");
    fprintf(f, "#\t Time\n");

    fclose(f);

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode writeProbes(domain_ *domain)
{
    if(domain[0].acquisition->isProbesActive)
    {
        PetscInt r, p;
        rakes  *probes = domain[0].acquisition->probes;
        clock_ *clock  = domain[0].clock;

        for(r=0; r<probes->nRakes; r++)
        {
            // get ptr to this probe rake
            probeRake *rake = &(probes->rakes[r]);

            PetscMPIInt rakeRank;
            MPI_Comm_rank(rake->RAKE_COMM, &rakeRank);

            if(rake->thisRakeControlled)
            {
                PetscReal timeStart    = rake->timeStart;
                PetscReal timeInterval = rake->timeInterval;
                PetscReal epsilon      = 1e-8;

                // check the time and see if must write
                if
                (
                    clock->time >= timeStart && // write only if past acquisition start
                    (
                        // adjustableTime: write only if clock->time is multiple of time interval
                        (
                            rake->intervalType == "adjustableTime" &&
                            mustWrite(clock->time, timeStart, timeInterval)
                        ) ||
                        // timeStep: write every timeInterval iterations
                        (
                            rake->intervalType == "timeStep" &&
                            (clock->it / timeInterval - std::floor(clock->it / timeInterval + epsilon) < 1e-10)
                        )
                    )

                )
                {
                    // initialize local vectors
                    std::vector<Cmpnts> lprobeValuesU;
                    std::vector<Cmpnts> gprobeValuesU;

                    // initialize local vectors
                    std::vector<PetscReal> lprobeValuesT;
                    std::vector<PetscReal> gprobeValuesT;

                    // initialize local vectors 
                    std::vector<PetscReal> lprobeValuesA;
                    std::vector<PetscReal> gprobeValuesA;

                    // initialize local vectors
                    std::vector<PetscReal> lprobeValuesP;
                    std::vector<PetscReal> gprobeValuesP;

                    if(rake->Uflag)
                    {
                        lprobeValuesU.resize(rake->probesNumber);
                        gprobeValuesU.resize(rake->probesNumber);
                    }

                    if(rake->Tflag)
                    {
                        lprobeValuesT.resize(rake->probesNumber);
                        gprobeValuesT.resize(rake->probesNumber);
                    }

                    if(rake->Aflag)
                    {
                        lprobeValuesA.resize(rake->probesNumber);
                        gprobeValuesA.resize(rake->probesNumber);
                    }

                    if(rake->Pflag)
                    {
                        lprobeValuesP.resize(rake->probesNumber);
                        gprobeValuesP.resize(rake->probesNumber);
                    }

                    for(p=0; p<rake->probesNumber; p++)
                    {
                        if(rake->domainID[p] != -1)
                        {
                            mesh_         *mesh = domain[rake->domainID[p]].mesh;
                            DMDALocalInfo info = mesh->info;
                            PetscInt           xs = info.xs, xe = info.xs + info.xm;
                            PetscInt           ys = info.ys, ye = info.ys + info.ym;
                            PetscInt           zs = info.zs, ze = info.zs + info.zm;
                            PetscInt           mx = info.mx, my = info.my, mz = info.mz;

                            PetscInt           i, j, k;
                            PetscInt           lxs, lxe, lys, lye, lzs, lze;

                            Cmpnts             ***cent, point;

                            lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
                            lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
                            lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

                            PetscMPIInt meshRank;
                            MPI_Comm_rank(mesh->MESH_COMM, &meshRank);

                            DMDAVecGetArray(mesh->fda, mesh->lCent, &cent);

                            if(rake->Uflag)
                            {
                                Cmpnts ***ucat;

                                // get u equation
                                ueqn_ *ueqn = domain[rake->domainID[p]].ueqn;

                                DMDAVecGetArray(mesh->fda, ueqn->lUcat, &ucat);

                                if(meshRank == rake->owner[p])
                                {
                                    k = rake->cells[p][0];
                                    j = rake->cells[p][1];
                                    i = rake->cells[p][2];

                                    point.x = rake->locations[p][0];
                                    point.y = rake->locations[p][1];
                                    point.z = rake->locations[p][2];

                                    Cmpnts ucat_p;

                                    // trilinear interpolate
                                    vectorPointLocalVolumeInterpolation
                                    (
                                        mesh,
                                        point.x, point.y, point.z,
                                        i, j, k,
                                        cent, ucat, ucat_p
                                    );

                                    lprobeValuesU[p].x = ucat_p.x;
                                    lprobeValuesU[p].y = ucat_p.y;
                                    lprobeValuesU[p].z = ucat_p.z;
                                }

                                DMDAVecRestoreArray(mesh->fda, ueqn->lUcat, &ucat);
                            }

                            if(rake->Tflag)
                            {
                                PetscReal ***t;

                                // get u equation
                                teqn_ *teqn = domain[rake->domainID[p]].teqn;

                                DMDAVecGetArray(mesh->da, teqn->lTmprt, &t);

                                if(meshRank == rake->owner[p])
                                {
                                    k = rake->cells[p][0];
                                    j = rake->cells[p][1];
                                    i = rake->cells[p][2];

                                    point.x = rake->locations[p][0];
                                    point.y = rake->locations[p][1];
                                    point.z = rake->locations[p][2];

                                    PetscReal t_p;

                                    // trilinear interpolate
                                    scalarPointLocalVolumeInterpolation
                                    (
                                        mesh,
                                        point.x, point.y, point.z,
                                        i, j, k,
                                        cent, t, t_p
                                    );

                                    lprobeValuesT[p] = t_p;
                                }

                                DMDAVecRestoreArray(mesh->da, teqn->lTmprt, &t);
                            }

                            if(rake->Aflag)
                            {
                                PetscReal ***a;

                                // get u equation
                                aeqn_ *aeqn = domain[rake->domainID[p]].aeqn;

                                DMDAVecGetArray(mesh->da, aeqn->lAlpha, &a);

                                if(meshRank == rake->owner[p])
                                {
                                    k = rake->cells[p][0];
                                    j = rake->cells[p][1];
                                    i = rake->cells[p][2];

                                    point.x = rake->locations[p][0];
                                    point.y = rake->locations[p][1];
                                    point.z = rake->locations[p][2];

                                    PetscReal a_p;

                                    // trilinear interpolate
                                    scalarPointLocalVolumeInterpolation
                                    (
                                        mesh,
                                        point.x, point.y, point.z,
                                        i, j, k,
                                        cent, a, a_p
                                    );

                                    lprobeValuesA[p] = a_p;
                                }

                                DMDAVecRestoreArray(mesh->da, aeqn->lAlpha, &a);
                            }

                            if(rake->Pflag)
                            {
                                PetscReal ***lp;

                                // get u equation
                                peqn_ *peqn = domain[rake->domainID[p]].peqn;

                                DMDAVecGetArray(mesh->da, peqn->lP, &lp);

                                if(meshRank == rake->owner[p])
                                {
                                    k = rake->cells[p][0];
                                    j = rake->cells[p][1];
                                    i = rake->cells[p][2];

                                    point.x = rake->locations[p][0];
                                    point.y = rake->locations[p][1];
                                    point.z = rake->locations[p][2];

                                    PetscReal p_p;

                                    // trilinear interpolate
                                    scalarPointLocalVolumeInterpolation
                                    (
                                        mesh,
                                        point.x, point.y, point.z,
                                        i, j, k,
                                        cent, lp, p_p
                                    );

                                    lprobeValuesP[p] = p_p;
                                }

                                DMDAVecRestoreArray(mesh->da, peqn->lP, &lp);
                            }

                            DMDAVecRestoreArray(mesh->fda, mesh->lCent, &cent);
                        }
                    }

                    if(rake->Uflag)
                    {
                        MPI_Reduce(&lprobeValuesU[0], &gprobeValuesU[0], 3*rake->probesNumber, MPIU_REAL, MPIU_SUM, 0, rake->RAKE_COMM);

                        // only master process writes on the file
                        if(!rakeRank)
                        {
                            // write velocity
                            FILE *fu;
                            word fileName = rake->timeName + "/U";
                            fu = fopen(fileName.c_str(), "a");

                            fprintf(fu, "\t %.3lf\t\t\t\t\t\t", clock->time);
                            for(p=0; p<rake->probesNumber; p++)
                            {
                                if(rake->domainID[p] != -1)
                                {
                                    fprintf(fu, "(%.10lf  %.10lf  %.10lf)\t\t", gprobeValuesU[p].x, gprobeValuesU[p].y, gprobeValuesU[p].z);
                                }
                            }
                            fprintf(fu, "\n");
                            fclose(fu);
                        }
                    }

                    if(rake->Tflag)
                    {
                        MPI_Reduce(&lprobeValuesT[0], &gprobeValuesT[0], rake->probesNumber, MPIU_REAL, MPIU_SUM, 0, rake->RAKE_COMM);

                        // only master process writes on the file
                        if(!rakeRank)
                        {
                            // write velocity
                            FILE *ft;
                            word fileName = rake->timeName + "/T";
                            ft = fopen(fileName.c_str(), "a");

                            fprintf(ft, "\t %.3lf\t\t\t\t\t\t", clock->time);
                            for(p=0; p<rake->probesNumber; p++)
                            {
                                if(rake->domainID[p] != -1)
                                {
                                    fprintf(ft, "%.10lf\t\t", gprobeValuesT[p]);
                                }
                            }
                            fprintf(ft, "\n");
                            fclose(ft);
                        }
                    }

                    if(rake->Aflag)
                    {
                        MPI_Reduce(&lprobeValuesA[0], &gprobeValuesA[0], rake->probesNumber, MPIU_REAL, MPIU_SUM, 0, rake->RAKE_COMM);

                        // only master process writes on the file
                        if(!rakeRank)
                        {
                            // write velocity
                            FILE *ft;
                            word fileName = rake->timeName + "/AlphaWater";
                            ft = fopen(fileName.c_str(), "a");

                            fprintf(ft, "\t %.3lf\t\t\t\t\t\t", clock->time);
                            for(p=0; p<rake->probesNumber; p++)
                            {
                                if(rake->domainID[p] != -1)
                                {
                                    fprintf(ft, "%.10lf\t\t", gprobeValuesA[p]);
                                }
                            }
                            fprintf(ft, "\n");
                            fclose(ft);
                        }
                    }

                    if(rake->Pflag)
                    {
                        MPI_Reduce(&lprobeValuesP[0], &gprobeValuesP[0], rake->probesNumber, MPIU_REAL, MPIU_SUM, 0, rake->RAKE_COMM);

                        // only master process writes on the file
                        if(!rakeRank)
                        {
                            // write velocity
                            FILE *ft;
                            word fileName = rake->timeName + "/p";
                            ft = fopen(fileName.c_str(), "a");

                            fprintf(ft, "\t %.3lf\t\t\t\t\t\t", clock->time);
                            for(p=0; p<rake->probesNumber; p++)
                            {
                                if(rake->domainID[p] != -1)
                                {
                                    fprintf(ft, "%.10lf\t\t", gprobeValuesP[p]);
                                }
                            }
                            fprintf(ft, "\n");
                            fclose(ft);
                        }
                    }

                    std::vector<Cmpnts> ().swap(lprobeValuesU);
                    std::vector<Cmpnts> ().swap(gprobeValuesU);

                    std::vector<PetscReal> ().swap(lprobeValuesT);
                    std::vector<PetscReal> ().swap(gprobeValuesT);

                    std::vector<PetscReal> ().swap(lprobeValuesA);
                    std::vector<PetscReal> ().swap(gprobeValuesA);

                    std::vector<PetscReal> ().swap(lprobeValuesP);
                    std::vector<PetscReal> ().swap(gprobeValuesP);
                }
            }
        }
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode computeQCritIO(acquisition_ *acquisition)
{
    mesh_         *mesh = acquisition->access->mesh;
    ueqn_         *ueqn = acquisition->access->ueqn;
    DM            da = mesh->da, fda = mesh->fda;
    DMDALocalInfo info = mesh->info;
    PetscInt      xs = info.xs, xe = info.xs + info.xm;
    PetscInt      ys = info.ys, ye = info.ys + info.ym;
    PetscInt      zs = info.zs, ze = info.zs + info.zm;
    PetscInt      mx = info.mx, my = info.my, mz = info.mz;

    PetscInt      i, j, k;
    PetscInt      lxs, lxe, lys, lye, lzs, lze;

    Cmpnts        ***ucat;
    Cmpnts        ***csi, ***eta, ***zet;
    PetscReal     ***nvert, ***meshTag, ***aj, ***q, ***ocode;

    lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
    lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
    lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;


    DMDAVecGetArray(fda, ueqn->lUcat,  &ucat);
    DMDAVecGetArray(fda, mesh->lCsi, &csi);
    DMDAVecGetArray(fda, mesh->lEta, &eta);
    DMDAVecGetArray(fda, mesh->lZet, &zet);
    DMDAVecGetArray(da, mesh->lNvert, &nvert);
    DMDAVecGetArray(da, mesh->lmeshTag, &meshTag);
    DMDAVecGetArray(da, mesh->lAj, &aj);
    DMDAVecGetArray(da, acquisition->fields->Q, &q);

    for (k=lzs; k<lze; k++)
    for (j=lys; j<lye; j++)
    for (i=lxs; i<lxe; i++)
    {
        if( isIBMSolidCell(k, j, i, nvert) || isZeroedCell(k, j, i, meshTag))
        {
            continue;
        }

        PetscReal ajc = aj[k][j][i];
        PetscReal csi0 = csi[k][j][i].x, csi1 = csi[k][j][i].y, csi2 = csi[k][j][i].z;
        PetscReal eta0 = eta[k][j][i].x, eta1 = eta[k][j][i].y, eta2 = eta[k][j][i].z;
        PetscReal zet0 = zet[k][j][i].x, zet1 = zet[k][j][i].y, zet2 = zet[k][j][i].z;
        PetscReal dudc, dvdc, dwdc, dude, dvde, dwde, dudz, dvdz, dwdz;
        PetscReal du_dx, du_dy, du_dz, dv_dx, dv_dy, dv_dz, dw_dx, dw_dy, dw_dz;

        Compute_du_center
        (
            mesh, i, j, k,
            mx, my, mz,
            ucat, nvert, meshTag, 
            &dudc, &dvdc, &dwdc,
            &dude, &dvde, &dwde,
            &dudz, &dvdz, &dwdz
        );

        Compute_du_dxyz
        (
            mesh,
            csi0, csi1, csi2,
            eta0, eta1, eta2,
            zet0, zet1, zet2,
            ajc,
            dudc, dvdc, dwdc,
            dude, dvde, dwde,
            dudz, dvdz, dwdz,
            &du_dx, &dv_dx, &dw_dx,
            &du_dy, &dv_dy, &dw_dy,
            &du_dz, &dv_dz, &dw_dz
        );

        PetscReal w11 = 0;
        PetscReal w12 = 0.5*(du_dy - dv_dx);
        PetscReal w13 = 0.5*(du_dz - dw_dx);
        PetscReal w21 = -w12;
        PetscReal w22 = 0.;
        PetscReal w23 = 0.5*(dv_dz - dw_dy);
        PetscReal w31 = -w13;
        PetscReal w32 = -w23;
        PetscReal w33 = 0.;

        q[k][j][i]
        =
        w11*w11 + w12*w12 + w13*w13 +
        w21*w21 + w22*w22 + w23*w23 +
        w31*w31 + w32*w32 + w33*w33;
    }

    DMDAVecRestoreArray(fda, ueqn->lUcat,  &ucat);
    DMDAVecRestoreArray(fda, mesh->lCsi, &csi);
    DMDAVecRestoreArray(fda, mesh->lEta, &eta);
    DMDAVecRestoreArray(fda, mesh->lZet, &zet);
    DMDAVecRestoreArray(da, mesh->lNvert, &nvert);
    DMDAVecRestoreArray(da, mesh->lmeshTag, &meshTag);
    DMDAVecRestoreArray(da, mesh->lAj, &aj);
    DMDAVecRestoreArray(da, acquisition->fields->Q, &q);

    MPI_Barrier ( mesh->MESH_COMM );

    return 0;
}
//***************************************************************************************************************//
PetscErrorCode computeVgtSecondInvariantIO(acquisition_ *acquisition)
{
    mesh_         *mesh = acquisition->access->mesh;
    ueqn_         *ueqn = acquisition->access->ueqn;
    DM            da = mesh->da, fda = mesh->fda;
    DMDALocalInfo info = mesh->info;
    PetscInt      xs = info.xs, xe = info.xs + info.xm;
    PetscInt      ys = info.ys, ye = info.ys + info.ym;
    PetscInt      zs = info.zs, ze = info.zs + info.zm;
    PetscInt      mx = info.mx, my = info.my, mz = info.mz;

    PetscInt      i, j, k;
    PetscInt      lxs, lxe, lys, lye, lzs, lze;

    Cmpnts        ***ucat;
    Cmpnts        ***csi, ***eta, ***zet;
    PetscReal     ***nvert, ***meshTag, ***aj, ***qg, ***ocode;

    lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
    lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
    lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

    DMDAVecGetArray(fda, ueqn->lUcat,  &ucat);
    DMDAVecGetArray(fda, mesh->lCsi, &csi);
    DMDAVecGetArray(fda, mesh->lEta, &eta);
    DMDAVecGetArray(fda, mesh->lZet, &zet);
    DMDAVecGetArray(da, mesh->lNvert, &nvert);
    DMDAVecGetArray(da, mesh->lmeshTag, &meshTag);
    DMDAVecGetArray(da, mesh->lAj, &aj);
    DMDAVecGetArray(da, acquisition->fields->Qg, &qg);

    for (k=lzs; k<lze; k++)
    for (j=lys; j<lye; j++)
    for (i=lxs; i<lxe; i++)
    {
        if( isIBMSolidCell(k, j, i, nvert) || isZeroedCell(k, j, i, meshTag))
        {
            continue;
        }

        PetscReal ajc = aj[k][j][i];
        PetscReal csi0 = csi[k][j][i].x, csi1 = csi[k][j][i].y, csi2 = csi[k][j][i].z;
        PetscReal eta0 = eta[k][j][i].x, eta1 = eta[k][j][i].y, eta2 = eta[k][j][i].z;
        PetscReal zet0 = zet[k][j][i].x, zet1 = zet[k][j][i].y, zet2 = zet[k][j][i].z;
        PetscReal dudc, dvdc, dwdc, dude, dvde, dwde, dudz, dvdz, dwdz;
        PetscReal du_dx, du_dy, du_dz, dv_dx, dv_dy, dv_dz, dw_dx, dw_dy, dw_dz;

        Compute_du_center
        (
            mesh, i, j, k,
            mx, my, mz,
            ucat, nvert, meshTag, 
            &dudc, &dvdc, &dwdc,
            &dude, &dvde, &dwde,
            &dudz, &dvdz, &dwdz
        );

        Compute_du_dxyz
        (
            mesh,
            csi0, csi1, csi2,
            eta0, eta1, eta2,
            zet0, zet1, zet2,
            ajc,
            dudc, dvdc, dwdc,
            dude, dvde, dwde,
            dudz, dvdz, dwdz,
            &du_dx, &dv_dx, &dw_dx,
            &du_dy, &dv_dy, &dw_dy,
            &du_dz, &dv_dz, &dw_dz
        );

        Tensor VGT, S, R; 
        zeroTensor(&VGT);
        zeroTensor(&S);
        zeroTensor(&R);

        VGT.xx = du_dx; VGT.xy = du_dy; VGT.xz = du_dz;
        VGT.yx = dv_dx; VGT.yy = dv_dy; VGT.yz = dv_dz;
        VGT.zx = dw_dx; VGT.zy = dw_dy; VGT.zz = dw_dz;

        S = symm(VGT);                  //strain-rate
        R = skewsymm(VGT);              //rotation-rate

        PetscReal Snorm = frobeniusNorm(S);
        PetscReal Rnorm = frobeniusNorm(R);

        qg[k][j][i] = 0.5 * (PetscPowReal(Rnorm, 2.0) - PetscPowReal(Snorm, 2.0));
    }

    DMDAVecRestoreArray(fda, ueqn->lUcat,  &ucat);
    DMDAVecRestoreArray(fda, mesh->lCsi, &csi);
    DMDAVecRestoreArray(fda, mesh->lEta, &eta);
    DMDAVecRestoreArray(fda, mesh->lZet, &zet);
    DMDAVecRestoreArray(da, mesh->lNvert, &nvert);
    DMDAVecRestoreArray(da, mesh->lmeshTag, &meshTag);
    DMDAVecRestoreArray(da, mesh->lAj, &aj);
    DMDAVecRestoreArray(da, acquisition->fields->Qg, &qg);

    MPI_Barrier ( mesh->MESH_COMM );

    return 0;
}

//***************************************************************************************************************//
PetscErrorCode computeVgtThirdInvariantIO(acquisition_ *acquisition)
{
    mesh_         *mesh = acquisition->access->mesh;
    ueqn_         *ueqn = acquisition->access->ueqn;
    DM            da = mesh->da, fda = mesh->fda;
    DMDALocalInfo info = mesh->info;
    PetscInt      xs = info.xs, xe = info.xs + info.xm;
    PetscInt      ys = info.ys, ye = info.ys + info.ym;
    PetscInt      zs = info.zs, ze = info.zs + info.zm;
    PetscInt      mx = info.mx, my = info.my, mz = info.mz;

    PetscInt      i, j, k;
    PetscInt      lxs, lxe, lys, lye, lzs, lze;

    Cmpnts        ***ucat;
    Cmpnts        ***csi, ***eta, ***zet;
    PetscReal     ***nvert, ***meshTag, ***aj, ***rg, ***ocode;

    lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
    lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
    lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

    DMDAVecGetArray(fda, ueqn->lUcat,  &ucat);
    DMDAVecGetArray(fda, mesh->lCsi, &csi);
    DMDAVecGetArray(fda, mesh->lEta, &eta);
    DMDAVecGetArray(fda, mesh->lZet, &zet);
    DMDAVecGetArray(da, mesh->lNvert, &nvert);
    DMDAVecGetArray(da, mesh->lmeshTag, &meshTag);
    DMDAVecGetArray(da, mesh->lAj, &aj);
    DMDAVecGetArray(da, acquisition->fields->Rg, &rg);

    for (k=lzs; k<lze; k++)
    for (j=lys; j<lye; j++)
    for (i=lxs; i<lxe; i++)
    {
        if( isIBMSolidCell(k, j, i, nvert) || isZeroedCell(k, j, i, meshTag))
        {
            continue;
        }

        PetscReal ajc = aj[k][j][i];
        PetscReal csi0 = csi[k][j][i].x, csi1 = csi[k][j][i].y, csi2 = csi[k][j][i].z;
        PetscReal eta0 = eta[k][j][i].x, eta1 = eta[k][j][i].y, eta2 = eta[k][j][i].z;
        PetscReal zet0 = zet[k][j][i].x, zet1 = zet[k][j][i].y, zet2 = zet[k][j][i].z;
        PetscReal dudc, dvdc, dwdc, dude, dvde, dwde, dudz, dvdz, dwdz;
        PetscReal du_dx, du_dy, du_dz, dv_dx, dv_dy, dv_dz, dw_dx, dw_dy, dw_dz;

        Compute_du_center
        (
            mesh, i, j, k,
            mx, my, mz,
            ucat, nvert, meshTag, 
            &dudc, &dvdc, &dwdc,
            &dude, &dvde, &dwde,
            &dudz, &dvdz, &dwdz
        );

        Compute_du_dxyz
        (
            mesh,
            csi0, csi1, csi2,
            eta0, eta1, eta2,
            zet0, zet1, zet2,
            ajc,
            dudc, dvdc, dwdc,
            dude, dvde, dwde,
            dudz, dvdz, dwdz,
            &du_dx, &dv_dx, &dw_dx,
            &du_dy, &dv_dy, &dw_dy,
            &du_dz, &dv_dz, &dw_dz
        );

        Tensor VGT;
        zeroTensor(&VGT);

        VGT.xx = du_dx; VGT.xy = du_dy; VGT.xz = du_dz;
        VGT.yx = dv_dx; VGT.yy = dv_dy; VGT.yz = dv_dz;
        VGT.zx = dw_dx; VGT.zy = dw_dy; VGT.zz = dw_dz;
        
        Cmpnts omega;

        omega = vorticity(VGT);
        
        Tensor S = symm(VGT);

        Tensor SxS = multTensor(S,S);

        PetscReal term1 = doubleContract(S,SxS);

        Cmpnts Sow = multTensorVector(S, omega);

        PetscReal term2 = nDot(omega, Sow);

        //davidson book: An Introduction for Scientists and Engineers
        PetscReal temp = -(1.0/3.0) * ( term1 + (3.0/4.0)*term2 );
        
        //or some authors use -ve sign with third invariant.
        //PetscReal temp = -computeThirdInvariant(VGT); 
    
        rg[k][j][i] = temp;
    }

    DMDAVecRestoreArray(fda, ueqn->lUcat,  &ucat);
    DMDAVecRestoreArray(fda, mesh->lCsi, &csi);
    DMDAVecRestoreArray(fda, mesh->lEta, &eta);
    DMDAVecRestoreArray(fda, mesh->lZet, &zet);
    DMDAVecRestoreArray(da, mesh->lNvert, &nvert);
    DMDAVecRestoreArray(da, mesh->lmeshTag, &meshTag);
    DMDAVecRestoreArray(da, mesh->lAj, &aj);
    DMDAVecRestoreArray(da, acquisition->fields->Rg, &rg);

    MPI_Barrier ( mesh->MESH_COMM );

    return 0;
}
//***************************************************************************************************************
PetscErrorCode computeStrainRateSecondInvariantIO(acquisition_ *acquisition)
{
    mesh_         *mesh = acquisition->access->mesh;
    ueqn_         *ueqn = acquisition->access->ueqn;
    DM            da = mesh->da, fda = mesh->fda;
    DMDALocalInfo info = mesh->info;
    PetscInt      xs = info.xs, xe = info.xs + info.xm;
    PetscInt      ys = info.ys, ye = info.ys + info.ym;
    PetscInt      zs = info.zs, ze = info.zs + info.zm;
    PetscInt      mx = info.mx, my = info.my, mz = info.mz;

    PetscInt      i, j, k;
    PetscInt      lxs, lxe, lys, lye, lzs, lze;

    Cmpnts        ***ucat;
    Cmpnts        ***csi, ***eta, ***zet;
    PetscReal     ***nvert, ***meshTag, ***aj, ***qs, ***ocode;

    lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
    lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
    lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

    DMDAVecGetArray(fda, ueqn->lUcat,  &ucat);
    DMDAVecGetArray(fda, mesh->lCsi, &csi);
    DMDAVecGetArray(fda, mesh->lEta, &eta);
    DMDAVecGetArray(fda, mesh->lZet, &zet);
    DMDAVecGetArray(da, mesh->lNvert, &nvert);
    DMDAVecGetArray(da, mesh->lmeshTag, &meshTag);
    DMDAVecGetArray(da, mesh->lAj, &aj);
    DMDAVecGetArray(da, acquisition->fields->Qs, &qs);

    for (k=lzs; k<lze; k++)
    for (j=lys; j<lye; j++)
    for (i=lxs; i<lxe; i++)
    {
        if( isIBMSolidCell(k, j, i, nvert) || isZeroedCell(k, j, i, meshTag))
        {
            continue;
        }

        PetscReal ajc = aj[k][j][i];
        PetscReal csi0 = csi[k][j][i].x, csi1 = csi[k][j][i].y, csi2 = csi[k][j][i].z;
        PetscReal eta0 = eta[k][j][i].x, eta1 = eta[k][j][i].y, eta2 = eta[k][j][i].z;
        PetscReal zet0 = zet[k][j][i].x, zet1 = zet[k][j][i].y, zet2 = zet[k][j][i].z;
        PetscReal dudc, dvdc, dwdc, dude, dvde, dwde, dudz, dvdz, dwdz;
        PetscReal du_dx, du_dy, du_dz, dv_dx, dv_dy, dv_dz, dw_dx, dw_dy, dw_dz;

        Compute_du_center
        (
            mesh, i, j, k,
            mx, my, mz,
            ucat, nvert, meshTag, 
            &dudc, &dvdc, &dwdc,
            &dude, &dvde, &dwde,
            &dudz, &dvdz, &dwdz
        );

        Compute_du_dxyz
        (
            mesh,
            csi0, csi1, csi2,
            eta0, eta1, eta2,
            zet0, zet1, zet2,
            ajc,
            dudc, dvdc, dwdc,
            dude, dvde, dwde,
            dudz, dvdz, dwdz,
            &du_dx, &dv_dx, &dw_dx,
            &du_dy, &dv_dy, &dw_dy,
            &du_dz, &dv_dz, &dw_dz
        );

        Tensor VGT, S;
        zeroTensor(&VGT);
        zeroTensor(&S);

        VGT.xx = du_dx; VGT.xy = du_dy; VGT.xz = du_dz;
        VGT.yx = dv_dx; VGT.yy = dv_dy; VGT.yz = dv_dz;
        VGT.zx = dw_dx; VGT.zy = dw_dy; VGT.zz = dw_dz;
    
        S = symm(VGT);
        
        PetscReal temp = -0.5 * tensorInnerProduct(S);
        
        qs[k][j][i] = temp;
    }

    DMDAVecRestoreArray(fda, ueqn->lUcat,  &ucat);
    DMDAVecRestoreArray(fda, mesh->lCsi, &csi);
    DMDAVecRestoreArray(fda, mesh->lEta, &eta);
    DMDAVecRestoreArray(fda, mesh->lZet, &zet);
    DMDAVecRestoreArray(da, mesh->lNvert, &nvert);
    DMDAVecRestoreArray(da, mesh->lmeshTag, &meshTag);
    DMDAVecRestoreArray(da, mesh->lAj, &aj);
    DMDAVecRestoreArray(da, acquisition->fields->Qs, &qs);

    MPI_Barrier ( mesh->MESH_COMM );

    return 0;
}
//***************************************************************************************************************
PetscErrorCode computeStrainRateThirdInvariantIO(acquisition_ *acquisition)
{
    mesh_         *mesh = acquisition->access->mesh;
    ueqn_         *ueqn = acquisition->access->ueqn;
    DM            da = mesh->da, fda = mesh->fda;
    DMDALocalInfo info = mesh->info;
    PetscInt      xs = info.xs, xe = info.xs + info.xm;
    PetscInt      ys = info.ys, ye = info.ys + info.ym;
    PetscInt      zs = info.zs, ze = info.zs + info.zm;
    PetscInt      mx = info.mx, my = info.my, mz = info.mz;

    PetscInt      i, j, k;
    PetscInt      lxs, lxe, lys, lye, lzs, lze;

    Cmpnts        ***ucat;
    Cmpnts        ***csi, ***eta, ***zet;
    PetscReal     ***nvert, ***meshTag, ***aj, ***rs, ***ocode;

    lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
    lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
    lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

    DMDAVecGetArray(fda, ueqn->lUcat,  &ucat);
    DMDAVecGetArray(fda, mesh->lCsi, &csi);
    DMDAVecGetArray(fda, mesh->lEta, &eta);
    DMDAVecGetArray(fda, mesh->lZet, &zet);
    DMDAVecGetArray(da, mesh->lNvert, &nvert);
    DMDAVecGetArray(da, mesh->lmeshTag, &meshTag);
    DMDAVecGetArray(da, mesh->lAj, &aj);
    DMDAVecGetArray(da, acquisition->fields->Rs, &rs);

    for (k=lzs; k<lze; k++)
    for (j=lys; j<lye; j++)
    for (i=lxs; i<lxe; i++)
    {
        if( isIBMSolidCell(k, j, i, nvert) || isZeroedCell(k, j, i, meshTag))
        {
            continue;
        }

        PetscReal ajc = aj[k][j][i];
        PetscReal csi0 = csi[k][j][i].x, csi1 = csi[k][j][i].y, csi2 = csi[k][j][i].z;
        PetscReal eta0 = eta[k][j][i].x, eta1 = eta[k][j][i].y, eta2 = eta[k][j][i].z;
        PetscReal zet0 = zet[k][j][i].x, zet1 = zet[k][j][i].y, zet2 = zet[k][j][i].z;
        PetscReal dudc, dvdc, dwdc, dude, dvde, dwde, dudz, dvdz, dwdz;
        PetscReal du_dx, du_dy, du_dz, dv_dx, dv_dy, dv_dz, dw_dx, dw_dy, dw_dz;

        Compute_du_center
        (
            mesh, i, j, k,
            mx, my, mz,
            ucat, nvert, meshTag, 
            &dudc, &dvdc, &dwdc,
            &dude, &dvde, &dwde,
            &dudz, &dvdz, &dwdz
        );

        Compute_du_dxyz
        (
            mesh,
            csi0, csi1, csi2,
            eta0, eta1, eta2,
            zet0, zet1, zet2,
            ajc,
            dudc, dvdc, dwdc,
            dude, dvde, dwde,
            dudz, dvdz, dwdz,
            &du_dx, &dv_dx, &dw_dx,
            &du_dy, &dv_dy, &dw_dy,
            &du_dz, &dv_dz, &dw_dz
        );

        Tensor VGT;
        zeroTensor(&VGT);

        VGT.xx = du_dx; VGT.xy = du_dy; VGT.xz = du_dz;
        VGT.yx = dv_dx; VGT.yy = dv_dy; VGT.yz = dv_dz;
        VGT.zx = dw_dx; VGT.zy = dw_dy; VGT.zz = dw_dz;
    
        Tensor S = symm(VGT);
        
        Tensor S2 = multTensor(S, S);

        Tensor S3 = multTensor(S2, S);
       
        PetscReal traceS3 = trace(S3);
        
        PetscReal temp = -(1.0 / 3.0) * traceS3;
        
        rs[k][j][i] = temp;
    }

    DMDAVecRestoreArray(fda, ueqn->lUcat,  &ucat);
    DMDAVecRestoreArray(fda, mesh->lCsi, &csi);
    DMDAVecRestoreArray(fda, mesh->lEta, &eta);
    DMDAVecRestoreArray(fda, mesh->lZet, &zet);
    DMDAVecRestoreArray(da, mesh->lNvert, &nvert);
    DMDAVecRestoreArray(da, mesh->lmeshTag, &meshTag);
    DMDAVecRestoreArray(da, mesh->lAj, &aj);
    DMDAVecRestoreArray(da, acquisition->fields->Rs, &rs);

    MPI_Barrier ( mesh->MESH_COMM );

    return 0;
}
//**********************************************************************************************************
PetscErrorCode computeQrIO(acquisition_ *acquisition)
{
    mesh_         *mesh = acquisition->access->mesh;
    ueqn_         *ueqn = acquisition->access->ueqn;
    DM            da = mesh->da, fda = mesh->fda;
    DMDALocalInfo info = mesh->info;
    PetscInt      xs = info.xs, xe = info.xs + info.xm;
    PetscInt      ys = info.ys, ye = info.ys + info.ym;
    PetscInt      zs = info.zs, ze = info.zs + info.zm;
    PetscInt      mx = info.mx, my = info.my, mz = info.mz;

    PetscInt      i, j, k;
    PetscInt      lxs, lxe, lys, lye, lzs, lze;

    Cmpnts        ***ucat;
    Cmpnts        ***csi, ***eta, ***zet;
    PetscReal     ***nvert, ***meshTag, ***aj, ***qr, ***ocode;

    lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
    lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
    lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

    DMDAVecGetArray(fda, ueqn->lUcat,  &ucat);
    DMDAVecGetArray(fda, mesh->lCsi, &csi);
    DMDAVecGetArray(fda, mesh->lEta, &eta);
    DMDAVecGetArray(fda, mesh->lZet, &zet);
    DMDAVecGetArray(da, mesh->lNvert, &nvert);
    DMDAVecGetArray(da, mesh->lmeshTag, &meshTag);
    DMDAVecGetArray(da, mesh->lAj, &aj);
    DMDAVecGetArray(da, acquisition->fields->Qr, &qr);

    for (k=lzs; k<lze; k++)
    for (j=lys; j<lye; j++)
    for (i=lxs; i<lxe; i++)
    {
        if( isIBMSolidCell(k, j, i, nvert) || isZeroedCell(k, j, i, meshTag))
        {
            continue;
        }

        PetscReal ajc = aj[k][j][i];
        PetscReal csi0 = csi[k][j][i].x, csi1 = csi[k][j][i].y, csi2 = csi[k][j][i].z;
        PetscReal eta0 = eta[k][j][i].x, eta1 = eta[k][j][i].y, eta2 = eta[k][j][i].z;
        PetscReal zet0 = zet[k][j][i].x, zet1 = zet[k][j][i].y, zet2 = zet[k][j][i].z;
        PetscReal dudc, dvdc, dwdc, dude, dvde, dwde, dudz, dvdz, dwdz;
        PetscReal du_dx, du_dy, du_dz, dv_dx, dv_dy, dv_dz, dw_dx, dw_dy, dw_dz;

        Compute_du_center
        (
            mesh, i, j, k,
            mx, my, mz,
            ucat, nvert, meshTag, 
            &dudc, &dvdc, &dwdc,
            &dude, &dvde, &dwde,
            &dudz, &dvdz, &dwdz
        );

        Compute_du_dxyz
        (
            mesh,
            csi0, csi1, csi2,
            eta0, eta1, eta2,
            zet0, zet1, zet2,
            ajc,
            dudc, dvdc, dwdc,
            dude, dvde, dwde,
            dudz, dvdz, dwdz,
            &du_dx, &dv_dx, &dw_dx,
            &du_dy, &dv_dy, &dw_dy,
            &du_dz, &dv_dz, &dw_dz
        );

        Tensor VGT, R;
        zeroTensor(&VGT);
        zeroTensor(&R);

        VGT.xx = du_dx; VGT.xy = du_dy; VGT.xz = du_dz;
        VGT.yx = dv_dx; VGT.yy = dv_dy; VGT.yz = dv_dz;
        VGT.zx = dw_dx; VGT.zy = dw_dy; VGT.zz = dw_dz;
    
        R = skewsymm(VGT);
        
        PetscReal temp = 0.5 * tensorInnerProduct(R);
        
        qr[k][j][i] = temp;
    }

    DMDAVecRestoreArray(fda, ueqn->lUcat,  &ucat);
    DMDAVecRestoreArray(fda, mesh->lCsi, &csi);
    DMDAVecRestoreArray(fda, mesh->lEta, &eta);
    DMDAVecRestoreArray(fda, mesh->lZet, &zet);
    DMDAVecRestoreArray(da, mesh->lNvert, &nvert);
    DMDAVecRestoreArray(da, mesh->lmeshTag, &meshTag);
    DMDAVecRestoreArray(da, mesh->lAj, &aj);
    DMDAVecRestoreArray(da, acquisition->fields->Qr, &qr);

    MPI_Barrier ( mesh->MESH_COMM );

    return 0;
}

//***************************************************************************************************************//

PetscErrorCode computeCoriolisIO(acquisition_ *acquisition)
{
    mesh_         *mesh = acquisition->access->mesh;
    ueqn_         *ueqn = acquisition->access->ueqn;
    DM            da = mesh->da, fda = mesh->fda;
    DMDALocalInfo info = mesh->info;
    PetscInt      xs = info.xs, xe = info.xs + info.xm;
    PetscInt      ys = info.ys, ye = info.ys + info.ym;
    PetscInt      zs = info.zs, ze = info.zs + info.zm;
    PetscInt      mx = info.mx, my = info.my, mz = info.mz;

    PetscInt      i, j, k;
    PetscInt      lxs, lxe, lys, lye, lzs, lze;

    Cmpnts        ***source, ***ucat, ***cent;
    Cmpnts        ***csi, ***eta, ***zet;
    PetscReal     ***nvert, ***meshTag;

    PetscReal     fc = ueqn->access->abl->fc; // coriolis parameter / 2

    lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
    lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
    lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

    VecSet(acquisition->fields->Coriolis, 0.);

    DMDAVecGetArray(fda, mesh->lCsi,  &csi);
    DMDAVecGetArray(fda, mesh->lEta,  &eta);
    DMDAVecGetArray(fda, mesh->lZet,  &zet);
    DMDAVecGetArray(da,  mesh->lNvert,&nvert);
    DMDAVecGetArray(da,  mesh->lmeshTag,&meshTag);
    DMDAVecGetArray(fda, mesh->lCent, &cent);

    DMDAVecGetArray(fda, acquisition->fields->Coriolis,  &source);
    DMDAVecGetArray(fda, ueqn->lUcat, &ucat);

    for (k=lzs; k<lze; k++)
    {
        for (j=lys; j<lye; j++)
        {
            for (i=lxs; i<lxe; i++)
            {
                if
                (
                    isFluidCell(k, j, i, nvert) && isCalculatedCell(k, j, i, meshTag)
                )
                {
                    source[k][j][i].x
                    +=
                    (
                        -2.0 *
                        (
                            - fc * ucat[k][j][i].y * csi[k][j][i].x +
                              fc * ucat[k][j][i].x * csi[k][j][i].y
                        )
                    );

                    source[k][j][i].y
                    +=
                    (
                        -2.0 *
                        (
                          - fc * ucat[k][j][i].y * eta[k][j][i].x +
                            fc * ucat[k][j][i].x * eta[k][j][i].y
                        )
                    );

                    source[k][j][i].z
                    +=
                    (
                        -2.0 *
                        (
                          - fc * ucat[k][j][i].y * zet[k][j][i].x +
                            fc * ucat[k][j][i].x * zet[k][j][i].y
                        )
                    );
                }
            }
        }
    }

    DMDAVecRestoreArray(fda, mesh->lCsi,  &csi);
    DMDAVecRestoreArray(fda, mesh->lEta,  &eta);
    DMDAVecRestoreArray(fda, mesh->lZet,  &zet);
    DMDAVecRestoreArray(da,  mesh->lNvert,&nvert);
    DMDAVecRestoreArray(da,  mesh->lmeshTag,&meshTag);
    DMDAVecRestoreArray(fda, mesh->lCent, &cent);

    DMDAVecRestoreArray(fda, acquisition->fields->Coriolis,  &source);
    DMDAVecRestoreArray(fda, ueqn->lUcat, &ucat);

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode computeDrivingSourceIO(acquisition_ *acquisition)
{
    mesh_         *mesh = acquisition->access->mesh;
    ueqn_         *ueqn = acquisition->access->ueqn;
    DM            da = mesh->da, fda = mesh->fda;
    DMDALocalInfo info = mesh->info;
    PetscInt      xs = info.xs, xe = info.xs + info.xm;
    PetscInt      ys = info.ys, ye = info.ys + info.ym;
    PetscInt      zs = info.zs, ze = info.zs + info.zm;
    PetscInt      mx = info.mx, my = info.my, mz = info.mz;

    PetscInt      i, j, k;
    PetscInt      lxs, lxe, lys, lye, lzs, lze;

    Cmpnts        ***source, ***sourceu, ***ucat, ***cent;
    Cmpnts        ***csi, ***eta, ***zet;
    PetscReal     ***nvert, ***meshTag;

    lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
    lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
    lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

    VecSet(acquisition->fields->Driving, 0.);

    DMDAVecGetArray(fda, mesh->lCsi,  &csi);
    DMDAVecGetArray(fda, mesh->lEta,  &eta);
    DMDAVecGetArray(fda, mesh->lZet,  &zet);
    DMDAVecGetArray(da,  mesh->lNvert,&nvert);
    DMDAVecGetArray(da,  mesh->lmeshTag,&meshTag);
    DMDAVecGetArray(fda, mesh->lCent, &cent);

    DMDAVecGetArray(fda, acquisition->fields->Driving,  &source);
    DMDAVecGetArray(fda, ueqn->lUcat, &ucat);
    DMDAVecGetArray(fda, ueqn->sourceU, &sourceu);

    for (k=lzs; k<lze; k++)
    {
        for (j=lys; j<lye; j++)
        {
            for (i=lxs; i<lxe; i++)
            {
                if
                (
                    isFluidCell(k, j, i, nvert) && isCalculatedCell(k, j, i, meshTag)
                )
                {
                    source[k][j][i].x
                    +=
                    (
                        sourceu[k][j][i].x * csi[k][j][i].x +
                        sourceu[k][j][i].y * csi[k][j][i].y +
                        sourceu[k][j][i].z * csi[k][j][i].z
                    );


                    source[k][j][i].y
                    +=
                    (
                        sourceu[k][j][i].x * eta[k][j][i].x +
                        sourceu[k][j][i].y * eta[k][j][i].y +
                        sourceu[k][j][i].z * eta[k][j][i].z
                    );


                    source[k][j][i].z
                    +=
                    (
                        sourceu[k][j][i].x * zet[k][j][i].x +
                        sourceu[k][j][i].y * zet[k][j][i].y +
                        sourceu[k][j][i].z * zet[k][j][i].z
                    );

                }
            }
        }
    }

    DMDAVecRestoreArray(fda, mesh->lCsi,  &csi);
    DMDAVecRestoreArray(fda, mesh->lEta,  &eta);
    DMDAVecRestoreArray(fda, mesh->lZet,  &zet);
    DMDAVecRestoreArray(da,  mesh->lNvert,&nvert);
    DMDAVecRestoreArray(da,  mesh->lmeshTag,&meshTag);
    DMDAVecRestoreArray(fda, mesh->lCent, &cent);

    DMDAVecRestoreArray(fda, acquisition->fields->Driving,  &source);
    DMDAVecRestoreArray(fda, ueqn->lUcat, &ucat);
    DMDAVecRestoreArray(fda, ueqn->sourceU, &sourceu);

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode computeXDampingIO(acquisition_ *acquisition)
{
    abl_          *abl  = acquisition->access->abl;
    mesh_         *mesh = acquisition->access->mesh;
    ueqn_         *ueqn = acquisition->access->ueqn;
    DM            da   = mesh->da, fda = mesh->fda;
    DMDALocalInfo info = mesh->info;
    PetscInt      xs   = info.xs, xe = info.xs + info.xm;
    PetscInt      ys   = info.ys, ye = info.ys + info.ym;
    PetscInt      zs   = info.zs, ze = info.zs + info.zm;
    PetscInt      mx   = info.mx, my = info.my, mz = info.mz;

    Cmpnts        ***source, ***ucat, ***ucatP, ***cent, ***uBarY;
    Cmpnts        ***csi, ***eta, ***zet;
    Cmpnts        ***ucont;

    PetscInt      lxs, lxe, lys, lye, lzs, lze;
    PetscInt      i, j, k, l;

    precursor_    *precursor;
    domain_       *pdomain;
    PetscInt      kStart, kEnd;

    lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
    lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
    lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

    VecSet(acquisition->fields->xDamping, 0.);

    DMDAVecGetArray(fda, mesh->lCsi,  &csi);
    DMDAVecGetArray(fda, mesh->lEta,  &eta);
    DMDAVecGetArray(fda, mesh->lZet,  &zet);

    DMDAVecGetArray(fda, mesh->lCent,  &cent);
    DMDAVecGetArray(fda, ueqn->lUcat,  &ucat);
    DMDAVecGetArray(fda, ueqn->lUcont, &ucont);
    DMDAVecGetArray(fda, acquisition->fields->xDamping,  &source);

    if(ueqn->access->flags->isXDampingActive)
    {
        if(abl->xFringeUBarSelectionType == 3)
        {
            precursor = abl->precursor;
            pdomain   = precursor->domain;

            if(precursor->thisProcessorInFringe)
            {
                DMDAVecGetArray(pdomain->mesh->fda, pdomain->ueqn->lUcat,  &ucatP);
                kStart = precursor->map.kStart;
                kEnd   = precursor->map.kEnd;
            }
        }
    }

    if(ueqn->access->flags->isYDampingActive)
    {
        if(abl->xFringeUBarSelectionType == 3)
        {
            DMDAVecGetArray(fda, abl->uBarInstY, &uBarY);
        }
    }

    // z damping layer
    PetscReal alphaZ = abl->zDampingAlpha;
    PetscReal zS     = abl->zDampingStart;
    PetscReal zE     = abl->zDampingEnd;

    // x damping layer
    PetscReal alphaX = abl->xDampingAlpha;
    PetscReal xS     = abl->xDampingStart;
    PetscReal xE     = abl->xDampingEnd;
    PetscReal xD     = abl->xDampingDelta;

    // y damping layer
    PetscReal alphaY = abl->yDampingAlpha;
    PetscReal yS     = abl->yDampingStart;
    PetscReal yE     = abl->yDampingEnd;
    PetscReal yD     = abl->yDampingDelta;
    
    for (k=lzs; k<lze; k++)
    {
        for (j=lys; j<lye; j++)
        {
            for (i=lxs; i<lxe; i++)
            {
                if(ueqn->access->flags->isXDampingActive)
                {
                    // compute cell center x at i,j,k
                    PetscReal x = (cent[k][j][i].x   - mesh->bounds.xmin);

                    // compute Nordstrom viscosity at i,j,k
                    PetscReal nu_fringe = viscNordstrom(alphaX, xS, xE, xD, x);

                    // X DAMPING LAYER
                    // ---------------

                    if(abl->xFringeUBarSelectionType == 1 || abl->xFringeUBarSelectionType == 2)
                    {
                        Cmpnts uBar  = nSet(abl->uBarInstX[j][i]);

                        // i-fluxes
                        source[k][j][i].x
                        +=
                        nu_fringe *
                        (
                            (
                                (uBar.x - ucat[k][j][i].x) * csi[k][j][i].x +
                                (uBar.y - ucat[k][j][i].y) * csi[k][j][i].y +
                                (uBar.z - ucat[k][j][i].z) * csi[k][j][i].z
                            )
                        );

                        // j-fluxes
                        source[k][j][i].y
                        +=
                        nu_fringe *
                        (
                            (
                                (uBar.x - ucat[k][j][i].x) * eta[k][j][i].x +
                                (uBar.y - ucat[k][j][i].y) * eta[k][j][i].y +
                                (uBar.z - ucat[k][j][i].z) * eta[k][j][i].z
                            )
                        );

                        // k-fluxes
                        source[k][j][i].z
                        +=
                        nu_fringe *
                        (
                            (
                                (uBar.x - ucat[k][j][i].x) * zet[k][j][i].x +
                                (uBar.y - ucat[k][j][i].y) * zet[k][j][i].y +
                                (uBar.z - ucat[k][j][i].z) * zet[k][j][i].z
                            )
                        );
                    }
                    else if(abl->xFringeUBarSelectionType == 3)
                    {
                        Cmpnts uBar;

                        if
                        (
                            precursor->thisProcessorInFringe && // is this processor in the fringe?
                            k >= kStart && k <= kEnd            // is this face in the fringe?
                        )
                        {
                            uBar = nSet(ucatP[k-kStart][j][i]);
                        }
                        else
                        {
                            uBar = nSet(ucat[k][j][i]);
                        }

                        // source[k][j][i].x
                        // +=
                        // nu_fringe *
                        // (
                        //     (uBar.x - ucat[k][j][i].x) * csi[k][j][i].x +
                        //     (uBar.y - ucat[k][j][i].y) * csi[k][j][i].y +
                        //     (uBar.z - ucat[k][j][i].z) * csi[k][j][i].z
                        // );

                        // source[k][j][i].y
                        // +=
                        // nu_fringe *
                        // (
                        //     (uBar.x - ucat[k][j][i].x) * eta[k][j][i].x +
                        //     (uBar.y - ucat[k][j][i].y) * eta[k][j][i].y +
                        //     (uBar.z - ucat[k][j][i].z) * eta[k][j][i].z
                        // );

                        // source[k][j][i].z
                        // +=
                        // nu_fringe *
                        // (
                        //     (uBar.x - ucat[k][j][i].x) * zet[k][j][i].x +
                        //     (uBar.y - ucat[k][j][i].y) * zet[k][j][i].y +
                        //     (uBar.z - ucat[k][j][i].z) * zet[k][j][i].z
                        // );
                    }
                }

                // y damping layer
                if(ueqn->access->flags->isYDampingActive)
                {
                    // compute cell center y at i,j,k
                    PetscReal y = cent[k][j][i].y;
                    PetscReal x = cent[k][j][i].x;

                    // compute Nordstrom viscosity at i,j,k
                    PetscReal nu_fringe = viscNordstrom(alphaY, yS, yE, yD, y);

                    PetscReal nu_scale = viscNordstromNoVertFilter(xS, xE, xD, x);

                    if(abl->xFringeUBarSelectionType == 3)
                    {
                        source[k][j][i].x
                        += 
                        nu_fringe * nu_scale * 
                        (
                            (uBarY[k][j][i].x - ucat[k][j][i].x) * csi[k][j][i].x +
                            (uBarY[k][j][i].y - ucat[k][j][i].y) * csi[k][j][i].y +
                            (uBarY[k][j][i].z - ucat[k][j][i].z) * csi[k][j][i].z
                        );

                        source[k][j][i].y
                        += 
                        nu_fringe * nu_scale * 
                        (
                            (uBarY[k][j][i].x - ucat[k][j][i].x) * eta[k][j][i].x +
                            (uBarY[k][j][i].y - ucat[k][j][i].y) * eta[k][j][i].y +
                            (uBarY[k][j][i].z - ucat[k][j][i].z) * eta[k][j][i].z
                        );

                        source[k][j][i].z
                        += 
                        nu_fringe * nu_scale * 
                        (
                            (uBarY[k][j][i].x - ucat[k][j][i].x) * zet[k][j][i].x +
                            (uBarY[k][j][i].y - ucat[k][j][i].y) * zet[k][j][i].y +
                            (uBarY[k][j][i].z - ucat[k][j][i].z) * zet[k][j][i].z
                        );
                    }
                }

                // Z DAMPING LAYER
                // ---------------
                if(ueqn->access->flags->isZDampingActive)
                {
                    // compute cell center z at i,j,k
                    PetscReal z = (cent[k][j][i].z   - mesh->grndLevel);

                    // compute Rayleigh viscosity at i,j,k and i,j+1,k points
                    PetscReal nud_rayleigh = viscRayleigh(alphaZ, zS, zE, z);

                    // damp also x and y components
                    if(abl->zDampingAlsoXY)
                    {
                        // i-fluxes: dampen w.r.t. uBarMean
                        source[k][j][i].x
                        +=
                        nud_rayleigh *
                        (
                            abl->uBarMeanZ[j].x -
                            (
                                ucat[k][j][i].x * csi[k][j][i].x +
                                ucat[k][j][i].y * csi[k][j][i].y +
                                ucat[k][j][i].z * csi[k][j][i].z
                            )
                        );

                        // k-fluxes: dampen w.r.t. uBarMean
                        source[k][j][i].z
                        +=
                        nud_rayleigh *
                        (
                            abl->uBarMeanZ[j].z -
                            (
                                ucat[k][j][i].x * zet[k][j][i].x +
                                ucat[k][j][i].y * zet[k][j][i].y +
                                ucat[k][j][i].z * zet[k][j][i].z
                            )
                        );
                    }

                    // j-fluxes: total damping to reach no penetration at jRight
                    source[k][j][i].y
                    +=
                    nud_rayleigh *
                    (
                        -1.0 *
                        (
                            ucat[k][j][i].x * eta[k][j][i].x +
                            ucat[k][j][i].y * eta[k][j][i].y +
                            ucat[k][j][i].z * eta[k][j][i].z
                        )
                    );
                }

                // k Left damping layer
                if(ueqn->access->flags->isKLeftRayleighDampingActive)
                {
                    // compute cell center x at i,j,k, i+1,j,k, i,j+1,k and i,j,k+1 points
                    PetscReal x     = cent[k][j][i].x,
                              z     = cent[k][j][i].z - mesh->grndLevel;

                    PetscReal hs = abl->kLeftDampingStart,
                              he = abl->kLeftDampingEnd;

                    // compute Cosine viscosity at i,j,k, i+1,j,k, i,j+1,k and i,j,k+1 points
                    PetscReal nud_kRayleigh   = viscCosDescending(abl->kLeftDampingAlpha, hs, he, x);
                    PetscReal filter          = scaleHyperTangTop(z, abl->kLeftDampingFilterHeight, abl->kLeftDampingFilterWidth);

                    // i-fluxes
                    source[k][j][i].x
                    +=
                    nud_kRayleigh * filter *
                    (
                        (abl->kLeftDampingUBar.x - ucat[k][j][i].x) * csi[k][j][i].x +
                        (abl->kLeftDampingUBar.y - ucat[k][j][i].y) * csi[k][j][i].y +
                        (abl->kLeftDampingUBar.z - ucat[k][j][i].z) * csi[k][j][i].z
                    );

                    // j-fluxes
                    source[k][j][i].y
                    +=
                    nud_kRayleigh * filter *
                    (
                        (abl->kLeftDampingUBar.x - ucat[k][j][i].x) * eta[k][j][i].x +
                        (abl->kLeftDampingUBar.y - ucat[k][j][i].y) * eta[k][j][i].y +
                        (abl->kLeftDampingUBar.z - ucat[k][j][i].z) * eta[k][j][i].z
                    );

                    // k-fluxes
                    source[k][j][i].z
                    +=
                    nud_kRayleigh * filter *
                    (
                        (abl->kLeftDampingUBar.x - ucat[k][j][i].x) * zet[k][j][i].x +
                        (abl->kLeftDampingUBar.y - ucat[k][j][i].y) * zet[k][j][i].y +
                        (abl->kLeftDampingUBar.z - ucat[k][j][i].z) * zet[k][j][i].z
                    );
                }

                // k Right damping layer
                if(ueqn->access->flags->isKRightRayleighDampingActive)
                {
                    // compute cell center x at i,j,k, i+1,j,k, i,j+1,k and i,j,k+1 points
                    PetscReal x     = cent[k][j][i].x,
                              z     = cent[k][j][i].z - mesh->grndLevel;

                    PetscReal hs = abl->kRightDampingStart,
                              he = abl->kRightDampingEnd;

                    // compute Cosine viscosity at i,j,k, i+1,j,k, i,j+1,k and i,j,k+1 points
                    PetscReal nud_kRayleigh   = viscCosAscending(abl->kRightDampingAlpha, hs, he, x);
                    PetscReal filter          = scaleHyperTangTop(z, abl->kRightDampingFilterHeight, abl->kRightDampingFilterWidth);

                    // i-fluxes
                    source[k][j][i].x
                    +=
                    nud_kRayleigh * filter *
                    (
                        (abl->kRightDampingUBar.x - ucat[k][j][i].x) * csi[k][j][i].x +
                        (abl->kRightDampingUBar.y - ucat[k][j][i].y) * csi[k][j][i].y +
                        (abl->kRightDampingUBar.z - ucat[k][j][i].z) * csi[k][j][i].z
                    );

                    // j-fluxes
                    source[k][j][i].y
                    +=
                    nud_kRayleigh * filter *
                    (
                        (abl->kRightDampingUBar.x - ucat[k][j][i].x) * eta[k][j][i].x +
                        (abl->kRightDampingUBar.y - ucat[k][j][i].y) * eta[k][j][i].y +
                        (abl->kRightDampingUBar.z - ucat[k][j][i].z) * eta[k][j][i].z
                    );

                    // k-fluxes
                    source[k][j][i].z
                    +=
                    nud_kRayleigh * filter *
                    (
                        (abl->kRightDampingUBar.x - ucat[k][j][i].x) * zet[k][j][i].x +
                        (abl->kRightDampingUBar.y - ucat[k][j][i].y) * zet[k][j][i].y +
                        (abl->kRightDampingUBar.z - ucat[k][j][i].z) * zet[k][j][i].z
                    );
                }
            }
        }
    }

    DMDAVecRestoreArray(fda, mesh->lCsi,  &csi);
    DMDAVecRestoreArray(fda, mesh->lEta,  &eta);
    DMDAVecRestoreArray(fda, mesh->lZet,  &zet);

    DMDAVecRestoreArray(fda, mesh->lCent,  &cent);
    DMDAVecRestoreArray(fda, ueqn->lUcat,  &ucat);
    DMDAVecRestoreArray(fda, ueqn->lUcont, &ucont);
    DMDAVecRestoreArray(fda, acquisition->fields->xDamping,  &source);

    if(ueqn->access->flags->isXDampingActive)
    {
        if(abl->xFringeUBarSelectionType == 3)
        {
            if(precursor->thisProcessorInFringe)
            {
                DMDAVecRestoreArray(pdomain->mesh->fda, pdomain->ueqn->lUcat,  &ucatP);
            }
        }
    }

    if(ueqn->access->flags->isYDampingActive)
    {
        if(abl->xFringeUBarSelectionType == 3)
        {
            DMDAVecRestoreArray(fda, abl->uBarInstY, &uBarY);
        }
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode computeCanopyForceIO(acquisition_ *acquisition)
{
    mesh_         *mesh = acquisition->access->mesh;
    ueqn_         *ueqn = acquisition->access->ueqn;
    DM            da = mesh->da, fda = mesh->fda;
    DMDALocalInfo info = mesh->info;
    PetscInt      xs = info.xs, xe = info.xs + info.xm;
    PetscInt      ys = info.ys, ye = info.ys + info.ym;
    PetscInt      zs = info.zs, ze = info.zs + info.zm;
    PetscInt      mx = info.mx, my = info.my, mz = info.mz;

    PetscInt      i, j, k;
    PetscInt      lxs, lxe, lys, lye, lzs, lze;

    Cmpnts        ***source, ***ucat, ***cent;
    Cmpnts        ***csi, ***eta, ***zet;
    PetscReal     ***nvert, ***aj;

    PetscReal     xStart  = ueqn->access->abl->xStartCanopy,
                  yStart  = ueqn->access->abl->yStartCanopy,
                  zStart  = ueqn->access->abl->zStartCanopy,
                  xEnd    = ueqn->access->abl->xEndCanopy,
                  yEnd    = ueqn->access->abl->yEndCanopy,
                  zEnd    = ueqn->access->abl->zEndCanopy;

    Cmpnts     diskNormal = ueqn->access->abl->diskDirCanopy;

    PetscReal     A       = (xEnd-xStart)*(yEnd-yStart);
    PetscReal     V       = (xEnd-xStart)*(yEnd-yStart)*(zEnd-zStart);
    PetscReal     cft     = ueqn->access->abl->cftCanopy;

    lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
    lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
    lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

    VecSet(acquisition->fields->CanopyForce, 0.);

    DMDAVecGetArray(fda, mesh->lCsi,  &csi);
    DMDAVecGetArray(fda, mesh->lEta,  &eta);
    DMDAVecGetArray(fda, mesh->lZet,  &zet);
    DMDAVecGetArray(da,  mesh->lNvert,&nvert);
    DMDAVecGetArray(fda, mesh->lCent, &cent);

    DMDAVecGetArray(da,  mesh->lAj, &aj);

    DMDAVecGetArray(fda, acquisition->fields->CanopyForce,  &source);
    DMDAVecGetArray(fda, ueqn->lUcat, &ucat);

    for (k=lzs; k<lze; k++)
    {
        for (j=lys; j<lye; j++)
        {
            for (i=lxs; i<lxe; i++)
            {
                double coeff_i = 0.0, coeff_j = 0.0, coeff_k = 0.0;

                // compute cell center x at i,j,k
                double x    = cent[k][j][i].x;

                // compute cell center y at i,j,k
                double y    = cent[k][j][i].y;

                // compute cell center z at i,j,k
                double z    = cent[k][j][i].z;

                if(x < xEnd && x > xStart && y < yEnd && y > yStart && z < zEnd && z > zStart) coeff_i = 1;
                if(x < xEnd && x > xStart && y < yEnd && y > yStart && z < zEnd && z > zStart) coeff_j = 1;
                if(x < xEnd && x > xStart && y < yEnd && y > yStart && z < zEnd && z > zStart) coeff_k = 1;

                // interpolate to the i-faces
                PetscReal forceMagI = 0.5*cft*A*std::pow(nMag(nScale(0.5,ucat[k][j][i])),2.0);
                Cmpnts    forceI    = nScale(forceMagI/(V*aj[k][j][i]), diskNormal);

                // body force i-flux
                if
                (
                    isFluidIFace(k, j, i, i+1, nvert)
                )
                {
                    source[k][j][i].x
                    +=
                    coeff_i *
                    (
                        forceI.x * csi[k][j][i].x +
                        forceI.y * csi[k][j][i].y +
                        forceI.z * csi[k][j][i].z
                    );
                }

                // interpolate to the i-faces
                PetscReal forceMagJ = 0.5*cft*A*std::pow(nMag(nScale(0.5,ucat[k][j][i])),2.0);
                Cmpnts    forceJ    = nScale(forceMagJ/(V*aj[k][j][i]), diskNormal);

                // body force j-flux
                if
                (
                    isFluidJFace(k, j, i, j+1, nvert)
                )
                {
                    source[k][j][i].y
                    +=
                    coeff_j *
                    (
                        forceJ.x * eta[k][j][i].x +
                        forceJ.y * eta[k][j][i].y +
                        forceJ.z * eta[k][j][i].z
                    );
                }

                // interpolate to the i-faces
                PetscReal forceMagK = 0.5*cft*A*std::pow(nMag(nScale(0.5,ucat[k][j][i])),2.0);
                Cmpnts    forceK    = nScale(forceMagK/(V*aj[k][j][i]), diskNormal);

                // body force k-flux
                if
                (
                    isFluidKFace(k, j, i, k+1, nvert)
                )
                {
                    source[k][j][i].z
                    +=
                    coeff_k *
                    (
                        forceK.x * zet[k][j][i].x +
                        forceK.y * zet[k][j][i].y +
                        forceK.z * zet[k][j][i].z
                    );
                }
            }
        }
    }

    DMDAVecRestoreArray(fda, mesh->lCsi,  &csi);
    DMDAVecRestoreArray(fda, mesh->lEta,  &eta);
    DMDAVecRestoreArray(fda, mesh->lZet,  &zet);
    DMDAVecRestoreArray(da,  mesh->lNvert,&nvert);
    DMDAVecRestoreArray(fda, mesh->lCent, &cent);

    DMDAVecRestoreArray(da,  mesh->lAj, &aj);

    DMDAVecRestoreArray(fda, acquisition->fields->CanopyForce,  &source);
    DMDAVecRestoreArray(fda, ueqn->lUcat, &ucat);

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode computeVelocityDivergence(acquisition_ *acquisition)
{
    mesh_         *mesh = acquisition->access->mesh;
    ueqn_         *ueqn = acquisition->access->ueqn;
    DM            da = mesh->da, fda = mesh->fda;
    DMDALocalInfo info = mesh->info;
    PetscInt      xs = info.xs, xe = info.xs + info.xm;
    PetscInt      ys = info.ys, ye = info.ys + info.ym;
    PetscInt      zs = info.zs, ze = info.zs + info.zm;
    PetscInt      mx = info.mx, my = info.my, mz = info.mz;

    PetscInt      i, j, k;
    PetscInt      lxs, lxe, lys, lye, lzs, lze;

    Cmpnts        ***ucont;
    PetscReal     ***nvert, ***aj, ***div;

    PetscReal     maxdiv;

    lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
    lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
    lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

    DMDAVecGetArray(fda, ueqn->lUcont, &ucont);
    DMDAVecGetArray(da,  mesh->lAj, &aj);
    DMDAVecGetArray(da,  mesh->lNvert, &nvert);
    DMDAVecGetArray(da,  acquisition->fields->divU, &div);

    for (k=lzs; k<lze; k++)
    {
        for (j=lys; j<lye; j++)
        {
            for (i=lxs; i<lxe; i++)
            {
                maxdiv
                =
                fabs
                (
                    (
                        ucont[k][j][i].x - ucont[k][j][i-1].x +
                        ucont[k][j][i].y - ucont[k][j-1][i].y +
                        ucont[k][j][i].z - ucont[k-1][j][i].z
                    )*aj[k][j][i]
                );

                if
                (
                    nvert[k  ][j  ][i  ] +
                    nvert[k+1][j  ][i  ] +
                    nvert[k-1][j  ][i  ] +
                    nvert[k  ][j+1][i  ] +
                    nvert[k  ][j-1][i  ] +
                    nvert[k  ][j  ][i+1] +
                    nvert[k  ][j  ][i-1] > 0.1
                )
                {
                    maxdiv = 0.;
                }

                div[k][j][i] = maxdiv;
            }
        }
    }

    DMDAVecRestoreArray(fda, ueqn->lUcont, &ucont);
    DMDAVecRestoreArray(da,  mesh->lAj, &aj);
    DMDAVecRestoreArray(da,  mesh->lNvert, &nvert);
    DMDAVecRestoreArray(da,  acquisition->fields->divU, &div);

    MPI_Barrier ( mesh->MESH_COMM );

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode perturbationABLInitialize(acquisition_ *acquisition)
{
    if(acquisition->isPerturbABLActive)
    {
        mesh_         *mesh  = acquisition->access->mesh;
        ueqn_         *ueqn  = acquisition->access->ueqn;
        peqn_         *peqn  = acquisition->access->peqn;
        teqn_         *teqn  = acquisition->access->teqn;
        flags_        *flags = acquisition->access->flags;
        clock_        *clock = acquisition->access->clock;
        DM            da = mesh->da, fda = mesh->fda;
        DMDALocalInfo info = mesh->info;
        PetscInt      xs = info.xs, xe = info.xs + info.xm;
        PetscInt      ys = info.ys, ye = info.ys + info.ym;
        PetscInt      zs = info.zs, ze = info.zs + info.zm;
        PetscInt      mx = info.mx, my = info.my, mz = info.mz;

        PetscInt      i, j, k;
        PetscInt      lxs, lxe, lys, lye, lzs, lze;

        Cmpnts           ***cent;

        PetscReal        ts, te;

        PetscMPIInt      nprocs; MPI_Comm_size(mesh->MESH_COMM, &nprocs);
        PetscMPIInt      rank;   MPI_Comm_rank(mesh->MESH_COMM, &rank);

        lxs = xs; if (xs==0) lxs = xs+1; lxe = xe; if (xe==mx) lxe = xe-1;
        lys = ys; if (ys==0) lys = ys+1; lye = ye; if (ye==my) lye = ye-1;
        lzs = zs; if (zs==0) lzs = zs+1; lze = ze; if (ze==mz) lze = ze-1;

        // max perturbation amplitude
        PetscReal maxPerturb  = 1e-10;

        // processor perturbation (changes between processors)
        PetscReal procContrib = maxPerturb * ((PetscReal)rank + 1) / (PetscReal)nprocs;

        // do a couple of checks first
        if(!acquisition->isSectionsActive)
        {
            char error[512];
            sprintf(error, "found -perturbABL with -sections deactivated. Please define sections also");
            fatalErrorInFunction("perturbationABLInitialize",  error);
        }

        if(!flags->isTeqnActive)
        {
            char error[512];
            sprintf(error, "found -perturbABL with -potentialT deactivated. Pot. temperature is necessary.");
            fatalErrorInFunction("perturbationABLInitialize",  error);
        }

        if(mesh->meshFileType != "cartesian")
        {
            char error[512];
            sprintf(error, "ABL perturbations only available for cartesian meshes\n");
            fatalErrorInFunction("perturbationABLInitialize",  error);
        }

        PetscPrintf(mesh->MESH_COMM, "Creating ABL perturbation fields...\n");

        PetscPrintf(mesh->MESH_COMM, "   reading parameters\n");

        // allocate memory for the 3LM data
        PetscMalloc(sizeof(perturbFields), &(acquisition->perturbABL));
        perturbFields *perturbABL = acquisition->perturbABL;

        char path2dict[256];
        sprintf(path2dict, "./sampling/perturbABL");

        // read input file located inside sampling/ and called 3LM
        readDictDouble(path2dict, "avgStartTime",         &(perturbABL->avgStartTime));
        readDictDouble(path2dict, "avgPeriod",            &(perturbABL->avgPrd));
        readDictDouble(path2dict, "xSample",              &(perturbABL->xSample));
        readDictInt   (path2dict, "readAverages",         &(perturbABL->read));
        readDictInt   (path2dict, "movingAverageActive",  &(perturbABL->movAvgActive));

        if(perturbABL->movAvgActive)
        {
            readDictDouble(path2dict, "avgWindowTime",        &(perturbABL->avgWindowTime));
        }

        // initialize snapshot weighting to zero

        if(perturbABL->movAvgActive)
        {
            perturbABL->avgWeight     = perturbABL->avgWindowTime;
        }
        else 
        {
            perturbABL->avgWeight     = 0;
        }

        perturbABL->initialized   = 0;

        perturbABL->bkgU          = (Cmpnts**)malloc(my*sizeof(Cmpnts*));
        perturbABL->bkgP          = (PetscReal**)malloc(my*sizeof(PetscReal*));
        perturbABL->bkgT          = (PetscReal**)malloc(my*sizeof(PetscReal*));

        for(PetscInt j=0; j<my; j++)
        {
            perturbABL->bkgU[j]          = (Cmpnts*)malloc(mx*sizeof(Cmpnts));
            perturbABL->bkgP[j]          = (PetscReal*)malloc(mx*sizeof(PetscReal));
            perturbABL->bkgT[j]          = (PetscReal*)malloc(mx*sizeof(PetscReal));

            for(PetscInt i=0; i<mx; i++)
            {
                perturbABL->bkgU[j][i] = nSetZero();
                perturbABL->bkgP[j][i] = 0.0;
                perturbABL->bkgT[j][i] = 0.0;

            }
        }

        // read average fields
        if(perturbABL->read)
        {
            PetscPrintf(mesh->MESH_COMM, "   reading reference state\n");

            std::vector<std::vector<Cmpnts>>    lbkgU(my);
            std::vector<std::vector<PetscReal>> lbkgP(my);
            std::vector<std::vector<PetscReal>> lbkgT(my);

            for(j=0; j<my; j++)
            {
                lbkgU[j].resize(mx);
                lbkgP[j].resize(mx);
                lbkgT[j].resize(mx);

                for(i=0; i<mx; i++)
                {
                    lbkgU[j][i]    = nSetZero();
                    lbkgP[j][i]    = 0.0;
                    lbkgT[j][i]    = 0.0;
                }
            }

            if(!rank)
            {
                FILE *fp;

                word pAvgUName = "./fields/" + mesh->meshName + "/" + getStartTimeName(clock) + "/PAvgUABL";
                word pAvgPName = "./fields/" + mesh->meshName + "/" + getStartTimeName(clock) + "/PAvgPABL";
                word pAvgTName = "./fields/" + mesh->meshName + "/" + getStartTimeName(clock) + "/PAvgTABL";

                // open velocity and read
                fp = fopen(pAvgUName.c_str(), "rb");
                if(!fp)
                {
                    char error[512];
                    sprintf(error, "cannot open file: %s\n", pAvgUName.c_str());
                    fatalErrorInFunction("averagePerturbationABL",  error);
                }
                for(j=0; j<my; j++)
                {
                    PetscInt err;
                    err = fread(&(lbkgU[j][0]), sizeof(Cmpnts), mx, fp);
                }
                fclose(fp);

                // open pressure and read
                fp = fopen(pAvgPName.c_str(), "rb");
                if(!fp)
                {
                    char error[512];
                    sprintf(error, "cannot open file: %s\n", pAvgPName.c_str());
                    fatalErrorInFunction("averagePerturbationABL",  error);
                }
                for(j=0; j<my; j++)
                {
                    PetscInt err;
                    err = fread(&(lbkgP[j][0]), sizeof(PetscReal), mx, fp);
                }
                fclose(fp);

                // open temperature and read
                fp = fopen(pAvgTName.c_str(), "rb");
                if(!fp)
                {
                    char error[512];
                    sprintf(error, "cannot open file: %s\n", pAvgTName.c_str());
                    fatalErrorInFunction("averagePerturbationABL",  error);
                }
                for(j=0; j<my; j++)
                {
                    PetscInt err;
                    err = fread(&(lbkgT[j][0]), sizeof(PetscReal), mx, fp);
                }
                fclose(fp);
            }

            // scatter reference planes (all nodes must have reference state)
            for(j=0; j<my; j++)
            {
                // scatter vectors
                MPI_Allreduce(&(lbkgU[j][0]), &(perturbABL->bkgU[j][0]), 3*mx, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);
                MPI_Allreduce(&(lbkgP[j][0]), &(perturbABL->bkgP[j][0]), mx, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);
                MPI_Allreduce(&(lbkgT[j][0]), &(perturbABL->bkgT[j][0]), mx, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);

                // clean vectors
                std::vector<Cmpnts>    ().swap(lbkgU[j]);
                std::vector<PetscReal> ().swap(lbkgP[j]);
                std::vector<PetscReal> ().swap(lbkgT[j]);
            }
        }

        VecDuplicate(mesh->Cent,  &(perturbABL->pertU));  VecSet(perturbABL->pertU,0.);
        VecDuplicate(mesh->Nvert, &(perturbABL->pertP));  VecSet(perturbABL->pertP,0.);
        VecDuplicate(mesh->Nvert, &(perturbABL->pertT));  VecSet(perturbABL->pertT,0.);

        // find the k index
        PetscTime(&ts);

        PetscPrintf(mesh->MESH_COMM, "   found sampling plane for reference ABL state ");

        DMDAVecGetArray(fda, mesh->lCent, &cent);

        PetscReal lminDist  = 1e20, gminDist  = 1e20;
        PetscReal lkminDist = 0,    gkminDist = 0;

        i = std::floor((lxs+lxe)/2.0);
        j = std::floor((lys+lye)/2.0);

        for(k=lzs; k<lze; k++)
        {
            PetscReal dist = fabs(cent[k][j][i].x - perturbABL->xSample) + procContrib;

            if(dist < lminDist)
            {
                lminDist = dist;
                lkminDist = k;
            }
        }

        MPI_Allreduce(&lminDist, &gminDist, 1, MPIU_REAL, MPIU_MIN, mesh->MESH_COMM);

        if(lminDist != gminDist)
        {
            lkminDist = 0;
        }

        MPI_Allreduce(&lkminDist, &gkminDist, 1, MPIU_INT, MPI_MAX, mesh->MESH_COMM);

        perturbABL->kSample = gkminDist;

        DMDAVecRestoreArray(fda, mesh->lCent, &cent);

        MPI_Barrier(mesh->MESH_COMM);

        PetscTime(&te);

        PetscPrintf(mesh->MESH_COMM, "in %lf s (kSample = %ld)\n", te-ts, perturbABL->kSample);

        PetscPrintf(mesh->MESH_COMM, "done\n\n");
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode averagePerturbationABL(acquisition_ *acquisition)
{
    if(acquisition->isPerturbABLActive)
    {
        mesh_  *mesh  = acquisition->access->mesh;
        clock_ *clock = acquisition->access->clock;
        flags_ *flags = acquisition->access->flags;
        io_    *io    = acquisition->access->io;

        DM               da = mesh->da, fda = mesh->fda;
        DMDALocalInfo    info = mesh->info;
        PetscInt         xs = info.xs, xe = info.xs + info.xm;
        PetscInt         ys = info.ys, ye = info.ys + info.ym;
        PetscInt         zs = info.zs, ze = info.zs + info.zm;
        PetscInt         mx = info.mx, my = info.my, mz = info.mz;

        PetscInt         lxs, lxe, lys, lye, lzs, lze;
        PetscInt         i, j, k;

        Cmpnts           ***ucat, ***up;
        PetscReal        ***p, ***pp, ***t, ***tp;

        lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
        lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
        lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

        ueqn_   *ueqn = acquisition->access->ueqn;
        peqn_   *peqn = acquisition->access->peqn;
        teqn_   *teqn = acquisition->access->teqn;

        perturbFields *perturbABL = acquisition->perturbABL;

        PetscReal        ts, te;

        // check if must accumulate averaged fields
        PetscInt accumulateAvg = 0;

        PetscReal startTimeAvg         = perturbABL->avgStartTime;
        PetscReal timeIntervalAvg      = perturbABL->avgPrd;

        PetscMPIInt rank;  MPI_Comm_rank(mesh->MESH_COMM, &rank);

        if
        (
            mustWrite(clock->time, startTimeAvg, timeIntervalAvg)
        )
        {
            accumulateAvg = 1;
        }

        if(accumulateAvg)
        {
            // set time averaging weights
            PetscReal mN = (PetscReal)perturbABL->avgWeight;
            PetscReal m1 = mN  / (mN + 1.0);
            PetscReal m2 = 1.0 / (mN + 1.0);

            PetscTime(&ts);

            DMDAVecGetArray(fda, perturbABL->pertU, &up);
            DMDAVecGetArray(da,  perturbABL->pertP, &pp);
            DMDAVecGetArray(da,  perturbABL->pertT, &tp);
            DMDAVecGetArray(fda, ueqn->lUcat, &ucat);
            DMDAVecGetArray(da,  peqn->lP, &p);
            DMDAVecGetArray(da,  teqn->lTmprt, &t);

            // conditions:
            // read and not initialized: first average, already have state

            if(perturbABL->read && !perturbABL->initialized)
            {
                // already have state, only set initialized flag to 1
                perturbABL->initialized = 1;
            }
            else
            {
                // if not initialized will initialzed based on inst. fields
                // if initialized will average normally
                std::vector<std::vector<Cmpnts>>    lbkgU(my);
                std::vector<std::vector<PetscReal>> lbkgP(my);
                std::vector<std::vector<PetscReal>> lbkgT(my);

                for(j=0; j<my; j++)
                {
                    lbkgU[j].resize(mx);
                    lbkgP[j].resize(mx);
                    lbkgT[j].resize(mx);

                    for(i=0; i<mx; i++)
                    {
                        lbkgU[j][i]    = nSetZero();
                        lbkgP[j][i]    = 0.0;
                        lbkgT[j][i]    = 0.0;
                    }
                }

                // perform the average of the reference state first
                for (k = lzs; k < lze; k++)
                {
                    for (j = lys; j < lye; j++)
                    {
                        for (i = lxs; i < lxe; i++)
                        {
                            if(k == perturbABL->kSample)
                            {
                                // ref. planes NOT initialized: get data from fields
                                if(!perturbABL->initialized)
                                {
                                    lbkgU[j][i].x    = ucat[k][j][i].x;
                                    lbkgU[j][i].y    = ucat[k][j][i].y;
                                    lbkgU[j][i].z    = ucat[k][j][i].z;

                                    lbkgP[j][i]      = p[k][j][i];
                                    lbkgT[j][i]      = t[k][j][i];
                                }
                                // ref. planes already initialized
                                else
                                {
                                    lbkgU[j][i].x    = m1 * perturbABL->bkgU[j][i].x + m2 * ucat[k][j][i].x;
                                    lbkgU[j][i].y    = m1 * perturbABL->bkgU[j][i].y + m2 * ucat[k][j][i].y;
                                    lbkgU[j][i].z    = m1 * perturbABL->bkgU[j][i].z + m2 * ucat[k][j][i].z;

                                    lbkgP[j][i]      = m1 * perturbABL->bkgP[j][i]   + m2 * p[k][j][i];
                                    lbkgT[j][i]      = m1 * perturbABL->bkgT[j][i]   + m2 * t[k][j][i];
                                }
                            }
                        }
                    }
                }

                // scatter reference planes (all nodes must have reference state)
                for(j=0; j<my; j++)
                {
                    // scatter vectors
                    MPI_Allreduce(&(lbkgU[j][0]), &(perturbABL->bkgU[j][0]), 3*mx, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);
                    MPI_Allreduce(&(lbkgP[j][0]), &(perturbABL->bkgP[j][0]), mx, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);
                    MPI_Allreduce(&(lbkgT[j][0]), &(perturbABL->bkgT[j][0]), mx, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);

                    // clean vectors
                    std::vector<Cmpnts>    ().swap(lbkgU[j]);
                    std::vector<PetscReal> ().swap(lbkgP[j]);
                    std::vector<PetscReal> ().swap(lbkgT[j]);
                }

                // set initialized to 1
                perturbABL->initialized = 1;
            }

            // compute the perturbations
            for (k = lzs; k < lze; k++)
            {
                for (j = lys; j < lye; j++)
                {
                    for (i = lxs; i < lxe; i++)
                    {
                        up[k][j][i].x = m1 * up[k][j][i].x + m2 * (ucat[k][j][i].x - perturbABL->bkgU[j][i].x);
                        up[k][j][i].y = m1 * up[k][j][i].y + m2 * (ucat[k][j][i].y - perturbABL->bkgU[j][i].y);
                        up[k][j][i].z = m1 * up[k][j][i].z + m2 * (ucat[k][j][i].z - perturbABL->bkgU[j][i].z);

                        pp[k][j][i]   = m1 * pp[k][j][i]   + m2 * (p[k][j][i] - perturbABL->bkgP[j][i]);
                        tp[k][j][i]   = m1 * tp[k][j][i]   + m2 * (t[k][j][i] - perturbABL->bkgT[j][i]);
                    }
                }
            }

            DMDAVecRestoreArray(fda, perturbABL->pertU, &up);
            DMDAVecRestoreArray(da,  perturbABL->pertP, &pp);
            DMDAVecRestoreArray(da,  perturbABL->pertT, &tp);
            DMDAVecRestoreArray(fda, ueqn->lUcat, &ucat);
            DMDAVecRestoreArray(da,  peqn->lP, &p);
            DMDAVecRestoreArray(da,  teqn->lTmprt, &t);

            // if moving average, the average weight is set to a constant window time.
            if(!perturbABL->movAvgActive)
            {
                perturbABL->avgWeight++;
            }
           

            PetscTime(&te);
            PetscPrintf(mesh->MESH_COMM, "Averaged ABL perturbations in %f s\n", te-ts);
        }

        // write checkpoint averages
        if(io->runTimeWrite)
        {
            PetscPrintf(mesh->MESH_COMM, "Writing perturbation fields for time %lf\n", clock->time);
            // only master reads
            if(!rank)
            {
                FILE *fp;

                word pAvgUName = "./fields/" + mesh->meshName + "/" + getTimeName(clock) + "_tmp/PAvgUABL";
                word pAvgPName = "./fields/" + mesh->meshName + "/" + getTimeName(clock) + "_tmp/PAvgPABL";
                word pAvgTName = "./fields/" + mesh->meshName + "/" + getTimeName(clock) + "_tmp/PAvgTABL";

                // write velocity
                fp=fopen(pAvgUName.c_str(), "wb");
                if(!fp)
                {
                    char error[512];
                    sprintf(error, "cannot open file %s", pAvgUName.c_str());
                    fatalErrorInFunction("averagePerturbationABL",  error);
                }

                for(j=0; j<my; j++) fwrite(&perturbABL->bkgU[j][0], sizeof(Cmpnts), mx, fp);
                fclose(fp);

                // write pressure
                fp=fopen(pAvgPName.c_str(), "wb");
                if(!fp)
                {
                    char error[512];
                    sprintf(error, "cannot open file %s", pAvgPName.c_str());
                    fatalErrorInFunction("averagePerturbationABL",  error);
                }

                for(j=0; j<my; j++) fwrite(&perturbABL->bkgP[j][0], sizeof(PetscReal), mx, fp);
                fclose(fp);

                // write temperature
                fp=fopen(pAvgTName.c_str(), "wb");
                if(!fp)
                {
                    char error[512];
                    sprintf(error, "cannot open file %s", pAvgTName.c_str());
                    fatalErrorInFunction("averagePerturbationABL",  error);
                }

                for(j=0; j<my; j++) fwrite(&perturbABL->bkgT[j][0], sizeof(PetscReal), mx, fp);
                fclose(fp);

            }
        }
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode averaging3LMInitialize(domain_ *domain)
{
    // 3LM averaging is done only on background domain
    acquisition_ *acquisition = domain[0].acquisition;
    mesh_        *mesh  = acquisition->access->mesh;
    flags_       *flags = acquisition->access->flags;

    DMDALocalInfo info = mesh->info;

    PetscInt      mx = info.mx, my = info.my, mz = info.mz;

    if(acquisition->isAverage3LMActive)
    {
        mesh_ *mesh = acquisition->access->mesh;

        PetscPrintf(mesh->MESH_COMM, "Creating 3LM acquisition grid...\n");
        PetscPrintf(mesh->MESH_COMM, "   reading parameters...\n");

        // check that a cartesian mesh is used
        if(mesh->meshFileType != "cartesian")
        {
            char error[512];
            sprintf(error, "3LM averaging only available for cartesian meshes\n");
            fatalErrorInFunction("averaging3LMInitialize",  error);
        }

        // check if temperature transport is active
        /*
        if(!flags->isTeqnActive)
        {
           char error[512];
            sprintf(error, "3LM averaging not available without temperature transport (set potentialT to true)");
            fatalErrorInFunction("averaging3LMInitialize",  error);
        }
        */

        // allocate memory for the 3LM data
        PetscMalloc(sizeof(data3LM), &(acquisition->LM3));
        data3LM *lm3 = acquisition->LM3;

        char path2dict[256];
        sprintf(path2dict, "./sampling/3LM");

        // read input file located inside sampling/ and called 3LM
        readDictDouble(path2dict, "avgStartTime",  &(lm3->avgStartTime));
        readDictDouble(path2dict, "avgPeriod",     &(lm3->avgPrd));
        readDictInt(path2dict,    "nspw",          &(lm3->nspw));
        readDictInt(path2dict,    "nstw",          &(lm3->nstw));
        readDictVector(path2dict, "upDir",         &(lm3->upDir));
        readDictVector(path2dict, "streamDir",     &(lm3->streamDir));
        readDictDouble(path2dict, "xSample",       &(lm3->xSample));

        // make the direction vector unitary
        mUnit(lm3->upDir);
        mUnit(lm3->streamDir);

        // set the spanwise unit vector
        lm3->spanDir = nCross(lm3->upDir, lm3->streamDir);

        // initialize snapshot weighting to zero
        lm3->avgWeight = 0;

        // allocate memory for points
        lm3->points        = (Cmpnts**)malloc(lm3->nstw*sizeof(Cmpnts*));
        lm3->closestCells  = (cellIds**)malloc(lm3->nstw*sizeof(cellIds*));
        lm3->etaTBL        = (PetscReal**)malloc(lm3->nstw*sizeof(PetscReal*));
        lm3->etaLBL        = (PetscReal**)malloc(lm3->nstw*sizeof(PetscReal*));
        lm3->etaIBL        = (PetscReal**)malloc(lm3->nstw*sizeof(PetscReal*));
        lm3->bkgU          = (PetscReal**)malloc(my*sizeof(PetscReal*));

        for(PetscInt pk=0; pk<lm3->nstw; pk++)
        {
            lm3->points[pk]       = (Cmpnts*)malloc(lm3->nspw*sizeof(Cmpnts));
            lm3->closestCells[pk] = (cellIds*)malloc(lm3->nspw*sizeof(cellIds));
            lm3->etaTBL[pk]        = (PetscReal*)malloc(lm3->nstw*sizeof(PetscReal));
            lm3->etaLBL[pk]        = (PetscReal*)malloc(lm3->nstw*sizeof(PetscReal));
            lm3->etaIBL[pk]        = (PetscReal*)malloc(lm3->nstw*sizeof(PetscReal));
        }

        for(PetscInt j=0; j<my; j++)
        {
            lm3->bkgU[j]          = (PetscReal*)malloc(mx*sizeof(PetscReal));

            for(PetscInt i=0; i<mx; i++)
            {
                lm3->bkgU[j][i] = 0.0;
            }
        }

        // allocate memory for auxiliary fields
        VecDuplicate(mesh->Cent,  &(lm3->avgU)); VecSet(lm3->avgU,0.);
        VecDuplicate(mesh->Nvert, &(lm3->avgdTdz));  VecSet(lm3->avgdTdz,0.);

        // allocate memory for levels
        lm3->levels = (level3LM**)malloc(3*sizeof(level3LM*));

        for(PetscInt li=0; li<3; li++)
        {
            lm3->levels[li] = (level3LM*)malloc(sizeof(level3LM));

            level3LM *lev = lm3->levels[li];

            // set level name
            PetscMalloc(sizeof(word), &(lev->levelName));
            char levName[256];
            sprintf(levName, "level%ld", li+1);
            lev->levelName = levName;

            // set start and end height
            PetscReal hStart, hEnd;
            PetscMalloc(sizeof(Cmpnts), &(lev->hStart));
            PetscMalloc(sizeof(Cmpnts), &(lev->hEnd));
            readSubDictDouble(path2dict, levName, "hStart",  &hStart);
            readSubDictDouble(path2dict, levName, "hEnd",    &hEnd);
            lev->hStart = nScale(hStart, lm3->upDir);
            lev->hEnd   = nScale(hEnd, lm3->upDir);

            // allocate memory for cells, velocity and pressure
            lev->U = (Cmpnts**)malloc(lm3->nstw*sizeof(Cmpnts*));
            lev->P = (PetscReal**)malloc(lm3->nstw*sizeof(PetscReal*));

            for(PetscInt pk=0; pk<lm3->nstw; pk++)
            {
                lev->U[pk] = (Cmpnts*)malloc(lm3->nspw*sizeof(Cmpnts));
                lev->P[pk] = (PetscReal*)malloc(lm3->nspw*sizeof(PetscReal));

                for(PetscInt pi=0; pi<lm3->nspw; pi++)
                {
                    lev->U[pk][pi].x = 0.0;
                    lev->U[pk][pi].y = 0.0;
                    lev->U[pk][pi].z = 0.0;

                    lev->P[pk][pi] = 0.0;
                }
            }
        }

        // build the point mesh
        Cmpnts max, min;
        min.x = mesh->bounds.xmin;
        max.x = mesh->bounds.xmax;
        min.y = mesh->bounds.ymin;
        max.y = mesh->bounds.ymax;
        min.z = mesh->bounds.zmin;
        max.z = mesh->bounds.zmax;

        Cmpnts maxDist       = nSub(max, min);

        PetscReal dStreamMag = nDot(maxDist, lm3->streamDir) / (lm3->nstw - 1);
        Cmpnts dStream       = nScale(dStreamMag, lm3->streamDir);

        PetscReal dSpanMag   = nDot(maxDist, lm3->spanDir) / (lm3->nspw - 1);
        Cmpnts dSpan         = nScale(dSpanMag, lm3->spanDir);

        PetscReal dVertMag   = nDot(min, lm3->upDir);
        Cmpnts dVert         = nScale(dVertMag, lm3->upDir);

        Cmpnts point         = min;

        // subtract vertical component so that up coord is always zero
        mSub(point, dVert);

        // loop over 3LM grid points
        for(PetscInt pk=0; pk<lm3->nstw; pk++)
        {
            // scaling in the streamwise direction
            Cmpnts dk = nScale((PetscReal)pk, dStream);

            for(PetscInt pi=0; pi<lm3->nspw; pi++)
            {
                // scaling in the spanwise direction
                Cmpnts di = nScale((PetscReal)pi, dSpan);

                // total scaling
                Cmpnts scale = nSum(dk, di);

                // set the point
                lm3->points[pk][pi] = nSum(point, scale);

                // initialize closest cells to zero
                lm3->closestCells[pk][pi].i = 0;
                lm3->closestCells[pk][pi].j = 0;
                lm3->closestCells[pk][pi].k = 0;
            }
        }

        // read checkpoint file if present
        read3LMFields(acquisition);

        // now do the search and save the closest i,k indices to the vertical
        // averaging line in each processor. Here is where the assumptions of
        // cartesian mesh and vertical direction j are made. Return error if these
        // hypotesis are not verified.
        findAvgLineIds(acquisition);

        // write points and check points info
        write3LMPoints(acquisition);

        MPI_Barrier(mesh->MESH_COMM);

        PetscPrintf(mesh->MESH_COMM, "done\n\n");
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode read3LMFields(acquisition_ *acquisition)
{
    // only read velocity and pressure (BL has auxiliary fields saved in fields/ so it is not cumulated
    // and thus there is no need to read it)

    mesh_  *mesh  = acquisition->access->mesh;
    clock_ *clock = acquisition->access->clock;
    data3LM *lm3  = acquisition->LM3;

    // pointer for stdtod and stdtol
    char *eptr;

    PetscMPIInt           rank;
    MPI_Comm_rank(mesh->MESH_COMM, &rank);

    word   lm3FolderName     = "./postProcessing/" + mesh->meshName + "/3LM";

    FILE *f;
    word path2dict = lm3FolderName + "/restartReadTime";
    f = fopen(path2dict.c_str(), "r");
    if(!f)
    {
        PetscPrintf(mesh->MESH_COMM, "   no restart file found: initializing\n");
    }
    else
    {
        fclose(f);

        readDictWord(path2dict.c_str(), "restartReadTime", &(lm3->checkPointTimeName));
        word   lm3ChkpTimeName = lm3FolderName +  "/" + lm3->checkPointTimeName;
        PetscPrintf(mesh->MESH_COMM, "   found restart file: reading into %s...\n", lm3ChkpTimeName.c_str());

        // read fields
        if(!rank)
        {
            for(PetscInt l=0; l<3; l++)
            {
                // get this level pointer
                level3LM *lev = lm3->levels[l];

                // read velocity
                {
                    char fileName[256];
                    sprintf(fileName, "%s/U_L%ld",lm3ChkpTimeName.c_str(), l+1);

                    FILE *fp = fopen(fileName, "r");
                    if(!fp)
                    {
                        char error[512];
                        sprintf(error, "cannot open file %s\n", fileName);
                        fatalErrorInFunction("read3LMFields",  error);
                    }
                    else
                    {
                        // read header lines
                        char buffer[512];
                        char* charError;
                        PetscInt  readError;

                        charError = fgets(buffer,512,fp);
                        charError = fgets(buffer,512,fp);
                        charError = fgets(buffer,512,fp);
                        charError = fgets(buffer,512,fp);

                        char token[10];

                        // read field
                        for(PetscInt pk=0; pk<lm3->nstw; pk++)
                        {
                            for(PetscInt pi=0; pi<lm3->nspw; pi++)
                            {
                                char indata[256];
                                readError = fscanf(fp, "%c%s", token, indata);
                                lev->U[pk][pi].x = std::strtod(indata, &eptr);
                                readError = fscanf(fp, "%s", indata);
                                lev->U[pk][pi].y = std::strtod(indata, &eptr);
                                readError = fscanf(fp, "%s%c", indata, token);
                                lev->U[pk][pi].z = std::strtod(indata, &eptr);
                            }
                            readError = fscanf(fp, "%c", token);
                        }

                        fclose(fp);
                    }
                }

                // read pressure
                {
                    char fileName[256];
                    sprintf(fileName, "%s/P_L%ld",lm3ChkpTimeName.c_str(), l+1);

                    FILE *fp = fopen(fileName, "r");
                    if(!fp)
                    {
                        char error[512];
                        sprintf(error, "cannot open file %s\n", fileName);
                        fatalErrorInFunction("read3LMFields",  error);
                    }
                    else
                    {
                        // read header lines
                        char buffer[512];
                        char* charError;
                        PetscInt  readError;

                        charError = fgets(buffer,512,fp);
                        charError = fgets(buffer,512,fp);
                        charError = fgets(buffer,512,fp);
                        charError = fgets(buffer,512,fp);

                        /// read field
                        for(PetscInt pk=0; pk<lm3->nstw; pk++)
                        {
                            for(PetscInt pi=0; pi<lm3->nspw; pi++)
                            {
                                char indata[256];
                                readError = fscanf(fp, "%s", indata);
                                lev->P[pk][pi] = std::strtod(indata, &eptr);
                            }
                        }
                        fclose(fp);
                    }
                }
            }
        }
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode writeAveraging3LM(domain_ *domain)
{
    acquisition_ *acquisition = domain[0].acquisition;

    if(acquisition->isAverage3LMActive)
    {
        mesh_  *mesh  = acquisition->access->mesh;
        clock_ *clock = acquisition->access->clock;
        flags_ *flags = acquisition->access->flags;
        data3LM *lm3  = acquisition->LM3;

        ueqn_   *ueqn = acquisition->access->ueqn;
        peqn_   *peqn = acquisition->access->peqn;

        // check if must accumulate averaged fields
        PetscInt accumulateAvg = 0;

        PetscReal startTimeAvg         = lm3->avgStartTime;
        PetscReal timeIntervalAvg      = lm3->avgPrd;

        if(mustWrite(clock->time, startTimeAvg, timeIntervalAvg))
        {
            accumulateAvg = 1;
        }

        if(accumulateAvg)
        {
            DM               da = mesh->da, fda = mesh->fda;
            DMDALocalInfo    info = mesh->info;
            PetscInt         xs = info.xs, xe = info.xs + info.xm;
            PetscInt         ys = info.ys, ye = info.ys + info.ym;
            PetscInt         zs = info.zs, ze = info.zs + info.zm;
            PetscInt         mx = info.mx, my = info.my, mz = info.mz;

            PetscInt         lxs, lxe, lys, lye, lzs, lze;
            PetscInt         i, j, k, pi, pk, r, l;

            Cmpnts           ***cent, ***ucat, ***um, ***eta;
            PetscReal        ***p, ***dtdz, ***t, ***aj;

            PetscReal        ts, te;

            PetscMPIInt      nprocs; MPI_Comm_size(mesh->MESH_COMM, &nprocs);
            PetscMPIInt      rank;   MPI_Comm_rank(mesh->MESH_COMM, &rank);

            // max perturbation amplitude
            PetscReal maxPerturb  = 1e-10;

            // get up direction
            Cmpnts  upDir = lm3->upDir;

            // processor perturbation for search (changes between processors)
            PetscReal procContrib = maxPerturb * ((PetscReal)rank + 1) / (PetscReal)nprocs;

            lxs = xs; if (xs==0) lxs = xs+1; lxe = xe; if (xe==mx) lxe = xe-1;
            lys = ys; if (ys==0) lys = ys+1; lye = ye; if (ye==my) lye = ye-1;
            lzs = zs; if (zs==0) lzs = zs+1; lze = ze; if (ze==mz) lze = ze-1;

            PetscTime(&ts);

            DMDAVecGetArray(fda, mesh->lCent, &cent);
            DMDAVecGetArray(fda, mesh->lEta, &eta);
            DMDAVecGetArray(da,  mesh->lAj, &aj);
            DMDAVecGetArray(fda, ueqn->lUcat, &ucat);
            DMDAVecGetArray(fda, lm3->avgU, &um);
            DMDAVecGetArray(da, peqn->lP, &p);

            // set time averaging weights
            PetscReal mN = (PetscReal)lm3->avgWeight;
            PetscReal m1 = mN  / (mN + 1.0);
            PetscReal m2 = 1.0 / (mN + 1.0);

            // 1. create auxiliary fields avgU, avgddTdz, and reference inflow plane
            std::vector<std::vector<PetscReal>> lbkgU(my);

            for(j=0; j<my; j++)
            {
                lbkgU[j].resize(mx);

                for(i=0; i<mx; i++)
                {
                    lbkgU[j][i]    = 0.0;
                }
            }

            // average auxiliary fields
            for (k = lzs; k < lze; k++)
            {
                for (j = lys; j < lye; j++)
                {
                    for (i = lxs; i < lxe; i++)
                    {
                        // pre-set base variables for speed
                        PetscReal U = ucat[k][j][i].x,
                                  V = ucat[k][j][i].y,
                                  W = ucat[k][j][i].z;

                        // velocity average
                        um[k][j][i].x = m1 * um[k][j][i].x + m2 * U;
                        um[k][j][i].y = m1 * um[k][j][i].y + m2 * V;
                        um[k][j][i].z = m1 * um[k][j][i].z + m2 * W;

                        if(k == lm3->kSample)
                        {
                            lbkgU[j][i]    = nMag(um[k][j][i]);
                        }
                    }
                }
            }

            // scatter reference planes (all nodes must have reference state)
            for(j=0; j<my; j++)
            {
                // scatter vectors
                MPI_Allreduce(&(lbkgU[j][0]), &(lm3->bkgU[j][0]), mx, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);

                // clean vectors
                std::vector<PetscReal> ().swap(lbkgU[j]);
            }

            // 2. vertical average pressure and velocity in the three layers

            // loop over levels
            for(l=0; l<3; l++)
            {
                std::vector<std::vector<Cmpnts>>    ldepthU(lm3->nstw);
                std::vector<std::vector<PetscReal>> ldepthP(lm3->nstw);
                std::vector<std::vector<PetscInt>>  ldepthN(lm3->nstw);
                std::vector<std::vector<Cmpnts>>    gdepthU(lm3->nstw);
                std::vector<std::vector<PetscReal>> gdepthP(lm3->nstw);
                std::vector<std::vector<PetscInt>>  gdepthN(lm3->nstw);

                // get level pointer for speed
                level3LM *lev = lm3->levels[l];

                PetscReal hStart = nDot(lev->hStart, upDir);
                PetscReal hEnd   = nDot(lev->hEnd, upDir);

                // loop over 3LM grid points
                for(pk=0; pk<lm3->nstw; pk++)
                {
                    // resize
                    ldepthU[pk].resize(lm3->nspw);
                    ldepthP[pk].resize(lm3->nspw);
                    ldepthN[pk].resize(lm3->nspw);
                    gdepthU[pk].resize(lm3->nspw);
                    gdepthP[pk].resize(lm3->nspw);
                    gdepthN[pk].resize(lm3->nspw);

                    for(pi=0; pi<lm3->nspw; pi++)
                    {
                        // set to zero
                        ldepthU[pk][pi].x = 0.0;
                        ldepthU[pk][pi].y = 0.0;
                        ldepthU[pk][pi].z = 0.0;
                        ldepthP[pk][pi]   = 0.0;
                        ldepthN[pk][pi]   = 0;
                        gdepthU[pk][pi].x = 0.0;
                        gdepthU[pk][pi].y = 0.0;
                        gdepthU[pk][pi].z = 0.0;
                        gdepthP[pk][pi]   = 0.0;
                        gdepthN[pk][pi]   = 0;

                        // number of depth averaging points

                        // get averaging line ids
                        cellIds lineIds = lm3->closestCells[pk][pi];

                        // test if this averaging line intercepts this processor
                        if
                        (
                            lineIds.k <= lze && lineIds.k >= lzs &&
                            lineIds.i <= lxe && lineIds.i >= lxs
                        )
                        {
                            k = lineIds.k;
                            i = lineIds.i;

                            // loop over line points
                            for(j=lys; j<lye; j++)
                            {
                                // get cell height
                                PetscReal hCell = nDot(cent[k][j][i], upDir);

                                // test if inside this level bounds
                                if(hCell < hEnd && hCell > hStart)
                                {
                                    // cumulate for average
                                    ldepthU[pk][pi].x += ucat[k][j][i].x;
                                    ldepthU[pk][pi].y += ucat[k][j][i].y;
                                    ldepthU[pk][pi].z += ucat[k][j][i].z;
                                    ldepthP[pk][pi]   += p[k][j][i];
                                    ldepthN[pk][pi]++;
                                }
                            }
                        }
                    }
                }

                // scatter this level depth averages on master node
                for(pk=0; pk<lm3->nstw; pk++)
                {
                    MPI_Reduce(&(ldepthU[pk][0]), &(gdepthU[pk][0]), 3*lm3->nspw, MPIU_REAL, MPIU_SUM, 0, mesh->MESH_COMM);
                    MPI_Reduce(&(ldepthP[pk][0]), &(gdepthP[pk][0]), lm3->nspw, MPIU_REAL, MPIU_SUM, 0, mesh->MESH_COMM);
                    MPI_Reduce(&(ldepthN[pk][0]), &(gdepthN[pk][0]), lm3->nspw, MPIU_INT, MPI_SUM, 0, mesh->MESH_COMM);
                }

                // time average
                for(pk=0; pk<lm3->nstw; pk++)
                {
                    for(pi=0; pi<lm3->nspw; pi++)
                    {
                        if(!rank)
                        {
                            lev->U[pk][pi].x = m1 * lev->U[pk][pi].x + m2 * gdepthU[pk][pi].x / gdepthN[pk][pi];
                            lev->U[pk][pi].y = m1 * lev->U[pk][pi].y + m2 * gdepthU[pk][pi].y / gdepthN[pk][pi];
                            lev->U[pk][pi].z = m1 * lev->U[pk][pi].z + m2 * gdepthU[pk][pi].z / gdepthN[pk][pi];
                            lev->P[pk][pi]   = m1 * lev->P[pk][pi]   + m2 * gdepthP[pk][pi]   / gdepthN[pk][pi];
                        }
                    }

                    // clean memory
                    std::vector<Cmpnts>    ().swap(ldepthU[pk]);
                    std::vector<Cmpnts>    ().swap(gdepthU[pk]);
                    std::vector<PetscReal> ().swap(ldepthP[pk]);
                    std::vector<PetscReal> ().swap(gdepthP[pk]);
                    std::vector<PetscInt>  ().swap(ldepthN[pk]);
                    std::vector<PetscInt>  ().swap(gdepthN[pk]);
                }
            }

            PetscTime(&te);

            PetscPrintf(mesh->MESH_COMM, "Averaged 3LM data in %lf s", te-ts);

            // 3. compute BL heights (top capping, bottom capping, internal farm)
            //    for this e use temperature, so only do if teqn is active
            if(flags->isTeqnActive)
            {
                teqn_   *teqn = acquisition->access->teqn;

                DMDAVecGetArray(da, teqn->lTmprt, &t);
                DMDAVecGetArray(da, lm3->avgdTdz, &dtdz);

                // average auxiliary fields
                for (k = lzs; k < lze; k++)
                {
                    for (j = lys; j < lye; j++)
                    {
                        for (i = lxs; i < lxe; i++)
                        {
                            PetscReal dz = 1.0 / (aj[k][j][i] * nMag(eta[k][j][i]));
                            dtdz[k][j][i] = m1 * dtdz[k][j][i] + m2 * (t[k][j+1][i] - 2.0 *t[k][j][i] + t[k][j-1][i])/(dz*dz);
                        }
                    }
                }

                // local arrays
                std::vector<std::vector<PetscReal>> lTBL(lm3->nstw);
                std::vector<std::vector<PetscReal>> gTBL(lm3->nstw);
                std::vector<std::vector<PetscReal>> lddtmin(lm3->nstw);
                std::vector<std::vector<PetscReal>> gddtmin(lm3->nstw);
                std::vector<std::vector<PetscReal>> lLBL(lm3->nstw);
                std::vector<std::vector<PetscReal>> gLBL(lm3->nstw);
                std::vector<std::vector<PetscReal>> lddtmax(lm3->nstw);
                std::vector<std::vector<PetscReal>> gddtmax(lm3->nstw);
                std::vector<std::vector<PetscReal>> lIBL(lm3->nstw);
                std::vector<std::vector<PetscReal>> gIBL(lm3->nstw);

                // loop over 3LM grid points
                for(pk=0; pk<lm3->nstw; pk++)
                {
                    // resize
                    lTBL[pk].resize(lm3->nspw);
                    gTBL[pk].resize(lm3->nspw);
                    lLBL[pk].resize(lm3->nspw);
                    gLBL[pk].resize(lm3->nspw);
                    lIBL[pk].resize(lm3->nspw);
                    gIBL[pk].resize(lm3->nspw);
                    lddtmin[pk].resize(lm3->nspw);
                    gddtmin[pk].resize(lm3->nspw);
                    lddtmax[pk].resize(lm3->nspw);
                    gddtmax[pk].resize(lm3->nspw);

                    for(pi=0; pi<lm3->nspw; pi++)
                    {
                        // initialize
                        lTBL[pk][pi] = 0.0;
                        gTBL[pk][pi] = 0.0;
                        lLBL[pk][pi] = 0.0;
                        gLBL[pk][pi] = 0.0;
                        lIBL[pk][pi] = 1e20;
                        gIBL[pk][pi] = 1e20;
                        lddtmin[pk][pi] =  1e20;
                        gddtmin[pk][pi] =  1e20;
                        lddtmax[pk][pi] = -1e20;
                        gddtmax[pk][pi] = -1e20;

                        // get averaging line ids
                        cellIds lineIds = lm3->closestCells[pk][pi];

                        // test if this averaging line intercepts this processor
                        if
                        (
                            lineIds.k < lze && lineIds.k >= lzs &&
                            lineIds.i < lxe && lineIds.i >= lxs
                        )
                        {
                            k = lineIds.k;
                            i = lineIds.i;

                            // find max and min dtdz in this processor and the lowest height at which velocity is less
                            // than 5% of the reference plane (it is always verified above IBL so we take the lower in the proc)
                            for(j=lys; j<lye; j++)
                            {
                                // do a box average of ddtdz for smoothing
                                PetscReal dtdzAvg = 0.0;
                                PetscInt  nBox    = 0;

                                for(PetscInt kk=k-2; kk<k+3; kk++)
                                for(PetscInt ii=i-2; ii<i+3; ii++)
                                {
                                    if(kk>=lzs && kk<lze && ii>=lxs && ii<lxe)
                                    {
                                        dtdzAvg += dtdz[kk][j][ii];
                                        nBox++;
                                    }
                                }

                                dtdzAvg /= nBox;

                                // save local minimum
                                if(dtdzAvg < lddtmin[pk][pi])
                                {
                                    lddtmin[pk][pi]      = dtdzAvg + procContrib;
                                    lTBL[pk][pi] = nDot(cent[k][j][i], upDir);
                                }

                                // save local maximum
                                if(dtdzAvg > lddtmax[pk][pi])
                                {
                                    lddtmax[pk][pi]      = dtdzAvg + procContrib;
                                    lLBL[pk][pi] = nDot(cent[k][j][i], upDir);
                                }

                                // percentage delta on velocity ratio
                                PetscReal distU = fabs(nMag(um[k][j][i]) / lm3->bkgU[j][i] - 1.0) * 100;

                                // excludes the points inside the IBL
                                if(distU < 5.0)
                                {
                                    // look for lowest height
                                    if(nDot(cent[k][j][i], upDir) < lIBL[pk][pi])
                                    {
                                        lIBL[pk][pi] = nDot(cent[k][j][i], upDir);
                                    }
                                }
                            }
                        }
                    }
                }

                // find global min and max
                for(pk=0; pk<lm3->nstw; pk++)
                {
                    MPI_Allreduce(&(lddtmin[pk][0]), &(gddtmin[pk][0]), lm3->nspw, MPIU_REAL, MPIU_MIN, mesh->MESH_COMM);
                    MPI_Allreduce(&(lddtmax[pk][0]), &(gddtmax[pk][0]), lm3->nspw, MPIU_REAL, MPIU_MAX, mesh->MESH_COMM);

                    // zero the heights of those processors with local minima
                    for(pi=0; pi<lm3->nspw; pi++)
                    {
                        if(lddtmin[pk][pi] != gddtmin[pk][pi])
                        {
                            lTBL[pk][pi] = 0.0;
                        }

                        if(lddtmax[pk][pi] != gddtmax[pk][pi])
                        {
                            lLBL[pk][pi] = 0.0;
                        }
                    }
                }

                // now take the maximum of TBL and LBL value at each point among all processors, while the minimum for IBL
                for(pk=0; pk<lm3->nstw; pk++)
                {
                    MPI_Reduce(&(lTBL[pk][0]), &(gTBL[pk][0]), lm3->nspw, MPIU_REAL, MPIU_MAX, 0, mesh->MESH_COMM);
                    MPI_Reduce(&(lLBL[pk][0]), &(gLBL[pk][0]), lm3->nspw, MPIU_REAL, MPIU_MAX, 0, mesh->MESH_COMM);
                    MPI_Reduce(&(lIBL[pk][0]), &(gIBL[pk][0]), lm3->nspw, MPIU_REAL, MPIU_MIN, 0, mesh->MESH_COMM);
                }

                PetscReal monitorT = 0.0;
                PetscReal monitorL = 0.0;
                PetscReal monitorI = 0.0;

                // time average
                for(pk=0; pk<lm3->nstw; pk++)
                {
                    for(pi=0; pi<lm3->nspw; pi++)
                    {
                        if(!rank)
                        {
                            // compute boundary layer height
                            lm3->etaTBL[pk][pi] = gTBL[pk][pi];
                            lm3->etaLBL[pk][pi] = gLBL[pk][pi];
                            lm3->etaIBL[pk][pi] = gIBL[pk][pi];

                            // compute average
                            monitorT += lm3->etaTBL[pk][pi];
                            monitorL += lm3->etaLBL[pk][pi];
                            monitorI += lm3->etaIBL[pk][pi];
                        }
                    }

                    // clean memory
                    std::vector<PetscReal> ().swap(lTBL[pk]);
                    std::vector<PetscReal> ().swap(gTBL[pk]);
                    std::vector<PetscReal> ().swap(lLBL[pk]);
                    std::vector<PetscReal> ().swap(gLBL[pk]);
                    std::vector<PetscReal> ().swap(lIBL[pk]);
                    std::vector<PetscReal> ().swap(gIBL[pk]);
                    std::vector<PetscReal> ().swap(lddtmin[pk]);
                    std::vector<PetscReal> ().swap(gddtmin[pk]);
                    std::vector<PetscReal> ().swap(lddtmax[pk]);
                    std::vector<PetscReal> ().swap(gddtmax[pk]);
                }

                monitorT = monitorT / (lm3->nstw * lm3->nspw);
                monitorL = monitorL / (lm3->nstw * lm3->nspw);
                monitorI = monitorI / (lm3->nstw * lm3->nspw);

                DMDAVecRestoreArray(da, teqn->lTmprt, &t);
                DMDAVecRestoreArray(da, lm3->avgdTdz, &dtdz);

                PetscPrintf(mesh->MESH_COMM, ", avg LBL/TBL/IBL = %.3f/%.3f/%.3f m\n", monitorL, monitorT, monitorI);
            }
            else
            {
                PetscPrintf(mesh->MESH_COMM, "\n");
            }

            DMDAVecRestoreArray(fda, mesh->lCent, &cent);
            DMDAVecRestoreArray(fda, mesh->lEta, &eta);
            DMDAVecRestoreArray(da,  mesh->lAj, &aj);
            DMDAVecRestoreArray(fda, ueqn->lUcat, &ucat);
            DMDAVecRestoreArray(fda, lm3->avgU, &um);
            DMDAVecRestoreArray(da,  peqn->lP, &p);

            lm3->avgWeight++;
        }

        // write fields
        write3LMFields(acquisition);
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode write3LMPoints(acquisition_ *acquisition)
{
    mesh_  *mesh  = acquisition->access->mesh;
    clock_ *clock = acquisition->access->clock;
    data3LM *lm3  = acquisition->LM3;

    PetscPrintf(mesh->MESH_COMM, "   writing 3LM mesh...\n");

    PetscMPIInt rank;   MPI_Comm_rank(mesh->MESH_COMM, &rank);

    word   lm3FolderName     = "./postProcessing/" + mesh->meshName + "/3LM";
    word   lm3FolderTimeName = "./postProcessing/" + mesh->meshName + "/3LM/" + getStartTimeName(clock);
    word   pointFileName     = lm3FolderTimeName + "/points";

    // create directories
    if
    (
        clock->it == clock->itStart && !rank
    )
    {
        errno = 0;
        PetscInt dirRes;

        dirRes = mkdir(lm3FolderName.c_str(), 0777);
        if(dirRes != 0 && errno != EEXIST)
        {
            char error[512];
            sprintf(error, "could not create %s directory\n", lm3FolderName.c_str());
            fatalErrorInFunction("write3LMPoints",  error);
        }
        dirRes = mkdir(lm3FolderTimeName.c_str(), 0777);
        if(dirRes != 0 && errno != EEXIST)
        {
            char error[512];
            sprintf(error, "could not create %s directory\n", lm3FolderTimeName.c_str());
            fatalErrorInFunction("write3LMPoints",  error);
        }

        // write a file containing the start time for checkpoint read in case of restart
        FILE *f;
        word fieldName = lm3FolderName + "/restartReadTime";
        f = fopen(fieldName.c_str(), "w");

        if(!f)
        {
            char error[512];
            sprintf(error, "cannot open file %s\n", fieldName.c_str());
            fatalErrorInFunction("write3LMPoints",  error);
        }

        fprintf(f, "restartReadTime\t\t%s\n", (getStartTimeName(clock)).c_str());

        fclose(f);
    }

    // write 3LM mesh points
    if(!rank)
    {
        FILE *fp = fopen(pointFileName.c_str(), "w");
        if(!fp)
        {
           char error[512];
            sprintf(error, "cannot open file postProcessing/3LM/points\n");
            fatalErrorInFunction("write3LMPoints",  error);
        }
        else
        {
            // write header lines

            PetscFPrintf(mesh->MESH_COMM, fp, "Points given as table of (xyz) coordinates where each line\n");
            PetscFPrintf(mesh->MESH_COMM, fp, "is an array of points in the spanwise direction and each\n");
            PetscFPrintf(mesh->MESH_COMM, fp, "column is an array of points in the streamwise direction\n\n");
            PetscFPrintf(mesh->MESH_COMM, fp, "x: streamwise direction at hub height\n");
            PetscFPrintf(mesh->MESH_COMM, fp, "y: spanwise direction at hub height\n");
            PetscFPrintf(mesh->MESH_COMM, fp, "z: non-meaningful direction (always zero)\n\n");

            // write mesh points
            for(PetscInt pk=0; pk<lm3->nstw; pk++)
            {
                for(PetscInt pi=0; pi<lm3->nspw; pi++)
                {
                    PetscFPrintf(mesh->MESH_COMM, fp, "(%*.2lf %*.2lf %*.2lf) ", -15, lm3->points[pk][pi].x, -10, lm3->points[pk][pi].y, 10, lm3->points[pk][pi].z);
                }
                // new line
                PetscFPrintf(mesh->MESH_COMM, fp, "\n");
            }

            fclose(fp);
        }
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode write3LMFields(acquisition_ *acquisition)
{
    mesh_   *mesh  = acquisition->access->mesh;
    clock_  *clock = acquisition->access->clock;
    data3LM *lm3   = acquisition->LM3;
    io_     *io    = acquisition->access->io;
    flags_  *flags = acquisition->access->flags;

    word   lm3FolderTimeName = "./postProcessing/" + mesh->meshName + "/3LM/" + getStartTimeName(clock);

    // check if must write
    if(io->runTimeWrite)
    {
        PetscMPIInt rank;   MPI_Comm_rank(mesh->MESH_COMM, &rank);

        // write 3LM mesh points
        if(!rank)
        {
            for(PetscInt l=0; l<3; l++)
            {
                // get this level pointer
                level3LM *lev = lm3->levels[l];

                // write velocity
                {
                    char fileName[256];
                    sprintf(fileName, "%s/U_L%ld",lm3FolderTimeName.c_str(), l+1);

                    FILE *fp = fopen(fileName, "w");
                    if(!fp)
                    {
                       char error[512];
                        sprintf(error, "cannot open file %s\n", fileName);
                        fatalErrorInFunction("write3LMFields",  error);
                    }
                    else
                    {
                        // write header lines

                        PetscFPrintf(mesh->MESH_COMM, fp, "U given as table of (x y z) values for each point, where each\n");
                        PetscFPrintf(mesh->MESH_COMM, fp, "line is an array of points in the spanwise direction and each\n");
                        PetscFPrintf(mesh->MESH_COMM, fp, "column is an array of points in the streamwise direction\n\n");

                        // write mesh points
                        for(PetscInt pk=0; pk<lm3->nstw; pk++)
                        {
                            for(PetscInt pi=0; pi<lm3->nspw; pi++)
                            {
                                PetscFPrintf(mesh->MESH_COMM, fp, "(%*.4lf %*.4lf %*.4lf) ", -15, lev->U[pk][pi].x, -10, lev->U[pk][pi].y, 10, lev->U[pk][pi].z);
                            }
                            // new line
                            PetscFPrintf(mesh->MESH_COMM, fp, "\n");
                        }

                        fclose(fp);
                    }
                }

                // write pressure
                {
                    char fileName[256];
                    sprintf(fileName, "%s/P_L%ld",lm3FolderTimeName.c_str(), l+1);

                    FILE *fp = fopen(fileName, "w");
                    if(!fp)
                    {
                       char error[512];
                        sprintf(error, "cannot open file %s\n", fileName);
                        fatalErrorInFunction("write3LMFields",  error);
                    }
                    else
                    {
                        // write header lines

                        PetscFPrintf(mesh->MESH_COMM, fp, "P given as table of values for each point, where each\n");
                        PetscFPrintf(mesh->MESH_COMM, fp, "line is an array of points in the spanwise direction and each\n");
                        PetscFPrintf(mesh->MESH_COMM, fp, "column is an array of points in the streamwise direction\n\n");

                        // write mesh points
                        for(PetscInt pk=0; pk<lm3->nstw; pk++)
                        {
                            for(PetscInt pi=0; pi<lm3->nspw; pi++)
                            {
                                PetscFPrintf(mesh->MESH_COMM, fp, "%*.4lf ", -15, lev->P[pk][pi]);
                            }
                            // new line
                            PetscFPrintf(mesh->MESH_COMM, fp, "\n");
                        }

                        fclose(fp);
                    }
                }
            }

            // write TBL height
            if(flags->isTeqnActive)
            {
                char fileName[256];
                sprintf(fileName, "%s/TBL",lm3FolderTimeName.c_str());

                FILE *fp = fopen(fileName, "w");
                if(!fp)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName);
                    fatalErrorInFunction("write3LMFields",  error);
                }
                else
                {
                    // write header lines

                    PetscFPrintf(mesh->MESH_COMM, fp, "etaBL given as table of values for each point, where each\n");
                    PetscFPrintf(mesh->MESH_COMM, fp, "line is an array of points in the spanwise direction and each\n");
                    PetscFPrintf(mesh->MESH_COMM, fp, "column is an array of points in the streamwise direction\n\n");

                    // write mesh points
                    for(PetscInt pk=0; pk<lm3->nstw; pk++)
                    {
                        for(PetscInt pi=0; pi<lm3->nspw; pi++)
                        {
                            PetscFPrintf(mesh->MESH_COMM, fp, "%*.4lf ", -15, lm3->etaTBL[pk][pi]);
                        }
                        // new line
                        PetscFPrintf(mesh->MESH_COMM, fp, "\n");
                    }

                    fclose(fp);
                }
            }

            // write LBL height
            if(flags->isTeqnActive)
            {
                char fileName[256];
                sprintf(fileName, "%s/LBL",lm3FolderTimeName.c_str());

                FILE *fp = fopen(fileName, "w");
                if(!fp)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName);
                    fatalErrorInFunction("write3LMFields",  error);
                }
                else
                {
                    // write header lines

                    PetscFPrintf(mesh->MESH_COMM, fp, "etaBL given as table of values for each point, where each\n");
                    PetscFPrintf(mesh->MESH_COMM, fp, "line is an array of points in the spanwise direction and each\n");
                    PetscFPrintf(mesh->MESH_COMM, fp, "column is an array of points in the streamwise direction\n\n");

                    // write mesh points
                    for(PetscInt pk=0; pk<lm3->nstw; pk++)
                    {
                        for(PetscInt pi=0; pi<lm3->nspw; pi++)
                        {
                            PetscFPrintf(mesh->MESH_COMM, fp, "%*.4lf ", -15, lm3->etaLBL[pk][pi]);
                        }
                        // new line
                        PetscFPrintf(mesh->MESH_COMM, fp, "\n");
                    }

                    fclose(fp);
                }
            }

            // write IBL height
            if(flags->isTeqnActive)
            {
                char fileName[256];
                sprintf(fileName, "%s/IBL",lm3FolderTimeName.c_str());

                FILE *fp = fopen(fileName, "w");
                if(!fp)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName);
                    fatalErrorInFunction("write3LMFields",  error);
                }
                else
                {
                    // write header lines

                    PetscFPrintf(mesh->MESH_COMM, fp, "etaBL given as table of values for each point, where each\n");
                    PetscFPrintf(mesh->MESH_COMM, fp, "line is an array of points in the spanwise direction and each\n");
                    PetscFPrintf(mesh->MESH_COMM, fp, "column is an array of points in the streamwise direction\n\n");

                    // write mesh points
                    for(PetscInt pk=0; pk<lm3->nstw; pk++)
                    {
                        for(PetscInt pi=0; pi<lm3->nspw; pi++)
                        {
                            PetscFPrintf(mesh->MESH_COMM, fp, "%*.4lf ", -15, lm3->etaIBL[pk][pi]);
                        }
                        // new line
                        PetscFPrintf(mesh->MESH_COMM, fp, "\n");
                    }

                    fclose(fp);
                }
            }
        }
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode findAvgLineIds(acquisition_ *acquisition)
{
    mesh_  *mesh  = acquisition->access->mesh;
    data3LM *lm3  = acquisition->LM3;

    DM               da = mesh->da, fda = mesh->fda;
    DMDALocalInfo    info = mesh->info;
    PetscInt         xs = info.xs, xe = info.xs + info.xm;
    PetscInt         ys = info.ys, ye = info.ys + info.ym;
    PetscInt         zs = info.zs, ze = info.zs + info.zm;
    PetscInt         mx = info.mx, my = info.my, mz = info.mz;

    PetscInt         lxs, lxe, lys, lye, lzs, lze;
    PetscInt         i, j, k, pi, pk, r;

    Cmpnts           ***cent;

    PetscReal        ts, te;

    PetscMPIInt      nprocs; MPI_Comm_size(mesh->MESH_COMM, &nprocs);
    PetscMPIInt      rank;   MPI_Comm_rank(mesh->MESH_COMM, &rank);

    lxs = xs; if (xs==0) lxs = xs+1; lxe = xe; if (xe==mx) lxe = xe-1;
    lys = ys; if (ys==0) lys = ys+1; lye = ye; if (ye==my) lye = ye-1;
    lzs = zs; if (zs==0) lzs = zs+1; lze = ze; if (ze==mz) lze = ze-1;

    // After this function every processor has information about the closest cell
    // to each point of the 3LM mesh. The z of the 3LM points is meaningless since
    // 3LM is a 2D model (x,y) for each one of the three layers. As a consequence,
    // only the i and k indices at each closest cell are meaningful, they define a
    // vertical line of cells in the mesh, on which the average must be done for
    // those cells whose cell center height is between hStart and hEnd.

    PetscPrintf(mesh->MESH_COMM, "   build avg lines - cell interceptions ");

    PetscTime(&ts);

    // max perturbation amplitude
    PetscReal maxPerturb  = 1e-10;

    // processor perturbation (changes between processors)
    PetscReal procContrib = maxPerturb * ((PetscReal)rank + 1) / (PetscReal)nprocs;

    std::vector<std::vector<PetscReal>>  gdist(lm3->nstw);
    std::vector<std::vector<PetscReal>>  ldist(lm3->nstw);
    std::vector<std::vector<cellIds>>    lclosestCells(lm3->nstw);

    for(pk=0; pk<lm3->nstw; pk++)
    {
        lclosestCells[pk].resize(lm3->nspw);
        ldist[pk].resize(lm3->nspw);
        gdist[pk].resize(lm3->nspw);

        for(pi=0; pi<lm3->nspw; pi++)
        {
            gdist[pk][pi] = 1e20;
            ldist[pk][pi] = 1e20;

            lclosestCells[pk][pi].i = 0;
            lclosestCells[pk][pi].j = 0;
            lclosestCells[pk][pi].k = 0;
        }
    }

    DMDAVecGetArray(fda, mesh->lCent, &cent);

    // loop over 3LM grid points
    for(pk=0; pk<lm3->nstw; pk++)
    {
        for(pi=0; pi<lm3->nspw; pi++)
        {
            // find the cell closest to this 3LM mesh point on this processor
            PetscReal minDistMag = 1e20;
            cellIds   closestCell;

            Cmpnts perturbVec;
                   perturbVec.x = procContrib;
                   perturbVec.y = procContrib;
                   perturbVec.z = procContrib;
            Cmpnts point        = nSub(lm3->points[pk][pi], perturbVec);

            // loop over this processor mesh points
            for(k=lzs; k<lze; k++)
            for(j=lys; j<lye; j++)
            for(i=lxs; i<lxe; i++)
            {
                // compute distance from this cell center
                Cmpnts dist = nSub(point, cent[k][j][i]);

                // compute distance magnitue
                PetscReal distMag = nMag(dist);

                if(distMag < minDistMag)
                {
                    minDistMag = distMag;
                    lclosestCells[pk][pi].i = i;
                    lclosestCells[pk][pi].j = j;
                    lclosestCells[pk][pi].k = k;
                }
            }

            // save this processor minimum
            ldist[pk][pi] = minDistMag;
        }
    }

    // scatter the minimum dist to all processors
    for(pk=0; pk<lm3->nstw; pk++)
    {
        MPI_Allreduce(&ldist[pk][0], &gdist[pk][0], lm3->nspw, MPIU_REAL, MPIU_MIN, mesh->MESH_COMM);
    }

    // now compare the lists, where those agree this processor controls this 3LM line
    for(pk=0; pk<lm3->nstw; pk++)
    {
        for(pi=0; pi<lm3->nspw; pi++)
        {
            if(gdist[pk][pi] == ldist[pk][pi])
            {
                // do nothing: idx have been found on this processor
            }
            else
            {
                // zero ids back
                lclosestCells[pk][pi].i = 0;
                lclosestCells[pk][pi].j = 0;
                lclosestCells[pk][pi].k = 0;
            }
        }

        MPI_Allreduce(&(lclosestCells[pk][0]), &(lm3->closestCells[pk][0]), 3*lm3->nspw, MPIU_INT, MPI_SUM, mesh->MESH_COMM);

        std::vector<PetscReal>  ().swap(gdist[pk]);
        std::vector<PetscReal>  ().swap(ldist[pk]);
        std::vector<cellIds>    ().swap(lclosestCells[pk]);
    }

    PetscTime(&te);

    PetscPrintf(mesh->MESH_COMM, "in %lf s\n", te-ts);

    PetscTime(&ts);

    PetscPrintf(mesh->MESH_COMM, "   found sampling plane for BL detection ");

    PetscReal lminDist  = 1e20, gminDist  = 1e20;
    PetscReal lkminDist = 0,    gkminDist = 0;

    i = std::floor((lxs+lxe)/2.0);
    j = std::floor((lys+lye)/2.0);

    for(k=lzs; k<lze; k++)
    {
        PetscReal dist = fabs(cent[k][j][i].x - lm3->xSample) + procContrib;

        if(dist < lminDist)
        {
            lminDist = dist;
            lkminDist = k;
        }
    }

    MPI_Allreduce(&lminDist, &gminDist, 1, MPIU_REAL, MPIU_MIN, mesh->MESH_COMM);

    if(lminDist != gminDist)
    {
        lkminDist = 0;
    }

    MPI_Allreduce(&lkminDist, &gkminDist, 1, MPIU_INT, MPI_MAX, mesh->MESH_COMM);

    lm3->kSample = gkminDist;

    PetscTime(&te);

    PetscPrintf(mesh->MESH_COMM, "in %lf s (kSample = %ld)\n", te-ts, lm3->kSample);

    DMDAVecRestoreArray(fda, mesh->lCent, &cent);

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode averagingABLInitialize(domain_ *domain)
{
    // ABL averaging is done on the background mesh only
    acquisition_ *acquisition = domain[0].acquisition;

    if(acquisition->isAverageABLActive)
    {

          // check if temperature transport is active
          /*
          if(!acquisition->access->flags->isTeqnActive)
          {
              char error[512];
              sprintf(error, "ABL averaging not available without temperature transport (set potentialT to true)");
              fatalErrorInFunction("averagingABLInitialize",  error);
          }
          */

          // check if les is active
          if(!acquisition->access->flags->isLesActive)
          {
              char error[512];
              sprintf(error, "ABL averaging not available without les closure (set les to true)");
              fatalErrorInFunction("averagingABLInitialize",  error);
          }

        // allocate memory
        PetscMalloc(sizeof(dataABL), &(acquisition->statisticsABL));
        dataABL       *ablStat = acquisition->statisticsABL;

        clock_        *clock   = acquisition->access->clock;
        mesh_         *mesh    = acquisition->access->mesh;

        ueqn_         *ueqn    = acquisition->access->ueqn;
        teqn_         *teqn;
        les_          *les;

        if(acquisition->access->flags->isTeqnActive)
        {
            teqn = acquisition->access->teqn;
        }

        if(acquisition->access->flags->isLesActive)
        {
            les = acquisition->access->les;
        }

        DM            da = mesh->da, fda = mesh->fda;
        DMDALocalInfo info = mesh->info;

        PetscInt      xs = info.xs, xe = info.xs + info.xm;
        PetscInt      ys = info.ys, ye = info.ys + info.ym;
        PetscInt      zs = info.zs, ze = info.zs + info.zm;
        PetscInt      mx = info.mx, my = info.my, mz = info.mz;

        PetscMPIInt   rank, nProcs;
        PetscInt      i, j, k, l;
        PetscInt      lxs, lxe, lys, lye, lzs, lze;

        Vec           Coor;

        PetscReal     lxmin, lymin, lzmin,       // local min coordinates
                      lxmax, lymax, lzmax,       // local max coordinates
                      xmin, ymin, zmin,          // global min coordinates
                      xmax, ymax, zmax;          // global max coordinates

        Cmpnts        ***coor, ***cent;          // point and cell center coordinates
        PetscReal     ***aj;

        char          dataLoc[256], fileName[500];

        lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
        lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
        lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

        MPI_Comm_rank(mesh->MESH_COMM, &rank);
        MPI_Comm_size(mesh->MESH_COMM, &nProcs);

        PetscPrintf(mesh->MESH_COMM, "Creating ABL statistics acquisition system...");

        // read averaging parameters
        readDictDouble("control.dat", "-avgABLPeriod", &(ablStat->avgPrd));
        readDictDouble("control.dat", "-avgABLStartTime", &(ablStat->avgStartTime));

        // create directories
        if
        (
            clock->it == clock->itStart && !rank
        )
        {
            word averageFolder = "./postProcessing/" + mesh->meshName + "/averaging";
            errno = 0;
            PetscInt dirRes = mkdir(averageFolder.c_str(), 0777);
            if(dirRes != 0 && errno != EEXIST)
            {
                char error[512];
                sprintf(error, "could not create %s directory",averageFolder.c_str());
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                errno = 0;
                word timeName = averageFolder + "/" + getTimeName(clock);

                // construct the timeName
                new(&(ablStat->timeName)) std::string{};
                ablStat->timeName = timeName;

                dirRes = mkdir(timeName.c_str(), 0777);
                if(dirRes != 0 && errno != EEXIST)
                {
                   char error[512];
                    sprintf(error, "could not create %s directory\n", timeName.c_str());
                    fatalErrorInFunction("averagingABLInitialize",  error);
                }
                else if(errno == EEXIST)
                {
                    remove_subdirs(mesh->MESH_COMM, timeName.c_str());
                }
            }
        }

        // find cell levels: the wall normal direction is assumed to be the j direction in curv. coords
        // obviously this kind of averaging only works for cartesian meshes, for which the flow
        // has invariant wall parallel statistics.

        DMDAVecGetArray(fda, mesh->lCent, &cent);
        DMDAVecGetArray(da,  mesh->lAj,   &aj);

        // the vertical direction is the j direction in curvilinear coordinates
        PetscInt nLevels = my-2;

        std::vector<PetscReal> lLevels(nLevels);
        std::vector<PetscReal> gLevels(nLevels);
        std::vector<PetscReal> lVolumes(nLevels);
        std::vector<PetscReal> gVolumes(nLevels);
        std::vector<PetscInt>  lCells(nLevels);
        std::vector<PetscInt>  gCells(nLevels);

        for(l=0; l<nLevels; l++)
        {
            lLevels[l]  = 0.0;
            gLevels[l]  = 0.0;
            lVolumes[l] = 0.0;
            gVolumes[l] = 0.0;
            lCells[l]   = 0;
            gCells[l]   = 0;
        }

        for (k=lzs; k<lze; k++)
        {
            for (j=lys; j<lye; j++)
            {
                for (i=lxs; i<lxe; i++)
                {
                    lLevels[j-1]  += (cent[k][j][i].z - mesh->grndLevel);
                    lVolumes[j-1] += 1 / aj[k][j][i];
                    lCells[j-1]++;
                }
            }
        }

        MPI_Allreduce(&lLevels[0], &gLevels[0], nLevels, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);
        MPI_Allreduce(&lVolumes[0], &gVolumes[0], nLevels, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);
        MPI_Allreduce(&lCells[0], &gCells[0], nLevels, MPIU_INT, MPI_SUM, mesh->MESH_COMM);

        for(l=0; l<nLevels; l++)
        {
            gLevels[l] = gLevels[l] / gCells[l];
        }

        DMDAVecRestoreArray(da,  mesh->lAj,  &aj);
        DMDAVecRestoreArray(fda, mesh->lCent, &cent);

        // allocate data members
        ablStat->cellLevels     = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->totVolPerLevel = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->totCelPerLevel = (PetscInt* )malloc(sizeof(PetscInt ) * nLevels);
        ablStat->UMean          = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->VMean          = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->WMean          = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->nutMean        = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->ksgsMean       = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);

        ablStat->uuMean         = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->uvMean         = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->uwMean         = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->vvMean         = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->vwMean         = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->wwMean         = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);

        ablStat->wuuMean        = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->wuvMean        = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->wuwMean        = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->wvvMean        = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->wvwMean        = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->wwwMean        = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);

        ablStat->R11Mean        = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->R12Mean        = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->R13Mean        = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->R22Mean        = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->R23Mean        = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
        ablStat->R33Mean        = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);

        VecDuplicate(ueqn->Ucat,  &(ablStat->UPrime)); VecSet(ablStat->UPrime, 0.);

        if(acquisition->access->flags->isTeqnActive)
        {
            ablStat->TMean          = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);

            ablStat->TuMean         = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
            ablStat->TvMean         = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
            ablStat->TwMean         = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);

            ablStat->diffTMean       = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);

            ablStat->q1Mean         = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
            ablStat->q2Mean         = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);
            ablStat->q3Mean         = (PetscReal*)malloc(sizeof(PetscReal) * nLevels);                

            VecDuplicate(teqn->Tmprt, &(ablStat->TPrime)); VecSet(ablStat->TPrime, 0.);
        }

        // set the already available data members
        for(l=0; l<nLevels; l++)
        {
            ablStat->cellLevels[l]     = gLevels[l];
            ablStat->totVolPerLevel[l] = gVolumes[l];
            ablStat->totCelPerLevel[l] = gCells[l];

            //PetscPrintf(mesh->MESH_COMM, "   level %ld: h = %lf, nCells = %ld, totVol = %lf\n", l+1, ablStat->cellLevels[l], ablStat->totCelPerLevel[l], ablStat->totVolPerLevel[l]);
        }

        FILE *f;

        // create the ABL averaging files
        if
        (
            clock->it == clock->itStart && !rank
        )
        {
            // hLevelsCell file
            sprintf(fileName, "%s/hLevelsCell", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                for(l=0; l<nLevels; l++)
                {
                    fprintf(f, "%.5lf\t", ablStat->cellLevels[l]);
                }
                fprintf(f, "\n");

                fclose(f);
            }

            // nu_SGS_mean file
            sprintf(fileName, "%s/nu_SGS_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // kSGS_mean file
            sprintf(fileName, "%s/k_SGS_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            if(acquisition->access->flags->isTeqnActive)
            {
                if(acquisition->access->flags->isLesActive && 
                   (les->model == AMD   || 
                    les->model == DSM   || 
                    les->model == DLASI || 
                    les->model == DLASD || 
                    les->model == DPASD ||
                    les->model == BAMD))
                {
                    // q1_mean file
                    sprintf(fileName, "%s/q1_mean", ablStat->timeName.c_str());
                    f = fopen(fileName, "w");

                    if(!f)
                    {
                        char error[530];
                        sprintf(error, "cannot open file %s\n", fileName);
                        fatalErrorInFunction("averagingABLInitialize",  error);
                    }
                    else
                    {
                        fclose(f);
                    }

                    // q2_mean file
                    sprintf(fileName, "%s/q2_mean", ablStat->timeName.c_str());
                    f = fopen(fileName, "w");

                    if(!f)
                    {
                        char error[530];
                        sprintf(error, "cannot open file %s\n", fileName);
                        fatalErrorInFunction("averagingABLInitialize",  error);
                    }
                    else
                    {
                        fclose(f);
                    }

                    // q3_mean file
                    sprintf(fileName, "%s/q3_mean", ablStat->timeName.c_str());
                    f = fopen(fileName, "w");

                    if(!f)
                    {
                        char error[530];
                        sprintf(error, "cannot open file %s\n", fileName);
                        fatalErrorInFunction("averagingABLInitialize",  error);
                    }
                    else
                    {
                        fclose(f);
                    }

                    // diffT_mean file
                    sprintf(fileName, "%s/diffT_mean", ablStat->timeName.c_str());
                    f = fopen(fileName, "w");

                    if(!f)
                    {
                        char error[530];
                        sprintf(error, "cannot open file %s\n", fileName);
                        fatalErrorInFunction("averagingABLInitialize",  error);
                    }
                    else
                    {
                        fclose(f);
                    }
                }

                // T_mean file
                sprintf(fileName, "%s/T_mean", ablStat->timeName.c_str());
                f = fopen(fileName, "w");

                if(!f)
                {
                    char error[530];
                    sprintf(error, "cannot open file %s\n", fileName);
                    fatalErrorInFunction("averagingABLInitialize",  error);
                }
                else
                {
                    fclose(f);
                }

                // Tu_mean file
                sprintf(fileName, "%s/Tu_mean", ablStat->timeName.c_str());
                f = fopen(fileName, "w");

                if(!f)
                {
                    char error[530];
                    sprintf(error, "cannot open file %s\n", fileName);
                    fatalErrorInFunction("averagingABLInitialize",  error);
                }
                else
                {
                    fclose(f);
                }

                // Tv_mean file
                sprintf(fileName, "%s/Tv_mean", ablStat->timeName.c_str());
                f = fopen(fileName, "w");

                if(!f)
                {
                    char error[530];
                    sprintf(error, "cannot open file %s\n", fileName);
                    fatalErrorInFunction("averagingABLInitialize",  error);
                }
                else
                {
                    fclose(f);
                }

                // Tw_mean file
                sprintf(fileName, "%s/Tw_mean", ablStat->timeName.c_str());
                f = fopen(fileName, "w");

                if(!f)
                {
                    char error[530];
                    sprintf(error, "cannot open file %s\n", fileName);
                    fatalErrorInFunction("averagingABLInitialize",  error);
                }
                else
                {
                    fclose(f);
                }
            }

            // R11_mean file
            sprintf(fileName, "%s/R11_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // R12_mean file
            sprintf(fileName, "%s/R12_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // R13_mean file
            sprintf(fileName, "%s/R13_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // R22_mean file
            sprintf(fileName, "%s/R22_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // R23_mean file
            sprintf(fileName, "%s/R23_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // R33_mean file
            sprintf(fileName, "%s/R33_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // U_mean file
            sprintf(fileName, "%s/U_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // uu_mean file
            sprintf(fileName, "%s/uu_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // uv_mean file
            sprintf(fileName, "%s/uv_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // uw_mean file
            sprintf(fileName, "%s/uw_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // V_mean file
            sprintf(fileName, "%s/V_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // vv_mean file
            sprintf(fileName, "%s/vv_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // vw_mean file
            sprintf(fileName, "%s/vw_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // W_mean file
            sprintf(fileName, "%s/W_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // wuu_mean file
            sprintf(fileName, "%s/wuu_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // wuv_mean file
            sprintf(fileName, "%s/wuv_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // wuw_mean file
            sprintf(fileName, "%s/wuw_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // wvv_mean file
            sprintf(fileName, "%s/wvv_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // wvw_mean file
            sprintf(fileName, "%s/wvw_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // ww_mean file
            sprintf(fileName, "%s/ww_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }

            // www_mean file
            sprintf(fileName, "%s/www_mean", ablStat->timeName.c_str());
            f = fopen(fileName, "w");

            if(!f)
            {
                char error[530];
                sprintf(error, "cannot open file %s\n", fileName);
                fatalErrorInFunction("averagingABLInitialize",  error);
            }
            else
            {
                fclose(f);
            }
        }

        PetscPrintf(mesh->MESH_COMM, "done\n\n");
    }

    return(0);
}

//***************************************************************************************************************//

PetscErrorCode writeAveragingABL(domain_ *domain)
{
    // ABL averaging is done on the background mesh only
    acquisition_ *acquisition = domain[0].acquisition;

    if(acquisition->isAverageABLActive)
    {
        PetscInt    accumulateAvg   = 0;

        clock_  *clock   = acquisition->access->clock;
        dataABL *ablStat = acquisition->statisticsABL;

        PetscReal startTimeAvg    = ablStat->avgStartTime;
        PetscReal timeIntervalAvg = ablStat->avgPrd;

        // check if must accumulate averaged fields
        if(mustWrite(clock->time, startTimeAvg, timeIntervalAvg) || (clock->it == clock->itStart) )
        {
            accumulateAvg = 1;
        }

        if(accumulateAvg)
        {
            mesh_   *mesh    = acquisition->access->mesh;
            ueqn_   *ueqn    = acquisition->access->ueqn;
            les_    *les     = acquisition->access->les;
            teqn_   *teqn;

            if(acquisition->access->flags->isTeqnActive)
            {
                teqn    = acquisition->access->teqn;
            }

            DM            da = mesh->da, fda = mesh->fda;
            DMDALocalInfo info = mesh->info;

            PetscInt      xs = info.xs, xe = info.xs + info.xm;
            PetscInt      ys = info.ys, ye = info.ys + info.ym;
            PetscInt      zs = info.zs, ze = info.zs + info.zm;
            PetscInt      mx = info.mx, my = info.my, mz = info.mz;

            PetscMPIInt   rank, nProcs;
            PetscInt      i, j, k, l;
            PetscInt      lxs, lxe, lys, lye, lzs, lze;

            Cmpnts        ***ucat, ***uprime;           // cartesian vel. and fluct. part
            Cmpnts        ***csi, ***eta, ***zet;
            PetscReal     ***tmprt, ***tprime, ***nut, ***ksg;  // potential temp. and fluct. part and turb. visc.
            PetscReal     ***aj, ***nvert, ***meshTag, ***lkt;

            word          fileName;

            PetscReal     te, ts;

            PetscReal      nu = acquisition->access->constants->nu;

            PetscTime(&ts);

            lxs = xs; lxe = xe; if (xs==0) lxs = xs+1; if (xe==mx) lxe = xe-1;
            lys = ys; lye = ye; if (ys==0) lys = ys+1; if (ye==my) lye = ye-1;
            lzs = zs; lze = ze; if (zs==0) lzs = zs+1; if (ze==mz) lze = ze-1;

            MPI_Comm_rank(mesh->MESH_COMM, &rank);
            MPI_Comm_size(mesh->MESH_COMM, &nProcs);

            DMDAVecGetArray(da,  mesh->lAj,       &aj);
            DMDAVecGetArray(da,  mesh->lNvert,    &nvert);
            DMDAVecGetArray(da,  mesh->lmeshTag,  &meshTag);
            DMDAVecGetArray(fda, mesh->lCsi,      &csi);
            DMDAVecGetArray(fda, mesh->lEta,      &eta);
            DMDAVecGetArray(fda, mesh->lZet,      &zet);
            DMDAVecGetArray(fda, ueqn->lUcat,     &ucat);

            DMDAVecGetArray(da,  les->lNu_t,      &nut);
            DMDAVecGetArray(da,  les->lKsgs,      &ksg);

            DMDAVecGetArray(fda, ablStat->UPrime, &uprime);

            if(acquisition->access->flags->isTeqnActive)
            {
                DMDAVecGetArray(da,  teqn->lTmprt,    &tmprt);
                DMDAVecGetArray(da,  ablStat->TPrime, &tprime);

                if (acquisition->access->flags->isLesActive && 
                   (les->model == AMD   || 
                    les->model == DSM   || 
                    les->model == DLASI || 
                    les->model == DLASD || 
                    les->model == DPASD ||
                    les->model == BAMD))
                {
                    DMDAVecGetArray(da,  les->lk_t, &lkt);
                }
            }

            PetscInt nLevels = my-2;

            std::vector<Cmpnts> lVelocity(nLevels);
            std::vector<Cmpnts> gVelocity(nLevels);
            std::vector<PetscReal> lnut(nLevels);
            std::vector<PetscReal> gnut(nLevels);
            std::vector<PetscReal> lkSGS(nLevels);
            std::vector<PetscReal> gkSGS(nLevels);
            std::vector<PetscReal> ldiffT(nLevels);
            std::vector<PetscReal> gdiffT(nLevels);
            std::vector<PetscReal> lTemperature(nLevels);
            std::vector<PetscReal> gTemperature(nLevels);

            for(l=0; l<nLevels; l++)
            {
                lVelocity[l].x = lVelocity[l].y = lVelocity[l].z = 0.0;
                gVelocity[l].x = gVelocity[l].y = gVelocity[l].z = 0.0;

                lnut[l] = 0.0;
                gnut[l] = 0.0;

                lkSGS[l] = 0.0;
                gkSGS[l] = 0.0;

                if(acquisition->access->flags->isTeqnActive)
                {
                    lTemperature[l] = 0.0;
                    gTemperature[l] = 0.0;

                    ldiffT[l] = 0.0;
                    gdiffT[l] = 0.0;
                }
            }

            for (k=lzs; k<lze; k++)
            {
                for (j=lys; j<lye; j++)
                {
                    for (i=lxs; i<lxe; i++)
                    {
                        lVelocity[j-1].x  += ucat[k][j][i].x / aj[k][j][i];
                        lVelocity[j-1].y  += ucat[k][j][i].y / aj[k][j][i];
                        lVelocity[j-1].z  += ucat[k][j][i].z / aj[k][j][i];

                        lnut[j-1]         += nut[k][j][i]    / aj[k][j][i];
                        lkSGS[j-1]        += ksg[k][j][i]    / aj[k][j][i];

                        if(acquisition->access->flags->isTeqnActive)
                        {
                            lTemperature[j-1] += tmprt[k][j][i]  / aj[k][j][i];

                            if (acquisition->access->flags->isLesActive && 
                               (les->model == AMD   || 
                                les->model == DSM   || 
                                les->model == DLASI || 
                                les->model == DLASD || 
                                les->model == DPASD ||
                                les->model == BAMD))
                            {
                                ldiffT[j-1] += lkt[k][j][i]/ aj[k][j][i];
                            }
                        }
                    }
                }
            }

            MPI_Allreduce(&lVelocity[0], &gVelocity[0], 3*nLevels, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);
            MPI_Allreduce(&lnut[0], &gnut[0], nLevels, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);
            MPI_Allreduce(&lkSGS[0], &gkSGS[0], nLevels, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);

            if(acquisition->access->flags->isTeqnActive)
            {
                MPI_Allreduce(&lTemperature[0], &gTemperature[0], nLevels, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);

                if (acquisition->access->flags->isLesActive && 
                   (les->model == AMD   || 
                    les->model == DSM   || 
                    les->model == DLASI || 
                    les->model == DLASD || 
                    les->model == DPASD ||
                    les->model == BAMD))
                {
                    MPI_Allreduce(&ldiffT[0], &gdiffT[0], nLevels, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);
                }
            }

            for(l=0; l<nLevels; l++)
            {
                PetscReal totVolPerLevel = ablStat->totVolPerLevel[l];

                ablStat->UMean[l]    = gVelocity[l].x / totVolPerLevel;
                ablStat->VMean[l]    = gVelocity[l].y / totVolPerLevel;
                ablStat->WMean[l]    = gVelocity[l].z / totVolPerLevel;
                ablStat->nutMean[l]  = gnut[l] / totVolPerLevel;
                ablStat->ksgsMean[l] = gkSGS[l] / totVolPerLevel;

                if(acquisition->access->flags->isTeqnActive)
                {
                    ablStat->TMean[l]   = gTemperature[l] / totVolPerLevel;

                    if (acquisition->access->flags->isLesActive && 
                       (les->model == AMD   || 
                        les->model == DSM   || 
                        les->model == DLASI || 
                        les->model == DLASD || 
                        les->model == DPASD ||
                        les->model == BAMD))
                    {
                        ablStat->diffTMean[l]   = gdiffT[l] / totVolPerLevel;
                    }
                }
            }

            // compute fluctuating fields
            for (k=lzs; k<lze; k++)
            {
                for (j=lys; j<lye; j++)
                {
                    for (i=lxs; i<lxe; i++)
                    {
                        uprime[k][j][i].x = ucat[k][j][i].x - ablStat->UMean[j-1];
                        uprime[k][j][i].y = ucat[k][j][i].y - ablStat->VMean[j-1];
                        uprime[k][j][i].z = ucat[k][j][i].z - ablStat->WMean[j-1];

                        if(acquisition->access->flags->isTeqnActive)
                        {
                            tprime[k][j][i]   = tmprt[k][j][i]  - ablStat->TMean[j-1];
                        }
                    }
                }
            }

            // compute the mean of the fluctuating fields to output
            std::vector<symmTensor> lS(nLevels);
            std::vector<symmTensor> gS(nLevels);
            std::vector<symmTensor> lSw(nLevels);
            std::vector<symmTensor> gSw(nLevels);
            std::vector<symmTensor> lR(nLevels);
            std::vector<symmTensor> gR(nLevels);
            std::vector<Cmpnts>     lTU(nLevels);
            std::vector<Cmpnts>     gTU(nLevels);
            std::vector<Cmpnts>     lq(nLevels);
            std::vector<Cmpnts>     gq(nLevels);

            for(l=0; l<nLevels; l++)
            {
                // set to zero
                lS[l].xx  = lS[l].xy  = lS[l].xz  = lS[l].yy = lS[l].yz = lS[l].zz = 0.0;
                gS[l].xx  = gS[l].xy  = gS[l].xz  = gS[l].yy = gS[l].yz = gS[l].zz = 0.0;
                lSw[l].xx = lSw[l].xy = lSw[l].xz = lSw[l].yy = lSw[l].yz = lSw[l].zz = 0.0;
                gSw[l].xx = gSw[l].xy = gSw[l].xz = gSw[l].yy = gSw[l].yz = gSw[l].zz = 0.0;
                lR[l].xx = lR[l].xy = lR[l].xz = lR[l].yy = lR[l].yz = lR[l].zz = 0.0;
                gR[l].xx = gR[l].xy = gR[l].xz = gR[l].yy = gR[l].yz = gR[l].zz = 0.0;

                if(acquisition->access->flags->isTeqnActive)
                {
                    lTU[l].x  = lTU[l].y  = lTU[l].z  = 0.0;
                    gTU[l].x  = gTU[l].y  = gTU[l].z  = 0.0;
                    lq[l].x   = lq[l].y   = lq[l].z  = 0.0;
                    gq[l].x   = gq[l].y   = gq[l].z  = 0.0;       
                }
            }

            PetscReal volCell;
            PetscReal tprimeCell;
            Cmpnts    uprimeCell;

            for (k=lzs; k<lze; k++)
            {
                for (j=lys; j<lye; j++)
                {
                    for (i=lxs; i<lxe; i++)
                    {
                        // pre-set base variables for speed
                        PetscReal dudc, dvdc, dwdc,
                                  dude, dvde, dwde,
                                  dudz, dvdz, dwdz;
                        PetscReal du_dx, du_dy, du_dz,
                                  dv_dx, dv_dy, dv_dz,
                                  dw_dx, dw_dy, dw_dz;
                        PetscReal ajc  = aj[k][j][i];

                        PetscReal csi0 = csi[k][j][i].x,
                                  csi1 = csi[k][j][i].y,
                                  csi2 = csi[k][j][i].z;
                        PetscReal eta0 = eta[k][j][i].x,
                                  eta1 = eta[k][j][i].y,
                                  eta2 = eta[k][j][i].z;
                        PetscReal zet0 = zet[k][j][i].x,
                                  zet1 = zet[k][j][i].y,
                                  zet2 = zet[k][j][i].z;

                        // pre-set variables for speed
                        volCell      = 1.0 / ajc;

                        uprimeCell.x = uprime[k][j][i].x;
                        uprimeCell.y = uprime[k][j][i].y;
                        uprimeCell.z = uprime[k][j][i].z;

                        if(acquisition->access->flags->isTeqnActive)
                        {
                            tprimeCell   = tprime[k][j][i];
                        }

                        Compute_du_center
                        (
                            mesh,
                            i, j, k, mx, my, mz, ucat, nvert, meshTag, &dudc,
                            &dvdc, &dwdc, &dude, &dvde, &dwde, &dudz, &dvdz, &dwdz
                        );

                        Compute_du_dxyz
                        (
                            mesh,
                            csi0, csi1, csi2, eta0, eta1, eta2, zet0,
                            zet1, zet2, ajc, dudc, dvdc, dwdc, dude, dvde, dwde,
                            dudz, dvdz, dwdz, &du_dx, &dv_dx, &dw_dx, &du_dy,
                            &dv_dy, &dw_dy, &du_dz, &dv_dz, &dw_dz
                        );

                        // compute statistics multipling by the volume
                        lS[j-1].xx  += uprimeCell.x * uprimeCell.x * volCell;
                        lS[j-1].xy  += uprimeCell.x * uprimeCell.y * volCell;
                        lS[j-1].xz  += uprimeCell.x * uprimeCell.z * volCell;
                        lS[j-1].yy  += uprimeCell.y * uprimeCell.y * volCell;
                        lS[j-1].yz  += uprimeCell.y * uprimeCell.z * volCell;
                        lS[j-1].zz  += uprimeCell.z * uprimeCell.z * volCell;

                        lSw[j-1].xx += uprimeCell.z * uprimeCell.x * uprimeCell.x * volCell;
                        lSw[j-1].xy += uprimeCell.z * uprimeCell.x * uprimeCell.y * volCell;
                        lSw[j-1].xz += uprimeCell.z * uprimeCell.x * uprimeCell.z * volCell;
                        lSw[j-1].yy += uprimeCell.z * uprimeCell.y * uprimeCell.y * volCell;
                        lSw[j-1].yz += uprimeCell.z * uprimeCell.y * uprimeCell.z * volCell;
                        lSw[j-1].zz += uprimeCell.z * uprimeCell.z * uprimeCell.z * volCell;

                        if(acquisition->access->flags->isTeqnActive)
                        {
                            lTU[j-1].x  += tprimeCell * uprimeCell.x * volCell;
                            lTU[j-1].y  += tprimeCell * uprimeCell.y * volCell;
                            lTU[j-1].z  += tprimeCell * uprimeCell.z * volCell;
                            
                            PetscReal dtdc, dtde, dtdz;
                            PetscReal dt_dx, dt_dy, dt_dz;

                            Compute_dscalar_center
                            (
                                mesh,
                                i, j, k,
                                mx, my, mz,
                                tmprt, nvert, meshTag, 
                                &dtdc, &dtde, &dtdz
                            );

                            Compute_dscalar_dxyz
                            (
                                mesh,
                                csi0, csi1, csi2,
                                eta0, eta1, eta2,
                                zet0, zet1, zet2,
                                ajc,
                                dtdc, dtde, dtdz,
                                &dt_dx, &dt_dy, &dt_dz
                            );

                            if (acquisition->access->flags->isLesActive && 
                               (les->model == AMD   || 
                                les->model == DSM   || 
                                les->model == DLASI || 
                                les->model == DLASD || 
                                les->model == DPASD ||
                                les->model == BAMD))
                            {
                                PetscReal diffT = lkt[k][j][i];

                                lq[j-1].x  += ( - diffT * dt_dx) * volCell;
                                lq[j-1].y  += ( - diffT * dt_dy) * volCell;
                                lq[j-1].z  += ( - diffT * dt_dz) * volCell;
                            }

                        }

                        // PetscReal tke   = 0.5 * (uprimeCell.x * uprimeCell.x + uprimeCell.y * uprimeCell.y + uprimeCell.z * uprimeCell.z);
                        PetscReal ksgs  = ksg[k][j][i];
                        PetscReal nuEff = nut[k][j][i];

                        lR[j-1].xx += (2.0/3.0 * ksgs - 2.0 * nuEff * du_dx) * volCell;
                        lR[j-1].xy += ( - nuEff * (dv_dx + du_dy)) * volCell;
                        lR[j-1].xz += ( - nuEff * (dw_dx + du_dz)) * volCell;
                        lR[j-1].yy += (2.0/3.0 * ksgs - 2.0 * nuEff * dv_dy) * volCell;
                        lR[j-1].yz += ( - nuEff * (dv_dz + dw_dy)) * volCell;
                        lR[j-1].zz += (2.0/3.0 * ksgs - 2.0 * nuEff * dw_dz) * volCell;
                    }
                }
            }

            if (les->model == BAMD || les->model == BV)
            {

                for (k = lzs; k < lze; k++)
                for (j = lys; j < lye; j++)
                for (i = lxs; i < lxe; i++)
                {
                    /* Skip solid cells */
                    if ( isIBMSolidCell(k, j, i, nvert) )
                    {
                        continue;
                    }

                    // get 1/V at the i-face
                    PetscReal ajc = aj[k][j][i];

                    // pre-set variables for speed
                    volCell      = 1.0 / ajc;
                    
                   PetscReal csi0 = csi[k][j][i].x, csi1 = csi[k][j][i].y, csi2 = csi[k][j][i].z;
                   PetscReal eta0 = eta[k][j][i].x, eta1 = eta[k][j][i].y, eta2 = eta[k][j][i].z;
                   PetscReal zet0 = zet[k][j][i].x, zet1 = zet[k][j][i].y, zet2 = zet[k][j][i].z;

                    PetscReal filter, test_filter;                         // grid filter and dynamic model filter

                    PetscReal u[3][3][3] ,   v[3][3][3] ,   w[3][3][3];    // cartesian velocity
                    
                    PetscReal uu[3][3][3]  , uv[3][3][3]  , uw[3][3][3];   //         |uu uv uw|
                    
                    PetscReal vu[3][3][3]  , vv[3][3][3]  , vw[3][3][3];   // tensor: |vu vv vw|
                    
                    PetscReal wu[3][3][3]  , wv[3][3][3]  , ww[3][3][3];   //         |wu wv ww|
                    
                    PetscInt p, q, r;

                    for (p = -1; p <= 1; p++)
                    for (q = -1; q <= 1; q++)
                    for (r = -1; r <= 1; r++)
                    {
                        PetscInt R = r + 1, Q = q + 1, P = p + 1;
                        PetscInt K = k + r, J = j + q, I = i + p;

                        //cartesian velocity
                        u[R][Q][P] = ucat[K][J][I].x;
                        v[R][Q][P] = ucat[K][J][I].y;
                        w[R][Q][P] = ucat[K][J][I].z;
                    
                        //uu tensor components
                        
                        uu[R][Q][P] = u[R][Q][P] * u[R][Q][P];
                        uv[R][Q][P] = u[R][Q][P] * v[R][Q][P];
                        uw[R][Q][P] = u[R][Q][P] * w[R][Q][P];

                        vu[R][Q][P] = v[R][Q][P] * u[R][Q][P];
                        vv[R][Q][P] = v[R][Q][P] * v[R][Q][P];
                        vw[R][Q][P] = v[R][Q][P] * w[R][Q][P];

                        wu[R][Q][P] = w[R][Q][P] * u[R][Q][P];
                        wv[R][Q][P] = w[R][Q][P] * v[R][Q][P];
                        ww[R][Q][P] = w[R][Q][P] * w[R][Q][P];
                    }

                    //Build filter weights (using a binomial 3x3x3 kernel)
                    
                    PetscReal coef[3][3][3] = 
                    {
                        0.015625, 0.03125, 0.015625,
                        0.03125, 0.0625, 0.03125,
                        0.015625, 0.03125, 0.015625,
                    
                    
                        0.03125, 0.0625, 0.03125,
                        0.0625, 0.125, 0.0625,
                        0.03125, 0.0625, 0.03125,
                    
                    
                        0.015625, 0.03125, 0.015625,
                        0.03125, 0.0625, 0.03125,
                        0.015625, 0.03125, 0.015625
                    };

                    PetscReal weight[3][3][3];

                    PetscReal sum_vol = 0;

                    for (p = -1; p <= 1; p++)
                    for (q = -1; q <= 1; q++)
                    for (r = -1; r <= 1; r++)
                    {
                        PetscInt R = r + 1, Q = q + 1, P = p + 1;
            
                        PetscInt K = k + r, J = j + q, I = i + p;
                        
                        if 
                        (
                            (isFluidCell(K, J, I, nvert) || isIBMFluidCell(K, J, I, nvert)) &&
                            
                            (I != 0 && I != mx-1 && J != 0 && J != my-1 && K != 0 && K != mz-1))

                        {

                            sum_vol += (1.0/aj[K][J][I]) * 8.0 * coef[R][Q][P];
                            weight[R][Q][P] = 1;
                        
                        } 
                        
                        else 
                        {
                            weight[R][Q][P] = 0;
                        }
                    
                    }
                    
                    //Apply test filter to local velocity fields
                    
                    PetscReal _u = integrateTestfilterSimpson(u, weight);
                    PetscReal _v = integrateTestfilterSimpson(v, weight);
                    PetscReal _w = integrateTestfilterSimpson(w, weight);
                    
                    //Apply test filter to product
                    PetscReal _uu = integrateTestfilterSimpson(uu, weight);
                    PetscReal _uv = integrateTestfilterSimpson(uv, weight);
                    PetscReal _uw = integrateTestfilterSimpson(uw, weight);
                    
                    PetscReal _vu = integrateTestfilterSimpson(vu, weight);
                    PetscReal _vv = integrateTestfilterSimpson(vv, weight);
                    PetscReal _vw = integrateTestfilterSimpson(vw, weight);

                    PetscReal _wu = integrateTestfilterSimpson(wu, weight);
                    PetscReal _wv = integrateTestfilterSimpson(wv, weight);
                    PetscReal _ww = integrateTestfilterSimpson(ww, weight);

                    //Sum the Bardina SGS stress ---
                    //tau_ij = test-filtered(u_i*u_j) - (test-filtered(u_i))*(test-filtered(u_j))
                    //and store the full 3x3 tensor in tauSGSCat.
                    
                    lR[j-1].xx += (_uu - _u*_u) * volCell;
                    lR[j-1].xy += (_uv - _u*_v) * volCell;
                    lR[j-1].xz += (_uw - _u*_w) * volCell;
                    lR[j-1].yy += (_vv - _v*_v) * volCell;
                    lR[j-1].yz += (_vw - _v*_w) * volCell;
                    lR[j-1].zz += (_ww - _w*_w) * volCell;
                } 

                if(acquisition->access->flags->isTeqnActive)
                {
                    for (k = lzs; k < lze; k++)
                    for (j = lys; j < lye; j++)
                    for (i = lxs; i < lxe; i++)
                    {
                        /* Skip solid cells */
                        if( isIBMSolidCell(k, j, i, nvert) || isZeroedCell(k, j, i, meshTag))
                        {
                            continue;
                        }

                        // get 1/V at the i-face
                        PetscReal ajc = aj[k][j][i];

                        // pre-set variables for speed
                        volCell      = 1.0 / ajc;

                        PetscReal u[3][3][3] ,   v[3][3][3] ,   w[3][3][3];    // cartesian velocity
                        
                        PetscReal utheta[3][3][3]  , vtheta[3][3][3]  , wtheta[3][3][3]  ;
                        
                        PetscReal theta[3][3][3]  ;
                                    
                        PetscInt p, q, r;

                        for (p = -1; p <= 1; p++)
                        for (q = -1; q <= 1; q++)
                        for (r = -1; r <= 1; r++)
                        {
                            PetscInt R = r + 1, Q = q + 1, P = p + 1;
                            PetscInt K = k + r, J = j + q, I = i + p;

                            //cartesian velocity
                            u[R][Q][P] = ucat[K][J][I].x;
                            v[R][Q][P] = ucat[K][J][I].y;
                            w[R][Q][P] = ucat[K][J][I].z;

                            theta[R][Q][P] = tmprt[K][J][I];

                            utheta[R][Q][P] = u[R][Q][P] * theta[R][Q][P];
                            vtheta[R][Q][P] = v[R][Q][P] * theta[R][Q][P];
                            wtheta[R][Q][P] = w[R][Q][P] * theta[R][Q][P];
                        }

                        PetscReal weight[3][3][3];

                        for (p = -1; p <= 1; p++)
                        for (q = -1; q <= 1; q++)
                        for (r = -1; r <= 1; r++)
                        {
                            PetscInt R = r + 1, Q = q + 1, P = p + 1;
                
                            PetscInt K = k + r, J = j + q, I = i + p;
                            
                            if 
                            (
                                (isFluidCell(K, J, I, nvert) || isIBMFluidCell(K, J, I, nvert)) &&
                                
                                (I != 0 && I != mx-1 && J != 0 && J != my-1 && K != 0 && K != mz-1))

                            {
                                weight[R][Q][P] = 1;                
                            } 
                            
                            else 
                            {
                                weight[R][Q][P] = 0;
                            }
                        
                        }
                        
                        //Apply test filter to local velocity fields
                        
                        PetscReal _u = integrateTestfilterSimpson(u, weight);
                        PetscReal _v = integrateTestfilterSimpson(v, weight);
                        PetscReal _w = integrateTestfilterSimpson(w, weight);

                        PetscReal _theta = integrateTestfilterSimpson(theta, weight);

                        //Apply test filter to product
                        PetscReal _utheta = integrateTestfilterSimpson(utheta, weight);        
                        PetscReal _vtheta = integrateTestfilterSimpson(vtheta, weight);
                        PetscReal _wtheta = integrateTestfilterSimpson(wtheta, weight);

                        //Compute the Bardina SGS stress ---
                        //q_i = test-filtered(U_i*theta) - (test-filtered(U_i))*(test-filtered(theta))
                        
                        lq[j-1].x += (_utheta - _u*_theta) * volCell;   
                        lq[j-1].y += (_vtheta - _v*_theta) * volCell;   
                        lq[j-1].z += (_wtheta - _w*_theta) * volCell;   
                    } 
                }
            }
            
            // sum statistics over processors
            MPI_Allreduce(&lS[0],  &gS[0],  6*nLevels, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);
            MPI_Allreduce(&lSw[0], &gSw[0], 6*nLevels, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);
            MPI_Allreduce(&lR[0],  &gR[0],  6*nLevels, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);

            if(acquisition->access->flags->isTeqnActive)
            {
                MPI_Allreduce(&lTU[0], &gTU[0], 3*nLevels, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);

                if (acquisition->access->flags->isLesActive && 
                   (les->model == AMD   || 
                    les->model == DSM   || 
                    les->model == DLASI || 
                    les->model == DLASD || 
                    les->model == DPASD ||
                    les->model == BAMD))
                {
                    MPI_Allreduce(&lq[0], &gq[0], 3*nLevels, MPIU_REAL, MPIU_SUM, mesh->MESH_COMM);
                }
            }

            // store statistics after dividing for the total volume per level
            for (l=0; l<nLevels; l++)
            {
                PetscReal totVolPerLevel = ablStat->totVolPerLevel[l];

                ablStat->uuMean[l] = gS[l].xx / totVolPerLevel;
                ablStat->uvMean[l] = gS[l].xy / totVolPerLevel;
                ablStat->uwMean[l] = gS[l].xz / totVolPerLevel;
                ablStat->vvMean[l] = gS[l].yy / totVolPerLevel;
                ablStat->vwMean[l] = gS[l].yz / totVolPerLevel;
                ablStat->wwMean[l] = gS[l].zz / totVolPerLevel;

                ablStat->wuuMean[l] = gSw[l].xx / totVolPerLevel;
                ablStat->wuvMean[l] = gSw[l].xy / totVolPerLevel;
                ablStat->wuwMean[l] = gSw[l].xz / totVolPerLevel;
                ablStat->wvvMean[l] = gSw[l].yy / totVolPerLevel;
                ablStat->wvwMean[l] = gSw[l].yz / totVolPerLevel;
                ablStat->wwwMean[l] = gSw[l].zz / totVolPerLevel;

                ablStat->R11Mean[l] = gR[l].xx / totVolPerLevel;
                ablStat->R12Mean[l] = gR[l].xy / totVolPerLevel;
                ablStat->R13Mean[l] = gR[l].xz / totVolPerLevel;
                ablStat->R22Mean[l] = gR[l].yy / totVolPerLevel;
                ablStat->R23Mean[l] = gR[l].yz / totVolPerLevel;
                ablStat->R33Mean[l] = gR[l].zz / totVolPerLevel;

                if(acquisition->access->flags->isTeqnActive)
                {
                    ablStat->TuMean[l] = gTU[l].x / totVolPerLevel;
                    ablStat->TvMean[l] = gTU[l].y / totVolPerLevel;
                    ablStat->TwMean[l] = gTU[l].z / totVolPerLevel;

                    if (acquisition->access->flags->isLesActive && 
                       (les->model == AMD   || 
                        les->model == DSM   || 
                        les->model == DLASI || 
                        les->model == DLASD || 
                        les->model == DPASD ||
                        les->model == BAMD))
                    {
                        ablStat->q1Mean[l] = gq[l].x / totVolPerLevel;
                        ablStat->q2Mean[l] = gq[l].y / totVolPerLevel;
                        ablStat->q3Mean[l] = gq[l].z / totVolPerLevel;
                    }
                }
            }

            // correct modeled stress tensor at the wall
            if(acquisition->access->flags->isAblActive)
            {
                PetscReal z0        = acquisition->access->abl->hRough;
                PetscReal uMag_tmp  = sqrt(ablStat->UMean[0] * ablStat->UMean[0] + ablStat->VMean[0] * ablStat->VMean[0]);
                PetscReal uStar_tmp = 0.4 * uMag_tmp / log(ablStat->cellLevels[0] / z0);
                ablStat->R13Mean[0] = -uStar_tmp * uStar_tmp * ablStat->UMean[0] / uMag_tmp;
                ablStat->R23Mean[0] = -uStar_tmp * uStar_tmp * ablStat->VMean[0] / uMag_tmp;
            }

            DMDAVecRestoreArray(da,  mesh->lAj,       &aj);
            DMDAVecRestoreArray(da,  mesh->lNvert,    &nvert);
            DMDAVecRestoreArray(da,  mesh->lmeshTag,  &meshTag);
            DMDAVecRestoreArray(fda, mesh->lCsi,      &csi);
            DMDAVecRestoreArray(fda, mesh->lEta,      &eta);
            DMDAVecRestoreArray(fda, mesh->lZet,      &zet);
            DMDAVecRestoreArray(fda, ueqn->lUcat,     &ucat);
            DMDAVecRestoreArray(da,  les->lNu_t,      &nut);
            DMDAVecRestoreArray(da,  les->lKsgs,      &ksg);
            DMDAVecRestoreArray(fda, ablStat->UPrime, &uprime);

            if(acquisition->access->flags->isTeqnActive)
            {
                DMDAVecRestoreArray(da,  teqn->lTmprt,    &tmprt);
                DMDAVecRestoreArray(da,  ablStat->TPrime, &tprime);

                if (acquisition->access->flags->isLesActive && 
                   (les->model == AMD   || 
                    les->model == DSM   || 
                    les->model == DLASI || 
                    les->model == DLASD || 
                    les->model == DPASD ||
                    les->model == BAMD))
                {
                    DMDAVecRestoreArray(da,  les->lk_t, &lkt);
                }
            }



            // clean the allocated vectors
            std::vector<Cmpnts> ().swap(lVelocity);
            std::vector<Cmpnts> ().swap(gVelocity);
            std::vector<PetscReal> ().swap(lnut);
            std::vector<PetscReal> ().swap(gnut);
            std::vector<PetscReal> ().swap(lkSGS);
            std::vector<PetscReal> ().swap(gkSGS);
            std::vector<PetscReal> ().swap(ldiffT);
            std::vector<PetscReal> ().swap(gdiffT);
            std::vector<symmTensor> ().swap(lS);
            std::vector<symmTensor> ().swap(gS);
            std::vector<symmTensor> ().swap(lSw);
            std::vector<symmTensor> ().swap(gSw);
            std::vector<symmTensor> ().swap(lR);
            std::vector<symmTensor> ().swap(gR);

            std::vector<PetscReal> ().swap(lTemperature);
            std::vector<PetscReal> ().swap(gTemperature);
            std::vector<Cmpnts>     ().swap(lTU);
            std::vector<Cmpnts>     ().swap(gTU);
            std::vector<Cmpnts>     ().swap(lq);
            std::vector<Cmpnts>     ().swap(gq);

            // write statistics to files

            FILE *f;

            // create the ABL averaging files
            if
            (
                !rank
            )
            {
                // nu_SGS_mean file
                fileName = ablStat->timeName + "/nu_SGS_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->nutMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }
        
                // k_SGS_mean file
                fileName = ablStat->timeName + "/k_SGS_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->ksgsMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                if(acquisition->access->flags->isTeqnActive)
                {
                    if (acquisition->access->flags->isLesActive && 
                       (les->model == AMD   || 
                        les->model == DSM   || 
                        les->model == DLASI || 
                        les->model == DLASD || 
                        les->model == DPASD ||
                        les->model == BAMD))
                    {
                        // q1_mean file
                        fileName = ablStat->timeName + "/q1_mean";
                        f = fopen(fileName.c_str(), "a");

                        if(!f)
                        {
                        char error[512];
                            sprintf(error, "cannot open file %s\n", fileName.c_str());
                            fatalErrorInFunction("writeAveragingABL",  error);
                        }
                        else
                        {
                            fprintf(f, "%.5lf\t", clock->time);
                            fprintf(f, "%.5lf\t", clock->dt);
                            for(l=0; l<nLevels; l++)
                            {
                                fprintf(f, "%.5lf\t", ablStat->q1Mean[l]);
                            }
                            fprintf(f, "\n");
                            fclose(f);
                        }

                        // q2_mean file
                        fileName = ablStat->timeName + "/q2_mean";
                        f = fopen(fileName.c_str(), "a");

                        if(!f)
                        {
                        char error[512];
                            sprintf(error, "cannot open file %s\n", fileName.c_str());
                            fatalErrorInFunction("writeAveragingABL",  error);
                        }
                        else
                        {
                            fprintf(f, "%.5lf\t", clock->time);
                            fprintf(f, "%.5lf\t", clock->dt);
                            for(l=0; l<nLevels; l++)
                            {
                                fprintf(f, "%.5lf\t", ablStat->q2Mean[l]);
                            }
                            fprintf(f, "\n");
                            fclose(f);
                        }

                        // q3_mean file
                        fileName = ablStat->timeName + "/q3_mean";
                        f = fopen(fileName.c_str(), "a");

                        if(!f)
                        {
                        char error[512];
                            sprintf(error, "cannot open file %s\n", fileName.c_str());
                            fatalErrorInFunction("writeAveragingABL",  error);
                        }
                        else
                        {
                            fprintf(f, "%.5lf\t", clock->time);
                            fprintf(f, "%.5lf\t", clock->dt);
                            for(l=0; l<nLevels; l++)
                            {
                                fprintf(f, "%.5lf\t", ablStat->q3Mean[l]);
                            }
                            fprintf(f, "\n");
                            fclose(f);
                        }

                        // diffT_mean file
                        fileName = ablStat->timeName + "/diffT_mean";
                        f = fopen(fileName.c_str(), "a");

                        if(!f)
                        {
                        char error[512];
                            sprintf(error, "cannot open file %s\n", fileName.c_str());
                            fatalErrorInFunction("writeAveragingABL",  error);
                        }
                        else
                        {
                            fprintf(f, "%.5lf\t", clock->time);
                            fprintf(f, "%.5lf\t", clock->dt);
                            for(l=0; l<nLevels; l++)
                            {
                                fprintf(f, "%.5lf\t", ablStat->diffTMean[l]);
                            }
                            fprintf(f, "\n");
                            fclose(f);
                        }

                    }
                    
                    // T_mean file
                    fileName = ablStat->timeName + "/T_mean";
                    f = fopen(fileName.c_str(), "a");

                    if(!f)
                    {
                       char error[512];
                        sprintf(error, "cannot open file %s\n", fileName.c_str());
                        fatalErrorInFunction("writeAveragingABL",  error);
                    }
                    else
                    {
                        fprintf(f, "%.5lf\t", clock->time);
                        fprintf(f, "%.5lf\t", clock->dt);
                        for(l=0; l<nLevels; l++)
                        {
                            fprintf(f, "%.5lf\t", ablStat->TMean[l]);
                        }
                        fprintf(f, "\n");
                        fclose(f);
                    }

                    // Tu_mean file
                    fileName = ablStat->timeName + "/Tu_mean";
                    f = fopen(fileName.c_str(), "a");

                    if(!f)
                    {
                       char error[512];
                        sprintf(error, "cannot open file %s\n", fileName.c_str());
                        fatalErrorInFunction("writeAveragingABL",  error);
                    }
                    else
                    {
                        fprintf(f, "%.5lf\t", clock->time);
                        fprintf(f, "%.5lf\t", clock->dt);
                        for(l=0; l<nLevels; l++)
                        {
                            fprintf(f, "%.5lf\t", ablStat->TuMean[l]);
                        }
                        fprintf(f, "\n");
                        fclose(f);
                    }

                    // Tv_mean file
                    fileName = ablStat->timeName + "/Tv_mean";
                    f = fopen(fileName.c_str(), "a");

                    if(!f)
                    {
                       char error[512];
                        sprintf(error, "cannot open file %s\n", fileName.c_str());
                        fatalErrorInFunction("writeAveragingABL",  error);
                    }
                    else
                    {
                        fprintf(f, "%.5lf\t", clock->time);
                        fprintf(f, "%.5lf\t", clock->dt);
                        for(l=0; l<nLevels; l++)
                        {
                            fprintf(f, "%.5lf\t", ablStat->TvMean[l]);
                        }
                        fprintf(f, "\n");
                        fclose(f);
                    }

                    // Tw_mean file
                    fileName = ablStat->timeName + "/Tw_mean";
                    f = fopen(fileName.c_str(), "a");

                    if(!f)
                    {
                       char error[512];
                        sprintf(error, "cannot open file %s\n", fileName.c_str());
                        fatalErrorInFunction("writeAveragingABL",  error);
                    }
                    else
                    {
                        fprintf(f, "%.5lf\t", clock->time);
                        fprintf(f, "%.5lf\t", clock->dt);
                        for(l=0; l<nLevels; l++)
                        {
                            fprintf(f, "%.5lf\t", ablStat->TwMean[l]);
                        }
                        fprintf(f, "\n");
                        fclose(f);
                    }
                }

                // R11_mean file
                fileName = ablStat->timeName + "/R11_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.6lf\t", ablStat->R11Mean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // R12_mean file
                fileName = ablStat->timeName + "/R12_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.6lf\t", ablStat->R12Mean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // R13_mean file
                fileName = ablStat->timeName + "/R13_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.6lf\t", ablStat->R13Mean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // R22_mean file
                fileName = ablStat->timeName + "/R22_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.6lf\t", ablStat->R22Mean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // R23_mean file
                fileName = ablStat->timeName + "/R23_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.6lf\t", ablStat->R23Mean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // R33_mean file
                fileName = ablStat->timeName + "/R33_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.6lf\t", ablStat->R33Mean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // U_mean file
                fileName = ablStat->timeName + "/U_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->UMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // uu_mean file
                fileName = ablStat->timeName + "/uu_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->uuMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // uv_mean file
                fileName = ablStat->timeName + "/uv_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->uvMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // uw_mean file
                fileName = ablStat->timeName + "/uw_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->uwMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // V_mean file
                fileName = ablStat->timeName + "/V_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->VMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // vv_mean file
                fileName = ablStat->timeName + "/vv_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->vvMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // vw_mean file
                fileName = ablStat->timeName + "/vw_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->vwMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // W_mean file
                fileName = ablStat->timeName + "/W_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->WMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // wuu_mean file
                fileName = ablStat->timeName + "/wuu_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->wuuMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // wuv_mean file
                fileName = ablStat->timeName + "/wuv_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->wuvMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // wuw_mean file
                fileName = ablStat->timeName + "/wuw_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->wuwMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // wvv_mean file
                fileName = ablStat->timeName + "/wvv_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->wvvMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // wvw_mean file
                fileName = ablStat->timeName + "/wvw_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->wvwMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // ww_mean file
                fileName = ablStat->timeName + "/ww_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->wwMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }

                // www_mean file
                fileName = ablStat->timeName + "/www_mean";
                f = fopen(fileName.c_str(), "a");

                if(!f)
                {
                   char error[512];
                    sprintf(error, "cannot open file %s\n", fileName.c_str());
                    fatalErrorInFunction("writeAveragingABL",  error);
                }
                else
                {
                    fprintf(f, "%.5lf\t", clock->time);
                    fprintf(f, "%.5lf\t", clock->dt);
                    for(l=0; l<nLevels; l++)
                    {
                        fprintf(f, "%.5lf\t", ablStat->wwwMean[l]);
                    }
                    fprintf(f, "\n");
                    fclose(f);
                }
            }

            PetscTime(&te);

            PetscPrintf(mesh->MESH_COMM, "Averaged ABL data in %lf s\n", te-ts);
        }
    }

    return(0);
}
