//! \file  multiphaseAcquisition.h
//! \brief Data acquisition for multiphase-related quantities

#ifndef _MPHASEACQUISITION_H_
#define _MPHASEACQUISITION_H_

//! \brief Struct defining a generic section to save
struct multiphase
{
    PetscReal          timeStart;                  //!< start time of acquisition system
    word               intervalType;               //!< timeStep if sample at every time step, adjustableTime to enforce acquisition time interval
    PetscReal          timeInterval;               //!< acquisition time interval (overrides simulation time step if smaller), not used if intervalType = timeStep
};

#endif