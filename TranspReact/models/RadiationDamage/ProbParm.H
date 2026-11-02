#ifndef PROB_PARM_H_
#define PROB_PARM_H_

#include <AMReX_REAL.H>
#include <AMReX_GpuMemory.H>
#include <Species.H>

using namespace amrex::literals;

struct ProbParm
{
    amrex::Real dcoeff[NUM_SPECIES];
    amrex::Real K[NUM_SPECIES];
    amrex::Real Riv[NUM_SPECIES];
    amrex::Real ksq[NUM_SPECIES];
    amrex::Real leftbc[NUM_SPECIES];
};
#endif
