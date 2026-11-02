#ifndef MECHANISM_H
#define MECHANISM_H

#include <AMReX_Gpu.H>
#include <AMReX_REAL.H>

#define CV_ID 0
#define NUM_I_SPECIES 3
#define FIRST_I_SPECIES 1
#define NUM_SPECIES (NUM_I_SPECIES+1)

namespace tr_species
{
    extern amrex::Vector<std::string> specnames;
    void init();
    void close();
    int find_id(std::string specname);
}

#endif
