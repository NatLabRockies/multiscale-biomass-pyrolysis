#ifndef _PROB_H_
#define _PROB_H_

#include <AMReX_Box.H>
#include <AMReX_FArrayBox.H>
#include <AMReX_Geometry.H>
#include <AMReX_ParmParse.H>
#include <Chemistry.H>
#include <ProbParm.H>
#include <UnivConstants.H>
#include <VarDefines.H>

using namespace amrex;

AMREX_INLINE
void amrex_probinit (ProbParm & h_prob_parm, ProbParm & d_prob_parm)
{
    // read problem specific parmparse parameters here
    amrex::ParmParse pp("prob");


    amrex::Vector<amrex::Real> diffcoeff(NUM_SPECIES);
    amrex::Vector<amrex::Real> Ki(NUM_SPECIES);
    amrex::Vector<amrex::Real> Riv(NUM_SPECIES);
    amrex::Vector<amrex::Real> ksqi(NUM_SPECIES);
    amrex::Vector<amrex::Real> lbc(NUM_SPECIES);

    pp.queryarr("dcoeff", diffcoeff);
    pp.queryarr("K", Ki);
    pp.queryarr("Riv", Riv);
    pp.queryarr("ksq", ksqi);
    pp.queryarr("leftbc", lbc);
    
    for(int i=0;i<NUM_SPECIES;i++)
    {
        h_prob_parm.dcoeff[i]=diffcoeff[i];
        h_prob_parm.K[i]=Ki[i];
        h_prob_parm.Riv[i]=Riv[i];
        h_prob_parm.ksq[i]=ksqi[i];
        h_prob_parm.leftbc[i]=lbc[i];
    } 

#ifdef AMREX_USE_GPU
    amrex::Gpu::htod_memcpy(&d_prob_parm, &h_prob_parm, sizeof(ProbParm));
#else
    std::memcpy(&d_prob_parm, &h_prob_parm, sizeof(ProbParm));
#endif

}

AMREX_GPU_DEVICE
AMREX_INLINE
void initcellmask(Box const& bx, Array4<Real> const& phi, 
        GeometryData const& geomdata,
        ProbParm *prob_parm)
{
        //initialize cell mask here instead of initdomaindata
        //to perform cell mask smoothing and avoid islands
        //and unresolved zones
}

AMREX_GPU_DEVICE
AMREX_INLINE
void initdomaindata(Box const& bx, Array4<Real> const& phi, 
        GeometryData const& geomdata,
        ProbParm *prob_parm)
{
    const auto lo = lbound(bx);
    const auto hi = ubound(bx);    

    const Real* AMREX_RESTRICT prob_lo = geomdata.ProbLo();
    const Real* AMREX_RESTRICT prob_hi = geomdata.ProbHi();
    const Real* AMREX_RESTRICT dx      = geomdata.CellSize();
    
#ifdef _OPENMP
#pragma omp parallel for collapse(2) if (GPU::notInLaunchRegion)
#endif
    for (int k = lo.z; k <= hi.z; ++k) 
    {
        for (int j = lo.y; j <= hi.y; ++j) 
        {
            Real z = prob_lo[2] + (0.5+k) * dx[2];
            Real y = prob_lo[1] + (0.5+j) * dx[1];
            AMREX_PRAGMA_SIMD
            for (int i = lo.x; i <= hi.x; ++i) 
            {
                Real x = prob_lo[0] + (0.5+i) * dx[0];

                for(int c=0;c<NUM_SPECIES;c++)
                {
                    phi(i,j,k,c)  = 0.0;
                }
                phi(i,j,k,CMASK_ID)=1.0;
            }
        }
    }
}
#endif
