#include "lightcone/relax.hpp"
extern "C" int lc_relax(int nx,int ny,int nz,int steps,const double* weights,
                        const double* mass,const double* rhs,double* out) {
    if (nx<1 || ny<1 || nz<1 || nx>16384 || ny>16384 || nz>16384 || steps<1 ||
        !weights || !mass || !rhs || !out) return 1;
    try {
        auto n=std::size_t(nx)*ny*nz;
        lightcone::relax<double>(nx,ny,nz,{mass,n},{rhs,n},{weights,std::size_t(steps)},{out,n});
        return 0;
    } catch (...) {return 1;}
}
