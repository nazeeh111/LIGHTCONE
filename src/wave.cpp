#include "lightcone/wave.hpp"
extern "C" long long lc_propagate(int x,int y,int z,int t,int p,const double* speed2,const double* damping,
    const int* pos,int source,int prune,const double* drive,const double* k,const double* cubic,double* out,
    const double* initial,const double* prior){
    try {return lightcone::Wave{x,y,z,t,p,speed2,damping,pos}.propagate(source,prune,drive,k,cubic,out,initial,prior);}
    catch (...) {return -1;}
}
extern "C" int lc_futures(int t,int p,int b,int workers,const double* g,const double* src,
                           const double* k,const double* cubic,double* out,const double* baseline){
    return lightcone::futures(t,p,b,workers,g,src,k,cubic,out,baseline);
}
