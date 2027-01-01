#include "lightcone/pivots.hpp"
#include "lightcone/c_api.h"
#include "lightcone/spectrum.hpp"
#include <string>
using namespace lightcone;
namespace {
thread_local std::string error;
std::span<const Complex> array(const void *ptr,std::size_t count) {
    if (!ptr) throw std::invalid_argument("null array");
    return {static_cast<const Complex*>(ptr),count};
}
}
extern "C" const char *lc_error() {return error.c_str();}
extern "C" void *lc_create(int n,const void *green,const void *drive,const void *probe,int depth,double scale) {
    try {
        if (n<=0 || n>20000) throw std::invalid_argument("invalid size");
        return new Pivots(n,array(green,std::size_t(n)*n),array(drive,n),array(probe,n),depth,scale);
    } catch (const std::exception& e) {error=e.what();return nullptr;}
}
extern "C" void lc_destroy(void *h) {delete static_cast<Pivots*>(h);}
extern "C" int lc_edit(void *h,int k,const int *ids,int accept,double *out) {
    try {
        if (!h || !out || k<0 || (k && !ids) || (!k && accept))
            throw std::invalid_argument("invalid edit call");
        auto& p=*static_cast<Pivots*>(h);
        auto z=k ? p.edit({ids,std::size_t(k)},bool(accept)) : p.read();
        out[0]=z.voltage.real(); out[1]=z.voltage.imag();
        out[2]=z.far.real(); out[3]=z.far.imag(); out[4]=z.pivot_ratio;
        out[5]=double(p.revision()); out[6]=p.pending(); out[7]=double(p.compactions());
        return 0;
    } catch (const std::exception& e) {error=e.what();return -1;}
}

#include "lightcone/family.hpp"
extern "C" int lc_sweep(int n,const void *matrix,int count,const int *offsets,
                        const int *ids,int workers,void *out) {
    try {
        if (!matrix || !offsets || !ids || !out || n<2 || n>20002 || count<=0
            || workers<1 || workers>64) throw std::invalid_argument("invalid sweep shape");
        sweep(n,static_cast<const Complex*>(matrix),count,offsets,ids,workers,
              static_cast<Complex*>(out));
        return 0;
    } catch (const std::exception& e) {error=e.what();return -1;}
}
extern "C" int lc_plan(int n,const void *matrix,const unsigned *controls,int bits,
                       const unsigned char* program,void *out) {
    try {
        if (n<2 || n>4098 || !matrix || !controls || bits<1 || bits>20 || !out)
            throw std::invalid_argument("invalid family shape");
        auto M=static_cast<const Complex*>(matrix);
        Family root{n,Vector(M,M+n*n),std::vector<unsigned>(controls,controls+n-2)};
        for (auto c:root.controls) if (c==0 || c>=(1u<<bits))
            throw std::invalid_argument("invalid family controller");
        root.visit(0,bits,0,static_cast<Complex*>(out),program);
        return 0;
    } catch (const std::exception& e) {error=e.what();return -1;}
}

extern "C" int lc_family(int n,const void *matrix,const unsigned *controls,int bits,void *out) {
    return lc_plan(n,matrix,controls,bits,nullptr,out);
}

extern "C" int lc_spectral_peaks(int ny,int nx,const double *p,const double *d,
                                 int ng,const double *x,int nt,const double *y,
                                 double *values,int *indices) {
    try {
        if (!p || !d || !x || !y || !values || !indices || ny<1 || ny>65 ||
            nx<1 || nx>129 || ng<1 || ng>1048576 || nt<1 || nt>1048576)
            throw std::invalid_argument("invalid spectral arguments");
        const auto entries=std::size_t(nx)*ny;
        const CosineResponse curve(ny,nx,{p,entries},{d,entries});
        const auto g=std::size_t(ng), t=std::size_t(nt);
        curve.peaks({x,g},{y,t},{values,t},{indices,t});
        return 0;
    } catch (const std::exception& e) { error=e.what(); return 1; }
}
