// Enclose each component of C + A B using two 45-bit integer chunks.
// Only the central value is rounded to binary64. The caller adds an
// outward ulp allowance to the common absolute error returned in bound.
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <limits>
#include <vector>
#include <thread>

namespace {
using Z=std::complex<double>;
using Wide=__int128_t;
using Word=std::int64_t;
constexpr Word base=Word(1)<<45;
struct Pair { Word x,y,u,v; };

bool factor(double maximum,int& shift){
    if (!std::isfinite(maximum))return false;
    int e=0;
    std::frexp(maximum,&e);
    if (e < -160 || e > 160) return false;
    shift=45-e;
    return true;
}

bool encode(int m,int n,const Z* A,std::vector<Pair>& F,int& shift,bool transpose) {
    double largest=0;
    for(int i=0;i<m*n;i++) {
        auto z=A[i];
        if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))return false;
        largest=std::max({largest,std::abs(z.real()),std::abs(z.imag())});
    }
    if (!factor(largest,shift))return false;
    for(int i=0;i<m;i++)for(int j=0;j<n;j++) {
        auto z=A[i*n+j];
        const double a=std::scalbn(z.real(),shift),b=std::scalbn(z.imag(),shift);
        const Word x=Word(a),y=Word(b);
        F[transpose?j*m+i:i*n+j]={x,y,Word((a-x)*base),Word((b-y)*base)};
    }
    return true;
}
}

extern "C" int lc_product(int m,int n,int k,const Z* A,const Z* B,const Z* C,
                           int threads,Z* out,double* bound) {
    if (!A || !B || !out || !bound || m<1 || m>4096 || n<1 || n>4096 || k<1 ||
        k>4096 || threads<1 || threads>64 || !std::numeric_limits<double>::is_iec559)return 1;
    try {
        int a,b;
        std::vector<Pair> x(m*k),y(k*n);
        if(!encode(m,k,A,x,a,false) || !encode(k,n,B,y,b,true))return 2;
        const int bits=a+b;
        if (C) for(int i=0;i<m*n;i++)
            if (!(std::abs(std::scalbn(C[i].real(),bits))<0x1p120 &&
                  std::abs(std::scalbn(C[i].imag(),bits))<0x1p120))return 3;
        auto run=[&](int worker){
            for(int i=worker;i<m;i+=threads)for(int j=0;j<n;j++) {
                Wide re=0,im=0,lo=0,li=0;
                for(int t=0;t<k;t++){
                    const auto& p=x[i*k+t];const auto& q=y[j*k+t];
                    re+=Wide(p.x)*q.x-Wide(p.y)*q.y;
                    im+=Wide(p.x)*q.y+Wide(p.y)*q.x;
                    lo+=Wide(p.x)*q.u+Wide(p.u)*q.x-Wide(p.y)*q.v-Wide(p.v)*q.y;
                    li+=Wide(p.x)*q.v+Wide(p.u)*q.y+Wide(p.y)*q.u+Wide(p.v)*q.x;
                }
                re+=lo/base;im+=li/base;
                if(C) {
                    re+=Wide(std::scalbn(C[i*n+j].real(),bits));
                    im+=Wide(std::scalbn(C[i*n+j].imag(),bits));
                }
                out[i*n+j]=Z(std::scalbn(double(re),-bits),std::scalbn(double(im),-bits));
            }
        };
        std::vector<std::thread> pool;
        try {for(int i=1;i<std::min(threads,m);++i)pool.emplace_back(run,i);}
        catch (...) {for (auto& t:pool) t.join();throw;}
        run(0);
        for(auto& t:pool)t.join();
        *bound=std::scalbn(double(6*k+4),-bits);
        return 0;
    } catch (...) {return 4;}
}
