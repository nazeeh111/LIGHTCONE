// Independent exact-integer enclosure for ||I - R A||_infinity.
// Realification uses the row sum of |real| + |imag|. See docs/certificates.md.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <complex>
#include <thread>
#include <vector>

namespace {
using Big = __int128_t;
using Z = std::complex<double>;
struct Pair { std::int64_t x,y; };
Big mag(Big x) {return x<0?-x:x;}

int encode(const Z* a, int n, bool transpose, std::vector<Pair>& dst, int& shift, Big& norm) {
    double max=0;
    for (int i=0;i<n*n;++i) {
        if (!std::isfinite(a[i].real()) || !std::isfinite(a[i].imag())) return 1;
        max=std::max(max,std::max(std::abs(a[i].real()),std::abs(a[i].imag())));
    }
    if (!(max>0)) return 1;
    int e;
    std::frexp(max,&e);
    shift=46-e;
    norm=0;
    for (int i=0;i<n;++i) {
        Big sum=0;
        for (int j=0;j<n;++j) {
            Z z=a[i*n+j];
            Pair v{std::int64_t(std::scalbn(z.real(),shift)),
                   std::int64_t(std::scalbn(z.imag(),shift))};
            sum+=mag(v.x)+mag(v.y);
            dst[transpose?j*n+i:i*n+j]=v;
        }
        norm=std::max(norm,sum);
    }
    return 0;
}
}

// Result is (out[0] + 2^64 out[1]) / 2^out[2]. No floating point norm estimates.
extern "C" int lc_defect(int n,const Z* R,const Z* A,int threads,std::uint64_t* out) {
    if (n<1 || n>4096 || !R || !A || !out || threads<1 || threads>64) return 1;
    try {
        std::vector<Pair> r(n*n),at(n*n);
        Big nr,na;
        int qr,qa;
        if (encode(R,n,false,r,qr,nr) || encode(A,n,true,at,qa,na)) return 2;
        int shift=qr+qa;
        if (shift<0 || shift>122) return 3;
        const Big one=Big(1)<<shift;
        std::vector<Big> sums(n);
        auto compute=[&](int slot) {
            for (int i=slot;i<n;i+=threads) {
                Big sum=0;
                for (int j=0;j<n;++j) {
                    Big x=0,y=0;
                    const Pair *a=r.data()+i*n,*b=at.data()+j*n;
                    for (int k=0;k<n;++k) {
                        x+=Big(a[k].x)*b[k].x-Big(a[k].y)*b[k].y;
                        y+=Big(a[k].x)*b[k].y+Big(a[k].y)*b[k].x;
                    }
                    sum+=mag(x-(i==j?one:0))+mag(y);
                }
                sums[i]=sum;
            }
        };
        std::vector<std::thread> pool;
        try { for (int i=1;i<threads;++i) pool.emplace_back(compute,i); }
        catch (...) {for (auto& t:pool) t.join();throw;}
        compute(0);
        for (auto& t:pool) t.join();
        Big err=*std::max_element(sums.begin(),sums.end())+2*n*(nr+na+2*n);
        out[0]=std::uint64_t(err); out[1]=std::uint64_t(err>>64); out[2]=shift;
        return 0;
    } catch (...) {return 4;}
}
