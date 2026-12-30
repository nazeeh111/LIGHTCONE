#pragma once
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <thread>
#include <vector>

namespace lightcone {
// Dimensionless pressure leapfrog on a zero-ghost box. A port can be a
// source, sensor, spring, feedback controller, or any combination of them.
struct Wave {
    int X,Y,Z,T,P;
    const double* speed2;
    const double* damping;
    const int* xyz;

    std::size_t count() const {return std::size_t(X)*Y*Z;}
    std::size_t index(int x,int y,int z) const {return (std::size_t(x)*Y+y)*Z+z;}
    void validate() const {
        if (X<1 || Y<1 || Z<1 || X>10000 || Y>10000 || Z>10000 || T<1 ||
            T>20000 || P<1 || P>256 || !speed2 || !damping || !xyz || count()>(1u<<28))
            throw std::invalid_argument("invalid wave shape");
        for (std::size_t i=0;i<count();++i)
            if (!(speed2[i]>=0 && damping[i]>=0 && damping[i]<=1 &&
                  12*speed2[i]+2*damping[i]<=4.))
                throw std::invalid_argument("unstable base coefficients");
        for(int p=0;p<P;p++) if (xyz[3*p]<0 || xyz[3*p]>=X || xyz[3*p+1]<0 ||
            xyz[3*p+1]>=Y || xyz[3*p+2]<0 || xyz[3*p+2]>=Z)
            throw std::invalid_argument("port outside world");
    }

    // source >= 0 requests one impulse column. source = -1 executes the
    // full simulation with the supplied program. Input time zero first
    // affects the observed state at time one.
    std::uint64_t propagate(int source,bool prune,const double* drive,const double* k,
                            const double* cubic,double* output,
                            const double* initial=nullptr,const double* prior=nullptr) const {
        validate();
        const bool impulse=source>=0;
        if (!output || source>=P || (prune&&!impulse) || (!impulse&&(!drive||!k||!cubic)))
            throw std::invalid_argument("invalid propagation mode");
        const auto row=std::size_t(Z+2),plane=row*(Y+2),sz=plane*(X+2);
        std::vector<double> now(sz),old(sz);
        std::vector<std::size_t> loc(P);
        std::vector<int> distance;
        if(prune)distance.resize(count());
        auto ghost=[&](int x,int y,int z){return (x+1)*plane+(y+1)*row+(z+1);};
        for(int i=0;i<P;i++)loc[i]=ghost(xyz[3*i],xyz[3*i+1],xyz[3*i+2]);
        if(!impulse && initial && prior) {
            for(int x=0;x<X;++x)for(int y=0;y<Y;++y) {
                std::copy_n(initial+index(x,y,0),Z,now.data()+ghost(x,y,0));
                std::copy_n(prior+index(x,y,0),Z,old.data()+ghost(x,y,0));
            }
        }
        const int* s=impulse?xyz+3*source:xyz;
        // Only the greatest horizon can enter the reverse-distance mask.
        if (prune) for(int x=std::max(0,s[0]-T);x<=std::min(X-1,s[0]+T);x++)
            for(int y=std::max(0,s[1]-T);y<=std::min(Y-1,s[1]+T);y++)
                for(int z=std::max(0,s[2]-T);z<=std::min(Z-1,s[2]+T);z++) {
                    int d=T+1;
                    for(int p=0;p<P;p++) {
                        auto r=xyz+3*p;
                        d=std::min(d,std::abs(x-r[0])+std::abs(y-r[1])+std::abs(z-r[2]));
                    }
                    distance[index(x,y,z)]=d;
                }
        std::uint64_t work=0;
        for(int t=0;t<T;++t) {
            const auto* __restrict a=now.data();
            auto* __restrict b=old.data();
            int x0=prune?std::max(0,s[0]-t):0,x1=prune?std::min(X,s[0]+t+1):X;
            for(int x=x0;x<x1;x++) {
                int left=t-std::abs(x-s[0]);
                int y0=prune?std::max(0,s[1]-left):0,y1=prune?std::min(Y,s[1]+left+1):Y;
                for(int y=y0;y<y1;y++) {
                    int reach=left-std::abs(y-s[1]);
                    int z0=prune?std::max(0,s[2]-reach):0,z1=prune?std::min(Z,s[2]+reach+1):Z;
                    const auto start=ghost(x,y,0),compact=index(x,y,0);
                    for(int z=z0;z<z1;z++) {
                        auto i=start+z,j=compact+z;
                        if(prune && distance[j]>T-1-t)continue;
                        const double sum=(a[i-1]+a[i+1])+(a[i-row]+a[i+row])+
                                         (a[i-plane]+a[i+plane]);
                        const double v=a[i],d=damping[j];
                        b[i]=(2-d)*v-(1-d)*b[i]+speed2[j]*(sum-6*v);
                        ++work;
                    }
                }
            }
            if(impulse) {
                if(!t)b[loc[source]]+=1.;
            } else {
                for(int p=0;p<P;++p) {
                    const int i=t*P+p;
                    const double v=a[loc[p]];
                    b[loc[p]]+=drive[i]-(k[i]+cubic[i]*v*v)*v;
                }
            }
            for(int p=0;p<P;p++) output[t*P+p]=b[loc[p]];
            now.swap(old);
        }
        return work;
    }
};

// Causal Volterra solve. The innermost dimension is the design number.
// This keeps the independent programs contiguous for SIMD.
inline int futures(int T,int P,int batch,int workers,const double* G,const double* drive,
                   const double* stiffness,const double* cubic,double* output,
                   const double* baseline=nullptr) {
    if(T<1 || T>20000 || P<1 || P>256 || batch<1 || batch>(1<<20) ||
       workers<1 || workers>64 || !G || !drive || !stiffness || !cubic || !output)return 1;
    const auto stride=std::size_t(P)*batch;
    constexpr int block=128;
    std::atomic<int> cursor{0};
    std::atomic<int> status{0};
    auto run=[&](){
      try {
        std::vector<double> q(std::size_t(P)*T*std::min(block,batch));
        for(;;) {
            const int start=cursor.fetch_add(block);
            if(start>=batch)break;
            const int size=std::min(block,batch-start);
            for(int t=0;t<T;t++) {
                for(int p=0;p<P;p++) {
                    auto off=t*stride+p*std::size_t(batch)+start;
                    auto* force=q.data()+std::size_t(t*P+p)*size;
                    for(int r=0;r<size;r++) {
                        double v=t?output[off-stride+r]:(baseline?baseline[p]:0.);
                        force[r]=drive[off+r]-(stiffness[off+r]+cubic[off+r]*v*v)*v;
                        output[off+r]=baseline?baseline[(t+1)*P+p]:0.;
                    }
                }
                for(int tau=0;tau<=t;tau++)for(int src=0;src<P;src++) {
                    auto* f=q.data()+std::size_t(tau*P+src)*size;
                    for(int p=0;p<P;p++) {
                        const auto weight=G[(std::size_t(t-tau)*P+src)*P+p];
                        if(weight==0)continue;
                        auto* y=output+t*stride+std::size_t(p)*batch+start;
                        for(int r=0;r<size;++r)y[r]+=weight*f[r];
                    }
                }
            }
        }
      } catch (...) {status.store(2);}
    };
    std::vector<std::thread> pool;
    try {for(int i=1;i<std::min(workers,(batch+block-1)/block);++i)pool.emplace_back(run);}
    catch (...) {for(auto& t:pool)t.join();return 2;}
    run();for(auto& t:pool)t.join();return status.load();
}
} // namespace lightcone
