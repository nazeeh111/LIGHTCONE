#include "lightcone/relax.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>
extern "C" int lc_metal(int,int,int,int,const float*,const float*,const float*,float*,char*,size_t,double*);
int main() {
    const int x=65,y=43,z=39,n=x*y*z;
    std::vector<float> m(n),source(n),out(n),cpu(n),schedule(320,1.f/9);
    for (int i=0;i<n;i++) {
        m[i]=2.f+float(i%3);
        source[i]=float((i*11)%17-8);
    }
    char name[1024]={};
    double gpu=0.;
    if (lc_metal(x,y,z,int(schedule.size()),schedule.data(),m.data(),source.data(),
                 out.data(),name,sizeof name,&gpu)) {std::printf("unavailable: %s\n",name);return 2;}
    lightcone::relax<float>(x,y,z,m,source,schedule,cpu);
    double e=0.;
    for (int i=0;i<n;++i) {
        if (!std::isfinite(out[i])) return 3;
        e=std::max(e,std::abs(double(out[i])-cpu[i]));
    }
    std::printf("%s %d cells %zu iterations GPU %.9g seconds, max CPU difference %.9g\n",
                name,n,schedule.size(),gpu,e);
    return e<=1.e-5?0:1;
}
