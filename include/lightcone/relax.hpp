#pragma once
#include <algorithm>
#include <cstddef>
#include <span>
#include <stdexcept>
#include <vector>

namespace lightcone {
// A compact row-major (z,y,x) grid with a zero Dirichlet ghost layer.
// The schedule is generated externally. Correctness is checked independently.
template<class T>
void relax(int nx,int ny,int nz,std::span<const T> mass,std::span<const T> rhs,
           std::span<const T> schedule,std::span<T> answer) {
    if (nx<1 || ny<1 || nz<1 || nx>16384 || ny>16384 || nz>16384)
        throw std::invalid_argument("invalid grid shape");
    auto count=std::size_t(nx)*ny*nz;
    if (mass.size()!=count || rhs.size()!=count || answer.size()!=count)
        throw std::invalid_argument("field size mismatch");
    const auto pitch=std::size_t(nx+2), plane=pitch*(ny+2);
    std::vector<T> a(plane*(nz+2)),b(a.size());
    auto site=[&](int z,int y){return (z+1)*plane+(y+1)*pitch+1;};
    for (const auto omega:schedule) {
        const auto* __restrict u=a.data();
        auto* __restrict v=b.data();
        for (int z=0; z<nz; ++z) for (int y=0; y<ny; ++y) {
            auto offset=site(z,y), compact=(std::size_t(z)*ny+y)*nx;
            for (int x=0; x<nx; ++x) {
                auto i=offset+x, j=compact+x;
                T neighbors=(u[i-1]+u[i+1])+(u[i-pitch]+u[i+pitch])+(u[i-plane]+u[i+plane]);
                v[i]=u[i]+omega*(rhs[j]+neighbors-(mass[j]+T(6))*u[i]);
            }
        }
        a.swap(b);
    }
    for (int z=0; z<nz; ++z) for (int y=0; y<ny; ++y)
        std::copy_n(a.data()+site(z,y),nx,answer.data()+(std::size_t(z)*ny+y)*nx);
}
} // namespace lightcone
