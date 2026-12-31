#include "lightcone/spin.hpp"

// terms: 61 x 12 int32. Output moments: order+1 rows of uint64
// [low limb, high limb, nonzero Pauli words]. touched: 61 uint32 masks.
// Returns the number of complete output rows or -1 on invalid input.
extern "C" int lc_spin_moments(const int *terms,int axis,int order,int budget,
    std::uint64_t *moments,unsigned *touched,int *reason) {
    if(!moments || !touched || !reason || budget<1)return -1;
    try {
        auto r=lightcone::spin::moments(terms,axis,order,std::size_t(budget));
        for(const auto &x:r.moments) {
            *moments++=x.lo;
            *moments++=x.hi;
            *moments++=x.words;
        }
        std::copy(r.touched.begin(),r.touched.end(),touched);
        *reason=r.limit;
        return static_cast<int>(r.moments.size());
    } catch(...) { return -1; }
}
