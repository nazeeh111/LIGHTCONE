#pragma once
#include "spin.hpp"

namespace lightcone::spin {
using i128=__int128_t;

// Four 64-bit limbs for a nonnegative squared norm. An overflow
// terminates the layer before any part of it is committed.
struct Norm {
    std::array<u64,4> limb{};
    bool accumulate(int start,u128 x) {
        for (int i=start; i<4 && x; ++i) {
            const u128 sum=u128(limb[i])+u64(x);
            limb[i]=u64(sum);
            x=(x>>64)+(sum>>64);
        }
        return x==0;
    }
    bool square(u128 x) {
        const u128 a=u64(x),b=x>>64;
        return accumulate(0,a*a) && accumulate(1,a*b) &&
               accumulate(1,a*b) && accumulate(2,b*b);
    }
};

inline u64 reverse_sites(u64 x) {
#if defined(__has_builtin)
#if __has_builtin(__builtin_bitreverse64)
    return __builtin_bitreverse64(x)>>(64-sites);
#endif
#endif
    x=((x&0x5555555555555555ULL)<<1)|((x>>1)&0x5555555555555555ULL);
    x=((x&0x3333333333333333ULL)<<2)|((x>>2)&0x3333333333333333ULL);
    x=((x&0x0f0f0f0f0f0f0f0fULL)<<4)|((x>>4)&0x0f0f0f0f0f0f0f0fULL);
    x=((x&0x00ff00ff00ff00ffULL)<<8)|((x>>8)&0x00ff00ff00ff00ffULL);
    x=((x&0x0000ffff0000ffffULL)<<16)|((x>>16)&0x0000ffff0000ffffULL);
    return ((x<<32)|(x>>32))>>(64-sites);
}

inline int reversed_term(int k) {
    return k<3 ? k : 3+3*((k-3)%3)+(k-3)/3;
}

inline bool reflection(const int* coeff,int order) {
    // Only terms that could touch a word before the last application matter.
    for (int k=0;k<terms;++k) {
        const int bond=int(k>=3);
        for (int i=radius-order+1-bond;i<=radius+order-1;++i) {
            if (coeff[i*terms+k]!=coeff[(2*radius-i-bond)*terms+reversed_term(k)]) return false;
        }
    }
    return true;
}

inline Word mirror(Word p) {return {reverse_sites(p.low),reverse_sites(p.high)};}
inline bool before(Word a,Word b) {
    return a.low<b.low || (a.low==b.low && a.high<b.high);
}

struct OrbitLayer {
    Norm norm;
    u64 words=0,representatives=0;
};
struct OrbitResult {
    std::vector<OrbitLayer> layers;
    std::array<unsigned,sites> touched{};
    int limit=0;
    bool folded=false;
};

inline OrbitResult orbits(const int* coeff,int axis,int order,std::size_t budget,bool allow) {
    if(!coeff || axis<1 || axis>3 || order<1 || order>radius || !budget || budget>2000000)
        throw std::invalid_argument("spin spectrum arguments");
    std::vector<std::array<Rule,16>> table(sites);
    for(int i=0;i<sites;++i)for(int j=0;j<16;++j)
        table[i][j]=rule(i,j&3,j>>2,coeff+terms*i);
    OrbitResult out;
    out.folded=allow && reflection(coeff,order);
    std::unordered_map<Word,i128,Hash> state,next;
    state[{u64(axis&1)<<radius,u64(axis>>1)<<radius}]=1;
    out.layers.push_back({Norm{{1,0,0,0}},1,1});
    for (int degree=1;degree<=order;++degree) {
        auto touched=out.touched;
        next.clear();
        next.reserve(std::min(budget,state.size()*3+16));
        std::size_t keys=0;
        for(const auto& [p,w]:state) {
            if(!w) continue;
            const auto live=p.low|p.high;
            for (auto mask=live|(live>>1);mask;mask&=mask-1) {
                const int i=std::countr_zero(mask);
                const auto& row=table[i][p.at(i)+4*p.at(i+1)];
                touched[i]|=row.mask;
                for(int k=0;k<row.size;++k) {
                    const auto& step=row.moves[k];
                    Word q{p.low^step.change.low,p.high^step.change.high};
                    int multiplicity=1;
                    if (out.folded) {
                        const Word reflected=mirror(q);
                        multiplicity+=int(q!=reflected);
                        if (before(reflected,q)) q=reflected;
                    }
                    auto [it,inserted]=next.try_emplace(q,0);
                    // Keep the same budget as in independent ungrouped replay.
                    if (inserted && (keys+=multiplicity)>budget) {out.limit=1;return out;}
                    i128 product,sum;
                    if (__builtin_mul_overflow(w,i128(step.coefficient),&product) ||
                        __builtin_add_overflow(it->second,product,&sum)) {out.limit=2;return out;}
                    it->second=sum;
                }
            }
        }
        OrbitLayer layer;
        for(const auto& [word,x]:next) if(x) {
            const bool pair=out.folded && mirror(word)!=word;
            if (pair && x%2!=0) throw std::logic_error("inconsistent reflection weight");
            // A state entry is the SUM of coefficients in the orbit. Each
            // physical word carries half of that sum on a two-element orbit.
            const u128 mag=(x<0?u128(0)-u128(x):u128(x))>>int(pair);
            if (!layer.norm.square(mag) || (pair && !layer.norm.square(mag))) {
                out.limit=2;return out;
            }
            layer.words+=1+int(pair);
            ++layer.representatives;
        }
        if (out.folded) {
            // Include reflected dependencies, even when a coupling was zero.
            auto raw=touched;
            for (int i=0;i<sites;++i)for(int k=0;k<terms;++k)
                if((raw[i]>>k)&1u) {
                    const int j=2*radius-i-int(k>=3);
                    if (j<0 || j>=sites) throw std::logic_error("word escaped local register");
                    touched[j]|=1u<<reversed_term(k);
                }
        }
        out.touched=touched;
        out.layers.push_back(layer);
        state.swap(next);
    }
    return out;
}
} // namespace lightcone::spin
