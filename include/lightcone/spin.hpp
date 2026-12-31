#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <vector>

namespace lightcone::spin {
// Coordinates 0..60 hold the nearest 30 neighbours on either side.
// A word uses two bits per site, encoded I=00, X=01, Y=10, Z=11.
// The order-30 moments cannot see the exterior of this register.
constexpr int radius=30, sites=2*radius+1, terms=12;
using i64=std::int64_t;
using u64=std::uint64_t;
using u128=__uint128_t;

struct Word {
    u64 low,high;
    bool operator==(const Word&) const = default;
    int at(int i) const { return int((low >> i)&1)+int(((high >> i)&1)<<1); }
};
struct Hash {
    std::size_t operator()(Word p) const {
        // Avoid long chains for Pauli strings on consecutive sites.
        u64 z=(p.low*0x9e3779b97f4a7c15ULL)^std::rotl(p.high*0xbf58476d1ce4e5b9ULL,29);
        z^=z>>29;
        z*=0x94d049bb133111ebULL;
        return z^(z>>32);
    }
};

struct Moment {
    u64 lo,hi,words;
};
struct Result {
    std::vector<Moment> moments;
    std::array<unsigned,sites> touched{};
    int limit=0; // 1: word budget, 2: integer range
};

struct Move {
    Word change;
    i64 coefficient;
};
struct Rule {
    std::array<Move,12> moves{};
    unsigned mask=0;
    int size=0;
};

// i[T,P]/2 has sign -1 for the cyclic pairs XY, YZ and ZX.
// A zero coupling still matters when determining if an edit is reusable.
inline int side(int t,int p) {
    return !p || !t || t==p ? 0 : t%3+1==p ? -1 : 1;
}
inline Rule rule(int i,int x,int y,const int *coeff) {
    Rule r;
    for(int k=0;k<terms;++k){
        const int a=k<3?k+1:(k-3)/3+1;
        const int b=k<3?0:(k-3)%3+1;
        const int u=side(a,x),v=side(b,y);
        if((u!=0)==(v!=0))continue;
        r.mask |= 1u<<k;
        if(coeff[k]==0)continue;
        Word delta{(u64(a&1) | (u64(b&1)<<1))<<i,
                   (u64(a>>1) | (u64(b>>1)<<1))<<i};
        r.moves[r.size++]={delta,i64(u+v)*coeff[k]};
    }
    return r;
}

inline Result moments(const int *coeff,int axis,int order,std::size_t budget) {
    if(!coeff || axis<1 || axis>3 || order<1 || order>radius || !budget || budget>2000000)
        throw std::invalid_argument("spin kernel arguments");
    // Keep the small transition table off a worker thread's stack.
    std::vector<std::array<Rule,16>> table(sites);
    for(int i=0;i<sites;++i)for(int pair=0;pair<16;++pair)
        table[i][pair]=rule(i,pair&3,pair>>2,coeff+terms*i);
    std::unordered_map<Word,i64,Hash> active,next;
    active[{u64(axis&1)<<radius,u64(axis>>1)<<radius}]=1;
    Result out;
    out.moments.push_back({1,0,1});
    for(int degree=1;degree<=order;++degree){
        auto touched=out.touched;
        next.clear();
        next.reserve(std::min(budget,active.size()*3+16));
        for(const auto& [p,w]:active){
            if(!w)continue;
            auto live=p.low|p.high;
            for(auto mask=live|(live>>1);mask;mask&=mask-1){
                const int i=std::countr_zero(mask);
                const auto& row=table[i][p.at(i)+4*p.at(i+1)];
                touched[i]|=row.mask;
                for(int k=0;k<row.size;++k){
                    const Move& step=row.moves[k];
                    Word q{p.low^step.change.low,p.high^step.change.high};
                    auto& slot=next[q];
                    if(next.size()>budget){out.limit=1;return out;}
                    i64 product,sum;
                    if(__builtin_mul_overflow(w,step.coefficient,&product) ||
                       __builtin_add_overflow(slot,product,&sum)){out.limit=2;return out;}
                    slot=sum;
                }
            }
        }
        u128 norm=0;
        u64 count=0;
        for(const auto& [_,x]:next)if(x){
            const auto a=x<0?u64(0)-u64(x):u64(x);
            u128 total;
            if(__builtin_add_overflow(norm,u128(a)*a,&total)){out.limit=2;return out;}
            norm=total;
            ++count;
        }
        out.moments.push_back({u64(norm),u64(norm>>64),count});
        out.touched=touched;
        active.swap(next);
    }
    return out;
}
} // namespace lightcone::spin
