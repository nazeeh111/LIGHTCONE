// An independent fixed-point checker for one driven mirror-reduced Yee system.
// Layout is (z,x,y) per component, with electric, then constraint unknowns.
// No modal factors, BLAS, floating point, or simulation headers are used.
#include <array>
#include <cstdint>
#include <vector>

namespace {
using I = std::int64_t;
using U = std::uint64_t;
using W = __int128_t;
constexpr W scale = W(1) << 56;
constexpr I bound = I(1) << 60;
struct Pair { I re, im; };
static_assert(sizeof(Pair) == 2*sizeof(I));
struct Wide {
    W re{}, im{};
    void add(const Pair& a, const Pair& b, int sign) {
        re += sign * (W(a.re)*b.re - W(a.im)*b.im);
        im += sign * (W(a.re)*b.im + W(a.im)*b.re);
    }
    Pair round() const {
        // Arithmetic shift in C++20. A half rounds toward positive infinity.
        W x=(re+scale/2)>>56, y=(im+scale/2)>>56;
        if (x < -bound || x > bound || y < -bound || y > bound) throw 3;
        return {I(x),I(y)};
    }
};
// An exact signed 192-bit sum. For <=2^24 complex terms of magnitude <=
// sqrt(2)*2^60 each, every product fits int128 and the sum fits 148 bits.
struct Sum {
    U low{};
    W high{};
    void put(W value) {
        U before=low;
        low += U(value);
        high += (value>>64) + int(low<before);
    }
    void store(U *out) const {
        out[0]=low; out[1]=U(high); out[2]=U(high>>64);
    }
};
struct Statistics {
    Sum xx, rr, real, imag;
    void feed(Pair x, Pair b, Pair r) {
        xx.put(W(x.re)*x.re+W(x.im)*x.im);
        rr.put(W(r.re)*r.re+W(r.im)*r.im);
        real.put(W(x.re)*(r.re+b.re)-W(x.im)*(r.im+b.im));
        imag.put(W(x.re)*(r.im+b.im)+W(x.im)*(r.re+b.re));
    }
    void finish(U *out) const {
        xx.store(out); rr.store(out+3); real.store(out+6); imag.store(out+9);
    }
};
bool valid(Pair a) {
    return -bound <= a.re && a.re <= bound && -bound <= a.im && a.im <= bound;
}
struct Block {
    I n[3], s[3], offset;
    I size() const { return n[0]*n[1]*n[2]; }
    I at(const I *q) const { return offset+q[0]*s[0]+q[1]*s[1]+q[2]*s[2]; }
};
// C uses the two incident nodes at offsets -1 and 0. C^T gathers from
// incident edges by reversing those offsets and the cyclic sign.
template<bool transpose>
void derivative(Wide& sum, int axis, int sign, const I *q, const Block& in,
                const Pair *field, const Pair *weights) {
    const I center=in.at(q);
    for (int j=0;j<2;++j) {
        const I delta=transpose ? 1-j : j-1;
        const I neighbor=q[axis]+delta;
        if (neighbor<0 || neighbor>=in.n[axis]) continue;
        I edge=transpose?neighbor:q[axis];
        sum.add(weights[2*edge+j],field[center+delta*in.s[axis]],sign);
    }
}
template<bool transpose>
void curl(const Block (&from)[3], const Block (&to)[3], const Pair *a, Pair *b,
          const Pair *(&weights)[3], const Pair *x=nullptr, const Pair *rhs=nullptr,
          const I *mass=nullptr, const I *map=nullptr, I start=0, Statistics *record=nullptr) {
    for (int c=0;c<3;++c) {
        int p=(c+1)%3, r=(c+2)%3;
        const Block& shape=to[c];
        I index=shape.offset;
        for (I z=0;z<shape.n[2];++z) for (I i=0;i<shape.n[0];++i)
        for (I j=0;j<shape.n[1];++j,++index) {
            I q[]={i,j,z};
            Wide y;
            derivative<transpose>(y,p,transpose?-1:1,q,from[r],a,weights[p]);
            derivative<transpose>(y,r,transpose?1:-1,q,from[p],a,weights[r]);
            if constexpr (transpose) {
                // r=b-C^T C x + mass*x + P*j. The first C has been
                // rounded once, and all remaining terms share a denominator.
                Pair m=map[index]<0 ? Pair{0,0} : x[start+map[index]];
                Wide v{scale*(rhs[index].re+m.re)-y.re,
                       scale*(rhs[index].im+m.im)-y.im};
                v.add({mass[index],0},x[index],1);
                auto e=v.round();
                record->feed(x[index],rhs[index],e);
                if (b) b[index]=e;
            } else b[index]=y.round();
        }
    }
}
}

// nx and ny count independent nodes. nz is the full axial node count.
// A = [C^T C - mass, -P; -P^T, i*diag]. Output consists of 12 limbs
// and the maximum derivative one-norm. All coefficients have 56 bits
// after the binary point. The field and source use the caller's common scale.
extern "C" int lc_yee(I nx,I ny,I nz,I n,I nc,
    const Pair* coeff,const I* mass,const I* metal,const I* diag,
    const Pair* x,const Pair* b,U* out,Pair* residual) {
    try {
        if (nx<1 || ny<1 || nz<1 || nx>4096 || ny>4096 || nz>4096 ||
            nc<0 || nc>n || n<1 || n>(1<<24) || !coeff || !mass ||
            !x || !b || !out || (nc && (!metal || !diag))) return 1;
        Block E[3],H[3];
        I count[2]{};
        I nodes[]={nx,ny,nz}, edges[]={nx+1,ny,nz+1};
        const Pair *d[]={coeff,coeff+2*edges[0],coeff+2*(edges[0]+edges[1])};
        I top=0;
        for (int c=0;c<3;++c) {
            for (int t=0;t<2;++t) {
                Block& part=t?H[c]:E[c];
                for (int k=0;k<3;++k) part.n[k]=((c==k)!=bool(t))?edges[k]:nodes[k];
                part.s[0]=part.n[1]; part.s[1]=1; part.s[2]=part.n[0]*part.n[1];
                part.offset=count[t]; count[t]+=part.size();
            }
            for (I j=0;j<2*edges[c];++j) {
                Pair a=d[c][j];
                if (!valid(a)) return 2;
                I norm=(a.re<0?-a.re:a.re)+(a.im<0?-a.im:a.im);
                if (norm>top) top=norm;
            }
        }
        if (count[0]+nc!=n) return 1;
        for (I i=0;i<n;++i) if (!valid(x[i]) || !valid(b[i])) return 2;
        for (I i=0;i<count[0];++i) if (mass[i]>bound || mass[i]<-bound) return 2;
        std::vector<I> map(count[0],-1);
        for (I i=0;i<nc;++i) {
            if (metal[i]<0 || metal[i]>=count[0] || map[metal[i]]>=0 ||
                diag[i]>bound || diag[i]<-bound) return 2;
            map[metal[i]]=i;
        }
        // Each complex product uses two signed products of size <=2^120
        // per coordinate. Eight plus mass, sources and constraints fit int128.
        Statistics stats;
        std::vector<Pair> h(count[1]);
        curl<false>(E,H,x,h.data(),d);
        curl<true>(H,E,h.data(),residual,d,x,b,mass,map.data(),count[0],&stats);
        for (I i=0;i<nc;++i) {
            I j=count[0]+i;
            Pair a=x[metal[i]];
            Wide r{scale*(b[j].re+a.re),scale*(b[j].im+a.im)};
            r.add({0,diag[i]},x[j],-1);
            auto e=r.round();
            stats.feed(x[j],b[j],e);
            if (residual) residual[j]=e;
        }
        stats.finish(out);
        out[12]=U(top);
        return 0;
    } catch (int status) { return status; } catch (...) { return 4; }
}
