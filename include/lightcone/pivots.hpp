#pragma once
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <limits>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>
#ifdef __APPLE__
#define ACCELERATE_NEW_LAPACK
#include <Accelerate/Accelerate.h>
#elif defined(LC_CBLAS)
#include <cblas.h>
#endif

namespace lightcone {
using Complex = std::complex<double>;
using Vector = std::vector<Complex>;

namespace detail {
// Row-major bilinear product, with no complex conjugation.
inline void multiply(int m, int n, int k, const Complex* a, int lda, const Complex* b,
                     int ldb, Complex* out, int ldc, bool transpose, bool subtract) {
    if (!k || !n || !m) return;
#if defined(__APPLE__) || defined(LC_CBLAS)
    const Complex alpha = subtract ? -1. : 1., beta = subtract ? 1. : 0.;
    cblas_zgemm(CblasRowMajor,CblasNoTrans,transpose ? CblasTrans : CblasNoTrans,
                m,n,k,&alpha,a,lda,b,ldb,&beta,out,ldc);
#else
    for (int i = 0; i < m; ++i) {
        for (int j = 0; j < n; ++j) {
            Complex x{};
            for (int l = 0; l < k; ++l)
                x += a[i*lda+l] * b[transpose ? j*ldb+l : l*ldb+j];
            if (subtract) out[i*ldc+j] -= x;
            else out[i*ldc+j] = x;
        }
    }
#endif
}

// Small dense pivoted LU. The matrix and all right sides are row-major.
class LU {
    int k;
    Vector a;
    std::vector<int> perm;
public:
    double ratio = 1.;
    LU(int width, Vector matrix): k(width), a(std::move(matrix)), perm(k) {
        double norm = 0.;
        for (auto v : a) norm = std::max(norm, std::abs(v));
        if (!(norm > 0.) || !std::isfinite(norm)) throw std::runtime_error("singular pivot block");
        for (int i=0; i<k; ++i) {
            int p=i;
            for (int r=i+1; r<k; ++r)
                if (std::norm(a[r*k+i])>std::norm(a[p*k+i])) p=r;
            perm[i]=p;
            if (p!=i) for (int j=0; j<k; ++j) std::swap(a[p*k+j],a[i*k+j]);
            ratio=std::min(ratio,std::abs(a[i*k+i])/norm);
            if (!(ratio>32*k*std::numeric_limits<double>::epsilon()))
                throw std::runtime_error("unresolved pivot, refactor the active problem");
            for (int r=i+1; r<k; ++r) {
                Complex f=a[r*k+i]/a[i*k+i];
                a[r*k+i]=f;
                for (int j=i+1; j<k; ++j) a[r*k+j]-=f*a[i*k+j];
            }
        }
    }
    void solve(Vector& x, int rhs) const {
        for (int i=0; i<k; ++i)
            if (perm[i]!=i) for (int j=0; j<rhs; ++j)
                std::swap(x[i*rhs+j],x[perm[i]*rhs+j]);
        for (int i=1; i<k; ++i)
            for (int l=0; l<i; ++l)
                for (int j=0; j<rhs; ++j) x[i*rhs+j]-=a[i*k+l]*x[l*rhs+j];
        for (int i=k-1; i>=0; --i) {
            for (int l=i+1; l<k; ++l)
                for (int j=0; j<rhs; ++j) x[i*rhs+j]-=a[i*k+l]*x[l*rhs+j];
            for (int j=0; j<rhs; ++j) x[i*rhs+j]/=a[i*k+i];
        }
    }
};
} // namespace detail

struct Observation {
    Complex voltage, far;
    double pivot_ratio;
};

// Mixed field/current representation. Active rows are Lagrange multipliers,
// inactive rows are fields. Only queried principal blocks are materialized.
class Pivots {
    int n, m, capacity, used=0;
    std::vector<double> scale;
    Vector origin, left, right;
    std::vector<double> diagonal;
    std::vector<unsigned char> active;
    Complex voltage{}, far{};
    std::uint64_t epoch=0, folds=0;

    void validate(std::span<const int> indices) const {
        if (indices.empty() || indices.size()>static_cast<std::size_t>(capacity))
            throw std::invalid_argument("edit width outside pivot capacity");
        int last=-1;
        for (int i : indices) {
            if (i<=last || i>=n) throw std::invalid_argument("indices must be sorted and unique");
            last=i;
        }
    }
    void fold() {
        if (!used) return;
        detail::multiply(m,m,used,left.data(),capacity,right.data(),capacity,
                         origin.data(),m,true,true);
        for (int i=0; i<n; ++i) {
            origin[i*m+i]+=diagonal[i];
            diagonal[i]=0.;
        }
        used=0;
        ++folds;
    }
    Vector gather(const Vector& src,std::span<const int> ids) const {
        Vector v(ids.size()*used);
        if (used) for (std::size_t i=0; i<ids.size(); ++i)
            std::copy_n(src.data()+ids[i]*capacity,used,v.data()+i*used);
        return v;
    }
public:
    Pivots(int count,std::span<const Complex> green,std::span<const Complex> drive,
           std::span<const Complex> probe,int depth=512,double pivot_scale=0.)
        : n(count),m(0),capacity(depth) {
        if (n<1 || n>20000 || depth<1 || depth>20000 || pivot_scale<0 || !std::isfinite(pivot_scale) ||
            drive.size()!=std::size_t(n) || probe.size()!=drive.size() ||
            green.size()!=drive.size()*n) throw std::invalid_argument("invalid response dimensions");
        m=n+2;
        origin.resize(m*m);
        left.resize(m*capacity);
        right.resize(m*capacity);
        active.resize(n);
        scale.resize(n,pivot_scale);
        diagonal.resize(n);
        for (int i=0; i<n; ++i) {
            Complex incident{};
            double largest=0.;
            if (!std::isfinite(std::abs(drive[i])) || !std::isfinite(std::abs(probe[i])))
                throw std::invalid_argument("nonfinite observation");
            for (int j=0; j<n; ++j) {
                auto z=green[i*n+j];
                if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))
                    throw std::invalid_argument("nonfinite operator");
                if (pivot_scale==0.) largest=std::max(largest,std::abs(z));
                origin[i*m+j]=z;
                incident+=z*drive[j];
            }
            if (pivot_scale==0.) {
                // The active diagonal is -scale^2/pivot. Tiny fixed scales
                // can erase this quantity in the delayed subtraction.
                scale[i]=largest>0.?largest:1.;
            }
            origin[i*m+n]=incident;
            for (int j=0; j<n; ++j) origin[n*m+j]+=drive[i]*green[i*n+j];
            origin[i*m+n+1]=origin[(n+1)*m+i]=probe[i];
            voltage+=drive[i]*incident;
            far+=drive[i]*probe[i];
        }
        origin[n*m+n]=voltage;
        origin[n*m+n+1]=origin[(n+1)*m+n]=far;
    }

    Observation read() const {return {voltage,far,1.};}
    std::uint64_t revision() const {return epoch;}
    std::uint64_t compactions() const {return folds;}
    int pending() const {return used;}

    Observation edit(std::span<const int> ids,bool accept=false) {
        validate(ids);
        const int k=int(ids.size());
        if (accept && used+k>capacity) fold();
        // Gather just C x C and two observation rows for a speculative branch.
        std::vector<int> rows(ids.begin(),ids.end());
        rows.push_back(n);
        rows.push_back(n+1);
        Vector panel((k+2)*k);
        for (int i=0; i<k+2; ++i)
            for (int j=0; j<k; ++j)
                panel[i*k+j]=origin[rows[i]*m+ids[j]]+(i==j?diagonal[ids[j]]:0.);
        auto R=gather(right,ids);
        if (used) {
            auto L=gather(left,rows);
            detail::multiply(k+2,k,used,L.data(),used,R.data(),used,panel.data(),k,true,true);
        }
        detail::LU lu(k,Vector(panel.begin(),panel.begin()+k*k));
        // Never substitute a transpose for the other side after previous
        // pivots. Roundoff is not reciprocal, even when the operator is.
        Vector x(k);
        for (int i=0; i<k; ++i) {
            x[i]=origin[ids[i]*m+n];
            for (int j=0; j<used; ++j)
                x[i]-=left[ids[i]*capacity+j]*right[n*capacity+j];
        }
        lu.solve(x,1);
        Observation obs{voltage,far,lu.ratio};
        for (int i=0; i<k; ++i) {
            obs.voltage-=panel[k*k+i]*x[i];
            obs.far-=panel[(k+1)*k+i]*x[i];
        }
        if (!std::isfinite(std::abs(obs.voltage)) || !std::isfinite(std::abs(obs.far)))
            throw std::runtime_error("nonfinite pivot response");
        if (!accept) return obs;

        // Append two skinny factors. No N by N write until the history fills.
        Vector inv(k*k),W(m*k),U(m*k);
        for (int j=0; j<k; ++j) inv[j*k+j]=1.;
        lu.solve(inv,k);
        for (int i=0; i<m; ++i)
            for (int j=0; j<k; ++j) {
                W[i*k+j]=origin[i*m+ids[j]];
                U[i*k+j]=origin[ids[j]*m+i];
            }
        if (used) {
            auto L=gather(left,ids);
            detail::multiply(m,k,used,right.data(),capacity,L.data(),used,U.data(),k,true,true);
        }
        if (used) detail::multiply(m,k,used,left.data(),capacity,R.data(),used,W.data(),k,true,true);
        for (int j=0; j<k; ++j) {
            int i=ids[j];
            double d=diagonal[i]+(active[i] ? -scale[i] : scale[i]);
            W[i*k+j]+=d;
            U[i*k+j]+=d;
        }
        detail::multiply(m,k,k,W.data(),k,inv.data(),k,left.data()+used,capacity,false,false);
        for (int i=0; i<m; ++i)
            std::copy_n(U.data()+i*k,k,right.data()+i*capacity+used);
        for (int i : ids) {
            diagonal[i]+=active[i] ? -2*scale[i] : 2*scale[i];
            active[i]^=1;
        }
        used+=k;
        ++epoch;
        voltage=obs.voltage;
        far=obs.far;
        return obs;
    }
};
} // namespace lightcone
