#pragma once
#include <algorithm>
#include <cmath>
#include <limits>
#include <span>
#include <stdexcept>
#include <vector>
#ifdef __APPLE__
#ifndef ACCELERATE_NEW_LAPACK
#define ACCELERATE_NEW_LAPACK
#endif
#include <Accelerate/Accelerate.h>
#elif defined(LC_CBLAS)
#include <cblas.h>
#endif

namespace lightcone {

// Both coefficient arrays are in (edit degree, frequency degree) order.
// Evaluate a grid in tiles and keep just the worst observation per edit.
// The independent integer checker works on the coefficients before evaluation.
class CosineResponse {
    int ny_, nx_;
    std::vector<double> p_, d_;

    static void basis(double x, double* out, int n) {
        if (!(x >= 0 && x <= 1)) throw std::invalid_argument("normalized coordinate outside [0,1]");
        x = 2*x - 1;
        out[0] = 1.;
        if (n > 1) out[1] = x;
        for (int k = 2; k < n; ++k) out[k] = 2*x*out[k-1] - out[k-2];
    }

    static void product(int m, int n, int k, const double* a, const double* b, double* y) {
#if defined(__APPLE__) || defined(LC_CBLAS)
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans,
                    m, n, k, 1., a, k, b, k, 0., y, n);
#else
        for (int i=0; i<m; ++i) {
            for (int j=0; j<n; ++j) {
                double sum = 0.;
                for (int s=0; s<k; ++s) sum += a[i*k+s]*b[j*k+s];
                y[i*n+j] = sum;
            }
        }
#endif
    }

public:
    CosineResponse(int ny, int nx, std::span<const double> p, std::span<const double> d)
        : ny_(ny), nx_(nx) {
        if (ny<1 || ny>65 || nx<1 || nx>129 || p.size()!=std::size_t(nx*ny) || d.size()!=p.size())
            throw std::invalid_argument("invalid cosine table shape");
        for (auto table : {p,d}) {
            for (double x : table) {
                if (!(std::abs(x)<0x1p53) || x!=std::trunc(x))
                    throw std::invalid_argument("expected exact integer coefficients");
            }
        }
        p_.assign(p.begin(),p.end());
        d_.assign(d.begin(),d.end());
    }

    // x and y are independently normalized to [0,1]. Values and indices
    // have length y.size(). The first maximum wins an exact tie.
    void peaks(std::span<const double> x, std::span<const double> y,
               std::span<double> values, std::span<int> indices) const {
        if (x.empty() || y.empty() || y.size()!=values.size() || y.size()!=indices.size() ||
            x.size()>1048576 || y.size()>1048576)
            throw std::invalid_argument("invalid axis size or peak buffer");
        constexpr int width=1536, rows=64;
        const int w=std::min(width,int(x.size())), h=std::min(rows,int(y.size()));
        std::vector<double> X(nx_*w), Y(ny_*h), P(ny_*w), D(ny_*w), a(h*w), b(h*w);
        std::fill(values.begin(),values.end(),-std::numeric_limits<double>::infinity());
        for (int u=0; u<int(x.size()); u+=w) {
            const int n=std::min(w,int(x.size())-u);
            for (int j=0; j<n; ++j) basis(x[u+j],X.data()+j*nx_,nx_);
            product(n,ny_,nx_,X.data(),p_.data(),P.data());
            product(n,ny_,nx_,X.data(),d_.data(),D.data());
            for (int v=0; v<int(y.size()); v+=h) {
                const int m=std::min(h,int(y.size())-v);
                for (int j=0; j<m; ++j) basis(y[v+j],Y.data()+j*ny_,ny_);
                product(m,n,ny_,Y.data(),P.data(),a.data());
                product(m,n,ny_,Y.data(),D.data(),b.data());
                bool bad=false;
                for (int j=0; j<m*n; ++j) {
                    bad |= !(b[j]>0.);
                    a[j] /= b[j];
                    bad |= !std::isfinite(a[j]);
                }
                if (bad) throw std::runtime_error("unresolved denominator or power");
                for (int i=0; i<m; ++i) {
                    const auto first=a.data()+i*n;
#ifdef __APPLE__
                    vDSP_Length k;
                    double worst;
                    vDSP_maxviD(first,1,&worst,&k,n);
#else
                    const auto k=std::max_element(first,first+n)-first;
                    const double worst=first[k];
#endif
                    if (values[v+i]<worst) {
                        values[v+i]=worst;
                        indices[v+i]=u+int(k);
                    }
                }
            }
        }
    }
};
} // namespace lightcone
