#pragma once
#include "pivots.hpp"
#include <atomic>
#include <thread>
#include <mutex>
#include <exception>

namespace lightcone {
// A reciprocal trace terminated by two observation coordinates. The last
// two rows measure port voltage and a far-field moment for the port drive.
struct Family {
    int n;
    Vector response;
    // Bit d says that decision d can require this edge. Any incident metal wins.
    std::vector<unsigned> controls;

    Family branch(unsigned bit, bool close) const {
        std::vector<int> keep,eliminate;
        std::vector<unsigned> next;
        for (int i=0; i<n-2; ++i) {
            if (close && (controls[i]&bit)) eliminate.push_back(i);
            else if (unsigned remaining=controls[i]&~bit) {
                keep.push_back(i); next.push_back(remaining);
            }
        }
        keep.push_back(n-2); keep.push_back(n-1);
        int r=int(keep.size()), k=int(eliminate.size());
        Vector projected(r*r);
        for (int i=0; i<r; ++i)
            for (int j=0; j<r; ++j) projected[i*r+j]=response[keep[i]*n+keep[j]];
        if (k) {
            Vector pivot(k*k), B(k*r), C(r*k);
            for (int i=0; i<k; ++i) {
                for (int j=0; j<k; ++j) pivot[i*k+j]=response[eliminate[i]*n+eliminate[j]];
                for (int j=0; j<r; ++j) {
                    B[i*r+j]=response[eliminate[i]*n+keep[j]];
                    C[j*k+i]=response[keep[j]*n+eliminate[i]];
                }
            }
            detail::LU lu(k,std::move(pivot));
            lu.solve(B,r);
            detail::multiply(r,r,k,C.data(),k,B.data(),r,projected.data(),r,false,true);
        }
        return Family{r,std::move(projected),std::move(next)};
    }

    void visit(int depth,int count,unsigned code,Complex* output,
               const unsigned char* program=nullptr,int node=0,unsigned used=0) const {
        if (depth==count) {
            if (n!=2) throw std::runtime_error("unresolved family controls");
            output[2*code]=response[0];
            output[2*code+1]=response[2];
            return;
        }
        unsigned choice=program?program[node]:depth;
        if (choice>=unsigned(count) || (used&(1u<<choice)))
            throw std::invalid_argument("invalid branch program");
        unsigned bit=1u<<choice;
        branch(bit,false).visit(depth+1,count,code,output,program,2*node+1,used|bit);
        branch(bit,true).visit(depth+1,count,code|bit,output,program,2*node+2,used|bit);
    }
};

// Independent edits at a fixed state. The bound applies to resident workers,
// not the number of designs. No threads write to the same output.
inline void sweep(int n, const Complex* matrix, int count, const int* offsets,
                  const int* indices, int workers, Complex* output) {
    std::atomic<int> cursor{0};
    std::mutex mu;
    std::exception_ptr error;
    auto work=[&]() {
        try {
            for (;;) {
                int q=cursor.fetch_add(1,std::memory_order_relaxed);
                if (q>=count) return;
                const auto first=offsets[q],k=offsets[q+1]-first;
                if (first<0 || k<0 || k>n-2 || k>4096)
                    throw std::invalid_argument("invalid offsets or width");
                Complex v=matrix[(n-2)*n+n-2],f=matrix[(n-1)*n+n-2];
                if (k) {
                    Vector a(k*k),x(k);
                    auto ids=indices+first;
                    for (int i=0; i<k; ++i) {
                        if (ids[i]<0 || ids[i]>=n-2 || (i && ids[i]<=ids[i-1]))
                            throw std::invalid_argument("invalid sweep index");
                    }
                    for (int i=0; i<k; ++i) {
                        for (int j=0; j<k; ++j) a[i*k+j]=matrix[ids[i]*n+ids[j]];
                        x[i]=matrix[ids[i]*n+n-2];
                    }
                    detail::LU lu(k,std::move(a));
                    lu.solve(x,1);
                    for (int i=0; i<k; ++i) {
                        v-=matrix[(n-2)*n+ids[i]]*x[i];
                        f-=matrix[(n-1)*n+ids[i]]*x[i];
                    }
                }
                output[2*q]=v; output[2*q+1]=f;
            }
        } catch (...) {
            std::lock_guard<std::mutex> guard(mu);
            error=std::current_exception();
            cursor.store(count);
        }
    };
    std::vector<std::thread> pool;
    try {
        for (int i=1; i<workers; ++i) pool.emplace_back(work);
    } catch (...) {
        for (auto& t:pool) t.join();
        throw;
    }
    work();
    for (auto& t:pool) t.join();
    if (error) std::rethrow_exception(error);
}
} // namespace lightcone
