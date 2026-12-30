#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <algorithm>
#include <cstdint>
#include <cstring>
#include <cstdio>
#include <mutex>

// Runtime compilation avoids a separate Metal developer tools dependency.
static NSString* source = @R"msl(
#include <metal_stdlib>
using namespace metal;
struct Shape { uint nx,ny,nz; float omega; };
kernel void relax3(device const float *x [[buffer(0)]],
                   device float *y [[buffer(1)]],
                   device const float *mass [[buffer(2)]],
                   device const float *rhs [[buffer(3)]],
                   constant Shape& p [[buffer(4)]],
                   uint3 t [[thread_position_in_grid]]) {
    uint w=p.nx,plane=w*p.ny;
    if (t.x>=w || t.y>=p.ny || t.z>=p.nz) return;
    uint i=t.x+w*t.y+plane*t.z;
    float v=x[i];
    float sum=(t.x>0?x[i-1]:0.f)+(t.x+1<w?x[i+1]:0.f)
             +(t.y>0?x[i-w]:0.f)+(t.y+1<p.ny?x[i+w]:0.f)
             +(t.z>0?x[i-plane]:0.f)+(t.z+1<p.nz?x[i+plane]:0.f);
    y[i]=fma(p.omega,rhs[i]+sum-(mass[i]+6.f)*v,v);
}
)msl";

namespace {
struct Shape { std::uint32_t nx,ny,nz; float omega; };
struct Context {
    id<MTLDevice> device=nil;
    id<MTLCommandQueue> queue=nil;
    id<MTLComputePipelineState> pipeline=nil;
    NSString* error=@"no Metal device in this process";
    Context() {
        device=MTLCreateSystemDefaultDevice();
        if (!device) return;
        NSError* err=nil;
        auto library=[device newLibraryWithSource:source options:nil error:&err];
        if (!library) {error=err.localizedDescription;return;}
        queue=[device newCommandQueue];
        auto kernel=[library newFunctionWithName:@"relax3"];
        pipeline=[device newComputePipelineStateWithFunction:kernel error:&err];
        if (!pipeline) error=err.localizedDescription;
    }
};
}
extern "C" int lc_metal(int nx,int ny,int nz,int steps,const float *weights,
                        const float* mass,const float* rhs,float* result,char* message,
                        size_t bytes,double* gpu_seconds) {
    @autoreleasepool {
        auto fail=[&](NSString* problem) {
            if (message && bytes) snprintf(message,bytes,"%s",problem.UTF8String);
            return 1;
        };
        static Context ctx;
        if (!ctx.pipeline || !ctx.queue) return fail(ctx.error);
        if (nx<1 || ny<1 || nz<1 || steps<1 || nx>16384 || ny>16384 || nz>16384 ||
            !weights || !mass || !rhs || !result) return fail(@"invalid Metal inputs");
        const size_t count=size_t(nx)*ny*nz, length=count*sizeof(float);
        if (count>UINT32_MAX || length>ctx.device.maxBufferLength ||
            4*length>ctx.device.recommendedMaxWorkingSetSize)
            return fail(@"grid exceeds Metal working set");
        auto alloc=[&](){return [ctx.device newBufferWithLength:length options:MTLResourceStorageModeShared];};
        id<MTLBuffer> a=alloc(),b=alloc(),m=alloc(),f=alloc();
        if (!a || !b || !m || !f) return fail(@"shared buffer allocation failed");
        std::memset(a.contents,0,length);
        std::memcpy(m.contents,mass,length);
        std::memcpy(f.contents,rhs,length);
        auto width=ctx.pipeline.threadExecutionWidth;
        auto height=std::min<NSUInteger>(4,ctx.pipeline.maxTotalThreadsPerThreadgroup/width);
        MTLSize group=MTLSizeMake(width,height,1);
        MTLSize grid=MTLSizeMake(nx,ny,nz);
        double elapsed=0.;
        // Commands are ordered on one queue. Wait once per bounded group of
        // dispatches before reclaiming transient encoding resources.
        for (int first=0; first<steps; first+=256) @autoreleasepool {
            auto command=[ctx.queue commandBuffer];
            if (!command) return fail(@"command allocation failed");
            auto enc=[command computeCommandEncoder];
            if (!enc) return fail(@"compute encoder unavailable");
            [enc setComputePipelineState:ctx.pipeline];
            [enc setBuffer:m offset:0 atIndex:2]; [enc setBuffer:f offset:0 atIndex:3];
            for (int step=first; step<std::min(steps,first+256); ++step) {
                Shape shape{unsigned(nx),unsigned(ny),unsigned(nz),weights[step]};
                [enc setBuffer:a offset:0 atIndex:0]; [enc setBuffer:b offset:0 atIndex:1];
                [enc setBytes:&shape length:sizeof(shape) atIndex:4];
                [enc dispatchThreads:grid threadsPerThreadgroup:group];
                id<MTLBuffer> tmp=a; a=b; b=tmp;
            }
            [enc endEncoding];
            [command commit];
            [command waitUntilCompleted];
            if (command.status!=MTLCommandBufferStatusCompleted)
                return fail(command.error.localizedDescription ?: @"Metal execution failed");
            elapsed+=command.GPUEndTime-command.GPUStartTime;
        }
        std::memcpy(result,a.contents,length);
        if (gpu_seconds) *gpu_seconds=elapsed;
        if (message && bytes) snprintf(message,bytes,"%s",ctx.device.name.UTF8String);
        return 0;
    }
}
