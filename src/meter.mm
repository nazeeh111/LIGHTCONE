#import <Foundation/Foundation.h>
#import <Metal/Metal.h>
#include <sys/resource.h>
#include <mach/mach.h>
#include <libproc.h>
#include <unistd.h>
#include <cstdio>
#include <cstdint>

extern "C" int lc_meter(uint64_t* data) {
    struct rusage_info_v6 ru{};
    auto k=proc_pid_rusage(getpid(),RUSAGE_INFO_V6,reinterpret_cast<rusage_info_t*>(&ru));
    if (!k) {
        data[0]=ru.ri_lifetime_max_phys_footprint;
        data[1]=ru.ri_energy_nj;
        data[2]=ru.ri_phys_footprint;
    }
    task_vm_info_data_t info{};
    mach_msg_type_number_t n=TASK_VM_INFO_COUNT;
    if (task_info(mach_task_self(),TASK_VM_INFO,reinterpret_cast<task_info_t>(&info),&n)==KERN_SUCCESS) {
        data[3]=info.resident_size_peak;
        data[4]=info.ledger_phys_footprint_peak;
    }
    @autoreleasepool {
        auto *p=NSProcessInfo.processInfo;
        data[5]=p.physicalMemory;
        data[6]=p.activeProcessorCount;
        data[7]=p.thermalState;
    }
    return k;
}
extern "C" const char *lc_device(){
    @autoreleasepool {
        id<MTLDevice> device=MTLCreateSystemDefaultDevice();
        if (!device) return "unavailable";
        static char name[256];
        snprintf(name,sizeof name,"%s",device.name.UTF8String);
        return name;
    }
}
