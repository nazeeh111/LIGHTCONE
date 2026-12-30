#include <lightcone/pivots.hpp>
#include <lightcone/wave.hpp>
#include <iostream>
#include <cmath>
#include <stdexcept>
int main() {
    using namespace lightcone;
    // Constrain the second edge of a two-port system.
    Vector G={2.,1.,1.,3.},drive={1.,0.},probe={0.,1.};
    Pivots state(2,G,drive,probe,4);
    int id[]={1};
    auto proposal=state.edit(id);
    if(std::abs(proposal.voltage-5./3)>1e-13 || state.revision()!=0)
        throw std::runtime_error("bad Schur proposal");
    state.edit(id,true);
    state.edit(id,true);
    if(std::abs(state.read().voltage-2.)>1e-12)throw std::runtime_error("edit failed to reverse");
    const int n=11,t=12;
    int sites[]={5,5,5,7,5,5};
    std::vector<double> c(n*n*n,.25),d(n*n*n,.01),y(2*t);
    Wave room{n,n,n,t,2,c.data(),d.data(),sites};
    auto count=room.propagate(0,true,nullptr,nullptr,nullptr,y.data());
    if(y[1]!=0 || y[3]!=0 || std::abs(y[5]-.0625)>1e-14)
        throw std::runtime_error("wrong first arrival");
    std::cout<<"Voltage "<<proposal.voltage<<", "<<count<<" active wave updates\n";
}
