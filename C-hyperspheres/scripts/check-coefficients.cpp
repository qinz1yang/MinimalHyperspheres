#include "lift.hpp"
#include <iostream>
#include <iomanip>
#include <cstdlib>
#include <string>
#include <optional>
using namespace bounds;
using Record=std::array<std::array<double,3>,11>;
const char* names[]={"B","b","c","h","p","R","e1","e2","e3","e4","e5"};
Record limits={{{3,3,7},{8,16,0},{32,128,0},{8,20,80},{128,192,512},{12,20,76},{32,64,480},{512,2048,65536},{4096,8192,1048576},{65536,131072,16777216},{1048576,2097152,268435456}}};
Record maxima{};
long long attempts=0,accepted=0;
Record record(const Fields &field){
    Results results=measure(field);Record out{};
    for(int idx=0;idx<11;idx++){
        auto entry=results[idx];
        out[idx]={std::max(-entry.value.lo,entry.value.hi),entry.gradient.hi,idx==1||idx==2?0.:std::max(-entry.laplace.lo,entry.laplace.hi)};
        for(double value:out[idx])if(!std::isfinite(value))throw Retry{};
    }
    return out;
}
void show(const Record &out){
    for(int idx=0;idx<11;idx++){
        std::cout<<names[idx];
        for(double value:out[idx])std::cout<<' '<<value;
        std::cout<<" sum "<<(I(out[idx][0])+2*I(out[idx][1])+out[idx][2]).hi<<'\n';
    }
    std::cout<<std::flush;
}
void cover(const Engine &engine,I radius,I angle,int depth){
    ++attempts;
    for(bool pole:{true,false}){
        if(pole && angle.lo<0.875)continue;
        if(!pole && angle.hi==1)continue;
        try{
            auto box=engine.eval(radius,pole?I(angle.lo,1):angle);
            Box extra;
            bool regular=!pole && angle.lo>=0.75;
            if(regular)extra=engine.eval(radius,I(angle.lo,1));
            std::optional<Integral> parts;
            if(regular && angle.lo>=0.875 && angle.hi-angle.lo<=1./256)parts.emplace(engine,radius,1-angle,8);
            Fields field(radius,box,pole,regular?&extra:nullptr,1-angle,parts?&*parts:nullptr);
            auto values=record(field);
            bool pass=true;
            for(int idx=0;idx<11;idx++)for(int slot=0;slot<3;slot++)if(!(values[idx][slot]<=limits[idx][slot]))pass=false;
            if(pass){
                ++accepted;
                for(int idx=0;idx<11;idx++)for(int slot=0;slot<3;slot++)maxima[idx][slot]=std::max(maxima[idx][slot],values[idx][slot]);
                return;
            }
            if(depth<=0 && (!pole||angle.hi==1))show(values);
        }catch(Retry &){}
    }
    if(depth<=0){
        std::cerr<<std::setprecision(17)<<"unresolved "<<radius.lo<<' '<<radius.hi<<' '<<angle.lo<<' '<<angle.hi<<" attempts "<<attempts<<'\n';
        std::exit(1);
    }
    if(radius.hi-radius.lo>2*(angle.hi-angle.lo)){
        double mid=(radius.lo+radius.hi)/2;
        cover(engine,I(radius.lo,mid),angle,depth-1);cover(engine,I(mid,radius.hi),angle,depth-1);
    }else{
        double mid=(angle.lo+angle.hi)/2;
        cover(engine,radius,I(angle.lo,mid),depth-1);cover(engine,radius,I(mid,angle.hi),depth-1);
    }
}
int main(int argc,char **argv){
    std::cout<<std::setprecision(17);
    Engine engine("center.txt","chart.txt");
    if(argc==5){
        cover(engine,I(std::stod(argv[1]),std::stod(argv[2])),I(std::stod(argv[3]),std::stod(argv[4])),40);
    }else if(argc==2 && std::string(argv[1])=="all"){
        if(!(engine.eval(-46,I(0,1)).t[0][0].hi<3 && engine.eval(37,I(0,1)).t[0][0].lo>7))throw std::logic_error("tail drift");
        std::cerr<<"tail drift OK\n";
        for(int panel=-46;panel<37;panel++){
            cover(engine,I(panel,panel+1),I(0,1),42);
            std::cerr<<"through "<<panel+1<<" leaves "<<accepted<<'\n';
        }
    }else{
        double width=argc==2?std::stod(argv[1]):0;
        for(double radius:{-46.,-2.,0.,0.5,1.,2.,4.,8.,37.})for(double angle:{0.,0.5,0.875,0.96875,1.}){
            I radial(std::max(-46.,radius-width),radius),angular(std::max(0.,angle-width),angle);
            std::cout<<"point "<<radius<<' '<<angle<<'\n';
            try{show(record(Fields(radial,engine.eval(radial,angular),angle==1)));}catch(Retry &){std::cout<<"retry\n";}
        }
        return 0;
    }
    show(maxima);std::cout<<"covered "<<accepted<<" leaves in "<<attempts<<" attempts\n";
}
