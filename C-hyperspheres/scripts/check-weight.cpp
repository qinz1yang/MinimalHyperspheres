#include "jets.hpp"
#include <cassert>
#include <iostream>

using cap::I;
using cap::Engine;
using cap::Box;
using cap::detail::mag;

I square(I arg){
    auto product=arg*arg;
    return {std::max(0.,product.lo),product.hi};
}

I weight(double time,I drift){
    I slope=I(5)/6;
    if(time<=3)return slope*time;
    if(time>=7)return drift*(I(time)-5)+5*slope;
    I coord=(I(time)-3)/4;
    return slope*time+4*(drift-slope)*square(square(coord))*(2.5+coord*(coord-3));
}

bool check(const Engine& engine,I drift,I radial,I angle,bool tail){
    Box point=engine.eval(radial,angle);
    auto& longitude=point.x;
    auto& height=point.y;
    auto& time=point.t;
    auto& polar=point.z;
    I scale=2/(exp(height[0][0])+exp(-height[0][0]));
    I tangent=square(longitude[0][1])+square(height[0][1]);
    I cross=longitude[0][1]*height[1][0]-height[0][1]*longitude[1][0];
    I area=tangent+square(scale*cross);
    I jac=time[0][1]*polar[1][0]-time[1][0]*polar[0][1];
    if(!(jac.lo>0 && area.lo>0 && scale.lo>0))return false;
    I density=scale*sqrt(area)/jac;
    if(!(density.hi<=4 && density.lo>0))return false;
    I ratio;
    if(angle.lo>=0.875){
        auto wall=engine.eval(radial,I(angle.lo,1));
        I lower=-cos(wall.z[0][0])*wall.z[0][1];
        if(!(lower.lo>0))return false;
        ratio=3*sin(3*wall.x[0][0])*wall.x[0][1]/lower;
    }else{
        I lower=sin(polar[0][0]);
        if(!(lower.lo>0))return false;
        ratio=cos(3*longitude[0][0])/lower;
    }
    if(!(ratio.lo>0))return false;
    I psi=cap::detail::hull(weight(time[0][0].lo,drift),weight(time[0][0].hi,drift));
    I multiplier=density*sqrt(square(scale)*scale*ratio/4)*exp(2.5*radial-psi);
    if(!(multiplier.lo>0 && multiplier.hi<=(tail?140:200)))return false;
    if(!(time[0][0].lo>=-150 && time[0][0].hi<=50))return false;
    if(tail && !(-polar[0][1].hi>=0.75 && -polar[0][1].lo<=4 && time[0][0].lo>=7))return false;
    I rowLimit=15*square(jac);
    if(!((square(polar[1][0])+square(polar[0][1])).hi<rowLimit.lo &&
         (square(time[1][0])+square(time[0][1])).hi<rowLimit.lo))return false;
    for(int radialOrder=0;radialOrder<=1;++radialOrder){
        int angleOrder=1-radialOrder;
        auto angular=[&](auto& field){return field[radialOrder][angleOrder+1];};
        auto axial=[&](auto& field){return field[radialOrder+1][angleOrder];};
        I deltaTangent=2*(longitude[0][1]*angular(longitude)+height[0][1]*angular(height));
        I deltaCross=angular(longitude)*height[1][0]+longitude[0][1]*axial(height)
                    -angular(height)*longitude[1][0]-height[0][1]*axial(longitude);
        I deltaJac=angular(time)*polar[1][0]+time[0][1]*axial(polar)
                  -axial(time)*polar[0][1]-time[1][0]*angular(polar);
        I logScale=I(-1,1)*height[radialOrder][angleOrder];
        I deltaArea=deltaTangent+2*square(scale)*cross*(deltaCross+logScale*cross);
        if(!(mag(logScale+deltaArea/(2*area)-deltaJac/jac)<20))return false;
    }
    return true;
}

long cover(const Engine& engine,I drift,I radial,I angle,bool tail,int depth=0){
    if(check(engine,drift,radial,angle,tail))return 1;
    if(depth>=32){
        std::cerr<<"failed "<<radial.lo<<' '<<radial.hi<<' '<<angle.lo<<' '<<angle.hi<<std::endl;
        std::abort();
    }
    if(!tail && radial.hi-radial.lo>2*(angle.hi-angle.lo)){
        double mid=(radial.lo+radial.hi)/2;
        return cover(engine,drift,{radial.lo,mid},angle,tail,depth+1)+cover(engine,drift,{mid,radial.hi},angle,tail,depth+1);
    }
    double mid=(angle.lo+angle.hi)/2;
    return cover(engine,drift,radial,{angle.lo,mid},tail,depth+1)+cover(engine,drift,radial,{mid,angle.hi},tail,depth+1);
}

int main(){
    Engine engine("center.txt","chart.txt");
    I drift=2.5/engine.eval(37,0.5).t[1][0];
    assert(drift.lo>=(I(19)/10).hi && drift.hi<=(I(197)/100).lo);
    long tail=cover(engine,drift,37,{0,1},true);
    long cells=0;
    #pragma omp parallel for schedule(dynamic) reduction(+:cells)
    for(int panel=-46;panel<37;++panel)cells+=cover(engine,drift,{double(panel),double(panel+1)},{0,1},false);
    std::cout<<"PASS, finite cells "<<cells<<", frozen cells "<<tail<<std::endl;
}
