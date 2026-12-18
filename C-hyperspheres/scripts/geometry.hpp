#pragma once
#include <algorithm>
#include <cmath>
#include <array>
#include <stdexcept>
#include "jets.hpp"
namespace bounds {
using namespace cap;
struct Retry {};
inline I positive(I value){if(!(value.lo>0))throw Retry{};return value;}
inline I meet(I left,I right){
    I result(std::max(left.lo,right.lo),std::min(left.hi,right.hi));
    if(!(result.lo<=result.hi))throw std::logic_error("empty intersection");
    return result;
}
constexpr int index(int radial,int angular){return (radial+angular)*(radial+angular+1)/2+angular;}
struct Jet {
    I data[10];
    Jet(I value=0):data{value}{}
    Jet(double value):Jet(I(value)){}
    I &at(int radial,int angular){return data[index(radial,angular)];}
    I val()const{return data[0];}
};
Jet read(const I src[5][5],int radial=0,int angular=0){
    Jet out;
    for(int row=0;row<=3;row++)for(int col=0;col<=3-row;col++)out.at(row,col)=src[row+radial][col+angular];
    return out;
}
Jet operator+(Jet left,const Jet &right){for(int idx=0;idx<10;idx++)left.data[idx]=left.data[idx]+right.data[idx];return left;}
Jet operator-(Jet left,const Jet &right){for(int idx=0;idx<10;idx++)left.data[idx]=left.data[idx]-right.data[idx];return left;}
Jet operator-(Jet arg){for(auto &entry:arg.data)entry=-entry;return arg;}
Jet operator*(const Jet &left,const Jet &right){
    Jet out;
    auto &aa=left.data;auto &bb=right.data;auto &cc=out.data;
    cc[0]=aa[0]*bb[0];
    for(int idx=1;idx<10;idx++)cc[idx]=aa[0]*bb[idx]+aa[idx]*bb[0];
    cc[3]=cc[3]+2*(aa[1]*bb[1]);cc[4]=cc[4]+aa[1]*bb[2]+aa[2]*bb[1];cc[5]=cc[5]+2*(aa[2]*bb[2]);
    cc[6]=cc[6]+3*(aa[1]*bb[3]+aa[3]*bb[1]);cc[9]=cc[9]+3*(aa[2]*bb[5]+aa[5]*bb[2]);
    cc[7]=cc[7]+aa[2]*bb[3]+aa[3]*bb[2]+2*(aa[1]*bb[4]+aa[4]*bb[1]);
    cc[8]=cc[8]+aa[1]*bb[5]+aa[5]*bb[1]+2*(aa[2]*bb[4]+aa[4]*bb[2]);
    return out;
}
Jet compose(const Jet &arg,I value,I first,I second,I third){
    Jet out(value);auto &src=arg.data;auto &dst=out.data;
    for(int idx=1;idx<10;idx++)dst[idx]=first*src[idx];
    for(int axis=1;axis<=2;axis++)for(int other=axis;other<=2;other++){
        int pair=axis+other+1;
        dst[pair]=dst[pair]+second*src[axis]*src[other];
        for(int last=other;last<=2;last++){
            int triple=axis+other+last+3;
            dst[triple]=dst[triple]+third*src[axis]*src[other]*src[last]+second*(src[pair]*src[last]+src[axis+last+1]*src[other]+src[other+last+1]*src[axis]);
        }
    }
    return out;
}
Jet inverse(const Jet &arg){I inv=1/positive(arg.val());return compose(arg,inv,-inv*inv,2*inv*inv*inv,-6*inv*inv*inv*inv);}
Jet operator/(const Jet &num,const Jet &den){return num*inverse(den);}
Jet sn(const Jet &arg){I sine=sin(arg.val()),cosine=cos(arg.val());return compose(arg,sine,cosine,-sine,-cosine);}
Jet cs(const Jet &arg){I sine=sin(arg.val()),cosine=cos(arg.val());return compose(arg,cosine,-sine,-cosine,sine);}
Jet exponential(const Jet &arg){I value=exp(arg.val());return compose(arg,value,value,value,value);}
Jet logarithm(const Jet &arg){I inv=1/positive(arg.val());return compose(arg,log(arg.val()),inv,-inv*inv,2*inv*inv*inv);}
Jet root(const Jet &arg){I val=sqrt(positive(arg.val())),inv=1/val;return compose(arg,val,inv/2,-inv*inv*inv/4,3*inv*inv*inv*inv*inv/8);}
Jet partial(Jet arg,int axis){
    for(int order=0;order<=2;order++)for(int col=0;col<=order;col++)arg.at(order-col,col)=arg.at(order-col+1-axis,col+axis);
    for(int idx=6;idx<10;idx++)arg.data[idx]=0;
    return arg;
}
Jet divided(Jet extended){
    for(int order=0;order<=2;order++)for(int col=0;col<=order;col++)extended.at(order-col,col)=-extended.at(order-col,col+1)/(col+1);
    for(int idx=6;idx<10;idx++)extended.data[idx]=0;
    return extended;
}
struct Pair {Jet first,second;Jet operator()(const Jet &arg)const{return first*partial(arg,0)+second*partial(arg,1);}};
struct Mat {Jet tt,tz,zt,zz;};
struct Frame {
    Jet time,angle,sine,cosine,wall,area,scale,loggap,normalGap,normalFactor,other[2],speed;
    Pair dt,dz;
    Mat metric,shape;
    Frame(I radius,const Box &box){
        Jet lon=read(box.x),lat=read(box.y),xs=read(box.x,1),xv=read(box.x,0,1),ys=read(box.y,1),yv=read(box.y,0,1);
        time=read(box.t);angle=read(box.z);sine=sn(angle);cosine=cs(angle);
        Jet ts=read(box.t,1),tv=read(box.t,0,1),zs=read(box.z,1),zv=read(box.z,0,1);
        Jet jac=tv*zs-ts*zv,invjac=inverse(jac);
        dt={-zv*invjac,zs*invjac};dz={tv*invjac,-ts*invjac};
        Jet hyp=exponential(lat),sech=2/(hyp+inverse(hyp)),th=(hyp-inverse(hyp))*sech*0.5;
        Jet length=root(xv*xv+yv*yv),nx=-yv/length,ny=xv/length,tilt=nx*xs+ny*ys;
        Jet stretch=root(1+sech*sech*tilt*tilt),density=sech*length*stretch;
        area=density*invjac;scale=root(area);
        Jet gs=1+sech*sech*(xs*xs+ys*ys),gv=sech*sech*length*length,gm=sech*sech*(xs*xv+ys*yv);
        auto form=[](Jet aa,Jet ab,Jet bb,Pair left,Pair right){return left.first*(aa*right.first+ab*right.second)+left.second*(ab*right.first+bb*right.second);};
        Pair rowt{ts,tv},rowz{zs,zv};
        Jet factor=invjac/density;
        metric.tt=factor*form(gv,-gm,gs,rowt,rowt);metric.tz=metric.zt=factor*form(gv,-gm,gs,rowt,rowz);metric.zz=factor*form(gv,-gm,gs,rowz,rowz);
        Jet pref=-sech/stretch;
        Jet ss=pref*(nx*partial(xs,0)+ny*partial(ys,0)+tilt*gs+th*(ny*(xs*xs+ys*ys)-2*tilt*ys));
        Jet sv=pref*(nx*partial(xs,1)+ny*partial(ys,1)+tilt*gm+th*(ny*(xs*xv+ys*yv)-tilt*yv));
        Jet vv=pref*(nx*partial(xv,1)+ny*partial(yv,1)+tilt*gv+th*ny*length*length);
        Jet htt=form(ss,sv,vv,dt,dt)/scale,htz=form(ss,sv,vv,dt,dz)/scale,hzz=form(ss,sv,vv,dz,dz)/scale;
        shape={metric.tt*htt+metric.tz*htz,metric.tt*htz+metric.tz*hzz,metric.zt*htt+metric.zz*htz,metric.zt*htz+metric.zz*hzz};
        Jet common=-scale*(sech*tilt+ny*th/sech)/stretch,angular=-scale*nx/(stretch*sech);
        Jet alpha=I(3.141592653589793,3.1415926535897936)/6-lon;
        wall=sn(alpha);normalGap=angular*cs(alpha);normalFactor=scale*cs(alpha)/(stretch*sech*length);
        Jet beta=lon-I(3.141592653589793,3.1415926535897936)/3;
        other[0]=common+angular*sn(lon)/cs(lon);other[1]=common+angular*sn(beta)/cs(beta);
        speed=common;loggap=3*logarithm(sech)+logarithm(cs(lon))+logarithm(cs(beta));
        (void)radius;
    }
};
Jet psi(Jet time){
    I low=I(5)/6,high=I(2.5)/I(1.2729715472144552,1.2729715472144556),delta=high-low;
    I arg=time.val(),unit=(arg-3)/4;
    auto clamp=[](double val){return std::max(0.,std::min(1.,val));};
    I pos(clamp(unit.lo),clamp(unit.hi)),back=1-pos,prod=pos*back;
    I smooth=meet(pos*pos*pos*(10+pos*(-15+6*pos)),I(0,1));
    I excess=arg-7;
    I primitive=low*arg+delta*(4*pos*pos*pos*pos*(2.5+pos*(-3+pos))+I(std::max(0.,excess.lo),std::max(0.,excess.hi)));
    return compose(time,primitive,low+delta*smooth,delta*30*prod*prod/4,delta*60*prod*(1-2*pos)/16);
}
}
