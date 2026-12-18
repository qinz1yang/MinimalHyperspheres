#pragma once
#include "geometry.hpp"
namespace bounds {
Jet integrated(Jet derivative){
    for(int order=0;order<=3;order++)for(int col=0;col<=order;col++)derivative.at(order-col,col)=-derivative.at(order-col,col)/(col+1);
    return derivative;
}
void tighten(Jet &quotient,const Jet &numerator,I distance,int degree){
    for(int order=0;order<=degree;order++)for(int col=0;col<=order;col++){
        int row=order-col;
        I direct=numerator.data[index(row,col)];
        if(col)direct=direct+col*quotient.at(row,col-1);
        quotient.at(row,col)=meet(quotient.at(row,col),direct/positive(distance));
    }
}
struct Integral {
    Jet gap,den,yquot;
    Integral(const Engine &engine,I radius,I distance,int count){
        for(int idx=0;idx<count;idx++){
            double low=double(idx)/count,high=double(idx+1)/count;
            auto box=engine.eval(radius,meet(1-I(low,high)*distance,I(0,1)));
            Jet alpha=I(3.141592653589793,3.1415926535897936)/6-read(box.x);
            Jet numerator=cs(alpha)*read(box.x,0,1),denominator=-cs(read(box.z))*read(box.z,0,1),latitude=-partial(read(box.y,0,1),1);
            I bottom=1,top=1;
            for(int col=0;col<=3;col++){
                bottom=bottom*low;top=top*high;I weight=(top-bottom)/(col+1);
                for(int row=0;row<=3-col;row++){
                    gap.at(row,col)=gap.at(row,col)+weight*numerator.at(row,col);
                    den.at(row,col)=den.at(row,col)+weight*denominator.at(row,col);
                    yquot.at(row,col)=yquot.at(row,col)+weight*latitude.at(row,col);
                }
            }
        }
    }
};
struct Fields : Frame {
    Jet ht,hz,ratio,drift,fluxT,fluxZ,coeff[6],den;
    bool pole;
    Fields(I radius,const Box &box,bool near,const Box *extension=nullptr,I distance=0,const Integral *parts=nullptr):Frame(radius,box),pole(near){
        Jet radial(radius);radial.data[1]=1;
        Jet bend=psi(time),gap=wall,num=normalGap;
        den=sine;
        Jet reduced=den;
        if(pole||extension){
            const Box &wide=extension?*extension:box;
            Jet alpha=I(3.141592653589793,3.1415926535897936)/6-read(wide.x);
            gap=integrated(-cs(alpha)*read(wide.x,0,1));
            reduced=integrated(cs(read(wide.z))*read(wide.z,0,1));
            if(pole)den=reduced;
            Jet yquot=divided(read(wide.y,0,1));
            if(parts){gap=parts->gap;reduced=parts->den;yquot=parts->yquot;}
            if(extension){
                tighten(gap,wall,distance,3);tighten(reduced,sine,distance,3);tighten(yquot,read(box.y,0,1),distance,2);
            }
            num=yquot*normalFactor;
        }
        Jet logRho=(loggap+logarithm(gap)-logarithm(reduced))*0.5;
        Jet logK=bend-1.5*radial-logRho;
        ratio=exponential(bend-2.5*radial-logRho-logarithm(scale));
        ht=dt(logK);hz=dz(logK);drift=dt(bend);
        fluxT=metric.tt*ht+metric.tz*hz;fluxZ=metric.zt*ht+metric.zz*hz;
        coeff[0]=1;coeff[1]=shape.tt+shape.zz;coeff[2]=shape.tt*shape.zz-shape.tz*shape.zt;
        int degree=2;
        for(auto orbit:{other[0],other[1],speed+num/gap}){
            for(int idx=++degree;idx>=1;idx--)coeff[idx]=coeff[idx]+orbit*coeff[idx-1];
        }
    }
    Jet over(const Jet &arg)const{return (pole?divided(arg):arg)/den;}
    Jet divergence(const Jet &first,const Jet &second)const{return dt(first)+dz(second)+cosine*over(second);}
    Jet scalar()const{return -divergence(fluxT,fluxZ)+(ht-2*drift)*fluxT+hz*fluxZ-coeff[1]*coeff[1]+2*coeff[2];}
    Jet bt()const{return -divergence(metric.tt,metric.zt)-2*drift*metric.tt;}
    Jet bz()const{return -dt(metric.tz)-dz(metric.zz)-2*drift*metric.tz;}
    I lap(const Jet &arg,bool odd)const{
        I extra=odd?cosine.val()*dz(over(arg)).val()-arg.val():cosine.val()*over(dz(arg)).val();
        return dt(dt(arg)).val()+dz(dz(arg)).val()+extra;
    }
};
I square(I value){double high=std::max(-value.lo,value.hi),low=std::max({0.,value.lo,-value.hi});return I(low,high)*I(low,high);}
I norm(std::initializer_list<I> values){I sum=0;for(auto value:values)sum=sum+square(value);return sqrt(sum);}
struct Triple {I value,gradient,laplace;};
Triple component(const Fields &field,const Jet &arg,bool odd=false,bool full=true){
    return {arg.val(),norm({field.dt(arg).val(),field.dz(arg).val(),odd?field.over(arg).val():I(0)}),full?field.lap(arg,odd):I(0)};
}
Triple combined(Triple first,Triple second){return {norm({first.value,second.value}),norm({first.gradient,second.gradient}),norm({first.laplace,second.laplace})};}
Triple matrix(const Fields &field,const Mat &mat,int identity){
    auto time=component(field,mat.tt),mixed=component(field,mat.tz,true),reverse=component(field,mat.zt,true),angular=component(field,mat.zz);
    I diff=angular.value-identity,der=field.dz(mat.zz).val(),adjust=angular.laplace-2*diff;
    return {norm({time.value,mixed.value,reverse.value,angular.value,angular.value,I(identity)}),
            norm({time.gradient,mixed.gradient,reverse.gradient,angular.gradient,angular.gradient,2*diff}),
            norm({time.laplace,mixed.laplace,reverse.laplace,adjust,adjust,4*diff,2*der,2*der})};
}
using Results=std::array<Triple,11>;
Results measure(const Fields &field){
    Results result;
    result[0]=matrix(field,field.metric,1);
    result[1]=combined(component(field,field.bt(),false,false),component(field,field.bz(),true,false));
    result[2]=component(field,field.scalar(),false,false);
    result[3]=combined(component(field,field.ht),component(field,field.hz,true));
    result[4]=component(field,field.ratio);result[5]=matrix(field,field.shape,0);
    for(int idx=1;idx<=5;idx++)result[5+idx]=component(field,field.coeff[idx]);
    return result;
}
}
