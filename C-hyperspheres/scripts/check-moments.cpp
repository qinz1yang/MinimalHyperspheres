#include "lift.hpp"
#include <cassert>
#include <iomanip>
#include <iostream>
#include <omp.h>

namespace review {
using namespace bounds;
using cap::detail::hull;
using cap::detail::mag;
constexpr int frequency=64, bands=512, start=-5*frequency, finish=6*frequency;
const I empty(INFINITY,-INFINITY);

struct Table {
    std::vector<I> data;
    I range=empty;
    long accepted=0;
    Table():data((finish-start)*bands,empty){}
    void add(I time,I cosine,I value){
        auto first=[](double arg,int low,int high){return std::clamp(int(std::ceil(arg))-1,low,high-1);};
        auto last=[](double arg,int low,int high){return std::clamp(int(std::floor(arg)),low,high-1);};
        I row=time*frequency,col=cosine*bands;
        assert(mag(row)<100000 && mag(col)<100000 && cosine.hi>=0 && cosine.lo<=1);
        for(int idx=first(row.lo,start,finish);idx<=last(row.hi,start,finish);++idx){
            for(int cell=first(col.lo,0,bands);cell<=last(col.hi,0,bands);++cell){
                auto& slot=data[(idx-start)*bands+cell];
                slot=hull(slot,value);
            }
        }
        range=hull(range,value);
        ++accepted;
    }
    void merge(const Table& other){
        range=hull(range,other.range);
        for(size_t idx=0;idx<data.size();++idx)data[idx]=hull(data[idx],other.data[idx]);
        accepted+=other.accepted;
    }
};

Jet potential(const Engine& engine,I radius,I angle,const Box& box){
    auto compute=[](const Fields& frame){return frame.scalar()+frame.dt(frame.drift)+frame.drift*frame.drift;};
    if(angle.hi==1)return compute(Fields(radius,box,true));
    if(angle.lo<0.75)return compute(Fields(radius,box,false));
    auto extra=engine.eval(radius,I(angle.lo,1));
    auto distance=1-angle;
    if(angle.lo<0.875)return compute(Fields(radius,box,false,&extra,distance));
    Integral parts(engine,radius,distance,8);
    return compute(Fields(radius,box,false,&extra,distance,&parts));
}

void cover(const Engine& engine,Table& table,I radial,I angle,int depth){
    double middle=(radial.lo+radial.hi)/2,center=(angle.lo+angle.hi)/2;
    double width=radial.hi-radial.lo,height=angle.hi-angle.lo;
    bool splitRadial=width>2*height;
    try{
        auto box=engine.eval(radial,angle);
        I time=box.t[0][0];
        bool far=time.hi< -4 || time.lo>4;
        Jet probe=potential(engine,radial,angle,box);
        I value=probe.val();
        I costS=I(mag(probe.data[1]))*(width/2),costV=I(mag(probe.data[2]))*(height/2);
        double tolerance=far?0.057:0.046;
        double limit=(costS+costV).hi;
        if(limit<=tolerance && value.hi-value.lo>1.5*tolerance){
            auto midpoint=engine.eval(middle,center);
            I sample=potential(engine,middle,center,midpoint).val();
            value=meet(value,sample+I(-limit,limit));
        }
        value=value+I(-1e-8,1e-8);
        if(value.lo>=-8 && value.hi<=8 && value.hi-value.lo<=2.1*tolerance){
            table.add(time,cos(box.z[0][0]),value);
            return;
        }
        if(std::isfinite(limit) && limit>0)splitRadial=costS.hi>costV.hi;
        if(far && width>256*height)splitRadial=true;
        if(width<height/16)splitRadial=false;
        if(depth==0)std::cerr<<"unresolved range "<<value.lo<<" : "<<value.hi<<'\n';
    }catch(const Retry&){}
    if(!depth){std::cerr<<std::setprecision(17)<<"bad cell "<<radial.lo<<' '<<radial.hi<<' '<<angle.lo<<' '<<angle.hi<<std::endl;std::abort();}
    if(splitRadial){
        cover(engine,table,{radial.lo,middle},angle,depth-1);
        cover(engine,table,{middle,radial.hi},angle,depth-1);
    }else{
        cover(engine,table,radial,{angle.lo,center},depth-1);
        cover(engine,table,radial,{center,angle.hi},depth-1);
    }
}

I mass(I arg,bool third){
    I cube=arg*arg*arg;
    if(!third)return cube;
    return cube*(21+arg*arg*(25*arg*arg-42))/4;
}

I ramp(double time){
    const int knots[]={-12,-8,-4,0,2,6,7},values[]={4,0,-10,-28,-43,-104,-111};
    if(time<=-3)return I(4)/20;
    for(int idx=1;idx<7;idx++)if(time*4<=knots[idx]){
        I ratio=(4*I(time)-knots[idx-1])/(knots[idx]-knots[idx-1]);
        return (values[idx-1]+ratio*(values[idx]-values[idx-1]))/20;
    }
    return I(-111)/20;
}

bool summarize(const Table& table){
    std::cout<<std::setprecision(13)<<"leaves "<<table.accepted<<" range "<<table.range.lo<<' '<<table.range.hi<<std::endl;
    bool pass=true;
    for(bool third:{false,true}){
        I means=empty;
        double variance=0;
        int failed=0;
        for(int row=third?3*frequency:start;row<finish;row++){
            I mean=0;
            const I* values=table.data.data()+(row-start)*bands;
            for(int col=0;col<bands;col++){
                assert(values[col].lo<=values[col].hi);
                I weight=mass(I(col+1)/bands,third)-mass(I(col)/bands,third);
                mean=mean+weight*values[col];
            }
            I center=(mean.lo+mean.hi)/2;
            I second=0;
            for(int col=0;col<bands;col++){
                I weight=mass(I(col+1)/bands,third)-mass(I(col)/bands,third);
                second=second+weight*square(values[col]-center);
            }
            if(!third)mean=mean-hull(ramp(double(row)/frequency),ramp(double(row+1)/frequency));
            means=hull(means,mean);
            variance=std::max(variance,second.hi);
            if(!(second.hi<=(I(64)/25).lo && (third?mean.lo>=(I(-49)/10).hi:mag(mean)<=0.25))){
                if(++failed<=10)std::cout<<"miss "<<row<<' '<<mean.lo<<' '<<mean.hi<<' '<<second.hi<<'\n';
                pass=false;
            }
        }
        std::cout<<"third "<<third<<" mean bounds "<<means.lo<<' '<<means.hi<<" variance "<<variance<<" failed "<<failed<<std::endl;
    }
    return pass;
}
}

int main(){
    using namespace review;
    Engine engine("center.txt","chart.txt");
    Table table;
    #pragma omp parallel
    {
        Table local;
        #pragma omp for schedule(dynamic)
        for(int piece=0;piece<83*128;piece++){
            int panel=piece/128-46, offset=piece%128;
            I radial(panel+(offset/16)/8.,panel+(offset/16+1)/8.);
            I angle((offset%16)/16.,(offset%16+1)/16.);
            cover(engine,local,radial,angle,38);
        }
        #pragma omp critical
        table.merge(local);
    }
    if(!summarize(table))return 1;
    std::cout<<"PASS: both moment tests"<<std::endl;
}
