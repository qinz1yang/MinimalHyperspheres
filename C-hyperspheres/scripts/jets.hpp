#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstring>
#include <cstdint>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <vector>
#include <gmpxx.h>
namespace cap {
struct I {
    double lo, hi;
    I(double value=0): lo(value), hi(value) {}
    I(double lower,double upper):lo(lower),hi(upper) {}
};
namespace detail {
inline double up(double value){
    if(value==0) return 0x1p-1074;
    if(value==INFINITY) return value;
    uint64_t bits;
    std::memcpy(&bits,&value,8);
    bits+=value>0?1:-1;
    std::memcpy(&value,&bits,8);
    return value;
}
inline double down(double value){return -up(-value);}
inline I widen(double low,double high){return {down(low),up(high)};}
inline double mag(I value){return std::max(-value.lo,value.hi);}
inline I sym(double value){return {-value,value};}
inline I hull(I first,I second){return {std::min(first.lo,second.lo),std::max(first.hi,second.hi)};}
inline const I pi(0x1.921fb54442d18p1,0x1.921fb54442d19p1);
}
inline I operator+(I first,I second){return detail::widen(first.lo+second.lo,first.hi+second.hi);}
inline I operator-(I first,I second){return detail::widen(first.lo-second.hi,first.hi-second.lo);}
inline I operator-(I value){return {-value.hi,-value.lo};}
inline I operator*(I first,I second){
    double low=first.lo*second.lo,cross=first.lo*second.hi,
        other=first.hi*second.lo,high=first.hi*second.hi;
    if(std::isnan(low)||std::isnan(cross)||std::isnan(other)||std::isnan(high)) return detail::sym(INFINITY);
    return detail::widen(std::min({low,cross,other,high}),std::max({low,cross,other,high}));
}
inline I operator/(I first,I second){
    if(second.lo<=0&&second.hi>=0) return detail::sym(INFINITY);
    return first*detail::widen(1/second.hi,1/second.lo);
}
inline I sqrt(I value){
    if(value.hi<0) throw std::domain_error("sqrt");
    return {value.lo<=0?0:detail::down(std::sqrt(value.lo)),detail::up(std::sqrt(value.hi))};
}
namespace detail {
inline I trig(I value,int phase){
    if(mag(value)>1e6||value.hi-value.lo>1) return {-1,1};
    int turns=int(std::round((value.lo+value.hi)/pi.lo));
    I arg=value-turns*(pi*0.5);
    if(mag(arg)>1.5) return {-1,1};
    phase=(phase+turns+1000000)%4;
    I square=arg*arg,poly=1;
    int odd=1-phase%2;
    for(int idx=24+odd;idx>=2;idx-=2) poly=1-square*poly/(idx*(idx-1));
    if(odd) poly=arg*poly;
    return (phase>=2?-poly:poly)+sym(1e-20);
}
inline const I ln2(0x1.62e42fefa39efp-1,0x1.62e42fefa39f0p-1);
inline I exponential(double value){
    if(value < -746) return {0,0x1p-1074};
    if(value > 710) return {0x1.fffffffffffffp1023,INFINITY};
    int power=int(std::round(value/ln2.lo));
    I arg=I(value)-power*ln2,poly=1;
    for(int idx=16;idx;--idx) poly=1+arg*poly/idx;
    poly=poly+sym(1e-20);
    return widen(std::scalbn(poly.lo,power),std::scalbn(poly.hi,power));
}
inline I logarithm(double value){
    if(value<=0) return -INFINITY;
    if(value==INFINITY) return INFINITY;
    int power;
    I mant=std::frexp(value,&power);
    if(mant.lo<0.75){mant=mant*2;--power;}
    I arg=(mant-1)/(mant+1),square=arg*arg,poly=0;
    for(int idx=31;idx>0;idx-=2) poly=I(1)/idx+square*poly;
    return power*ln2+2*arg*poly+sym(1e-22);
}
}
inline I sin(I value){return detail::trig(value,0);}
inline I cos(I value){return detail::trig(value,1);}
inline I exp(I value){return {std::max(0.,detail::exponential(value.lo).lo),detail::exponential(value.hi).hi};}
inline I log(I value){
    if(value.hi<=0) throw std::domain_error("log");
    return {detail::logarithm(value.lo).lo,detail::logarithm(value.hi).hi};
}
struct Box { I x[5][5],y[5][5],t[5][5],z[5][5]; };
struct Engine {
    struct Data;
    std::shared_ptr<const Data> data;
    Engine(const char* center_path,const char* chart_path);
    Box eval(I s,I v) const;
};
namespace detail {
constexpr int degree=16, angles=32;
using Jet=I[5][5];
inline Jet& field(Box& box,int index){return index==0?box.x:index==1?box.y:index==2?box.t:box.z;}
inline int falling(int order,int count){
    int product=1;
    for(int idx=0;idx<count;idx++) product*=order-idx;
    return product;
}
inline mpz_class ten(int power){
    if(power<0) throw std::runtime_error("wrong precision");
    mpz_class result;
    mpz_ui_pow_ui(result.get_mpz_t(),10,power);
    return result;
}
inline mpz_class decimal(std::istream& input){
    std::string text;
    if(!(input>>text)) throw std::runtime_error("chart truncated");
    auto pos=text.find('e');
    int power=80+std::stoi(text.substr(pos+1));
    text.resize(pos);
    pos=text.find('.');
    power-=int(text.size()-pos-1);
    text.erase(pos,1);
    return mpz_class(text,10)*ten(power);
}
struct Term {int channel,freq,order; mpz_class coeff;};
struct Input {
    double edges[24];
    std::vector<Term> terms[25];
    Input(const char* center,const char* chart){
        std::ifstream source(center),map(chart);
        int count,limit,size;
        if(!(source>>count>>limit>>size)||count!=80||limit!=64||size!=24) throw std::runtime_error("center header");
        if(!(map>>count>>limit>>size)||count!=23||limit!=68||size!=64) throw std::runtime_error("chart header");
        for(double& edge:edges){
            double check;
            if(!(source>>edge)||!(map>>check)||check!=edge) throw std::runtime_error("edges");
        }
        int panel,mode,order,rows=0;
        mpz_class value,scale=ten(29);
        while(source>>panel>>order>>mode>>value){
            terms[panel?panel:24].push_back({mode%2,mode,order,value*scale});
            rows++;
        }
        if(rows!=76993) throw std::runtime_error("center truncated");
        auto left=decimal(map),right=decimal(map),slope=decimal(map);
        terms[0]={{2,0,0,left},{2,0,1,3*ten(80)}};
        terms[24].push_back({2,0,0,right});
        terms[24].push_back({2,0,1,slope});
        for(int idx=1;idx<=68;idx++) terms[24].push_back({3,2*idx,0,-decimal(map)});
        rows=0;
        while(map>>panel>>mode>>order){
            auto even=decimal(map),odd=decimal(map);
            if(even!=0) terms[panel+1].push_back({2,2*mode,order,even});
            if(odd!=0) terms[panel+1].push_back({3,2*mode,order,-odd});
            rows++;
        }
        if(rows!=9769) throw std::runtime_error("chart truncated");
    }
};
using Integers=std::array<mpz_class,65>;
struct Exact {
    Integers modes[4][160];
    mpz_class denom;
    Exact(const Input& input,int panel,double center,double half){
        bool tail=panel==0||panel==24;
        double origin=tail?input.edges[panel?23:0]:(input.edges[panel-1]+input.edges[panel])/2;
        double width=tail?1:(input.edges[panel]-input.edges[panel-1])/2;
        long offset=long((center-origin)*131072),step=long(half*131072),unit=long(width*131072);
        if(offset!=(center-origin)*131072||step!=half*131072||unit!=width*131072) throw std::logic_error("grid");
        Integers basis[65];
        basis[0][0]=1;basis[1][0]=offset;basis[1][1]=step;
        for(int row=2;row<=64;row++) for(int col=0;col<=row;col++){
            basis[row][col]=2*offset*basis[row-1][col]-unit*unit*basis[row-2][col];
            if(col) basis[row][col]+=2*step*basis[row-1][col-1];
        }
        mpz_class factor=1;
        for(int row=64;row>=0;row--){
            for(int col=0;col<=row;col++) basis[row][col]*=factor;
            if(row) factor*=unit;
        }
        denom=factor*ten(80);
        for(const auto& term:input.terms[panel]) for(int col=0;col<=term.order;col++)
            mpz_addmul(modes[term.channel][term.freq][col].get_mpz_t(),term.coeff.get_mpz_t(),basis[term.order][col].get_mpz_t());
    }
};
struct Angular {
    I coeff[degree+1];
    double bound[degree+2];
    void init(int freq,int cell,bool cosine){
        int phase=freq*(2*cell+1),quarter=2*angles;
        int turns=(phase+quarter/2)/quarter;
        I arg=pi*((phase-turns*quarter)/(4.*angles));
        I wave[]={sin(arg),cos(arg),-sin(arg),-cos(arg)};
        I power=1;
        for(int col=0;col<=degree+1;col++){
            bound[col]=power.hi;
            if(col<=degree) coeff[col]=power*wave[(turns+cosine+col)%4];
            power=power*(pi*(freq/(4.*angles)))/(col+1);
        }
    }
};
struct Polynomial {
    double coeff[degree+1][degree+1]{};
    double error[5][5]{},gradient[6][6]{};
    void prepare(I (&tensor)[degree+1][degree+1],I (&tail)[5][5]){
        for(int row=0;row<=degree;row++) for(int col=0;col<=degree-row;col++){
            I entry=tensor[row][col];
            coeff[row][col]=entry.lo;
            double uncertainty=up(entry.hi-entry.lo);
            for(int ds=0;ds<=std::min(row,5);ds++) for(int dv=0;dv<=std::min(col,5-ds);dv++){
                double multiplier=double(falling(row,ds))*falling(col,dv);
                auto& sum=gradient[ds][dv];
                sum=up(sum+up(mag(entry)*multiplier));
                if(ds+dv<=4) tail[ds][dv]=tail[ds][dv]+I(uncertainty)*multiplier;
            }
        }
        if(!std::isfinite(gradient[0][0]) || gradient[0][0]>=1000000)
            throw std::overflow_error("Horner absolute coefficient sum is not finite and below 1000000");
        for(int ds=0;ds<=4;ds++) for(int dv=0;dv<=4-ds;dv++)
            error[ds][dv]=(tail[ds][dv]+I(0x1p-45)*gradient[ds][dv]+1e-300).hi;
    }
    void evaluate(I radial,I angular,double half,Jet& out) const {
        double mid=(radial.lo+radial.hi)/2,angle=(angular.lo+angular.hi)/2;
        double radius=mag(radial-mid),spread=mag(angular-angle);
        double values[5][5]{};
        for(int row=degree;row>=0;row--){
            double line[5]{};
            for(int col=degree-row;col>=0;col--){
                for(int dv=4;dv>0;dv--) line[dv]=angle*line[dv]+dv*line[dv-1];
                line[0]=angle*line[0]+coeff[row][col];
            }
            for(int ds=4;ds>=0;ds--) for(int dv=0;dv<=4-ds;dv++)
                values[ds][dv]=mid*values[ds][dv]+(ds?ds*values[ds-1][dv]:line[dv]);
        }
        I scale=1;
        double bounds[6][6]{};
        for(int ds=5;ds>=0;ds--) for(int dv=5-ds;dv>=0;dv--){
            if(ds+dv==5){bounds[ds][dv]=gradient[ds][dv];continue;}
            double err=up(error[ds][dv]+up(up(radius*bounds[ds+1][dv])+up(spread*bounds[ds][dv+1])));
            out[ds][dv]=I(values[ds][dv])+sym(err);
            bounds[ds][dv]=mag(out[ds][dv]);
        }
        for(int ds=0;ds<=4;ds++){
            double factor=1;
            for(int dv=0;dv<=4-ds;dv++,factor*=2*angles) out[ds][dv]=out[ds][dv]*(scale*factor);
            scale=scale/half;
        }
    }
};
using Waves=Angular[angles][2][160];
struct Table {
    Polynomial cells[angles][4];
    Table(const Waves& waves,const Exact& base,const Exact* subtract=nullptr){
        mpq_class rational;
        rational.get_den()=base.denom;
        if(subtract) rational.get_den()*=subtract->denom;
        for(int channel=0;channel<4;channel++){
            I tensor[angles][degree+1][degree+1]{},tail[5][5]{};
            for(int freq=0;freq<160;freq++){
                auto& powers=waves[0][channel==2][freq].bound;
                for(int row=0;row<=64;row++){
                    auto& num=rational.get_num();
                    num=base.modes[channel][freq][row];
                    if(subtract) num=num*subtract->denom-subtract->modes[channel][freq][row]*base.denom;
                    if(num==0) continue;
                    mpq_class reduced=rational;
                    reduced.canonicalize();
                    double approx=reduced.get_d();
                    I entry=widen(approx,approx);
                    for(int ds=0;ds<=std::min(row,4);ds++) for(int dv=0;dv<=4-ds;dv++){
                        int missing=std::max(dv,degree+1-row);
                        tail[ds][dv]=tail[ds][dv]+I(mag(entry))*powers[missing]*falling(row,ds)*falling(missing,dv);
                    }
                    if(row>degree) continue;
                    for(int cell=0;cell<angles;cell++){
                        const auto& wave=waves[cell][channel==2][freq];
                        for(int col=0;col<=degree-row;col++){
                            auto& dest=tensor[cell][row][col];
                            dest=dest+entry*wave.coeff[col];
                        }
                    }
                }
            }
            for(int cell=0;cell<angles;cell++){
                I errors[5][5];
                std::memcpy(errors,tail,sizeof tail);
                cells[cell][channel].prepare(tensor[cell],errors);
            }
        }
    }
};
using Weight=std::array<I,5>;
inline Weight logistic(I arg){
    if(arg.lo>=63./64){
        I tiny=sym(1e-24);
        return {1+tiny,tiny,tiny,tiny,tiny};
    }
    if(arg.hi<=-63./64){
        I tiny=sym(1e-24);
        return {tiny,tiny,tiny,tiny,tiny};
    }
    arg={std::max(arg.lo,-63./64),std::min(arg.hi,63./64)};
    I plus=2/(1-arg),minus=2/(1+arg),power=plus,other=minus;
    I phase=plus-minus;
    bool flip=phase.lo>=0;
    I small=exp(flip?-phase:phase);
    I value=small/(1+small),prod=value*(1-value),diff=1-2*value;
    Weight result{flip?1-value:value};
    I deriv[5];
    for(int idx=1;idx<=4;idx++){
        power=power*plus*idx/2;other=-other*minus*idx/2;
        deriv[idx]=power-other;
    }
    I first=deriv[1],second=deriv[2],third=deriv[3],fourth=deriv[4];
    if(flip) diff=-diff;
    result[1]=prod*first;
    result[2]=prod*(second+diff*first*first);
    result[3]=prod*(third+3*diff*first*second+(1-6*prod)*first*first*first);
    result[4]=prod*(fourth+diff*(4*first*third+3*second*second)+6*(1-6*prod)*first*first*second+diff*(1-12*prod)*first*first*first*first);
    return result;
}
inline Weight smooth(I arg){
    if(arg.hi<-63./64||arg.lo>63./64) return logistic(arg);
    Weight result=logistic(I(arg.lo));
    for(double start=arg.lo;start<arg.hi;){
        double stop=std::min(arg.hi,start+1./64);
        if(start<-63./64) stop=std::min(stop,-63./64);
        if(start<63./64) stop=std::min(stop,63./64);
        auto part=logistic({start,stop});
        for(int idx=0;idx<=4;idx++) result[idx]=hull(result[idx],part[idx]);
        start=stop;
    }
    return result;
}
inline Weight chartWeight(I arg){
    I coord=(arg+1)/2,prod=coord*(1-coord),delta=-arg;
    return {coord*coord*coord*coord*(35+coord*(-84+coord*(70-20*coord))),
        70*prod*prod*prod,105*prod*prod*delta,105*prod*(delta*delta-prod),
        52.5*delta*(delta*delta-6*prod)};
}
inline I clip(I value){return {std::max(-1.,value.lo),std::min(1.,value.hi)};}
struct Tile {
    double low,high,center,half,seam,width;
    std::unique_ptr<Table> base,change;
    Tile(const Waves& waves,const Input& input,int panel,double lower,double upper,double origin,double radius):
        low(lower),high(upper),center((low+high)/2),half((high-low)/2),seam(origin),width(radius){
        auto left=std::make_unique<Exact>(input,panel,center,half);
        base=std::make_unique<Table>(waves,*left);
        if(width){
            auto right=std::make_unique<Exact>(input,panel+1,center,half);
            change=std::make_unique<Table>(waves,*right,left.get());
        }
    }
    void append(Box& result,bool& fresh,I radial,I angle)const{
        I local=clip((radial-center)/half);
        Weight weights[2];
        if(change){
            I arg=clip((radial-seam)/width);
            weights[0]=smooth(arg);weights[1]=chartWeight(arg);
            if(radial.lo==-46||radial.hi==37) weights[1][4]=hull(weights[1][4],0);
            for(auto& weight:weights){
                I factor=1;
                for(int idx=1;idx<=4;idx++){
                    factor=factor/width;
                    weight[idx]=weight[idx]*factor;
                }
            }
        }
        for(int cell=std::min(angles-1,int(angle.lo*angles));cell<angles&&cell<=angle.hi*angles;cell++){
            I angular=clip(angle*(2*angles)-(2*cell+1));
            for(int channel=0;channel<4;channel++){
                Jet value;
                base->cells[cell][channel].evaluate(local,angular,half,value);
                if(change){
                    Jet delta;
                    change->cells[cell][channel].evaluate(local,angular,half,delta);
                    for(int ds=0;ds<=4;ds++) for(int dv=0;dv<=4-ds;dv++) for(int order=0;order<=ds;order++)
                        value[ds][dv]=value[ds][dv]+(falling(ds,order)/falling(order,order))*weights[channel/2][order]*delta[ds-order][dv];
                }
                auto& dest=field(result,channel);
                for(int ds=0;ds<=4;ds++) for(int dv=0;dv<=4-ds;dv++)
                    dest[ds][dv]=fresh?value[ds][dv]:hull(value[ds][dv],dest[ds][dv]);
            }
            fresh=false;
        }
    }
};
}
struct Engine::Data {
    std::vector<detail::Tile> tiles;
    I shift;
    Data(const char* center,const char* chart){
        using namespace detail;
        Input input(center,chart);
        struct Bank {Waves waves;};
        auto bank=std::make_unique<Bank>();
        for(int cell=0;cell<angles;cell++) for(int cosine=0;cosine<=1;cosine++) for(int freq=0;freq<160;freq++)
            bank->waves[cell][cosine][freq].init(freq,cell,cosine);
        double start=-46;
        for(int node=0;node<=23;node++){
            double seam=node==0?-45:node==23?36:input.edges[node];
            double width=node==0||node==23?1:std::min(seam-input.edges[node-1],input.edges[node+1]-seam)/512;
            auto add=[&](double end,int pieces,double radius){
                double step=(end-start)/pieces;
                for(int idx=0;idx<pieces;idx++) tiles.emplace_back(bank->waves,input,node,start+idx*step,start+(idx+1)*step,seam,radius);
                start=end;
            };
            if(node) add(seam-width,16,0);
            add(seam+width,width==1?8:1,width);
        }
        shift=raw(0,0.5).t[0][0];
    }
    Box raw(I radial,I angle) const {
        if(!(-46<=radial.lo&&radial.lo<=radial.hi&&radial.hi<=37&&0<=angle.lo&&angle.lo<=angle.hi&&angle.hi<=1)) throw std::domain_error("cap box");
        Box result;
        bool fresh=true;
        auto tile=std::lower_bound(tiles.begin(),tiles.end(),radial.lo,[](const detail::Tile& item,double value){return item.high<value;});
        for(;tile!=tiles.end()&&tile->low<=radial.hi;++tile)
            tile->append(result,fresh,{std::max(radial.lo,tile->low),std::min(radial.hi,tile->high)},angle);
        result.x[0][0]=result.x[0][0]+detail::pi*angle/6;
        result.x[0][1]=result.x[0][1]+detail::pi/6;
        result.z[0][0]=result.z[0][0]+detail::pi*(1-angle)/2;
        result.z[0][1]=result.z[0][1]-detail::pi/2;
        return result;
    }
};
inline Engine::Engine(const char* center,const char* chart):data(std::make_shared<Data>(center,chart)){}
inline Box Engine::eval(I radial,I angle) const {
    Box result=data->raw(radial,angle);
    result.t[0][0]=result.t[0][0]-data->shift;
    return result;
}
}
