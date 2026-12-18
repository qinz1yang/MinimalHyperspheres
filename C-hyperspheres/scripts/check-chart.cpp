#include <gmpxx.h>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <map>
#include <vector>
#include <algorithm>
#ifdef NDEBUG
#error Assertions are required
#endif
using namespace std;
using Rat=mpq_class;
using Int=mpz_class;
Int ten(int degree){Int value;mpz_ui_pow_ui(value.get_mpz_t(),10,degree);return value;}
Rat power(Rat base,int degree){Rat value=1;while(degree--)value*=base;return value;}
Rat decimal(string text){
    int exponent=0;
    auto pos=text.find('e');
    if(pos!=string::npos){exponent=stoi(text.substr(pos+1));text.resize(pos);}
    pos=text.find('.');
    if(pos!=string::npos){exponent-=int(text.size()-pos-1);text.erase(pos,1);}
    Rat value=Int(text,10);
    if(exponent>=0)value*=ten(exponent);else value/=ten(-exponent);
    return value;
}
Rat read(istream& input){string text;input>>text;assert(input);return decimal(text);}
const Rat piLow=decimal("3.14159265358979323846264338327950288419716939937510");
const Int unit=ten(50),cut=ten(24);
Int up(Rat value){assert(value>=0);return (value.get_num()*unit+value.get_den()-1)/value.get_den();}
using Jet=array<Int,3>;
Jet operator+(Jet left,const Jet& right){for(int order=0;order<3;order++)left[order]+=right[order];return left;}
Jet operator*(const Jet& left,const Jet& right){
    Jet result{};
    for(int order=0;order<3;order++){
        for(int part=0;part<=order;part++)result[order]+=left[part]*right[order-part];
        result[order]=(result[order]+unit-1)/unit;
    }
    return result;
}
using Index=pair<int,int>;
using Raw=map<Index,Rat>;
struct Panel{Rat mid,scale;array<Raw,4> field;};
array<Panel,25> panels;
array<Rat,24> edges;
void load(){
    ifstream center("center.txt"),chart("chart.txt");
    int panel,mode,degree;
    center>>panel>>mode>>degree;assert(panel==80&&mode==64&&degree==24);
    chart>>panel>>mode>>degree;assert(panel==23&&mode==68&&degree==64);
    for(auto& edge:edges){edge=read(center);Rat check=read(chart);assert(edge==check);}
    for(panel=1;panel<=23;panel++){
        panels[panel].mid=(edges[panel]+edges[panel-1])/2;
        panels[panel].scale=2/(edges[panel]-edges[panel-1]);
    }
    panels[0].mid=edges.front();panels[24].mid=edges.back();panels[0].scale=panels[24].scale=1;
    panels[0].field[2][{0,0}]=read(chart);panels[0].field[2][{1,0}]=3;
    panels[24].field[2][{0,0}]=read(chart);panels[24].field[2][{1,0}]=read(chart);
    for(mode=1;mode<=68;mode++)panels[24].field[3][{0,2*mode}]=read(chart);
    while(chart>>panel>>mode>>degree){
        panels.at(panel+1).field[2][{degree,2*mode}]+=read(chart);
        panels.at(panel+1).field[3][{degree,2*mode}]+=read(chart);
    }
    while(center>>panel>>degree>>mode)panels.at(panel?panel:24).field[mode%2][{degree,mode}]+=read(center)/ten(51);
    assert(center.eof()&&chart.eof());
}
using Errors=array<array<Int,4>,4>;
Errors seam(int node){
    Rat middle=node==0?-45:node==23?36:edges[node];
    Rat half=1;
    if(node>0&&node<23)half=min(edges[node]-edges[node-1],edges[node+1]-edges[node])/512;
    array<Raw,4> delta;
    for(int side:{node,node+1}){
        const auto& panel=panels[side];
        Rat start=(middle-panel.mid)*panel.scale,step=half*panel.scale;
        array<array<Rat,65>,65> basis{};
        basis[0][0]=1;basis[1][0]=start;basis[1][1]=step;
        for(int row=2;row<=64;row++)for(int col=0;col<=row;col++){
            basis[row][col]=2*start*basis[row-1][col]-basis[row-2][col];
            if(col)basis[row][col]+=2*step*basis[row-1][col-1];
        }
        for(int field=0;field<4;field++)for(auto& [idx,coeff]:panel.field[field]){
            auto [degree,mode]=idx;
            assert(degree>=0&&degree<=64);
            for(int col=0;col<=degree;col++)delta[field][{col,mode}]+=(side==node?-1:1)*coeff*basis[degree][col];
        }
    }
    Errors result{};
    for(int field=0;field<4;field++){
        array<int,4> weight=field<2?array<int,4>{1,16,1000,100000}:array<int,4>{1,2,6,30};
        for(auto& [idx,coeff]:delta[field]){
            auto [degree,mode]=idx;
            Rat rate=degree/half+2*mode;
            for(int order=0;order<=3;order++)for(int part=0;part<=order;part++){
                int choose=(part==0||part==order)?1:order;
                result[field][order]+=up(abs(coeff)*choose*weight[part]*power(1/half,part)*power(rate,order-part));
            }
        }
    }
    return result;
}
const int limit=512;
array<Int,limit> growth;
void countTerm(Jet& bounds,int degree,int mode,const Int& size){
    assert(degree>=0&&degree<limit&&mode>=0&&mode<limit);
    Int value=(size*growth[degree]+unit-1)/unit;
    int rate=max(6*degree*degree,2*mode);
    bounds[0]+=value;bounds[1]+=value*rate;bounds[2]+=(value*rate*rate+1)/2;
}
struct Series{
    bool odd=false;
    map<Index,Int> terms;
    Jet norm{},error{};
    void add(int degree,int mode,Int coeff,Int uncertainty){
        if(odd&&mode==0)return;
        if(abs(coeff)<cut){uncertainty+=abs(coeff);coeff=0;}
        if(uncertainty!=0)countTerm(error,degree,mode,uncertainty);
        if(coeff!=0){terms[{degree,mode}]=coeff;countTerm(norm,degree,mode,abs(coeff));}
    }
    Jet total()const{return norm+error;}
    Int lower()const{assert(!odd);return 2*terms.at({0,0})-total()[0];}
};
Series constant(){Series result;result.add(0,0,unit,0);return result;}
Series combine(const Series& left,const Series& right,int sign){
    assert(left.odd==right.odd);
    Series result;result.odd=left.odd;result.error=left.error+right.error;
    auto sums=left.terms;
    for(auto& [idx,value]:right.terms)sums[idx]+=sign*value;
    for(auto& [idx,value]:sums)result.add(idx.first,idx.second,value,0);
    return result;
}
Series operator+(const Series& left,const Series& right){return combine(left,right,1);}
Series operator-(const Series& left,const Series& right){return combine(left,right,-1);}
Series mul(const Series& left,const Series& right,int factor=1,int divisor=1){
    if(!left.odd&&right.odd)return mul(right,left,factor,divisor);
    Series result;result.odd=left.odd!=right.odd;
    result.error=left.norm*right.error+left.error*right.total();
    for(auto& value:result.error)value=(value*factor+divisor-1)/divisor;
    int rows=1,cols=1;
    for(auto series:{&left,&right}){
        int radial=0,angle=0;
        for(auto& [idx,value]:series->terms){radial=max(radial,idx.first);angle=max(angle,idx.second);}
        rows+=radial;cols+=angle;
    }
    assert(rows<=limit&&cols<=limit);
    vector<Int> sums(rows*cols);
    Int product;
    for(auto& [first,aa]:left.terms)for(auto& [second,bb]:right.terms){
        product=aa*bb;
        int plus=first.second+second.second,minus=first.second-second.second;
        for(int radial:{first.first+second.first,abs(first.first-second.first)}){
            auto row=sums.data()+radial*cols;
            if(right.odd)row[plus]-=product;else row[plus]+=product;
            if(result.odd&&minus<0)row[-minus]-=product;else row[abs(minus)]+=product;
        }
    }
    Int denom=4*unit*divisor;
    for(int pos=0;pos<rows*cols;pos++)if(sums[pos]!=0)result.add(pos/cols,pos%cols,sums[pos]*factor/denom,1);
    return result;
}
Series operator*(const Series& left,const Series& right){return mul(left,right);}
Series input(int panel,int field,int derivative,const Errors& errors){
    Series result;result.odd=(field!=2)^(derivative==2);
    Raw data;
    for(auto& [idx,value]:panels[panel].field[field]){
        auto [degree,mode]=idx;
        if(derivative==1){
            for(int row=degree-1;row>=0;row-=2)data[{row,mode}]+=value*degree*(row?2:1)*panels[panel].scale;
        }else if(derivative==2)data[idx]+=value*mode*(field==2?-1:1)/2;
        else data[idx]+=value;
    }
    if(derivative==2&&(field==0||field==3))data[{0,0}]+=Rat(1,field==0?6:2);
    for(auto& [idx,value]:data){
        Rat scaled=value*unit;
        if(derivative==2)scaled*=piLow;
        result.add(idx.first,idx.second,scaled.get_num()/scaled.get_den(),1+up(abs(value)/unit));
    }
    for(int order=0;order<3;order++)result.error[order]+=errors[field][order+(derivative!=0)];
    return result;
}
Series coshSquare(const Series& height){
    auto bounds=height.total();
    assert(bounds[0]<=2*unit&&bounds[1]<=100*unit&&bounds[2]<=10000*unit);
    Series square=height*height,result=constant();
    for(int index=26;index>=1;index--)result=constant()+mul(square,result,index==1?2:4,2*index*(2*index-1));
    for(auto& value:result.error)value+=ten(20);
    return result;
}
Rat atanSum(int denom,int count){
    Rat sum=0,term(1,denom);
    for(int index=0;index<count;index++){
        sum+=term/(2*index+1);
        term/=(-denom*denom);
    }
    return sum;
}
void check(int panel,const Errors& errors){
    auto xs=input(panel,0,1,errors),xv=input(panel,0,2,errors),ys=input(panel,1,1,errors),yv=input(panel,1,2,errors);
    auto ts=input(panel,2,1,errors),tv=input(panel,2,2,errors),ws=input(panel,3,1,errors),wv=input(panel,3,2,errors);
    auto height=input(panel,1,0,errors);
    auto metric=coshSquare(height)+xs*xs+ys*ys,cross=xs*xv+ys*yv,speed=xv*xv+yv*yv;
    auto along=ts*ts+ws*ws,mixed=ts*tv+ws*wv,angular=tv*tv+wv*wv,jac=ts*wv-tv*ws;
    auto first=metric*angular-speed*along,second=cross*angular-speed*mixed;
    auto defect=first.total()+second.total();
    assert(ts.lower()>unit&&5*wv.lower()>4*unit&&5*jac.lower()>4*unit);
    assert(4*speed.lower()>unit&&5*angular.lower()>unit);
    Jet caps={2*ten(29),5*ten(32),3*ten(36)};
    Jet sizes={11*unit/2,14*unit,70*unit};
    for(int order=0;order<3;order++){
        Int largest=0;
        for(auto item:{&ts,&tv,&ws,&wv,&speed,&angular,&jac})largest=max(largest,item->total()[order]);
        assert(largest<=sizes[order]&&defect[order]<=caps[order]);
    }
    cout<<"PASS "<<panel<<endl;
}
int main(){
    assert(piLow<16*atanSum(5,40)-4*atanSum(239,41));
    assert(16*atanSum(5,41)-4*atanSum(239,40)<piLow+Rat(1)/unit);
    load();
    assert(edges[0]==-48&&edges[1]==-36&&edges[22]==34&&edges[23]==38);
    for(int panel=1;panel<=23;panel++)assert(edges[panel]-edges[panel-1]>=Rat(3,8));
    Rat slope=panels[24].field[2].at({1,0});
    assert(250<=197*slope&&slope<=3);
    for(int degree=0;degree<limit;degree++)growth[degree]=up(power(Rat(11,10),degree));
    for(int panel=0;panel<=24;panel++){
        Errors errors{};
        if(panel>0&&panel<=23)errors=seam(panel);
        if(panel==1){auto left=seam(0);for(int field=0;field<4;field++)for(int order=0;order<=3;order++)errors[field][order]+=left[field][order];}
        check(panel,errors);
    }
    cout<<"PASS all panels, tails and seams"<<endl;
}
