#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <cassert>
#include <fstream>
#include <iostream>
#include <vector>
using namespace std;
using Int=mpz_class;
constexpr int bits=240,degree=64,limit=159,rad=224,ang=384;
const Int scale=Int(1)<<bits;
Int up(const Int& num,const Int& den){assert(den>0);return (num+den-1)/den;}
Int power(Int base,int exponent){Int result;mpz_pow_ui(result.get_mpz_t(),base.get_mpz_t(),exponent);return result;}
struct Ball{
    Int mid,err;
    Ball(long num=0):mid(num*scale),err(0){}
    Ball(Int center,Int error):mid(center),err(error){}
    Int mag()const{return abs(mid)+err;}
    Ball operator-()const{return {-mid,err};}
    Ball operator+(const Ball& rhs)const{return {mid+rhs.mid,err+rhs.err};}
    Ball operator-(const Ball& rhs)const{return {mid-rhs.mid,err+rhs.err};}
    Ball operator*(const Ball& rhs)const{return {(mid*rhs.mid)>>bits,((mag()*rhs.err+err*abs(rhs.mid))>>bits)+2};}
    Ball operator*(long num)const{return {mid*num,err*labs(num)};}
    Ball operator/(long num)const{assert(num>0);return {mid/num,err/num+2};}
};
Ball atanInv(long den){
    Ball sum;
    for(int idx=64;idx>=0;--idx)sum=Ball(1)/(2*idx+1)-sum/(den*den);
    sum.err+=1;return sum/den;
}
const Ball omega=atanInv(5)*8-atanInv(239)*2;
pair<Ball,Ball> series(Ball arg,int sign){
    assert(arg.mag()<=scale*4);
    Ball square=arg*arg*sign,sinc=1,cosine=1;
    for(int idx=43;idx>0;--idx){
        sinc=Ball(1)+square*sinc/(2*idx*(2*idx+1));
        cosine=Ball(1)+square*cosine/(2*idx*(2*idx-1));
    }
    sinc.err+=1;cosine.err+=1;return {sinc,cosine};
}
using Row=vector<Ball>;
using Table=vector<Row>;
Row sineTable(int size){
    Row values(4*size);
    for(int idx=0;idx<=size;++idx){
        Ball arg=omega*idx/size;
        Ball value=arg*series(arg,-1).first;
        values[idx]=values[2*size-idx]=value;
        values[(4*size-idx)%(4*size)]=values[2*size+idx]=-value;
    }
    return values;
}
struct Term{int order,freq;Int coeff;};
vector<Term> panels[24];
int edges[]={-384,-288,-192,-96,-48,-24,-12,-6,-3,0,3,6,9,12,16,24,36,56,88,136,184,232,272,304};
const Int unit=power(10,51);
void readData(const char* path){
    ifstream input(path);int count,deg,size;
    input>>count>>deg>>size;assert(input&&count==80&&deg==degree&&size==24);
    for(int edge:edges){double value;input>>value;assert(input&&value*8==edge);}
    int panel;Term term;
    while(input>>panel){input>>term.order>>term.freq>>term.coeff;
        assert(input&&panel>=0&&panel<24&&term.order>=0&&term.order<=(panel?degree:0)&&term.freq>0&&term.freq<=limit);
        panels[panel].push_back(term);
    }
    assert(input.eof());
}
struct Waves{
    Row sn,cs,divided;
    Waves(int node):sn(limit+1),cs(limit+1),divided(limit+1){
        static const Row waves=sineTable(ang);
        for(int freq=1;freq<=limit;++freq){
            sn[freq]=waves[node*freq%(4*ang)];cs[freq]=waves[(node*freq+ang)%(4*ang)];
            if(freq==1)divided[freq]=1;
            else divided[freq]=(freq%2?cs:sn)[freq-1]*2-divided[freq-2];
        }
    }
};
struct Jet{
    Ball shift,height,tx,ty,vx,vy,bx,by,mx,my,ax,ay,quot,wall;
    Ball numerator(Ball sine,Ball cosine,Ball& gap,Ball& speed)const{
        auto [sinc,cosu]=series(shift*3,-1);
        Ball sinx=sine*cosu+cosine*shift*3*sinc;
        gap=cosu-sine*quot*3*sinc;
        auto [sinhc,ch]=series(height,1);
        Ball ch2=ch*ch,cross=tx*vy-ty*vx,curve=tx*by-ty*bx;
        speed=tx*tx+ty*ty;
        Ball jac=speed*ch2+cross*cross;
        Ball bend=(ch2+vx*vx+vy*vy)*curve+speed*(tx*ay-ty*ax)-(tx*vx+ty*vy)*(tx*my-ty*mx)*2;
        return gap*(ch2*bend+height*sinhc*ch*tx*(jac*4-cross*cross)+cross*jac*5)-ch2*jac*wall*sinx*3;
    }
};
using Basis=array<Row,3>;
Basis radialBasis(int node,int width){
    static const Row waves=sineTable(rad);
    Basis basis;for(auto& row:basis)row.resize(degree+1);
    for(int order=0;order<=degree;++order){
        basis[0][order]=waves[(rad+2*node*order)%(4*rad)];
        if(order==0)continue;
        for(int deriv=1;deriv<=2;++deriv){
            Ball sum;
            for(int prev=order-1;prev>=0;prev-=2)sum=sum+basis[deriv-1][prev]*(prev?2:1);
            basis[deriv][order]=sum*(16*order)/width;
        }
    }
    return basis;
}
using Amps=array<Row,6>;
Amps project(int panel,const Basis& basis){
    Amps coeff;
    for(auto& row:coeff)row.resize(limit+1);
    for(auto& term:panels[panel])for(int deriv=0;deriv<3;++deriv){
        auto& dest=coeff[deriv][term.freq];auto& base=basis[deriv][term.order];
        mpz_addmul(dest.mid.get_mpz_t(),base.mid.get_mpz_t(),term.coeff.get_mpz_t());
        dest.err+=base.err*abs(term.coeff);
    }
    for(int freq=1;freq<=limit;++freq){
        for(int deriv=0;deriv<3;++deriv){auto& val=coeff[deriv][freq];val={val.mid/unit,val.err/unit+2};}
        coeff[3][freq]=coeff[0][freq]*omega*freq;
        coeff[4][freq]=coeff[1][freq]*omega*freq;
        coeff[5][freq]=-coeff[3][freq]*omega*freq;
    }
    return coeff;
}
Int dot(const Row& coeff,const Row& wave,int start){
    Int sum;
    for(int freq=start;freq<=limit;freq+=2)mpz_addmul(sum.get_mpz_t(),coeff[freq].mid.get_mpz_t(),wave[freq].mid.get_mpz_t());
    return sum>>bits;
}
Jet evaluate(const Amps& coeff,const Waves& wave,const Int& error){
    Jet result;
    Ball* fields[]={&result.shift,&result.vx,&result.ax,&result.tx,&result.mx,&result.bx,&result.height,&result.vy,&result.ay,&result.ty,&result.my,&result.by};
    for(int idx=0;idx<12;++idx){int slot=idx%6;
        *fields[idx]={dot(coeff[slot],slot==3||slot==4?wave.cs:wave.sn,idx<6?2:1),error};
    }
    result.tx=result.tx+omega/3;
    result.quot={dot(coeff[0],wave.divided,2),error};
    result.wall={dot(coeff[3],wave.divided,1),error};
    return result;
}
Int rowError(const Amps& coeff,const Int& waveError){
    Int worst=0;
    for(auto& row:coeff){Int mag=0,err=0;
        for(auto& value:row){mag+=value.mag();err+=value.err;}
        Int bound=((mag*waveError)>>bits)+err*limit+2;
        worst=max(worst,bound);
    }
    return worst;
}
int main(int argc,char** argv){
    assert(argc==4);readData(argv[1]);
    vector<Waves> grid;Int waveError=0;
    for(int node=0;node<=ang;++node){grid.emplace_back(node);auto& wave=grid.back();
        for(auto row:{&wave.sn,&wave.cs,&wave.divided})for(auto& val:*row)waveError=max(waveError,val.err);
    }
    for(int panel=stoi(argv[2]);panel<=stoi(argv[3]);++panel){
        int width=panel?edges[panel]-edges[panel-1]:16;
        Int peak=0,minGap=10*scale,minSpeed=10*scale;
        #pragma omp parallel for schedule(dynamic) num_threads(4)
        for(int node=0;node<=(panel?rad:0);++node){
            Amps coeff=project(panel,radialBasis(node,width));Int error=rowError(coeff,waveError);
            Int local=0,gapLow=10*scale,speedLow=10*scale;
            for(auto& wave:grid){
                Jet jet=evaluate(coeff,wave,error);Ball gap,speed;
                Ball num=jet.numerator(wave.sn[1],wave.cs[1],gap,speed);
                local=max(local,num.mag());gapLow=min(gapLow,Int(gap.mid-gap.err));speedLow=min(speedLow,Int(speed.mid-speed.err));
            }
            #pragma omp critical
            {peak=max(peak,local);minGap=min(minGap,gapLow);minSpeed=min(minSpeed,speedLow);}
        }
        cout<<panel<<' '<<up(peak*power(10,55),scale)<<' '<<minGap*1000000/scale<<' '<<minSpeed*1000000/scale<<endl;
    }
}
