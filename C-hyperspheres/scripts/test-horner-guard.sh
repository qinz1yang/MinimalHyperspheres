set -eu
/usr/bin/g++ -std=c++17 -O3 -DNDEBUG -ffp-contract=off -fno-fast-math -Iscripts -x c++ - -lgmpxx -lgmp -o "${TMPDIR:?}/test-guard" <<'CPP'
#include "jets.hpp"
#include <iostream>
#include <limits>

bool accepted(cap::I first, cap::I last){
    cap::detail::Polynomial polynomial;
    constexpr int degree=cap::detail::degree;
    cap::I tensor[degree+1][degree+1]{},tail[5][5]{};
    tensor[0][0]=first;
    tensor[degree][0]=last;
    try{
        polynomial.prepare(tensor,tail);
    }catch(const std::overflow_error&){
        return false;
    }
    return true;
}

int main(){
    const double infinity=std::numeric_limits<double>::infinity();
    const double nan=std::numeric_limits<double>::quiet_NaN();
    if(!accepted(0,0) || !accepted(500000,-499999))return 1;
    if(accepted(1000000,0) || accepted(0,-1000001))return 2;
    if(accepted(500000,-500000) || accepted({0,600000},400001))return 3;
    if(accepted(infinity,0) || accepted(-infinity,0) || accepted(nan,0))return 4;
    std::cout<<"PASS: Horner coefficient guard rejects excessive and nonfinite sums under NDEBUG\n";
}
CPP
"$TMPDIR/test-guard"
