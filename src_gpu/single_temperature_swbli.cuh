#pragma once

namespace astr { namespace single_temperature {
struct SwbliEnds { int lower[3],upper[3]; };

inline SwbliEnds swbli_ends(const int ends[4])
{
    return {{ends[0],ends[2],0},{ends[1],ends[3],0}};
}

__device__ inline bool prescribed_node(const int x[3],const int size[3],SwbliEnds ends)
{
    for(int a=0;a<2;++a)
        if((ends.lower[a]&&x[a]==0)||(ends.upper[a]&&x[a]==size[a]-1))return true;
    return false;
}

struct SwbliStencil {
    int offsets[6],count;
    double weights[6];
};

__device__ inline SwbliStencil swbli_gradient_stencil(int i,int last,bool lower,bool upper)
{
    const int left=lower?i:3,right=upper?last-i:3;
    if(left==0)return {{0,1,2},3,{-1.5,2.,-.5}};
    if(right==0)return {{0,-1,-2},3,{1.5,-2.,.5}};
    if(left==1||right==1)return {{-1,1},2,{-.5,.5}};
    if(left==2||right==2)return {{-2,-1,1,2},4,{1./12.,-2./3.,2./3.,-1./12.}};
    return {{-3,-2,-1,1,2,3},6,{-1./60.,.15,-.75,.75,-.15,1./60.}};
}
}}
