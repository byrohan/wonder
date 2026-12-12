#include <algorithm>
#include <cmath>
#include <cstdint>
// Stride is in uint16_t samples. Input includes a four-pixel halo on each side.
static inline int clamp_signal(int a) {return std::max(a,0);}
static inline int axis(const uint16_t* p,int d){
    if(!p[-d] || !p[d] || p[-d]>255 || p[d]>255)return 0;
    int a=int(*p)-p[-d],b=int(*p)-p[d];
    if((a>=0)!=(b>=0))return 0;
    return std::abs(a)<std::abs(b)?a:b;
}
static inline int corner(const uint16_t* p,int d,int w){
    int a=axis(p,d),b=axis(p,d*w);
    return (a>=0)==(b>=0)?std::min(std::abs(a),std::abs(b)):0;
}
extern "C" void extract(const uint16_t* x,int w,int nr,int nc,uint8_t* out){
    for(int r=0;r<nr;++r)for(int c=0;c<nc;++c){
        auto origin=x+(r*20+4)*w+20*c+4;
        uint8_t* dest=out+(r*nc+c)*4;
        dest[0]=dest[1]=dest[2]=dest[3]=0;
        if(origin[0]==0||origin[0]>255)continue;
        int grad=0;bool valid=true;int strongest[16]={};
        for(int i=0;i<20 && valid;i++){
            auto p=origin+i*w;
            for(int j=0;j<20;j++){
                if(p[j]==0||p[j]>255){valid=false;break;}
                if(j)grad+=std::abs(int(p[j])-p[j-1]);
                if(i)grad+=std::abs(int(p[j])-p[j-w]);
                int high=std::max(corner(p+j,2,w),corner(p+j,4,w));
                int& ref=strongest[(i/5)*4+j/5];ref=std::max(ref,high);
            }
        }
        if(!valid)continue;
        std::sort(strongest,strongest+16);
        dest[0]=1;dest[1]=strongest[12];dest[2]=strongest[15];
        dest[3]=std::min(255,(grad+190)/380);
    }
}
