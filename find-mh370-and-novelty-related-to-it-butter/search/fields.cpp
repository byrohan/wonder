// Geometric visibility of a common mock debris field. All coordinates in metres,
// x east, y south. Height positive up. Bilinear DEM. A maximum ray step of 5 m.
#include <algorithm>
#include <cstdint>
#include <cmath>
using std::min;using std::max;
struct Map {
    const float* data; int n; double idx, idy;
    double z(double x,double y) const {
        x*=idx;y*=idy;
        int i=std::floor(y),j=std::floor(x);
        const float *p=data+i*n+j;
        x-=j;y-=i;
        return ((1-y)*((1-x)*p[0]+x*p[1])+y*((1-x)*p[n]+x*p[n+1]));
    }
};
// Returns a mask of obstructed view variants. Clear = geometric line of sight.
// Minimum required rise to the sonar for a straight ray to clear every point.
static int los(Map bed,double x,double y,double h,double ux,double uy,double d,double step){
    double at=bed.z(x,y)+h;
    if(!std::isfinite(at))return -1;
    double px=x+d*ux,py=y+d*uy;
    double base=bed.z(px,py);
    if(!std::isfinite(base))return -1;
    double need=-1.e6;
    int m=std::ceil(std::abs(d)/step);
    for(int j=1;j<m;++j){
        double t=double(j)/m;
        double w=bed.z(x+t*d*ux,y+t*d*uy);
        if(!std::isfinite(w))return -1;
        need=max(need,(w-at)/t);
    }
    need+=at-base;
    // A local grade-limited upper envelope of nominal vehicle elevation.
    // Raising the vehicle anywhere nearby can only improve horizontal-range visibility.
    double elev=0.;
    for(int j=-20;j<=20;++j){
        double q=j*50.;
        double w=bed.z(px+uy*q,py-ux*q);
        if(!std::isfinite(w))return -1;
        elev=max(elev,w-base-std::abs(q)*.10);
    }
    double v=base+150.-at;
    return (need>150.)|((need>125.)<<1)|((need>200.)<<2)|((need>150.+elev)<<3)
          |(((need>150.) || d*d+v*v>1.e6)<<4)|((need>150. || std::abs(d)>900.)<<5)
          |((need>150.+elev || d*d+(v+elev)*(v+elev)>1.e6)<<6);
}
// F: per trial, angle, spacing, offset, second offset, additional rotation,
// followed by absolute coordinates relative to grid centre for each target x,y,h.
// output: blocked counts per trial for variants above + cross and double.
extern "C" void trials(const float *bed,int nc,double dx,double dy,const double *f,int n,
                       int k,double step,int8_t* out){
    Map z={bed,nc,1./dx,1./dy};
    for(int t=0;t<n;++t,f+=5+3*k,out+=10){
        std::fill(out,out+10,0);
        bool good=true;int first[64];
        for(int q=0;q<2 && good;++q){
            double angle=f[0]+q*f[4],ux=std::cos(angle),uy=std::sin(angle);
            for(int j=0;j<k && good;++j){
                const double *v=f+5+j*3;
                double x=v[0],y=v[1],h=v[2];
                double a=f[2+q]-x*ux-y*uy;
                a-=f[1]*std::floor(a/f[1]);
                int mask=127;
                for(double d : {a,a-f[1]}){
                    if(std::abs(d)>1000.)continue;
                    int b=los(z,x,y,h,ux,uy,d,step);
                    if(b<0){good=false;break;}
                    mask&=b;
                }
                if(!q){
                    first[j]=mask;
                    for(int b=0;b<7;++b)out[b]+=((mask>>b)&1);
                }else {out[7]+=(mask&1);out[8]+=first[j]&mask&1;}
            }
        }
        // Discard the entire trial if any required terrain data are missing.
        out[9]=good;
    }
}
