// Local Lagrangian integration. Arrays with time, latitude, longitude, u/v.
// Fixed midpoint scheme. Input geodetic degrees, velocity m/s and time days.
#include <cmath>
#include <cstdint>
#include <algorithm>
struct Axis {
    double origin,scale;
    int n;
    double index(double t)const{return (t-origin)*scale;}
};
struct Flow {
    const float* data;
    Axis x,y,t;
    static Axis axis(const double* a){return {a[0],a[1],int(a[2])};}
    Flow(const float *v,const double *dims):data(v),x(axis(dims)),y(axis(dims+3)),t(axis(dims+6)){}
    bool get(double lon,double lat,double day,double *dst)const {
        double u=x.index(lon),v=y.index(lat),w=t.index(day);
        if(!(u>=0 && u<x.n-1 && v>=0 && v<y.n-1 && w>=0 && w<t.n-1))return false;
        int i=int(u),j=int(v),k=int(w);
        u-=i;v-=j;w-=k;
        int s=x.n*2;
        const float* z=data+((k*y.n+j)*x.n+i)*2;
        for(int b=0;b<2;++b){
            auto read=[&](const float *p){
                return (1-v)*((1-u)*p[0]+u*p[2])+v*((1-u)*p[s]+u*p[s+2]);};
            dst[b]=(1-w)*read(z+b)+w*read(z+b+s*y.n);
        }
        return std::isfinite(dst[0]+dst[1]);
    }
};
constexpr double rad=0.017453292519943295,ed=0.0066943799901413165,R=6378137.0;
extern "C" void march(const float* data,const float* air,const double* dims,const double* in,int n,
                      double t0,double t1,int steps,double fa,double fb,double* dst){
    Flow current(data,dims),wind(air,dims+9);
    const double dt=(t1-t0)/steps;
    auto velocity=[&](double x,double y,double t,double* r){
        double a[2],b[2];
        if(!current.get(x,y,t,a)||!wind.get(x,y,t,b))return false;
        const double u=a[0]+fa*b[0]-fb*b[1],v=a[1]+fa*b[1]+fb*b[0];
        double sn=std::sin(rad*y),c=1.-ed*sn*sn;
        double ds=(dt*86400./(rad*R))*std::sqrt(c);
        r[0]=u*ds/std::cos(rad*y);r[1]=v*ds*c/(1.-ed);
        return true;
    };
    for(int j=0;j<n;++j){
        double x=in[j*2],y=in[j*2+1],a[2],b[2];
        for(int h=0;h<steps;++h){
            double t=t0+(h+.5)*dt;
            if(!velocity(x,y,t,a)||!velocity(x+a[0]*.5,y+a[1]*.5,t,b)){
                x=NAN;y=NAN;break;
            }
            x+=b[0];y+=b[1];
        }
        dst[j*2]=x;dst[j*2+1]=y;
    }
}
