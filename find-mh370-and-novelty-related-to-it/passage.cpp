// Small C++17 kernel used by passage.py. All arrays have C order. Compile
// without fast-math. Coordinates are degrees east and north, time is days.
#include <algorithm>
#include <cmath>
#include <cstdint>

struct Vec { double x,y; };
inline Vec operator+(Vec a,Vec b) {return {a.x+b.x,a.y+b.y};}
inline Vec operator-(Vec a,Vec b) {return {a.x-b.x,a.y-b.y};}
inline Vec operator*(Vec a,double t){return {a.x*t,a.y*t};}
inline Vec operator*(Vec a,Vec b){return {a.x*b.x,a.y*b.y};}
inline Vec lerp(Vec a,Vec b,double f){return a+(b-a)*f;}
constexpr double rad=0.01745329251994329577, pi=3.14159265358979323846;
constexpr double e2=0.0066943799901413165;
constexpr int nx=304,ny=208,wx=62,wy=34;
constexpr int nt=22; // metrics in each row, see METRICS in passage.py
inline Vec factor(double y){
    double r=y*rad, s=std::sin(r), d=1-e2*s*s, a=std::sqrt(d)/(6378137.*rad);
    return {a/std::cos(r),a*d/(1.-e2)};
}

// Counter-based pairs of standard Gaussians. Key by particle and time to
// preserve common draws even when different cases reach the mask at different times.
inline uint64_t mix(uint64_t z) {
    z=(z^(z>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    z=(z^(z>>27))*UINT64_C(0x94d049bb133111eb);
    return z^(z>>31);
}
inline Vec gauss(uint64_t id,uint64_t t,uint64_t seed) {
    uint64_t k=(id<<32)+(t<<1)+seed*UINT64_C(0x9e3779b97f4a7c15);
    double a=((mix(k)>>12)+.5)*0x1.0p-52,b=((mix(k+1)>>12)+.5)*0x1.0p-52;
    double u=std::sqrt(-2.*std::log(a)),v=2*pi*b;
    return {u*std::cos(v),u*std::sin(v)};
}

template <class T,int W>
inline Vec bilinear(const T *ptr,double x,double y,bool &ok){
    int i=int(x),j=int(y);
    ptr+=2*(j*W+i);
    double dx=x-i,dy=y-j;
    auto cell=[&](int d)->Vec{
        if (sizeof(T)==2 && (ptr[d]==32767 || ptr[d+1]==32767)) ok=false;
        return {double(ptr[d]),double(ptr[d+1])};
    };
    return lerp(lerp(cell(0),cell(2),dx),lerp(cell(2*W),cell(2*W+2),dx),dy);
}

struct Fields{
    const int16_t *current;
    const float *wind;
    const double *lat;
    double frac, extra,cs,sn,offset,along,left;
    int days;
    int velocity(Vec p,double t,Vec &v) const {
        double x=(p.x-40.125)*4, y=(p.y+53.875)*4;
        if (!(x>=0 && x<nx-1 && y>=0 && y<ny-1)) return 1;
        double f=t-offset;
        if (!(f>=0 && f<days-1 && t>=0 && 4*t<4*days-1)) return 3;
        int k=int(f);
        const auto *base=current+2*nx*ny*k;
        bool ok=true;
        Vec a=bilinear<int16_t,nx>(base,x,y,ok);
        Vec b=bilinear<int16_t,nx>(base+2*nx*ny,x,y,ok);
        if(!ok) return 2;
        v=lerp(a,b,f-k)*.001;
        if(frac==0 && extra==0 && along==0 && left==0) return 0;
        int j=std::upper_bound(lat,lat+wy,p.y)-lat-1;
        double sx=(p.x-15)/1.875;
        if (!(j>=0 && j<wy-1 && sx>=0 && sx<wx-1)) return 3;
        double sy=j+(p.y-lat[j])/(lat[j+1]-lat[j]);
        int m=int(4*t);
        const auto *q=wind+2*wx*wy*m;
        Vec w=lerp(bilinear<float,wx>(q,sx,sy,ok),bilinear<float,wx>(q+2*wx*wy,sx,sy,ok),4*t-m);
        if(along!=0 || left!=0)
            v=v+Vec{along*w.x-left*w.y,left*w.x+along*w.y};
        double speed=std::sqrt(w.x*w.x+w.y*w.y);
        if(speed>1.e-6){
            double r=frac+extra/speed;
            v=v+Vec{cs*w.x-sn*w.y,sn*w.x+cs*w.y}*r;
        }
        return 0;
    }
};

// Haversine monotone statistic. Only used near targets. This does not
// represent coastline geometry, landing, detection or discovery.
inline double hav(Vec p,double lat,double lon=55.53){
    double a=std::sin(.5*(p.y-lat)*rad),b=std::sin(.5*(p.x-lon)*rad);
    return a*a+b*b*std::cos(lat*rad)*std::cos(p.y*rad);
}
inline double threshold(double km){
    double a=std::sin(km/(2.*6371.0088));
    return a*a;
}
inline void update(double* out,int i,double t){
    if(out[i]<0) out[i]=t;
    out[i+1]=t;
}

extern "C" int advect(const int16_t *current,const float *wind,const double *lat,
    int days,const double *starts,double *out,int n,int nsteps,double begin,double duration,
    double fraction,double extra,double angle,double rms,uint64_t seed,double offset,
    int monitor,int subnoise,double along,double left) {
    if(n<=0 || days<=0 || nsteps<=0 || subnoise<1 || subnoise>16 || duration<=0) return -1;
    Fields fields{current,wind,lat,fraction,extra,std::cos(angle*rad),std::sin(angle*rad),offset,along,left,days};
    double dt=duration/nsteps, seconds=dt*86400.,sigma=rms*1000*std::sqrt(dt/(2*subnoise));
    double limits[]={threshold(50),threshold(100),threshold(200),threshold(300)};
    for(int i=0;i<n;i++){
        double* z=out+i*nt;
        std::fill(z,z+nt,-1.);
        Vec p{starts[2*i],starts[2*i+1]};
        int status=0,k=0;
        for(;k<nsteps;k++){
            double t=begin+dt*k;
            Vec v{};
            if((status=fields.velocity(p,t,v))) break;
            Vec mid=p+(v*(seconds*.5))*factor(p.y);
            if((status=fields.velocity(mid,t+.5*dt,v))) break;
            Vec meters=v*seconds;
            if(sigma>0){
                for(int j=0;j<subnoise;j++)
                    meters=meters+gauss(i,subnoise*k+j,seed)*sigma;
            }
            p=p+meters*factor(mid.y);
            if(!monitor) continue;
            double elapsed=dt*(k+1);
            if(p.x<=60 && z[4]<0){z[4]=elapsed;z[5]=p.y;}
            if(std::abs(p.x-55.53)<4.){
                if(std::abs(p.y+21.12)<3.) {
                    double h=hav(p,-21.12);
                    for(int l=0;l<4;l++) if(h<=limits[l]) update(z,6+2*l,elapsed);
                }
                const double south[]={11.12,16.12,26.12,31.12};
                for(int l=0;l<4;l++) if(std::abs(p.y+south[l])<2. && hav(p,-south[l])<=limits[2])
                    update(z,14+2*l,elapsed);
            }
        }
        z[0]=p.x;z[1]=p.y;z[2]=dt*k;z[3]=status;
        if(status==3) return -2;
    }
    return 0;
}
