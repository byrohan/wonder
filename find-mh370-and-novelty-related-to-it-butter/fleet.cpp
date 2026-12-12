// Independent forward experiment. Grids hold displacements in cell units per step.
// Per-day random velocities are constant during the day. No filesystem or network I/O.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <limits>
constexpr int nx=288,ny=176,cells=nx*ny,days=508,tail=194;
constexpr double radians=0.017453292519943295;
inline double sq(double x){return x*x;}
inline bool inside(double x,double y){
    return x>=0. && y>=0. && x<nx-1 && y<ny-1;
}
template<int W> inline double interp(const float* field,int i,int j,double a,double b){
    const float* t=field+W*(nx*j+i);
    return (1-b)*((1-a)*t[0]+a*t[W])+b*((1-a)*t[nx*W]+a*t[(nx+1)*W]);
}
struct Stepper {
    const float *field;
    const double *scale;
    double u,v;
    bool at(double x,double y,double& dx,double& dy) const {
        if(!inside(x,y))return false;
        int i=int(x),j=int(y);
        double a=x-i,b=y-j;
        dx=interp<2>(field,i,j,a,b)+u*((1-b)*scale[2*j]+b*scale[2*j+2]);
        dy=interp<2>(field+1,i,j,a,b)+v*((1-b)*scale[2*j+1]+b*scale[2*j+3]);
        return std::isfinite(dx+dy);
    }
};
// Spherical distance used to select a generous output subset. Final distances
// are recomputed with WGS84 by the analysis program.
inline double distance_km(double x,double y) {
    double lon=40.125+0.25*x,lat=-49.875+0.25*y;
    if(std::abs(lon-55.65)>10||std::abs(lat+20.94)>10)return 2000.;
    double s=sq(std::sin((lat+20.94)*radians/2))+std::cos(lat*radians)*std::cos(-20.94*radians)*sq(std::sin((lon-55.65)*radians/2));
    return 12742.0176*std::asin(std::sqrt(s));
}
extern "C" void simulate(int n, int sub, uint64_t seed, double sigma,double tau,
                         const float* flow,const float* sst,const double* scale,
                         const double* launch,float* output,float* temperatures,
                         int keepall, float* checkpoints, int startday){
    const double rho=tau>0?std::exp(-1/tau):0.;
    const double mag=sigma*std::sqrt(1-rho*rho);
    std::normal_distribution<double> normal;
    for(int p=0;p<n;p++){
        // Per-path seed makes batching, failed draws and thread scheduling irrelevant.
        std::mt19937_64 rng(seed+p);
        normal.reset();
        double x=(launch[2*p]-40.125)*4,y=(launch[2*p+1]+49.875)*4;
        double u=sigma*normal(rng),v=sigma*normal(rng);
        double xs[tail],ys[tail];
        int failure=0,day=0,first200=999;
        double near=2000,daynear=0;
        for(day=startday;day<=days;day++){
            if(day>=days-tail+1){xs[day-days+tail-1]=x;ys[day-days+tail-1]=y;}
            if(keepall){
                const int k=2*(p*(days+1)+day);
                checkpoints[k]=float(40.125+.25*x);
                checkpoints[k+1]=float(-49.875+.25*y);
            }
            if(day==days)break;
            if(day>startday){u=rho*u+mag*normal(rng);v=rho*v+mag*normal(rng);}
            for(int h=0;h<sub;h++){
                Stepper s={flow+int64_t(day*sub+h)*cells*2,scale,u,v};
                double dx,dy;
                if(!s.at(x,y,dx,dy)){failure=inside(x,y)?2:1;break;}
                const double midx=x+.5*dx,midy=y+.5*dy;
                if(!s.at(midx,midy,dx,dy)){failure=inside(midx,midy)?2:1;break;}
                x+=dx;y+=dy;
                if(!inside(x,y)){failure=1;break;}
                double r=distance_km(x,y);
                if(r<200&&first200==999)first200=day+1;
                if(day>=478&&r<near){near=r;daynear=day+(h+1.)/sub;}
            }
            if(failure)break;
        }
        float* z=output+p*9;
        z[0]=float(failure);z[1]=float(day);
        z[2]=float(40.125+.25*x);z[3]=float(-49.875+.25*y);
        z[4]=float(first200);z[5]=float(near);z[6]=float(daynear);
        z[7]=z[8]=std::numeric_limits<float>::quiet_NaN();
        if(!failure && (keepall||near<405.)){
            if(startday<=354){z[7]=float(40.125+.25*xs[39]);z[8]=float(-49.875+.25*ys[39]);}
            for(int k=std::max(0,startday-315);k<tail;k++){
                double xx=xs[k],yy=ys[k];
                int i=int(xx),j=int(yy);
                temperatures[p*tail+k]=float(interp<1>(sst+k*cells,i,j,xx-i,yy-j));
            }
        }
    }
}
