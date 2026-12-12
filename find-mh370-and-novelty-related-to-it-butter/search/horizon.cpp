// Straight-ray terrain screen on a gridded DEM, horizontally stratified flat sound paths.
// Designed for sensitivity studies, not sonar-response or probability calculations.
#include <cmath>
#include <algorithm>
#include <cstdint>
using std::min;using std::max;
static double sample(const float* grid, int nc,double y,double x){
    int i=std::floor(y),j=std::floor(x);
    double fy=y-i,fx=x-j;
    const float* p=grid+i*nc+j;
    return ((1-fy)*((1-fx)*p[0]+fx*p[1])+fy*((1-fx)*p[nc]+fx*p[nc+1]));
}
// Target height above target seafloor. Return the minimum tow altitude required
// at each sample distance for this target to be visible past all prior samples.
struct Look {double z,req,req10,req0;};
static bool trace(const float* target,int nc,double dy,double dx,Look* result,int subdivisions){
    double h=-1e9,h10=-1e9,h0=-1e9;
    double z0=*target;
    int p=0;
    for(int num=1;num<=99*subdivisions;num++){
        double d=num*10./subdivisions;
        double z=sample(target,nc,d*dy,d*dx)-z0;
        if(!std::isfinite(z))return false;
        if(num%subdivisions==0 && (num/subdivisions)%2==1){
            result[p++]={z,1.+d*h-z,10.+d*h10-z,d*h0-z};
        }
        h=max(h,(z-1.)/d);h10=max(h10,(z-10.)/d);h0=max(h0,z/d);
    }
    return true;
}
// How many line-grid phases give no direct path? For spacing 1700 there
// are 85 phases. At most two adjacent passes in 1 km range. Neither
// beam orientation nor sensor response is inferred.
extern "C" void sweep(const float* height,int nr,int nc,const double* rows,const int32_t* points,int n,
                      double angle_change,int res,uint8_t* output){
    for(int idx=0;idx<n;idx++){
        int i=points[2*idx],j=points[2*idx+1];
        uint8_t* a=output+idx*11;
        std::fill(a,a+11,255);
        if(i<13||j<13||i+13>=nr||j+13>=nc)continue;
        const float* p=height+i*nc+j;
        if(!std::isfinite(*p))continue;
        const double* g=rows+i*6;
        double phi=g[3]+angle_change;
        double dx=std::cos(phi)/g[1],dy=std::sin(phi)/g[2];
        Look left[50],right[50];
        if(!trace(p,nc,-dy,-dx,left,res)||!trace(p,nc,dy,dx,right,res))continue;
        std::fill(a,a+11,0);
        for(int b=0;b<85;b++){
            int c=84-b;
            const Look blank={0.,1e9,1e9,1e9};
            const Look& l=b<50?left[b]:blank;
            const Look& r=c<50?right[c]:blank;
            double req=min(l.req,r.req);
            a[0]+=req>100;a[1]+=req>125;a[2]+=req>150;a[3]+=req>200;
            a[4]+=min(l.req0,r.req0)>150;
            a[5]+=min(l.req10,r.req10)>150;
            // Slant range sensitivity. Includes no reach as well as terrain.
            auto reach=[](const Look& v,int s){
                double h=v.z+149,d=20*s+10;
                return s<50 && h*h+d*d<=1000000.;
            };
            bool u=reach(l,b),v=reach(r,c);
            a[6]+=!(u&&l.req<=150)&&!(v&&r.req<=150);
            a[7]+=!u&&!v;
        }
        for(int s=80;s<=90;s+=10){
            for(int b=0;b<s;b++){
                int c=s-1-b;
                a[s==80?8:9]+=(b>=50||left[b].req>150)&&(c>=50||right[c].req>150);
            }
        }
        // Single line views blocked, counted on both sides every 20 m.
        for(int b=0;b<50;b++)a[10]+=(left[b].req>150)+(right[b].req>150);
    }
}
