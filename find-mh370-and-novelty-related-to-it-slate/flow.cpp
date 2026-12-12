// Integrate many independent surface paths. No interpolation across missing corners.
// Degrees, days relative to 2014-03-08 00 UTC, east/north m/s. C++17.
#include <algorithm>
#include <cmath>

struct Vec {
    double x, y;
    Vec operator+(Vec b) const {return {x+b.x,y+b.y};}
    Vec operator*(double k) const {return {x*k,y*k};}
};

struct Grid {
    const double *t,*x,*y,*v;
    int nt,nx,ny;
    // Tables are monotone. Permit slight nonuniformity (Gaussian latitudes).
    static int lower(const double* a,int n,double x) {
        if (!(x>=a[0] && x<=a[n-1])) return -1;
        int i=std::min(n-2,int((x-a[0])*(n-1)/(a[n-1]-a[0])));
        while (a[i]>x) --i;
        while (i<n-2 && a[i+1]<x) ++i;
        return i;
    }
    static double frac(const double* a,int i,double x) {
        return (x-a[i])/(a[i+1]-a[i]);
    }
    Vec at(double time,Vec q) const {
        int i=lower(x,nx,q.x),j=lower(y,ny,q.y),k=lower(t,nt,time);
        if (i<0||j<0||k<0) return {NAN,NAN};
        double u=frac(x,i,q.x),w=frac(y,j,q.y),f=frac(t,k,time);
        const double* p=v+2*((k*ny+j)*nx+i);
        auto pair=[&](int off)->Vec{return {p[2*off],p[2*off+1]};};
        auto row=[&](int off)->Vec{return pair(off)*(1-u)+pair(off+1)*u;};
        auto plane=[&](int off)->Vec{return row(off)*(1-w)+row(off+nx)*w;};
        return plane(0)*(1-f)+plane(nx*ny)*f;
    }
};

// Each row has lon, lat, t0, t1, wind factor along and to the left.
// Optional perturbations are east/north velocities for each path and each
// successive group of m steps. Set m=0 when not needed.
extern "C" void march(const Grid* ocean,const Grid* wind,const double* rows,
                     double* dest,int n,double dt,int order,
                     const double* noise,int m,int nblock) {
    constexpr double A=6378137., e2=0.0066943799901413165, deg=0.01745329251994329577;
    for (int i=0;i<n;i++,rows+=6,dest+=2) {
        Vec q={rows[0],rows[1]},kick={0,0};
        double a=rows[2],b=rows[3],p=rows[4],r=rows[5];
        int steps=std::max(1,int(std::ceil(std::abs(b-a)/dt-1e-10)));
        double h=(b-a)/steps;
        auto rate=[&](double t,Vec v)->Vec {
            Vec u=ocean->at(t,v)+kick;
            if (p!=0 || r!=0) {
                Vec w=wind->at(t,v);
                u.x+=p*w.x-r*w.y;
                u.y+=p*w.y+r*w.x;
            }
            double lat=v.y*deg, s=std::sin(lat),d=1-e2*s*s;
            double k=(86400/(A*deg))*std::sqrt(d);
            return {u.x*k/std::cos(lat),u.y*k*d/(1-e2)};
        };
        for (int j=0;j<steps;j++) {
            if (m>0 && j%m==0) {
                if (j/m>=nblock) {q={NAN,NAN}; break;}
                auto ptr=noise+2*(i*nblock+j/m);
                kick={ptr[0],ptr[1]};
            }
            double t=a+j*h;
            Vec k1=rate(t,q), k2=rate(t+h/2,q+k1*(h/2));
            if(order==2) q=q+k2*h;
            else {
                Vec k3=rate(t+h/2,q+k2*(h/2)), k4=rate(t+h,q+k3*h);
                q=q+(k1+(k2+k3)*2+k4)*(h/6);
            }
            if(!std::isfinite(q.x+q.y)) break;
        }
        dest[0]=q.x; dest[1]=q.y;
    }
}
