// Compile as a local shared library. Interpolate buoy paths at ship segment ends.
// Each 9-double record is a, b, eastA, northA, eastB, northB, vessel, day, early.
#include <cmath>
#include <algorithm>

extern "C" void nearest(int count, int knots, int ships, int legs,
                        const double* paths, const double* records, double* result) {
    const int width=2*ships+2;
    std::fill(result,result+width*count,1.e24);
    for (int i=0; i<count; ++i) {
        double* output=result+i*width;
        const double* p=paths+2*knots*i;
        for (int j=0; j<legs; ++j) {
            const double* r=records+9*j;
            const int start=static_cast<int>(r[0]/6.);
            const int end=static_cast<int>(r[1]/6.);
            const int s=static_cast<int>(r[6]);
            if (start<0 || end+1>=knots || s<0 || s>=ships) continue;
            const double a=r[0]/6.-start, b=r[1]/6.-end;
            const double x=p[2*start]*(1-a)+p[2*start+2]*a-r[2];
            const double y=p[2*start+1]*(1-a)+p[2*start+3]*a-r[3];
            const double dx=p[2*end]*(1-b)+p[2*end+2]*b-r[4]-x;
            const double dy=p[2*end+1]*(1-b)+p[2*end+3]*b-r[5]-y;
            const double vv=dx*dx+dy*dy;
            const double t=vv>0 ? std::clamp(-(dx*x+dy*y)/vv,0.,1.) : 0.;
            const double ds=(x+t*dx)*(x+t*dx)+(y+t*dy)*(y+t*dy);
            output[ships+s]=std::min(ds,output[ships+s]);
            if (r[7]) output[s]=std::min(ds,output[s]);
            if (r[8]) {
                output[width-1]=std::min(ds,output[width-1]);
                if (r[7]) output[width-2]=std::min(ds,output[width-2]);
            }
        }
        for (int k=0; k<width; ++k) output[k]=std::sqrt(output[k]);
    }
}
