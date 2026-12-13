// Continuous closest approach in a translating frame. Only distances up to
// the caller's chosen cutoff matter. This is a new grid variant of Pink's
// nearest.cpp technique. All buffers are allocated and checked by replay.py.
#include <algorithm>
#include <cmath>
#include <cstddef>

extern "C" void sweep_grid(
    int paths, int steps, int npt, int nleg, int nslot, double cutoff,
    const double* displacement, const double* grid, const double* segments,
    float* answer) {
    const size_t width = size_t(nslot) * npt;
    const float missing = 1.e12f;
    double cx = 0., cy = 0., reach2 = 0.;
    for (int j = 0; j < npt; ++j) {
        cx += grid[2*j];
        cy += grid[2*j+1];
    }
    cx /= npt;
    cy /= npt;
    for (int j = 0; j < npt; ++j) {
        const double x = grid[2*j]-cx, y = grid[2*j+1]-cy;
        reach2 = std::max(reach2,x*x+y*y);
    }
    const double reach = std::sqrt(reach2)+cutoff+1.e-8;
    for (int i = 0; i < paths; ++i) {
        float* out = answer + width*i;
        std::fill(out,out+width,missing);
        const double* row = displacement + size_t(2)*steps*i;
        for (int k = 0; k < nleg; ++k) {
            const double* r = segments + k*10;
            int bin = int(r[0]), slot = int(r[7]);
            if (bin < 0 || bin+1 >= steps || slot < 0 || slot >= nslot) continue;
            const double* p = row + 2*bin;
            const double ex = p[2]-p[0], ey = p[3]-p[1];
            const double x = r[3]-p[0]-r[1]*ex;
            const double y = r[4]-p[1]-r[1]*ey;
            const double X = r[5]-p[0]-r[2]*ex, Y = r[6]-p[1]-r[2]*ey;
            if (std::min(x,X)>cx+reach || std::max(x,X)<cx-reach ||
                std::min(y,Y)>cy+reach || std::max(y,Y)<cy-reach) continue;
            const double dx=X-x, dy=Y-y;
            const double d2=dx*dx+dy*dy;
            const double fac=d2>0 ? 1./d2 : 0.;
            float* dest=out+npt*slot;
            for (int j=0;j<npt;++j) {
                const double u=grid[2*j]-x, v=grid[2*j+1]-y;
                const double s=std::min(1.,std::max(0.,(dx*u+dy*v)*fac));
                const double xx=u-s*dx, yy=v-s*dy;
                const float sq=float(xx*xx+yy*yy);
                dest[j]=std::min(dest[j],sq);
            }
        }
    }
}
