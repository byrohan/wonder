// Standard endpoint-constrained DTW. Same index-band convention as a Sakoe-Chiba
// mask allowing for the full difference in lengths. Return infinity if a row is missing.
#include <cmath>
#include <algorithm>
#include <limits>
#include <vector>
extern "C" void score(const double *x, const double *y, int n, int m, int p, int r, double *out) {
    const double inf=std::numeric_limits<double>::infinity();
    std::vector<double> a(m+1), b(m+1);
    for(int k=0;k<p;k++,x+=n){
        std::fill(a.begin(),a.end(),inf);
        a[0]=0;
        for(int i=1;i<=n;i++){
            int l=std::max(1,i-r-std::max(0,n-m));
            int h=std::min(m,i+r+std::max(0,m-n));
            b[l-1]=inf;
            if(h<m)b[h+1]=inf;
            for(int j=l;j<=h;j++){
                double d=x[i-1]-y[j-1];
                b[j]=std::isfinite(d) ? d*d+std::min({a[j-1],a[j],b[j-1]}) : inf;
            }
            a.swap(b);
        }
        out[k]=std::sqrt(a[m]);
    }
}
