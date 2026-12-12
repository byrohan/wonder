// Return one row of display diagnostics per full, native, n x n tile.
// No interpolation. Values 0 and 256 are excluded by the release convention.
#include <cmath>
#include <cstdint>
#include <algorithm>
extern "C" void measure(const uint16_t* a, int h,int w,int n, float* out){
    for(int y=0;y+n<=h;y+=n)for(int x=0;x+n<=w;x+=n){
        float* r=out+((y/n)*(w/n)+x/n)*10;
        int seen=0, edges=0, eq=0, mode=0, peak=0, k=0;
        int hist[256]={}; double sm=0, ss=0,ad=0;
        for(int i=0;i<n;i++){
            auto p=a+(y+i)*w+x;
            for(int j=0;j<n;j++){
                int v=p[j]; if(v==0||v>=256) continue;
                if(!hist[v]) k++;
                if(++hist[v]>peak){mode=v;peak=hist[v];}
                sm+=v;ss+=v*v;seen++;
                if(j>0&&p[j-1]>0&&p[j-1]<256){int d=std::abs(v-p[j-1]);ad+=d;eq+=d==0;edges++;}
                if(i>0&&p[j-w]>0&&p[j-w]<256){int d=std::abs(v-p[j-w]);ad+=d;eq+=d==0;edges++;}
            }
        }
        if(!seen)continue;
        int lo=0,hi=255, q=0;
        while(q+hist[lo]<=seen/20)q+=hist[lo++];
        q=0;while(q+hist[hi]<=seen/20)q+=hist[hi--];
        r[0]=seen;r[1]=k;r[2]=peak;r[3]=mode;r[4]=lo;r[5]=hi;
        r[6]=sm/seen;r[7]=std::sqrt(std::max(0.,ss/seen-(sm/seen)*(sm/seen)));
        r[8]=edges?ad/edges:0;r[9]=edges?double(eq)/edges:0;
    }
}
