// Phase histogram transit search. Times relative to a fixed reference; flux
// positive for dimming here. Both signs see exactly the same trial windows.
#include <algorithm>
#include <vector>
#include <cmath>
#include <cstdint>
struct Bin {float y, n;};
extern "C" void search(int nt,const double* t,const float* y, const float* w,
                       int np,const double* p,const int* nb,const double* noise,
                       double* out) {
    std::vector<Bin> hist(8192);
    double sum=0, weight=0;
    for(int i=0;i<nt;i++){sum+=y[i];weight+=w[i];}
    double mean=sum/weight;
    for (int j=0;j<np;j++){
        int b=nb[j];
        if(b>8000||b<12)continue;
        std::fill(hist.begin(),hist.begin()+b,Bin{0,0});
        double f=1./p[j];
        for(int i=0;i<nt;i++){
            double x=t[i]*f;
            int z=(int)((x-(int)x)*b);
            auto &r=hist[z==b?0:z]; r.y+=y[i];r.n+=w[i];
        }
        for(int i=0;i<6;i++)hist[b+i]=hist[i];
        for(int d=2;d<=6 && d<=b/5;d++){
            double ys=0,ws=0;
            for(int i=0;i<d;i++){ys+=hist[i].y;ws+=hist[i].n;}
            double expect=weight*d/b, cut=std::max(3.,.36*expect);
            int length=std::min(60,std::max(1,int(p[j]*d/b/0.0204336+0.5)));
            double hi=0,lo=0;
            int imax=0,imin=0;
            for(int i=0;i<b;i++){
                if(ws>=cut){
                    double q=ys-ws*mean;
                    double score=q*std::abs(q)/(ws*(1.-ws/weight));
                    if(score>hi){hi=score;imax=i;}
                    if(score<lo){lo=score;imin=i;}
                }
                ys+=hist[i+d].y-hist[i].y;
                ws+=hist[i+d].n-hist[i].n;
            }
            double* o=out+j*6;
            double a=std::sqrt(hi)/noise[length],c=std::sqrt(-lo)/noise[length];
            if(a>o[0]){o[0]=a;o[1]=(imax+d*.5)/b;o[2]=p[j]*d/b;}
            if(c>o[3]){o[3]=c;o[4]=(imin+d*.5)/b;o[5]=p[j]*d/b;}
        }
    }
}
