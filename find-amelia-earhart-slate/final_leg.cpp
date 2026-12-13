// Continuous inbound legs and midpoint-integrated search legs.
// Complex plane uses real s (337 degrees), imaginary b (067 degrees).
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
using C=std::complex<double>;
constexpr double T0=18.25;
constexpr double CALLS[]={19.2,19.+28./60,20.+13./60};
constexpr int WIDTH=39, OUT=14;

static C vec(const double* x){return C(x[0],x[1]);}

struct Flight {
    C pos;
    double now=T0;
    double nearest=1.e6,side=0.,baker=1.e6;
    double ranges[3]={-1,-1,-1};
    int clip=0;
    explicit Flight(C p):pos(p){}
    void move(double end,C delta) {
        const double q=std::max(std::norm(delta),1.e-16);
        const auto close=[&](C a){
            const double u=-(a*std::conj(delta)).real()/q;
            return a+std::clamp(u,0.,1.)*delta;
        };
        const C near=close(pos);
        if(std::abs(near)<nearest){nearest=std::abs(near);side=near.imag();}
        baker=std::min(baker,std::abs(close(pos-C(-36.88,-6.57))));
        for(int j=0;j<3;++j)if(now<=CALLS[j]&&CALLS[j]<=end && end>now)
            ranges[j]=std::abs(pos+((CALLS[j]-now)/(end-now))*delta);
        pos+=delta;
        now=end;
    }
    C weather(const double* met,double t,C z) {
        // Tabulated at 3-minute intervals to 24 UTC. Values in s,b.
        const double sy=std::sin(23.*std::acos(-1.)/180.);
        const double cy=std::cos(23.*std::acos(-1.)/180.);
        const double x=183.3833+(-sy*z.real()+cy*z.imag())/60.-155.;
        const double y=.8067+(cy*z.real()+sy*z.imag())/60.+10.;
        if(x<0 || x>35 || y<0 || y>19 || t>24.)++clip;
        const double u=std::clamp(x,0.,35.),v=std::clamp(y,0.,19.);
        const double w=std::clamp((t-18.)*20.,0.,120.);
        const int i=std::min(int(u),34),j=std::min(int(v),18),k=std::min(int(w),119);
        auto layer=[&](int a){
            const double* p=met+2*((a*20+j)*36+i);
            return (j+1-v)*((i+1-u)*vec(p)+(u-i)*vec(p+2))
                    +(v-j)*((i+1-u)*vec(p+72)+(u-i)*vec(p+74));
        };
        return (k+1-w)*layer(k)+(w-k)*layer(k+1);
    }
};

extern "C" int propagate(int n,int steps,double step,double residual,double correction,
                           const double* met,const double* center,const double* data,
                           const double* moment,const double* fuel,const double* plan,double* output){
    for(int i=0;i<n;++i){
        const double* row=data+WIDTH*i;
        const double* policy=plan+(steps+1)*i;
        const double turn=moment[i],stop=CALLS[2]+fuel[i]/60.;
        Flight f(vec(row)+vec(center));
        const double r0=std::abs(f.pos);
        for(int j=0;j<14&&f.now<turn;++j){
            const double end=std::min(turn,T0+(j+1)/12.);
            f.move(end,vec(row+11+2*j)*(end-f.now));
        }
        if(std::abs(f.now-turn)>1.e-6)return 1;
        const C z0=f.pos;
        const double along=std::sqrt(row[6]*row[6]-correction*correction);
        const C extra=residual*vec(row+4);
        double sign=policy[0];
        for(int k=0;k<steps&&f.now<stop;++k){
            const double end=std::min(stop,f.now+policy[k+1]);
            const C air(sign*along,correction);
            while(f.now<end){
                const double next=std::min(end,f.now+step);
                const double dt=next-f.now;
                const C mid=f.pos+.5*dt*(air+extra+f.weather(met,f.now,f.pos));
                const C ground=air+extra+f.weather(met,f.now+dt*.5,mid);
                f.move(next,dt*ground);
            }
            sign=-sign;
        }
        if(f.now<stop-1.e-8)return 2;
        if(*std::min_element(f.ranges,f.ranges+3)<0.)return 3;
        double* d=output+OUT*i;
        d[0]=f.pos.real();d[1]=f.pos.imag();
        d[2]=f.nearest;d[3]=f.side;d[4]=f.baker;d[5]=r0;
        for(int j=0;j<3;++j)d[6+j]=f.ranges[j];
        d[9]=z0.real();d[10]=z0.imag();d[11]=turn;d[12]=stop;d[13]=f.clip;
    }
    return 0;
}
