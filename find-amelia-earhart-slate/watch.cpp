// Keep the flight, measurement, clipping and timing identical to the
// control. Integrate continuous proximity of the aircraft to two islands.
#include "final_leg.cpp"
constexpr double DIST[]={1.,3.,5.,10.,15.};
constexpr int N_RAD=5, STRIP=N_RAD+4, Stride=OUT+STRIP*2;
struct Visit {
    double d2=1.e8,at=0.,d1930=1.e8,d2030=1.e8,elapsed[N_RAD]={};
    void measure(C a,C v,double t0,double t1){
        double u=std::max(1.e-16,std::norm(v));
        double m=-(a*std::conj(v)).real()/u;
        double r=std::clamp(m,0.,1.);
        double q=std::norm(a+r*v);
        if(q<d2){d2=q;at=t0+r*(t1-t0);}
        auto within=[&](double t){
            double begin=std::max(t0,t-5./60.),end=std::min(t1,t+5./60.);
            if(begin>end||t1<=t0)return 1.e8;
            return std::norm(a+std::clamp(m,(begin-t0)/(t1-t0),(end-t0)/(t1-t0))*v);
        };
        if(q<=225.){
            d1930=std::min(d1930,within(19.5));d2030=std::min(d2030,within(20.5));
            double h2=std::norm(a+m*v);
            for(int j=0;j<N_RAD;++j){
                double temp=DIST[j]*DIST[j]-h2;
                if(temp<=0.)continue;
                double half=std::sqrt(temp/u);
                elapsed[j]+=3600.*(t1-t0)*std::max(0.,std::min(1.,m+half)-std::max(0.,m-half));
            }
        }
    }
    void write(double* d)const{
        d[0]=std::sqrt(d2);d[1]=at;d[2]=std::sqrt(d1930);d[3]=std::sqrt(d2030);
        for(int j=0;j<N_RAD;++j)d[4+j]=elapsed[j];
    }
};

struct Craft : public Flight {
    Visit h,b;
    explicit Craft(C p): Flight(p){}
    void move(double end,C delta) {
        h.measure(pos,delta,now,end);
        b.measure(pos-C(-36.88,-6.57),delta,now,end);
        Flight::move(end,delta);
    }
    void write(double* d)const{h.write(d);b.write(d+STRIP);}
};

#define WITH_WATCH
#include "steering.cpp"
