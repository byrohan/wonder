// Airspeed-conserving level turns between inbound course and search legs.
// Angles increase clockwise from s to b (337 to 067 true). Integrate
// turning air displacement exactly. Weather enters at path midpoints.
#include "final_leg.cpp"
constexpr double PI=3.14159265358979323846;
constexpr int MORE=26;
struct Pilot : public Flight {
    double se=1.e9,nw=1.e9,td=0.,tr=0.,nturn=0.,atB=0.,howtime=0.;
    double h1944=-1,s2013=-1,b2013=-1,bank_hours=0.;
#ifdef RANGE_1930
    C p1930=C(1.e6,1.e6),p1928=C(1.e6,1.e6),p1912=C(1.e6,1.e6);
#endif
    C hdir=std::polar(1.,158.*PI/180.);
    explicit Pilot(C p):Flight(p){}
    void advance(double end,C v) {
        double d=std::max(1.e-14,std::norm(v));
        double t=std::clamp(-(pos*std::conj(v)).real()/d,0.,1.);
        C close=pos+t*v;
        double dist=std::abs(close);
        if(dist<nearest)howtime=now+t*(end-now);
        C toB=pos-C(-36.88,-6.57);
        double tb=std::clamp(-(toB*std::conj(v)).real()/d,0.,1.);
        if(std::abs(toB+tb*v)<baker)atB=now+tb*(end-now);
        if(dist<=30.){
            auto side=[&](C a){return (a*std::conj(hdir)).real();};
            double a=side(pos),b=side(pos+v);
            if(side(close)>=0)se=std::min(se,dist);
            else nw=std::min(nw,dist);
            if((a>=0)!=(b>=0)){
                double q=std::abs(pos+a/(a-b)*v);
                se=std::min(se,q);nw=std::min(nw,q);
            }
        }
#ifdef RANGE_1930
        if(end>now){
            auto point=[&](double t,C& location){
                if(now<=t&&end>=t)location=pos+((t-now)/(end-now))*v;
            };
            point(19.5,p1930);
            point(CALLS[1],p1928);
            point(CALLS[0],p1912);
        }
#endif
        double hold=19.+44.25/60.;
        if(end>now&&now<=hold&&end>=hold)h1944=std::abs(pos+((hold-now)/(end-now))*v);
        if(end>now&&now<=CALLS[2]&&end>=CALLS[2]){
            C x=pos+((CALLS[2]-now)/(end-now))*v;
            s2013=x.real();b2013=x.imag();
        }
        if(dist<=100.&&end>now){
            double f=-(pos*std::conj(v)).real()/d,perp=std::norm(pos+f*v);
            for(double rad:{5.,10.}){
                if(perp>=rad*rad)continue;
                double m=std::sqrt((rad*rad-perp)/d);
                double dt=(end-now)*std::max(0.,std::min(1.,f+m)-std::max(0.,f-m));
                if(rad==5.)td+=dt;else tr+=dt;
            }
        }
        Flight::move(end,v);
    }
};

static C arc(double speed,double theta,double change,double dt){
    if(std::abs(change)<1.e-9)return std::polar(speed*dt,theta);
    const double angle=change*.5;
    return std::polar(speed*dt*(std::sin(angle)/angle),theta+angle);
}

extern "C" int search(int n,int legs,int reversal,double straight,double arcStep,double bank,
                      double base,double local,const double* met,const double* center,
                      const double* data,const double* turnclock,const double* fuel,
                      const double* policy,const double* initial,const double* luck,
                      double* out
#ifdef LOW_ALTITUDE
                      ,const double* curve,const double* randomwind,double radius
#endif
                      ){
    for(int i=0;i<n;++i){
        const double *row=data+i*WIDTH,*plan=policy+i*(legs+1);
        const double t=turnclock[i],stop=CALLS[2]+fuel[i]/60.,speed=row[6];
        Pilot f(vec(row)+vec(center));
        double r0=std::abs(f.pos);
        for(int j=0;j<14&&f.now<t;++j){
            const double end=std::min(t,T0+(j+1)/12.);
            f.advance(end,(end-f.now)*vec(row+11+2*j));
        }
        if(std::abs(f.now-t)>1.e-7)return 1;
        const C arrived=f.pos,extra=vec(row+4);
        double correction=base;
        auto field=[&](double now,C position) {
            C w=extra+f.weather(met,now,position);
#ifdef LOW_ALTITUDE
            // Blend a different low-altitude wind discrepancy after the turn.
            // Use the original wind field for the entire inbound trajectory.
            double q=std::clamp((now-18.)*20.,0.,120.);
            int a=std::min(119,int(q));
            C delta=(a+1.-q)*vec(curve+2*a)+(q-a)*vec(curve+2*a+2);
            double k=std::clamp((now-18.5)/.7,0.,1.);
            if(radius>0.) w+=k*std::exp(-.5*std::norm(position)/(radius*radius))
                            *(delta+vec(randomwind+2*i)-extra);
#endif
            return w;
        };
        if(local>=0)correction=-field(t,f.pos).imag()+local*luck[i*2];
        if(std::abs(correction)>=speed)return 2;
        double theta=std::arg(vec(initial+2*i));
        double sign=plan[0];
        double rate=9.80665*std::tan(bank*PI/180.)/(speed*1852./3600.)*3600.;
        double along=std::sqrt(speed*speed-correction*correction);
        auto step=[&](double end,C d,C half){
            double dt=end-f.now;
            C middle=f.pos+half+dt*.5*field(f.now,f.pos);
            C wind=field(f.now+dt*.5,middle);
            f.advance(end,d+dt*wind);
        };
        for(int k=0;k<legs&&f.now<stop;++k){
            const C air(sign*along,correction);
            const double goal=std::arg(air);
            double angle=std::remainder(goal-theta,2*PI);
            if(k>0&&reversal!=0){
                int sense=reversal==2?(k%2==0?-1:1)*luck[i*2+1]:reversal;
                if(angle*sense<0.)angle+=sense*2.*PI;
            }
            if(bank>0.&&std::abs(angle)>1.e-10){
                ++f.nturn;
                const double duration=std::abs(angle)/rate;
                const double begin=f.now;
                const double finish=std::min(stop,begin+duration);
                f.bank_hours+=finish-begin;
                while(f.now<finish){
                    const double next=std::min(finish,f.now+arcStep/rate);
                    double h=next-f.now;
                    double a0=theta+(f.now-begin)/duration*angle;
                    double da=h/duration*angle;
                    step(next,arc(speed,a0,da,h),arc(speed,a0,da*.5,h*.5));
                }
            }
            theta=goal;
            const double finish=std::min(stop,f.now+plan[k+1]);
            while(f.now<finish){
                double end=std::min(finish,f.now+straight);
                C delta=(end-f.now)*air;
                step(end,delta,delta*.5);
            }
            sign=-sign;
        }
        if(f.now<stop-1.e-8)return 3;
        if(*std::min_element(f.ranges,f.ranges+3)<0.||f.h1944<0.)return 4;
        double* z=out+MORE*i;
        z[0]=f.pos.real();z[1]=f.pos.imag();z[2]=f.nearest;z[3]=f.side;z[4]=f.baker;z[5]=r0;
        for(int j=0;j<3;++j)z[6+j]=f.ranges[j];
        z[9]=arrived.real();z[10]=arrived.imag();z[11]=t;z[12]=stop;z[13]=f.clip;
        z[14]=f.nw;z[15]=f.se;z[16]=f.nturn;z[17]=f.bank_hours;z[18]=f.td;z[19]=f.tr;
        z[20]=f.howtime;z[21]=f.atB;z[22]=f.h1944;z[23]=f.s2013;z[24]=f.b2013;z[25]=plan[0];
    }
    return 0;
}
