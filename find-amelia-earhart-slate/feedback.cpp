// Forecast, local drift and subsequent Sun observations in the same flight.
// Uses the original flight integrator for positions, clipping and visits.
#define RANGE_1930
#include "bank.cpp"

constexpr int NC=36;
// Unrefracted spherical altitude in arc minutes. Table contains the
// subsolar latitude and local hour angle at Howland, both in radians.
static double height(C p, const double* sun, double time) {
    const double q=std::clamp((time-18.)*60.,0.,360.);
    int j=std::min(359,int(q));
    C v=(1+j-q)*vec(sun+2*j)+(q-j)*vec(sun+2*j+2);
    double u=std::sin(23.*PI/180.),w=std::cos(23.*PI/180.);
    const double scale=PI/(180.*60.);
    double a=(.8067*60.+p.real()*w+p.imag()*u)*scale;
    double b=v.imag()+(p.imag()*w-p.real()*u)*scale;
    return std::asin(std::sin(a)*std::sin(v.real())+
                     std::cos(a)*std::cos(v.real())*std::cos(b))/scale;
}

extern "C" void heights(int n,const double* z,const double* sun,double* out){
    for(int i=0;i<n;++i)out[i]=height(vec(z+i*3),sun,z[i*3+2]);
}

extern "C" int feedback(int n,int legs,double straight,double arcStep,
        const double* met,const double* ctr,const double* forecast,const double* data,
        const double* turnclock,const double* fuel,const double* policy,const double* initial,
        const double* luck,const double* ests,const double* curve,const double* randomwind,
        double radius,const double* sun,const double* readings,const double* settings,double* out) {
    // policy flags: recenter strength, drift trust, sight trust, sight repeat,
    // first eligible UTC, last eligible UTC, revise past leg, measurement lag.
    for(int i=0;i<n;++i){
        const double *row=data+i*WIDTH,*plan=policy+i*(legs+1);
        const double t=turnclock[i],stop=CALLS[2]+fuel[i]/60.,speed=row[6];
        Pilot f(vec(row)+vec(ctr));
        const double r0=std::abs(f.pos);
        for(int j=0;j<14&&f.now<t;++j){
            const double end=std::min(t,T0+(j+1)/12.);
            f.advance(end,(end-f.now)*vec(row+11+2*j));
        }
        if(std::abs(f.now-t)>1.e-7)return 1;
        const C arrived=f.pos,extra=vec(row+4);
        double theta=std::arg(vec(initial+2*i)),sign=plan[0];
        const double rate=9.80665*std::tan(20.*PI/180.)/(speed*1852./3600.)*3600.;
        C estimate(ests[i],0.),expected=vec(forecast);
        auto field=[&](double now,C position) {
            C w=extra+f.weather(met,now,position);
            if(radius>0.){
                double q=std::clamp((now-18.)*20.,0.,120.);
                int a=std::min(119,int(q));
                C delta=(a+1.-q)*vec(curve+2*a)+(q-a)*vec(curve+2*a+2);
                double k=std::clamp((now-18.5)/.7,0.,1.);
                w+=k*std::exp(-.5*std::norm(position)/(radius*radius))
                     *(delta+vec(randomwind+2*i)-extra);
            }
            return w;
        };
        auto step=[&](double end,C d,C half){
            const double dt=end-f.now;
            C middle=f.pos+half+dt*.5*field(f.now,f.pos);
            C wind=field(f.now+dt*.5,middle);
            estimate+=d+dt*expected;
            f.advance(end,d+dt*wind);
        };
        double latest=0.,offset=0.,capped=0.,miss=0.,windChange=0.;
        int shots=0,drifts=0;
        for(int k=0;k<legs&&f.now<stop;++k){
            const double duration=plan[k+1];
            const double* rng=readings+2*(i*legs+k);
            if(k>0 && settings[2]>0 && f.now>=settings[4] && f.now<=settings[5] &&
               (shots==0 || (settings[3]>0 && f.now>=latest+.25))) {
                // A b-only intercept. Hold estimated s fixed. Include
                // the offset of the assumed island on the old chart.
                C ref=estimate+vec(ctr);
                double obs=height(f.pos,sun,f.now)+rng[0];
                double dh=height(ref+C(0,.5),sun,f.now)-height(ref-C(0,.5),sun,f.now);
                if(dh<.5)return 4;
                double dx=(obs-height(ref,sun,f.now))/dh;
                estimate+=C(0.,settings[2]*dx);
                offset+=std::abs(dx);
                latest=f.now;
                ++shots;
            }
            auto rotation=[&](double angle) {
                double a=std::remainder(angle-theta,2*PI);
                if(k>0&&a*(k%2==0?-1:1)*luck[i*2+1]<0.)a+=std::copysign(2.*PI,-a);
                return a;
            };
            auto heading=[&](double v){return std::arg(C(sign*std::sqrt(speed*speed-v*v),v));};
            double v=-expected.imag();
            if(std::abs(v)>=speed)return 2;
            if(settings[0]>0.){
                // Account for displacement during the turn. Park the
                // intercept on a planned straight of at least 15 minutes.
                const double horizon=std::max(.25,duration);
                for(int j=0;j<6;++j){
                    double a=rotation(heading(v)),dt=std::abs(a)/rate;
                    double b=(estimate+arc(speed,theta,a,dt)+dt*expected).imag();
                    v=-expected.imag()-std::clamp(settings[0]*b/horizon,-.40*speed,.40*speed);
                }
                if(std::abs(v+expected.imag())>=.40*speed-1.e-8)++capped;
            }
            const C air(sign*std::sqrt(speed*speed-v*v),v);
            const double goal=std::arg(air),angle=rotation(goal);
            if(std::abs(angle)>1.e-10){
                const double begin=f.now,dt=std::abs(angle)/rate,finish=std::min(stop,begin+dt);
                f.bank_hours+=finish-begin;
                ++f.nturn;
                while(f.now<finish){
                    const double next=std::min(finish,f.now+arcStep/rate),h=next-f.now;
                    double a0=theta+(f.now-begin)/dt*angle,da=h/dt*angle;
                    step(next,arc(speed,a0,da,h),arc(speed,a0,da*.5,h*.5));
                }
            }
            theta=goal;
            double finish=std::min(stop,f.now+duration);
            C start=f.pos;
            while(f.now<finish){
                double end=std::min(finish,f.now+straight);
                C delta=(end-f.now)*air;
                step(end,delta,delta*.5);
            }
            if(f.now<stop && settings[1]>0 && duration>=settings[7]){
                const double observed=(f.pos-start).imag()/duration-v+rng[1];
                const double change=(observed-expected.imag())*settings[1];
                expected+=C(0.,change);
                if(settings[6]>0)estimate+=C(0.,duration*change);
                ++drifts;
                windChange+=std::abs(change);
            }
            if(f.now<stop)miss=std::max(miss,std::abs(estimate.imag()));
            sign=-sign;
        }
        if(f.now<stop-1.e-8 || *std::min_element(f.ranges,f.ranges+3)<0.)return 3;
        double* z=out+NC*i;
        z[0]=f.pos.real();z[1]=f.pos.imag();z[2]=f.nearest;z[3]=f.side;z[4]=f.baker;z[5]=r0;
        for(int j=0;j<3;++j)z[6+j]=f.ranges[j];
        z[9]=arrived.real();z[10]=arrived.imag();z[11]=t;z[12]=stop;z[13]=f.clip;
        z[14]=f.nw;z[15]=f.se;z[16]=f.nturn;z[17]=f.bank_hours;z[18]=f.td;z[19]=f.tr;
        z[20]=f.howtime;z[21]=f.atB;z[22]=f.h1944;z[23]=f.s2013;z[24]=f.b2013;z[25]=plan[0];
        z[26]=std::abs(f.p1930);z[27]=shots;z[28]=offset;z[29]=drifts;z[30]=windChange;
        z[31]=capped;z[32]=miss;z[33]=estimate.imag();z[34]=expected.imag();z[35]=latest;
#ifdef SAVE_1930_XY
        // Optional output for bearings.py. The flag only replaces diagnostics.
        z[32]=f.p1930.real();z[33]=f.p1930.imag();
#endif
    }
    return 0;
}
