// Fly parallel passes and perpendicular connectors with banked turns.
// s (real) is 337 degrees, b (imaginary) is 067 degrees. Distances in NM.
#define RANGE_1930
#include "bank.cpp"

extern "C" int ladder(int n,double straight,double arcStep,
        const double* met,const double* ctr,const double* prediction,const double* data,
        const double* turnclock,const double* fuel,const double* initial,const double* along,
        const double* curve,const double* randomwind,double radius,const double* settings,double* out) {
    const C expected=vec(prediction);
    for(int i=0;i<n;++i){
        const double *row=data+i*WIDTH,*opt=settings+i*5;
        const double t=turnclock[i],stop=CALLS[2]+fuel[i]/60.,speed=row[6];
        Pilot f(vec(row)+vec(ctr));
        const double r0=std::abs(f.pos);
        for(int j=0;j<14&&f.now<t;++j){
            const double end=std::min(t,T0+(j+1)/12.);
            f.advance(end,(end-f.now)*vec(row+11+2*j));
        }
        if(std::abs(f.now-t)>1.e-7)return 1;
        const C arrived=f.pos,extra=vec(row+4);
        double theta=std::arg(vec(initial+2*i)),sign=opt[0];
        const double rate=9.80665*std::tan(20.*PI/180.)/(speed*1852./3600.)*3600.;
        C estimate(along[i],0.);
        const double center=opt[4]*along[i],extent=opt[1],spacing=opt[2];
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
        int status=-1;
        double offset=0.,mis=0.,done=0.,finalCourse=0.;
        auto step=[&](double end,C d,C half,int kind) {
            const double dt=end-f.now;
            C middle=f.pos+half+dt*.5*field(f.now,f.pos);
            C wind=field(f.now+dt*.5,middle);
            estimate+=d+dt*expected;
            if(f.now<CALLS[2]&&end>=CALLS[2]){
                status=kind;finalCourse=std::abs(std::remainder(std::arg(d+dt*wind),PI))*180./PI;
            }
            f.advance(end,d+dt*wind);
        };
        // Take shortest rotations to and from the specified connector.
        auto bend=[&](double dest) {
            double a=std::remainder(dest-theta,2*PI),begin=f.now;
            double dt=std::abs(a)/rate;
            if(dt>1.e-10){
                double finish=std::min(stop,begin+dt);
                ++f.nturn;
                f.bank_hours+=finish-begin;
                while(f.now<finish){
                    double end=std::min(finish,f.now+arcStep/rate),h=end-f.now;
                    double t0=theta+a*(f.now-begin)/dt,da=a*h/dt;
                    step(end,arc(speed,t0,da,h),arc(speed,t0,da*.5,h*.5),0);
                }
            }
            theta=dest;
        };
        auto hold=[&](C air,double dt,int kind) {
            double finish=std::min(stop,f.now+dt);
            while(f.now<finish){
                double end=std::min(finish,f.now+straight);
                C d=(end-f.now)*air;
                step(end,d,d*.5,kind);
            }
        };
        const double u=expected.real(),v=expected.imag();
        if(std::abs(expected)>=speed)return 2;
        double vs=std::sqrt(speed*speed-v*v),vb=std::sqrt(speed*speed-u*u);
        C run(sign*vs,-v);
        bend(std::arg(run));
        double mark=estimate.imag();
        for(int leg=0;leg<80&&f.now<stop;++leg){
            // Finish each run at the programmed estimated s coordinate.
            const double time=(center+sign*extent-estimate.real())/(run.real()+u);
            if(time<=0.)return 4;
            hold(run,time,1);
            if(f.now>=stop)break;
            mis=std::max(mis,std::abs(estimate.real()-center-sign*extent));
            sign=-sign;
            run=C(sign*vs,-v);
            if(f.now<opt[3] || spacing==0.) {
                bend(std::arg(run));mark=estimate.imag();
                continue;
            }
            C cross(-u,std::copysign(vb,spacing));
            bend(std::arg(cross));
            if(f.now>=stop)break;
            double da=std::remainder(std::arg(run)-theta,2*PI),dt=std::abs(da)/rate;
            C dturn=arc(speed,theta,da,dt)+dt*expected;
            mark+=spacing;
            double dtcross=(mark-estimate.imag()-dturn.imag())/(cross.imag()+v);
            if(dtcross<=0.)return 5;
            hold(cross,dtcross,2);
            if(f.now>=stop)break;
            bend(std::arg(run));
            if(f.now>=stop)break;
            mis=std::max(mis,std::abs(mark-estimate.imag()));
            offset+=spacing;
            ++done;
        }
        if(f.now<stop-1.e-8 || *std::min_element(f.ranges,f.ranges+3)<0.||status<0)return 3;
        if(mis>1.e-7)return 6;
        double* z=out+36*i;
        z[0]=f.pos.real();z[1]=f.pos.imag();z[2]=f.nearest;z[3]=f.side;z[4]=f.baker;z[5]=r0;
        for(int j=0;j<3;++j)z[6+j]=f.ranges[j];
        z[9]=arrived.real();z[10]=arrived.imag();z[11]=t;z[12]=stop;z[13]=f.clip;
        z[14]=f.nw;z[15]=f.se;z[16]=f.nturn;z[17]=f.bank_hours;z[18]=f.td;z[19]=f.tr;
        z[20]=f.howtime;z[21]=f.atB;z[22]=f.h1944;z[23]=f.s2013;z[24]=f.b2013;z[25]=opt[0];
        z[26]=std::abs(f.p1930);z[27]=f.p1930.real();z[28]=f.p1930.imag();z[29]=status;
        z[30]=finalCourse;z[31]=done;z[32]=offset;z[33]=mis;z[34]=extent;z[35]=spacing;
    }
    return 0;
}
