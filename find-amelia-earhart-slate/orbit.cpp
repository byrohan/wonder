// Alternative interpretations of the 19:28 call. Wind drifts the centre
// during a heading circle. Follows both estimated and actual positions.
#include "bank.cpp"
#ifdef RANGE_1930
constexpr int OCOLS=43;
#else
constexpr int OCOLS=37;
#endif
extern "C" int orbit(int n,int legs,int howmany,int reversal,double straight,
                    double arcStep,double bank,double continuousUntil,
                    const double* met,const double* ctr,const double* forecast,
                    const double* data,const double* turnclock,const double* fuel,
                    const double* policy,const double* initial,const double* luck,
                    const double* ests,double* out
#ifdef LOW_ALTITUDE
                    ,const double* curve,const double* randomwind,double radius
#endif
                    ) {
    const C expected=vec(forecast);
    const double correction=-expected.imag();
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
        if(std::abs(correction)>=speed)return 2;
        double theta=std::arg(vec(initial+2*i));
        double sign=plan[0];
        double rate=9.80665*std::tan(bank*PI/180.)/(speed*1852./3600.)*3600.;
        double along=std::sqrt(speed*speed-correction*correction);
        C estimate(ests[i],0.),reported[3];
        // If the sight predicts crossing after 19:12, back up on
        // the inbound forecast course to obtain that call's estimate.
        for(int j=0;j<3;++j)
            if(CALLS[j]<=t)reported[j]=estimate+(CALLS[j]-t)*vec(row+2);
        double turn2013=0,headingAtStop=theta;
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
        auto step=[&](double end,C d,C half){
            const double dt=end-f.now;
            C middle=f.pos+half+dt*.5*field(f.now,f.pos);
            C wind=field(f.now+dt*.5,middle);
            for(int j=0;j<3;++j){
                if(f.now<CALLS[j]&&CALLS[j]<=end)
                    reported[j]=estimate+((CALLS[j]-f.now)/dt)*(d+dt*expected);
            }
            estimate+=d+dt*expected;
            f.advance(end,d+dt*wind);
        };
        auto turn=[&](double angle){
            if(std::abs(angle)<1.e-10)return;
            const double duration=std::abs(angle)/rate;
            const double begin=f.now;
            const double finish=std::min(stop,begin+duration);
            headingAtStop=theta+(finish-begin)/duration*angle;
            f.bank_hours+=finish-begin;
            if(begin<CALLS[2]&&CALLS[2]<=finish)turn2013=1.;
            while(f.now<finish){
                const double next=std::min(finish,f.now+arcStep/rate);
                double h=next-f.now;
                double a0=theta+(f.now-begin)/duration*angle;
                double da=h/duration*angle;
                step(next,arc(speed,a0,da,h),arc(speed,a0,da*.5,h*.5));
            }
        };
        const double period=2*PI/rate;
        const int cycles=howmany<0?int(std::ceil((continuousUntil-t)/period)):howmany;
        // Centre full revolutions around 19:28:30. When a reversal
        // overlaps the start, finish the turn before starting the hold.
        const double begin=howmany<0?t:std::max(t,19.+28.5/60.-cycles*period/2);
        double beginHold=-1.,endHold=-1.,shiftS=0.,shiftB=0.;
        auto hold=[&](){
            if(cycles<1||beginHold>=0)return;
            beginHold=f.now;
            C before=f.pos;
            turn(luck[i*2]*2*PI*cycles);
            endHold=f.now;
            shiftS=(f.pos-before).real();
            shiftB=(f.pos-before).imag();
        };
        if(begin<=t)hold();
        for(int k=0;k<legs&&f.now<stop;++k){
            const C air(sign*along,correction);
            const double goal=std::arg(air);
            double angle=std::remainder(goal-theta,2*PI);
            if(k>0&&reversal!=0){
                int sense=reversal==2?(k%2==0?-1:1)*luck[i*2+1]:reversal;
                if(angle*sense<0.)angle+=sense*2.*PI;
            }
            if(std::abs(angle)>1.e-10)++f.nturn;
            turn(angle);
            theta=goal;
            double finish=std::min(stop,f.now+plan[k+1]);
            while(f.now<finish){
                if(cycles>0&&beginHold<0&&f.now>=begin){
                    hold();finish=std::min(stop,finish+endHold-beginHold);
                    if(f.now>=finish)break;
                }
                double end=std::min(finish,f.now+straight);
                if(cycles>0&&beginHold<0)end=std::min(end,begin);
                headingAtStop=theta;
                C delta=(end-f.now)*air;
                step(end,delta,delta*.5);
            }
            sign=-sign;
        }
        if(f.now<stop-1.e-8)return 3;
        if(*std::min_element(f.ranges,f.ranges+3)<0.||f.h1944<0.)return 4;
        if(cycles>0&&endHold<0)return 5;
        double* z=out+OCOLS*i;
        z[0]=f.pos.real();z[1]=f.pos.imag();z[2]=f.nearest;z[3]=f.side;z[4]=f.baker;z[5]=r0;
        for(int j=0;j<3;++j)z[6+j]=f.ranges[j];
        z[9]=arrived.real();z[10]=arrived.imag();z[11]=t;z[12]=stop;z[13]=f.clip;
        z[14]=f.nw;z[15]=f.se;z[16]=f.nturn;z[17]=f.bank_hours;z[18]=f.td;z[19]=f.tr;
        z[20]=f.howtime;z[21]=f.atB;z[22]=f.h1944;z[23]=f.s2013;z[24]=f.b2013;z[25]=plan[0];
        z[26]=std::abs(reported[0]);z[27]=std::abs(reported[1]);
        z[28]=reported[2].real();z[29]=reported[2].imag();
        z[30]=beginHold;z[31]=endHold;z[32]=shiftS;z[33]=shiftB;z[34]=turn2013;z[35]=cycles;z[36]=headingAtStop;
#ifdef RANGE_1930
        z[37]=f.p1912.real();z[38]=f.p1912.imag();
        z[39]=f.p1928.real();z[40]=f.p1928.imag();
        z[41]=f.p1930.real();z[42]=f.p1930.imag();
#endif
    }
    return 0;
}
