#ifndef WITH_WATCH
#include "final_leg.cpp"
using Craft=Flight;
constexpr int Stride=OUT;
#endif

// With delay >= 0, measure local crosswind once, delay minutes after
// the first turn. The forecast is used up to this time. Keep the new
// correction, with its own error, from then on. No position reset.
extern "C" int course(int n,int steps,double step,double initial,double delay,
                       const double* met,const double* center,const double* data,
                       const double* moment,const double* fuel,const double* plan,
                       const double* error,double* output){
    for(int i=0;i<n;++i){
        const double* row=data+WIDTH*i;
        const double* policy=plan+(steps+1)*i;
        const double turn=moment[i],stop=CALLS[2]+fuel[i]/60.;
        Craft f(vec(row)+vec(center));
        const double r0=std::abs(f.pos);
        for(int j=0;j<14&&f.now<turn;++j){
            const double end=std::min(turn,T0+(j+1)/12.);
            f.move(end,vec(row+11+2*j)*(end-f.now));
        }
        if(std::abs(f.now-turn)>1.e-6)return 1;
        const C z0=f.pos;
        const C extra=vec(row+4);
        double correction=initial;
        double change=delay>=0?turn+delay/60.:stop+1;
        double sign=policy[0];
        for(int k=0;k<steps&&f.now<stop;++k){
            const double end=std::min(stop,f.now+policy[k+1]);
            while(f.now<end){
                if(f.now>=change){
                    correction=-(extra+f.weather(met,f.now,f.pos)).imag()+error[i];
                    change=stop+1.;
                }
                if(std::abs(correction)>=row[6])return 4;
                const C air(sign*std::sqrt(row[6]*row[6]-correction*correction),correction);
                const double next=std::min({end,f.now+step,change});
                const double dt=next-f.now;
                const C mid=f.pos+.5*dt*(air+extra+f.weather(met,f.now,f.pos));
                const C ground=air+extra+f.weather(met,f.now+dt*.5,mid);
                f.move(next,dt*ground);
            }
            sign=-sign;
        }
        if(f.now<stop-1.e-8)return 2;
        if(*std::min_element(f.ranges,f.ranges+3)<0.)return 3;
        double* d=output+Stride*i;
        d[0]=f.pos.real();d[1]=f.pos.imag();
        d[2]=f.nearest;d[3]=f.side;d[4]=f.baker;d[5]=r0;
        for(int j=0;j<3;++j)d[6+j]=f.ranges[j];
        d[9]=z0.real();d[10]=z0.imag();d[11]=turn;d[12]=stop;d[13]=f.clip;
#ifdef WITH_WATCH
        f.write(d+OUT);
#endif
    }
    return 0;
}
