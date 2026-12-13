// Continue from the last-call aircraft states to one of several explicitly
// counterfactual escape courses. Coordinates as in final_leg.cpp.
#include "bank.cpp"
constexpr int INPUT=37;
static C towards(C ground,C wind,double speed){
    const double cross=(wind*std::conj(ground)).imag();
    return ground*C(std::sqrt(speed*speed-cross*cross),-cross);
}
static C offshore(const double* m,double time,C p,int& clip){
    // 4 times at 3-hour intervals (18 to 27 UTC), 35 latitudes,
    // 39 longitudes. Tabulated for 1000 ft by offshore.py.
    const double co=std::cos(23.*PI/180.),si=std::sin(23.*PI/180.);
    const double x=183.3833+(-si*p.real()+co*p.imag())/60.-164.;
    const double y=.8067+(co*p.real()+si*p.imag())/60.+16.;
    if(x<0.||x>38.||y<0.||y>34.||time<18.||time>27.)++clip;
    const double u=std::clamp(x,0.,38.),v=std::clamp(y,0.,34.);
    const double w=std::clamp((time-18.)/3.,0.,3.);
    const int i=std::min(37,int(u)),j=std::min(33,int(v)),k=std::min(2,int(w));
    auto layer=[&](int h){
        const double* a=m+2*((h*35+j)*39+i);
        return (j+1-v)*((i+1-u)*vec(a)+(u-i)*vec(a+2))
              +(v-j)*((i+1-u)*vec(a+78)+(u-i)*vec(a+80));
    };
    return (k+1-w)*layer(k)+(w-k)*layer(k+1);
}
extern "C" int divert(int n,int dest,int perfect,int islands,double step,
                      const double* targets,const double* weather,const double* forecast,
                      const double* y,const double* x,const double* minutes,double* output){
    for(int i=0;i<n;++i){
        const double *a=y+INPUT*i,*b=x+WIDTH*i;
        if(std::abs(a[12]-CALLS[2])>1.e-7)return 1;
        Flight f(vec(a));f.now=CALLS[2];
        const double speed=b[6],stop=CALLS[2]+minutes[i]/60.;
        const double bank=20.;
        const double rate=9.80665*std::tan(bank*PI/180.)/(speed*1852./3600.)*3600.;
        const C residual=vec(b+4),dr=vec(a+28);
        double* r=output+i*(6+islands);
        double* dist=r+6;
        auto target=[&](int j){return vec(targets+2*j);};
        for(int j=0;j<islands;++j)dist[j]=std::norm(f.pos-target(j));
        const C c0=dest<0?std::polar(1.,(-dest+23)*PI/180.):
            target(dest)-(perfect?f.pos:dr);
        if(std::abs(c0)<1.e-9)return 2;
        auto wind=[&](double t,C p){return offshore(weather,t,p,f.clip)+residual;};
        const C air=towards(c0/std::abs(c0),perfect?wind(f.now,f.pos):vec(forecast),speed);
        const double theta=a[36];
        const double da=std::remainder(std::arg(air)-theta,2*PI);
        const double finish=std::min(stop,f.now+std::abs(da)/rate);
        auto walk=[&](double end,C full,C half){
            const double dt=end-f.now;
            C middle=f.pos+half+dt*.5*wind(f.now,f.pos);
            C travel=full+dt*wind(f.now+dt*.5,middle);
            const double inverse=1./std::max(1.e-20,std::norm(travel));
            for(int j=0;j<islands;++j){
                const C rel=f.pos-target(j);
                // Exact closest approach along each midpoint step.
                const double dot=(rel*std::conj(travel)).real();
                const double u=std::clamp(-dot*inverse,0.,1.);
                dist[j]=std::min(dist[j],std::norm(rel+u*travel));
            }
            f.pos+=travel;f.now=end;
        };
        while(f.now<finish){
            double end=std::min(finish,f.now+(step/.05)*12.*PI/(180.*rate));
            double h=end-f.now;
            double base=theta+std::copysign(rate,da)*(f.now-CALLS[2]);
            double dAngle=std::copysign(rate*h,da);
            walk(end,arc(speed,base,dAngle,h),arc(speed,base,dAngle*.5,h*.5));
        }
        bool reached=false;
        while(f.now<stop){
            C v=air;
            if(perfect&&dest>=0&&!reached){
                const C d=target(dest)-f.pos;
                reached=std::abs(d)<=1.||dist[dest]<=1.;
                if(!reached)v=towards(d/std::abs(d),wind(f.now,f.pos),speed);
            }
            const double end=std::min(stop,f.now+step);
            const C d=(end-f.now)*v;
            walk(end,d,.5*d);
        }
        for(int j=0;j<islands;++j)dist[j]=std::sqrt(dist[j]);
        r[0]=f.pos.real();r[1]=f.pos.imag();r[2]=f.clip;
        r[3]=std::arg(c0);r[4]=std::arg(air);r[5]=(finish-CALLS[2])*60.;
    }
    return 0;
}
