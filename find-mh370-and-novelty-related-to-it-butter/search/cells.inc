// Analytic line-of-sight threshold on a bilinear bed. Within each native cell,
// the elevation along a ray is quadratic in its common fractional coordinate.
// Maximise (bed(t)-target)/t at cell boundaries and internal stationary points.
static double clearance(const Map& bed,double x,double y,double at,double vx,double vy){
    double xx=x*bed.idx, yy=y*bed.idy, dx=vx*bed.idx, dy=vy*bed.idy;
    int i=int(std::floor(yy)),j=int(std::floor(xx));
    int sx=dx>=0?1:-1,sy=dy>=0?1:-1;
    double best=-1.e12,t0=0.;
    for(int n=0;n<60;n++){
        double tx=dx==0?2.:(j+(sx>0)-xx)/dx;
        double ty=dy==0?2.:(i+(sy>0)-yy)/dy;
        double t1=min(1.,min(tx,ty));
        if(t1>t0){
            const float* p=bed.data+i*bed.n+j;
            const double r=p[0],s=p[1],t=p[bed.n],u=p[bed.n+1];
            if(!std::isfinite(r+s+t+u))return NAN;
            double a=xx-j,b=yy-i,k=r-s-t+u;
            double v0=(r-at)+(s-r)*a+(t-r)*b+k*a*b;
            double v1=(s-r)*dx+(t-r)*dy+k*(a*dy+b*dx);
            double v2=k*dx*dy;
            auto update=[&](double f){best=max(best,v0/f+v1+v2*f);};
            update(t1);
            if(v2<0. && v0<0.){
                double s0=std::sqrt(v0/v2);
                if(s0>t0 && s0<t1)update(s0);
            }
        }
        if(t1>=1.)return best;
        if(tx<=ty)j+=sx;
        if(ty<=tx)i+=sy;
        t0=t1;
    }
    return NAN;
}
