#include "final_leg.cpp"
// Azimuth of clearest sky from Howland. Positive means aircraft
// in that half-plane. Use the input track angle for the left-side test.
constexpr int N=4, Stride=OUT+N*2+2;
const double deg=std::acos(-1.)/180.;
const C pole[N]={C(0.,1.),std::polar(1.,deg*158.),std::polar(1.,deg*138.),std::polar(1.,deg*178.)};
struct Craft : public Flight {
    double d[2*N+2];
    explicit Craft(C p): Flight(p){std::fill_n(d,2*N+2,1.e9);}
    static double dot(C a,C b){return (a*std::conj(b)).real();}
    void move(double end,C delta) {
        C next=pos+delta;
        const double norm2=std::max(1.e-20,std::norm(delta));
        double t=std::clamp(-dot(pos,delta)/norm2,0.,1.);
        C near=pos+t*delta;
        double dist=std::norm(near);
        if(dist<=25.*25.){
            for(int j=0;j<N;++j){
                double x=dot(pole[j],pos),y=dot(pole[j],next);
                int side=dot(pole[j],near)>=0;
                d[j*2+side]=std::min(d[j*2+side],dist);
                if((x<0.)!=(y<0.)){
                    C cut=pos+(x/(x-y))*delta;
                    d[j*2+1-side]=std::min(d[j*2+1-side],std::norm(cut));
                }
            }
            // In s,b coordinates (right-handed bearings, clockwise),
            // Howland lies left of a forward track if its b is negative
            // in a frame whose first axis coincides with the motion.
            int left=(pos.imag()*delta.real()-pos.real()*delta.imag()>=0);
            d[2*N+left]=std::min(d[2*N+left],dist);
        }
        Flight::move(end,delta);
    }
    void write(double* p)const{for(int j=0;j<2*N+2;++j)p[j]=std::sqrt(d[j]);}
};

#define WITH_WATCH
#include "steering.cpp"
