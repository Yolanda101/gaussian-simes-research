// Reuses the verified G and correlation derivative enclosures.
#define main other_certificate_main
#include "equicorrelation.cpp"
#undef main

int main(){
    struct Box { I alpha, rho; };
    I levels(1./262144,1./1024);
    std::vector<Box> pending={{levels,I(-13./32,-1./16)},{levels,I(-1./16,0)}};
    unsigned long visited=0, leaves=0;
    double smallest=INFINITY, largest=-INFINITY;
    while(!pending.empty()){
        auto [a,r]=pending.back();pending.pop_back();++visited;
        D g=evaluate(a,r);
        if(r.h<=-1./16 && g.v.l>0){++leaves;smallest=min(smallest,g.v.l);continue;}
        if(r.l>=-1./16 && g.d.h<0){++leaves;largest=max(largest,g.d.h);continue;}
        if((a.h-a.l)/a.l<1e-10 || r.h-r.l<1e-10)
            throw std::runtime_error("unresolved cell");
        // The split direction affects speed but neither bound nor coverage.
        if(0.15*(a.h-a.l)/a.l>=r.h-r.l){
            double m=(a.l+a.h)/2;
            pending.push_back({I(a.l,m),r});pending.push_back({I(m,a.h),r});
        } else {
            double m=(r.l+r.h)/2;
            pending.push_back({a,I(r.l,m)});pending.push_back({a,I(m,r.h)});
        }
    }
    std::printf("low strip: %lu leaves, %lu visits, min G lower %.9g, max G_r upper %.9g\n",
                leaves,visited,smallest,largest);
    // Direct checks for the scalar bounds in the tail proof.
    I x=I(23)/I(5), y=sq(x), one(1), h=I(1048)/I(1000);
    I rr=I(904)/I(1000), norm=invsqrttwopi;
    auto ex=[](I a){return I(mpfun(a.l,0).l,mpfun(a.h,0).h);};
    auto check=[](bool b){if(!b)throw std::runtime_error("scalar inequality");};
    I mills=I(2)*norm*x/(one+y)*ex(-y/I(2));
    check(mills.l>1./262144);
    I lower=I(1)/(I(6)*(one+I(11)/(I(10)*y)))*norm*ex(-I(42)/I(100))*(one-ex(-I(2)))*I(2)*norm/(one+one/y);
    check(lower.l>(I(24)/I(1000)).h);
    I bound=I(17)/I(10)/rt(rr)*I(9)*(I(2)*norm)*(I(2)*norm)*(I(2)*norm)*h*h*h*
            (one+I(3)*h/y+I(3)*sq(h)/sq(y))*ex(I(3)/I(2));
    check(bound.h<52);
    check((I(175)/I(2)*x*y*ex(-I(46)/I(100)*y)).h<1);
    check((I(52)/(I(24)/I(1000))*x*ex(-y/I(2))).h<1);
    std::puts("five tail constant bounds verified");
}
