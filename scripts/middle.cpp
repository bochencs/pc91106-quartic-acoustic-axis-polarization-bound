// Cover (3/2)^3 <= L <= 128. The rounding allowance is proved in OUTER.md.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <limits>
using namespace std;

static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits == 53);
#ifdef NDEBUG
#error Run the certificate with assertions enabled
#endif

struct Range { double lo, hi; };
struct Box { Range b,g,w; };

double scale8, mass;
long long calls, leaves;
double worst;
double sq(double v) { return v*v; }
double cub(double v) { return v*v*v; }
double fourth(double v) { return sq(sq(v)); }

double radial(double x, double y, const Box& f, double tolerance, int depth) {
    ++calls;
    double lo=cub(x), hi=cub(y), r=(hi-lo)*.5, u=(hi+lo)*.5;
    auto range=[&](double b, double g, double w, double side) {
        double variation=r*(abs(4*cub(u)+2*b*u+g)+r*(abs(6*sq(u)+b)+r*(4*u+r)));
        return fourth(u)+b*sq(u)+g*u-w+side*(variation+1e-10);
    };
    double a=range(f.b.lo, f.g.lo, f.w.hi, -1);
    double b=range(f.b.hi, f.g.hi, f.w.lo, 1);
    double cost;
    if (a > 0) {
        double t=a*scale8/fourth(y);
        cost=.95/(1+.30*t+.115*t*t);
    } else if (b < 0) {
        double t=-b*scale8/fourth(y);
        cost=min(.5,.95/(1+.18*t+.14*t*t));
    } else {
        cost=.95;
    }
    double value=(sq(y)-sq(x))*mass*cost;
    if (depth==0 || value<tolerance) return value;
    double m=(x+y)*.5;
    return radial(x,m,f,tolerance,depth-1)+radial(m,y,f,tolerance,depth-1);
}

double total(const Box& f, int depth) {
    double value=0;
    for (int sign : {1,-1}) {
        auto a=f;
        if (sign<0) a.g=Range{-f.g.hi,-f.g.lo};
        value+=radial(0,1.5,a,depth>8 ? .0004 : .005,depth);
        if (value>1.296) return value; // Reject this test.
    }
    return value;
}

void verify(Box f, int depth) {
    double result=total(f,7);
    if (result>=1.296 && result<1.296+mass*.2) result=total(f,12);
    if (result>=1.296 && (result<1.325 || depth<10)) result=total(f,16);
    if (result<1.296) {
        worst=max(result,worst);
        ++leaves;
        return;
    }
    assert(depth>0);
    auto a=f;
    double db=.4*(f.b.hi-f.b.lo), dg=.5*(f.g.hi-f.g.lo), dw=f.w.hi-f.w.lo;
    int k=dw>max(db,dg) ? 2 : (dg>db ? 1 : 0);
    Range& r=k==0 ? f.b : (k==1 ? f.g : f.w);
    Range& s=k==0 ? a.b : (k==1 ? a.g : a.w);
    r.hi=s.lo=(r.lo+r.hi)/2;
    assert(r.lo<r.hi && s.lo<s.hi);
    verify(f,depth-1);
    verify(a,depth-1);
}

int main() {
    for (int j=24; j<81; ++j) {
        scale8=fourth(sq(j/16.));
        mass=sq((j+1)/16.);
        for (int side : {0,1,2,3}) {
            Box f{{-1,1},{0,1},{0,1}};
            if (side==0) f.b=Range{-1,-1};
            if (side==1) f.b=Range{1,1};
            if (side==2) f.g=Range{1,1};
            if (side==3) f.w=Range{1,1};
            verify(f,48);
        }
    }
    printf("Annular boxes %lld, radial calls %lld, maximum upper sum %.12f\n",leaves,calls,worst);
}
