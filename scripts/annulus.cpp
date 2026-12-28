// Independent all-integer interval check of the intermediate region in OUTER.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

#ifdef NDEBUG
#error This checker requires assertions.
#endif
using I = std::int64_t;
using Wide = __int128;
constexpr I unit = I(1)<<52;
constexpr I cost_scale = 1<<24;
constexpr Wide weight = Wide(1)<<66;
constexpr Wide limit = 1298*weight/1000;
struct Range { I lo,hi; };
struct Box { Range b,g,w; };
struct Radial {
    I r,u,u2,constant,cubic,curve_lo,curve_hi,area;
    Wide divisor;
};
std::array<Radial,1<<17> cells;
inline I mul(I a,I b){return I((Wide(a)*b)>>52);}

void build(int node,I x,I y) {
    I low=x*x*x, high=y*y*y;
    I r=high-low,u=low+high,u2=mul(u,u);
    Wide square=Wide(y)*y;
    cells[node]={r,u,u2,mul(u2,u2),4*mul(u2,u),
                 6*u2-4*mul(u,r),6*u2+4*mul(u,r)+mul(r,r),
                 y*y-x*x,4*square*square};
    if (y-x>3){
        I mid=(x+y)/2;
        build(2*node,x,mid);
        build(2*node+1,mid,y);
    }
}

// Lower bound on sign * Q. X = u+e, |e|<=r.
// Q(X)=Q(u)+Q'(u)e+(6u^2+b+4ue+e^2)e^2.
template<int sign> I separate(const Radial& c,I b,I g,I w) {
    I center=c.constant+mul(b,c.u2)+mul(g,c.u)-w;
    I linear=std::abs(c.cubic+2*mul(b,c.u)+g);
    I curvature=sign>0 ? c.curve_lo+b : -c.curve_hi-b;
    return sign*center+mul(c.r,-linear+mul(c.r,std::min(I(0),curvature)))-128;
}

I eighth, mass, calls=0, leaves=0;
Wide maximum=0;
Wide radial(int node,const Box& f,int depth,Wide cutoff){
    ++calls;
    const auto& c=cells[node];
    I distance=separate<1>(c,f.b.lo,f.g.lo,f.w.hi);
    bool negative=false;
    if (distance<=0) {
        distance=separate<-1>(c,f.b.hi,f.g.hi,f.w.lo);
        negative=distance>0;
    }
    I t=distance<=0 ? 0 : I(std::min(Wide(1)<<25,Wide(distance)*eighth/c.divisor));
    I denom=(I(200)<<28)+(negative?36:60)*(t<<14)+(negative?28:23)*t*t;
    I upper=((I(190)<<28)*cost_scale-1)/denom+1;
    if(negative) upper=std::min(upper,cost_scale/2);
    Wide amount=Wide(c.area)*mass*upper;
    if (!depth || amount<=cutoff) return amount;
    return radial(2*node,f,depth-1,cutoff)+radial(2*node+1,f,depth-1,cutoff);
}

Wide integrate(const Box& f,int depth) {
    Wide cutoff=weight/(depth==7?200:2500);
    Wide value=radial(1,f,depth,cutoff);
    if(value>=limit) return value;
    return value+radial(1,{f.b,{-f.g.hi,-f.g.lo},f.w},depth,cutoff);
}

void verify(Box f,int depth) {
    Wide amount=integrate(f,7);
    if(amount>=limit && amount<limit+weight*mass/1280) amount=integrate(f,12);
    if(amount>=limit && (amount<133*weight/100 || depth<10)) amount=integrate(f,16);
    if(amount<limit) {
        maximum=std::max(maximum,amount);
        ++leaves;
        return;
    }
    assert(depth>0);
    I db=4*(f.b.hi-f.b.lo),dg=5*(f.g.hi-f.g.lo),dw=10*(f.w.hi-f.w.lo);
    Range Box::* axis= dw>std::max(db,dg) ? &Box::w : dg>db ? &Box::g : &Box::b;
    Box right=f;
    Range &a=f.*axis,&b=right.*axis;
    assert((a.hi+a.lo)%2==0);
    a.hi=b.lo=(a.lo+a.hi)/2;
    assert(a.lo<a.hi && b.lo<b.hi);
    verify(f,depth-1);
    verify(right,depth-1);
}

int main(){
    static_assert((I(-3)>>1)==-2);
    build(1,0,3<<16);
    for(I j=24;j<=80;++j){
        eighth=j*j*j*j*j*j*j*j;
        mass=(j+1)*(j+1);
        for(int face=0;face<4;++face){
            Box f{{-unit,unit},{0,unit},{0,unit}};
            if(face==0) f.b={-unit,-unit};
            if(face==1) f.b={unit,unit};
            if(face==2) f.g={unit,unit};
            if(face==3) f.w={unit,unit};
            verify(f,48);
        }
    }
    assert(maximum<limit);
    std::printf("Boxes %lld, radial intervals %lld, max upper rounded up to 1e-12 units %lld\n",
      (long long)leaves,(long long)calls,(long long)((maximum*1000000000000LL+weight-1)/weight));
}
