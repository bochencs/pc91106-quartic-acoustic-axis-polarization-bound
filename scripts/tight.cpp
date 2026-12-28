// Integer-only check of the compact region, starting with the K1 table.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>

#ifdef NDEBUG
#error This checker requires assertions.
#endif

using I = std::int64_t;
using W = __int128;
constexpr I N=I(1)<<32;
constexpr W scale=W(N)*N*1000000;
constexpr W target=3877*scale/1000;
W magnitude(W a){return a>=0?a:-a;}
W fourth(W x){return x*x*x*x;}
I sample[42001],prefix[42001],suffix[42001],slope[2101],height[2101],tail[16384];

void data(){
    FILE* f=std::fopen("envelope.txt","r");
    assert(f);
    int t,h,prev=-1;
    while(std::fscanf(f,"%d%d",&t,&h)==2){
        int j=t+12000;
        assert(j>prev && j<=42000 && (prev>=0 || j==0) && h>0 && h<1260000);
        sample[j]=h;
        for(int i=prev+1;i<j;++i) sample[i]=((i-prev)*h+(j-i)*sample[prev]+j-prev-1)/(j-prev);
        prev=j;
    }
    assert(prev==42000 && sample[27000]>6667);
    std::fclose(f);
    I left=468000,right=6667;
    for(int j=0;j<=42000;++j){
        prefix[j]=left=std::max(left,sample[j]);
        suffix[42000-j]=right=std::max(right,sample[42000-j]);
    }
    for(int i=1;i<2100;++i){
        I a=sample[i*20-20],b=sample[i*20],c=sample[i*20+20],d=a+c-2*b;
        assert(d<=80);
        height[i]=(b+40)*N+(N/8)*d;
        slope[i]=25*(c-a);
        for(int j=-10;j<=10;++j)
            assert(800*(b+40)+20*j*(c-a)+(j*j+100)*d>=800*(sample[20*i+j]+1));
    }
    I p=870000;
    for(int j=1024;j<16384;++j){
        while(fourth(p-1)*j>=fourth(870000)) --p;
        assert(fourth(p)*j>=fourth(870000));
        tail[j]=p;
    }
}

W simple(W lo,W hi){
    if(hi<=-12*N){
        W y=-hi;
        int e=-2;
        while((y>>(32+4*e))>=16384) ++e;
        int j=int(y>>(32+4*e));
        assert(1024<=j && j<16384 && e<=16);
        return W(tail[j])<<(32-e);
    }
    if(lo>=15*N) return (W(6000000)*N*N*N-1)/(lo*lo)+1;
    if(hi<0) return W(prefix[12000-(-hi*1000/N)])*N;
    return W(suffix[12000+(lo*1000>>32)])*N; // only used with lo >= -12*N
}

struct Range{I lo,hi;};
struct Box{Range b,g,w;};
struct Cell {
    I l2,h2,l8,h8,l1,h1,avg8,avg2,avg1;
    W l4,h4,avg4;
};
Cell grid[5][8192];

void mesh(){
    for(int k=5;k<=13;k+=2) {
        I m=1<<(k+1);
        for(I i=1;i<(1<<k);++i){
            W x=5*i,y=x+5,p=x*x,q=y*y;
            W denom=fourth(W(m)*m);
            auto& c=grid[(k-5)/2][i];
            c.l2=I(p*(N/(m*m))); c.h2=I(q*(N/(m*m)));
            c.l8=I(fourth(p)/(denom/N)); c.h8=I(fourth(q)/(denom/N));
            c.l1=I(W(N)*m/y); c.h1=I(W(N)*m/x);
            c.l4=W(N)*fourth(m)/fourth(y); c.h4=W(N)*fourth(m)/fourth(x);
            c.avg8=I((fourth(p)+fourth(q)+p*q*(p*p+p*q+q*q))/(5*(denom/N)));
            c.avg2=(c.l2+c.h2)/2;
            c.avg1=I(2*W(N)*m/(x+y)); c.avg4=W(N)*fourth(m)/(p*q);
        }
    }
}

I boxes=0,calls=0;
W maximum=0;
W integrate(const Box& f,int k){
    ++calls;
    W value=W(2520000)*N*grid[(k-5)/2][1].l2;
    W cb=0,cg=0,cw=0;
    I b=(f.b.hi+f.b.lo)/2,g=(f.g.hi+f.g.lo)/2,w=(f.w.hi+f.w.lo)/2;
    I db=f.b.hi-b,dg=f.g.hi-g,dw=f.w.hi-w;
    assert(2*db==f.b.hi-f.b.lo && 2*dg==f.g.hi-f.g.lo && 2*dw==f.w.hi-f.w.lo);
    for(int j=1;j<(1<<k);++j){
        const auto& c=grid[(k-5)/2][j];
        I area=c.h2-c.l2;
        W low=W(c.l8)*N+W(f.b.lo)*(f.b.lo<0?c.h2:c.l2)-f.w.hi*(c.h4+1);
        W high=W(c.h8+1)*N+W(f.b.hi)*(f.b.hi<0?c.l2:c.h2)-f.w.lo*c.l4;
        for(int s:{-1,1}){
            W lo=(low+(s>0? W(f.g.lo)*c.l1:-W(f.g.hi)*(c.h1+1)))>>32;
            W hi=1+((high+(s>0? W(f.g.hi)*(c.h1+1):-W(f.g.lo)*c.l1))>>32);
            assert(lo<=hi);
            W bound= lo< -12*N && hi>=0 ? W(1260000)*N : simple(lo,hi);
            if(lo>=-11*N && hi<=29*N && hi-lo<3*N){
                int i=int((600*N+N/2+25*(lo+hi))>>32);
                assert(1<=i && i<2100);
                I center=(i-600)*N/50;
                W dev=1+std::max(magnitude(lo-center),magnitude(hi-center));
                W mean=c.avg8+((W(b)*c.avg2+s*W(g)*c.avg1-w*c.avg4)>>32);
                W v=slope[i];
                W h=height[i]+1+(100000*dev*dev>>32)+v*(mean-center)+340*magnitude(v);
                W hb=v*(W(db)*c.avg2>>32);
                W hg=s*v*(W(dg)*c.avg1>>32);
                W hw=-v*(W(dw)*c.avg4>>32);
                if(h+magnitude(hb)+magnitude(hg)+magnitude(hw)<bound){
                    cb+=area*hb; cg+=area*hg; cw+=area*hw;
                    bound=h;
                }
            }
            value+=area*bound;
        }
        if(value>=5*scale) return 5*scale;
    }
    return value+magnitude(cb)+magnitude(cg)+magnitude(cw);
}

void verify(Box f,int depth){
    if(f.b.lo>=-63*N/16 && f.b.hi<=-49*N/16 && f.g.hi<=11*N/64 && f.w.hi<=19*N/2048) return;
    I db=f.b.hi-f.b.lo,dg=f.g.hi-f.g.lo,dw=f.w.hi-f.w.lo;
    for(int k=5;k<=13;k+=2){
        W r=integrate(f,k);
        if(r<target){
            ++boxes;
            maximum=std::max(maximum,r);
            return;
        }
        I gap=24*(N>>k)-db-dg;
        if(gap<=0 || W(gap)*gap*(f.w.hi+N/500)<W(dw)*dw*N) break;
    }
    assert(depth>0);
    I d=std::max(db,dg);
    Range Box::* axis=4*W(dw)*dw*N>W(d)*d*(f.w.hi+N/1000) ? &Box::w : dg>db ? &Box::g : &Box::b;
    Box second=f;
    Range &l=f.*axis,&r=second.*axis;
    assert((l.lo+l.hi)%2==0);
    l.hi=r.lo=(l.lo+l.hi)/2;
    assert(l.lo<l.hi && r.lo<r.hi);
    verify(f,depth-1);
    verify(second,depth-1);
}
int main(){
    static_assert((I(-3)>>1)==-2);
    data();
    mesh();
    for(I i=-12;i<12;++i) verify({{i*N,(i+1)*N},{0,64*N},{0,256*N}},72);
    assert(maximum<target);
    std::printf("Boxes %lld, partitions %lld, max upper in 1e-12 units %lld\n",
        (long long)boxes,(long long)calls,(long long)((maximum*1000000000000LL+scale-1)/scale));
}
