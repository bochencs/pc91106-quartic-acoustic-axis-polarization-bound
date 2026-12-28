// Verify the compact parameter range. Compile without fast math or contraction.
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
using namespace std;

static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits == 53);
static_assert(numeric_limits<int>::digits >= 31);
#ifdef NDEBUG
#error Run the certificate with assertions enabled
#endif

double up(double x)   { return nextafter(x, INFINITY); }
double down(double x) { return nextafter(x, -INFINITY); }

struct Range {
    double lo, hi;
    Range(double a = 0) : lo(a), hi(a) {}
    Range(double a, double b) : lo(a), hi(b) {}

    Range center() const { return {down((lo+hi)/2), up((lo+hi)/2)}; }
    Range radius() const { return {down((hi-lo)/2), up((hi-lo)/2)}; }
    double magnitude() const { return max(abs(lo), abs(hi)); }
};
Range operator+(Range a, Range b) { return {down(a.lo+b.lo), up(a.hi+b.hi)}; }
Range operator-(Range a, Range b) { return {down(a.lo-b.hi), up(a.hi-b.lo)}; }
Range operator*(Range a, Range b) {
    double x = a.lo*b.lo, y = a.lo*b.hi, z = a.hi*b.lo, w = a.hi*b.hi;
    return {down(min({x,y,z,w})), up(max({x,y,z,w}))};
}
Range operator/(Range a, Range b) {
    assert(b.lo > 0);
    return a * Range(down(1/b.hi), up(1/b.lo));
}

struct Box { Range b, g, w; };
long long calls, leaves;
double worst;
constexpr int centers = 2101;
int values[42001];
Range height[centers], slope[centers];
double direct[42001];

// Each cell uses a C^1 quadratic interpolant of the raised coarse samples.
void build() {
    FILE *f = fopen("envelope.txt", "r");
    assert(f);
    int last = -1, t, y;
    while (fscanf(f, "%d%d", &t, &y) == 2) {
        int j = t+12000;
        assert(j > last && j <= 42000 && j-last <= 10 && y > 0 && y < 1260000);
        assert(last >= 0 || j == 0);
        values[j] = y;
        for (int i = last+1; i < j; ++i)
            values[i] = ((j-i)*values[last]+(i-last)*y+j-last-1)/(j-last);
        last = j;
    }
    assert(last == 42000);
    fclose(f);
    for (int i = 1; i < centers-1; ++i) {
        int a = values[i*20-20], b = values[i*20], c = values[i*20+20];
        int d = a+c-2*b;
        assert(d <= 80);
        height[i] = Range(8*b+d+8*40)/8000000;
        slope[i] = Range(c-a)/40000;
        for (int j = -10; j <= 10; ++j) {
            long long p = 800LL*(b+40)+20LL*j*(c-a)+(j*j+100LL)*d;
            assert(p >= 800LL*(values[20*i+j]+1));
        }
    }
    int top = int(max_element(values, values+42001)-values);
    assert(10505 < top && top < 10525 && values[27000] > 6667);
    for (int i = 0; i <= top; ++i)
        direct[i] = max(i ? direct[i-1] : 0., up(values[i]/1e6));
    for (int i = 42000; i >= top; --i)
        direct[i] = max(i < 42000 ? direct[i+1] : 0., up(values[i]/1e6));
}

double major(Range t) {
    if (t.hi <= -12) return up(up(.87)/down(sqrt(down(sqrt(-t.hi)))));
    if (t.lo >= 15) return up(6/down(t.lo*t.lo));
    if (t.hi < -1.5) {
        int j = int(12002+t.hi*1000);
        assert(j <= 10505 && j >= 0 && up(1000*t.hi) <= j-12000);
        return max(up(.468), direct[j]);
    }
    if (t.lo > -1.47) {
        int j = int(11998+t.lo*1000);
        assert(j >= 10525 && j < 27000 && down(1000*t.lo) >= j-12000);
        return direct[j];
    }
    return up(1.26);
}

// Moments on x <= v <= y with measure 2v dv. The first cell uses 1.26 directly.
struct Cell {
    Range v, s, leading, area, mean8, mean2, inverse, inverse4;
};
Cell grid[5][8192];
void mesh() {
    for (int k = 5; k <= 13; k += 2) {
        int n = 1<<k;
        for (int i = 1; i < n; ++i) {
            double x = 2.5*i/n, y = 2.5*(i+1)/n;
            Range v(x,y), s = v*v;
            Range l = x*x, r = y*y;  // Exact dyadics, at most 32 significant bits.
            Range mean8 = (l*l*l*l+r*r*r*r+l*r*(l*l+r*r+l*r))/5;
            grid[(k-5)/2][i] = Cell{v,s,s*s*s*s,r-l,mean8,(l+r)/2,2/Range(x+y),1/(l*r)};
        }
    }
}

double total(const Box& f, int k) {
    ++calls;
    int n = 1<<k;
    Range value = Range(252)/100*(2.5/n)*(2.5/n);
    Range mb, mg, mw;
    Range bm=f.b.center(), gm=f.g.center(), wm=f.w.center();
    Range bd=f.b.radius(), gd=f.g.radius(), wd=f.w.radius();
    for (int i = 1; i < n; ++i) {
        const auto& c = grid[(k-5)/2][i];
        Range core = c.leading+f.b*c.s-f.w/(c.s*c.s);
        for (int sign : {1,-1}) {
            Range t = core+sign*f.g/c.v;
            Range bound = major(t);
            if (t.lo >= -11.9 && t.hi <= 29.9 && t.hi-t.lo < 3) {
                int j = int(600.5+25*(t.lo+t.hi));
                assert(1 <= j && j < centers-1);
                Range center = Range(j-600)/50;
                Range dev = (t-center).magnitude();
                Range sl = slope[j];
                Range estimate = height[j]+dev*dev/10+
                    sl*(c.mean8+bm*c.mean2+sign*gm*c.inverse-wm*c.inverse4-center);
                // Select either valid bound. Keep the affine coefficients for the whole sum.
                if (estimate.hi+sl.magnitude()*(bd.hi*c.mean2.hi+
                    gd.hi*c.inverse.hi+wd.hi*c.inverse4.hi) < bound.hi) {
                    bound = estimate;
                    mb = mb+c.area*sl*bd*c.mean2;
                    mg = mg+c.area*sl*sign*gd*c.inverse;
                    mw = mw-c.area*sl*wd*c.inverse4;
                }
            }
            value = value+c.area*bound;
        }
        if (value.hi > 5) return 6; // Request a finer test only.
    }
    return (value+mb.magnitude()+mg.magnitude()+mw.magnitude()).hi;
}

void verify(Box f, int depth) {
    if (f.b.lo >= -3.9375 && f.b.hi <= -3.0625 &&
        f.g.hi <= .171875 && f.w.hi <= 19./2048) return;
    double db=f.b.hi-f.b.lo, dg=f.g.hi-f.g.lo, dw=f.w.hi-f.w.lo;
    double score = dw/sqrt(.002+f.w.hi)+dg+db;
    for (int k=5; k<=13; k+=2) {
        double result = total(f,k);
        if (result < down(3.877)) {
            worst=max(result,worst);
            ++leaves;
            return;
        }
        if (score > 24./(1<<k)) break;
    }
    assert(depth > 0);
    auto a=f;
    dw *= 2/sqrt(.001+f.w.hi);
    int k = dw > max(db,dg) ? 2 : (dg > db ? 1 : 0);
    Range& r = k==0 ? f.b : (k==1 ? f.g : f.w);
    Range& s = k==0 ? a.b : (k==1 ? a.g : a.w);
    r.hi=s.lo=(r.lo+r.hi)/2;
    assert(r.lo < r.hi && s.lo < s.hi);
    verify(f,depth-1);
    verify(a,depth-1);
}

int main() {
    build();
    mesh();
    for (int i=-12; i<12; ++i)
        verify(Box{{double(i),double(i+1)},{0,64},{0,256}},72);
    printf("Compact boxes %lld, tests %lld, maximum upper sum %.12f\n",leaves,calls,worst);
}
