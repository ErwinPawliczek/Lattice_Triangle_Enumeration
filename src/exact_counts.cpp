// Independent direct evaluation of the Paper 1 occurrence master identity.
// Build: make build
// Run: build/exact_counts > data/exact_counts.csv; build/exact_counts --self-test
// n is the number of points on each side, not the maximum coordinate.
#include <algorithm>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <string>
#include <numeric>
#include <stdexcept>
using I = std::int64_t;
using W = __int128_t;
struct Angle { int p,q; const char* C; };
constexpr Angle angles[] = {{1,1,"1.010057268928804"},{0,1,"0.834629500707480"},{-1,1,"0.624157134003228"},{7,9,"0.375527407368832"},{-3,11,"0.276246314395086"}};
I span(I a,I b) {return std::max({I(0),a,b})-std::min({I(0),a,b});}
W count(int n, int p, int q) {
    W total=0;
    // Exactly one representative of each orbit under simultaneous quarter turns.
    for(int a=1;a<n;++a) for(int b=0;b<n;++b) {
        if(std::gcd(a,b)!=1) continue;
        I c=I(p)*a-I(q)*b, d=I(q)*a+I(p)*b;
        I g=std::gcd(c,d); c/=g; d/=g;
        I smax=(n-1)/std::max(I(a),I(b));
        I tmax=(n-1)/std::max(std::abs(c),std::abs(d));
        for(I s=1;s<=smax;++s) for(I t=1;t<=tmax;++t) {
            I w=span(s*a,t*c), h=span(s*b,t*d);
            if(w<n && h<n) total+=W(n-w)*(n-h);
        }
    }
    return 4*total;
}
// Independent oracle: enumerate all unordered triples of actual grid points,
// test the angle at each vertex by signed dot product and absolute determinant.
W oracle(int n,int p,int q) {
    W total=0;
    for(int i=0;i<n*n;++i) for(int j=i+1;j<n*n;++j) for(int k=j+1;k<n*n;++k) {
        int v[]={i,j,k};
        for(int m=0;m<3;++m) {
            int a=v[m], b=v[(m+1)%3], c=v[(m+2)%3];
            I ux=b%n-a%n,uy=b/n-a/n,vx=c%n-a%n,vy=c/n-a/n;
            I det=std::abs(ux*vy-uy*vx),dot=ux*vx+uy*vy;
            if(det>0 && p*det==q*dot) ++total;
        }
    }
    return total;
}
void print(W x) { if(x>=10)print(x/10); std::cout<<char('0'+int(x%10)); }
int main(int argc, char** argv) {
    if (argc > 2 || (argc == 2 && std::string(argv[1]) != "--self-test")) {
        std::cerr << "usage: exact_counts [--self-test]\n"; return 2;
    }
    for(auto a:angles) for(int n=2;n<=8;++n) {
        if(count(n,a.p,a.q)!=oracle(n,a.p,a.q)) throw std::runtime_error("oracle mismatch");
    }
    std::cerr<<"Passed 35 independent unordered-triple oracle comparisons (5 angles, n=2..8).\n";
    if (argc == 2) return 0;
    std::cout<<"p,q,n,occurrences,C_reference_decimal\n";
    for(auto a:angles) for(int n=16;n<=2048;n*=2) {
        std::cout<<a.p<<','<<a.q<<','<<n<<','; print(count(n,a.p,a.q));
        std::cout<<','<<a.C<<'\n';
    }
}
