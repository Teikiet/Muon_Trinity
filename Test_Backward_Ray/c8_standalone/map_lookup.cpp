// Shared C++ lookup and plane continuation for the M7 map benchmark.
#include <corsika/modules/cherenkov/CurvedRayTable.hpp>
#include <array>
#include <chrono>
#include <cmath>
#include <memory>
#include <vector>

using namespace corsika::cherenkov;
using Vec = std::array<double, 3>;
constexpr double R = 6371000.0;
constexpr double pi = 3.14159265358979323846;

Vec add(Vec a, Vec b) { return {a[0]+b[0], a[1]+b[1], a[2]+b[2]}; }
Vec mul(double s, Vec a) { return {s*a[0], s*a[1], s*a[2]}; }
double dot(Vec a, Vec b) { return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]; }
double norm(Vec a) { return std::sqrt(dot(a,a)); }
Vec read_vec(const double* x) { return {x[0],x[1],x[2]}; }

struct Sphere {
    Vec pos{}, dir{};
    double length{}, optical{}, tau{};
    int status{0}; // zero means hit; C8 status numbering is preserved
};
struct Tables {
    RefractiveIndexTable index;
    CurvedRayTable c8;
    double radius;
    Tables(const double* alt, const double* logn, int n, double height)
        : index({alt,alt+n}, {logn,logn+n}, R),
          c8(index, R, R+height, 120000-height), radius(R+height) {}
};

int plane(const Sphere& hit, const double* q, const Tables& table, double* out) {
    if (hit.status) return hit.status;
    Vec center=read_vec(q+6), normal=read_vec(q+9);
    double denom=dot(hit.dir,normal);
    if (std::abs(denom)<1e-12) return 20;
    double step=dot(add(center,mul(-1,hit.pos)),normal)/denom;
    Vec pos=add(hit.pos,mul(step,hit.dir));
    if (hit.length+step<=0) return 21;
    for (int j=0;j<3;++j) { out[j]=pos[j]; out[j+3]=hit.dir[j]; }
    out[6]=hit.length+step;
    double n=1+q[13]*(table.index.N(norm(hit.pos))+table.index.N(norm(pos)))/2;
    out[7]=hit.optical+step*n;
    out[8]=hit.tau;
    out[9]=step;
    out[10]=hit.length;
    out[11]=hit.optical;
    return 0;
}

Sphere native_c8(const Tables& t, const double* q) {
    auto v=t.c8.trace(q[0],q[1],q[2],q[3],q[4],q[5],q[12],q[13]);
    return {{v.x,v.y,v.z},{v.dx,v.dy,v.dz},v.geometric_path_m,v.optical_path_m,
            NAN,static_cast<int>(v.status)};
}

Sphere native_m4(const double* q, const double* nodes, const double* values, int n,
                 const double* meta) {
    // Interpolate the stored M4 height row using the same coordinate and stencil
    // as BackwardTable.lookup and DownwardTable.lookup.
    double theta=meta[0]*pi/180, c=std::cos(theta), x=c;
    int branch=static_cast<int>(meta[4]);
    if (branch) {
        double delta=branch==1 ? c-meta[1] : meta[1]-c;
        if (delta<0) return {{},{},0,0,0,23};
        x=std::sqrt(delta);
    }
    if (meta[0]==90 && !branch) x=0;
    if (x<nodes[0] || x>nodes[n-1]) return {{},{},0,0,0,23};
    std::array<double,4> v{};
    if (x==nodes[0] || x==nodes[n-1]) {
        std::copy_n(values+4*(x==nodes[0]?0:n-1),4,v.begin());
    } else {
        int i=std::clamp(int(std::lower_bound(nodes,nodes+n,x)-nodes)-1,0,n-4);
        for (int k=0;k<4;++k) {
            double weight=1;
            for (int m=0;m<4;++m)
                if (k!=m) weight*=(x-nodes[i+m])/(nodes[i+k]-nodes[i+m]);
            for (int m=0;m<4;++m) v[m]+=weight*values[4*(i+k)+m];
        }
    }
    if (!std::all_of(v.begin(),v.end(),[](double a){return std::isfinite(a);}))
        return {{},{},0,0,0,23};
    Vec pos=read_vec(q), dir=read_vec(q+3);
    Vec radial=mul(1/norm(pos),pos), transverse=add(dir,mul(-dot(dir,radial),radial));
    double tnorm=norm(transverse);
    if (tnorm<1e-14) {
        Vec axis=std::abs(radial[0])<0.8 ? Vec{1,0,0} : Vec{0,1,0};
        transverse=add(axis,mul(-dot(axis,radial),radial));
        tnorm=norm(transverse);
    }
    transverse=mul(1/tnorm,transverse);
    Vec rr=add(mul(std::cos(v[0]),radial),mul(std::sin(v[0]),transverse));
    Vec tt=add(mul(-std::sin(v[0]),radial),mul(std::cos(v[0]),transverse));
    double sign=branch ? 1 : -1;
    return {mul(meta[2],rr),add(mul(sign*std::abs(c),rr),mul(std::sin(theta),tt)),
            v[1],v[1]+q[13]/q[12]*(v[2]-v[1]),v[3],0};
}

template<class Lookup>
int timed(const Tables& t, const double* q, double* out, double* ns, int reps, Lookup lookup) {
    using Clock=std::chrono::steady_clock;
    auto hit=lookup();
    int status=plane(hit,q,t,out);
    if (status || reps<1) return status;
    // Observe each result so the timed loop cannot be hoisted away.
    volatile double sink=0;
    auto start=Clock::now();
    for (int i=0;i<reps;++i) {
        asm volatile("" ::: "memory"); // input arrays must be read on every iteration
        auto v=lookup();
        double scratch[12];
        if (!plane(v,q,t,scratch)) sink=sink+scratch[7];
    }
    *ns=std::chrono::duration<double,std::nano>(Clock::now()-start).count()/reps;
    return status;
}

extern "C" {
void* map_build(const double* a,const double* n,int size,double height) {
    auto table=std::make_unique<Tables>(a,n,size,height);
    return table->c8.valid() ? table.release() : nullptr;
}
void map_free(void* t) { delete static_cast<Tables*>(t); }
int map_c8(void* raw,const double* q,double* out,double* ns,int reps) {
    auto& t=*static_cast<Tables*>(raw);
    return timed(t,q,out,ns,reps,[&] {return native_c8(t,q);});
}
int map_c8_sphere(void* raw,const double* q,double* out) {
    auto v=native_c8(*static_cast<Tables*>(raw),q);
    if (v.status) return v.status;
    std::copy(v.pos.begin(),v.pos.end(),out);
    std::copy(v.dir.begin(),v.dir.end(),out+3);
    out[6]=v.length;
    out[7]=v.optical;
    return 0;
}
int map_m4(void* raw,const double* q,const double* nodes,const double* values,int n,
           const double* meta,double* out,double* ns,int reps) {
    auto& t=*static_cast<Tables*>(raw);
    return timed(t,q,out,ns,reps,[&] {return native_m4(q,nodes,values,n,meta);});
}
}
