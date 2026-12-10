#include "channel_split.h"
#include "regen.h"
#include <math.h>

#define CS_MAX_BRANCHES 128
static const double pi=3.1415926535897932384626433832795;
static bool valid(const CsBranch *b,size_t n,CsFluid f,const CsFlow *out) {
    if(!b || !out || n==0 || n>CS_MAX_BRANCHES || !isfinite(f.density_kg_m3) ||
       !isfinite(f.viscosity_pa_s) || f.density_kg_m3<=0 || f.viscosity_pa_s<=0) return false;
    for(size_t i=0;i<n;i++) if(!isfinite(b[i].diameter_m) || b[i].diameter_m<=0 ||
       !isfinite(b[i].length_m) || b[i].length_m<=0 || !isfinite(b[i].roughness_m) ||
       b[i].roughness_m<0 || b[i].roughness_m/b[i].diameter_m>0.05 ||
       !isfinite(b[i].minor_loss_k) || b[i].minor_loss_k<0) return false;
    return true;
}
static double loss(CsBranch b,CsFluid f,double v) {
    if(v==0) return 0;
    double re=f.density_kg_m3*v*b.diameter_m/f.viscosity_pa_s;
    double friction=rg_friction(re,b.roughness_m/b.diameter_m);
    return (friction*b.length_m/b.diameter_m+b.minor_loss_k)*f.density_kg_m3*v*v/2;
}
bool cs_at_pressure(const CsBranch *b,size_t n,CsFluid f,double dp,CsFlow *out) {
    if(!valid(b,n,f,out) || !isfinite(dp) || dp<0) return false;
    for(size_t i=0;i<n;i++) {
        if(dp==0) { out[i]=(CsFlow){0,0}; continue; }
        double lo=0,hi=1e-6,p=loss(b[i],f,hi);
        int k=0;
        while(isfinite(p) && p<dp && k++<100) { hi*=2; p=loss(b[i],f,hi); }
        if(!isfinite(p) || p<dp) return false;
        for(k=0;k<100;k++) {
            double mid=(lo+hi)/2, pm=loss(b[i],f,mid);
            if(!isfinite(pm)) return false;
            if(pm<dp) lo=mid; else hi=mid;
        }
        double v=(lo+hi)/2;
        out[i]=(CsFlow){v*pi*b[i].diameter_m*b[i].diameter_m/4,
                        f.density_kg_m3*v*b[i].diameter_m/f.viscosity_pa_s};
        if(!isfinite(out[i].volume_m3_s) || !isfinite(out[i].reynolds)) return false;
    }
    return true;
}
static double sum_flow(const CsFlow *out,size_t n) {
    double q=0;
    for(size_t i=0;i<n;i++) q+=out[i].volume_m3_s;
    return q;
}
bool cs_at_total_flow(const CsBranch *b,size_t n,CsFluid f,double q,double *dp,CsFlow *out) {
    if(!dp || !valid(b,n,f,out) || !isfinite(q) || q<0) return false;
    if(q==0) { *dp=0; return cs_at_pressure(b,n,f,0,out); }
    double lo=0,hi=1;
    for(int k=0;;k++) {
        if(k>100 || !cs_at_pressure(b,n,f,hi,out)) return false;
        if(sum_flow(out,n)>=q) break;
        hi*=2;
    }
    for(int k=0;k<100;k++) {
        double mid=(lo+hi)/2;
        if(!cs_at_pressure(b,n,f,mid,out)) return false;
        if(sum_flow(out,n)<q) lo=mid; else hi=mid;
    }
    *dp=(lo+hi)/2;
    return cs_at_pressure(b,n,f,*dp,out);
}
