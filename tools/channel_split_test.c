/* Independent Poiseuille checks plus conservation and failure checks.
 * Criteria fixed before the first run (2026-10-08), written out in src/lab/propulsion/README.md. */
#include "../src/lab/propulsion/channel_split.h"
#include <math.h>
#include <stdio.h>
static int failures=0;
#define CHECK(x) do { if(!(x)) { fprintf(stderr,"FAIL line %d: %s\n",__LINE__,#x); failures++; } } while(0)
static int close_rel(double x,double ref) { return isfinite(x) && fabs(x/ref-1)<=1e-9; }
int main(void) {
    CsFluid f={1000,.001};
    CsBranch b[3]={{.001,1,0,0},{.002,1,0,0},{.001,1,0,0}};
    CsFlow o[3]; double dp=0;
    const double exact=acos(-1.0)*pow(.001,4)*100/(128*.001);
    CHECK(cs_at_pressure(b,2,f,100,o));
    CHECK(close_rel(o[0].volume_m3_s,exact));
    CHECK(close_rel(o[1].volume_m3_s,16*exact));
    CHECK(close_rel(o[0].volume_m3_s/(o[0].volume_m3_s+o[1].volume_m3_s),1.0/17));
    CHECK(cs_at_total_flow(b,2,f,17*exact,&dp,o));
    CHECK(close_rel(dp,100));
    b[1]=b[0];
    CHECK(cs_at_total_flow(b,3,f,3*exact,&dp,o));
    for(int i=0;i<3;i++) CHECK(close_rel(o[i].volume_m3_s,exact));
    CHECK(close_rel(dp,100));
    for(int i=0;i<3;i++) b[i]=(CsBranch){.003,.06,0,0};
    CHECK(cs_at_total_flow(b,3,f,1e-4,&dp,o));
    for(int i=0;i<3;i++) CHECK(close_rel(o[i].volume_m3_s,1e-4/3));
    CHECK(o[0].reynolds>4000);
    b[1].roughness_m=.00003;
    CHECK(cs_at_total_flow(b,3,f,1e-4,&dp,o));
    CHECK(o[1].volume_m3_s<o[0].volume_m3_s);
    CHECK(close_rel(o[0].volume_m3_s+o[1].volume_m3_s+o[2].volume_m3_s,1e-4));
    b[1].roughness_m=0;b[1].minor_loss_k=3;
    CHECK(cs_at_total_flow(b,3,f,1e-4,&dp,o));
    CHECK(o[1].volume_m3_s<o[0].volume_m3_s);
    CHECK(cs_at_pressure(b,3,f,0,o));
    CHECK(o[0].volume_m3_s==0 && o[2].reynolds==0);
    CHECK(!cs_at_pressure(b,0,f,1,o)); CHECK(!cs_at_pressure(b,129,f,1,o));
    CHECK(!cs_at_pressure(NULL,3,f,1,o)); CHECK(!cs_at_pressure(b,3,f,1,NULL));
    CHECK(!cs_at_pressure(b,3,(CsFluid){NAN,.001},1,o));
    CHECK(!cs_at_pressure(b,3,(CsFluid){1000,-1},1,o));
    CHECK(!cs_at_pressure(b,3,f,-1,o)); CHECK(!cs_at_pressure(b,3,f,INFINITY,o));
    CHECK(!cs_at_total_flow(b,3,f,-1,&dp,o)); CHECK(!cs_at_total_flow(b,3,f,1,NULL,o));
    b[0].diameter_m=0; CHECK(!cs_at_pressure(b,3,f,1,o));
    b[0].diameter_m=.003;b[0].length_m=-1;CHECK(!cs_at_pressure(b,3,f,1,o));
    b[0].length_m=.06;b[0].roughness_m=1;CHECK(!cs_at_pressure(b,3,f,1,o));
    printf("parallel channel verification: %d failures\n",failures);
    return failures!=0;
}
