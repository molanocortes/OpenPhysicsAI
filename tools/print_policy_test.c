/* Rectangular-tunnel roof and floor against analytic planar areas.
 * Criteria fixed before the first run (2026-10-08), written out in src/lab/propulsion/README.md.
 * AMENDED 2026-10-29 after its first run (on the merged propulsion code), recorded: the run measured no roof or floor
 * at all (0 mm^2 both), because patch() took only triangles within 1e-7 m of the planes, while the mesher moves a
 * zero level that falls on its grid points by 1 % of a cell (src/lab/propulsion/sdf.c, "keep the zero level at least
 * 1 % of a cell from every grid point"), 2.5e-6 m at this 0.25 mm spacing, and both planes lie on grid points. patch()
 * now takes the triangles within 1.1 % of a cell of the plane (VOXEL below); the criteria are unchanged. */
#include "../src/lab/propulsion/printcheck.h"
#include <math.h>
#include <stdio.h>

#define VOXEL .00025
static double patch(const SdfMesh *m,const PcReport *r,double height,int flags) {
    double area=0;
    for(size_t t=0;t<m->nt;t++) {
        double c[3],a[3],b[3];
        for(int j=0;j<3;j++) {
            const float *p=&m->v[3*m->t[3*t]],*q=&m->v[3*m->t[3*t+1]],*s=&m->v[3*m->t[3*t+2]];
            c[j]=((double)p[j]+q[j]+s[j])/3;
            a[j]=(double)q[j]-p[j]; b[j]=(double)s[j]-p[j];
        }
        if(c[0]<=.002 || c[0]>=.010 || c[1]<=.0045 || c[1]>=.0075 || fabs(c[2]-height)>.011*VOXEL) continue;
        if(flags && (r->flags[t]&flags)!=flags) continue;
        double x=a[1]*b[2]-a[2]*b[1],y=a[2]*b[0]-a[0]*b[2],z=a[0]*b[1]-a[1]*b[0];
        area+=.5*sqrt(x*x+y*y+z*z);
    }
    return area;
}
int main(void) {
    const double lo[]={0,0,0},hi[]={.012,.012,.012};
    const double cutlo[]={-.001,.004,.004},cuthi[]={.013,.008,.008};
    const double boundslo[]={-.001,-.001,-.001},boundshi[]={.013,.013,.013};
    SdfNode *solid=sdf_diff(sdf_box(lo,hi),sdf_box(cutlo,cuthi));
    SdfMesh mesh={0}; char err[256]; int failed=0;
    if(!solid || !sdf_mesh(solid,boundslo,boundshi,.00025,&mesh,err,sizeof err)) {
        fprintf(stderr,"FAIL mesh\n"); sdf_free(solid); return 1;
    }
    size_t bad=0; int shells=0; double volume=0;
    sdf_mesh_check(&mesh,&bad,&shells,&volume);
    failed |= bad!=0 || !isfinite(volume) || volume<=0;
    for(int strict=0;strict<=1;strict++) {
        PcRules rules={.voxel=.00025,.disable_passage_exemption=strict!=0}; PcReport report;
        if(!pc_check(solid,&mesh,&rules,&report,err,sizeof err)) {
            fprintf(stderr,"FAIL print check: %s\n",err); failed=1; continue;
        }
        double roof=patch(&mesh,&report,.008,0),floor=patch(&mesh,&report,.004,0);
        double roof_flag=patch(&mesh,&report,.008,PC_OVERHANG);
        double roof_hard=patch(&mesh,&report,.008,PC_OVERHANG|PC_HARD);
        double floor_flag=patch(&mesh,&report,.004,PC_OVERHANG);
        failed |= !isfinite(roof) || !isfinite(floor) || fabs(roof/24e-6-1)>.05 || fabs(floor/24e-6-1)>.05;
        failed |= floor_flag!=0;
        if(strict) failed |= roof<=0 || fabs(roof_flag/roof-1)>1e-12 || fabs(roof_hard/roof-1)>1e-12;
        else failed |= roof_flag!=0;
        printf("strict=%d roof_mm2=%.9g floor_mm2=%.9g flagged_roof_mm2=%.9g hard_roof_mm2=%.9g flagged_floor_mm2=%.9g\n",
               strict,roof*1e6,floor*1e6,roof_flag*1e6,roof_hard*1e6,floor_flag*1e6);
        pc_report_free(&report);
    }
    sdf_mesh_free(&mesh); sdf_free(solid);
    printf("print roof policy: %s\n",failed?"FAIL":"PASS");
    return failed!=0;
}
