package axis;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;

/** Model of 129Xe circular precession, not the original experimental time series. */
public final class Spin {
    static final double TAU = 2*PI;
    record Setup(double f,double z,int n,double step,double width,int k) {}
    record Axis(double field,double angle,double eff,double tilt,double c,double b) {}
    static Axis axis(double z,double x,double rot) {
        double a=atan2(x,z), e=atan2(x,z-rot);
        return new Axis(hypot(x,z),a,hypot(x,z-rot),e,cos(e-a),sin(e-a));
    }
    static double dot(double[] a,double[] b) {
        double v=0;
        for(int j=0;j<a.length;j++)v+=a[j]*b[j];
        return v;
    }
    static double norm(double[] a) {return sqrt(dot(a,a));}
    // Linear estimator of four high harmonics in whitened coordinates.
    static double[][] rows(double[][] x) {
        int d=x.length, n=x[0].length;
        double[][] q=new double[d][n],r=new double[d][d];
        for(int i=0;i<d;i++) {
            double[] v=q[i]=x[i].clone();
            for(int pass=0;pass<2;pass++)for(int l=0;l<i;l++){
                double y=dot(v,q[l]);r[l][i]+=y;
                for(int j=0;j<n;j++)v[j]-=y*q[l][j];
            }
            r[i][i]=norm(v);
            if(r[i][i]<1e-12)throw new ArithmeticException("deficient design");
            for(int j=0;j<n;j++)v[j]/=r[i][i];
        }
        int base=d-4;
        for(int i=d-1;i>=base;i--)for(int j=0;j<n;j++) {
            for(int l=i+1;l<d;l++)q[i][j]-=r[i][l]*q[l][j];
            q[i][j]/=r[i][i];
        }
        return Arrays.copyOfRange(q,base,d);
    }
    // Largest standard error in any unit direction when each scan starts at 1 mrad noise.
    static double risk(double[][] rows) {
        double[][] a=new double[4][4];
        for(int i=0;i<4;i++)for(int j=0;j<4;j++)a[i][j]=dot(rows[i],rows[j]);
        for(int it=0;it<60;it++){
            int p=0,q=1;
            for(int i=0;i<4;i++)for(int j=0;j<i;j++)if(abs(a[i][j])>abs(a[p][q])){p=i;q=j;}
            double h=a[p][q],x=a[p][p],y=a[q][q];
            if(abs(h)<1e-10)break;
            double u=atan2(2*h,y-x)/2,s=sin(u),c=cos(u);
            a[p][p]=c*c*x+s*s*y-2*s*c*h;
            a[q][q]=s*s*x+c*c*y+2*s*c*h;
            a[q][p]=a[p][q]=0;
            for(int i=0;i<4;i++)if(i!=p&&i!=q){
                double b=a[p][i],d=a[q][i];
                a[p][i]=a[i][p]=b*c-d*s;
                a[q][i]=a[i][q]=b*s+d*c;
            }
        }
        return .001*sqrt(max(max(a[0][0],a[1][1]),max(a[2][2],a[3][3])));
    }
    static double integral(double freq,double t,boolean sine) {
        if(freq==0)return sine?0:t;
        double a=TAU*freq*t;
        return (sine?1-cos(a):sin(a))/(TAU*freq);
    }
    record Fit(double sd,double[] estimate,double peak) {}
    static Fit fit(Setup u,int k,double z,boolean scale,double gain,boolean templates,double freqErr,
                   PrintWriter trace,PrintWriter response) {
        int n=u.n,d=templates?12:10;
        double x=sqrt(2)*(z-u.f);
        double[][] design=new double[d][n],derivative=new double[8][n];
        double[] bias=new double[n];
        double peak=0;
        for(int j=0;j<n;j++) {
            double phase=TAU*((j*k)%32)/32;
            double tf=u.step*j*(1+k/64.),tr=u.step*j*(1-k/64.);
            double w=2/hypot(exp(PI*u.width*tf),exp(PI*u.width*tr));
            design[0][j]=w;design[1][j]=w*j/n;
            for(int m=1;m<=4;m++){
                int i=m<3?2*m:d-4+2*(m-3);
                design[i][j]=w*sin(m*phase)/(m*u.f);
                design[i+1][j]=w*(1-cos(m*phase))/(m*u.f);
            }
            double[] ref=new double[2];
            for(int idx=0;idx<2;idx++){
                int s=1-2*idx;
                Axis a=axis(z,x,s*u.f);
                double t=s==1?tf:tr,E=TAU*a.eff*t,sn=sin(E),co=cos(E);
                double g=(1+gain)/(scale?a.c:1);
                double im=g*a.c*sn;
                // Remove the known carrier in complex coordinates.
                ref[idx]=atan2(im*co-co*sn,co*co+im*sn);
                if(templates)design[6+idx][j]=w*sin(2*(E+TAU*freqErr*t));
                if(response!=null)for(int h=0;h<8;h++){
                    double f=s*u.f*(1+h/2);
                    boolean sine=h%2==1;
                    double I=integral(f,t,sine);
                    double J=(integral(f+a.eff,t,sine)+integral(f-a.eff,t,sine))/2;
                    double dx=-TAU*a.c*sn*I;
                    double dy=TAU*g*(a.c*a.c*co*I+a.b*a.b*J);
                    derivative[h][j]+=s*w*.5*(co*dy-im*dx)/(co*co+im*im);
                }
            }
            double r=(ref[0]-ref[1])*.5;
            bias[j]=r*w;peak=max(peak,abs(r));
            if(trace!=null)trace.printf(Locale.ROOT,"%d,%.6f,%.6f,%.6f,%.10f,%.10f,%.10f%n",
                    j,tf*1e6,tr*1e6,toDegrees(phase),1e6*ref[0],1e6*ref[1],1e6*r);
        }
        var m=rows(design);
        double[] b=new double[4];
        for(int l=0;l<4;l++)b[l]=dot(m[l],bias);
        if(response!=null)for(int h=0;h<8;h++){
            response.printf(Locale.ROOT,"%d,%s,%s%d",k,templates?"templates":scale?"calibrated":"raw",h%2==0?"c":"s",h/2+1);
            for(double[] row:m)response.printf(Locale.ROOT,",%.12g",dot(row,derivative[h]));
            response.println();
        }
        return new Fit(risk(m),b,peak);
    }
    static PrintWriter out(String name,String header)throws IOException{
        var p=new PrintWriter(Files.newBufferedWriter(Path.of("results/spin_"+name+".csv")));
        p.println(header);
        return p;
    }
    public static void run() throws IOException {
        String[] r=Files.readAllLines(Path.of("data/spin_setup.csv")).get(1).split(",");
        Setup u=new Setup(Double.parseDouble(r[0]),Double.parseDouble(r[1]),Integer.parseInt(r[2]),
                Double.parseDouble(r[3])*1e-6,Double.parseDouble(r[4]),Integer.parseInt(r[5]));
        if(u.n!=32||u.f*u.step!=2)throw new IllegalArgumentException();
        try(var a=out("axes","sense,nu_x_Hz,nu_z_Hz,nu_field_Hz,theta_deg,eff_Hz,eff_deg,projection,p2,magic_nu_x_Hz");
            var t=out("trace","j,plus_us,minus_us,azimuth_deg,plus_urad,minus_urad,half_difference_urad");
            var c=out("bias","k,method,gain_error,template_shift_Hz,peak_urad,c3_Hz,s3_Hz,c4_Hz,s4_Hz,norm_Hz,sd_Hz_per_mrad");
            var h=out("transfer","k,method,input,c3_per_Hz,s3_per_Hz,c4_per_Hz,s4_per_Hz");
            var g=out("scan","z_Hz,k1,k2,k3,k5,k6,k7,best_k,best_sd_Hz_per_mrad")){
            for(int s:new int[]{1,-1}){
                double x=sqrt(2)*(u.z-u.f);
                Axis y=axis(u.z,x,s*u.f);
                a.printf(Locale.ROOT,"%d,%.9f,%.0f,%.9f,%.9f,%.9f,%.9f,%.12f,%.12f,%.9f%n",
                        s,x,u.z,y.field,toDegrees(y.angle),y.eff,toDegrees(y.tilt),y.c,
                        (3*cos(y.tilt)*cos(y.tilt)-1)/2,sqrt(2)*(u.z-s*u.f));
            }
            int[] steps={1,2,3,5,6,7};
            for(int k:steps)for(int v=0;v<7;v++){
                boolean cal=v==1||v==2, templates=v>=3;
                double gain=v==2?.001:0,err=v>=4?new double[]{.1,1,10}[v-4]:0;
                Fit y=fit(u,k,u.z,cal,gain,templates,err,k==u.k&&v==0?t:null,v!=2&&v<=3?h:null);
                c.printf(Locale.ROOT,"%d,%s,%.3f,%.1f,%.9f",k,templates?"templates":cal?"calibrated":"raw",gain,err,y.peak*1e6);
                for(double b:y.estimate)c.printf(Locale.ROOT,",%.12g",b);
                c.printf(Locale.ROOT,",%.12g,%.10f%n",norm(y.estimate),y.sd);
            }
            for(int l=-100;l<=100;l++){
                g.printf(Locale.ROOT,"%.0f",u.z+l);
                int best=0;double val=Double.POSITIVE_INFINITY;
                for(int k:steps){
                    double sd=fit(u,k,u.z+l,false,0,true,0,null,null).sd;
                    if(sd<val){val=sd;best=k;}
                    g.printf(Locale.ROOT,",%.9f",sd);
                }
                g.printf(Locale.ROOT,",%d,%.9f%n",best,val);
            }
        }
    }
    public static void main(String[] args)throws Exception{run();}
}
