package ramsey;
import java.io.*;
import java.util.*;
import java.nio.file.*;
import static java.lang.Math.*;

/** Scale check for the 172Yb+ Paul trap and timing diagnostics for the RF drive log. */
public final class Trap {
    private static final double F=266000, J=3.5, BETA=toRadians(25), H=6.62607015e-34,
            M=171.93584*1.66053906892e-27, E=1.602176634e-19, A0=5.29177210544e-11;
    private static final double Q=-.0297*E*A0*A0, ANG=3*pow(cos(BETA),2)-1;
    private static double gradient(double f){return -M*pow(2*PI*f,2)/E;}
    private static double eq9(double f){return -2*PI*3*Q*gradient(f)*ANG/(4*J*(2*J-1)*H);}
    // Aggregate |m| probabilities after a pi/2 spin rotation from |m|=1/2.
    private static double[] ideal(double k){
        double c=0,s=0,dc=0,ds=0;
        double[] w={9./64,15./64,5./64,35./64};
        for(int i=0;i<4;i++){
            double v=1.15*pow(i+.5,2),x=k*v;
            c+=w[i]*cos(x);s+=w[i]*sin(x);dc-=v*w[i]*sin(x);ds+=v*w[i]*cos(x);
        }
        return new double[]{.77*(c*c+s*s),1.54*(c*dc+s*ds)};
    }
    private static List<String[]> input(String name)throws IOException{
        return Files.readAllLines(Path.of("data/"+name+".csv")).stream().skip(1).map(l->l.split(",")).toList();
    }
    private static PrintWriter out(String name,String header)throws IOException{
        var f=new PrintWriter(Files.newBufferedWriter(Path.of("results/trap_"+name+".csv")));f.println(header);return f;
    }
    private static double value(String[] r,int k){return Double.parseDouble(r[k]);}
    private static void scales()throws IOException{
        try(var f=out("scale","axial_Hz,gradient_V_m2,kappa_eq9_rad_s,ideal_bright,ideal_dP_dk_s,abs_ratio_to_0p13")){
            for(double ax:new double[]{200000,261000,F,271000,290000}){
                double k=eq9(ax);double[] s=ideal(k);
                f.printf(Locale.ROOT,"%.0f,%.6f,%.12f,%.10f,%.10f,%.9f%n",ax,gradient(ax),k,s[0],s[1],.13/abs(k));
            }
        }
        try(var f=out("equiv","branch,m,kappa0_rad_s,dP_dk_s,delta_k_cos_rad_s,delta_k_sin_rad_s,amp_k_rad_s,amp_k_mHz,amp_gap_mHz,gradient_percent,amp_gradient_V_m2,amp_axial_Hz,amp_beta_deg,amp_transverse_uT")){
            for(String[] r:input("ion_fit"))if(r[0].equals("main")&&r[1].equals("sidereal")&&Integer.parseInt(r[2])>=3){
                for(String branch:List.of("published","eq9_ideal","eq9_frozen_slope")){
                    double k=branch.equals("published")?.13:eq9(F),slope=branch.equals("eq9_ideal")?ideal(k)[1]:-4.4;
                    double c=value(r,3)/slope,s=value(r,4)/slope;
                    double dk=hypot(c,s),rel=dk/abs(k),tilt=rel*ANG/(3*sin(2*BETA));
                    f.printf(Locale.ROOT,"%s,%s,%.12f,%.10f,%.12f,%.12f,%.12f,%.8f,%.8f,%.8f,%.6f,%.6f,%.8f,%.8f%n",
                        branch,r[2],k,slope,c,s,dk,1000*dk/(2*PI),12000*dk/(2*PI),100*rel,-gradient(F)*rel,F*rel/2,toDegrees(tilt),221*tilt);
                }
            }
        }
    }
    private record Row(long time,int bright,int n,String file,double rf,double field,boolean alternate){
        int date(){return (int)((time-1643241600L)/86400);}
    }
    private static List<Row> load()throws IOException{
        List<Row> rows=new ArrayList<>();var alt=new HashMap<String,Boolean>();
        for(var h:input("trap_headers")){
            boolean alternate=h[2].equals("0");
            if(!alternate&&!h[2].equals("-8"))throw new IOException("unexpected Ut1");
            alt.put(h[0],alternate);
        }
        var refs=input("ion_runs");var data=input("trap_rf");
        if(data.size()!=refs.size()||alt.size()!=77)throw new IOException("counts");
        for(int i=0;i<data.size();i++){
            var x=refs.get(i);var y=data.get(i);
            if(!x[0].equals(y[0]))throw new IOException("misaligned");
            rows.add(new Row(Long.parseLong(x[0]),Integer.parseInt(x[1]),Integer.parseInt(x[2]),x[3],value(y,1),value(y,2),alt.get(x[3])));
        }
        return rows;
    }
    // Reconstruct RF from previous/current/next B on the SAME set of file-interior records.
    private static void lag(List<Row> r)throws IOException{
        try(var f=out("lag","field_offset,n,drive_MHz_G,intercept_MHz,rmse_Hz,max_abs_Hz")){
            for(int j=-1;j<=1;j++){
                List<double[]> a=new ArrayList<>();
                for(int i=1;i<r.size()-1;i++)if(r.get(i-1).file.equals(r.get(i+1).file))
                    a.add(new double[]{r.get(i+j).field,r.get(i).rf});
                double x=0,y=0,xx=0,xy=0;
                for(var z:a){x+=z[0];y+=z[1];}
                x/=a.size();y/=a.size();
                for(var z:a){xx+=pow(z[0]-x,2);xy+=(z[0]-x)*(z[1]-y);}
                double b=xy/xx,ss=0,peak=0;
                for(var z:a){double e=1e6*((z[1]-y)-b*(z[0]-x));ss+=e*e;peak=max(peak,abs(e));}
                f.printf(Locale.ROOT,"%d,%d,%.12f,%.12f,%.9f,%.9f%n",j,a.size(),b,y-b*x,sqrt(ss/a.size()),peak);
            }
        }
    }
    private static double dot(double[] u,double[] v){double a=0;for(int i=0;i<u.length;i++)a+=u[i]*v[i];return a;}
    private static void add(double[] u,double x,double[] v){for(int i=0;i<u.length;i++)u[i]+=x*v[i];}
    private static double[] fit(double[][] x,double[] y){
        int p=x.length;
        double[][] r=new double[p][p],q=new double[p][];
        double[] b=new double[p];
        for(int j=0;j<p;j++){
            double[] z=q[j]=x[j].clone();
            for(int pass=0;pass<2;pass++)for(int k=0;k<j;k++){
                double a=dot(z,q[k]);r[k][j]+=a;add(z,-a,q[k]);
            }
            double d=r[j][j]=sqrt(dot(z,z));if(!(d>1e-12))throw new IllegalArgumentException("rank");
            for(int i=0;i<z.length;i++)z[i]/=d;
            b[j]=dot(z,y);
        }
        for(int j=p-1;j>=0;j--){
            for(int k=j+1;k<p;k++)b[j]-=r[j][k]*b[k];
            b[j]/=r[j][j];
        }
        return b;
    }
    private static void harmonics(List<Row> rows,PrintWriter out,String mode){
        var entries=new ArrayList<Row>();
        var diffs=new ArrayList<Double>();
        boolean step=mode.equals("nearby_step");
        for(int i=0;i<rows.size();i++){
            Row a=rows.get(i);
            if(a.n==0||mode.equals("common_Ut")&&a.alternate)continue;
            if(step){
                if(i+1==rows.size())continue;
                Row b=rows.get(i+1);
                if(!a.file.equals(b.file)||b.time-a.time>300)continue;
                diffs.add(1e6*(a.rf-b.rf));
            }
            entries.add(a);
        }
        int n=entries.size(),cycles=0;
        double[][] z=new double[step?21:19][n];
        for(int i=0;i<n;i++){
            Row a=entries.get(i);cycles+=a.n;
            double t=a.time-1643241600L;
            for(int j=0;j<16;j+=2){
                double v=2*PI*(j%8/2+1)*t/(j<8?86400:86164.0905);
                z[j][i]=StrictMath.cos(v);z[j+1][i]=StrictMath.sin(v);
            }
            z[16][i]=(double)a.bright/a.n;
            z[17][i]=(a.field-2.21)*1e5; // field relative to 2.21 G, in nT
            z[18][i]=(a.rf-3.515)*1e6;   // offset from 3.515 MHz, Hz
            if(step){z[19][i]=diffs.get(i);z[20][i]=pow(diffs.get(i),2);}
        }
        for(double[] v:z){
            double[] sum=new double[50],wt=new double[50];
            for(int i=0;i<n;i++){Row a=entries.get(i);sum[a.date()]+=v[i]*a.n;wt[a.date()]+=a.n;}
            for(int i=0;i<n;i++){Row a=entries.get(i);v[i]=sqrt(a.n)*(v[i]-sum[a.date()]/wt[a.date()]);}
        }
        String[] labels={"bright","B_nT","rf_Hz","step_Hz","step_squared_Hz2","bright_step_adjusted"};
        for(int j=16;j<z.length+(step?1:0);j++){
            boolean extended=j==z.length;
            var x=Arrays.copyOf(z,extended?18:16);
            if(extended){x[16]=z[19];x[17]=z[20];}
            double[] b=fit(x,z[extended?16:j]);
            for(int m=3;m<=4;m++){
                int k=6+2*m;
                out.printf(Locale.ROOT,"%s,%s,%d,%d,%d,%.12f,%.12f,%.12f%n",mode,labels[j-16],n,cycles,m,b[k],b[k+1],hypot(b[k],b[k+1]));
            }
        }
    }
    public static void run()throws IOException{
        scales();
        var data=load();
        lag(data);
        try(var out=out("fit","dataset,response,rows,cycles,m,cos,sin,amplitude")){
            for(var mode:List.of("all","common_Ut","nearby_step")) harmonics(data,out,mode);
        }
    }
    public static void main(String[] args)throws IOException{run();}
}
