package speed;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;
import static java.util.Locale.ROOT;

/** A fixed flight time in a rotating field, Danner et al., figures 3 and 4. */
public final class Neutrons {
    record Fit(double[] b,double cost){}
    static double dot(double[] x,double[] y){
        double v=0;for(int i=0;i<x.length;i++)v+=x[i]*y[i];return v;
    }
    // Householder QR on a small, tall design augmented by its last column y.
    static Fit ls(double[][] rows) {
        int n=rows.length,p=rows[0].length-1;
        double[][] a=new double[n][];
        for(int i=0;i<n;i++)a[i]=rows[i].clone();
        for(int k=0;k<p;k++){
            double[] v=new double[n];for(int i=k;i<n;i++)v[i]=a[i][k];
            v[k]+=copySign(sqrt(dot(v,v)),v[k]);
            double norm=dot(v,v);
            if(norm<1e-19)throw new IllegalArgumentException("rank");
            for(int j=k;j<=p;j++){
                double s=0;for(int i=k;i<n;i++)s+=v[i]*a[i][j];
                for(int i=k;i<n;i++)a[i][j]-=2*s*v[i]/norm;
            }
        }
        double[] b=new double[p];double rss=0;
        for(int i=n-1;i>=p;i--)rss+=a[i][p]*a[i][p];
        for(int i=p-1;i>=0;i--){
            double c=a[i][p];
            for(int j=i+1;j<p;j++)c-=a[i][j]*b[j];
            b[i]=c/a[i][i];
        }
        return new Fit(b,rss);
    }
    static double[][] input(String filename)throws Exception{
        return Files.readAllLines(Path.of("data/neutron_"+filename+".csv")).stream().skip(1)
            .map(s->Arrays.stream(s.split(",")).mapToDouble(Double::parseDouble).toArray()).toArray(double[][]::new);
    }
    static PrintWriter out(String name,String header)throws Exception{
        PrintWriter w=new PrintWriter(Files.newBufferedWriter(Path.of("results/"+name+".csv")));
        w.println(header);return w;
    }
    static Fit fringe(double[][] data,int start,double q,boolean weighted){
        double[][] x=new double[33][4];
        for(int j=0;j<33;j++){
            double[] r=data[start+j];double w=weighted?1/r[4]:1,u=q*(r[2]-35.5);
            x[j]=new double[]{w,w*cos(u),w*sin(u),w*r[3]};
        }
        return ls(x);
    }
    static double cost(double[][] data,int a,double q,boolean weighted){
        double s=0;
        for(int j=0;j<4;j++)s+=fringe(data,132*a+33*j,q,weighted).cost;
        return s;
    }
    static void fringes(double[][] obs,double[][] tab)throws Exception{
        try(var w=out("neutron_fringes","mirror,weights,f_kHz,q_rad_per_deg,mean_counts,visibility,fig4_visibility,phase_rad,delta_rad,fig3_delta_rad,residual_mrad,fit_cost")){
            for(int a=0;a<2;a++)for(boolean wt:new boolean[]{false,true}){
                double left=7.2,right=8.8;
                for(int cnt=0;cnt<62;cnt++){
                    double l=(2*left+right)/3,r=(left+2*right)/3;
                    if(cost(obs,a,l,wt)<cost(obs,a,r,wt))right=r;else left=l;
                }
                double q=(left+right)/2,ref=0;
                for(int j=0;j<4;j++){
                    Fit o=fringe(obs,132*a+33*j,q,wt);
                    double[] b=o.b,v=tab[9*a+1+2*j];
                    double phase=atan2(-b[2],b[1]);
                    if(j==0)ref=phase;
                    double delta=phase-ref,summary=v[2]-tab[9*a+1][2];
                    w.printf(ROOT,"%d,%s,%.1f,%.7f,%.4f,%.8f,%.8f,%.8f,%.8f,%.8f,%.5f,%.5f%n",
                        a,wt?"bars":"unit",v[1],q,b[0],hypot(b[1],b[2])/b[0],v[4],phase,delta,summary,1000*(delta-summary),o.cost);
                }
            }
        }
    }
    static double[] basis(double f,int k){
        return switch(k){
            case 0->new double[]{1,f};
            case 1->new double[]{1,1/f};
            case 2->new double[]{1,f,1/f};
            default->new double[]{f};
        };
    }
    static Fit reg(double[][] tab,int a,int start,int stop,int omit,int k){
        var rows=new ArrayList<double[]>();
        for(int j=start;j<=stop;j++)if(j!=omit){
            double[] r=tab[9*a+j],x=basis(r[1],k);
            double[] row=Arrays.copyOf(x,x.length+1);row[x.length]=r[2];rows.add(row);
        }
        return ls(rows.toArray(double[][]::new));
    }
    static void compare(double[][] tab)throws Exception{
        try(var w=out("neutron_models","mirror,min_kHz,max_kHz,model,offset_rad,slope_rad_per_kHz,inverse_rad_kHz,training_mrad,loo_mrad");
            var z=out("neutron_loo","mirror,min_kHz,max_kHz,model,f_kHz,observed_rad,predicted_rad")){
            String[] labels={"linear","inverse","both","origin"};
            for(int a=0;a<2;a++)for(int[] range:new int[][]{{1,8},{2,8},{1,7},{2,7}})for(int k=0;k<=3;k++){
                int i=range[0],j=range[1],n=j-i+1;
                double err=0;
                for(int h=i;h<=j;h++){
                    double[] row=tab[9*a+h];
                    double p=dot(basis(row[1],k),reg(tab,a,i,j,h,k).b);
                    err+=(p-row[2])*(p-row[2]);
                    z.printf(ROOT,"%d,%.1f,%.1f,%s,%.1f,%.8f,%.9f%n",a,2.5*i,2.5*j,labels[k],row[1],row[2],p);
                }
                Fit o=reg(tab,a,i,j,-1,k);
                w.printf(ROOT,"%d,%.1f,%.1f,%s,%.9f,%.9f,%.9f,%.6f,%.6f%n",a,2.5*i,2.5*j,labels[k],
                    k==3?0:o.b[0],k==1?0:k==3?o.b[0]:o.b[1],k==1?o.b[1]:k==2?o.b[2]:0,1000*sqrt(o.cost/n),1000*sqrt(err/n));
            }
        }
    }
    // Cyclic spin initially along the axis. A weak change of the splitting
    // parallel to B(t) induces phase pi*c*s times a Hann-shaped time integral.
    static double window(double x){
        if(abs(x-1)<1e-10)return .5;
        if(abs(x)<1e-10)return 1;
        return sin(PI*x)/(PI*x*(1-x*x));
    }
    static void transfer(double[][] tab)throws Exception{
        try(var out=out("neutron_window","mirror,flight_us,f_kHz,harmonic,nu1_kHz,turns,kernel,peak_urad_Hz,uniform_urad_Hz,bias01_urad_Hz")){
            for(int a=0;a<2;a++){
                // Time scale from the slope through the origin, not an independent timing calibration.
                double us=reg(tab,a,1,8,-1,3).b[0]*1000/PI;
                for(int j=1;j<=8;j++)for(int m:new int[]{2,4}){
                    double f=2.5*j,s=us*f/1000,c=sqrt(1-s*s),W=window(m*s);
                    double amp=PI*us*c*s*W,flat=0,bias=0;
                    for(int h=0;h<64;h++){
                        double u=2*PI*m*h/64+PI*m*s;
                        flat+=amp*cos(u)/64;
                        bias+=amp*cos(u)*(1+.02*cos(u))/64;
                    }
                    out.printf(ROOT,"%d,%.8f,%.1f,%d,%.8f,%.9f,%.9f,%.9f,%.10f,%.9f%n",a,us,f,m,c*1000/us,s,W,abs(amp),flat,bias);
                }
            }
        }
    }
    public static void run()throws Exception{
        double[][] tab=input("summary"),counts=input("counts");
        if(tab.length!=18||counts.length!=264)throw new IOException("Danner data");
        fringes(counts,tab);compare(tab);transfer(tab);
    }
}
