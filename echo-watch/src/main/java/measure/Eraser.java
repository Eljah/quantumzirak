package measure;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Two distinct optical erasers. No marginal singles can be recovered from the coincidence plots. */
public final class Eraser {
    private static final Path DATA=Path.of("data"), RESULTS=Path.of("results");

    private static PrintWriter output(String file,String columns)throws IOException{
        var writer=new PrintWriter(Files.newBufferedWriter(RESULTS.resolve("eraser_"+file+".csv"),StandardCharsets.UTF_8));
        writer.println(columns);
        return writer;
    }

    private record Fit(double c,double s,double rss) {
        double amp(){return hypot(c,s);}
        double angle(){return toDegrees(atan2(s,c));}
    }

    // Regression on powers of centred x followed by cos and sin. Small fixed design, pivoting.
    private static Fit fit(double[] y,double dx,double period,int degree,int drop){
        int n=degree+3;
        double[][] gram=new double[n][n+1], rows=new double[y.length][n+1];
        for(int i=0;i<y.length;i++)if(i!=drop){
            double[] v=rows[i];
            double x=i*dx;
            v[0]=1;
            for(int j=1;j<=degree;j++)v[j]=v[j-1]*(x-1.35);
            v[n-2]=cos(2*PI*x/period);v[n-1]=sin(2*PI*x/period);v[n]=y[i];
            for(int j=0;j<n;j++)for(int k=0;k<=n;k++)gram[j][k]+=v[j]*v[k];
        }
        for(int j=0;j<n;j++){
            int p=j;
            for(int k=j+1;k<n;k++)if(abs(gram[k][j])>abs(gram[p][j]))p=k;
            double[] tmp=gram[j];gram[j]=gram[p];gram[p]=tmp;
            double scale=gram[j][j];
            if(abs(scale)<1e-10)throw new IllegalArgumentException("Singular design");
            for(int k=j;k<=n;k++)gram[j][k]/=scale;
            for(int i=0;i<n;i++)if(i!=j){
                double f=gram[i][j];
                for(int k=j;k<=n;k++)gram[i][k]-=f*gram[j][k];
            }
        }
        double rss=0;
        for(double[] row:rows){
            double residual=row[n];
            for(int j=0;j<n;j++)residual-=gram[j][n]*row[j];
            rss+=residual*residual;
        }
        return new Fit(gram[n-2][n],gram[n-1][n],rss);
    }

    private static double period(double[] y,int degree){
        double minRss=Double.POSITIVE_INFINITY,best=0;
        for(int j=4500;j<=12000;j++){
            double t=j/10000.0;
            double rss=fit(y,.1,t,degree,-1).rss;
            if(rss<minRss){minRss=rss;best=t;}
        }
        return best;
    }
    private static void row(PrintWriter out,double[][] y,String mode,int degree,double t,double weight,int drop){
        Fit a=fit(y[0],.1,t,degree,drop),b=fit(y[1],.1,t,degree,drop),c=fit(y[2],.2,t,degree,-1);
        double[] sum=new double[28];
        for(int i=0;i<28;i++)sum[i]=y[0][i]+weight*y[1][i];
        Fit joint=fit(sum,.1,t,degree,drop);
        double diff=abs(IEEEremainder(a.angle()-b.angle(),360));
        double fraction=joint.amp()/(a.amp()+weight*b.amp());
        if(abs(joint.c-a.c-weight*b.c)>1e-8||abs(joint.s-a.s-weight*b.s)>1e-8)
            throw new IllegalStateException("Linearity check");
        out.printf(Locale.ROOT,"%s,%d,%.7f,%.3f,%d,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.7f,%.9f,%.9f\n",
            mode,degree,t,weight,drop,a.amp(),b.amp(),joint.amp(),c.amp(),a.angle(),b.angle(),diff,fraction,1-fraction);
    }
    private static void kim()throws IOException{
        double[][] raw={new double[28],new double[28],new double[15]},y={new double[28],new double[28],new double[15]};
        var input=Files.readAllLines(DATA.resolve("eraser_kim.csv"));int index=1;
        for(int k=0;k<3;k++)for(int i=0;i<y[k].length;i++){
            String[] r=input.get(index++).split(",");
            if(!r[0].equals("R0"+(k+1))||abs(Double.parseDouble(r[1])-i*(k==2?.2:.1))>1e-8)
                throw new IllegalArgumentException("Position mismatch");
            y[k][i]=Double.parseDouble(r[2]);raw[k][i]=Double.parseDouble(r[4]);
        }
        if(input.size()!=index)throw new IllegalArgumentException("Unexpected Kim rows");
        try(var out=output("fringes","method,degree,period_mm,weight_R02,drop_index,amp_R01,amp_R02,amp_sum,amp_R03,angle1_deg,angle2_deg,phase_gap_deg,remaining,suppression")){
            for(int d=2;d<=4;d++){
                double t=period(y[0],d);
                row(out,y,"period_R01",d,t,1,-1);
                row(out,y,"period_R02",d,period(y[1],d),1,-1);
                if(d==2){
                    row(out,raw,"unrounded_y",d,period(raw[0],d),1,-1);
                    for(double w:new double[]{.9,1.1})row(out,y,"weight",d,t,w,-1);
                    for(double dt:new double[]{.95,1.05})row(out,y,"period_perturbed",d,t*dt,1,-1);
                    for(int i=0;i<28;i++)row(out,y,"omit_pair",d,t,1,i);
                }
            }
        }
    }

    private record Estimate(double mean,double se,double q){}
    private static Estimate pool(List<String[]> rows,int k,double tau){
        double w=0,z=0,q=0;
        for(String[] r:rows){
            double s=Double.parseDouble(r[k+1]),weight=1/(s*s+tau*tau);
            w+=weight;z+=weight*Double.parseDouble(r[k]);
        }
        double mean=z/w;
        for(String[] r:rows){
            double s=Double.parseDouble(r[k+1]),d=Double.parseDouble(r[k])-mean;
            q+=d*d/(s*s+tau*tau);
        }
        return new Estimate(mean,1/sqrt(w),q);
    }
    // Only df=2 and df=5 occur. Integrate the lower tail for the latter by Simpson's rule.
    private static double survival(double q,int df){
        if(df==2)return exp(-q/2);
        if(df!=5||q>=1)throw new IllegalArgumentException("Unexpected Vienna input");
        double h=sqrt(q/2)/2048,integral=0;
        for(int k=0;k<=2048;k++){
            double v=k*h;
            integral+=(k==0||k==2048?1:(2+2*(k%2)))*v*v*v*v*exp(-v*v);
        }
        return 1-h*integral/3*8/(3*sqrt(PI));
    }
    private static void ma()throws IOException{
        var all=Files.readAllLines(DATA.resolve("eraser_ma.csv")).stream().skip(1).map(s->s.split(",")).toList();
        if(all.size()!=9)throw new IllegalArgumentException("Unexpected Ma rows");
        try(var out=output("timing","site,metric,n,tau,mean,se_fixed,Q,df,p_nominal,p_bonf4_nominal");
            var c=output("contrasts","site,metric,scenario_a,scenario_b,tau,a_minus_b,se_if_independent,lo95,hi95")){
            for(String site:List.of("Vienna","Canaries")){
                boolean island=site.equals("Canaries");
                var rows=all.stream().filter(a->a[0].equals(site)).toList();
                for(int k:new int[]{5,7}){
                    String metric=k==5?"I":"V";
                    List<Double> noise=new ArrayList<>(List.of(0.0));
                    if(island&&k==7){
                        double low=0,high=.1;
                        for(int i=0;i<60;i++){
                            double mid=(low+high)/2;
                            if(pool(rows,k,mid).q>-2*log(.05))low=mid;else high=mid;
                        }
                        noise.addAll(List.of(.005,high,.010,.015));
                    }
                    for(double tau:noise){
                        Estimate e=pool(rows,k,tau);int df=rows.size()-1;
                        double p=survival(e.q,df);
                        out.printf(Locale.ROOT,"%s,%s,%d,%.10f,%.10f,%.10f,%.10f,%d,%.12g,%.12g\n",
                            site,metric,rows.size(),tau,e.mean,e.se,e.q,df,p,min(1,4*p));
                        for(int i=0;i<rows.size();i++)for(int j=i+1;j<rows.size();j++){
                            var a=rows.get(i);var b=rows.get(j);
                            double delta=Double.parseDouble(a[k])-Double.parseDouble(b[k]);
                            double se=hypot(hypot(Double.parseDouble(a[k+1]),Double.parseDouble(b[k+1])),sqrt(2)*tau);
                            c.printf(Locale.ROOT,"%s,%s,%s,%s,%.10f,%.7f,%.10f,%.10f,%.10f\n",
                                site,metric,a[1],b[1],tau,delta,se,delta-1.96*se,delta+1.96*se);
                        }
                    }
                }
            }
        }
    }
    private static double amplitude(double[] a,double[] b,double scale){
        // p(theta)=b0+c cos(theta)+s sin(theta). Theta = pi * i / 10.
        double[] y=new double[21];
        for(int i=0;i<21;i++)y[i]=(a[i]-(b==null?0:b[i]))*scale;
        return fit(y,.1,2,0,-1).amp();
    }
    private static void kyiv()throws IOException{
        List<String> csv=Files.readAllLines(DATA.resolve("eraser_kyiv.csv"));
        if(csv.size()!=1009)throw new IllegalArgumentException("Kyiv row count");
        try(var out=output("kyiv","delay_dt,phi_when_activated,extraction,amp_top_off,amp_top_on,amp_top_delta,amp_diff_off,amp_diff_on,amp11_on,amp01_on,outside_by_gt_0p01,max_gap")){
            for(int column:new int[]{5,6}){
                int line=1;
                for(int dt:new int[]{0,5000,25000,40000})for(String angle:List.of("pi_4","pi_2")){
                    double[][][] p=new double[2][3][21];
                    int mismatch=0;double maxGap=0;
                    for(int a=0;a<2;a++){
                        for(int cell=0;cell<3;cell++)for(int j=0;j<21;j++){
                            String[] row=csv.get(line++).split(",");
                            if(Integer.parseInt(row[0])!=dt||!row[1].equals(angle)||Integer.parseInt(row[2])!=a||
                                    !row[3].equals(List.of("both","11","01").get(cell))||Integer.parseInt(row[4])!=j)
                                throw new IllegalArgumentException("Kyiv panel order");
                            p[a][cell][j]=Double.parseDouble(row[column]);
                        }
                        for(int j=0;j<21;j++){
                            double x=p[a][0][j],u=p[a][1][j],v=p[a][2][j];
                            double gap=max(x-max(u,v),min(u,v)-x);
                            if(gap>.01)mismatch++;
                            maxGap=max(maxGap,gap);
                        }
                    }
                    out.printf(Locale.ROOT,"%d,%s,%s,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%d,%.8f\n",
                        dt,angle,column==5?"bar_center":"marker_center",
                        amplitude(p[0][0],null,1),amplitude(p[1][0],null,1),amplitude(p[1][0],p[0][0],1),
                        amplitude(p[0][1],p[0][2],.5),amplitude(p[1][1],p[1][2],.5),
                        amplitude(p[1][1],null,1),amplitude(p[1][2],null,1),mismatch,maxGap);
                }
            }
        }
    }

    public static void main(String[] args)throws IOException{
        Files.createDirectories(RESULTS);kim();ma();kyiv();
    }
}
