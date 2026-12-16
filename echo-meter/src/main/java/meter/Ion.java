package meter;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Galstyan et al. Fig. 6, Ramsey phase scan on spectator ions. */
public final class Ion {
    private static final String[] MODES={"idle","read","echo"};
    private static final int N=20;
    private static final double T=2.10981557783318; // t_(17;0.975)
    private static final double[][] X=new double[N][3];
    static {
        for(int j=0;j<N;j++)X[j]=new double[]{1,cos(2*PI*j/19),sin(2*PI*j/19)};
    }
    private static double dot(double[] a,double[] b){
        double s=0;for(int i=0;i<a.length;i++)s+=a[i]*b[i];
        return s;
    }
    // For 19 angles plus a repeated endpoint, X'X has rows (20,1,0), (1,10.5,0), (0,0,9.5).
    private static double[] influence(int j){
        return new double[]{(10.5-X[j][1])/209, (20*X[j][1]-1)/209, X[j][2]/9.5};
    }
    private static double[] ols(double[] y){
        double[] b=new double[3];
        for(int j=0;j<N;j++){var r=influence(j);for(int k=0;k<3;k++)b[k]+=r[k]*y[j];}
        return b;
    }
    private static double contrast(double[] b){return 2*hypot(b[1],b[2]);}
    private static double phase(double[] b){return atan2(-b[2],-b[1]);}
    private static double sd(double[] v){return sqrt(dot(v,v));}
    private static double wrap(double angle){return atan2(sin(angle),cos(angle));}
    private static int extreme(double[] y) {
        // Exact randomization over independent swaps inside ten near-antipodal pairs.
        double test=contrast(ols(y)); int total=0;
        for(int mask=0;mask<1024;mask++){
            double[] perm=y.clone();
            for(int j=0;j<10;j++)if((mask&(1<<j))!=0){perm[j]=y[j+10];perm[j+10]=y[j];}
            if(contrast(ols(perm))>=test-1e-12)total++;
        }
        return total;
    }
    private static final class Fit {
        double[] b,dC=new double[N],dP=new double[N];
        double C,P,rmse,dcPx,dpPx,lo,hi;
        Fit(double[] y){
            b=ols(y);
            C=contrast(b);P=phase(b);
            double amp=C/2,rad=0;
            lo=hi=C;
            for(int j=0;j<N;j++){
                var r=influence(j);
                double e=y[j]-dot(b,X[j]),h=dot(r,X[j]);
                double adj=e/(1-h);
                dC[j]=adj*2*(r[1]*b[1]+r[2]*b[2])/amp;
                dP[j]=adj*(r[2]*b[1]-r[1]*b[2])/(amp*amp);
                rmse+=e*e;
                rad+=hypot(r[1],r[2])*2/546;
                double leave=2*hypot(b[1]-adj*r[1],b[2]-adj*r[2]);
                lo=min(lo,leave);hi=max(hi,leave);
            }
            rmse=sqrt(rmse/N);
            dcPx=2*rad;
            dpPx=asin(rad/amp);
        }
    }
    private static String fmt(String f,Object... args){return String.format(Locale.ROOT,f,args);}
    public static void main(String[] args)throws IOException{run();}
    public static void run()throws IOException{
        var rows=Files.readAllLines(Path.of("data/ion_ramsey.csv"));
        if(rows.size()!=61)throw new IOException("Expected three scans of 20 markers");
        var table=new StringBuilder("mode,n,mean,cos,sin,contrast,contrast_se,phase_rad,phase_se,rmse,loo_low,loo_high,contrast_bound_2px,phase_bound_2px,permutations_ge,permutations,p_exchangeable\n");
        var fitted=new StringBuilder("mode,index,phase_pi,p1,fitted,residual\n");
        var comparison=new StringBuilder("mode,reference,retention,loss_pp,loss95_low_pp,loss95_high_pp,delta_phase_rad,delta95_low_rad,delta95_high_rad,delta_phase_bound_2px,loss_2px_low_pp,loss_2px_high_pp,max_dephase95_abs,max_dephase95_ratio\n");
        var single=new StringBuilder("mode,reference,offset_diff,modulation_diff,min_change_pp,max_change_pp,at_max_rad,rotation_fraction_sq\n");
        Fit[] fs=new Fit[3];
        for(int m=0;m<3;m++){
            double[] y=new double[N];
            for(int j=0;j<N;j++){
                String[] z=rows.get(1+N*m+j).split(",");
                y[j]=Double.parseDouble(z[5]);
                if(!z[0].equals(MODES[m])||Integer.parseInt(z[1])!=j||abs(Double.parseDouble(z[2])-2.*j/19)>1e-10||
                    abs((560-Double.parseDouble(z[4]))/546-y[j])>1e-10||y[j]<0||y[j]>1)throw new IOException("Bad marker "+j);
            }
            Fit a=fs[m]=new Fit(y);
            int count=extreme(y);
            table.append(fmt("%s,20,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%d,1024,%.12f\n",
                MODES[m],a.b[0],a.b[1],a.b[2],a.C,sd(a.dC),a.P,sd(a.dP),a.rmse,a.lo,a.hi,a.dcPx,a.dpPx,count,count/1024.));
            for(int j=0;j<N;j++){
                double pred=dot(X[j],a.b);
                fitted.append(fmt("%s,%d,%.12f,%.12f,%.12f,%.12f\n",MODES[m],j,2.*j/19,y[j],pred,y[j]-pred));
            }
        }
        for(int[] pair:new int[][]{{1,0},{2,0},{2,1}}){
            Fit a=fs[pair[0]],b=fs[pair[1]];
            double ratio=a.C/b.C,loss=100*(1-ratio),delta=wrap(a.P-b.P);
            // Delta intervals, treating separate Ramsey scans as independent.
            double errL=T*100*ratio*hypot(sd(a.dC)/a.C,sd(b.dC)/b.C);
            double errP=T*hypot(sd(a.dP),sd(b.dP));
            double lower=100*(1-(a.C+a.dcPx)/(b.C-b.dcPx));
            double upper=100*(1-(a.C-a.dcPx)/(b.C+b.dcPx));
            double minC=max(0,a.C-T*sd(a.dC)),maxBase=min(1,b.C+T*sd(b.dC));
            double offset=a.b[0]-b.b[0],cosDelta=a.b[1]-b.b[1],sinDelta=a.b[2]-b.b[2];
            double peak=hypot(cosDelta,sinDelta);
            single.append(fmt("%s,%s,%.12f,%.12f,%.9f,%.9f,%.12f,%.12f\n",MODES[pair[0]],MODES[pair[1]],
                offset,peak,100*(offset-peak),100*(offset+peak),atan2(sinDelta,cosDelta),
                1-pow((a.C-b.C)/(2*peak),2)));
            String absBound=pair[1]==0?fmt("%.12f",1-minC):"NA";
            String ratioBound=pair[1]==0?fmt("%.12f",1-minC/maxBase):"NA";
            comparison.append(fmt("%s,%s,%.12f,%.9f,%.9f,%.9f,%.12f,%.12f,%.12f,%.12f,%.9f,%.9f,%s,%s\n",
                MODES[pair[0]],MODES[pair[1]],ratio,loss,loss-errL,loss+errL,delta,delta-errP,delta+errP,a.dpPx+b.dpPx,lower,upper,absBound,ratioBound));
        }
        Files.createDirectories(Path.of("results"));
        Files.writeString(Path.of("results/ion_single.csv"),single);
        Files.writeString(Path.of("results/ion_fit.csv"),table);
        Files.writeString(Path.of("results/ion_comparison.csv"),comparison);
        Files.writeString(Path.of("results/ion_fitted.csv"),fitted);
    }
}
