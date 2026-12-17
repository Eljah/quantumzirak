package sidere;

import java.io.PrintWriter;
import java.nio.file.*;
import java.util.*;

/** Within-day weighted fits. All held-out scores are for deviations, never levels. */
public final class Servo {
    private static final long T0 = 1643241600L;
    private static final int Y=0,E3=17,MISSING=18,B=19,LOSS=20,PREV=21,NO_PREV=22,P=23;
    private record Row(double[] z, int weight, int minCount) {}

    private static final class Day {
        final int d;
        int runs, w;
        final double[] mean=new double[P];
        final double[][] gram=new double[P][P];

        Day(int day,List<Row> rows) {
            d=day;
            for (Row row:rows) {
                runs++;
                w+=row.weight;
                for(int j=0;j<P;j++) mean[j]+=row.weight*row.z[j];
            }
            for(int j=0;j<P;j++) mean[j]/=w;
            for (Row row:rows) {
                for(int j=0;j<P;j++) for(int k=0;k<P;k++)
                    gram[j][k]+=row.weight*(row.z[j]-mean[j])*(row.z[k]-mean[k]);
            }
        }
    }

    // Solve weighted normal equations for a subset of the columns.
    // beta[0] = -1 so beta' G beta is the residual sum of squares.
    private static double[] solve(double[][] g,int[] cols) {
        int n=cols.length;
        double[][] l=new double[n][n];
        double[] y=new double[n],b=new double[P];
        b[Y]=-1;
        for(int i=0;i<n;i++) {
            for(int j=0;j<=i;j++) {
                double a=g[cols[i]][cols[j]];
                for(int k=0;k<j;k++) a-=l[i][k]*l[j][k];
                if(i==j && !(a>1e-10)) throw new ArithmeticException("rank");
                l[i][j]=i==j?Math.sqrt(a):a/l[j][j];
            }
            y[i]=g[cols[i]][Y];
            for(int j=0;j<i;j++) y[i]-=l[i][j]*y[j];
            y[i]/=l[i][i];
        }
        for(int i=n-1;i>=0;i--) {
            for(int j=i+1;j<n;j++) y[i]-=l[j][i]*b[cols[j]];
            b[cols[i]]=y[i]/l[i][i];
        }
        return b;
    }

    private static double rss(double[][] g,double[] b) {
        double s=0;
        for(int j=0;j<P;j++) for(int k=0;k<P;k++) s+=b[j]*g[j][k]*b[k];
        return s;
    }

    private static void add(double[][] g,double sign,double[][] h) {
        for(int j=0;j<P;j++) for(int k=0;k<P;k++) g[j][k]+=sign*h[j][k];
    }

    private static int[] columns(int controls,int minCount,boolean star) {
        int n=star?16:12;
        int[] c=new int[P];
        for (int j=0;j<n;j++) c[j]=j+1;
        if((controls&1)>0) {
            c[n++]=E3;
            if(minCount==0)c[n++]=MISSING;
        }
        if((controls&2)>0)c[n++]=B;
        if((controls&4)>0)c[n++]=LOSS;
        if((controls&8)>0) { c[n++]=PREV; c[n++]=NO_PREV; }
        return Arrays.copyOf(c,n);
    }

    private static void compare(List<Day> days,int min,String label,int mask,PrintWriter out,PrintWriter cv) {
        double[][] g=new double[P][P];
        int runs=0,w=0,wins=0;
        for(Day day:days) {add(g,1,day.gram);runs+=day.runs;w+=day.w;}
        int[] no=columns(mask,min,false),yes=columns(mask,min,true);
        double[] b=solve(g,yes);
        double delta=rss(g,solve(g,no))-rss(g,b);
        double sum0=0,sum1=0;
        for(Day day:days) {
            double[][] other=new double[P][P];
            add(other,1,g);
            add(other,-1,day.gram);
            double r0=rss(day.gram,solve(other,no)),r1=rss(day.gram,solve(other,yes));
            sum0+=r0;sum1+=r1;
            if(r1<r0)wins++;
            cv.printf(Locale.ROOT,"%d,%s,%s,%d,%d,%.12f,%.12f%n",min,label,
                    java.time.LocalDate.ofEpochDay(T0/86400+day.d),day.runs,day.w,r0,r1);
        }
        out.printf(Locale.ROOT,"%d,%s,%d,%d,%d,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%.12f,%d%n",
                min,label,days.size(),runs,w,b[13],b[14],b[15],b[16],Math.hypot(b[13],b[14]),Math.hypot(b[15],b[16]),
                delta,Math.sqrt(sum0/w),Math.sqrt(sum1/w),wins);
    }

    public static void run() throws Exception {
        var raw=Files.readAllLines(Path.of("data/ion_runs.csv"));
        var aux=Files.readAllLines(Path.of("data/servo_aux.csv"));
        if (raw.size()!=11999 || raw.size()!=aux.size() ||
                !raw.get(0).equals("unix_s,bright,valid,source,run")) throw new IllegalStateException("run table");
        Map<Integer,List<Row>> grouped=new TreeMap<>();
        for(int i=1;i<raw.size();i++) {
            String[] r=raw.get(i).split(","),a=aux.get(i).split(",");
            if(!r[0].equals(a[0])) throw new IllegalStateException("timestamp");
            int count=Integer.parseInt(r[2]);
            if(count==0)continue;
            long dt=Long.parseLong(r[0])-T0;
            double[] z=new double[P];
            z[Y]=Double.parseDouble(r[1])/count;
            for(int j=1;j<=16;j+=2) {
                int m=1+(j-1)%8/2;
                double u=2*Math.PI*m*(dt/(j<9?86400.:86164.0905));
                z[j]=StrictMath.cos(u);z[j+1]=StrictMath.sin(u);
            }
            int min=Integer.MAX_VALUE;
            double population=0;
            for(int j=2;j<=8;j+=2) {
                int valid=Integer.parseInt(a[j+1]);
                double p=Double.parseDouble(a[j]);
                if(valid<0 || (valid>0 && !(p>=0 && p<=1))) throw new IllegalStateException("population");
                min=Math.min(min,valid);
                population+=p/4;
            }
            if(min>0)z[E3]=population-0.65;
            else z[MISSING]=1;
            z[B]=1000*(Double.parseDouble(a[1])-2.213);
            int nominal=r[3].equals("20220127-02")?20:50;
            if(count>nominal)throw new IllegalStateException("count");
            z[LOSS]=1.-(double)count/nominal;
            if (i>1) {
                String[] prev=raw.get(i-1).split(",");
                long t=Long.parseLong(prev[0])-T0;
                if (prev[3].equals(r[3]) && dt/86400==t/86400 && dt>t && dt-t<=300)
                    z[PREV]=1.-Double.parseDouble(prev[2])/nominal;
                else z[NO_PREV]=1;
            } else z[NO_PREV]=1;
            grouped.computeIfAbsent((int)(dt/86400),d->new ArrayList<>()).add(new Row(z,count,min));
        }
        try(var out=new PrintWriter("results/servo_fit.csv");
            var cv=new PrintWriter("results/servo_cv.csv")) {
            out.println("min_n,model,days,runs,cycles,c3,s3,c4,s4,amp3,amp4,drop_rss,cv_rmse_without,cv_rmse_with,days_improved");
            cv.println("min_n,model,utc,runs,cycles,rss_without,rss_with");
            for(int min:new int[]{0,1,20}) {
                List<Day> days=new ArrayList<>();
                grouped.forEach((d,rows)->{
                    var ok=rows.stream().filter(r->r.minCount>=min).toList();
                    if(!ok.isEmpty()) days.add(new Day(d,ok));
                });
                compare(days,min,"none",0,out,cv);
                if(min==0) {
                    compare(days,min,"E3",1,out,cv);
                    compare(days,min,"field",2,out,cv);
                    compare(days,min,"loss",4,out,cv);
                    compare(days,min,"previous",8,out,cv);
                    compare(days,min,"joint_previous",11,out,cv);
                }
                compare(days,min,"joint",7,out,cv);
            }
        }
    }
}
