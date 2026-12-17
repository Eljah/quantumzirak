package sidere;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.StrictMath.*;
import static java.util.Locale.ROOT;

/** Demodulated beat frequencies, Nagel et al. arXiv:1412.6954v2 Figs 4–11. */
public final class Cavity {
    private static final String[] PAIRS={"C1","C2","S1","S2"};
    private static final String[] FIT={"zero","star","sun","both"};
    private static final double SOLAR=2*PI/86400, STAR=2*PI/86164.0905;
    private record Row(double t,double[] y,double[] se){}
    private record Score(double loss,double weight){
        Score add(Score x){return new Score(loss+x.loss,weight+x.weight);}
        double rms(){return sqrt(loss/weight);}
    }
    private static List<Row> read()throws Exception{
        var rows=new ArrayList<Row>();
        for(String line:Files.readAllLines(Path.of("data/cavity.csv")).subList(1,192)){
            String[] v=line.split(",");
            double[] y=new double[8],e=new double[8];
            for(int j=0;j<8;j++){
                y[j]=Double.parseDouble(v[2+2*j]);
                e[j]=Double.parseDouble(v[3+2*j]);
            }
            rows.add(new Row(Double.parseDouble(v[1]),y,e));
        }
        return rows;
    }
    // For a signal cos(omega*t+phi), z=C+iS rotates at omega_ref - omega.
    private static double[] basis(double ref,double t,int k,int component,int model){
        double[] x=new double[2*Integer.bitCount(model)];
        int a=0;
        for(int i=0;i<2;i++)if((model & (1<<i))!=0){
            double d=k*(ref-(i==0?STAR:SOLAR))*86400*t;
            x[a++]=component==0?cos(d):sin(d);
            x[a++]=component==0?-sin(d):cos(d);
        }
        return x;
    }
    // Small normal systems. Independent SVD check in checks/cavity_verify.py.
    private static double[] solve(double[][] m){
        int n=m.length;
        for(int j=0;j<n;j++){
            double p=m[j][j];
            if(!(p>0))throw new IllegalStateException("rank");
            for(int r=j;r<=n;r++)m[j][r]/=p;
            for(int l=0;l<n;l++)if(j!=l){
                double u=m[l][j];
                for(int r=j;r<=n;r++)m[l][r]-=u*m[j][r];
            }
        }
        double[] result=new double[n];
        for(int j=0;j<n;j++)result[j]=m[j][n];
        return result;
    }
    private static Score cv(List<Row> rows,int pair,double ref,int model,int count,boolean weighted){
        int n=2*Integer.bitCount(model),N=rows.size();
        double[][] x=new double[2*N][];
        double[] y=new double[2*N],w=new double[2*N];
        int[] fold=new int[2*N];
        for(int j=0;j<2*N;j++){
            Row r=rows.get(j/2);
            int c=j%2,q=2*pair+c;
            x[j]=basis(ref,r.t,1+pair%2,c,model);
            y[j]=r.y[q];
            w[j]=weighted?1/(r.se[q]*r.se[q]):1;
            fold[j]=min(count-1,(int)(r.t*count/rows.get(N-1).t));
        }
        double loss=0,weight=0;
        for(int f=0;f<count;f++){
            double[][] m=new double[n][n+1];
            for(int j=0;j<2*N;j++)if(fold[j]!=f){
                for(int i=0;i<n;i++){
                    for(int h=0;h<n;h++)m[i][h]+=w[j]*x[j][i]*x[j][h];
                    m[i][n]+=w[j]*x[j][i]*y[j];
                }
            }
            double[] beta=solve(m);
            for(int j=0;j<2*N;j++)if(fold[j]==f){
                double residual=y[j];
                for(int i=0;i<n;i++)residual-=x[j][i]*beta[i];
                loss+=w[j]*residual*residual;
                weight+=w[j];
            }
        }
        return new Score(loss,weight);
    }
    private static void means(List<Row> rows,PrintWriter out){
        int stop=rows.size(),cut=1;
        for(int i=2;i<stop;i++)if(rows.get(i).t-rows.get(i-1).t>rows.get(cut).t-rows.get(cut-1).t)cut=i;
        if(rows.get(cut-1).t>=rows.get(stop-1).t/2||rows.get(cut).t<=rows.get(stop-1).t/2)
            throw new IllegalStateException("Largest gap must include the midpoint");
        for(int[] span:new int[][]{{0,cut},{cut,stop},{0,stop}}){
            for(int q=0;q<=8;q++){
                double weight=0,sum=0,sq=0,plain=0;
                int n=0;
                for(Row row:rows.subList(span[0],span[1]))for(int i=0;i<8;i++)if(q==8||i==q){
                    double z=row.y[i],w=1/(row.se[i]*row.se[i]);
                    weight+=w;sum+=w*z;sq+=w*z*z;plain+=z;n++;
                }
                String label=q==8?"pooled":PAIRS[q/2].substring(0,1)+"CS".charAt(q%2)+(1+q/2%2);
                out.printf(ROOT,"%d,%d,%s,%d,%.5f,%.5f,%.5f,%.5f\n",span[0]+1,span[1],label,n,
                        sum/weight,1/sqrt(weight),plain/n,sqrt((sq-sum*sum/weight)/(n-1)));
            }
        }
    }
    public static void run()throws Exception{
        List<Row> rows=read();
        try(var out=Files.newBufferedWriter(Path.of("results/cavity_means.csv"));
            var means=new PrintWriter(out);
            var scores=new PrintWriter(Files.newBufferedWriter(Path.of("results/cavity_cv.csv")))){
            means.println("first_window,last_window,channel,n,weighted_nHz,formal_se_nHz,uniform_nHz,residual_scale");
            means(rows,means);
            scores.println("reference,weights,time_blocks,pair,fit,heldout_rms_nHz");
            for(double ref:new double[]{STAR,7.3e-5})for(boolean weighted:new boolean[]{true,false})
                for(int count:new int[]{2,4,16})for(int model=0;model<4;model++){
                    Score sum=new Score(0,0);
                    for(int pair=0;pair<=4;pair++){
                        Score s=pair==4?sum:cv(rows,pair,ref,model,count,weighted);
                        scores.printf(ROOT,"%s,%s,%d,%s,%s,%.5f\n",ref==STAR?"sidereal":"literal",
                                weighted?"invvar":"uniform",count,pair==4?"all":PAIRS[pair],FIT[model],s.rms());
                        if(pair!=4)sum=sum.add(s);
                    }
                }
            if(means.checkError()||scores.checkError())throw new IOException("Writing cavity results");
        }
    }
    public static void main(String[] args)throws Exception{run();}
}
