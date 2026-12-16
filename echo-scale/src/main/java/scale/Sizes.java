package scale;

import java.io.PrintWriter;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static java.lang.Math.*;

/** Agrawal et al., separate ion measurements and simulated RNN training budgets. */
public final class Sizes {
    private static final int N=7;
    private static final double SHIFT_PT=.2;
    private record Fit(double a,double b,double error) {
        double at(double x){return a+b*x;}
    }
    private static Fit fit(double[] x,double[] y,int start,int stop) {
        double m=0,n=0,u=0,v=0,e=0;
        for(int j=start;j<stop;j++){m+=x[j];n+=y[j];}
        m/=(stop-start);n/=(stop-start);
        for(int j=start;j<stop;j++){u+=(x[j]-m)*(y[j]-n);v+=pow(x[j]-m,2);}
        double b=u/v,a=n-b*m;
        for(int j=start;j<stop;j++)e+=pow(a+b*x[j]-y[j],2);
        return new Fit(a,b,sqrt(e/(stop-start)));
    }
    private static double forward(double[] x,double[] y) {
        double e=0;
        for(int i=4;i<N;i++)e+=pow(fit(x,y,0,i).at(x[i])-y[i],2);
        return sqrt(e/3);
    }
    private static PrintWriter out(String table,String header)throws Exception{
        var w=new PrintWriter("results/sizes_"+table+".csv",StandardCharsets.UTF_8);
        w.println(header);return w;
    }
    private static List<String[]> rows(String table)throws Exception{
        return Files.readAllLines(Path.of("data/sizes_"+table+".csv")).stream().skip(1).map(s->s.split(",")).toList();
    }
    private static double num(String[] row,int i){return Double.parseDouble(row[i]);}
    public static void main(String[] args)throws Exception{
        Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));
        try(var w=out("ions","L,gamma,weak_readouts,retained,attempts_per_retained,readouts_per_retained,cluster_min_pct,cluster_min_margin_4px_pct,correct_share_floor_90pct,attempts_per_correct_ceiling_90pct")){
            for(var r:rows("ions")){
                int l=Integer.parseInt(r[0]),m=l*l/2;
                double a=1-num(r,2)/100,b=num(r,3),c=num(r,4),d=num(r,5);
                double raw=100-50*(d-b)/(c-b),safe=100-50*(d+4-b)/(c-b);
                if(safe<90)throw new IllegalStateException("visual envelope no longer exceeds 90 percent");
                w.printf("%d,%s,%d,%.6f,%.9f,%.9f,%.6f,%.6f,%.8f,%.8f%n",
                    l,r[1],m,a,1/a,m/a,raw,safe,.90*a,1/(.90*a));
            }
        }
        try(var t=out("grid","L,hidden,budget,mse,rmse_pp");
            var h=out("direct","target,L,smallest_shown,largest_tested,closest_rmse_pp")){
            var grid=rows("grid");
            for(int l=10;l<=18;l+=2){
                double best=Double.POSITIVE_INFINITY;
                int[] first=new int[3];
                double[] goals={1e-3,1e-4,1e-5};
                int maxTest=0;
                for(var r:grid)if(num(r,0)==l){
                    double y0=num(r,4),y1=num(r,5);
                    double mse=pow(10,-4+(num(r,3)-y0)/(y1-y0));
                    int b=Integer.parseInt(r[2]);
                    best=min(best,mse);maxTest=max(maxTest,b);
                    t.printf("%s,%s,%d,%.12g,%.9f%n",r[0],r[1],b,mse,sqrt(mse)*100);
                    for(int i=0;i<3;i++)if(mse<=goals[i]&&(first[i]==0||first[i]>b))first[i]=b;
                }
                for(int i=0;i<3;i++)h.printf("1e-%d,%d,%s,%d,%.9f%n",i+3,l,
                    first[i]==0?"not_reached":String.valueOf(first[i]),maxTest,100*sqrt(best));
            }
        }
        var all=new LinkedHashMap<String,List<String[]>>();
        for(var r:rows("training"))all.computeIfAbsent(r[0],k->new ArrayList<>()).add(r);
        if(all.size()!=4)throw new IllegalStateException("targets");
        try(var w=out("fit","target,model,intercept_log10,slope,fit_rmse_log10,rolling_rmse_log10,rolling_factor,first5_last2_rmse_log10,fit_drop6_rmse_log10,rolling_min_corner_log10,rolling_max_corner_log10");
            var z=out("predictions","target,L,inferred_samples,exp_fit,power_fit,exp_forward,power_forward")){
            for(var e:all.entrySet()){
                if(e.getValue().size()!=N)throw new IllegalStateException("missing markers");
                double[][] x=new double[2][N];
                double[] y=new double[N],delta=new double[N];
                for(int i=0;i<N;i++){
                    String[] r=e.getValue().get(i);
                    double l=num(r,1),p=num(r,3),zero=num(r,4),top=num(r,5);
                    if(l!=6+2*i)throw new IllegalStateException("order");
                    x[0][i]=l;x[1][i]=log10(l);
                    y[i]=3+6*(zero-p)/(zero-top);
                    delta[i]=SHIFT_PT*6/(zero-top);
                }
                double[][] full=new double[2][N],next=new double[2][N];
                for(int m=0;m<2;m++){
                    double[] u=x[m];
                    var line=fit(u,y,0,N);
                    double err=forward(u,y),lo=Double.POSITIVE_INFINITY,hi=0;
                    for(int k=0;k<(1<<N);k++){
                        double[] v=y.clone();
                        for(int i=0;i<N;i++)v[i]+=((k>>i&1)==1?1:-1)*delta[i];
                        double score=forward(u,v);
                        lo=min(lo,score);hi=max(hi,score);
                    }
                    var train=fit(u,y,0,5);
                    double held=sqrt((pow(y[5]-train.at(u[5]),2)+pow(y[6]-train.at(u[6]),2))/2);
                    w.printf("%s,%s,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f%n",
                        e.getKey(),m==0?"exp":"power",line.a,line.b,line.error,err,pow(10,err),held,fit(u,y,1,N).error,lo,hi);
                    for(int i=0;i<N;i++){
                        full[m][i]=pow(10,line.at(u[i]));
                        if(i>=4)next[m][i]=pow(10,fit(u,y,0,i).at(u[i]));
                    }
                }
                for(int i=0;i<N;i++){
                    z.printf("%s,%d,%.11g,%.11g,%.11g,",e.getKey(),6+2*i,pow(10,y[i]),full[0][i],full[1][i]);
                    if(i>=4)z.printf("%.11g,%.11g%n",next[0][i],next[1][i]);else z.println(",");
                }
            }
        }
    }
}
