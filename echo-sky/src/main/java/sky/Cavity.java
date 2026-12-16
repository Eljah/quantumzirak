package sky;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import static java.lang.Math.*;

/** Checks on published sidereal quadratures. Errors are clustered by subset or date, never by marker. */
public final class Cavity {
    static final String[] KEYS={"Cc1","Cs1","Cc2","Cs2","Sc1","Ss1","Sc2","Ss2"};
    static final String[] MODE={"constant","solar_plus","solar_minus","both"};
    record Point(int id,double t,int j,double y,double sigma){}
    static PrintWriter write(String stem,String head)throws IOException{
        var out=new PrintWriter(Files.newBufferedWriter(Path.of("results/cavity_"+stem+".csv")));
        out.println(head);
        return out;
    }
    static double[] solve(double[][] aug){
        int n=aug.length;
        for(int i=0;i<n;i++){
            int q=i;for(int j=i+1;j<n;j++)if(abs(aug[j][i])>abs(aug[q][i]))q=j;
            double[] tmp=aug[q];aug[q]=aug[i];aug[i]=tmp;
            double d=aug[i][i];if(abs(d)<1e-14)throw new IllegalArgumentException("singular");
            for(int j=i;j<=n;j++)aug[i][j]/=d;
            for(int k=0;k<n;k++)if(k!=i){
                double r=aug[k][i];for(int j=i;j<=n;j++)aug[k][j]-=r*aug[i][j];
            }
        }
        double[] z=new double[n];for(int i=0;i<n;i++)z[i]=aug[i][n];return z;
    }
    // Pr(|T_df| >= x). Integrate the density of the angle t=atan(T/sqrt(df)).
    static double cdf(double angle,int power){
        double s=sin(angle),c=cos(angle),u=angle,v=s,f=1;
        for(int j=2;j<=power;j++){f*=c; double z=((j-1)*u+s*f)/j;u=v;v=z;}
        return power==0?u:v;
    }
    static double tail(double x,int df){return max(0,1-cdf(atan(abs(x)/sqrt(df)),df-1)/cdf(PI/2,df-1));}
    static double quant(int df){
        double lo=0,hi=200;
        for(int j=0;j<60;j++){double x=(lo+hi)*.5;if(tail(x,df)>.05/8)lo=x;else hi=x;}
        return hi;
    }
    static double[] estimate(List<Point> data,boolean weighted,int mode,int[] group,int omit){
        int len=mode==0?2:mode==3?6:4;
        double[][][] m=new double[4][len][len+1];
        for(var p:data){
            if(group[p.id]==omit)continue;
            int k=p.j/2,part=p.j%2;
            double angle=2*PI*(1+k%2)*(p.t-data.get(0).t)/365.2422;
            double co=cos(angle),si=sin(angle)*(mode==2?-1:1);
            double[] v=new double[len];v[part]=1;
            if(mode!=0){
                if(mode==3){v[2+2*part]=co;v[3+2*part]=si;}
                else {v[2]=part==0?co:si;v[3]=part==0?-si:co;}
            }
            double w=weighted?1/(p.sigma*p.sigma):1;
            for(int i=0;i<len;i++)if(v[i]!=0){
                for(int j=0;j<len;j++)m[k][i][j]+=w*v[i]*v[j];
                m[k][i][len]+=w*v[i]*p.y;
            }
        }
        double[] out=new double[8];
        for(int k=0;k<4;k++){
            double[] z=solve(m[k]);out[2*k]=z[0];out[2*k+1]=z[1];
        }
        return out;
    }
    static void analyze(String site,List<Point> data,PrintWriter fit,PrintWriter audit,PrintWriter covariance,PrintWriter pooled,PrintWriter geom){
        data.sort(Comparator.comparingDouble(Point::t).thenComparingInt(Point::j));
        var times=new LinkedHashMap<Integer,Double>();
        int[] n=new int[8];double[] mean=new double[8];
        for(var p:data){times.put(p.id,p.t);n[p.j]++;mean[p.j]+=p.y;}
        if(data.size()!=(site.equals("Optical")?511:1528))throw new IllegalArgumentException();
        for(int j=0;j<8;j++)mean[j]/=n[j];
        double t0=times.values().iterator().next(),sy=0,sw=0;
        if(site.equals("Microwave")){
            for(var p:data){double w=1/(p.sigma*p.sigma);sw+=w;sy+=w*p.y;}
            pooled.printf("%d,%.9f,%.9f,12,14%n",data.size(),sy/sw,2/sqrt(sw));
        }
        for(int j=0;j<8;j++){
            double var=0,sum=0,den=0,chisq=0;
            for(var p:data)if(p.j==j){
                var w=1/(p.sigma*p.sigma);var+=pow(p.y-mean[j],2);sum+=w*p.y;den+=w;
            }
            for(var p:data)if(p.j==j)chisq+=pow((p.y-sum/den)/p.sigma,2);
            double re=0,im=0;
            for(var p:data)if(p.j==j){
                double a=2*PI*(1+(j/2)%2)*(p.t-t0)/365.2422;
                re+=cos(a);im+=sin(a);
            }
            double rho=hypot(re,im)/n[j];
            audit.printf("%s,%s,%d,%.9f,%.9f,%.9f,%.9f,%s%n",site,KEYS[j],n[j],mean[j],
               sqrt(var/(n[j]-1)/n[j]),rho,1/sqrt(1-rho*rho),
               String.format(Locale.ROOT,"%.9f",chisq/(n[j]-1)));
        }
        for(int days:new int[]{0,7,14,28}){
            int[] group=new int[times.size()+1];var labels=new LinkedHashSet<Integer>();
            for(var e:times.entrySet()){
                int label=days==0?e.getKey():(int)floor((e.getValue()-t0)/days);
                labels.add(label);group[e.getKey()]=label;
            }
            int g=labels.size();double crit=quant(g-1);
            for(boolean weighted:new boolean[]{false,true}){
                
                for(int m=0;m<4;m++){
                    double[] est=estimate(data,weighted,m,group,-1),avg=new double[8];
                    List<double[]> draws=new ArrayList<>();
                    for(int label:labels){
                        var a=estimate(data,weighted,m,group,label);draws.add(a);
                        for(int i=0;i<8;i++)avg[i]+=a[i]/g;
                    }
                    String prefix=site+","+(weighted?"ivw":"equal")+","+MODE[m]+","+days+","+g;
                    if(site.equals("Optical")){
                        // Table II. Re-index the same data as either figure, never count them twice.
                        double co=cos(toRadians(37));
                        double[] r={-1/co,1/co,-2*co/(1+co*co),2*co/(1+co*co)};
                        for(int fig=4;fig<=5;fig++)for(int c=0;c<4;c++){
                            int ii=fig==5?c:(c^5),j=fig==5?(c^5):c;
                            int physical=fig==4&&m!=0&&m!=3?3-m:m;
                            String stem=prefix.replace(MODE[m],MODE[physical])+","+fig+","+KEYS[c]+","+KEYS[c^5];
                            for(int h=0;h<2;h++){
                                double u=(h==0?1:-r[c])/(1+r[c]*r[c]);
                                double v=(h==0?r[c]:1)/(1+r[c]*r[c]);
                                double coef=u*est[ii]+v*est[j],err=0;
                                for(var a:draws)err+=pow(u*(a[ii]-avg[ii])+v*(a[j]-avg[j]),2);
                                double sigma=sqrt(err*(g-1)/g);
                                geom.printf("%s,%s,%.9f,%.9f,%.9f,%.9f,%.9f,%.9f,%.12f%n",stem,h==0?"projected":"orthogonal",
                                    est[ii],est[j],coef,sigma,coef-crit*sigma,coef+crit*sigma,min(1,8*tail(coef/sigma,g-1)));
                            }
                        }
                    }
                    for(int i=0;i<8;i++){
                        double lo=Double.POSITIVE_INFINITY,hi=-lo,se=0;
                        for(var a:draws){
                            lo=min(lo,a[i]);hi=max(hi,a[i]);se+=pow(a[i]-avg[i],2);
                        }
                        se=sqrt(se*(g-1)/g);
                        double adj=min(1,8*tail(est[i]/se,g-1));
                        fit.printf("%s,%s,%.10f,%.10f,%.10f,%.10f,%.12f,%.10f,%.10f%n",prefix,KEYS[i],est[i],se,
                            est[i]-crit*se,est[i]+crit*se,adj,lo,hi);
                        if(days==0||days==14)for(int j=0;j<=i;j++){
                            double v=0;
                            for(var a:draws)v+=(a[i]-avg[i])*(a[j]-avg[j]);
                            covariance.printf("%s,%s,%s,%.12f%n",prefix,KEYS[i],KEYS[j],v*(g-1)/g);
                        }
                    }
                }
            }
        }
    }
    public static void run()throws IOException{
        Map<String,List<Point>> data=new LinkedHashMap<>();
        for(String line:Files.readAllLines(Path.of("data/cavity_points.csv"))){
            if(line.startsWith("site,"))continue;String[] v=line.split(",");
            data.computeIfAbsent(v[0],k->new ArrayList<>()).add(new Point(Integer.parseInt(v[1]),Double.parseDouble(v[2]),
              Arrays.asList(KEYS).indexOf(v[3]),Double.parseDouble(v[4]),v[5].equals("NA")?1:Double.parseDouble(v[5])));
        }
        String h="site,weight,model,block_days,groups,";
        try(var out=write("fit",h+"channel,mean,jack_se,sim95_low,sim95_high,p_t_Bonf8,omit_min,omit_max");
            var audit=write("diagnostics","site,channel,n,mean,sem,solar_overlap,ideal_inflation,reduced_chi2");
            var cov=write("cov",h+"i,j,covariance");
            var geom=write("geometry",h+"figure,C_label,S_label,projection,observed_C,observed_S,estimate,jack_se,sim95_low,sim95_high,p_t_Bonf8");
            var pool=write("pooled","n,ivw_signed_nHz,formal_2se_nHz,paper_nHz,paper_error_nHz")){
            data.forEach((site,series)->analyze(site,series,out,audit,cov,pool,geom));
        }
    }
    public static void main(String[] args)throws Exception{Locale.setDefault(Locale.ROOT);Files.createDirectories(Path.of("results"));run();}
}
