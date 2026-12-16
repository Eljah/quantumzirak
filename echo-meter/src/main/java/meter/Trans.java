package meter;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.Locale;

/** Ramsey contrast during a second transmon's readout, Heinsoo et al. Fig. 7. */
public final class Trans {
    private Trans(){}
    private static double sq(double t){return t*t;}
    private static String row(Object... fields){
        var out=new StringBuilder();
        for(var f:fields){
            if(!out.isEmpty())out.append(',');
            if(f instanceof Double d) out.append(String.format(Locale.ROOT,"%.12g",d));
            else out.append(f);
        }return out.toString();
    }
    private static List<double[]> read(String name) throws IOException {
        return Files.readAllLines(Path.of("data","trans_"+name+".csv")).stream().skip(1)
                .map(s->Arrays.stream(s.split(",")).mapToDouble(Double::parseDouble).toArray()).toList();
    }
    private static void write(String name,List<String> lines) throws IOException {
        Files.writeString(Path.of("results","trans_"+name+".csv"),String.join("\n",lines)+"\n");
    }
    private record Fit(double k,double amplitude,double rss,double seK){}
    private static Fit evaluate(double[] x,double[] y,double k){
        double a=0,b=0,c=0,h=0;
        for(int i=0;i<x.length;i++){
            double z=x[i]*x[i],w=Math.exp(-k*z);
            a+=w*y[i]; b+=w*w; c+=w*w*z; h+=w*w*z*z;
        }
        a/=b;
        double rss=0;
        for(int i=0;i<x.length;i++)rss+=sq(y[i]-a*Math.exp(-k*sq(x[i])));
        return new Fit(k,a,rss,Math.sqrt(rss/(x.length-2)/sq(a)/(h-c*c/b)));
    }
    private static Fit nls(double[] x,double[] y){
        double lo=-.2,hi=.2;
        for(int j=0;j<75;j++){
            double p=lo+(hi-lo)/3,q=hi-(hi-lo)/3;
            if(evaluate(x,y,p).rss<evaluate(x,y,q).rss)hi=q;else lo=p;
        }
        return evaluate(x,y,(lo+hi)/2);
    }
    private static double[][] invert(double[][] a) {
        int n=a.length;double[][] v=new double[n][n];
        for(int i=0;i<n;i++)v[i][i]=1;
        for(int k=0;k<n;k++){
            double t=a[k][k]; if(t<1e-10) throw new ArithmeticException("singular matrix");
            for(int i=0;i<n;i++){v[k][i]/=t;a[k][i]/=t;}
            for(int j=0;j<n;j++)if(j!=k){
                t=a[j][k];
                for(int i=0;i<n;i++){v[j][i]-=t*v[k][i];a[j][i]-=t*a[k][i];}
            }
        }
        return v;
    }
    private static double dot(double[] a,double[] b) {
        double sum=0;
        for(int i=0;i<a.length;i++)sum+=a[i]*b[i];
        return sum;
    }
    private static double[] mul(double[][] a,double[] b) {
        double[] x=new double[a.length];
        for(int j=0;j<x.length;j++)x[j]=dot(a[j],b);
        return x;
    }
    private record LogFit(double[] beta,double[] se,double loo,double rss){}
    // In log contrast, positive coefficients correspond to loss.
    private static LogFit regress(double[] scale,double[] contrast,String model) {
        double[][] design=new double[scale.length][];
        for(int i=0;i<scale.length;i++){
            double x=scale[i],s=x>=1.0?-1:0;
            design[i]=switch(model){
                case "constant" -> new double[]{1};
                case "abrupt" -> new double[]{1,s};
                case "linear" -> new double[]{1,-x};
                case "quadratic" -> new double[]{1,-x*x};
                case "quartic" -> new double[]{1,-x*x,-sq(x*x)};
                case "quadratic_step" -> new double[]{1,-x*x,s};
                case "quartic_step" -> new double[]{1,-x*x,-sq(x*x),s};
                default -> throw new IllegalArgumentException(model);
            };
        }
        int d=design[0].length;
        double[][] gram=new double[d][d]; double[] cross=new double[d];
        for(int i=0;i<scale.length;i++)for(int j=0;j<d;j++){
            cross[j]+=design[i][j]*Math.log(contrast[i]);
            for(int k=0;k<d;k++)gram[j][k]+=design[i][j]*design[i][k];
        }
        double[][] inv=invert(gram);
        double[] beta=mul(inv,cross),se=new double[d];
        double rss=0,loo=0;
        for(int i=0;i<scale.length;i++){
            double[] v=mul(inv,design[i]);
            double e=Math.log(contrast[i])-dot(design[i],beta);
            double pred=e/(1-dot(design[i],v));
            rss+=e*e;loo+=pred*pred;
            for(int j=0;j<d;j++)se[j]+=sq(v[j]*pred);
        }
        for(int j=0;j<d;j++)se[j]=Math.sqrt(se[j]);
        return new LogFit(beta,se,Math.sqrt(loo/scale.length),rss);
    }
    private static double rate(double y,double[] a) {
        return Math.pow(10,(a[4]-y)*6/(a[3]-a[5]));
    }
    private static double lost(double k){return -100*Math.expm1(-k);}
    public static void run()throws IOException {
        Files.createDirectories(Path.of("results"));
        var axis=read("axes").get(0);var marks=read("points");var bars=read("bars");
        if(marks.size()!=51||bars.size()!=25||axis[6]!=80)throw new IOException("Unexpected transmon data");
        double conv=2*Math.PI*axis[6]*1.e-6;
        double[] x=new double[marks.size()],y=new double[x.length];
        for(int i=0;i<x.length;i++){
            double[] m=marks.get(i);
            x[i]=m[0]/100.; y[i]=1.-(m[2]-axis[0])*.06/(axis[2]-axis[0]);
            if(m[0]!=4*i)throw new IOException("Unexpected amplitude");
        }
        Fit fit=nls(x,y);
        List<String> points=new ArrayList<>(),fits=new ArrayList<>(),matrix=new ArrayList<>(),summary=new ArrayList<>();
        points.add("amplitude_pct,contrast,normalized_to_zero,model,residual");
        for(int i=0;i<x.length;i++){
            double c=fit.amplitude*Math.exp(-fit.k*sq(x[i]));
            points.add(row(i*4,y[i],y[i]/y[0],c,y[i]-c));
        }
        fits.add("log_model,intercept,beta1,beta2,hc3_se_intercept,hc3_se_beta1,hc3_se_beta2,loo_rmse_log,rss_log");
        for(String m:List.of("constant","abrupt","linear","quadratic","quartic","quadratic_step")){
            var f=regress(x,y,m);
            fits.add(row(m,f.beta[0],f.beta.length>=2?f.beta[1]:"",f.beta.length>=3?f.beta[2]:"",
                    f.se[0],f.se.length>=2?f.se[1]:"",f.se.length>=3?f.se[2]:"",f.loo,f.rss));
        }
        var log=regress(x,y,"quadratic");var step=regress(x,y,"quadratic_step");
        matrix.add("spectator,drive,status,rate_over_2pi_khz,model_over_2pi_khz,retained_pct,loss_pct,phase_flip_pct,loss_at_upper_whisker_pct");
        double pair=0,lowest=100,upper=100,top=0;
        int count=0;
        for(double[] b:bars){
            int i=(int)b[0],j=(int)b[1];
            double obs=rate(b[2],axis),mod=rate(b[3],axis),loss=lost(conv*obs),high=lost(conv*rate(b[4],axis));
            String status=i==j?"target":i==5?"unstable_spectator":j==5?"Q5_drive":"core";
            matrix.add(row(i,j,status,obs,mod,100-loss,loss,loss/2,i==j?"":high));
            if(i==7&&j==3)pair=obs;
            if(status.equals("core")){
                count++;
                lowest=Math.min(lowest,loss);upper=Math.min(upper,high);top=Math.max(top,loss);
            }
        }
        if(Math.abs(pair-fit.k/conv)>.1||count!=12)throw new IOException("Ramsey calibration mismatch");
        summary.add("n,raw_retained_pct,fit_c0,fit_k,fit_k_se_local,fit_retained_pct,fit_rate_khz,matrix_rate_khz,log_loss_pct,log_loss_lo_pct,log_loss_hi_pct,abrupt_component_pct,abrupt_lo_pct,abrupt_hi_pct,core_n,min_loss_pct,max_loss_pct,min_upper_whisker_loss_pct");
        summary.add(row(x.length,100*y[25]/y[0],fit.amplitude,fit.k,fit.seK,100-lost(fit.k),fit.k/conv,pair,
                lost(log.beta[1]),lost(log.beta[1]-1.96*log.se[1]),lost(log.beta[1]+1.96*log.se[1]),
                lost(step.beta[2]),lost(step.beta[2]-1.96*step.se[2]),lost(step.beta[2]+1.96*step.se[2]),
                count,lowest,top,upper));
        List<String> checks=new ArrayList<>();
        checks.add("fit,omitted_pct,k,loss_pct,step_pct,step_lo_pct,step_hi_pct");
        for(int omit:new int[]{-1,0,100,200}){
            int n=x.length-(omit<0?0:1);
            double[] xx=new double[n],yy=new double[n];
            for(int i=0,j=0;i<x.length;i++)if(4*i!=omit){xx[j]=x[i];yy[j++]=y[i];}
            var f=nls(xx,yy);
            checks.add(row("nls",omit,f.k,lost(f.k),"","",""));
            for(String m:List.of("quadratic_step","quartic_step")){
                var z=regress(xx,yy,m);
                int last=z.beta.length-1;
                double size=z.beta[last],half=1.96*z.se[last];
                checks.add(row(m,omit,"","",lost(size),lost(size-half),lost(size+half)));
            }
        }
        write("sensitivity",checks);
        write("curves",points);write("fits",fits);write("matrix",matrix);write("summary",summary);
    }
    public static void main(String[] args)throws IOException {run();}
}
